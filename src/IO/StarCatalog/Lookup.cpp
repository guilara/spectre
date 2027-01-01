// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Lookup.hpp"

#include <algorithm>
#include <boost/crc.hpp>
#include <boost/hash2/sha2.hpp>
#include <boost/json.hpp>
#include <cmath>
#include <fstream>
#include <limits>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>
#if defined(__linux__)
#include <sys/resource.h>
#include <unistd.h>
#endif

#include "IO/StarCatalog/Catalog.hpp"
#include "IO/StarCatalog/CatalogIo.hpp"
#include "IO/StarCatalog/KdTree.hpp"

namespace star_catalog {
namespace {
namespace json = boost::json;
using Hash = boost::hash2::sha2_256;
using detail::little;
using detail::read_file;
constexpr size_t stride = 56;
constexpr std::string_view hex = "0123456789abcdef";

void check(bool ok, const char* message) {
  if (not ok) {
    throw std::runtime_error(message);
  }
}

std::string text(const json::object& obj, const char* key) {
  return std::string(obj.at(key).as_string());
}

size_t number(const json::object& obj, const char* key) {
  const auto value = obj.at(key).as_int64();
  check(value >= 0 and value <= 33554432, "Invalid product count");
  return static_cast<size_t>(value);
}

size_t checked_sum(size_t a, size_t b) {
  check(b <= std::numeric_limits<size_t>::max() - a, "Product size overflow");
  return a + b;
}

size_t checked_product(size_t a, size_t b) {
  check(a == 0 or b <= std::numeric_limits<size_t>::max() / a,
        "Product size overflow");
  return a * b;
}

struct Product {
  std::filesystem::path directory;
  size_t block;
  size_t width;
  size_t count;
  std::vector<std::shared_ptr<const char>> maps{};

  bool fit() const { return width == 16; }
  size_t prefix() const { return fit() ? 64 : 0; }
  size_t chunks() const { return count / block + (count % block != 0); }
  std::filesystem::path path(size_t start) const {
    return directory / (std::to_string(start) + (fit() ? ".fit" : ".mask"));
  }
  size_t length(size_t rows) const {
    return checked_sum(prefix(), checked_product(width, rows));
  }
  size_t rounded_bytes(size_t page) const {
    const auto round_up = [page](size_t bytes) {
      const auto tail = bytes % page;
      return tail == 0 ? bytes : checked_sum(bytes, page - tail);
    };
    const auto tail = count % block;
    return checked_sum(checked_product(count / block, round_up(length(block))),
                       tail == 0 ? 0 : round_up(length(tail)));
  }
};

// The read path holds one chunk per product. Mapped views borrow from State.
struct Chunk {
  size_t first = std::numeric_limits<size_t>::max();
  std::string buffer;
  std::string_view data;
  size_t bytes = 0;
  size_t reads = 0;

  std::string_view record(const Product& product, size_t i) {
    check(i < product.count, "Product ordinal");
    const size_t local = i % product.block;
    const size_t start = i - local;
    if (first != start) {
      first = start;
      const auto length =
          product.length(std::min(product.block, product.count - start));
      if (product.maps.empty()) {
        buffer = read_file(product.path(start));
        check(buffer.size() == length, "Wrong product chunk length");
        data = buffer;
        bytes = checked_sum(bytes, length);
        ++reads;
      } else {
        data = {product.maps.at(i / product.block).get(), length};
      }
    }
    // local < rows in this chunk, whose full length has been checked.
    return data.substr(product.prefix() + local * product.width, product.width);
  }
};

Fit decode(std::string_view raw) {
  return {little<float>(raw, 0),        little<uint16_t>(raw, 4),
          static_cast<uint8_t>(raw[6]), static_cast<uint8_t>(raw[7]),
          little<uint16_t>(raw, 8),     little<int16_t>(raw, 10),
          little<uint32_t>(raw, 12)};
}

Observation observation(std::string_view row) {
  return detail::decode_observation(
      row, {{0, 0}, 180}, -std::numeric_limits<double>::infinity(), 100.);
}

GState state_of(const Observation& row, double g) {
  if ((row.nulls & 16) != 0) {
    return std::isfinite(g) ? GState::Recovered : GState::Missing;
  }
  return std::isfinite(g) ? GState::Measured : GState::Invalid;
}

void validate_fit(const Fit& f, std::string_view raw, size_t shapes) {
  boost::crc_32_type crc;
  crc.process_bytes(raw.data(), 8);
  check(f.id_check == crc.checksum(), "Wrong fit ID check");
  const auto row = observation(raw);
  const auto g = g_rate(row);
  const bool bp = row.flux[1] > 0;
  const bool rp = row.flux[2] > 0;
  const unsigned provenance =
      (row.g_origin != 1 or row.colour_origin > 1 ? 8 : 0) |
      (state_of(row, g) == GState::Recovered ? 16 : 0) | (bp ? 0 : 32) |
      (rp ? 0 : 64);
  check((f.flags & 120) == provenance and f.status <= 4 and
            bool(f.flags & 128) == (f.status == 0),
        "Fit provenance");
  const bool full = f.status == 1 or f.status == 2;
  const bool has_excess =
      std::isfinite(g) and bp and rp and (row.nulls & 16) == 0;
  check((f.excess != -32768) == has_excess and
            (f.excess == 100 or bool(f.flags & 4) == (f.excess > 100)),
        "Fit excess");
  if (full) {
    check(std::isfinite(g) and bp and rp and std::isfinite(f.log_amplitude) and
              f.shape < shapes and f.residual != 65535 and
              bool(f.flags & 2) == (f.shape % 31 == 30) and
              (f.residual == 100 or bool(f.flags & 1) == (f.residual > 100)) and
              bool(f.flags & 3) == (f.status == 2),
          "Invalid full fit");
  } else {
    check(std::isnan(f.log_amplitude) and f.shape == 65535 and
              f.residual == 65535 and (f.flags & 3) == 0 and
              (not std::isfinite(g) ? f.status == 0
                                    : f.status == (bp and rp  ? 0
                                                   : bp or rp ? 3
                                                              : 4)),
          "Invalid missing fit");
  }
}

size_t fit_plan(const json::object& plan, FitModel model) {
  check(text(plan, "format") == "GSCFit1" and
            text(plan, "release") == "GaiaDR4" and
            text(plan, "recipe") ==
                detail::hash("GaiaDR4-D1-unity-equal-log-v2.1"),
        "Unknown fit recipe");
  if (model == FitModel::D1) {
    check(plan.size() == 11 and text(plan, "model") == "D1-CK04-F19-v1.3" and
              text(plan, "calibration") ==
                  "75a0e4d98686aedf777794822ed1306d8e60bb05d1eba7aec9f4c564d635"
                  "95a2" and
              text(plan, "config") ==
                  "fc29efb70604d64ea73decd401a4a3a38ba13b6bd233d3953e6fde088949"
                  "11dd" and
              text(plan, "response") ==
                  "a13e641eadd7353e58e4d47cdb4b76cfb15b10a25691f5cf1a14e081b2f6"
                  "2967" and
              text(plan, "shape") ==
                  "6f2d8169d267c5ca6df2d098b7615477e59de5da20f4c8adbe4c55f20131"
                  "2b73",
          "Unknown D1 calibration");
    return 59024;
  }
  check(model == FitModel::Synthetic and plan.size() == 10 and
            text(plan, "model") == "synthetic-1" and
            text(plan, "calibration") ==
                "14b2356c8413a111891d596744b466070e08f6535e0367e96f480a63537b87"
                "7b" and
            text(plan, "shape") == text(plan, "response") and
            text(plan, "response") ==
                "ed969aea77c88cda9f857c63fe0948064d8e262303ed213572f47dbb90cbf7"
                "0f",
        "Unknown synthetic calibration");
  return 62;
}

unsigned mask_plan(const json::object& plan, Selection selection,
                   const PinnedDirectory& base, Cone field) {
  check(plan.size() == 8 and text(plan, "format") == "Foreground1" and
            text(plan, "policy") == "LMC-3c1a-ABC-1",
        "Unknown mask policy");
  const auto& calibration = plan.at("calibration");
  const auto name = text(plan, "selection");
  if (selection == Selection::Original) {
    check(name == "Original" and calibration.is_null() and
              plan.at("supplement").is_null(),
          "Invalid Original plan");
    return 0;
  }
  const auto supplement = text(plan, "supplement");
  check(supplement.size() == 64 and
            supplement.find_first_not_of(hex) == std::string::npos,
        "Supplement pin");
  const auto header = read_file(base.directory / "manifest");
  const auto shells = little<uint64_t>(header, 24);
  const auto length = little<uint64_t>(header, 40);
  check(
      field.radius <= 12. and
          classify(field.center, {{81.28, -69.78}, 12. - field.radius + 1.e-10})
                  .membership == Membership::Inside and
          little<double>(header, 200 + length + 16 * (shells - 1)) <= 20.5,
      "Unsupported mask footprint");
  if (selection == Selection::Conservative) {
    check(name == "Conservative" and calibration.is_null(),
          "Wrong Conservative plan");
    return 4;
  }
  check(selection == Selection::HighContrast and name == "HighContrast" and
            text(plan, "calibration") ==
                "88868e489371d4df246e88eabe6cfde1d20f2bf9c889427088d79005bd3e43"
                "0e",
        "Wrong HighContrast plan");
  return 12;
}

void verify_payload(const Product& product, const json::object& root,
                    const std::string& plan, const char* rows, size_t shapes,
                    unsigned cut, std::vector<Fit>* materialized = nullptr) {
  Hash payload;
  Chunk chunk;
  size_t kept = 0, neither = 0;
  for (size_t i = 0; i < product.count; ++i) {
    const auto raw = chunk.record(product, i);
    if (i == chunk.first) {
      std::string_view data = chunk.data;
      if (product.fit()) {
        Hash hash;
        hash.update(plan.data(), plan.size());
        for (size_t j = 0; j < 8; ++j) {
          const auto byte =
              static_cast<unsigned char>(static_cast<uint64_t>(i) >> (8 * j));
          hash.update(&byte, 1);
        }
        data.remove_prefix(64);
        hash.update(data.data(), data.size());
        check(
            boost::hash2::to_string(hash.result()) == chunk.data.substr(0, 64),
            "Fit chunk digest");
      }
      payload.update(data.data(), data.size());
    }
    if (product.fit()) {
      auto decoded = decode(raw);
      validate_fit(decoded, {rows + i * stride, stride}, shapes);
      if (materialized)
        materialized->push_back(decoded);
    } else {
      const auto flags = static_cast<uint8_t>(raw[0]);
      check(flags < 16 and (flags == 0 or cut != 0) and
                ((flags & 4) == 0 or (flags & 1) != 0) and
                ((flags & 8) == 0 or (cut == 12 and (flags & 2) != 0)),
            "Invalid foreground byte");
      kept += (flags & cut) == 0;
      neither += flags == 0;
    }
  }
  check(boost::hash2::to_string(payload.result()) == text(root, "payload"),
        "Product payload");
  if (not product.fit()) {
    check(number(root, "kept") == kept and
              (cut == 0 ? root.at("neither").is_null()
                        : number(root, "neither") == neither),
          "Mask totals");
  }
}

void check_chunks(const Product& product) {
  const std::string suffix = product.fit() ? ".fit" : ".mask";
  for (const auto& entry :
       std::filesystem::directory_iterator(product.directory)) {
    const auto name = entry.path().filename().string();
    if (name.ends_with(suffix)) {
      const auto start = std::stoull(name);
      check(start < product.count and start % product.block == 0 and
                name == std::to_string(start) + suffix,
            "Unexpected product chunk");
    }
  }
}
}  // namespace

struct Lookup::State {
  Catalog catalog;
  size_t count;
  std::shared_ptr<const char> rows;
  std::optional<KdTree> tree;
  std::optional<Product> fits, mask;
  unsigned cut = 0;

  ProductStorage storage{};
  std::vector<Fit> decoded;

  static Limits host_limits() {
#if defined(__linux__)
    if (sizeof(size_t) < 8) {
      return {};
    }
    const long page = ::sysconf(_SC_PAGESIZE);
    std::ifstream maximum("/proc/sys/vm/max_map_count");
    std::ifstream maps("/proc/self/maps");
    std::ifstream memory("/proc/self/statm");
    struct rlimit limit{};
    size_t slots = 0;
    size_t pages = 0;
    if (page <= 0 or not(maximum >> slots) or not(memory >> pages) or
        ::getrlimit(RLIMIT_AS, &limit) != 0) {
      return {};
    }
    std::string line;
    while (std::getline(maps, line)) {
      if (slots > 0) {
        --slots;
      }
    }
    if (maps.bad() or not maps.eof()) {
      return {};
    }
    const auto size = static_cast<size_t>(page);
    const auto used = checked_product(pages, size);
    const size_t available = limit.rlim_cur > used ? limit.rlim_cur - used : 0;
    return {size, std::min<size_t>(4096, slots / 4),
            std::min<size_t>(512 * 1024 * 1024, available / 4)};
#else
    return {};
#endif
  }

  void attach(const Limits* override_limits) {
    // Serialize admission through acquisition so concurrent opens observe
    // each other's maps. No lock during verification or visits.
    static std::mutex mutex;
    const std::lock_guard guard(mutex);
    const auto limits = override_limits ? *override_limits : host_limits();
    if (limits.page == 0) {
      storage.access = ProductAccess::UnknownCapacity;
      return;
    }
    const auto chunks =
        checked_sum(fits ? fits->chunks() : 0, mask ? mask->chunks() : 0);
    const auto bytes = checked_sum(fits ? fits->rounded_bytes(limits.page) : 0,
                                   mask ? mask->rounded_bytes(limits.page) : 0);
    if (chunks > limits.maps or bytes > limits.bytes) {
      storage.access = chunks > limits.maps ? ProductAccess::MapLimit
                                            : ProductAccess::ByteLimit;
      return;
    }
    const auto map = limits.mapper ? limits.mapper : detail::mapping;
    for (auto* product : {&fits, &mask}) {
      if (not *product) {
        continue;
      }
      auto& p = **product;
      p.maps.reserve(p.chunks());
      for (size_t start = 0; start < count; start += p.block) {
        p.maps.push_back(
            map(p.path(start), p.length(std::min(p.block, count - start))));
      }
    }
    storage = {ProductAccess::Mapped, chunks, bytes};
  }

  State(const PinnedDirectory& base,
        const std::optional<PinnedDirectory>& index,
        const std::optional<FitProduct>& photometry,
        const std::optional<MaskProduct>& foreground, const Limits* limits)
      : catalog(base.directory, base.sha256),
        count(std::accumulate(catalog.shell_counts().begin(),
                              catalog.shell_counts().end(), size_t{0})),
        rows((index or photometry or foreground) and
                     !(limits and limits->expected)
                 ? detail::mapping(base.directory / "rows", count * stride)
                 : nullptr) {
    const bool resident = limits && limits->expected != 0;
    if (resident) {
      check(count == limits->expected && count <= 20000000 && index &&
                photometry && !foreground,
            "Resident count or product mismatch");
      const auto seal = read_file(base.directory / "manifest");
      check(detail::hash(seal) == base.sha256 && seal.starts_with("GSC11LE!"),
            "Resident base identity");
      rows = detail::resident_copy(base.directory / "rows", count * stride);
      check(detail::hash({rows.get(), count * stride}) == seal.substr(72, 64),
            "Resident base rows");
    }
    if (index) {
      KdSource source{
          count, catalog.footprint(), base.sha256,
          [data = rows, n = count](size_t i) {
            check(i < n, "KD ordinal");
            const std::string_view row(data.get() + stride * i, stride);
            return KdRow{little<int64_t>(row, 0),
                         {little<double>(row, 8), little<double>(row, 16)}};
          }};
      tree.emplace(index->directory, std::move(source), index->sha256,
                   resident);
    }
    if (not photometry and not foreground) {
      return;
    }
    Hash ids;
    for (size_t i = 0; i < count; ++i) {
      ids.update(rows.get() + stride * i, 8);
    }
    const auto ordered = boost::hash2::to_string(ids.result());
    struct Metadata {
      json::object root;
      std::string plan;
      size_t shapes = 0;
    };
    Metadata fit_info, mask_info;
    const auto open = [&](const PinnedDirectory& input, bool fit,
                          Metadata& info) {
      const auto directory = std::filesystem::absolute(input.directory);
      const auto seal = read_file(directory / "manifest.json");
      check(detail::hash(seal) == input.sha256, "Product pin");
      info.root = detail::metadata(seal);
      const auto& root = info.root;
      info.plan = read_file(directory / "plan.json");
      const auto& bytes = info.plan;
      check(root.size() == (fit ? 3 : 5) and
                text(root, "plan") == detail::hash(bytes) and
                text(root, "ids") == ordered,
            "Product identity");
      const auto plan = detail::metadata(bytes);
      const auto block = number(plan, "block");
      check(block > 0 and block <= (fit ? 32768 : 65536) and
                number(plan, "count") == count and
                text(plan, "base") == base.sha256,
            "Incompatible base or block");
      const Product product{directory, block, fit ? 16u : 1u, count};
      if (fit) {
        info.shapes = fit_plan(plan, photometry->model);
      } else {
        cut = mask_plan(plan, foreground->selection, base, catalog.footprint());
      }
      check_chunks(product);
      return product;
    };
    if (photometry) {
      fits = open(photometry->product, true, fit_info);
    }
    if (foreground) {
      mask = open(foreground->product, false, mask_info);
    }
    if (count > 0) {
      if (resident) {
        check(fits->block == 1024, "Resident D1 block");
        decoded.reserve(count);
        storage.access = ProductAccess::Resident;
      } else if (index) {
        attach(limits);
      } else {
        storage.access = ProductAccess::Sequential;
      }
    }
    if (fits) {
      verify_payload(*fits, fit_info.root, fit_info.plan, rows.get(),
                     fit_info.shapes, 0, resident ? &decoded : nullptr);
    }
    if (mask) {
      verify_payload(*mask, mask_info.root, mask_info.plan, rows.get(), 0, cut);
    }
    if (not index) {
      rows.reset();
    }
  }
};

Lookup::Lookup(const PinnedDirectory& base,
               const std::optional<PinnedDirectory>& index,
               const std::optional<FitProduct>& fits,
               const std::optional<MaskProduct>& mask)
    : Lookup(base, index, fits, mask, nullptr) {}

Lookup::Lookup(const PinnedDirectory& base,
               const std::optional<PinnedDirectory>& index,
               const std::optional<FitProduct>& fits,
               const std::optional<MaskProduct>& mask, const Limits* limits)
    : state_(std::make_shared<State>(base, index, fits, mask, limits)) {}

Lookup Lookup::resident(const PinnedDirectory& base,
                        const PinnedDirectory& index, const FitProduct& fits,
                        size_t expected) {
  check(expected > 0 && expected <= 20000000 && fits.model == FitModel::D1,
        "Invalid resident count or model");
  Limits limits{};
  limits.expected = expected;
  return Lookup(base, index, fits, std::nullopt, &limits);
}
size_t Lookup::size() const { return state_->count; }
Star Lookup::at(size_t i) const {
  const auto& s = *state_;
  check(i < s.decoded.size(), "Invalid resident ordinal");
  auto row = observation({s.rows.get() + i * stride, stride});
  double g = g_rate(row);
  return {i,
          row,
          Membership::Inside,
          g,
          state_of(row, g),
          s.decoded[i],
          std::nullopt,
          true};
}
size_t Lookup::candidates(Cone cone,
                          const std::function<bool(size_t)>& emit) const {
  check(state_->tree.has_value(), "No KD tree");
  return state_->tree->candidates(cone, emit).candidates;
}
ProductStorage Lookup::storage() const { return state_->storage; }

bool Star::unity_available(ColorMode mode) const {
  return fit and (fit->status == 1 or
                  (mode == ColorMode::Preview and fit->status == 2));
}

bool Star::fit_failed() const {
  return fit and fit->status == 0 and std::isfinite(g);
}

LookupStats Lookup::visit(Cone cone,
                          const std::function<bool(const Star&)>& emit) const {
  const auto& s = *state_;
  LookupStats stats;
  Chunk fits, mask;
  const auto deliver = [&](size_t i, const Observation& row, Membership m) {
    const double g = g_rate(row);
    Star star{i, row, m, g, state_of(row, g), std::nullopt, std::nullopt, true};
    if (s.fits) {
      star.fit =
          s.decoded.empty() ? decode(fits.record(*s.fits, i)) : s.decoded.at(i);
    }
    if (s.mask) {
      star.mask = static_cast<uint8_t>(mask.record(*s.mask, i)[0]);
      star.selected = (*star.mask & s.cut) == 0;
    }
    if (m == Membership::Inside) {
      ++stats.inside;
      stats.selected_inside += star.selected;
    } else {
      ++stats.unresolved;
      stats.selected_unresolved += star.selected;
    }
    stats.cancelled = not emit(star);
    return not stats.cancelled;
  };
  if (s.tree) {
    stats.coverage =
        s.tree
            ->visit(cone,
                    [&](Match match, Membership m) {
                      check(match.original_row < s.count, "Invalid KD hit");
                      const auto row = observation(
                          {s.rows.get() + match.original_row * stride, stride});
                      check(match.source_id == row.source_id,
                            "Wrong KD source");
                      return deliver(match.original_row, row, m);
                    })
            .coverage;
  } else {
    stats.coverage = s.catalog.visit_indexed(cone, deliver).coverage;
  }
  stats.product_bytes = checked_sum(fits.bytes, mask.bytes);
  stats.product_reads = fits.reads + mask.reads;
  stats.logical_bytes = (stats.inside + stats.unresolved) *
                        ((s.fits ? 16u : 0u) + (s.mask ? 1u : 0u));
  return stats;
}
}  // namespace star_catalog
