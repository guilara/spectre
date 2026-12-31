// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Catalog.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <boost/hash2/sha2.hpp>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <istream>
#include <limits>
#include <stdexcept>
#include <string_view>

namespace star_catalog {
namespace {
namespace fs = std::filesystem;
using Hash = boost::hash2::sha2_256;
using Clock = std::chrono::steady_clock;
constexpr size_t stride = 56;
constexpr std::string_view import_magic = "GSC11LE!";
constexpr size_t location_bytes = 9;
constexpr size_t max_stripes = 1024;
constexpr std::string_view magic = "GSC10LE!";
static_assert(sizeof(size_t) >= 8);

void check(bool ok, const char* message) {
  if (not ok) {
    throw std::runtime_error(message);
  }
}

template <typename T>
std::string pack(T value) {
  auto bits = std::bit_cast<std::array<unsigned char, sizeof(T)>>(value);
  if constexpr (std::endian::native == std::endian::big) {
    std::reverse(bits.begin(), bits.end());
  }
  return std::string(bits.begin(), bits.end());
}

template <typename T>
T take(std::string_view& bytes) {
  std::array<unsigned char, sizeof(T)> bits{};
  check(bytes.size() >= bits.size(), "Short field");
  std::copy_n(bytes.begin(), bits.size(), bits.begin());
  bytes.remove_prefix(bits.size());
  if constexpr (std::endian::native == std::endian::big) {
    std::reverse(bits.begin(), bits.end());
  }
  return std::bit_cast<T>(bits);
}

std::string encode(const Observation& r) {
  return pack(r.source_id) + pack(r.position.ra) + pack(r.position.dec) +
         pack(r.magnitude) + pack(r.flux[0]) + pack(r.flux[1]) +
         pack(r.flux[2]) + pack(r.g_origin) + pack(r.colour_origin) +
         pack(r.nulls);
}

std::ifstream input(const fs::path& path, size_t length) {
  check(fs::is_regular_file(fs::symlink_status(path)) and
            fs::file_size(path) == length,
        "Missing or wrong length");
  std::ifstream file(path, std::ios::binary);
  file.exceptions(std::ios::failbit | std::ios::badbit);
  return file;
}

std::string read_bytes(std::ifstream& in, size_t n) {
  std::string data(n, '\0');
  in.read(data.data(), static_cast<std::streamsize>(n));
  return data;
}

std::string digest(std::string_view bytes) {
  Hash state;
  state.update(bytes.data(), bytes.size());
  return boost::hash2::to_string(state.result());
}

struct Run {
  fs::path path;
  size_t bytes;
  std::string hash;
};

class Writer {
 public:
  explicit Writer(const fs::path& path)
      : path_(path), out_(path, std::ios::binary) {
    out_.exceptions(std::ios::failbit | std::ios::badbit);
  }
  void append(std::string_view bytes) {
    out_ << bytes;
    hash_.update(bytes.data(), bytes.size());
    size_ += bytes.size();
  }
  Run finish() {
    out_.close();
    return {path_, size_, boost::hash2::to_string(hash_.result())};
  }

 private:
  fs::path path_;
  std::ofstream out_;
  Hash hash_{};
  size_t size_ = 0;
};

struct Cursor {
  std::ifstream stream;
  const Run& run;
  size_t left;
  Hash state{};
  std::string row{};
  int64_t id = -1;

  void advance(size_t width) {
    if (left == 0) {
      check(boost::hash2::to_string(state.result()) == run.hash, "Damaged run");
      row.clear();
      return;
    }
    row = read_bytes(stream, width);
    state.update(row.data(), row.size());
    std::string_view data = row;
    id = take<int64_t>(data);
    left -= width;
  }
};

Run merge(const fs::path& path, const std::vector<Run>& runs, size_t begin,
          size_t end, size_t width) {
  Writer out(path);
  std::vector<Cursor> inputs;
  inputs.reserve(end - begin);
  for (size_t i = begin; i < end; ++i) {
    const auto& r = runs[i];
    inputs.push_back({input(r.path, r.bytes), r, r.bytes});
    inputs.back().advance(width);
  }
  int64_t previous = -1;
  while (true) {
    Cursor* best = nullptr;
    for (auto& c : inputs) {
      if (not c.row.empty() and (best == nullptr or c.id < best->id)) {
        best = &c;
      }
    }
    if (best == nullptr) {
      return out.finish();
    }
    check(best->id > previous, "Duplicate global ID");
    previous = best->id;
    out.append(best->row);
    best->advance(width);
  }
}

std::string entry(size_t first, std::string_view bytes) {
  double low = 90;
  double high = -90;
  while (not bytes.empty()) {
    auto field = bytes.substr(16);
    const double dec = take<double>(field);
    low = std::min(low, dec);
    high = std::max(high, dec);
    bytes.remove_prefix(stride);
  }
  return pack<uint64_t>(first * stride) + pack(low) + pack(high);
}

std::string cone_bytes(Cone c) {
  return pack(c.center.ra) + pack(c.center.dec) + pack(c.radius);
}

struct Header {
  size_t rows;
  size_t block;
  Cone cone;
  std::vector<size_t> counts;
};

// Recompute every index entry before trusting even a single pruning bound.
Header verify(const fs::path& root, const fs::path& seal,
              const std::string& pin) {
  check(fs::is_regular_file(fs::symlink_status(seal)) and
            fs::file_size(seal) <= 75000,
        "Invalid manifest file");
  auto file = input(seal, fs::file_size(seal));
  const auto data = read_bytes(file, fs::file_size(seal));
  const bool imported = data.starts_with(import_magic);
  check(digest(data) == pin and (imported or data.starts_with(magic)),
        "Manifest identity");
  std::string_view meta = data;
  meta.remove_prefix(magic.size());
  const auto n = take<uint64_t>(meta);
  const auto b = take<uint64_t>(meta);
  const auto h = take<uint64_t>(meta);
  const auto p = take<uint64_t>(meta);
  const auto l = take<uint64_t>(meta);
  check(b > 0 and b <= max_rows and h > 0 and h <= 32 and l > 0 and l <= 128 and
            (imported ? (p == 0 and h == 1 and n > 0 and
                         n <= max_stripes * max_rows and
                         data.size() == 200 + l + 16 + 128)
                      : (p > 0 and p <= max_stripes and n <= p * max_rows and
                         data.size() == 200 + l + 16 * h + 72 * p)),
        "Invalid dimensions");
  Cone cone{{take<double>(meta), take<double>(meta)}, take<double>(meta)};
  validate(cone);
  check(cone.radius > 0, "Empty footprint");
  const auto hashes = meta.substr(0, 128);
  meta.remove_prefix(128);
  check(meta.substr(0, l).find_first_not_of(
            "0123456789abcdefghijklmnopqrstuvwxyz"
            "ABCDEFGHIJKLMNOPQRSTUVWXYZ_.-") == std::string_view::npos,
        "Invalid revision");
  meta.remove_prefix(l);
  std::vector<double> limits;
  std::vector<size_t> counts;
  for (size_t i = 0; i < h; ++i) {
    const double high = take<double>(meta);
    check(high > (limits.empty() ? -100. : limits.back()) and high < 100,
          "Shell order");
    limits.push_back(high);
    counts.push_back(take<uint64_t>(meta));
  }
  double lower = 0;
  for (size_t i = 0; i < p; ++i) {
    const double upper = take<double>(meta);
    check(upper > lower and upper <= 360 and
              meta.substr(0, 64).find_first_not_of("0123456789abcdef") ==
                  std::string_view::npos,
          "Stripe metadata");
    lower = upper;
    meta.remove_prefix(64);
  }
  if (imported) {
    // Bind the exact import description and each sorted row's parent locator.
    const auto size = fs::file_size(root / "import.json");
    check(size > 0 and size <= (4u << 20), "Invalid import length");
    auto description = input(root / "import.json", size);
    auto locations = input(root / "locations", n * location_bytes);
    Hash mapping;
    for (size_t i = 0; i < n; i += max_rows) {
      const auto bytes =
          read_bytes(locations, location_bytes * std::min(n - i, max_rows));
      mapping.update(bytes.data(), bytes.size());
    }
    check(meta == digest(read_bytes(description, size)) +
                      boost::hash2::to_string(mapping.result()),
          "Import provenance mismatch");
  } else {
    check(lower == 360, "Missing stripe");
  }
  auto rows = input(root / "rows", n * stride);
  auto index = input(root / "index", 24 * ((n + b - 1) / b));
  Hash row_hash, index_hash;
  int64_t previous = -1;
  std::vector<size_t> actual(h);
  for (size_t first = 0; first < n; first += b) {
    const auto bytes = read_bytes(rows, stride * std::min(b, n - first));
    const auto bounds = read_bytes(index, 24);
    check(bounds == entry(first, bytes), "Index mismatch");
    row_hash.update(bytes.data(), bytes.size());
    index_hash.update(bounds.data(), bounds.size());
    std::string_view rest = bytes;
    while (not rest.empty()) {
      const auto row = detail::decode_observation(
          rest.substr(0, stride), cone,
          -std::numeric_limits<double>::infinity(), limits.back());
      check(row.source_id > previous, "Invalid ID order");
      previous = row.source_id;
      ++actual[std::upper_bound(limits.begin(), limits.end(), row.magnitude) -
               limits.begin()];
      rest.remove_prefix(stride);
    }
  }
  check(actual == counts, "Shell totals");
  check(boost::hash2::to_string(row_hash.result()) +
                boost::hash2::to_string(index_hash.result()) ==
            hashes,
        "Payload digest");
  return {n, b, cone, counts};
}
BuildResult finish_catalog(const fs::path& root, std::vector<Run> runs,
                           size_t total, size_t block, size_t fan,
                           size_t stripe_count, const std::string& revision,
                           const std::string& cone,
                           const std::vector<double>& limits,
                           const std::vector<size_t>& counts,
                           std::string provenance) {
  const auto merge_start = Clock::now();
  const bool imported = stripe_count == 0;
  const size_t width = imported ? stride + location_bytes : stride;
  size_t serial = 0;
  const auto temp = [&]() {
    return root / ("merged" + std::to_string(serial++));
  };
  size_t peak = total * width;
  const size_t inputs = std::min(fan, runs.size());
  while (runs.size() > 1) {
    std::vector<Run> next;
    for (size_t i = 0; i < runs.size(); i += fan) {
      const size_t end = std::min(i + fan, runs.size());
      next.push_back(merge(temp(), runs, i, end, width));
      peak = std::max(peak, total * width + next.back().bytes);
      for (size_t j = i; j < end; ++j) {
        fs::remove(runs[j].path);
      }
    }
    runs = std::move(next);
  }
  auto final = runs.front();
  if (imported) {
    auto combined = input(final.path, total * width);
    Writer rows_out(root / "rows"), locations(root / "locations");
    Hash combined_hash;
    for (size_t i = 0; i < total; ++i) {
      const auto record = read_bytes(combined, width);
      combined_hash.update(record.data(), record.size());
      rows_out.append(std::string_view(record).substr(0, stride));
      locations.append(std::string_view(record).substr(stride));
    }
    check(boost::hash2::to_string(combined_hash.result()) == final.hash,
          "Damaged final run");
    combined.close();
    fs::remove(final.path);
    peak = std::max(peak, 2 * total * width);
    final = rows_out.finish();
    provenance += locations.finish().hash;
  } else {
    fs::rename(final.path, root / "rows");
  }
  auto rows = input(root / "rows", total * stride);
  Writer index(root / "index");
  for (size_t first = 0; first < total; first += block) {
    index.append(entry(
        first, read_bytes(rows, stride * std::min(block, total - first))));
  }
  rows.close();
  std::string manifest =
      std::string(imported ? import_magic : magic) + pack<uint64_t>(total) +
      pack<uint64_t>(block) + pack<uint64_t>(counts.size()) +
      pack<uint64_t>(stripe_count) + pack<uint64_t>(revision.size()) + cone +
      final.hash + index.finish().hash + revision;
  for (size_t i = 0; i < counts.size(); ++i) {
    manifest += pack(limits[i]) + pack<uint64_t>(counts[i]);
  }
  manifest += provenance;
  Writer pending(root / "pending");
  pending.append(manifest);
  const auto seal = pending.finish();
  const auto start = Clock::now();
  verify(root, seal.path, seal.hash);
  const std::chrono::duration<double> elapsed = Clock::now() - start;
  fs::rename(seal.path, root / "manifest");
  return {
      seal.hash, elapsed.count(),
      peak,      inputs,
      0,         std::chrono::duration<double>(start - merge_start).count()};
}

}  // namespace

BuildResult build_catalog(const fs::path& root, std::vector<Stripe> stripes,
                          size_t expected_count, size_t block, size_t fan) {
  check(not stripes.empty() and stripes.size() == expected_count and
            stripes.size() <= max_stripes and fan >= 2 and fan <= 32 and
            block > 0 and block <= max_rows,
        "Unsupported plan");
  for (const auto& s : stripes) {
    check(s.lower >= 0 and s.upper <= 360 and s.lower < s.upper,
          "Stripe limits");
  }
  std::sort(stripes.begin(), stripes.end(),
            [](const Stripe& x, const Stripe& y) { return x.lower < y.lower; });
  double lower = 0;
  std::string provenance;
  for (const auto& s : stripes) {
    check(s.lower == lower, "Gap or overlap");
    check(s.sha256.size() == 64, "Receipt pin length");
    lower = s.upper;
    provenance += pack(s.upper) + s.sha256;
  }
  check(lower == 360, "Incomplete coverage");
  check(fs::create_directory(root), "Destination exists");
  std::vector<Run> runs;
  size_t serial = 0;
  const auto temp = [&]() { return root / ("run" + std::to_string(serial++)); };
  std::string revision, cone;
  std::vector<double> limits;
  std::vector<size_t> counts;
  size_t total = 0;
  for (const auto& s : stripes) {
    auto unit = read_observations(s.receipt, s.cache, s.sha256);
    if (runs.empty()) {
      revision = unit.revision;
      cone = cone_bytes(unit.footprint);
      limits = unit.exclusive_limits;
      counts.resize(limits.size());
    }
    check(revision == unit.revision and cone == cone_bytes(unit.footprint) and
              limits == unit.exclusive_limits,
          "Mixed plans");
    for (size_t i = 0; i < counts.size(); ++i) {
      counts[i] += unit.shell_counts[i];
    }
    total += unit.rows.size();
    std::sort(unit.rows.begin(), unit.rows.end(),
              [](const Observation& x, const Observation& y) {
                return x.source_id < y.source_id;
              });
    Writer run(temp());
    for (const auto& row : unit.rows) {
      check(row.position.ra >= s.lower and row.position.ra < s.upper,
            "Wrong stripe");
      run.append(encode(row));
    }
    runs.push_back(run.finish());
  }
  return finish_catalog(root, std::move(runs), total, block, fan,
                        stripes.size(), revision, cone, limits, counts,
                        provenance);
}

BuildResult import_catalog(const fs::path& root, std::istream& stream,
                           size_t total, size_t chunk, size_t fan,
                           const std::string& description_pin) {
  check(total > 0 and total <= max_stripes * max_rows and chunk > 0 and
            chunk <= max_rows and fan >= 2 and fan <= 32,
        "Unsupported import");
  check(fs::is_directory(root) and not fs::is_symlink(root),
        "Expected private import directory");
  for (const auto& entry : fs::directory_iterator(root)) {
    check(entry.path().filename() == "import.json" and not entry.is_symlink(),
          "Import directory in use");
  }
  const auto size = fs::file_size(root / "import.json");
  check(size > 0 and size <= (4u << 20), "Invalid import length");
  auto description = input(root / "import.json", size);
  check(digest(read_bytes(description, size)) == description_pin,
        "Import description mismatch");
  const auto width = stride + location_bytes;
  double sorting = 0;
  std::vector<Run> runs;
  for (size_t first = 0; first < total; first += chunk) {
    const auto count = std::min(chunk, total - first);
    std::string bytes(count * width, '\0');
    check(static_cast<bool>(stream.read(bytes.data(), bytes.size())),
          "Truncated input");
    const auto begin = Clock::now();
    std::vector<std::pair<int64_t, size_t>> keys;
    for (size_t i = 0; i < count; ++i) {
      auto view = std::string_view(bytes).substr(i * width, width);
      keys.emplace_back(take<int64_t>(view), i);
    }
    std::sort(keys.begin(), keys.end());
    Writer writer(root / ("run" + std::to_string(runs.size())));
    int64_t previous = -1;
    for (const auto& [id, i] : keys) {
      check(id > previous, "Duplicate or invalid ID");
      previous = id;
      writer.append(std::string_view(bytes).substr(i * width, width));
    }
    runs.push_back(writer.finish());
    sorting += std::chrono::duration<double>(Clock::now() - begin).count();
  }
  check(stream.peek() == std::istream::traits_type::eof() and not stream.bad(),
        "Trailing input");
  auto result = finish_catalog(
      root, std::move(runs), total, 256, fan, 0, "GaiaDR4-import-v1",
      cone_bytes({{0., 0.}, 180.}), {99.0}, {total}, description_pin);
  result.sorting_seconds = sorting;
  return result;
}

Catalog::Catalog(const fs::path& directory, const std::string& pin)
    : root_(fs::absolute(directory)) {
  const auto header = verify(root_, root_ / "manifest", pin);
  footprint_ = header.cone;
  counts_ = header.counts;
  rows_ = header.rows;
  block_ = header.block;
}

QueryStats Catalog::visit(
    Cone cone,
    const std::function<void(const Observation&, Membership)>& visitor) const {
  return visit_indexed(cone, [&](size_t, const Observation& row, Membership m) {
    visitor(row, m);
    return true;
  });
}

QueryStats Catalog::visit_indexed(
    Cone cone,
    const std::function<bool(size_t, const Observation&, Membership)>& visitor)
    const {
  const auto [low, high] = declination_bounds(cone);
  QueryStats stats{ConeIndex({}, footprint_).lookup(cone).coverage, 0, 0, 0};
  auto rows = input(root_ / "rows", rows_ * stride);
  auto index = input(root_ / "index", 24 * ((rows_ + block_ - 1) / block_));
  for (size_t first = 0; first < rows_; first += block_) {
    const auto bounds = read_bytes(index, 24);
    std::string_view fields = bounds;
    const auto offset = take<uint64_t>(fields);
    const double min_dec = take<double>(fields);
    const double max_dec = take<double>(fields);
    if (min_dec > high or max_dec < low) {
      continue;
    }
    ++stats.blocks;
    rows.seekg(static_cast<std::streamoff>(offset));
    const auto bytes =
        read_bytes(rows, stride * std::min(block_, rows_ - first));
    std::string_view rest = bytes;
    size_t ordinal = first;
    while (not rest.empty()) {
      const auto index_in_base = ordinal++;
      const auto row =
          detail::decode_observation(rest.substr(0, stride), {{0, 0}, 180},
                                     -std::numeric_limits<double>::infinity(),
                                     std::numeric_limits<double>::infinity());
      rest.remove_prefix(stride);
      if (row.position.dec < low or row.position.dec > high) {
        continue;
      }
      ++stats.candidates;
      const auto decision = classify(row.position, cone);
      stats.fallbacks += decision.used_fallback;
      if (decision.membership != Membership::Outside) {
        if (not visitor(index_in_base, row, decision.membership)) {
          return stats;
        }
      }
    }
  }
  return stats;
}
}  // namespace star_catalog
