// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Lookup.hpp"

#include <bit>
#include <cstdio>
#include <future>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "IO/StarCatalog/CatalogIo.hpp"

namespace {
using namespace star_catalog;

void check(bool ok) {
  if (not ok) {
    throw std::runtime_error("Lookup regression");
  }
}

void print(const Star& star) {
  const auto& r = star.observation;
  std::ostringstream out;
  out << star.original_row << ' ' << r.source_id << ' '
      << std::bit_cast<uint64_t>(r.position.ra) << ' '
      << std::bit_cast<uint64_t>(r.position.dec) << ' '
      << std::bit_cast<uint32_t>(r.magnitude);
  for (const double rate : r.flux) {
    out << ' ' << std::bit_cast<uint64_t>(rate);
  }
  out << ' ' << +r.g_origin << ' ' << +r.colour_origin << ' ' << r.nulls << ' '
      << static_cast<int>(star.membership) << ' '
      << static_cast<int>(star.g_state) << ' ' << std::setprecision(17)
      << star.g << ' ' << (star.mask ? +*star.mask : -1) << ' ' << star.selected
      << ' ' << star.unity_available() << ' '
      << star.unity_available(ColorMode::Preview) << ' ' << star.fit_failed();
  if (star.fit) {
    const auto& f = *star.fit;
    out << ' ' << std::bit_cast<uint32_t>(f.log_amplitude) << ' ' << f.shape
        << ' ' << +f.status << ' ' << +f.flags << ' ' << f.residual << ' '
        << f.excess << ' ' << f.id_check;
  }
  std::puts(out.str().c_str());
}

void exercise(const Lookup& reader, const Lookup& second) {
  const Cone all{{0., 0.}, 180.};
  auto collect = [&](const Lookup& source) {
    std::vector<int64_t> result;
    auto work = source.visit(all, [&](const Star& star) {
      result.push_back(star.observation.source_id);
      return true;
    });
    check(not work.cancelled and work.inside == result.size());
    return result;
  };
  const auto serial = collect(reader);
  const Lookup shared = reader;
  std::optional<Star> saved;
  const auto stopped = shared.visit(all, [&](const Star& star) {
    saved = star;
    return false;
  });
  check(stopped.cancelled == not serial.empty());
  check(collect(shared) == serial);
  if (not serial.empty()) {
    check(saved.has_value() and saved->observation.source_id == serial.front());
  }
  for (const auto* other : {&reader, &second}) {
    auto parallel = std::async(std::launch::async, collect, std::cref(*other));
    check(collect(reader) == serial);
    check(parallel.get() == serial);
  }
  if (not serial.empty()) {
    auto work = reader.visit(all, [](const Star&) { return false; });
    check(work.cancelled and work.inside == 1);
    try {
      reader.visit(all, [](const Star&) -> bool { throw 1; });
      check(false);
    } catch (int code) {
      check(code == 1);
    }
    check(collect(reader) == serial);
  }
}
}  // namespace

namespace star_catalog {
struct LookupTest {
  static Lookup open(const PinnedDirectory& base,
                     const std::optional<PinnedDirectory>& index,
                     const std::optional<FitProduct>& fits,
                     const std::optional<MaskProduct>& mask,
                     const std::string& mode) {
    if (mode.empty()) {
      return Lookup(base, index, fits, mask);
    }
    Lookup::Limits limits{4096, 4096, 512 * 1024 * 1024};
    auto expected = ProductAccess::Mapped;
    if (mode == "read") {
      limits.maps = 0;
      expected = ProductAccess::MapLimit;
    } else if (mode == "unknown") {
      limits.page = 0;
      expected = ProductAccess::UnknownCapacity;
    } else if (mode == "overflow") {
      limits.page = std::numeric_limits<size_t>::max();
    } else if (mode == "fail") {
      static std::weak_ptr<const char> first;
      limits.mapper = [](const std::filesystem::path& path, size_t size) {
        if (not first.expired()) {
          throw std::runtime_error("Injected mapping failure");
        }
        auto ptr = detail::mapping(path, size);
        first = ptr;
        return ptr;
      };
      try {
        Lookup unexpected(base, index, fits, mask, &limits);
      } catch (const std::runtime_error&) {
        check(first.expired());
        throw;
      }
      check(false);
    } else if (mode != "map") {
      // 19 rows at 7/9 records per chunk need six 4 KiB pages.
      limits.maps = 6;
      limits.bytes = 6 * limits.page;
      if (mode == "slots") {
        --limits.maps;
        expected = ProductAccess::MapLimit;
      } else if (mode == "bytes") {
        --limits.bytes;
        expected = ProductAccess::ByteLimit;
      } else {
        check(mode == "exact");
      }
    }
    const Lookup result(base, index, fits, mask, &limits);
    check(result.storage().access == expected);
    return result;
  }
};
}  // namespace star_catalog

int main(int argc, char** argv) try {
  using namespace star_catalog;
  check(argc == 11 or argc == 12);
  const PinnedDirectory base{argv[1], argv[2]};
  std::optional<PinnedDirectory> index;
  std::optional<FitProduct> fits;
  std::optional<MaskProduct> mask;
  if (std::string(argv[3]) != "-") {
    index = PinnedDirectory{argv[3], argv[4]};
  }
  if (std::string(argv[5]) != "-") {
    fits = FitProduct{
        {argv[5], argv[6]},
        std::string(argv[7]) == "D1" ? FitModel::D1 : FitModel::Synthetic};
  }
  if (std::string(argv[8]) != "-") {
    const std::string policy = argv[10];
    mask = MaskProduct{{argv[8], argv[9]},
                       policy == "Original"       ? Selection::Original
                       : policy == "Conservative" ? Selection::Conservative
                                                  : Selection::HighContrast};
  }
  const auto open = [&]() {
    return LookupTest::open(base, index, fits, mask,
                            argc == 11 ? "" : argv[11]);
  };
  const auto reader = open();
  const auto info = reader.storage();
  exercise(reader, open());
  check((info.access == ProductAccess::Mapped) == (info.mappings > 0));
  check((info.mappings > 0) == (info.mapped_bytes > 0));
  Cone q{};
  while (std::scanf("%lf %lf %lf", &q.center.ra, &q.center.dec, &q.radius) ==
         3) {
    const auto stats = reader.visit(q, [](const Star& star) {
      print(star);
      return true;
    });
    std::printf("end %d %zu %zu %zu %zu %zu %zu %zu %zu %zu\n",
                static_cast<int>(stats.coverage), stats.inside,
                stats.unresolved, stats.selected_inside,
                stats.selected_unresolved, stats.product_bytes,
                stats.product_reads, stats.logical_bytes, info.mappings,
                info.mapped_bytes);
  }
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
