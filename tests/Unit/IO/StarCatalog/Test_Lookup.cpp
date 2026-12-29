// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Lookup.hpp"

#include <bit>
#include <cstdio>
#include <future>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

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

void exercise(const Lookup& reader) {
  const Cone all{{0., 0.}, 180.};
  auto collect = [&]() {
    std::vector<int64_t> result;
    auto work = reader.visit(all, [&](const Star& star) {
      result.push_back(star.observation.source_id);
      return true;
    });
    check(not work.cancelled and work.inside == result.size());
    return result;
  };
  auto parallel = std::async(std::launch::async, collect);
  auto serial = collect();
  check(parallel.get() == serial);
  if (not serial.empty()) {
    auto work = reader.visit(all, [](const Star&) { return false; });
    check(work.cancelled and work.inside == 1);
    try {
      reader.visit(all, [](const Star&) -> bool { throw 1; });
      check(false);
    } catch (int code) {
      check(code == 1);
    }
    check(collect() == serial);
  }
}
}  // namespace

int main(int argc, char** argv) try {
  using namespace star_catalog;
  check(argc == 11);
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
  const Lookup reader(base, index, fits, mask);
  exercise(reader);
  Cone q{};
  while (std::scanf("%lf %lf %lf", &q.center.ra, &q.center.dec, &q.radius) ==
         3) {
    const auto stats = reader.visit(q, [](const Star& star) {
      print(star);
      return true;
    });
    std::printf("end %d %zu %zu %zu %zu %zu\n",
                static_cast<int>(stats.coverage), stats.inside,
                stats.unresolved, stats.selected_inside,
                stats.selected_unresolved, stats.product_bytes);
  }
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 1;
}
