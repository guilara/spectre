// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <fstream>
#include <future>
#include <iostream>
#include <set>
#include "IO/StarCatalog/Resident.hpp"
using namespace star_catalog;
using Clock = std::chrono::steady_clock;
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Resident regression");
}
template <class F>
void reject(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return;
  }
  check(false);
}
int main(int argc, char** argv) try {
  if (argc == 1) {
    check(Resident::required(19474958, 20000000) == 5210644560);
    reject([] { Resident::required(size_t(-1), 1); });
    reject([] { Resident::inspect("missing", "unknown"); });
    return 0;
  }
  check(argc == 3);
  std::filesystem::path root = argv[1];
  std::vector<Component> parts;
  for (std::string key : {"A", "E"}) {
    auto pin = [&](std::string kind) {
      std::string value;
      std::ifstream(root / (key + "." + kind + ".pin")) >> value;
      return value;
    };
    parts.push_back({{root / ("new" + key), pin("base")},
                     {root / (key + ".tree"), pin("tree")},
                     {root / (key + ".fit"), pin("fit")},
                     key == "A" ? 1099UL : 668UL});
  }
  auto bytes = Resident::required(1099, 668);
  reject([] { Resident::required(size_t(-1), 1); });
  reject([&] { Resident v(parts, argv[2], bytes - 1); });
  auto bad = parts;
  bad[1].index = parts[0].index;
  reject([&] { Resident v(bad, argv[2], bytes); });
  auto start = Clock::now();
  Resident view(parts, argv[2], bytes);
  auto log = [&](auto name) {
    std::cout << name << " "
              << std::chrono::duration<double>(Clock::now() - start).count()
              << " s\n";
    start = Clock::now();
  };
  std::cout << "managed " << bytes << "\n";
  log("open");
  Cone all{{0, 0}, 180};
  auto query = [&] {
    size_t n = 0;
    check(view.visit(all, 1767, [&](size_t, const Star&) {
      ++n;
      return true;
    }));
    check(n == 1767);
  };
  query();
  log("first");
  query();
  log("repeat");
  auto other = std::async(std::launch::async, [&] {
    for (int j = 0; j < 10; ++j)
      query();
  });
  for (int j = 0; j < 10; ++j)
    query();
  other.get();
  check(!view.visit(all, 1, [](size_t, const Star&) { return false; }));
  reject(
      [&] { view.visit(all, 1766, [](size_t, const Star&) { return true; }); });
  for (size_t i = 0; i < 2; ++i) {
    auto& c = parts[i];
    auto& pop = view.population(i);
    Lookup native(c.base, c.index, FitProduct{c.fits, FitModel::D1});
    check(pop.storage().access == ProductAccess::Resident);
    auto center = pop.at(0).observation.position;
    std::vector<Cone> cones{all,
                            {{359.999, 0}, .1},
                            {{0, 90}, .01},
                            {{0, -90}, .01},
                            {{81.28, -57.78}, .15},
                            {center, 0},
                            {center, .01}};
    for (double r : {12., std::nextafter(12., 0.), std::nextafter(12., 13.)})
      cones.push_back({{81.28, -69.78}, r});
    for (auto cone : cones) {
      std::vector<Star> ref;
      native.visit(cone, [&](const Star& s) {
        ref.push_back(s);
        return true;
      });
      size_t k = 0;
      std::set<size_t> ordinals, candidates;
      pop.candidates(cone, [&](size_t j) {
        candidates.insert(j);
        return true;
      });
      auto stats = pop.visit(cone, [&](const Star& s) {
        const auto& r = ref.at(k++);
        auto j = s.original_row;
        check(j == r.original_row &&
              s.observation.source_id == r.observation.source_id &&
              s.membership == r.membership && s.g_state == r.g_state &&
              s.observation.position.ra == r.observation.position.ra &&
              s.observation.position.dec == r.observation.position.dec &&
              s.fit && r.fit && !std::memcmp(&*s.fit, &*r.fit, sizeof(Fit)) &&
              candidates.count(j) && ordinals.insert(j).second);
        check(s.membership ==
              classify(s.observation.position, cone).membership);
        return true;
      });
      check(stats.product_reads == 0 && stats.product_bytes == 0 &&
            k == ref.size());
      for (size_t j = 0; j < c.count; ++j)
        check(
            ordinals.count(j) ==
            size_t(classify(pop.at(j).observation.position, cone).membership !=
                   Membership::Outside));
    }
    std::cout << c.count << " rows, " << cones.size()
              << " cones, zero resident product reads\n";
  }
  log("comparisons");
  return 0;
} catch (const std::exception& e) {
  std::cerr << e.what() << "\n";
  return 1;
}
