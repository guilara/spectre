// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/SphericalGeometry.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace {
using namespace star_catalog;
void check(bool value) {
  if (not value) {
    throw std::runtime_error("Spherical classification mismatch");
  }
}
}  // namespace

int main() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const detail::PreparedCone small({{0, -0.}, 1.});
  check(small.filter({0, 0}) == Membership::Inside);
  check(small.filter({0, 2}) == Membership::Outside);
  check(small.filter({0.9, 0.9}) == Membership::Outside);
  check(not small.filter({359, 0}));
  check(not small.filter({1, 0}));
  check(not small.filter({std::nextafter(1., 0.), 0}));
  check(not small.filter({std::nextafter(1., 2.), 0}));
  check(not small.filter({0.999999, 0}, false));
  check(small.filter({0.999999, 0}) == Membership::Inside);
  check(not small.filter({0.8, 0.60001}, false));
  check(small.filter({0.8, 0.60001}) == Membership::Inside);
  check(small.filter({0.8, 0.6001}) == Membership::Outside);
  check(not detail::PreparedCone({{0, 0}, 90}).filter({90, 30}));
  const Cone tiny{{0, 0}, 1.e-44};
  const Direction near{1.e-44, 1.e-44};
  check(not detail::PreparedCone(tiny).filter(near));
  check(classify(near, tiny).membership == Membership::Unresolved);
  try {
    const detail::PreparedCone invalid({{0, 0}, nan});
    check(false);
  } catch (const std::invalid_argument&) {
  }
  for (const Cone bad : {Cone{{360, 0}, 1}, Cone{{-1, 0}, 1}, Cone{{0, 91}, 1},
                         Cone{{0, -91}, 1}, Cone{{0, nan}, 0},
                         Cone{{0, 0}, 181}, Cone{{0, 0}, -1}}) {
    try {
      classify({0, 0}, bad);
      check(false);
    } catch (const std::invalid_argument&) {
    }
  }
  try {
    classify({nan, 0}, {{0, 0}, 180});
    check(false);
  } catch (const std::invalid_argument&) {
  }
  check(classify({0, 0}, {{0, 0}, 0}).membership == Membership::Inside);
  check(classify({1, 0}, {{0, 0}, 0}).membership == Membership::Outside);
  check(classify({90, 30}, {{0, 0}, 90}).membership == Membership::Unresolved);
  check(classify({0, 0}, {{1, 0}, 30}).used_fallback == false);
  check(classify({0, 0}, {{1, 0}, 30}, true).used_fallback);
  std::printf("digits %d %d\n", std::numeric_limits<double>::digits,
              std::numeric_limits<long double>::digits);
  Direction p{};
  Cone c{};
  while (std::scanf("%lf%lf%lf%lf%lf", &p.ra, &p.dec, &c.center.ra,
                    &c.center.dec, &c.radius) == 5) {
    for (const bool force : {false, true}) {
      const auto d = classify(p, c, force);
      const detail::PreparedCone prepared(c);
      for (bool refine : {false, true}) {
        const auto fast = prepared.filter(p, refine);
        check(not fast or *fast == d.membership);
      }
      std::printf("%c%d",
                  d.membership == Membership::Inside    ? 'I'
                  : d.membership == Membership::Outside ? 'O'
                                                        : 'U',
                  static_cast<int>(d.used_fallback));
    }
    std::puts("");
  }
  return std::feof(stdin) ? 0 : 2;
}
