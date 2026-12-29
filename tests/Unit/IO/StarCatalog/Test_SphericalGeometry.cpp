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
