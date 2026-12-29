// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Photometry.hpp"

#include <cmath>
#include <stdexcept>

namespace {
void check(const bool condition) {
  if (not condition) {
    throw std::runtime_error("Photometry check failed");
  }
}
}  // namespace

int main() {
  using namespace star_catalog;
  for (const double x :
       {std::nextafter(0.01, 0.), 0.01, std::nextafter(0.01, 1.)}) {
    Fit r;
    detail::set_solution(r, 29, 0., x);
    check(r.status == (x > 0.01 ? 2 : 1) and r.residual == 100);
  }
  for (const double x :
       {std::nextafter(0.1, 0.), 0.1, std::nextafter(0.1, 1.)}) {
    Fit r;
    detail::set_excess(r, x);
    check(r.flags == (x >= 0.1 ? 4 : 0) and r.excess == 100);
  }
  Fit pinned;
  detail::set_solution(pinned, 30, -1., 0.00025);
  check(pinned.status == 2 and pinned.flags == 2 and pinned.residual == 2);
  Fit clipped;
  detail::set_solution(clipped, 31, 1., 10.);
  detail::set_excess(clipped, -40.);
  check(clipped.residual == 65534 and clipped.excess == -32767);
  Observation row{};
  row.nulls = 16;
  row.magnitude = 20;
  check(std::abs(g_rate(row) - std::pow(10., 0.4 * 5.623715)) < 1.e-10);
  row.nulls = 24;
  check(std::isnan(g_rate(row)));
  row.nulls = 0;
  check(std::isnan(g_rate(row)));
  for (const auto n : {0, 1, 31}) {
    try {
      Photometry model(std::vector<Photometry::Rates>(n, {0., 0., NAN}));
      return 1;
    } catch (const std::invalid_argument&) {
    }
  }
}
