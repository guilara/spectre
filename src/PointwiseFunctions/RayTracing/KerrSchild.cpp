// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"

#include <cmath>
#include <numeric>

namespace ray_tracing {
bool KerrSchild::valid() const {
  for (const double component : dimensionless_spin) {
    if (not std::isfinite(component) or std::abs(component) > 1.) {
      return false;
    }
  }
  const double spin_squared =
      std::inner_product(dimensionless_spin.begin(), dimensionless_spin.end(),
                         dimensionless_spin.begin(), 0.);
  return std::isfinite(mass) and mass >= 0. and
         std::sqrt(spin_squared) <= 1. and std::isfinite(center[0]) and
         std::isfinite(center[1]) and std::isfinite(center[2]);
}
}  // namespace ray_tracing
