// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <utility>

namespace star_catalog {
/// Exact binary64 ICRS degrees. RA in [0,360), declination in [-90,90].
struct Direction {
  double ra;
  double dec;
};

/// Closed spherical cap with radius in [0,180] degrees.
struct Cone {
  Direction center;
  double radius;
};

enum class Membership { Inside, Outside, Unresolved };
struct Decision {
  Membership membership;
  bool used_fallback;
};

/// Throw std::invalid_argument on invalid coordinates or radii.
void validate(Cone cone);

/// Outward rounded bounds for pruning against exact stored declinations.
std::pair<double, double> declination_bounds(Cone cone);

/// Classify the recorded direction independently of survey coverage.
/// force_fallback bypasses the binary64 numerical filter for validation.
Decision classify(Direction point, Cone cone, bool force_fallback = false);
namespace detail {
std::array<double, 3> project_direction(Direction p);
double cover_chord(double degrees);
}  // namespace detail
}  // namespace star_catalog
