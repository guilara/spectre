// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>

namespace ray_tracing {

/// Owned inertial-coordinate event and contravariant tetrad. Position is
/// (x,y,z), each leg is (t,x,y,z). Camera validates against the local metric.
struct ObserverState {
  /// Coordinate time of the event.
  double epoch;
  /// Spatial coordinates of the event.
  std::array<double, 3> position;
  /// Future unit timelike leg.
  std::array<double, 4> four_velocity;
  /// Unit spatial leg pointing into the scene.
  std::array<double, 4> forward;
  /// Unit spatial leg pointing toward the top of the image.
  std::array<double, 4> up;
  /// Unit spatial leg completing the positive (forward, up, right) triad.
  std::array<double, 4> right;
};

}  // namespace ray_tracing
