// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMesh.hpp"

namespace screen_tiles {
struct PhysicalFrame;
struct Record;
struct LaunchCounts {
  size_t primary, ordinary;
};
/// Process totals at the solver boundary, independent of checkpoint records.
LaunchCounts launch_counts();
struct Launch {
  ray_tracing::screen::Point point;
  ray_tracing::EventSample sample;
};
/// Single synchronous CompactKerr member on the centered 256 x 128 panorama.
/// The supplied observer is already transported to this event.
Launch analytic_launch(const ray_tracing::ObserverState& observer, double spin,
                       ray_tracing::screen::diffuse::Kind kind, size_t key);
Launch analytic_launch(const PhysicalFrame& frame,
                       ray_tracing::screen::diffuse::Kind kind, size_t key);
/// Screen coordinates, axes, energy, momentum and tangent variations.
std::array<double, 21> initial_data(const PhysicalFrame& frame, size_t id);
}  // namespace screen_tiles
