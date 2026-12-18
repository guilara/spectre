// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {

/// Result of one ordinary reference ray (see `trace_reference_rays`)
struct ReferenceRay {
  /// Why the ray stopped. A ray that crossed the target sphere is
  /// `RayStatus::Escaped`.
  RayStatus ray_status = RayStatus::Failed;
  /// The launch direction is at a pole of the up direction, so no ray was
  /// traced
  bool degenerate_pole = false;
  /// The ray crossed the target sphere outward, so `crossing_time`,
  /// `crossing_state` and `sky_direction` are available
  bool crossed = false;
  /// The accepted step of the crossing had other sign changes of
  /// $x \cdot x - R^2$ (see `LightBeamStatus::Ambiguous`)
  bool ambiguous = false;
  /// The ray crossed almost tangentially (see `LightBeamStatus::Grazing`)
  bool grazing = false;
  /// Outward launch direction $\nu$ in the camera rest frame (right, forward,
  /// up)
  std::array<double, 3> launch_direction{};
  /// Eulerian energy $E_c$ of the ray at launch
  double launch_energy = std::numeric_limits<double>::quiet_NaN();
  /// Coordinate time at the dense root on the target sphere (NaN unless
  /// `crossed`)
  double crossing_time = std::numeric_limits<double>::quiet_NaN();
  /// State $(x^1, x^2, x^3, \Pi_1, \Pi_2, \Pi_3, L)$ at the dense root (NaN
  /// unless `crossed`)
  std::array<double, num_vars> crossing_state{};
  /// Outward Cartesian source direction $n = -\Pi / |\Pi|$ at the crossing
  /// (NaN unless `crossed`)
  std::array<double, 3> sky_direction{};
};

/*!
 * \brief Trace independent ordinary rays at continuous pixel positions, for
 * validating the beam reconstruction (opt-in diagnostic).
 *
 * Each sample launches at the fractional pixel index
 * $(i_1 + \delta_1, i_2 + \delta_2)$ of its parent output pixel, computed
 * exactly as `trace_beams` does (see `BeamSample`; `BeamSample::sample_id` is
 * ignored). The camera's continuous screen projection
 * (`Camera::screen_direction`) gives the rest-frame direction $\nu$, which is
 * lifted through the camera tetrad (`Camera::launch_momentum`). Each ray is
 * integrated backward on its own with `RayTracer_detail::integrate_ray` (the
 * seven-state geodesic equation with its own adaptive steps), and stops at the
 * first outward crossing of the sphere of radius
 * `beam_options.target_radius`, located on the dense output, exactly like the
 * central rays of `trace_reference_beams`. No tangent or stencil equations are
 * integrated, and nothing is inferred from neighboring rays or beams.
 *
 * `options` and the crossing settings of `beam_options` (`target_radius`,
 * `pole_tolerance`, `grazing_tolerance`, `num_crossing_samples`) are those of
 * the beams being validated, so the same spacetime, epoch, camera, time limits,
 * tolerances, escape radius and target are used. The stencil settings of
 * `beam_options` are not used. Rays run in parallel with Kokkos.
 *
 * A ray that is stopped by another condition (captured, time limit, outside
 * the background, failed, or the `TraceOptions::escape_radius` before the
 * target) has `crossed` false.
 *
 * Errors for the orthographic projection and for ray indices outside the
 * frame.
 */
std::vector<ReferenceRay> trace_reference_rays(
    gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    gsl::not_null<Camera*> camera_ptr, size_t frame,
    const std::vector<BeamSample>& samples, const TraceOptions& options,
    const LightBeamOptions& beam_options);

}  // namespace ray_tracing
