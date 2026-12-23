// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <optional>
#include <ostream>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {

/// Outcome of a five-ray reference beam (see `trace_reference_beams`)
enum class BeamStatus : int {
  /// All five rays reached the target sphere smoothly. The sky Jacobian is
  /// valid.
  Valid = 0,
  /// The view direction is at a pole of the up direction, so the tangent basis
  /// is undefined. No rays were traced.
  DegeneratePole = 1,
  /// At least one ray stopped before crossing the target sphere outward
  Missing = 2,
  /// At least one ray crossed the target sphere in an accepted step that also
  /// had other sign changes of $x \cdot x - R^2$
  Ambiguous = 3,
  /// At least one ray crossed the target sphere almost tangentially
  Grazing = 4,
  /// All rays crossed the target sphere, but the sky directions are not a
  /// smooth function of the launch direction on the scale of the angular step
  NotSmooth = 5
};

/// Print the name of the `BeamStatus`
std::ostream& operator<<(std::ostream& os, BeamStatus status);

/// Parameters of the five-ray reference beams (see `trace_reference_beams`)
struct BeamOptions {
  /// Radius $R$ of the target sphere $x \cdot x = R^2$ in coordinates
  double target_radius = std::numeric_limits<double>::signaling_NaN();
  /// Angular step $h$ in radians by which the launch direction is perturbed
  double angular_step = 2.e-5;
  /// Directions where $|\nu \times u|$ is below this value are degenerate
  /// poles
  double pole_tolerance = 1.e-10;
  /// Crossings where the cosine of the angle between the ray and the radial
  /// direction is below this value are grazing
  double grazing_tolerance = 1.e-3;
  /// Number of interior dense-output samples per accepted step that are used
  /// to detect multiple crossings within a step
  size_t num_crossing_samples = 8;
  /// Beams where $|n_{+A} + n_{-A} - 2 n_0|$ exceeds this fraction of
  /// $|n_{+A} - n_{-A}|$ are not smooth
  double smoothness_tolerance = 0.1;
};

/// Result of a five-ray reference beam at one pixel
struct ReferenceBeam {
  /// Derivative outcome, independent of the central termination reason.
  BeamStatus status = BeamStatus::Missing;
  /// Rest-frame direction, tangents and pixel Jacobian $A_{Am}$ of the pixel
  ScreenDirection screen{};
  /// Normal-observer energy $\alpha k^0$ of the central ray at launch,
  /// relative to the unit energy the camera measures
  double launch_energy = std::numeric_limits<double>::quiet_NaN();
  /// Why each ray stopped, ordered (central, $+c_1$, $-c_1$, $+c_2$, $-c_2$).
  /// Rays that cross the target sphere have status `RayStatus::Escaped`.
  std::array<RayStatus, 5> ray_statuses{};
  /// Coordinate time of each crossing (NaN if the ray didn't cross)
  std::array<double, 5> crossing_times{};
  /// Position of the central ray at its crossing
  std::array<double, 3> crossing_position{};
  /// Cartesian sky direction $n_0 = -\Pi / |\Pi|$ of the central ray at its
  /// crossing
  std::array<double, 3> sky_direction{};
  /// Columns $S_A = (n_{+A} - n_{-A}) / (2h)$, indexed as `sky_jacobian[A]`.
  /// NaN unless `status` is `BeamStatus::Valid`.
  std::array<std::array<double, 3>, 2> sky_jacobian{};
};

/// First outward crossing of a function sampled in tracing order
struct OutwardCrossing {
  /// Index $j$ of the first sample interval $[j, j + 1]$ where the function
  /// changes from negative to non-negative
  std::optional<size_t> interval = std::nullopt;
  /// True if an outward crossing exists and the samples change sign more than
  /// once
  bool ambiguous = false;
};

/// Locate the first outward crossing in samples of $x \cdot x - R^2$ along one
/// accepted step, in tracing order. Used by `trace_reference_beams`.
OutwardCrossing first_outward_crossing(const std::vector<double>& samples);

/*!
 * \brief Trace five-ray reference beams that measure how the sky direction
 * changes with the launch direction at the given pixels of a camera.
 *
 * This is opt-in and independent of `trace_frame`. For each (possibly
 * fractional) pixel index, the continuous screen projection of the camera
 * (`Camera::screen_direction`) gives the outward rest-frame direction $\nu$,
 * the ordered tangents $c_A$ and the pixel Jacobian
 * $A_{Am} = c_A \cdot \partial_m \nu$. Then five rays are launched from the
 * camera event with future momentum $k = u - \nu'$ lifted through the moving
 * camera tetrad (`Camera::launch_momentum`), where $\nu' = \nu$ for the
 * central ray and $\nu' = (\nu \pm h c_A) / \sqrt{1 + h^2}$ for the
 * perturbed rays, and integrated backward in separate solves. Each ray starts
 * with $\Pi_i = g_{i\mu} k^\mu / (\alpha k^0)$ and zero log-energy ratio.
 *
 * On each ray, the first outward crossing of $x \cdot x = R^2$ in tracing
 * order is located on the dense output of each accepted step: the step is
 * sampled at `BeamOptions::num_crossing_samples` interior points and the
 * crossing is bisected to roundoff. Steps are clamped to the frame bounds of
 * the camera, and the existing stop conditions take precedence in their
 * existing order: a ray that is captured, leaves the background or fails
 * during the step does not cross, and the crossing is checked before
 * `TraceOptions::escape_radius`. At the crossing, the Cartesian sky direction
 * is $n = -\Pi / |\Pi|$, where the norm is Euclidean, assuming asymptotically
 * Cartesian coordinates.
 *
 * The columns of the sky Jacobian $S_A = (n_{+A} - n_{-A}) / (2h)$ are
 * computed only when all five rays cross without being flagged and the
 * directions are smooth (see `BeamStatus`). Then $S A$ is the derivative of
 * the sky direction per pixel step. In flat spacetime $S^T S$ is the identity
 * divided by $(\alpha k^0)^2$ up to $O(h^2)$.
 *
 * Errors for the orthographic projection, which has no angular beam.
 * `TraceOptions::num_output_steps` is ignored.
 */
std::vector<ReferenceBeam> trace_reference_beams(
    gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    gsl::not_null<Camera*> camera_ptr, size_t frame,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const TraceOptions& options, const BeamOptions& beam_options);

}  // namespace ray_tracing
