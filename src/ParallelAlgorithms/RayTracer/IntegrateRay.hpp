// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>

#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "Utilities/Gsl.hpp"

/// Implementation details of the ray tracer shared by `trace_frame` and
/// `trace_reference_beams`
namespace ray_tracing::RayTracer_detail {

/// State of a ray: position (3), momentum (3) and redshift (1)
// Can switch this to a Variables type by making Variables compatible with Boost
// odeint or by using our own time steppers. Our own time steppers would also
// give us more control over running on GPUs and over loading numeric volume
// data during the integration.
using Vars = std::array<double, num_vars>;

/// Thrown by the RHS when the background spacetime is not available at a point.
/// Boost odeint provides no other way to abort a step, because it may evaluate
/// the RHS at intermediate points of a step. All other termination conditions
/// are checked after each step.
struct BackgroundUnavailable : std::exception {};

/// Search for the first outward crossing of the sphere $x \cdot x = R^2$ along
/// a ray. The results are filled by `integrate_ray` if the ray crosses.
struct CrossingSearch {
  /// Radius $R$ of the sphere
  double radius = std::numeric_limits<double>::signaling_NaN();
  /// See `BeamOptions::grazing_tolerance`
  double grazing_tolerance = std::numeric_limits<double>::signaling_NaN();
  /// See `BeamOptions::num_crossing_samples`
  size_t num_samples = 0;
  /// Time of the crossing, if the ray crossed
  std::optional<double> time = std::nullopt;
  /// See `BeamStatus::Ambiguous`
  bool ambiguous = false;
  /// See `BeamStatus::Grazing`
  bool grazing = false;
};

/// Integrate a single ray from `start_time` for `integration_time` (which can
/// be negative to integrate backwards in time) until a termination condition is
/// met. On input, `ray` holds the initial state. On output, it holds the state
/// at the last completed step. If `ray_traces` is provided, records the state
/// of the ray at `options.num_output_steps` uniformly spaced times into the
/// `ray_traces` at index `trace_index`.
///
/// If `crossing_search` is provided, the ray also stops with status
/// `RayStatus::Escaped` at the first outward crossing of the target sphere,
/// which is located on the dense output of each accepted step. Then `ray` holds
/// the state at the crossing and the search holds the crossing time and flags.
/// The capture condition takes precedence over the crossing, and the crossing
/// takes precedence over the `options.escape_radius`.
///
/// Throws `BackgroundUnavailable` if the background spacetime is not available
/// at a point where the integrator evaluates the RHS.
template <typename BackgroundSpacetime>
RayStatus integrate_ray(
    gsl::not_null<Vars*> ray, double start_time, double integration_time,
    const BackgroundSpacetime& background_spacetime,
    const TraceOptions& options, const std::optional<RayTraces>& ray_traces,
    size_t trace_index,
    std::optional<gsl::not_null<CrossingSearch*>> crossing_search =
        std::nullopt);

}  // namespace ray_tracing::RayTracer_detail
