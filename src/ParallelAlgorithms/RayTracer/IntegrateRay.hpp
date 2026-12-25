// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "Utilities/Gsl.hpp"

/// Implementation details of the ray tracer shared by `trace_frame`,
/// `trace_reference_beams` and `trace_light_beams`
namespace ray_tracing::RayTracer_detail {

/// Plain evaluation failures and Odeint step failures are local to a ray.
/// Other derived errors, including SpectreError, must reach the caller.
bool is_recoverable(const std::runtime_error& error);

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

/// Number of entries of a light beam state: the ray state $Y$ followed by the
/// two columns $W_1, W_2$, each with the layout of `Vars`
constexpr size_t num_beam_vars = 3 * num_vars;

/// State of a light beam $(Y, W_1, W_2)$ (see `trace_light_beams`)
using BeamVars = std::array<double, num_beam_vars>;

/// Thrown by the light beam RHS when the background spacetime is not available
/// at a side of the centered stencil, even after shrinking it. The central ray
/// may still be fine.
struct BeamSideUnavailable : std::exception {};

/// Parameters of the centered stencil of the light beam columns (see
/// `numerical_column_rates`)
struct StencilOptions {
  /// Length $L_*$ that makes positions dimensionless
  double length_scale = std::numeric_limits<double>::signaling_NaN();
  /// Dimensionless stencil scale $\eta$
  double stencil_scale = std::numeric_limits<double>::signaling_NaN();
  /// Number of times the stencil is halved when the background is not
  /// available at a side
  size_t max_retries = 0;
};

/*!
 * \brief RHS $F(t, Y)$ of the seven-state ray (`gr::geodesic_equation`), or
 * `std::nullopt` if the background spacetime is not available at the position
 * of the ray.
 *
 * The `block_order` is the interpolation cache of the background spacetime
 * (see `BackgroundSpacetime::variables`).
 */
template <typename BackgroundSpacetime>
std::optional<Vars> geodesic_rhs(
    const BackgroundSpacetime& background_spacetime, const Vars& state,
    double time, gsl::not_null<std::vector<size_t>*> block_order);

/*!
 * \brief Rate $\dot W$ of a column $W = (X^i, Q_i, U)$ of the light beam,
 * approximated by a centered stencil on the seven-state RHS:
 *
 * \begin{equation}
 *   \dot W \simeq \frac{F(t, Y + \epsilon W) - F(t, Y - \epsilon W)}{2
 * \epsilon}
 *   \text{.}
 * \end{equation}
 *
 * The stencil size is $\epsilon = \eta / b$ with
 * $b = \max(|X| / L_*, |Q|)$ (Euclidean norms), so the trial states differ
 * from the center by at most $\eta L_*$ in position and $\eta$ in momentum.
 * The trial states are not renormalized. If $b = 0$ the rate is zero, because
 * $F$ doesn't depend on $L$. Each side of the stencil uses its own
 * `side_block_orders` entry. If the background spacetime is not available at
 * a side, $\epsilon$ is halved up to `StencilOptions::max_retries` times, and
 * `std::nullopt` is returned if it is still not available.
 */
template <typename BackgroundSpacetime>
std::optional<Vars> numerical_column_rates(
    const BackgroundSpacetime& background_spacetime, const Vars& center,
    const Vars& column, double time, const StencilOptions& stencil,
    gsl::not_null<std::array<std::vector<size_t>, 2>*> side_block_orders);

/// Optional per-solve diagnostics for native single-ray callers. State
/// samples use the internal storage convention of the integrator.
struct IntegrationHistory {
  std::vector<double> sample_times{};
  std::vector<BeamVars> samples{};
  std::vector<double> accepted_times{};
  std::vector<BeamVars> accepted_states{};
  size_t event_samples = 0;
  size_t bisections = 0;
  std::vector<double> trial_steps{};
  std::vector<bool> accepted{};
  size_t rhs_calls = 0;
};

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
  IntegrationHistory* history = nullptr;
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

/*!
 * \brief Integrate a light beam $(Y, W_1, W_2)$ backward or forward in one
 * adaptive Dormand-Prince 5(4) solve with dense output.
 *
 * The central ray $Y$ evolves with `geodesic_rhs` and the columns with
 * `numerical_column_rates`, evaluated at every stage. The error control is
 * componentwise in scaled variables, in which the position blocks $X_A$ of the
 * columns are divided by $L_*$. Stops like `integrate_ray` with a crossing
 * search, so on output `beam` holds the (unscaled) state at the first outward
 * crossing of the target sphere if there is one, with all entries evaluated on
 * the same dense root. Traces are not recorded.
 *
 * Throws `BackgroundUnavailable` if the background spacetime is not available
 * at the central ray, and `BeamSideUnavailable` if it is not available at a
 * side of the stencil.
 */
template <typename BackgroundSpacetime>
RayStatus integrate_light_beam(gsl::not_null<BeamVars*> beam, double start_time,
                               double integration_time,
                               const BackgroundSpacetime& background_spacetime,
                               const TraceOptions& options,
                               const StencilOptions& stencil,
                               gsl::not_null<CrossingSearch*> crossing_search);

}  // namespace ray_tracing::RayTracer_detail
