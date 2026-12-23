// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <ostream>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {

/// Outcome of a light beam (see `trace_light_beams`)
enum class LightBeamStatus : int {
  /// The central ray crossed the target sphere cleanly and the columns were
  /// integrated along it. The sky Jacobian is valid.
  Valid = 0,
  /// The view direction is at a pole of the up direction, so the tangent basis
  /// is undefined. Nothing was traced.
  DegeneratePole = 1,
  /// The central ray stopped before crossing the target sphere outward. Its
  /// `RayStatus` is preserved.
  Missing = 2,
  /// The central ray crossed the target sphere in an accepted step that also
  /// had other sign changes of $x \cdot x - R^2$
  Ambiguous = 3,
  /// The central ray crossed the target sphere almost tangentially
  Grazing = 4,
  /// A stencil side was unavailable or a derivative evaluation failed.
  /// The central crossing is reported without columns. A stencil failure
  /// restarts the center alone. A readout failure retains the solved center.
  Unavailable = 5
};

/// Print the name of the `LightBeamStatus`
std::ostream& operator<<(std::ostream& os, LightBeamStatus status);

/// Parameters of the light beams (see `trace_light_beams`)
struct LightBeamOptions {
  /// Radius $R$ of the target sphere $x \cdot x = R^2$ in coordinates
  double target_radius = std::numeric_limits<double>::signaling_NaN();
  /// Length $L_*$ that makes positions dimensionless in the stencil and in
  /// the error control of the columns, e.g. the target radius
  double length_scale = std::numeric_limits<double>::signaling_NaN();
  /// Dimensionless scale $\eta$ of the centered stencil
  double stencil_scale = 1.e-5;
  /// Number of times the stencil is halved when the background spacetime is
  /// not available at a side before the beam is unavailable
  size_t max_stencil_retries = 4;
  /// Directions where $|\nu \times u|$ is below this value are degenerate
  /// poles
  double pole_tolerance = 1.e-10;
  /// Crossings where the cosine of the angle between the ray and the radial
  /// direction is below this value are grazing
  double grazing_tolerance = 1.e-3;
  /// Number of interior dense-output samples per accepted step that are used
  /// to detect multiple crossings within a step
  size_t num_crossing_samples = 8;
};

/// Result of a light beam at one pixel. Unless stated otherwise, entries are
/// NaN if they weren't computed.
struct LightBeam {
  /// Derivative outcome, independent of the central termination reason.
  LightBeamStatus status = LightBeamStatus::Missing;
  /// Why the central ray stopped. It has status `RayStatus::Escaped` if it
  /// crossed the target sphere.
  RayStatus ray_status = RayStatus::Failed;
  /// Rest-frame direction $\nu$, ordered axes $c_A$ and pixel Jacobian
  /// $A_{Am}$ of the pixel
  ScreenDirection screen{};
  /// Normal-observer energy $E_c = \alpha k^0$ of the central ray at launch,
  /// relative to the unit energy the camera measures
  double launch_energy = std::numeric_limits<double>::quiet_NaN();
  /// Coordinate time of the crossing
  double crossing_time = std::numeric_limits<double>::quiet_NaN();
  /// State $Y = (x^i, \Pi_i, L)$ of the central ray at the crossing
  std::array<double, 7> crossing_state{};
  /// Equal-time columns $W_A = (X_A^i, Q_{iA}, U_A)$ at the crossing, indexed
  /// as `columns[A]`
  std::array<std::array<double, 7>, 2> columns{};
  /// Columns projected along the ray onto the target sphere,
  /// $W_A^* = W_A - F \, (x \cdot X_A) / (x \cdot \dot x)$
  std::array<std::array<double, 7>, 2> sphere_columns{};
  /// Cartesian sky direction $\hat n = -\Pi / |\Pi|$ at the crossing
  std::array<double, 3> sky_direction{};
  /// Sky columns $S_A = -(I - \hat n \hat n^T) Q_A^* / |\Pi|$, indexed as
  /// `sky_jacobian[A]`
  std::array<std::array<double, 3>, 2> sky_jacobian{};
  /// Null constraint monitor $2 v^i Q_{iA} + \Pi_i \Pi_j \delta_A G^{ij}$ of
  /// the equal-time columns at the crossing, which vanishes analytically
  std::array<double, 2> null_constraint{};
};

/*!
 * \brief Trace light beams: the central ray of a pixel together with its
 * variations with respect to the two orthonormal camera angles, read out as
 * the derivative of the sky direction.
 *
 * This is opt-in and independent of `trace_frame` and
 * `trace_reference_beams`. The state of a beam is the seven-state ray
 * $Y = (x^i, \Pi_i, L)$ with $L = \ln(E / E_c)$ and $E = \alpha k^0$ (see
 * `gr::geodesic_equation`), followed by the columns
 * $W_A = (X_A^i, Q_{iA}, U_A) = \delta_A Y$, where $\delta_A$ is the
 * derivative with respect to the camera angle $q^A$ at fixed coordinate time.
 * The columns obey the linearized ray equation
 *
 * \begin{equation}
 *   \dot W_A^r = \sum_{s=1}^7 \frac{\partial F^r}{\partial Y^s} W_A^s
 *   \text{,}
 * \end{equation}
 *
 * which is evaluated with the centered stencil
 * `RayTracer_detail::numerical_column_rates`, so background spacetimes only
 * need to provide the fields of the ray RHS.
 *
 * Launch: for each (possibly fractional) pixel index, the continuous screen
 * projection (`Camera::screen_direction`) gives the outward rest-frame
 * direction $\nu$, the ordered axes $c_A$ and the pixel Jacobian $A_{Am}$.
 * The central ray starts at the camera event with $\Pi_i$ from
 * `Camera::launch_momentum` and $L = 0$, and the columns with $X_A = 0$,
 * $U_A = 0$ and $Q_{iA}$ from `Camera::launch_variation`, all through the
 * moving camera tetrad (which includes aberration).
 *
 * All 21 entries are integrated backward in one adaptive Dormand-Prince 5(4)
 * solve (`RayTracer_detail::integrate_light_beam`). The first outward crossing
 * of $x \cdot x = R^2$ in tracing order is located on the dense output as in
 * `trace_reference_beams`, and all entries are evaluated on the same root.
 * Grazing and ambiguous crossings are flagged before dividing by
 * $x \cdot \dot x$. Then, with Euclidean products in the asymptotically
 * Cartesian frame,
 *
 * \begin{align}
 *   W_A^* &= W_A - F \frac{x \cdot X_A}{x \cdot \dot x} \text{,} \quad
 *   \hat n = -\Pi / |\Pi| \text{,} \\
 *   S_A &= -(I - \hat n \hat n^T) Q_A^* / |\Pi| \text{,}
 * \end{align}
 *
 * where $Q_A^*$ is the momentum block of $W_A^*$. So $x \cdot X_A^* = 0$ and
 * $\hat n \cdot S_A = 0$, and $S A$ is the derivative of the sky direction per
 * pixel step on the target sphere. The equal-time columns $W_A$ are returned
 * separately.
 *
 * Failures: if the background spacetime is not available at the central ray
 * the beam is `LightBeamStatus::Missing` with the `RayStatus` of the central
 * ray. If it is not available at a side of the stencil after the bounded
 * retries, the central ray is traced again alone and the beam is
 * `LightBeamStatus::Unavailable`.
 *
 * Errors for the orthographic projection, which has no angular beam.
 * `TraceOptions::num_output_steps` is ignored.
 */
std::vector<LightBeam> trace_light_beams(
    gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    gsl::not_null<Camera*> camera_ptr, size_t frame,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const TraceOptions& options, const LightBeamOptions& beam_options);

}  // namespace ray_tracing
