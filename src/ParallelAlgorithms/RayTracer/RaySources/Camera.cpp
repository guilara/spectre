// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <pup.h>
#include <pup_stl.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>

#include "DataStructures/TaggedTuple.hpp"
#include "DataStructures/Tensor/EagerMath/CrossProduct.hpp"
#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/EagerMath/DotProduct.hpp"
#include "DataStructures/Tensor/EagerMath/Magnitude.hpp"
#include "DataStructures/Tensor/EagerMath/RaiseOrLowerIndex.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Options/Context.hpp"
#include "Options/ParseError.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/RaySource.hpp"
#include "PointwiseFunctions/GeneralRelativity/InverseSpacetimeMetric.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"
#include "Utilities/GetOutput.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Overloader.hpp"
#include "Utilities/Serialization/PupStlCpp17.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/StdHelpers.hpp"

namespace ray_tracing {

PerspectiveProjection::PerspectiveProjection(
    const std::array<double, 2> opening_angle_in,
    const Options::Context& context)
    : opening_angle(opening_angle_in) {
  for (const double value : opening_angle) {
    if (not std::isfinite(value) or value <= 0. or value >= 180.) {
      PARSE_ERROR(
          context,
          "The perspective opening angles must be in (0, 180) degrees, got "
              << get_output(opening_angle));
    }
  }
}

void PerspectiveProjection::pup(PUP::er& p) {
  p | opening_angle;
  if (p.isUnpacking()) {
    *this = PerspectiveProjection{opening_angle};
  }
}

OrthographicProjection::OrthographicProjection(
    const std::array<double, 2> extent_in, const Options::Context& context)
    : extent(extent_in) {
  for (const double value : extent) {
    if (not std::isfinite(value) or value <= 0.) {
      PARSE_ERROR(context,
                  "Orthographic extents must be finite and positive, got "
                      << get_output(extent));
    }
  }
}

void OrthographicProjection::pup(PUP::er& p) {
  p | extent;
  if (p.isUnpacking()) {
    *this = OrthographicProjection{extent};
  }
}

SphericalProjection::SphericalProjection(
    const std::array<double, 2> angular_extent_in,
    const Options::Context& context)
    : angular_extent(angular_extent_in) {
  if (not std::isfinite(angular_extent[0]) or angular_extent[0] <= 0.0 or
      angular_extent[0] > 360.0) {
    PARSE_ERROR(context,
                "The longitude extent must be in (0, 360] degrees, "
                "but is "
                    << angular_extent[0] << ".");
  }
  if (not std::isfinite(angular_extent[1]) or angular_extent[1] <= 0.0 or
      angular_extent[1] > 180.0) {
    PARSE_ERROR(context,
                "The latitude extent must be in (0, 180] degrees, "
                "but is "
                    << angular_extent[1] << ".");
  }
}

void SphericalProjection::pup(PUP::er& p) { p | angular_extent; }

namespace {
// Euclidean cross product of camera rest-frame components, using the flat-space
// `cross_product` on tensors
std::array<double, 3> cross(const std::array<double, 3>& a,
                            const std::array<double, 3>& b) {
  const auto result =
      cross_product(tnsr::I<double, 3>{a}, tnsr::I<double, 3>{b});
  return {{get<0>(result), get<1>(result), get<2>(result)}};
}

// Pixel spacing M_m of the screen coordinate s_m = 2 (i_m + b) / M_m - 1
std::array<double, 2> pixel_spacing(const std::array<size_t, 2>& resolution,
                                    const bool center_rays) {
  std::array<double, 2> spacing{};
  for (size_t m = 0; m < 2; ++m) {
    const size_t num_points = gsl::at(resolution, m);
    if (num_points == 0 or (not center_rays and num_points == 1)) {
      ERROR("The pixel grid has zero intervals in dimension "
            << m << ": resolution " << get_output(resolution) << " with "
            << (center_rays ? "centered" : "edge")
            << " rays. Edge grids need at least two rays per dimension to "
               "define a pixel step.");
    }
    gsl::at(spacing, m) =
        static_cast<double>(center_rays ? num_points : num_points - 1);
  }
  return spacing;
}
}  // namespace

ScreenDirection screen_direction(
    const CameraProjection& projection, const std::array<size_t, 2>& resolution,
    const bool center_rays, const std::array<double, 2>& pixel_index,
    const std::array<double, 3>& forward, const std::array<double, 3>& right,
    const std::array<double, 3>& up, const double pole_tolerance) {
  ASSERT(abs(magnitude(forward) - 1.0) < 1.e-12 and
             abs(magnitude(right) - 1.0) < 1.e-12 and
             abs(magnitude(up) - 1.0) < 1.e-12 and
             abs(dot(forward, right)) < 1.e-12 and
             abs(dot(forward, up)) < 1.e-12 and abs(dot(right, up)) < 1.e-12,
         "The forward " << get_output(forward) << ", right "
                        << get_output(right) << " and up " << get_output(up)
                        << " directions must be orthonormal.");
  ASSERT(magnitude(cross(right, up) + forward) < 1.e-12,
         "The triad must satisfy right x up = -forward, but right x up = "
             << get_output(cross(right, up))
             << " and forward = " << get_output(forward));
  const auto spacing = pixel_spacing(resolution, center_rays);
  const double offset = center_rays ? 0.5 : 0.0;
  const std::array<double, 2> screen{
      {2.0 * (pixel_index[0] + offset) / spacing[0] - 1.0,
       2.0 * (pixel_index[1] + offset) / spacing[1] - 1.0}};

  ScreenDirection result{};
  // Derivative of nu per pixel step m = 1, 2
  std::array<std::array<double, 3>, 2> dnu{};
  std::visit(
      Overloader{
          [&](const PerspectiveProjection& perspective) {
            for (size_t m = 0; m < 2; ++m) {
              const double angle = gsl::at(perspective.opening_angle, m);
              if (not(angle > 0.0 and angle < 180.0)) {
                ERROR(
                    "The perspective opening angles must be in (0, 180) "
                    "degrees for a continuous screen projection, but are "
                    << get_output(perspective.opening_angle) << ".");
              }
            }
            const std::array<double, 2> tan_half_angle{
                {tan(perspective.opening_angle[0] * M_PI / 360.0),
                 tan(perspective.opening_angle[1] * M_PI / 360.0)}};
            const auto w = forward + (screen[0] * tan_half_angle[0]) * right -
                           (screen[1] * tan_half_angle[1]) * up;
            const double norm_w = magnitude(w);
            result.direction = w / norm_w;
            const std::array<std::array<double, 3>, 2> v{
                {(2.0 * tan_half_angle[0] / spacing[0]) * right,
                 (-2.0 * tan_half_angle[1] / spacing[1]) * up}};
            for (size_t m = 0; m < 2; ++m) {
              const auto& v_m = gsl::at(v, m);
              gsl::at(dnu, m) =
                  (v_m - dot(result.direction, v_m) * result.direction) /
                  norm_w;
            }
          },
          [&](const OrthographicProjection& /*orthographic*/) {
            ERROR(
                "The orthographic projection emits parallel rays, so it has "
                "no angular beam. Use a perspective or spherical projection "
                "for angular beams.");
          },
          [&](const SphericalProjection& spherical) {
            const double extent_longitude =
                spherical.angular_extent[0] * M_PI / 180.0;
            const double extent_latitude =
                spherical.angular_extent[1] * M_PI / 180.0;
            double longitude = 0.5 * screen[0] * extent_longitude;
            if (spherical.angular_extent[0] == 360.0) {
              // Full panorama: the longitude is periodic
              longitude = std::remainder(longitude, 2.0 * M_PI);
            }
            const double latitude = -0.5 * screen[1] * extent_latitude;
            const auto h0 = cos(longitude) * forward + sin(longitude) * right;
            result.direction = cos(latitude) * h0 + sin(latitude) * up;
            const auto b1 = -sin(longitude) * forward + cos(longitude) * right;
            const auto b2 = -sin(latitude) * h0 + cos(latitude) * up;
            dnu[0] = (cos(latitude) * extent_longitude / spacing[0]) * b1;
            dnu[1] = (-extent_latitude / spacing[1]) * b2;
          }},
      projection);

  // Tangents c_1 = nu x u / |nu x u| and c_2 = nu x c_1, so c_1 x c_2 = nu
  const auto nu_cross_up = cross(result.direction, up);
  const double norm_nu_cross_up = magnitude(nu_cross_up);
  if (norm_nu_cross_up < pole_tolerance) {
    result.degenerate_pole = true;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    result.tangents = {{{{nan, nan, nan}}, {{nan, nan, nan}}}};
    result.pixel_jacobian = {{{{nan, nan}}, {{nan, nan}}}};
    return result;
  }
  result.tangents[0] = nu_cross_up / norm_nu_cross_up;
  result.tangents[1] = cross(result.direction, result.tangents[0]);
  for (size_t a = 0; a < 2; ++a) {
    for (size_t m = 0; m < 2; ++m) {
      gsl::at(gsl::at(result.pixel_jacobian, a), m) =
          dot(gsl::at(result.tangents, a), gsl::at(dnu, m));
    }
  }
  return result;
}

Camera::Camera(const std::array<double, 3> position,
               const std::array<double, 3> focus,
               const std::array<double, 3> up, Projection::type projection,
               const std::array<size_t, 2> resolution, const bool center_rays,
               const double start_time, const double interval,
               const size_t num_frames, const double integration_time,
               const bool only_upper_half, const std::array<double, 3> velocity)
    : position_(position),
      velocity_(velocity),
      coordinate_up_{{0., up[0], up[1], up[2]}},
      four_velocity_{{1.0, velocity[0], velocity[1], velocity[2]}},
      up_(coordinate_up_),
      projection_(std::move(projection)),
      resolution_(resolution),
      center_rays_(center_rays),
      start_time_(start_time),
      interval_(interval),
      num_frames_(num_frames),
      integration_time_(integration_time),
      only_upper_half_(only_upper_half) {
  const ScopedFpeState disabled(false);
  coordinate_direction_ =
      tnsr::A<double, 3>{{0., focus[0] - position[0], focus[1] - position[1],
                          focus[2] - position[2]}};
  direction_ = coordinate_direction_;
  right_ =
      tnsr::A<double, 3>{{0., direction_[2] * up_[3] - direction_[3] * up_[2],
                          direction_[3] * up_[1] - direction_[1] * up_[3],
                          direction_[1] * up_[2] - direction_[2] * up_[1]}};
  validate_projection();
}

void Camera::validate_projection() const {
  // Public projection members can also be populated after default construction.
  if (const auto* pinhole = std::get_if<PerspectiveProjection>(&projection_)) {
    static_cast<void>(PerspectiveProjection{pinhole->opening_angle});
  } else if (const auto* screen =
                 std::get_if<OrthographicProjection>(&projection_)) {
    static_cast<void>(OrthographicProjection{screen->extent});
  }
}

Camera::Camera(CkMigrateMessage* msg) : RaySource(msg) {}

std::unique_ptr<RaySource> Camera::get_clone() const {
  return std::make_unique<Camera>(*this);
}

size_t Camera::num_rays(const size_t /*frame*/) const {
  const size_t y_resolution = only_upper_half_
                                  ? resolution_[1] / 2 + resolution_[1] % 2
                                  : resolution_[1];
  if (resolution_[0] == 0 or y_resolution == 0) {
    throw std::invalid_argument("Camera dimensions must be positive");
  }
  if (resolution_[0] > std::numeric_limits<size_t>::max() / y_resolution) {
    throw std::overflow_error("Camera ray count exceeds size_t");
  }
  return resolution_[0] * y_resolution;
}

std::array<double, 2> Camera::time_bounds(const size_t frame) const {
  const ScopedFpeState disabled(false);
  if (sequence_frame_ and frame != *sequence_frame_) {
    throw std::invalid_argument(
        "Camera is bound to a different sequence frame");
  }
  const double time =
      sequence_frame_ ? start_time_
                      : start_time_ + static_cast<double>(frame) * interval_;
  if (supplied_epoch_ and (frame >= num_frames_ or time != *supplied_epoch_ or
                           not std::isfinite(time - integration_time_))) {
    throw std::invalid_argument(
        "Frame index or epoch disagrees with supplied observer");
  }
  return {{time - integration_time_, time}};
}

namespace {
bool finite_components(const auto& values) {
  for (const double x : values) {
    if (not std::isfinite(x)) {
      return false;
    }
  }
  return true;
}

// Use only the local 3+1 fields. In particular, do not query a second
// time for the determinant or the covariant metric.
struct LaunchMetric {
  double lapse;
  tnsr::AA<double, 3> inverse;
  tnsr::aa<double, 3> metric;
  Scalar<double> determinant;
};
LaunchMetric launch_metric(
    const tuples::tagged_tuple_from_typelist<BackgroundSpacetime::tags>&
        fields) {
  const auto& alpha = get<gr::Tags::Lapse<double>>(fields);
  const auto& beta = get<gr::Tags::Shift<double, 3>>(fields);
  const auto& gamma = get<gr::Tags::InverseSpatialMetric<double, 3>>(fields);
  if (not std::isfinite(get(alpha)) or get(alpha) <= 0. or
      not finite_components(beta) or not finite_components(gamma) or
      not(get<0, 0>(gamma) > 0. and
          get<0, 0>(gamma) * get<1, 1>(gamma) > square(get<0, 1>(gamma)))) {
    throw std::runtime_error("Invalid camera launch fields");
  }
  LaunchMetric result{
      get(alpha), gr::inverse_spacetime_metric(alpha, beta, gamma), {}, {}};
  determinant_and_inverse(make_not_null(&result.determinant),
                          make_not_null(&result.metric), result.inverse);
  if (not(get(result.determinant) < 0.) or
      not std::isfinite(get(result.determinant)) or
      not finite_components(result.metric)) {
    throw std::runtime_error("Invalid camera launch metric");
  }
  return result;
}

using Leg = tnsr::A<double, 3>;
using Metric = tnsr::aa<double, 3>;
void normalize_observer(const gsl::not_null<Leg*> u, const Metric& metric) {
  const double norm = -get(dot_product(*u, *u, metric));
  if (not std::isfinite(norm) or norm <= 0.) {
    throw std::runtime_error(
        "The camera velocity is not timelike at launch. The normal observer "
        "has coordinate velocity -shift.");
  }
  const double factor = 1. / sqrt(norm);
  for (double& x : *u) {
    x *= factor;
  }
}

// Modified Gram-Schmidt in the original order. Compare squared lengths
// in the observer rest space, independent of the units of the up guess.
void spatial_leg(const gsl::not_null<Leg*> leg, const Leg& u,
                 const Metric& metric, const Leg* const forward = nullptr) {
  const auto subtract = [&](const Leg& basis, double sign) {
    const double projection = sign * get(dot_product(*leg, basis, metric));
    for (size_t i = 0; i < 4; ++i) {
      leg->get(i) -= projection * basis.get(i);
    }
  };
  subtract(u, -1.);
  const double original = get(dot_product(*leg, *leg, metric));
  if (not std::isfinite(original) or original <= 0.) {
    throw std::runtime_error("Degenerate camera direction or up vector");
  }
  if (forward != nullptr) {
    subtract(*forward, 1.);
  }
  const double norm = get(dot_product(*leg, *leg, metric));
  if (not std::isfinite(norm) or
      norm <= 64. * std::numeric_limits<double>::epsilon() * original) {
    throw std::runtime_error(
        "Camera up is nearly parallel to the viewing direction");
  }
  const double factor = 1. / sqrt(norm);
  for (double& x : *leg) {
    x *= factor;
  }
}

tnsr::i<double, 3> photon_momentum(const Leg& u, const Leg& direction,
                                   const Metric& metric, double lapse) {
  const auto k = tenex::evaluate<ti::A>(u(ti::A) - direction(ti::A));
  const double energy = lapse * get<0>(k);
  if (not std::isfinite(energy) or energy <= 0.) {
    throw std::runtime_error("Invalid launch energy");
  }
  const auto lower = raise_or_lower_index(k, metric);
  tnsr::i<double, 3> pi{
      {get<1>(lower) / energy, get<2>(lower) / energy, get<3>(lower) / energy}};
  if (not finite_components(pi)) {
    throw std::runtime_error("Nonfinite launch momentum");
  }
  return pi;
}
}  // namespace

Camera Camera::from_observer(const ObserverState& state,
                             Projection::type projection,
                             std::array<size_t, 2> resolution, bool center_rays,
                             double integration_time, bool only_upper_half,
                             std::optional<double> start_time, double interval,
                             size_t num_frames) {
  if (not std::isfinite(state.epoch) or not finite_components(state.position) or
      not finite_components(state.four_velocity) or
      not finite_components(state.forward) or
      not finite_components(state.right) or not finite_components(state.up)) {
    throw std::invalid_argument("Observer event and legs must be finite");
  }
  if (state.four_velocity[0] <= 0.) {
    throw std::invalid_argument(
        "Observer four-velocity must be future directed");
  }
  if (num_frames == 0 or not std::isfinite(interval) or
      not std::isfinite(start_time.value_or(state.epoch)) or
      not std::isfinite(integration_time) or integration_time <= 0.) {
    throw std::invalid_argument("Invalid observer frame schedule or duration");
  }
  const ScopedFpeState disabled(false);
  Camera result{};
  result.coordinate_direction_ = Leg(0.);
  result.coordinate_up_ = Leg(0.);
  result.position_ = tnsr::I<double, 3>{state.position};
  result.four_velocity_ = Leg{state.four_velocity};
  result.direction_ = Leg{state.forward};
  result.right_ = Leg{state.right};
  result.up_ = Leg{state.up};
  for (size_t i = 0; i < 3; ++i) {
    gsl::at(result.velocity_, i) =
        result.four_velocity_.get(i + 1) / state.four_velocity[0];
  }
  result.supplied_epoch_ = state.epoch;
  result.projection_ = std::move(projection);
  result.validate_projection();
  result.resolution_ = resolution;
  result.center_rays_ = center_rays;
  result.start_time_ = start_time.value_or(state.epoch);
  result.interval_ = interval;
  result.num_frames_ = num_frames;
  result.integration_time_ = integration_time;
  result.only_upper_half_ = only_upper_half;
  return result;
}

void Camera::require_initialized() const {
  if (not initialized_) {
    throw std::logic_error("Initialize the camera before using its observer");
  }
}

ObserverState Camera::observer_state() const {
  require_initialized();
  const auto components = [](const Leg& v) {
    return std::array<double, 4>{{v.get(0), v.get(1), v.get(2), v.get(3)}};
  };
  return {time_,
          {position_.get(0), position_.get(1), position_.get(2)},
          components(four_velocity_),
          components(direction_),
          components(up_),
          components(right_)};
}

void Camera::initialize(const size_t frame,
                        const BackgroundSpacetime& background_spacetime) {
  initialized_ = false;
  time_ = time_bounds(frame)[1];
  if (not finite_components(position_) or not finite_components(velocity_) or
      not finite_components(coordinate_direction_) or
      not finite_components(coordinate_up_) or not std::isfinite(time_)) {
    throw std::invalid_argument("Camera pose and epoch must be finite");
  }
  const auto fields = background_spacetime.variables(position_, time_);
  if (not fields) {
    ERROR_NO_TRACE(
        "The background spacetime is not available at the camera position "
        << position_ << " at time " << time_ << ".");
  }
  const ScopedFpeState disabled(false);
  const auto local = launch_metric(*fields);
  lapse_ = local.lapse;
  spacetime_metric_ = local.metric;
  if (supplied_epoch_) {
    const std::array<const Leg*, 4> legs{
        {&four_velocity_, &direction_, &up_, &right_}};
    if (not(four_velocity_.get(0) > 0.)) {
      throw std::invalid_argument("Observer must be future directed");
    }
    // Bound contraction roundoff using absolute terms. Cap the allowance
    // to avoid accepting unresolved norms at extreme boosts.
    for (size_t a = 0; a < 4; ++a) {
      for (size_t b = 0; b <= a; ++b) {
        double sum = 0., scale = 0.;
        for (size_t i = 0; i < 4; ++i) {
          for (size_t j = 0; j < 4; ++j) {
            const double term = gsl::at(legs, a)->get(i) *
                                local.metric.get(i, j) *
                                gsl::at(legs, b)->get(j);
            sum += term;
            scale += std::abs(term);
          }
        }
        const double tolerance =
            128. * std::numeric_limits<double>::epsilon() * std::max(1., scale);
        const double target = a == b ? (a == 0 ? -1. : 1.) : 0.;
        if (not std::isfinite(sum) or tolerance > 1.e-9 or
            std::abs(sum - target) > tolerance) {
          throw std::invalid_argument(
              "Unresolved or invalid observer Gram entry (" +
              std::to_string(a) + "," + std::to_string(b) +
              ") in (u,forward,up,right)");
        }
      }
    }
    Leg oriented{};
    cross_product(make_not_null(&oriented), four_velocity_, direction_, up_,
                  local.inverse, local.determinant);
    if (not(get(dot_product(oriented, right_, local.metric)) > 0.)) {
      throw std::invalid_argument("Observer tetrad has incorrect handedness");
    }
    initialized_ = true;
    return;
  }
  four_velocity_ = Leg{{1., velocity_[0], velocity_[1], velocity_[2]}};
  normalize_observer(make_not_null(&four_velocity_), spacetime_metric_);
  direction_ = coordinate_direction_;
  up_ = coordinate_up_;
  // Avoid underflow or overflow when squaring unusually scaled guesses.
  for (auto* leg : {&direction_, &up_}) {
    double scale = 0.;
    for (double x : *leg) {
      scale = std::max(scale, std::abs(x));
    }
    if (scale > 1.e100 or (scale > 0. and scale < 1.e-100)) {
      for (double& x : *leg) {
        x /= scale;
      }
    }
  }
  spatial_leg(make_not_null(&direction_), four_velocity_, spacetime_metric_);
  spatial_leg(make_not_null(&up_), four_velocity_, spacetime_metric_,
              &direction_);
  cross_product(make_not_null(&right_), four_velocity_, direction_, up_,
                local.inverse, local.determinant);
  if (not finite_components(right_)) {
    throw std::runtime_error("Nonfinite camera tetrad");
  }
  initialized_ = true;
}

std::array<double, 2> Camera::screen_coordinates(size_t ray_index) const {
  const size_t x_index = ray_index % resolution_[0];
  const size_t y_index = ray_index / resolution_[0];
  if (center_rays_) {
    // Center rays in pixels
    return {(static_cast<double>(x_index) + 0.5) /
                static_cast<double>(resolution_[0]),
            (static_cast<double>(y_index) + 0.5) /
                static_cast<double>(resolution_[1])};
  } else {
    // Distribute rays from edge to edge (center only if single ray)
    return {resolution_[0] == 1 ? 0.5
                                : static_cast<double>(x_index) /
                                      static_cast<double>(resolution_[0] - 1),
            resolution_[1] == 1 ? 0.5
                                : static_cast<double>(y_index) /
                                      static_cast<double>(resolution_[1] - 1)};
  }
}

tnsr::i<double, 3> Camera::momentum(
    const tnsr::A<double, 3>& view_direction) const {
  return photon_momentum(four_velocity_, view_direction, spacetime_metric_,
                         lapse_);
}

ScreenDirection Camera::screen_direction(
    const std::array<double, 2>& pixel_index,
    const double pole_tolerance) const {
  return ray_tracing::screen_direction(
      projection_, resolution_, center_rays_, pixel_index, rest_frame_forward,
      rest_frame_right, rest_frame_up, pole_tolerance);
}

tnsr::A<double, 3> Camera::lift(
    const std::array<double, 3>& rest_frame_vector) const {
  // Components are ordered (right, forward, up)
  require_initialized();
  return tenex::evaluate<ti::A>(rest_frame_vector[0] * right_(ti::A) +
                                rest_frame_vector[1] * direction_(ti::A) +
                                rest_frame_vector[2] * up_(ti::A));
}

tnsr::i<double, 3> Camera::launch_momentum(
    const std::array<double, 3>& rest_frame_direction) const {
  return momentum(lift(rest_frame_direction));
}

double Camera::launch_energy(
    const std::array<double, 3>& rest_frame_direction) const {
  // k^0 = u^0 - nu^0
  return lapse_ * (get<0>(four_velocity_) - get<0>(lift(rest_frame_direction)));
}

tnsr::i<double, 3> Camera::launch_variation(
    const std::array<double, 3>& rest_frame_direction,
    const std::array<double, 3>& rest_frame_tangent) const {
  const auto momentum = launch_momentum(rest_frame_direction);
  const double energy = launch_energy(rest_frame_direction);
  const auto tangent = lift(rest_frame_tangent);
  const auto tangent_lower = raise_or_lower_index(tangent, spacetime_metric_);
  tnsr::i<double, 3> result{};
  for (size_t i = 0; i < 3; ++i) {
    result.get(i) = (-tangent_lower.get(i + 1) +
                     momentum.get(i) * lapse_ * get<0>(tangent)) /
                    energy;
  }
  return result;
}

tuples::tagged_tuple_from_typelist<typename Camera::tags> Camera::operator()(
    size_t ray_index, const BackgroundSpacetime& background_spacetime) const {
  require_initialized();
  const auto [x_frac, y_frac] = screen_coordinates(ray_index);
  // Screen coordinates in [-1, 1], with the y-axis pointing down
  const double x_screen = 2.0 * x_frac - 1.0;
  const double y_screen = 2.0 * y_frac - 1.0;
  return std::visit(
      Overloader{
          [&](const PerspectiveProjection& perspective) {
            const double x_angle =
                x_screen * tan(perspective.opening_angle[0] * M_PI / 360.0);
            const double y_angle =
                y_screen * tan(perspective.opening_angle[1] * M_PI / 360.0);
            const double norm = sqrt(1.0 + square(x_angle) + square(y_angle));
            const auto view_direction = tenex::evaluate<ti::A>(
                (direction_(ti::A) + x_angle * right_(ti::A) -
                 y_angle * up_(ti::A)) /
                norm);
            return tuples::tagged_tuple_from_typelist<typename Camera::tags>{
                time_, position_, momentum(view_direction), -integration_time_};
          },
          [&](const OrthographicProjection& orthographic) {
            const ScopedFpeState disabled(false);
            const double x_offset = 0.5 * x_screen * orthographic.extent[0];
            const double y_offset = 0.5 * y_screen * orthographic.extent[1];
            tnsr::I<double, 3> position = position_;
            for (size_t i = 0; i < 3; ++i) {
              position.get(i) +=
                  x_offset * right_.get(i + 1) - y_offset * up_.get(i + 1);
            }
            if (not finite_components(position)) {
              throw std::runtime_error("Nonfinite orthographic position");
            }
            const auto fields = background_spacetime.variables(position, time_);
            if (not fields) {
              throw RayTracer_detail::BackgroundUnavailable{};
            }
            const auto local = launch_metric(*fields);
            auto u = four_velocity_;
            auto d = direction_;
            normalize_observer(make_not_null(&u), local.metric);
            spatial_leg(make_not_null(&d), u, local.metric);
            return tuples::tagged_tuple_from_typelist<typename Camera::tags>{
                time_, std::move(position),
                photon_momentum(u, d, local.metric, local.lapse),
                -integration_time_};
          },
          [&](const SphericalProjection& spherical) {
            // Longitude (positive to the right) and latitude (positive up)
            const double longitude =
                0.5 * x_screen * spherical.angular_extent[0] * M_PI / 180.0;
            const double latitude =
                -0.5 * y_screen * spherical.angular_extent[1] * M_PI / 180.0;
            // Unit vector because the tetrad is orthonormal
            const auto view_direction = tenex::evaluate<ti::A>(
                cos(latitude) * (cos(longitude) * direction_(ti::A) +
                                 sin(longitude) * right_(ti::A)) +
                sin(latitude) * up_(ti::A));
            return tuples::tagged_tuple_from_typelist<typename Camera::tags>{
                time_, position_, momentum(view_direction), -integration_time_};
          }},
      projection_);
}

void Camera::pup(PUP::er& p) {
  RaySource::pup(p);
  p | position_;
  p | velocity_;
  p | coordinate_direction_;
  p | coordinate_up_;
  p | four_velocity_;
  p | direction_;
  p | up_;
  p | right_;
  p | projection_;
  p | resolution_;
  p | center_rays_;
  p | start_time_;
  p | interval_;
  p | num_frames_;
  p | integration_time_;
  p | only_upper_half_;
  // Also serialize cached quantities that are computed during initialization
  p | time_;
  p | spacetime_metric_;
  p | lapse_;
  p | supplied_epoch_;
  p | sequence_frame_;
  if (p.isUnpacking() and sequence_frame_ and
      (not supplied_epoch_ or *sequence_frame_ >= num_frames_ or
       *supplied_epoch_ != start_time_ or interval_ != 0.)) {
    throw std::invalid_argument("Invalid restored sequence frame");
  }
  p | initialized_;
  if (p.isUnpacking() and supplied_epoch_) {
    if (not std::isfinite(*supplied_epoch_) or
        not finite_components(four_velocity_) or four_velocity_.get(0) <= 0.) {
      throw std::invalid_argument(
          "Invalid restored observer epoch or four-velocity");
    }
    initialized_ = false;
    const ScopedFpeState disabled(false);
    for (size_t i = 0; i < 3; ++i) {
      gsl::at(velocity_, i) = four_velocity_.get(i + 1) / four_velocity_.get(0);
    }
  }
}

bool operator==(const Camera& lhs, const Camera& rhs) {
  return lhs.sequence_frame_ == rhs.sequence_frame_ and
         lhs.supplied_epoch_ == rhs.supplied_epoch_ and
         lhs.position_ == rhs.position_ and lhs.velocity_ == rhs.velocity_ and
         lhs.coordinate_direction_ == rhs.coordinate_direction_ and
         lhs.coordinate_up_ == rhs.coordinate_up_ and
         lhs.four_velocity_ == rhs.four_velocity_ and
         lhs.direction_ == rhs.direction_ and lhs.up_ == rhs.up_ and
         lhs.right_ == rhs.right_ and lhs.projection_ == rhs.projection_ and
         lhs.resolution_ == rhs.resolution_ and
         lhs.center_rays_ == rhs.center_rays_ and
         lhs.start_time_ == rhs.start_time_ and
         lhs.interval_ == rhs.interval_ and
         lhs.num_frames_ == rhs.num_frames_ and
         lhs.integration_time_ == rhs.integration_time_ and
         lhs.only_upper_half_ == rhs.only_upper_half_ and
         lhs.time_ == rhs.time_ and
         lhs.spacetime_metric_ == rhs.spacetime_metric_ and
         lhs.lapse_ == rhs.lapse_;
}

bool operator!=(const Camera& lhs, const Camera& rhs) {
  return not(lhs == rhs);
}

// NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
PUP::able::PUP_ID Camera::my_PUP_ID = 0;

}  // namespace ray_tracing
