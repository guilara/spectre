// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "DataStructures/Tensor/EagerMath/CrossProduct.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Math.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/StdHelpers.hpp"

// Regression tests of the angular light beams (`trace_light_beams`) against
// references that don't use the production beam solver:
//
// 1. Schwarzschild deflection and magnification against a one-dimensional
//    quadrature of the orbit, matched to the finite-radius readout.
// 2. Moving camera in Minkowski spacetime against special-relativistic
//    aberration, which has no shear.
// 3. Location and parity of the primary Schwarzschild critical curve.
// 4. Three-ray solid-angle estimate (Riazuelo, arXiv:1511.06025, Sec. V.B)
//    and the five-ray centered columns, both from the same five separately
//    integrated rays (composed in this file from `Camera::launch_momentum`
//    and `RayTracer_detail::integrate_ray`).
//
// Conventions: the camera axes c_1, c_2 returned by `screen_direction`
// satisfy c_1 x c_2 = n_c, so the signed determinant
// D = n_* . (S_1 x S_2) is +1 in flat spacetime for a static camera.
// Numerical controls are separate: launch offset h (Tests 3, 4), stencil scale
// eta of the beam, ODE tolerances, the dense-output root (bisected to
// roundoff) and the quadrature resolution of the reference.

namespace ray_tracing {
namespace {

using Vector = std::array<double, 3>;
using Columns = std::array<Vector, 2>;
using Schwarzschild = WrappedGr<gr::Solutions::KerrSchild>;
using Flat = WrappedGr<gr::Solutions::Minkowski<3>>;

constexpr double mass = 1.0;
constexpr double observer_radius = 30.0;
// Numerical settings of the beam under test
constexpr double beam_tolerance = 1.e-10;
constexpr double beam_stencil_scale = 1.e-5;
// Numerical settings of independently integrated rays
constexpr double ray_tolerance = 1.e-12;
// Proposed mixed bounds |x - x_ref| <= a + r |x_ref|
constexpr double flat_absolute = 1.e-8;
constexpr double flat_relative = 1.e-8;
constexpr double curved_absolute = 1.e-7;
constexpr double curved_relative = 1.e-5;

Vector cross(const Vector& lhs, const Vector& rhs) {
  const auto result =
      cross_product(tnsr::I<double, 3>{lhs}, tnsr::I<double, 3>{rhs});
  return {{get<0>(result), get<1>(result), get<2>(result)}};
}

// Catch can't find SpECTRE's `operator<<` for `std::array` from its own
// namespace, so format vectors for diagnostic messages here
std::string format_vector(const Vector& vector) {
  std::ostringstream os{};
  os.precision(17);
  os << "(" << vector[0] << ", " << vector[1] << ", " << vector[2] << ")";
  return os.str();
}

bool within(const double actual, const double expected, const double absolute,
            const double relative) {
  return std::abs(actual - expected) <=
         absolute + relative * std::abs(expected);
}

bool within(const Vector& actual, const Vector& expected, const double absolute,
            const double relative) {
  return magnitude(actual - expected) <=
         absolute + relative * magnitude(expected);
}

double angular_separation(const Vector& lhs, const Vector& rhs) {
  return atan2(magnitude(cross(lhs, rhs)), dot(lhs, rhs));
}

Vector part(const std::array<double, 7>& entries, const size_t offset) {
  return {{gsl::at(entries, offset), gsl::at(entries, offset + 1),
           gsl::at(entries, offset + 2)}};
}

// Signed determinant, Gram matrix and singular values of the 3x2 matrix
// S = (S_1, S_2) on the sky sphere at the unit direction n
struct Readout {
  // n . (S_1 x S_2)
  double determinant{};
  // det(J) with J_aA = e_a . S_A for orthonormal e_1 x e_2 = n
  double determinant_from_jacobian{};
  double gram_11{};
  double gram_22{};
  double gram_12{};
  double sigma_max{};
  double sigma_min{};
};

Readout make_readout(const Vector& sky_direction, const Columns& columns) {
  const auto& s_1 = columns[0];
  const auto& s_2 = columns[1];
  Readout result{};
  result.determinant = dot(sky_direction, cross(s_1, s_2));
  const Vector axis = std::abs(sky_direction[2]) < 0.9 ? Vector{{0., 0., 1.}}
                                                       : Vector{{1., 0., 0.}};
  const auto axis_cross_n = cross(axis, sky_direction);
  const Vector e_1 = axis_cross_n / magnitude(axis_cross_n);
  const Vector e_2 = cross(sky_direction, e_1);
  result.determinant_from_jacobian =
      dot(e_1, s_1) * dot(e_2, s_2) - dot(e_1, s_2) * dot(e_2, s_1);
  result.gram_11 = dot(s_1, s_1);
  result.gram_22 = dot(s_2, s_2);
  result.gram_12 = dot(s_1, s_2);
  const double trace = result.gram_11 + result.gram_22;
  const double discriminant = sqrt(square(result.gram_11 - result.gram_22) +
                                   4.0 * square(result.gram_12));
  result.sigma_max = sqrt(0.5 * (trace + discriminant));
  result.sigma_min = sqrt(std::max(0.5 * (trace - discriminant), 0.0));
  return result;
}

// Checks of a beam in a regular escape fixture. Returns false (and fails) if
// the beam or its central ray didn't reach its own root cleanly.
bool check_regular_beam(const LightBeam& beam, const double target_radius) {
  CAPTURE(beam.status);
  CAPTURE(beam.ray_status);
  CHECK(beam.status == LightBeamStatus::Valid);
  CHECK(beam.ray_status == RayStatus::Escaped);
  if (beam.status != LightBeamStatus::Valid or
      beam.ray_status != RayStatus::Escaped) {
    return false;
  }
  const auto position = part(beam.crossing_state, 0);
  CHECK(within(magnitude(position), target_radius, 0.0, 1.e-10));
  for (size_t a = 0; a < 2; ++a) {
    CAPTURE(a);
    const auto& sky_column = gsl::at(beam.sky_jacobian, a);
    const auto sphere_position = part(gsl::at(beam.sphere_columns, a), 0);
    const auto equal_time_position = part(gsl::at(beam.columns, a), 0);
    // n_* . S_A = 0
    CHECK(std::abs(dot(beam.sky_direction, sky_column)) <=
          1.e-12 * magnitude(sky_column));
    // x . X*_A = 0: the crossing correction was applied once
    CHECK(std::abs(dot(position, sphere_position)) <=
          1.e-12 * target_radius *
              std::max(magnitude(sphere_position),
                       magnitude(equal_time_position)));
  }
  return true;
}

template <typename Background>
std::vector<LightBeam> trace_beams(
    Background& background_spacetime, Camera& camera,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const double target_radius) {
  TraceOptions options{};
  options.abs_tol = beam_tolerance;
  options.rel_tol = beam_tolerance;
  LightBeamOptions beam_options{};
  beam_options.target_radius = target_radius;
  beam_options.length_scale = target_radius;
  beam_options.stencil_scale = beam_stencil_scale;
  return trace_light_beams(make_not_null(&background_spacetime),
                           make_not_null(&camera), /* frame */ 0, pixel_indices,
                           options, beam_options);
}

// ---------------------------------------------------------------------------
// Independent Schwarzschild reference (Tests 1 and 3). Only uses the orbit
// quadrature, not the production ray, beam or projection routines.

double radial_cubic(const double radius, const double impact_parameter,
                    const double bh_mass) {
  return square(radius) * radius - square(impact_parameter) * radius +
         2.0 * bh_mass * square(impact_parameter);
}

// Outer root r_p of r^3 - b^2 r + 2 M b^2 in (3M, r_o), i.e. H(r_p) = 0
double turning_radius(const double impact_parameter, const double bh_mass) {
  double inside = bh_mass > 0.0 ? 3.0 * bh_mass : 0.5 * impact_parameter;
  double outside = observer_radius;
  for (size_t iteration = 0; iteration < 400; ++iteration) {
    const double middle = 0.5 * (inside + outside);
    if (middle == inside or middle == outside) {
      break;
    }
    if (radial_cubic(middle, impact_parameter, bh_mass) < 0.0) {
      inside = middle;
    } else {
      outside = middle;
    }
  }
  return 0.5 * (inside + outside);
}

// int_{r_p}^{r_u} b dr / (r^2 sqrt(H)) with r = r_p + (r_u - r_p) s^2 and the
// factored H = (r - r_p)(r^2 + r r_p + r_p^2 - b^2) / r^3, so the integrand
// 2 b sqrt(r_u - r_p) / sqrt(r (r^2 + r r_p + r_p^2 - b^2)) is regular at
// s = 0. Composite Simpson rule.
double swept_angle(const double impact_parameter, const double turning,
                   const double upper, const size_t num_intervals) {
  const double length = upper - turning;
  const auto integrand = [&](const double s) {
    const double radius = turning + length * square(s);
    const double factor = square(radius) + radius * turning + square(turning) -
                          square(impact_parameter);
    return 2.0 * impact_parameter * sqrt(length) / sqrt(radius * factor);
  };
  double sum = integrand(0.0) + integrand(1.0);
  for (size_t k = 1; k < num_intervals; ++k) {
    sum +=
        (k % 2 == 1 ? 4.0 : 2.0) *
        integrand(static_cast<double>(k) / static_cast<double>(num_intervals));
  }
  return sum / (3.0 * static_cast<double>(num_intervals));
}

double impact_parameter(const double viewing_angle, const double bh_mass) {
  return observer_radius * sin(viewing_angle) /
         sqrt(1.0 - 2.0 * bh_mass / observer_radius);
}

// Unwrapped angle chi_R of n_* = -Pi / |Pi| at the crossing of |x| = R for
// ingoing Kerr-Schild time dt_KS = dt + 2M dr / (r f). The camera is static at
// (r_o, 0, 0) and launches along (-cos(delta), sin(delta), 0) in its static
// orthonormal frame.
double sky_angle(const double viewing_angle, const double bh_mass,
                 const double target_radius,
                 const size_t num_intervals = 2048) {
  const double b = impact_parameter(viewing_angle, bh_mass);
  const double turning = turning_radius(b, bh_mass);
  const double swept = swept_angle(b, turning, observer_radius, num_intervals) +
                       swept_angle(b, turning, target_radius, num_intervals);
  const double lapse_squared = 1.0 - 2.0 * bh_mass / target_radius;
  const double potential =
      1.0 - square(b) * lapse_squared / square(target_radius);
  return swept + atan2(b / target_radius,
                       (sqrt(potential) - 2.0 * bh_mass / target_radius) /
                           lapse_squared);
}

struct AngleDerivative {
  // Richardson extrapolation of the centered differences with steps h/2 and
  // h/4
  double value{};
  // |R(h/2, h/4) - R(h, h/2)|, a conservative estimate of the error of
  // `value`. (The raw difference of the centered differences is the O(h^2)
  // term that the extrapolation removes, so it doesn't measure the accuracy.)
  double extrapolation_difference{};
};

AngleDerivative sky_angle_derivative(const double viewing_angle,
                                     const double bh_mass,
                                     const double target_radius,
                                     const double step = 1.e-3) {
  const auto centered = [&](const double h) {
    return (sky_angle(viewing_angle + h, bh_mass, target_radius) -
            sky_angle(viewing_angle - h, bh_mass, target_radius)) /
           (2.0 * h);
  };
  const double coarse = centered(step);
  const double medium = centered(0.5 * step);
  const double fine = centered(0.25 * step);
  const double coarse_extrapolation = (4.0 * medium - coarse) / 3.0;
  const double fine_extrapolation = (4.0 * fine - medium) / 3.0;
  return {fine_extrapolation,
          std::abs(fine_extrapolation - coarse_extrapolation)};
}

struct SchwarzschildReference {
  double sky_angle{};
  Vector sky_direction{};
  double derivative{};
  double derivative_extrapolation_difference{};
  double determinant{};
  double sigma_max{};
  double sigma_min{};
};

SchwarzschildReference schwarzschild_reference(const double viewing_angle,
                                               const double bh_mass,
                                               const double target_radius) {
  SchwarzschildReference result{};
  result.sky_angle = sky_angle(viewing_angle, bh_mass, target_radius);
  result.sky_direction = {{cos(result.sky_angle), sin(result.sky_angle), 0.0}};
  const auto derivative =
      sky_angle_derivative(viewing_angle, bh_mass, target_radius);
  result.derivative = derivative.value;
  result.derivative_extrapolation_difference =
      derivative.extrapolation_difference;
  // delta increases away from the inward axis, hence the sign
  result.determinant =
      -sin(result.sky_angle) / sin(viewing_angle) * result.derivative;
  const double radial_stretch = std::abs(result.derivative);
  const double tangential_stretch =
      std::abs(sin(result.sky_angle)) / sin(viewing_angle);
  result.sigma_max = std::max(radial_stretch, tangential_stretch);
  result.sigma_min = std::min(radial_stretch, tangential_stretch);
  return result;
}

// Static camera at (r_o, 0, 0) looking at the origin with a full panorama.
// Its forward, right and up axes are -e_r, e_y and e_z of the static frame,
// so on the equator the longitude is the viewing angle delta.
Camera make_equatorial_camera() {
  return Camera{{{observer_radius, 0.0, 0.0}},
                {{0.0, 0.0, 0.0}},
                /* up */ {{0.0, 0.0, 1.0}},
                SphericalProjection{{{360.0, 180.0}}},
                /* resolution */ {{2, 1}},
                /* center_rays */ true,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                /* integration_time */ 1000.0,
                /* only_upper_half */ false,
                /* velocity */ {{0.0, 0.0, 0.0}}};
}

// Longitude lambda = s_1 pi with s_1 = i_1 + 1/2 - 1 for this grid
std::array<double, 2> equatorial_pixel(const double viewing_angle) {
  return {{viewing_angle / M_PI + 0.5, 0.0}};
}

// The launch direction -cos(delta) e_r + sin(delta) e_y in the static
// orthonormal frame at (r_o, 0, 0) of Kerr-Schild coordinates, where
// e_r = (H / sqrt(f), sqrt(f), 0, 0) with H = 2M/r_o and f = 1 - H
tnsr::A<double, 3> static_frame_direction(const double viewing_angle,
                                          const double bh_mass) {
  const double h = 2.0 * bh_mass / observer_radius;
  const double f = 1.0 - h;
  return tnsr::A<double, 3>{
      {{-cos(viewing_angle) * h / sqrt(f), -cos(viewing_angle) * sqrt(f),
        sin(viewing_angle), 0.0}}};
}

void check_equatorial_setup(const Camera& camera, const double viewing_angle,
                            const double bh_mass) {
  INFO("The camera realizes the viewing angle in its static frame");
  const auto screen = camera.screen_direction(equatorial_pixel(viewing_angle));
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  CHECK_ITERABLE_CUSTOM_APPROX(camera.lift(screen.direction),
                               static_frame_direction(viewing_angle, bh_mass),
                               custom_approx);
}

// ---------------------------------------------------------------------------
// Moving camera in Minkowski spacetime (Tests 2 and 4)

// Oblique velocity direction, away from the grid axes
constexpr Vector velocity_direction{{1.0 / 3.0, 2.0 / 3.0, -2.0 / 3.0}};
const Vector camera_position{{3.0, -2.0, 1.0}};

struct BoostedView {
  double speed{};
  Vector view{};
  Vector velocity{};
  double gamma{};
  double v_dot_n{};
};

BoostedView make_boosted_view(const double speed, const Vector& view) {
  BoostedView result{speed, view, speed * velocity_direction, 0.0, 0.0};
  result.gamma = 1.0 / sqrt(1.0 - square(speed));
  result.v_dot_n = dot(result.velocity, view);
  return result;
}

// The boost of the view direction n_c from the camera rest frame (with axes
// related to the lab by a pure boost) to the lab
tnsr::A<double, 3> boosted_direction(const BoostedView& boost) {
  Vector spatial = boost.view;
  if (boost.speed > 0.0) {
    spatial += (boost.gamma - 1.0) * boost.v_dot_n / square(boost.speed) *
               boost.velocity;
  }
  return tnsr::A<double, 3>{
      {{boost.gamma * boost.v_dot_n, spatial[0], spatial[1], spatial[2]}}};
}

// Camera whose forward axis is the boosted view direction. The camera
// orthonormalizes the coordinate direction d against u, which gives the boost
// of d + (gamma - 1)(v.d) v / v^2, so choose
// d = n_c - (gamma - 1) / gamma (v.n_c) v / v^2.
Camera make_moving_camera(const BoostedView& boost) {
  Vector coordinate_direction = boost.view;
  if (boost.speed > 0.0) {
    coordinate_direction -= (boost.gamma - 1.0) / boost.gamma * boost.v_dot_n /
                            square(boost.speed) * boost.velocity;
  }
  const Vector up =
      std::abs(coordinate_direction[2]) < 0.9 * magnitude(coordinate_direction)
          ? Vector{{0.0, 0.0, 1.0}}
          : Vector{{1.0, 0.0, 0.0}};
  return Camera{camera_position,
                camera_position + coordinate_direction,
                up,
                PerspectiveProjection{{{10.0, 10.0}}},
                /* resolution */ {{1, 1}},
                /* center_rays */ true,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                /* integration_time */ 1000.0,
                /* only_upper_half */ false,
                boost.velocity};
}

constexpr std::array<double, 2> center_pixel{{0.0, 0.0}};

// ---------------------------------------------------------------------------
// Independently integrated ordinary rays (Test 4)

struct IndependentRay {
  RayStatus status = RayStatus::Failed;
  RayTracer_detail::CrossingSearch search{};
  Vector sky_direction{};
};

// Launch a single seven-state ray along the rest-frame direction and stop at
// its own first outward crossing of |x| = R on the dense output. The camera
// must be initialized.
IndependentRay trace_independent_ray(
    const BackgroundSpacetime& background_spacetime, const Camera& camera,
    const Vector& rest_frame_direction, const double target_radius) {
  TraceOptions options{};
  options.abs_tol = ray_tolerance;
  options.rel_tol = ray_tolerance;
  options.num_output_steps = 0;
  const auto momentum = camera.launch_momentum(rest_frame_direction);
  const auto& position = camera.position();
  RayTracer_detail::Vars state{{get<0>(position), get<1>(position),
                                get<2>(position), get<0>(momentum),
                                get<1>(momentum), get<2>(momentum), 0.0}};
  IndependentRay result{};
  result.search.radius = target_radius;
  result.search.grazing_tolerance = 1.e-3;
  result.search.num_samples = 8;
  try {
    result.status = RayTracer_detail::integrate_ray(
        make_not_null(&state), camera.time(), -camera.integration_time(),
        background_spacetime, options, std::nullopt, 0,
        std::optional{make_not_null(&result.search)});
  } catch (const RayTracer_detail::BackgroundUnavailable& /*e*/) {
    result.status = RayStatus::OutsideBackground;
  }
  if (result.status != RayStatus::Escaped) {
    result.search.time = std::nullopt;
  }
  const Vector pi{{state[3], state[4], state[5]}};
  result.sky_direction = -pi / magnitude(pi);
  return result;
}

bool check_independent_ray(const IndependentRay& ray,
                           const std::string& label) {
  CAPTURE(label);
  CAPTURE(ray.status);
  CAPTURE(ray.search.grazing);
  CAPTURE(ray.search.ambiguous);
  CHECK(ray.status == RayStatus::Escaped);
  CHECK(ray.search.time.has_value());
  CHECK_FALSE(ray.search.grazing);
  CHECK_FALSE(ray.search.ambiguous);
  return ray.status == RayStatus::Escaped and ray.search.time.has_value() and
         not ray.search.grazing and not ray.search.ambiguous;
}

}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE(
    "Unit.ParallelAlgorithms.RayTracer.BeamRegression.SchwarzschildDeflection",
    "[Unit][ParallelAlgorithms]") {
  const std::vector<double> viewing_angles_degrees{15.0, 25.0, 45.0, 70.0};
  {
    INFO("Reference: flat limit chi_R = pi - delta and D = +1");
    for (const double degrees : viewing_angles_degrees) {
      const double viewing_angle = degrees * M_PI / 180.0;
      CAPTURE(degrees);
      for (const double target_radius : {60.0, 100.0}) {
        CAPTURE(target_radius);
        const auto reference =
            schwarzschild_reference(viewing_angle, 0.0, target_radius);
        CAPTURE(reference.sky_angle);
        CAPTURE(reference.determinant);
        CHECK(within(reference.sky_angle, M_PI - viewing_angle, 1.e-12, 0.0));
        CHECK(within(reference.determinant, 1.0, 1.e-9, 0.0));
      }
    }
  }
  {
    INFO("Reference: turning point and quadrature converge independently");
    for (const double degrees : viewing_angles_degrees) {
      const double viewing_angle = degrees * M_PI / 180.0;
      CAPTURE(degrees);
      const double b = impact_parameter(viewing_angle, mass);
      CAPTURE(b);
      REQUIRE(b > 3.0 * sqrt(3.0) * mass);
      const double turning = turning_radius(b, mass);
      CAPTURE(turning);
      CHECK(turning > 3.0 * mass);
      CHECK(turning < observer_radius);
      CHECK(std::abs(radial_cubic(turning, b, mass)) <=
            1.e-12 * square(turning) * turning);
      const double coarse = sky_angle(viewing_angle, mass, 100.0, 1024);
      const double fine = sky_angle(viewing_angle, mass, 100.0, 2048);
      CAPTURE(fine - coarse);
      CHECK(std::abs(fine - coarse) < 1.e-10);
      const auto derivative = sky_angle_derivative(viewing_angle, mass, 100.0);
      CAPTURE(derivative.value);
      CAPTURE(derivative.extrapolation_difference);
      // Well below the relative comparison budget of the derivatives
      CHECK(derivative.extrapolation_difference <
            0.1 * curved_relative * std::max(1.0, std::abs(derivative.value)));
    }
  }
  Schwarzschild background_spacetime{{/* mass */ mass,
                                      /* spin */ {{0., 0., 0.}},
                                      /* center */ {{0., 0., 0.}}}};
  auto camera = make_equatorial_camera();
  std::vector<std::array<double, 2>> pixel_indices{};
  for (const double degrees : viewing_angles_degrees) {
    pixel_indices.push_back(equatorial_pixel(degrees * M_PI / 180.0));
  }
  // A second escape radius exposes missing endpoint terms
  for (const double target_radius : {100.0, 60.0}) {
    const auto beams =
        trace_beams(background_spacetime, camera, pixel_indices, target_radius);
    REQUIRE(beams.size() == pixel_indices.size());
    for (size_t p = 0; p < beams.size(); ++p) {
      const double degrees = viewing_angles_degrees[p];
      const double viewing_angle = degrees * M_PI / 180.0;
      const auto& beam = beams[p];
      INFO("fixture=Schwarzschild M=1 a=0 r_o=30 static camera, R="
           << target_radius << ", delta=" << viewing_angle << " rad ("
           << degrees << " deg), beam status=" << beam.status << ", ray status="
           << beam.ray_status << ", abs_tol=rel_tol=" << beam_tolerance
           << ", stencil_scale=" << beam_stencil_scale
           << ", reference: Simpson 2048 intervals, derivative steps 1e-3, "
              "5e-4 and 2.5e-4 with Richardson");
      check_equatorial_setup(camera, viewing_angle, mass);
      if (not check_regular_beam(beam, target_radius)) {
        continue;
      }
      const auto reference =
          schwarzschild_reference(viewing_angle, mass, target_radius);
      const auto actual = make_readout(beam.sky_direction, beam.sky_jacobian);
      const double separation =
          angular_separation(beam.sky_direction, reference.sky_direction);
      CAPTURE(reference.sky_angle);
      CAPTURE(reference.sky_direction);
      CAPTURE(beam.sky_direction);
      CAPTURE(separation);
      CAPTURE(reference.determinant);
      CAPTURE(actual.determinant);
      CAPTURE(actual.determinant_from_jacobian);
      CAPTURE(reference.sigma_max);
      CAPTURE(actual.sigma_max);
      CAPTURE(reference.sigma_min);
      CAPTURE(actual.sigma_min);
      CHECK(separation <= curved_absolute);
      CHECK(within(actual.determinant, reference.determinant, curved_absolute,
                   curved_relative));
      CHECK(within(actual.determinant_from_jacobian, actual.determinant, 1.e-12,
                   1.e-10));
      CHECK(within(actual.sigma_max, reference.sigma_max, curved_absolute,
                   curved_relative));
      CHECK(within(actual.sigma_min, reference.sigma_min, curved_absolute,
                   curved_relative));
      CHECK(within(actual.sigma_max * actual.sigma_min,
                   std::abs(actual.determinant), 1.e-10, 1.e-8));
      CHECK((actual.determinant > 0.0) == (reference.determinant > 0.0));
      const double magnification = 1.0 / std::abs(actual.determinant);
      const double reference_magnification =
          1.0 / std::abs(reference.determinant);
      CAPTURE(magnification);
      CAPTURE(reference_magnification);
      CHECK(within(magnification, reference_magnification, curved_absolute,
                   curved_relative));
    }
  }
}

// [[TimeOut, 10]]
SPECTRE_TEST_CASE(
    "Unit.ParallelAlgorithms.RayTracer.BeamRegression.MovingMinkowski",
    "[Unit][ParallelAlgorithms]") {
  Flat background_spacetime{};
  const Vector transverse{{2.0 / sqrt(5.0), -1.0 / sqrt(5.0), 0.0}};
  const Vector third_axis = cross(velocity_direction, transverse);
  const Vector oblique_sum = velocity_direction + transverse + third_axis;
  const std::vector<std::pair<std::string, Vector>> views{
      {"parallel", velocity_direction},
      {"antiparallel", -velocity_direction},
      {"transverse", transverse},
      {"oblique", oblique_sum / magnitude(oblique_sum)}};
  for (const double speed : {0.0, 0.45, 0.8}) {
    for (const auto& [view_name, view] : views) {
      const auto boost = make_boosted_view(speed, view);
      auto camera = make_moving_camera(boost);
      // Special-relativistic references, independent of the ray state
      const double expected_energy = boost.gamma * (1.0 - boost.v_dot_n);
      Vector expected_direction = view;
      if (speed > 0.0) {
        expected_direction =
            (view + ((boost.gamma - 1.0) * boost.v_dot_n / square(speed) -
                     boost.gamma) *
                        boost.velocity) /
            expected_energy;
      }
      std::optional<Columns> first_sky_jacobian{};
      for (const double target_radius : {50.0, 400.0}) {
        const auto beams = trace_beams(background_spacetime, camera,
                                       {center_pixel}, target_radius);
        REQUIRE(beams.size() == 1);
        const auto& beam = beams[0];
        INFO("fixture=Minkowski moving camera at "
             << format_vector(camera_position) << ", velocity="
             << format_vector(boost.velocity) << " (speed " << speed
             << "), view=" << view_name << " n_c=" << format_vector(view)
             << ", R=" << target_radius << ", beam status=" << beam.status
             << ", ray status=" << beam.ray_status << ", abs_tol=rel_tol="
             << beam_tolerance << ", stencil_scale=" << beam_stencil_scale);
        {
          INFO("The tetrad lifts n_c through a pure boost");
          const auto screen = camera.screen_direction(center_pixel);
          const Approx custom_approx =
              Approx::custom().epsilon(1.e-12).scale(1.0);
          CHECK_ITERABLE_CUSTOM_APPROX(camera.lift(screen.direction),
                                       boosted_direction(boost), custom_approx);
        }
        if (not check_regular_beam(beam, target_radius)) {
          continue;
        }
        const auto actual = make_readout(beam.sky_direction, beam.sky_jacobian);
        const double expected_scale = 1.0 / square(expected_energy);
        CAPTURE(expected_energy);
        CAPTURE(beam.launch_energy);
        CAPTURE(expected_direction);
        CAPTURE(beam.sky_direction);
        CAPTURE(actual.gram_11);
        CAPTURE(actual.gram_22);
        CAPTURE(actual.gram_12);
        CAPTURE(expected_scale);
        CAPTURE(actual.determinant);
        CAPTURE(actual.sigma_max);
        CAPTURE(actual.sigma_min);
        CHECK(within(beam.launch_energy, expected_energy, flat_absolute,
                     flat_relative));
        CHECK(within(beam.sky_direction, expected_direction, flat_absolute,
                     flat_relative));
        // Diagonal and off-diagonal Gram entries separately: a determinant
        // alone can't detect spurious shear
        CHECK(within(actual.gram_11, expected_scale, flat_absolute,
                     flat_relative));
        CHECK(within(actual.gram_22, expected_scale, flat_absolute,
                     flat_relative));
        CHECK(within(actual.gram_12, 0.0, flat_absolute * expected_scale, 0.0));
        CHECK(within(actual.sigma_max, 1.0 / expected_energy, flat_absolute,
                     flat_relative));
        CHECK(within(actual.sigma_min, 1.0 / expected_energy, flat_absolute,
                     flat_relative));
        CHECK(within(actual.determinant, expected_scale, flat_absolute,
                     flat_relative));
        CHECK(within(actual.determinant_from_jacobian, actual.determinant,
                     1.e-12, 1.e-10));
        CHECK(within(1.0 / std::abs(actual.determinant),
                     square(expected_energy), flat_absolute, flat_relative));
        if (first_sky_jacobian.has_value()) {
          INFO("Insensitive to the escape radius");
          for (size_t a = 0; a < 2; ++a) {
            CAPTURE(a);
            CHECK(within(gsl::at(beam.sky_jacobian, a),
                         gsl::at(*first_sky_jacobian, a), flat_absolute,
                         flat_relative));
          }
        } else {
          first_sky_jacobian = beam.sky_jacobian;
        }
      }
    }
  }
}

// [[TimeOut, 30]]
SPECTRE_TEST_CASE(
    "Unit.ParallelAlgorithms.RayTracer.BeamRegression.CriticalCurve",
    "[Unit][ParallelAlgorithms]") {
  const double target_radius = 100.0;
  const double shadow_angle =
      asin(3.0 * sqrt(3.0) * mass * sqrt(1.0 - 2.0 * mass / observer_radius) /
           observer_radius);
  // Scan inward from large delta toward the capture boundary
  std::vector<double> scan_angles{};
  for (size_t k = 0; 0.60 - 0.02 * static_cast<double>(k) > shadow_angle + 0.02;
       ++k) {
    scan_angles.push_back(0.60 - 0.02 * static_cast<double>(k));
  }
  CAPTURE(shadow_angle);
  CAPTURE(scan_angles);

  // Reference ring: chi_R(delta_E) = pi on the primary escaping branch
  double reference_ring = std::numeric_limits<double>::quiet_NaN();
  {
    std::optional<size_t> bracket{};
    for (size_t k = 1; k < scan_angles.size(); ++k) {
      if (sky_angle(scan_angles[k - 1], mass, target_radius) < M_PI and
          sky_angle(scan_angles[k], mass, target_radius) >= M_PI) {
        bracket = k;
        break;
      }
    }
    REQUIRE(bracket.has_value());
    double outer = scan_angles[*bracket - 1];
    double inner = scan_angles[*bracket];
    for (size_t iteration = 0; iteration < 200; ++iteration) {
      const double middle = 0.5 * (outer + inner);
      if (middle == outer or middle == inner) {
        break;
      }
      if (sky_angle(middle, mass, target_radius) < M_PI) {
        outer = middle;
      } else {
        inner = middle;
      }
    }
    reference_ring = 0.5 * (outer + inner);
  }
  CAPTURE(reference_ring);
  // The critical ring differs from the capture boundary
  CHECK(reference_ring > shadow_angle + 0.05);

  Schwarzschild background_spacetime{{/* mass */ mass,
                                      /* spin */ {{0., 0., 0.}},
                                      /* center */ {{0., 0., 0.}}}};
  auto camera = make_equatorial_camera();
  INFO("fixture=Schwarzschild M=1 a=0 r_o=30 static camera, R="
       << target_radius << ", abs_tol=rel_tol=" << beam_tolerance
       << ", stencil_scale=" << beam_stencil_scale);
  const auto production_determinant = [&](const double viewing_angle) {
    const auto beams =
        trace_beams(background_spacetime, camera,
                    {equatorial_pixel(viewing_angle)}, target_radius);
    CAPTURE(viewing_angle);
    if (not check_regular_beam(beams[0], target_radius)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    return make_readout(beams[0].sky_direction, beams[0].sky_jacobian)
        .determinant;
  };

  // Production ring: D_tangent(delta) = 0, bracketed on the same scan
  double production_ring = std::numeric_limits<double>::quiet_NaN();
  {
    std::vector<std::array<double, 2>> pixel_indices{};
    for (const double angle : scan_angles) {
      pixel_indices.push_back(equatorial_pixel(angle));
    }
    const auto beams =
        trace_beams(background_spacetime, camera, pixel_indices, target_radius);
    std::vector<double> determinants(beams.size());
    for (size_t k = 0; k < beams.size(); ++k) {
      CAPTURE(scan_angles[k]);
      REQUIRE(check_regular_beam(beams[k], target_radius));
      determinants[k] =
          make_readout(beams[k].sky_direction, beams[k].sky_jacobian)
              .determinant;
    }
    CAPTURE(determinants);
    REQUIRE(determinants[0] > 0.0);
    std::optional<size_t> bracket{};
    for (size_t k = 1; k < determinants.size(); ++k) {
      if (determinants[k] < 0.0) {
        bracket = k;
        break;
      }
    }
    REQUIRE(bracket.has_value());
    // Illinois (modified regula falsi) iteration on the signed determinant
    double previous = scan_angles[*bracket - 1];
    double previous_value = determinants[*bracket - 1];
    double current = scan_angles[*bracket];
    double current_value = determinants[*bracket];
    production_ring = current;
    for (size_t iteration = 0; iteration < 30; ++iteration) {
      const double next = current - current_value * (current - previous) /
                                        (current_value - previous_value);
      const double next_value = production_determinant(next);
      REQUIRE_FALSE(std::isnan(next_value));
      const double change = std::abs(next - production_ring);
      production_ring = next;
      if (std::abs(next_value) < 1.e-10 or change < 1.e-10) {
        break;
      }
      if (next_value * current_value < 0.0) {
        previous = current;
        previous_value = current_value;
      } else {
        previous_value *= 0.5;
      }
      current = next;
      current_value = next_value;
    }
  }
  CAPTURE(production_ring);
  CAPTURE(production_ring - reference_ring);
  CHECK(std::abs(production_ring - reference_ring) < 1.e-5);

  // Both sides of the ring
  const std::vector<double> offsets{1.e-2, 1.e-3, 1.e-4};
  std::vector<std::array<double, 2>> pixel_indices{};
  for (const double offset : offsets) {
    pixel_indices.push_back(equatorial_pixel(reference_ring + offset));
    pixel_indices.push_back(equatorial_pixel(reference_ring - offset));
  }
  const auto beams =
      trace_beams(background_spacetime, camera, pixel_indices, target_radius);
  REQUIRE(beams.size() == pixel_indices.size());
  double smallest_resolved_offset = std::numeric_limits<double>::infinity();
  // |D| and sigma_min on each side at the previous offset
  std::array<std::optional<double>, 2> previous_determinant{};
  std::array<std::optional<double>, 2> previous_sigma_min{};
  std::array<double, 2> smallest_offset_sigma_max{};
  for (size_t k = 0; k < offsets.size(); ++k) {
    const double offset = offsets[k];
    CAPTURE(offset);
    bool resolved = true;
    std::array<double, 2> signed_determinants{};
    for (size_t side = 0; side < 2; ++side) {
      const double viewing_angle =
          reference_ring + (side == 0 ? offset : -offset);
      const auto& beam = beams[2 * k + side];
      CAPTURE(viewing_angle);
      CAPTURE(side == 0 ? "outside the ring" : "inside the ring");
      if (not check_regular_beam(beam, target_radius)) {
        resolved = false;
        continue;
      }
      const auto reference =
          schwarzschild_reference(viewing_angle, mass, target_radius);
      const auto actual = make_readout(beam.sky_direction, beam.sky_jacobian);
      CAPTURE(reference.determinant);
      CAPTURE(actual.determinant);
      CAPTURE(reference.sigma_max);
      CAPTURE(actual.sigma_max);
      CAPTURE(reference.sigma_min);
      CAPTURE(actual.sigma_min);
      // Resolved if the reference |D| is well above the absolute budget
      if (std::abs(reference.determinant) <= 100.0 * curved_absolute) {
        resolved = false;
        continue;
      }
      // Absolute errors near zero; no magnification formed here
      const bool determinant_ok =
          within(actual.determinant, reference.determinant, curved_absolute,
                 curved_relative);
      const bool sign_ok =
          (actual.determinant > 0.0) == (reference.determinant > 0.0);
      const bool sigma_ok = within(actual.sigma_max, reference.sigma_max,
                                   curved_absolute, curved_relative) and
                            within(actual.sigma_min, reference.sigma_min,
                                   curved_absolute, curved_relative);
      CHECK(determinant_ok);
      CHECK(sign_ok);
      CHECK(sigma_ok);
      resolved = resolved and determinant_ok and sign_ok and sigma_ok;
      gsl::at(signed_determinants, side) = actual.determinant;
      // Approximately linear decrease of |D| and sigma_min
      if (gsl::at(previous_determinant, side).has_value()) {
        const double determinant_ratio =
            std::abs(actual.determinant) / *gsl::at(previous_determinant, side);
        const double sigma_ratio =
            actual.sigma_min / *gsl::at(previous_sigma_min, side);
        CAPTURE(determinant_ratio);
        CAPTURE(sigma_ratio);
        CHECK(determinant_ratio > 0.05);
        CHECK(determinant_ratio < 0.2);
        CHECK(sigma_ratio > 0.05);
        CHECK(sigma_ratio < 0.2);
      }
      gsl::at(previous_determinant, side) = std::abs(actual.determinant);
      gsl::at(previous_sigma_min, side) = actual.sigma_min;
      gsl::at(smallest_offset_sigma_max, side) = actual.sigma_max;
    }
    if (resolved) {
      INFO("Opposite parity on the two sides: outside D > 0, inside D < 0");
      CAPTURE(signed_determinants);
      CHECK(signed_determinants[0] > 0.0);
      CHECK(signed_determinants[1] < 0.0);
      smallest_resolved_offset = offset;
    }
  }
  {
    INFO("The radial stretch stays finite and nonzero across the ring");
    CAPTURE(smallest_offset_sigma_max);
    CHECK(smallest_offset_sigma_max[0] > 0.1);
    CHECK(within(smallest_offset_sigma_max[0], smallest_offset_sigma_max[1],
                 0.0, 1.e-2));
  }
  // Grep the -s output for this line to read the smallest resolved offset
  CAPTURE(smallest_resolved_offset);
  CHECK(smallest_resolved_offset <= 1.e-3);
}

// [[TimeOut, 30]]
SPECTRE_TEST_CASE(
    "Unit.ParallelAlgorithms.RayTracer.BeamRegression.ThreeRaySolidAngle",
    "[Unit][ParallelAlgorithms]") {
  Flat flat{};
  Schwarzschild schwarzschild{{/* mass */ mass, /* spin */ {{0., 0., 0.}},
                               /* center */ {{0., 0., 0.}}}};
  struct Fixture {
    std::string name;
    BackgroundSpacetime* background_spacetime;
    Camera camera;
    std::array<double, 2> pixel_index;
  };
  const auto oblique_view = [&]() {
    const Vector transverse{{2.0 / sqrt(5.0), -1.0 / sqrt(5.0), 0.0}};
    const Vector sum =
        velocity_direction + transverse + cross(velocity_direction, transverse);
    return sum / magnitude(sum);
  }();
  std::vector<Fixture> fixtures{};
  fixtures.push_back({"Minkowski static, delta=45 deg", &flat,
                      make_equatorial_camera(),
                      equatorial_pixel(45.0 * M_PI / 180.0)});
  fixtures.push_back({"Minkowski boosted, speed 0.45, oblique view", &flat,
                      make_moving_camera(make_boosted_view(0.45, oblique_view)),
                      center_pixel});
  fixtures.push_back({"Schwarzschild primary image (D > 0), delta=45 deg",
                      &schwarzschild, make_equatorial_camera(),
                      equatorial_pixel(45.0 * M_PI / 180.0)});
  fixtures.push_back({"Schwarzschild inside the ring (D < 0), delta=15 deg",
                      &schwarzschild, make_equatorial_camera(),
                      equatorial_pixel(15.0 * M_PI / 180.0)});
  const double target_radius = 100.0;
  const std::array<double, 4> launch_steps{{1.e-3, 1.e-4, 1.e-5, 1.e-6}};
  // Proposed sky-direction noise of one ray at ray_tolerance, and proposed
  // coefficients of the leading truncation errors
  const double ray_noise = 1.e-10;
  const double first_order_coefficient = 10.0;
  const double second_order_coefficient = 10.0;

  for (auto& fixture : fixtures) {
    auto& background_spacetime = *fixture.background_spacetime;
    auto& camera = fixture.camera;
    INFO("fixture=" << fixture.name << ", R=" << target_radius
                    << ", beam abs_tol=rel_tol=" << beam_tolerance
                    << ", stencil_scale=" << beam_stencil_scale
                    << ", independent rays abs_tol=rel_tol=" << ray_tolerance);
    const auto beams = trace_beams(background_spacetime, camera,
                                   {fixture.pixel_index}, target_radius);
    REQUIRE(beams.size() == 1);
    const auto& beam = beams[0];
    if (not check_regular_beam(beam, target_radius)) {
      continue;
    }
    const auto tangent = make_readout(beam.sky_direction, beam.sky_jacobian);
    const double tangent_determinant = tangent.determinant;
    const double sky_jacobian_norm = std::max(magnitude(beam.sky_jacobian[0]),
                                              magnitude(beam.sky_jacobian[1]));
    CAPTURE(tangent_determinant);
    CAPTURE(tangent.sigma_max);
    CAPTURE(tangent.sigma_min);
    REQUIRE(std::abs(tangent_determinant) > 1.e-3);
    // The camera is initialized by `trace_light_beams`
    const auto screen = camera.screen_direction(fixture.pixel_index);
    const auto& n_c = screen.direction;
    std::array<double, 4> three_ray_errors{};
    std::array<double, 4> five_ray_errors{};
    std::array<std::optional<Columns>, 4> five_ray_columns{};
    for (size_t k = 0; k < launch_steps.size(); ++k) {
      const double h = gsl::at(launch_steps, k);
      CAPTURE(h);
      // Rest-frame offsets (n_c +- h c_A) / sqrt(1 + h^2), applied before the
      // tetrad lift. Each ray gets its own null momentum and energy from
      // `Camera::launch_momentum`.
      Columns forward_offsets{};
      Columns backward_offsets{};
      for (size_t a = 0; a < 2; ++a) {
        gsl::at(forward_offsets, a) =
            (n_c + h * gsl::at(screen.tangents, a)) / sqrt(1.0 + square(h));
        gsl::at(backward_offsets, a) =
            (n_c - h * gsl::at(screen.tangents, a)) / sqrt(1.0 + square(h));
      }
      const double camera_area =
          dot(n_c, cross(forward_offsets[0] - n_c, forward_offsets[1] - n_c));
      CAPTURE(camera_area);
      CHECK(within(camera_area, square(h) / (1.0 + square(h)), 0.0, 1.e-8));
      // Five separately integrated rays, each rooted on its own dense output.
      // The same rays feed the three-ray and the five-ray estimates.
      const auto center = trace_independent_ray(background_spacetime, camera,
                                                n_c, target_radius);
      std::array<IndependentRay, 2> plus{};
      std::array<IndependentRay, 2> minus{};
      bool all_escaped = check_independent_ray(center, "center");
      for (size_t a = 0; a < 2; ++a) {
        gsl::at(plus, a) =
            trace_independent_ray(background_spacetime, camera,
                                  gsl::at(forward_offsets, a), target_radius);
        gsl::at(minus, a) =
            trace_independent_ray(background_spacetime, camera,
                                  gsl::at(backward_offsets, a), target_radius);
        all_escaped = check_independent_ray(gsl::at(plus, a),
                                            a == 0 ? "+c_1" : "+c_2") and
                      check_independent_ray(gsl::at(minus, a),
                                            a == 0 ? "-c_1" : "-c_2") and
                      all_escaped;
      }
      if (not all_escaped) {
        continue;
      }
      CHECK(within(center.sky_direction, beam.sky_direction, 1.e-8, 0.0));
      const auto& n_star = center.sky_direction;
      // Three-ray estimate: scalar triple products of the individual
      // directions, independent of any centered difference
      const double sky_area =
          dot(n_star, cross(plus[0].sky_direction - n_star,
                            plus[1].sky_direction - n_star));
      const double three_ray_determinant = sky_area / camera_area;
      const double three_ray_magnification = std::abs(camera_area / sky_area);
      // Five-ray centered columns S_A^(5) = (n_{*,A}^+ - n_{*,A}^-) / (2h)
      Columns five_ray_sky_jacobian{};
      for (size_t a = 0; a < 2; ++a) {
        gsl::at(five_ray_sky_jacobian, a) =
            (gsl::at(plus, a).sky_direction - gsl::at(minus, a).sky_direction) /
            (2.0 * h);
      }
      const auto five_ray_readout = make_readout(n_star, five_ray_sky_jacobian);
      const double five_ray_determinant = five_ray_readout.determinant;
      double five_ray_column_error = 0.0;
      for (size_t a = 0; a < 2; ++a) {
        five_ray_column_error = std::max(
            five_ray_column_error, magnitude(gsl::at(five_ray_sky_jacobian, a) -
                                             gsl::at(beam.sky_jacobian, a)));
      }
      gsl::at(three_ray_errors, k) =
          std::abs(three_ray_determinant - tangent_determinant);
      gsl::at(five_ray_errors, k) = five_ray_column_error;
      gsl::at(five_ray_columns, k) = five_ray_sky_jacobian;
      // Offset-dependent bounds: truncation plus ray noise amplified by 1/h.
      // The column bound is checked after the sweep (see below).
      const double five_ray_determinant_bound =
          curved_absolute + curved_relative * std::abs(tangent_determinant) +
          2.0 * sky_jacobian_norm *
              (second_order_coefficient * square(h) * sky_jacobian_norm +
               2.0 * ray_noise / h);
      const double three_ray_determinant_bound =
          curved_absolute + curved_relative * std::abs(tangent_determinant) +
          first_order_coefficient * h * square(sky_jacobian_norm) +
          4.0 * sky_jacobian_norm * ray_noise / h;
      CAPTURE(five_ray_sky_jacobian);
      CAPTURE(beam.sky_jacobian);
      CAPTURE(five_ray_column_error);
      CAPTURE(three_ray_determinant);
      CAPTURE(three_ray_determinant_bound);
      CAPTURE(five_ray_determinant);
      CAPTURE(five_ray_determinant_bound);
      CAPTURE(five_ray_readout.sigma_max);
      CAPTURE(five_ray_readout.sigma_min);
      CHECK(std::abs(five_ray_determinant - tangent_determinant) <=
            five_ray_determinant_bound);
      CHECK(std::abs(three_ray_determinant - tangent_determinant) <=
            three_ray_determinant_bound);
      CHECK((three_ray_determinant > 0.0) == (tangent_determinant > 0.0));
      // Regular magnifications
      const double tangent_magnification = 1.0 / std::abs(tangent_determinant);
      CAPTURE(tangent_magnification);
      CAPTURE(three_ray_magnification);
      CHECK(std::abs(three_ray_magnification - tangent_magnification) <=
            1.5 * tangent_magnification * three_ray_determinant_bound /
                std::abs(tangent_determinant));
      CHECK(std::abs(1.0 / std::abs(five_ray_determinant) -
                     tangent_magnification) <=
            1.5 * tangent_magnification * five_ray_determinant_bound /
                std::abs(tangent_determinant));
    }
    if (five_ray_columns[0].has_value() and five_ray_columns[1].has_value()) {
      INFO(
          "Five-ray columns against the beam in the same angular basis. The "
          "O(h^2) truncation coefficient is estimated from the rays alone, "
          "as |S5(1e-3) - S5(1e-4)| ~ (1 - 1e-2) C (1e-3)^2, so the bound "
          "doesn't depend on the beam under test.");
      double truncation_estimate = 0.0;
      for (size_t a = 0; a < 2; ++a) {
        truncation_estimate = std::max(
            truncation_estimate, magnitude(gsl::at(*five_ray_columns[0], a) -
                                           gsl::at(*five_ray_columns[1], a)));
      }
      CAPTURE(truncation_estimate);
      for (size_t k = 0; k < launch_steps.size(); ++k) {
        if (not gsl::at(five_ray_columns, k).has_value()) {
          continue;
        }
        const double h = gsl::at(launch_steps, k);
        const double five_ray_column_bound =
            curved_absolute + curved_relative * sky_jacobian_norm +
            2.0 * truncation_estimate * square(h / launch_steps[0]) +
            2.0 * ray_noise / h;
        CAPTURE(h);
        CAPTURE(*gsl::at(five_ray_columns, k));
        CAPTURE(beam.sky_jacobian);
        CAPTURE(gsl::at(five_ray_errors, k));
        CAPTURE(five_ray_column_bound);
        CHECK(gsl::at(five_ray_errors, k) <= five_ray_column_bound);
      }
    }
    {
      INFO("Convergence between h = 1e-3 and 1e-4 where truncation dominates");
      CAPTURE(three_ray_errors);
      CAPTURE(five_ray_errors);
      // At least first order for the forward estimate (symmetry may cancel
      // the leading error, so faster convergence is fine)
      if (three_ray_errors[0] > 1.e-5) {
        CHECK(three_ray_errors[1] < three_ray_errors[0] / 4.0);
      }
      // Second order for the centered columns
      if (five_ray_errors[0] > 1.e-5) {
        CHECK(five_ray_errors[1] < five_ray_errors[0] / 25.0);
      }
    }
  }
}

}  // namespace ray_tracing
