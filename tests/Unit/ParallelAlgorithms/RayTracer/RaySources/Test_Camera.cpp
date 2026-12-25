// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "DataStructures/Tensor/EagerMath/CrossProduct.hpp"
#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/EagerMath/DotProduct.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Framework/TestCreation.hpp"
#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "PointwiseFunctions/GeneralRelativity/InverseSpacetimeMetric.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Literals.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/StdHelpers.hpp"

namespace ray_tracing {

namespace {

Camera test_camera(const std::string& options_string) {
  // Test factory-creation
  const auto created =
      TestHelpers::test_factory_creation<RaySource, Camera>(options_string);
  REQUIRE(dynamic_cast<const Camera*>(created.get()) != nullptr);
  const auto& camera = dynamic_cast<const Camera&>(*created);
  {
    INFO("Semantics");
    test_serialization(camera);
    test_copy_semantics(camera);
    auto move_camera = camera;
    test_move_semantics(std::move(move_camera), camera);
    const auto clone = camera.get_clone();
    REQUIRE(dynamic_cast<const Camera*>(clone.get()) != nullptr);
    CHECK(dynamic_cast<const Camera&>(*clone) == camera);
  }
  return camera;
}

std::string camera_options(const std::string& projection_options,
                           const std::string& velocity = "[0, 0, 0]") {
  return "Camera:\n"
         "  Position: [30, 0, 0]\n"
         "  Focus: [0, 0, 0]\n"
         "  Up: [0, 0, 1]\n"
         "  Projection:\n" +
         projection_options +
         "  Resolution: [3, 5]\n"
         "  CenterRays: false\n"
         "  StartTime: 1.5\n"
         "  Interval: 2.0\n"
         "  NumFrames: 10\n"
         "  IntegrationTime: 100.0\n"
         "  OnlyUpperHalf: false\n"
         "  Velocity: " +
         velocity + "\n";
}

SPECTRE_TEST_CASE("Unit.RayTracer.RaySources.CameraContract",
                  "[Unit][ParallelAlgorithms]") {
  Camera camera{{1., 2., 3.},
                {2., 2., 3.},
                {0., 0., 1.},
                PerspectiveProjection{{60., 40.}},
                {5, 3},
                true,
                2.,
                .5,
                4,
                7.,
                true};
  CHECK(camera.position().get(1) == 2.);
  CHECK(camera.only_upper_half());
  CHECK(camera.num_rays(3) == 10);
  CHECK(camera.time_bounds(3) == std::array<double, 2>{{-3.5, 3.5}});
  CHECK(camera.integration_time() == 7.);
  CHECK(camera.resolution() == std::array<size_t, 2>{{5, 3}});
  CHECK(camera.center_rays());
  CHECK(std::get<PerspectiveProjection>(camera.projection()).opening_angle[1] ==
        40.);
  CHECK(camera.screen_coordinates(7) == std::array<double, 2>{{.5, .5}});
  const Camera other{{1., 2., 3.},
                     {2., 2., 3.},
                     {0., 0., 1.},
                     PerspectiveProjection{{60., 40.}},
                     {5, 3},
                     true,
                     2.,
                     .5,
                     4,
                     7.,
                     false};
  CHECK(camera != other);
  test_serialization(camera);
  test_serialization(OrthographicProjection{{2., 3.}});
  test_serialization(SphericalProjection{{270., 120.}});
  test_serialization(PerspectiveProjection{{60., 40.}});
}

void test_projection_options() {
  const auto check_invalid = [](const auto& invalid,
                                const std::string& message) {
    CHECK_THROWS_WITH(serialize_and_deserialize(invalid),
                      Catch::Matchers::ContainsSubstring(message));
    CHECK_THROWS_WITH((Camera{{0., 0., 0.},
                              {1., 0., 0.},
                              {0., 0., 1.},
                              invalid,
                              {3, 1},
                              true,
                              0.,
                              0.,
                              1,
                              1.}),
                      Catch::Matchers::ContainsSubstring(message));
  };
  check_invalid(PerspectiveProjection{}, "opening angles");
  check_invalid(OrthographicProjection{}, "extents");
  for (size_t axis = 0; axis < 2; ++axis) {
    for (double value :
         {0., -1., std::numeric_limits<double>::infinity(),
          std::numeric_limits<double>::quiet_NaN(), 180., 181.}) {
      std::array<double, 2> pair{{70., 45.}};
      gsl::at(pair, axis) = value;
      CHECK_THROWS_WITH(PerspectiveProjection{pair},
                        Catch::Matchers::ContainsSubstring("(0, 180)"));
      if (not std::isfinite(value) or value <= 0.) {
        CHECK_THROWS_WITH(
            OrthographicProjection{pair},
            Catch::Matchers::ContainsSubstring("finite and positive"));
      } else {
        test_serialization(OrthographicProjection{pair});
      }
    }
    for (double value : {1.e-12, std::nextafter(180., 0.)}) {
      std::array<double, 2> pair{{70., 45.}};
      gsl::at(pair, axis) = value;
      test_serialization(PerspectiveProjection{pair});
    }
  }
  CHECK_THROWS_WITH(TestHelpers::test_creation<CameraProjection>(
                        "Perspective:\n  OpeningAngle: [60, 180]"),
                    Catch::Matchers::ContainsSubstring("(0, 180)"));
  CHECK_THROWS_WITH(TestHelpers::test_creation<CameraProjection>(
                        "Orthographic:\n  Extent: [0, 20]"),
                    Catch::Matchers::ContainsSubstring("finite and positive"));
  INFO("Projection is chosen by name");
  CHECK(std::holds_alternative<PerspectiveProjection>(
      TestHelpers::test_creation<Camera::Projection::type>(
          "Perspective:\n"
          "  OpeningAngle: [60.0, 40.0]")));
  CHECK(std::holds_alternative<OrthographicProjection>(
      TestHelpers::test_creation<Camera::Projection::type>(
          "Orthographic:\n"
          "  Extent: [2.0, 4.0]")));
  CHECK(std::holds_alternative<SphericalProjection>(
      TestHelpers::test_creation<Camera::Projection::type>(
          "Spherical:\n"
          "  AngularExtent: [360.0, 180.0]")));
  // The projection can't be inferred from its options alone
  CHECK_THROWS_WITH(TestHelpers::test_creation<Camera::Projection::type>(
                        "OpeningAngle: [60.0, 40.0]"),
                    Catch::Matchers::ContainsSubstring(
                        "Failed to convert value to type "
                        "PerspectiveProjection or OrthographicProjection or "
                        "SphericalProjection"));
  // The angular extent of the spherical projection is bounded
  CHECK_THROWS_WITH(TestHelpers::test_creation<Camera::Projection::type>(
                        "Spherical:\n"
                        "  AngularExtent: [400.0, 180.0]"),
                    Catch::Matchers::ContainsSubstring(
                        "The longitude extent must be in (0, 360] degrees"));
  CHECK_THROWS_WITH(TestHelpers::test_creation<Camera::Projection::type>(
                        "Spherical:\n"
                        "  AngularExtent: [360.0, 0.0]"),
                    Catch::Matchers::ContainsSubstring(
                        "The latitude extent must be in (0, 180] degrees"));
}

void check_flat_tetrad(const Camera& camera) {
  CHECK(camera.four_velocity() == tnsr::A<double, 3>{{1.0, 0.0, 0.0, 0.0}});
  CHECK(camera.direction() == tnsr::A<double, 3>{{0.0, -1.0, 0.0, 0.0}});
  CHECK(camera.up() == tnsr::A<double, 3>{{0.0, 0.0, 0.0, 1.0}});
  CHECK(camera.right() == tnsr::A<double, 3>{{0.0, 0.0, 1.0, 0.0}});
}

void test_perspective_flat() {
  INFO("Perspective projection in flat spacetime");
  auto camera =
      test_camera(camera_options("    Perspective:\n"
                                 "      OpeningAngle: [90.0, 90.0]\n"));
  CHECK(std::holds_alternative<PerspectiveProjection>(camera.projection()));
  const WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  {
    INFO("Frames");
    CHECK(camera.num_frames() == 10);
    CHECK(camera.start_time() == 1.5);
    CHECK(camera.interval() == 2.0);
    for (size_t frame = 0; frame < camera.num_frames(); ++frame) {
      CAPTURE(frame);
      camera.initialize(frame, background_spacetime);
      CHECK(camera.time() == 1.5 + 2.0 * static_cast<double>(frame));
    }
  }
  {
    INFO("Ray geometry");
    camera.initialize(/* frame */ 0, background_spacetime);
    check_flat_tetrad(camera);
    const std::array<std::pair<size_t, tnsr::i<double, 3>>, 5> expected_momenta{
        {// Central ray should pierce camera along x-axis
         {7_st, tnsr::i<double, 3>{{1.0, 0.0, 0.0}}},
         // Top-middle ray should pierce camera at 45 degrees down
         {1_st, tnsr::i<double, 3>{{M_SQRT1_2, 0.0, -M_SQRT1_2}}},
         // Bottom-middle ray should pierce camera at 45 degrees up
         {13_st, tnsr::i<double, 3>{{M_SQRT1_2, 0.0, M_SQRT1_2}}},
         // Left-middle ray should pierce camera at 45 degrees left
         {6_st, tnsr::i<double, 3>{{M_SQRT1_2, M_SQRT1_2, 0.0}}},
         // Right-middle ray should pierce camera at 45 degrees right
         {8_st, tnsr::i<double, 3>{{M_SQRT1_2, -M_SQRT1_2, 0.0}}}}};
    for (const auto& [ray_index, expected_momentum] : expected_momenta) {
      CAPTURE(ray_index);
      const auto ray = camera(ray_index, background_spacetime);
      CHECK(get<Tags::Position<double>>(ray) ==
            tnsr::I<double, 3>{camera.position()});
      CHECK_ITERABLE_APPROX(get<Tags::Momentum<double>>(ray),
                            expected_momentum);
    }
  }
}

void test_orthographic_flat() {
  INFO("Orthographic projection in flat spacetime");
  auto camera =
      test_camera(camera_options("    Orthographic:\n"
                                 "      Extent: [2.0, 4.0]\n"));
  CHECK(std::holds_alternative<OrthographicProjection>(camera.projection()));
  const WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  camera.initialize(/* frame */ 0, background_spacetime);
  check_flat_tetrad(camera);
  const std::array<std::pair<size_t, tnsr::I<double, 3>>, 5> expected_positions{
      {// Central ray
       {7_st, tnsr::I<double, 3>{{30.0, 0.0, 0.0}}},
       // Top-middle ray
       {1_st, tnsr::I<double, 3>{{30.0, 0.0, 2.0}}},
       // Bottom-middle ray
       {13_st, tnsr::I<double, 3>{{30.0, 0.0, -2.0}}},
       // Left-middle ray
       {6_st, tnsr::I<double, 3>{{30.0, -1.0, 0.0}}},
       // Right-middle ray
       {8_st, tnsr::I<double, 3>{{30.0, 1.0, 0.0}}}}};
  for (const auto& [ray_index, expected_position] : expected_positions) {
    CAPTURE(ray_index);
    const auto ray = camera(ray_index, background_spacetime);
    CHECK_ITERABLE_APPROX(get<Tags::Position<double>>(ray), expected_position);
    CHECK_ITERABLE_APPROX(get<Tags::Momentum<double>>(ray),
                          SINGLE_ARG(tnsr::i<double, 3>{{1.0, 0.0, 0.0}}));
  }
}

// Check the momenta Pi_i = -nu_i of selected rays in flat spacetime, where nu
// is the view direction. The camera at (30, 0, 0) looks along -x with up = +z
// and right = +y. With `CenterRays: false` and resolution [3, 5], the screen
// coordinates are xi in {-1, 0, 1} and eta in {-1, -0.5, 0, 0.5, 1}, and ray
// i = ix + 3 * iy.
void check_spherical_flat(
    const std::string& angular_extent,
    const std::vector<std::pair<size_t, tnsr::i<double, 3>>>&
        expected_momenta) {
  auto camera =
      test_camera(camera_options("    Spherical:\n"
                                 "      AngularExtent: " +
                                 angular_extent + "\n"));
  CHECK(std::holds_alternative<SphericalProjection>(camera.projection()));
  const WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  camera.initialize(/* frame */ 0, background_spacetime);
  check_flat_tetrad(camera);
  for (const auto& [ray_index, expected_momentum] : expected_momenta) {
    CAPTURE(ray_index);
    const auto ray = camera(ray_index, background_spacetime);
    CHECK(get<Tags::Position<double>>(ray) ==
          tnsr::I<double, 3>{camera.position()});
    CHECK_ITERABLE_APPROX(get<Tags::Momentum<double>>(ray), expected_momentum);
  }
}

void test_spherical_flat() {
  INFO("Spherical projection in flat spacetime");
  {
    INFO("Half sky: longitudes [-90, 90], latitudes [-90, 90]");
    check_spherical_flat(
        "[180.0, 180.0]",
        {// Central ray looks along the viewing direction (-x)
         {7_st, tnsr::i<double, 3>{{1.0, 0.0, 0.0}}},
         // Top-middle ray looks straight up (+z)
         {1_st, tnsr::i<double, 3>{{0.0, 0.0, -1.0}}},
         // Bottom-middle ray looks straight down (-z)
         {13_st, tnsr::i<double, 3>{{0.0, 0.0, 1.0}}},
         // Left-middle ray looks left (-y)
         {6_st, tnsr::i<double, 3>{{0.0, 1.0, 0.0}}},
         // Right-middle ray looks right (+y)
         {8_st, tnsr::i<double, 3>{{0.0, -1.0, 0.0}}},
         // Left ray at latitude 45 degrees looks left and up
         {3_st, tnsr::i<double, 3>{{0.0, M_SQRT1_2, -M_SQRT1_2}}},
         // Middle ray at latitude -45 degrees looks forward and down
         {10_st, tnsr::i<double, 3>{{M_SQRT1_2, 0.0, M_SQRT1_2}}}});
  }
  {
    INFO("Full sky: longitudes [-180, 180], latitudes [-90, 90]");
    check_spherical_flat(
        "[360.0, 180.0]",
        {// Central ray looks along the viewing direction (-x)
         {7_st, tnsr::i<double, 3>{{1.0, 0.0, 0.0}}},
         // Left- and right-middle rays both look backwards (+x)
         {6_st, tnsr::i<double, 3>{{-1.0, 0.0, 0.0}}},
         {8_st, tnsr::i<double, 3>{{-1.0, 0.0, 0.0}}},
         // Left ray at latitude 45 degrees looks backwards and up
         {3_st, tnsr::i<double, 3>{{-M_SQRT1_2, 0.0, -M_SQRT1_2}}}});
  }
}

// A camera that moves toward its focus with speed v sees the sky aberrated
// toward the viewing direction. A ray that the camera sees at the angle theta'
// from the viewing direction comes from the angle theta in the coordinate
// frame, with cos(theta) = (cos(theta') - v) / (1 - v cos(theta')). The
// azimuth around the viewing direction is unchanged.
void test_moving_flat() {
  INFO("Moving camera in flat spacetime");
  const double speed = 0.6;
  auto camera =
      test_camera(camera_options("    Spherical:\n"
                                 "      AngularExtent: [360.0, 180.0]\n",
                                 "[-0.6, 0.0, 0.0]"));
  CHECK(camera.velocity() == std::array{-speed, 0.0, 0.0});
  const WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  camera.initialize(/* frame */ 0, background_spacetime);
  // Lorentz factor 1.25: the tetrad is boosted along -x
  CHECK_ITERABLE_APPROX(camera.four_velocity(),
                        (tnsr::A<double, 3>{{1.25, -0.75, 0.0, 0.0}}));
  CHECK_ITERABLE_APPROX(camera.direction(),
                        (tnsr::A<double, 3>{{0.75, -1.25, 0.0, 0.0}}));
  CHECK_ITERABLE_APPROX(camera.up(),
                        (tnsr::A<double, 3>{{0.0, 0.0, 0.0, 1.0}}));
  CHECK_ITERABLE_APPROX(camera.right(),
                        (tnsr::A<double, 3>{{0.0, 0.0, 1.0, 0.0}}));
  {
    INFO("Rest-frame components are lifted through the moving tetrad");
    CHECK_ITERABLE_APPROX(camera.lift(Camera::rest_frame_right),
                          camera.right());
    CHECK_ITERABLE_APPROX(camera.lift(Camera::rest_frame_forward),
                          camera.direction());
    CHECK_ITERABLE_APPROX(camera.lift(Camera::rest_frame_up), camera.up());
    // The camera moves toward the light it sees straight ahead, so the
    // coordinate frame measures the energy reduced by the Doppler factor
    // sqrt((1 + v) / (1 - v)) = 2: alpha k^0 = u^0 - d^0 = 1.25 - 0.75
    CHECK(camera.launch_energy(Camera::rest_frame_forward) == approx(0.5));
    CHECK(camera.launch_energy({{0., -1., 0.}}) == approx(2.));
  }
  for (size_t ray_index = 0; ray_index < camera.num_rays(0); ++ray_index) {
    CAPTURE(ray_index);
    const auto ray = camera(ray_index, background_spacetime);
    CHECK(get<Tags::Position<double>>(ray) ==
          tnsr::I<double, 3>{camera.position()});
    // In flat spacetime -Pi_i is the unit direction the light comes from
    const auto& pi = get<Tags::Momentum<double>>(ray);
    CHECK(get(dot_product(pi, pi)) == approx(1.0));
    // Direction in the camera frame along (direction, right, up)
    const auto [x_frac, y_frac] = camera.screen_coordinates(ray_index);
    const double longitude = (2.0 * x_frac - 1.0) * M_PI;
    const double latitude = -(2.0 * y_frac - 1.0) * M_PI_2;
    const double cos_camera = cos(latitude) * cos(longitude);
    const double right_camera = cos(latitude) * sin(longitude);
    const double up_camera = sin(latitude);
    const double sin_camera = sqrt(square(right_camera) + square(up_camera));
    // The viewing direction is -x, so the angle from it is -(-Pi_x)
    const double cos_coords = (cos_camera - speed) / (1.0 - speed * cos_camera);
    CHECK(get<0>(pi) == approx(cos_coords));
    if (sin_camera > 1.e-8) {
      const double sin_coords = sqrt(1.0 - square(cos_coords));
      // Right is +y and up is +z
      CHECK(-get<1>(pi) == approx(sin_coords * right_camera / sin_camera));
      CHECK(-get<2>(pi) == approx(sin_coords * up_camera / sin_camera));
    }
  }
  {
    INFO("The velocity must be timelike");
    auto light_speed_camera =
        test_camera(camera_options("    Perspective:\n"
                                   "      OpeningAngle: [60.0, 40.0]\n",
                                   "[0.0, 1.0, 0.0]"));
    CHECK_THROWS_WITH(
        light_speed_camera.initialize(/* frame */ 0, background_spacetime),
        Catch::Matchers::ContainsSubstring("is not timelike"));
  }
}

// Independent local contraction using the spatial metric and shift instead
// of inverting the spacetime metric. Return the expected launch covector.
tnsr::i<double, 3> check_local(const Camera& camera,
                               const BackgroundSpacetime& bg,
                               const size_t index) {
  const auto launch = camera(index, bg);
  const auto& x = get<Tags::Position<double>>(launch);
  const auto& pi = get<Tags::Momentum<double>>(launch);
  const auto fields = bg.variables(x, camera.time()).value();
  const auto& h = get<gr::Tags::InverseSpatialMetric<double, 3>>(fields);
  const auto gamma = determinant_and_inverse(h).second;
  const auto& beta = get<gr::Tags::Shift<double, 3>>(fields);
  const double alpha = get(get<gr::Tags::Lapse<double>>(fields));
  using Leg = tnsr::A<double, 3>;
  const auto dot = [&](const Leg& a, const Leg& b) {
    double result = -square(alpha) * a.get(0) * b.get(0);
    for (size_t i = 0; i < 3; ++i) {
      for (size_t j = 0; j < 3; ++j) {
        result += gamma.get(i, j) * (a.get(i + 1) + beta.get(i) * a.get(0)) *
                  (b.get(j + 1) + beta.get(j) * b.get(0));
      }
    }
    return result;
  };
  auto u = camera.four_velocity();
  auto d = camera.direction();
  const double scale = sqrt(-dot(u, u));
  for (double& v : u) {
    v /= scale;
  }
  const double projection = dot(u, d);
  for (size_t i = 0; i < 4; ++i) {
    d.get(i) += projection * u.get(i);
  }
  const double length = sqrt(dot(d, d));
  Leg k{};
  for (size_t i = 0; i < 4; ++i) {
    k.get(i) = u.get(i) - d.get(i) / length;
  }
  CHECK(k.get(0) > 0.);
  CHECK(dot(k, k) == approx(0.).margin(1.e-12));
  CHECK(dot(u, k) == approx(-1.));
  CHECK(get(dot_product(pi, pi, h)) == approx(1.));
  tnsr::i<double, 3> expected(0.);
  Leg reconstructed{};
  reconstructed.get(0) = 1. / alpha;
  for (size_t i = 0; i < 3; ++i) {
    reconstructed.get(i + 1) = -beta.get(i) / alpha;
    for (size_t j = 0; j < 3; ++j) {
      expected.get(i) +=
          gamma.get(i, j) * (k.get(j + 1) / k.get(0) + beta.get(j)) / alpha;
      reconstructed.get(i + 1) += h.get(i, j) * pi.get(j);
    }
  }
  CHECK_ITERABLE_APPROX(pi, expected);
  const double energy = -dot(u, reconstructed);
  CHECK(energy > 0.);
  CHECK(dot(reconstructed, reconstructed) == approx(0.).margin(1.e-12));
  for (size_t i = 0; i < 4; ++i) {
    CHECK(reconstructed.get(i) / energy == approx(k.get(i)));
  }
  return expected;
}

void test_local_frame() {
  WrappedGr<gr::Solutions::KerrSchild> bg{
      {1., {{.1, .2, .5}}, {{.3, -.2, .1}}}};
  Camera camera{{8., 3., 2.},
                {0., 0., 0.},
                {.1, .4, 1.},
                OrthographicProjection{{10., 6.}},
                {5, 5},
                false,
                1.5,
                .25,
                3,
                .1,
                false,
                {{-.15, .12, .07}}};
  TraceOptions options{};
  options.abs_tol = options.rel_tol = 1.e-11;
  const RayResults rows("local", 25);
  const RayStatuses statuses("statuses", 25);
  trace_frame(rows, statuses, std::nullopt, make_not_null(&bg),
              make_not_null(&camera), 2, 0, 1, options);
  for (size_t i = 0; i < 25; ++i) {
    CAPTURE(i);
    const auto pi = check_local(camera, bg, i);
    if (i == 12) {
      CHECK_ITERABLE_APPROX(pi,
                            camera.launch_momentum(Camera::rest_frame_forward));
    }
    if (i % 6 != 0 and i != 4 and i != 20) {
      continue;
    }
    const auto launch = camera(i, bg);
    CHECK(get<::Tags::Time>(launch) == 2.);
    const auto& x = get<Tags::Position<double>>(launch);
    RayTracer_detail::Vars y{
        {x.get(0), x.get(1), x.get(2), pi.get(0), pi.get(1), pi.get(2), 0.}};
    const auto reason = RayTracer_detail::integrate_ray(
        make_not_null(&y), 2., -.1, bg, options, std::nullopt, 0);
    CHECK(reason == RayStatus::TimeLimitReached);
    CHECK(statuses(i) == reason);
    for (size_t j = 0; j < 7; ++j) {
      CHECK(rows(i, j) ==
            Approx::custom().epsilon(2.e-11).scale(1.)(gsl::at(y, j)));
    }
  }
}

void test_orientation() {
  using Vec = std::array<double, 3>;
  const WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const auto pose = [&](Vec focus, Vec up, Vec velocity = Vec{}) {
    Camera c{{0., 0., 0.},
             focus,
             up,
             PerspectiveProjection{{40., 70.}},
             {1, 1},
             true,
             0.,
             0.,
             1,
             1.,
             false,
             velocity};
    c.initialize(0, flat);
    return c;
  };
  const Vec axis{{1., 0., 0.}}, vertical{{0., 0., 1.}};
  CHECK_THROWS_AS(pose({}, vertical), std::runtime_error);
  CHECK_THROWS_AS(pose(axis, {}), std::runtime_error);
  CHECK_THROWS_AS(pose(axis, axis), std::runtime_error);
  CHECK_THROWS_AS(pose(axis, {{-1., 0., 0.}}), std::runtime_error);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const Vec bad{{nan, 0., 0.}};
  CHECK_THROWS_AS(pose(bad, vertical), std::invalid_argument);
  CHECK_THROWS_AS(pose(axis, bad), std::invalid_argument);
  CHECK_THROWS_AS(pose(axis, vertical, bad), std::invalid_argument);
  const double threshold = 8. * sqrt(std::numeric_limits<double>::epsilon());
  for (double scale : {1.e-160, 1., 1.e160}) {
    CHECK_THROWS_AS(pose(axis, {{scale, 0., scale * threshold / 2.}}),
                    std::runtime_error);
    const auto c = pose(axis, {{scale, 0., scale * threshold * 2.}});
    CHECK(c.up().get(3) == approx(1.));
    CHECK(c.right().get(2) == approx(-1.));
  }
  // A normal observer just inside the Schwarzschild horizon is timelike.
  WrappedGr<gr::Solutions::KerrSchild> hole{{1., {}, {}}};
  const tnsr::I<double, 3> x{{1.9, 0., 0.}};
  const auto fields = hole.variables(x, 0.).value();
  const auto& shift = get<gr::Tags::Shift<double, 3>>(fields);
  const double alpha = get(get<gr::Tags::Lapse<double>>(fields));
  Camera c{{1.9, 0., 0.},
           {0., 0., 0.},
           vertical,
           PerspectiveProjection{{45., 45.}},
           {1, 1},
           true,
           0.,
           0.,
           1,
           1.,
           false,
           {{-shift.get(0), 0., 0.}}};
  c.initialize(0, hole);
  CHECK(c.four_velocity().get(0) == approx(1. / alpha));
  CHECK(c.four_velocity().get(1) == approx(-shift.get(0) / alpha));
  CHECK(c.launch_energy(Camera::rest_frame_forward) == approx(1.));
}

// Check identities that hold in any spacetime. The Kerr-Schild spacetime has a
// nonzero shift and a lapse different from one, so it catches errors in the
// normalization of the momentum.
void test_curved(const Camera::Projection::type& projection,
                 const std::array<double, 3>& velocity) {
  const WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0.1, 0.2, 0.5}},
       /* center */ {{0., 0., 0.}}}};
  Camera camera{/* position */ {{8.0, 3.0, 2.0}},
                /* focus */ {{0.0, 0.0, 0.0}},
                /* up */ {{0.0, 0.0, 1.0}},
                projection,
                /* resolution */ {{4, 5}},
                /* center_rays */ true,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                /* integration_time */ 100.0,
                /* only_upper_half */ false,
                velocity};
  camera.initialize(/* frame */ 0, background_spacetime);
  auto supplied = Camera::from_observer(camera.observer_state(), projection,
                                        camera.resolution(), true, 100.);
  supplied.initialize(0, background_spacetime);
  CHECK(supplied.four_velocity() == camera.four_velocity());
  CHECK(supplied.direction() == camera.direction());
  CHECK(supplied.up() == camera.up());
  CHECK(supplied.right() == camera.right());
  CHECK_ITERABLE_APPROX(supplied.velocity(), velocity);
  for (size_t i = 0; i < camera.num_rays(0); ++i) {
    const auto expected = camera(i, background_spacetime);
    const auto actual = supplied(i, background_spacetime);
    CHECK(get<Tags::Position<double>>(actual) ==
          get<Tags::Position<double>>(expected));
    CHECK(get<Tags::Momentum<double>>(actual) ==
          get<Tags::Momentum<double>>(expected));
    if (std::holds_alternative<OrthographicProjection>(projection)) {
      check_local(supplied, background_spacetime, i);
    } else {
      const auto direction =
          supplied
              .screen_direction(
                  {{static_cast<double>(i % 4), static_cast<double>(i / 4)}})
              .direction;
      CHECK(supplied.launch_energy(direction) ==
            camera.launch_energy(direction));
    }
  }
  {
    INFO("The four-velocity is proportional to (1, velocity)");
    for (size_t i = 0; i < 3; ++i) {
      CHECK(camera.four_velocity().get(i + 1) /
                get<0>(camera.four_velocity()) ==
            approx(gsl::at(velocity, i)));
    }
  }
  {
    INFO("Initializing again gives identical rays");
    Camera reinitialized_camera = camera;
    reinitialized_camera.initialize(/* frame */ 0, background_spacetime);
    CHECK(reinitialized_camera == camera);
  }
  const auto background_vars =
      background_spacetime.variables(camera.position(), camera.time()).value();
  const auto& lapse = get<gr::Tags::Lapse<double>>(background_vars);
  const auto& shift = get<gr::Tags::Shift<double, 3>>(background_vars);
  const auto& inv_spatial_metric =
      get<gr::Tags::InverseSpatialMetric<double, 3>>(background_vars);
  const auto inv_spacetime_metric =
      gr::inverse_spacetime_metric(lapse, shift, inv_spatial_metric);
  const auto spacetime_metric =
      determinant_and_inverse(inv_spacetime_metric).second;
  {
    INFO("Tetrad is orthonormal");
    const std::array<tnsr::A<double, 3>, 4> tetrad{
        {camera.four_velocity(), camera.direction(), camera.up(),
         camera.right()}};
    for (size_t a = 0; a < 4; ++a) {
      for (size_t b = 0; b < 4; ++b) {
        CAPTURE(a);
        CAPTURE(b);
        CHECK(get(dot_product(gsl::at(tetrad, a), gsl::at(tetrad, b),
                              spacetime_metric)) ==
              approx(a == b ? (a == 0 ? -1.0 : 1.0) : 0.0));
      }
    }
  }
  for (size_t ray_index = 0; ray_index < camera.num_rays(0); ++ray_index) {
    CAPTURE(ray_index);
    const auto ray = camera(ray_index, background_spacetime);
    const auto& pi = get<Tags::Momentum<double>>(ray);
    if (std::holds_alternative<OrthographicProjection>(projection)) {
      check_local(camera, background_spacetime, ray_index);
      CHECK_THROWS_WITH(camera.screen_direction({{0.0, 0.0}}),
                        Catch::Matchers::ContainsSubstring("no angular beam"));
      continue;
    }
    // Pi_i = p_i / (alpha p^0) has unit norm for null rays
    CHECK(get(dot_product(pi, pi, inv_spatial_metric)) == approx(1.0));
    // Reconstruct the four-momentum (up to normalization) from Pi_i using
    // p_0 = -alpha^2 p^0 + beta^i p_i
    tnsr::a<double, 3> p{};
    get<0>(p) = -get(lapse) + get(dot_product(shift, pi));
    for (size_t i = 0; i < 3; ++i) {
      p.get(i + 1) = pi.get(i);
    }
    CHECK(get(dot_product(p, p, inv_spacetime_metric)) ==
          approx(0.0).margin(1.e-12));
    const double energy = -get(dot_product(p, camera.four_velocity()));
    CHECK(energy > 0.0);
    {
      INFO("The continuous projection reproduces the emitted rays");
      const std::array<double, 2> pixel_index{
          {static_cast<double>(ray_index % 4),
           static_cast<double>(ray_index / 4)}};
      const auto screen = camera.screen_direction(pixel_index);
      CHECK_FALSE(screen.degenerate_pole);
      CHECK_ITERABLE_APPROX(camera.launch_momentum(screen.direction), pi);
      // p = k / (alpha k^0), and the camera measures unit energy for k
      CHECK(camera.launch_energy(screen.direction) == approx(1.0 / energy));
      // The lifted direction is a unit vector orthogonal to u
      const auto nu = camera.lift(screen.direction);
      CHECK(get(dot_product(nu, nu, spacetime_metric)) == approx(1.0));
      CHECK(get(dot_product(nu, camera.four_velocity(), spacetime_metric)) ==
            approx(0.0).margin(1.e-12));
    }
    if (std::holds_alternative<PerspectiveProjection>(projection)) {
      // The camera sees the ray at the angle that corresponds to its screen
      // coordinates
      const auto& opening_angle =
          std::get<PerspectiveProjection>(projection).opening_angle;
      const auto [x_frac, y_frac] = camera.screen_coordinates(ray_index);
      const double x_angle =
          (2.0 * x_frac - 1.0) * tan(opening_angle[0] * M_PI / 360.0);
      const double y_angle =
          (2.0 * y_frac - 1.0) * tan(opening_angle[1] * M_PI / 360.0);
      CHECK(get(dot_product(p, camera.direction())) / energy ==
            approx(-1.0 / sqrt(1.0 + square(x_angle) + square(y_angle))));
      CHECK(get(dot_product(p, camera.right())) / energy ==
            approx(-x_angle / sqrt(1.0 + square(x_angle) + square(y_angle))));
      CHECK(get<Tags::Position<double>>(ray) ==
            tnsr::I<double, 3>{camera.position()});
    } else if (std::holds_alternative<SphericalProjection>(projection)) {
      // The camera sees the ray at the longitude and latitude that correspond
      // to its screen coordinates. In the camera frame p = E (u - nu), so
      // p . e = -E nu . e for each spatial tetrad vector e.
      const auto& angular_extent =
          std::get<SphericalProjection>(projection).angular_extent;
      const auto [x_frac, y_frac] = camera.screen_coordinates(ray_index);
      const double longitude =
          (2.0 * x_frac - 1.0) * angular_extent[0] * M_PI / 360.0;
      const double latitude =
          -(2.0 * y_frac - 1.0) * angular_extent[1] * M_PI / 360.0;
      CHECK(get(dot_product(p, camera.direction())) / energy ==
            approx(-cos(latitude) * cos(longitude)));
      CHECK(get(dot_product(p, camera.right())) / energy ==
            approx(-cos(latitude) * sin(longitude)));
      CHECK(get(dot_product(p, camera.up())) / energy ==
            approx(-sin(latitude)));
      CHECK(get<Tags::Position<double>>(ray) ==
            tnsr::I<double, 3>{camera.position()});
    }
  }
}

std::array<double, 3> cross(const std::array<double, 3>& a,
                            const std::array<double, 3>& b) {
  const auto result =
      cross_product(tnsr::I<double, 3>{a}, tnsr::I<double, 3>{b});
  return {{get<0>(result), get<1>(result), get<2>(result)}};
}

// Rotate a vector about a fixed axis (Rodrigues' formula). Rotations preserve
// the orientation of the triad, so the pixel Jacobian must not change.
std::array<double, 3> rotate(const std::array<double, 3>& v) {
  const double norm = sqrt(14.0);
  const std::array<double, 3> axis{{1.0 / norm, 2.0 / norm, 3.0 / norm}};
  const double angle = 0.7;
  return cos(angle) * v + sin(angle) * cross(axis, v) +
         (1.0 - cos(angle)) * dot(axis, v) * axis;
}

// Check the tangent basis and compare the pixel Jacobian A_{Am} against
// central differences of the direction in fractional pixel coordinates
void check_screen_direction(const CameraProjection& projection,
                            const std::array<size_t, 2>& resolution,
                            const bool center_rays,
                            const std::array<double, 2>& pixel_index,
                            const std::array<double, 3>& forward,
                            const std::array<double, 3>& right,
                            const std::array<double, 3>& up) {
  CAPTURE(pixel_index);
  const Approx custom_approx = Approx::custom().epsilon(1.e-8).scale(1.0);
  const auto result = screen_direction(projection, resolution, center_rays,
                                       pixel_index, forward, right, up);
  CHECK(magnitude(result.direction) == approx(1.0));
  if (result.degenerate_pole) {
    // Only directions along the up axis are degenerate
    CHECK(abs(dot(result.direction, up)) == approx(1.0));
    CHECK(std::isnan(result.pixel_jacobian[0][0]));
    return;
  }
  const auto& [c1, c2] = result.tangents;
  CHECK(magnitude(c1) == approx(1.0));
  CHECK(magnitude(c2) == approx(1.0));
  CHECK(dot(c1, c2) == approx(0.0).margin(1.e-14));
  CHECK(dot(c1, result.direction) == approx(0.0).margin(1.e-14));
  CHECK(dot(c2, result.direction) == approx(0.0).margin(1.e-14));
  CHECK_ITERABLE_APPROX(cross(c1, c2), result.direction);
  // c_1 has no component along the up direction (consistent orientation)
  CHECK(dot(c1, up) == approx(0.0).margin(1.e-14));
  const double delta = 1.e-5;
  for (size_t m = 0; m < 2; ++m) {
    CAPTURE(m);
    auto index_plus = pixel_index;
    auto index_minus = pixel_index;
    gsl::at(index_plus, m) += delta;
    gsl::at(index_minus, m) -= delta;
    const auto nu_plus = screen_direction(projection, resolution, center_rays,
                                          index_plus, forward, right, up)
                             .direction;
    const auto nu_minus = screen_direction(projection, resolution, center_rays,
                                           index_minus, forward, right, up)
                              .direction;
    const auto dnu = (nu_plus - nu_minus) / (2.0 * delta);
    // The derivative of a unit vector is tangent to the sphere
    CHECK(dot(dnu, result.direction) == custom_approx(0.0));
    for (size_t a = 0; a < 2; ++a) {
      CAPTURE(a);
      CHECK(dot(gsl::at(result.tangents, a), dnu) ==
            custom_approx(gsl::at(gsl::at(result.pixel_jacobian, a), m)));
    }
  }
  {
    INFO("The Jacobian is independent of the orientation of the triad");
    const auto rotated =
        screen_direction(projection, resolution, center_rays, pixel_index,
                         rotate(forward), rotate(right), rotate(up));
    CHECK_ITERABLE_APPROX(rotated.direction, rotate(result.direction));
    CHECK_ITERABLE_APPROX(rotated.tangents[0], rotate(c1));
    CHECK_ITERABLE_APPROX(rotated.tangents[1], rotate(c2));
    CHECK_ITERABLE_APPROX(rotated.pixel_jacobian, result.pixel_jacobian);
  }
}

void test_screen_direction() {
  INFO("Continuous screen projection");
  const auto& forward = Camera::rest_frame_forward;
  const auto& right = Camera::rest_frame_right;
  const auto& up = Camera::rest_frame_up;
  {
    INFO("Rest-frame triad has the orientation of the camera tetrad");
    CHECK_ITERABLE_APPROX(cross(right, up), -forward);
  }
  const std::array<size_t, 2> resolution{{6, 5}};
  for (const auto& projection :
       {CameraProjection{PerspectiveProjection{{{60.0, 40.0}}}},
        CameraProjection{PerspectiveProjection{{{120.0, 90.0}}}},
        CameraProjection{SphericalProjection{{{90.0, 60.0}}}},
        CameraProjection{SphericalProjection{{{180.0, 120.0}}}},
        CameraProjection{SphericalProjection{{{360.0, 180.0}}}}}) {
    CAPTURE(projection.index());
    for (const bool center_rays : {true, false}) {
      CAPTURE(center_rays);
      // Corners, interior, and fractional indices beyond the screen edges
      for (const auto& pixel_index :
           std::vector<std::array<double, 2>>{{{0.0, 0.0}},
                                              {{5.0, 4.0}},
                                              {{0.0, 4.0}},
                                              {{2.3, 1.7}},
                                              {{-0.5, 2.0}},
                                              {{5.5, 3.5}},
                                              {{1.0, -0.25}}}) {
        check_screen_direction(projection, resolution, center_rays, pixel_index,
                               forward, right, up);
      }
    }
  }
  {
    INFO("Explicit values at the screen center");
    // Odd resolution with centered rays puts pixel 2 at the center
    const auto perspective =
        screen_direction(PerspectiveProjection{{{60.0, 40.0}}}, {{5, 5}}, true,
                         {{2.0, 2.0}}, forward, right, up);
    CHECK_ITERABLE_APPROX(perspective.direction, forward);
    // Tangents point right and down, like the pixel offsets
    CHECK_ITERABLE_APPROX(perspective.tangents[0], right);
    CHECK_ITERABLE_APPROX(perspective.tangents[1], -up);
    CHECK(perspective.pixel_jacobian[0][0] ==
          approx(2.0 * tan(M_PI / 6.0) / 5.0));
    CHECK(perspective.pixel_jacobian[1][1] ==
          approx(2.0 * tan(M_PI / 9.0) / 5.0));
    CHECK(perspective.pixel_jacobian[0][1] == approx(0.0).margin(1.e-14));
    CHECK(perspective.pixel_jacobian[1][0] == approx(0.0).margin(1.e-14));
  }
  {
    INFO("Spherical Jacobian is diagonal: east and south");
    // Edge grid: M = (6, 4) intervals, extent 180 x 120 degrees
    const std::array<double, 2> pixel_index{{1.0, 1.0}};
    const auto spherical =
        screen_direction(SphericalProjection{{{180.0, 120.0}}}, {{7, 5}}, false,
                         pixel_index, forward, right, up);
    // s = (-2/3, -1/2), longitude -60 degrees, latitude 30 degrees
    const double latitude = M_PI / 6.0;
    CHECK(spherical.pixel_jacobian[0][0] == approx(cos(latitude) * M_PI / 6.0));
    CHECK(spherical.pixel_jacobian[1][1] == approx(2.0 * M_PI / 3.0 / 4.0));
    CHECK(spherical.pixel_jacobian[0][1] == approx(0.0).margin(1.e-14));
    CHECK(spherical.pixel_jacobian[1][0] == approx(0.0).margin(1.e-14));
  }
  {
    INFO("Full panorama is periodic in longitude");
    for (const bool center_rays : {true, false}) {
      CAPTURE(center_rays);
      const std::array<size_t, 2> panorama_resolution{{8, 5}};
      const double period = center_rays ? 8.0 : 7.0;
      const SphericalProjection panorama{{{360.0, 120.0}}};
      for (const double x_index : {-0.5, -0.25, 0.0, 3.3}) {
        CAPTURE(x_index);
        const auto result =
            screen_direction(panorama, panorama_resolution, center_rays,
                             {{x_index, 1.5}}, forward, right, up);
        const auto shifted =
            screen_direction(panorama, panorama_resolution, center_rays,
                             {{x_index + period, 1.5}}, forward, right, up);
        CHECK_ITERABLE_APPROX(shifted.direction, result.direction);
        CHECK_ITERABLE_APPROX(shifted.tangents, result.tangents);
        CHECK_ITERABLE_APPROX(shifted.pixel_jacobian, result.pixel_jacobian);
        // Finite differences straddle the seam
        check_screen_direction(panorama, panorama_resolution, center_rays,
                               {{x_index, 1.5}}, forward, right, up);
      }
    }
  }
  {
    INFO("Poles are flagged");
    // Edge grid with latitude extent 180: top and bottom rows are the poles
    const SphericalProjection full_sky{{{360.0, 180.0}}};
    for (const double y_index : {0.0, 4.0}) {
      const auto pole = screen_direction(full_sky, {{7, 5}}, false,
                                         {{2.0, y_index}}, forward, right, up);
      CHECK(pole.degenerate_pole);
      CHECK_ITERABLE_APPROX(pole.direction, (y_index == 0.0 ? up : -up));
    }
    CHECK_FALSE(screen_direction(full_sky, {{7, 5}}, false, {{2.0, 0.5}},
                                 forward, right, up)
                    .degenerate_pole);
  }
  {
    INFO("Invalid projections and grids are rejected");
    CHECK_THROWS_WITH(
        screen_direction(OrthographicProjection{{{2.0, 4.0}}}, {{3, 5}}, true,
                         {{1.0, 1.0}}, forward, right, up),
        Catch::Matchers::ContainsSubstring("no angular beam"));
    CHECK_THROWS_WITH(
        screen_direction(PerspectiveProjection{{{60.0, 40.0}}}, {{1, 5}}, false,
                         {{0.0, 1.0}}, forward, right, up),
        Catch::Matchers::ContainsSubstring("zero intervals"));
    CHECK_THROWS_WITH(
        screen_direction(SphericalProjection{{{90.0, 60.0}}}, {{3, 0}}, true,
                         {{0.0, 0.0}}, forward, right, up),
        Catch::Matchers::ContainsSubstring("zero intervals"));
    PerspectiveProjection invalid{{60., 40.}};
    invalid.opening_angle[0] = 180.;
    CHECK_THROWS_WITH(
        screen_direction(invalid, {{3, 5}}, true, {{0.0, 1.0}}, forward, right,
                         up),
        Catch::Matchers::ContainsSubstring("must be in (0, 180) degrees"));
    // A single centered ray has one interval and is fine
    CHECK_FALSE(screen_direction(PerspectiveProjection{{{60.0, 40.0}}},
                                 {{1, 1}}, true, {{0.0, 0.0}}, forward, right,
                                 up)
                    .degenerate_pole);
  }
}

}  // namespace

SPECTRE_TEST_CASE("Unit.RayTracer.RaySources.Camera",
                  "[Unit][ParallelAlgorithms]") {
  const auto count = [](size_t width, size_t height, bool upper) {
    return Camera{{0., 0., 0.},
                  {1., 0., 0.},
                  {0., 0., 1.},
                  PerspectiveProjection{{60., 60.}},
                  {width, height},
                  true,
                  0.,
                  0.,
                  1,
                  100.,
                  upper}
        .num_rays(0);
  };
  const size_t maximum = std::numeric_limits<size_t>::max();
  CHECK(count(1, maximum, true) == maximum / 2 + 1);
  CHECK(count(1, maximum, false) == maximum);
  CHECK(count(3, 5, true) == 9);
  CHECK(count(3, 4, true) == 6);
  CHECK_THROWS_AS(count(0, 1, false), std::invalid_argument);
  CHECK_THROWS_AS(count(2, maximum, true), std::overflow_error);
  CHECK_THROWS_AS(count(1ULL << 32, 1ULL << 32, false), std::overflow_error);
  test_projection_options();
  test_orientation();
  test_local_frame();
  test_perspective_flat();
  test_orthographic_flat();
  test_spherical_flat();
  test_moving_flat();
  test_screen_direction();
  for (const auto& velocity :
       {std::array{0.0, 0.0, 0.0}, std::array{0.1, -0.2, 0.05}}) {
    CAPTURE(velocity);
    {
      INFO("Perspective projection in Kerr-Schild spacetime");
      test_curved(PerspectiveProjection{{{60.0, 40.0}}}, velocity);
    }
    {
      INFO("Orthographic projection in Kerr-Schild spacetime");
      test_curved(OrthographicProjection{{{2.0, 4.0}}}, velocity);
    }
    {
      INFO("Spherical projection in Kerr-Schild spacetime");
      test_curved(SphericalProjection{{{360.0, 180.0}}}, velocity);
    }
  }
}

}  // namespace ray_tracing
