// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "Parallel/Printf/Printf.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/GetOutput.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/StdArrayHelpers.hpp"

namespace ray_tracing {
namespace {

using SkyJacobian = std::array<std::array<double, 3>, 2>;

// Angular steps h in radians around 2e-5
constexpr std::array<double, 5> angular_steps{
    {5.e-6, 1.e-5, 2.e-5, 4.e-5, 8.e-5}};

Camera make_camera(const std::array<double, 3>& position,
                   const std::array<double, 3>& focus,
                   CameraProjection projection,
                   const std::array<size_t, 2>& resolution,
                   const bool center_rays, const double integration_time,
                   const std::array<double, 3>& velocity = {{0.0, 0.0, 0.0}}) {
  return Camera{position,
                focus,
                /* up */ {{0.0, 0.0, 1.0}},
                std::move(projection),
                resolution,
                center_rays,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                integration_time,
                /* only_upper_half */ false,
                velocity};
}

// max_{AB} |S_A . S_B - scale delta_AB| / scale
double metric_error(const SkyJacobian& sky_jacobian, const double scale) {
  double error = 0.0;
  for (size_t a = 0; a < 2; ++a) {
    for (size_t b = 0; b < 2; ++b) {
      error = std::max(
          error, abs(dot(gsl::at(sky_jacobian, a), gsl::at(sky_jacobian, b)) -
                     (a == b ? scale : 0.0)) /
                     scale);
    }
  }
  return error;
}

// max_A |S_A - S_ref_A| / max_A |S_ref_A|
double relative_difference(const SkyJacobian& sky_jacobian,
                           const SkyJacobian& reference) {
  double difference = 0.0;
  double norm = 0.0;
  for (size_t a = 0; a < 2; ++a) {
    difference = std::max(difference, magnitude(gsl::at(sky_jacobian, a) -
                                                gsl::at(reference, a)));
    norm = std::max(norm, magnitude(gsl::at(reference, a)));
  }
  return difference / norm;
}

std::array<double, 3> spatial_part(const tnsr::A<double, 3>& vector) {
  return {{get<1>(vector), get<2>(vector), get<3>(vector)}};
}

// Cartesian sky direction n = -Pi / |Pi| at launch
std::array<double, 3> launch_sky_direction(
    const Camera& camera, const std::array<double, 3>& rest_frame_direction) {
  const auto momentum = camera.launch_momentum(rest_frame_direction);
  const std::array<double, 3> pi{
      {get<0>(momentum), get<1>(momentum), get<2>(momentum)}};
  return -pi / magnitude(pi);
}

// The sky Jacobian evaluated at the launch event instead of the target sphere
SkyJacobian launch_sky_jacobian(const Camera& camera,
                                const ScreenDirection& screen,
                                const double step) {
  SkyJacobian result{};
  for (size_t a = 0; a < 2; ++a) {
    const auto& tangent = gsl::at(screen.tangents, a);
    const auto n_plus = launch_sky_direction(
        camera, (screen.direction + step * tangent) / sqrt(1.0 + square(step)));
    const auto n_minus = launch_sky_direction(
        camera, (screen.direction - step * tangent) / sqrt(1.0 + square(step)));
    gsl::at(result, a) = (n_plus - n_minus) / (2.0 * step);
  }
  return result;
}

void check_all_escaped(const ReferenceBeam& beam, const double target_radius) {
  Approx custom_approx = Approx::custom().epsilon(1.e-10).scale(1.0);
  for (size_t k = 0; k < 5; ++k) {
    CAPTURE(k);
    CHECK(gsl::at(beam.ray_statuses, k) == RayStatus::Escaped);
    CHECK_FALSE(std::isnan(gsl::at(beam.crossing_times, k)));
  }
  CHECK(magnitude(beam.crossing_position) == custom_approx(target_radius));
  CHECK(magnitude(beam.sky_direction) == approx(1.0));
}

void test_first_outward_crossing() {
  INFO("Classify crossings of samples in tracing order");
  const auto check = [](const std::vector<double>& samples,
                        const std::optional<size_t>& expected_interval,
                        const bool expected_ambiguous) {
    CAPTURE(samples);
    const auto crossing = first_outward_crossing(samples);
    CHECK(crossing.interval == expected_interval);
    CHECK(crossing.ambiguous == expected_ambiguous);
  };
  check({}, std::nullopt, false);
  check({-1.0}, std::nullopt, false);
  check({-1.0, 1.0}, 0, false);
  check({-1.0, -0.5, 0.5, 1.0}, 1, false);
  // Zero counts as on the sphere, i.e. crossed
  check({-1.0, 0.0}, 0, false);
  // Inward crossings are not outward crossings
  check({1.0, -1.0}, std::nullopt, false);
  check({-2.0, -1.0}, std::nullopt, false);
  // More than one sign change within a step is ambiguous
  check({1.0, -1.0, 1.0}, 1, true);
  check({-1.0, 1.0, -1.0}, 0, true);
  check({-1.0, 1.0, -1.0, 1.0}, 0, true);
}

void test_flat_static() {
  INFO("Static camera in flat spacetime: S^T S = I");
  WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  const double target_radius = 100.0;
  Approx custom_approx = Approx::custom().epsilon(1.e-9).scale(1.0);
  for (const auto& projection :
       {CameraProjection{PerspectiveProjection{{{60.0, 40.0}}}},
        CameraProjection{SphericalProjection{{{360.0, 180.0}}}}}) {
    CAPTURE(projection.index());
    for (const bool center_rays : {true, false}) {
      CAPTURE(center_rays);
      auto camera = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                                projection, {{5, 4}}, center_rays, 500.0);
      // Screen edges, center and fractional pixels, away from the poles
      const std::vector<std::array<double, 2>> pixel_indices{
          {{0.0, 1.0}}, {{4.0, 2.0}}, {{2.0, 1.5}}, {{1.25, 0.5}}};
      for (const double tolerance : {1.e-6, 1.e-8, 1.e-10}) {
        CAPTURE(tolerance);
        TraceOptions options{};
        options.abs_tol = tolerance;
        options.rel_tol = tolerance;
        for (const double step : angular_steps) {
          CAPTURE(step);
          BeamOptions beam_options{};
          beam_options.target_radius = target_radius;
          beam_options.angular_step = step;
          const auto beams = trace_reference_beams(
              make_not_null(&background_spacetime), make_not_null(&camera),
              /* frame */ 0, pixel_indices, options, beam_options);
          REQUIRE(beams.size() == pixel_indices.size());
          double max_error = 0.0;
          for (size_t p = 0; p < beams.size(); ++p) {
            CAPTURE(p);
            const auto& beam = beams[p];
            REQUIRE(beam.status == BeamStatus::Valid);
            check_all_escaped(beam, target_radius);
            CHECK(beam.launch_energy == approx(1.0));
            // Light travels on straight lines, so the sky direction is the
            // launch direction, and the sky Jacobian is the chord of the
            // tangent rotation: S_A = c_A / sqrt(1 + h^2)
            CHECK_ITERABLE_APPROX(
                beam.sky_direction,
                spatial_part(camera.lift(beam.screen.direction)));
            for (size_t a = 0; a < 2; ++a) {
              const auto expected =
                  spatial_part(camera.lift(gsl::at(beam.screen.tangents, a))) /
                  sqrt(1.0 + square(step));
              for (size_t i = 0; i < 3; ++i) {
                CHECK(gsl::at(gsl::at(beam.sky_jacobian, a), i) ==
                      custom_approx(gsl::at(expected, i)));
              }
            }
            const double error = metric_error(beam.sky_jacobian, 1.0);
            CHECK(error < 1.e-8);
            max_error = std::max(max_error, error);
          }
          Parallel::printf(
              "Flat static, projection %zu, center %d, tol %.0e, h %.0e: "
              "max |S^T S - I| = %.3e\n",
              projection.index(), static_cast<int>(center_rays), tolerance,
              step, max_error);
        }
      }
    }
  }
}

void test_flat_boosted() {
  INFO("Boosted camera in flat spacetime: S^T S = I / (alpha k^0)^2");
  WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  const double target_radius = 100.0;
  Approx custom_approx = Approx::custom().epsilon(1.e-9).scale(1.0);
  TraceOptions options{};
  options.abs_tol = 1.e-8;
  options.rel_tol = 1.e-8;
  for (const auto& projection :
       {CameraProjection{PerspectiveProjection{{{90.0, 60.0}}}},
        CameraProjection{SphericalProjection{{{360.0, 180.0}}}}}) {
    CAPTURE(projection.index());
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}}, projection,
                              {{6, 5}}, true, 500.0, {{-0.6, 0.2, 0.0}});
    const std::vector<std::array<double, 2>> pixel_indices{
        {{0.0, 0.0}}, {{5.0, 4.0}}, {{2.5, 2.0}}, {{3.7, 1.2}}};
    for (const double step : angular_steps) {
      CAPTURE(step);
      BeamOptions beam_options{};
      beam_options.target_radius = target_radius;
      beam_options.angular_step = step;
      const auto beams = trace_reference_beams(
          make_not_null(&background_spacetime), make_not_null(&camera),
          /* frame */ 0, pixel_indices, options, beam_options);
      REQUIRE(beams.size() == pixel_indices.size());
      double max_launch_error = 0.0;
      double max_traced_error = 0.0;
      for (size_t p = 0; p < beams.size(); ++p) {
        CAPTURE(p);
        const auto& beam = beams[p];
        REQUIRE(beam.status == BeamStatus::Valid);
        check_all_escaped(beam, target_radius);
        const double energy = beam.launch_energy;
        CHECK(energy == approx(camera.launch_energy(beam.screen.direction)));
        CHECK(energy > 0.0);
        const double expected_scale = 1.0 / square(energy);
        // At the launch event
        const auto launch_jacobian =
            launch_sky_jacobian(camera, beam.screen, step);
        const double launch_error =
            metric_error(launch_jacobian, expected_scale);
        CHECK(launch_error < 1.e-7);
        // At the target sphere. Light travels on straight lines, so this is
        // the same as at launch.
        const double traced_error =
            metric_error(beam.sky_jacobian, expected_scale);
        CHECK(traced_error < 1.e-7);
        for (size_t a = 0; a < 2; ++a) {
          for (size_t i = 0; i < 3; ++i) {
            CHECK(gsl::at(gsl::at(beam.sky_jacobian, a), i) ==
                  custom_approx(gsl::at(gsl::at(launch_jacobian, a), i)));
          }
        }
        CHECK_ITERABLE_APPROX(
            beam.sky_direction,
            launch_sky_direction(camera, beam.screen.direction));
        max_launch_error = std::max(max_launch_error, launch_error);
        max_traced_error = std::max(max_traced_error, traced_error);
      }
      Parallel::printf(
          "Flat boosted, projection %zu, h %.0e: max rel |S^T S - I/E^2| = "
          "%.3e at launch, %.3e at target\n",
          projection.index(), step, max_launch_error, max_traced_error);
    }
  }
}

void test_kerr() {
  INFO("Smooth escape in Kerr spacetime");
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.7}},
       /* center */ {{0., 0., 0.}}}};
  const double target_radius = 100.0;
  auto camera =
      make_camera({{15.0, 4.0, 3.0}}, {{0.0, 0.0, 0.0}},
                  PerspectiveProjection{{{60.0, 60.0}}}, {{5, 5}}, true, 500.0);
  // Corner pixels: about 33 degrees off the black hole, impact parameter ~8.6
  const auto trace = [&](const std::array<double, 2>& pixel_index,
                         const double step, const double tolerance) {
    TraceOptions options{};
    options.abs_tol = tolerance;
    options.rel_tol = tolerance;
    BeamOptions beam_options{};
    beam_options.target_radius = target_radius;
    beam_options.angular_step = step;
    const auto beams = trace_reference_beams(
        make_not_null(&background_spacetime), make_not_null(&camera),
        /* frame */ 0, {pixel_index}, options, beam_options);
    REQUIRE(beams.size() == 1);
    return beams[0];
  };
  for (const auto& pixel_index :
       std::vector<std::array<double, 2>>{{{4.0, 0.0}}, {{0.0, 4.0}}}) {
    CAPTURE(pixel_index);
    const double reference_step = 2.e-5;
    const double reference_tolerance = 1.e-12;
    const auto reference =
        trace(pixel_index, reference_step, reference_tolerance);
    REQUIRE(reference.status == BeamStatus::Valid);
    check_all_escaped(reference, target_radius);
    const auto& reference_jacobian = reference.sky_jacobian;
    {
      INFO("The columns are tangent to the sky sphere");
      for (size_t a = 0; a < 2; ++a) {
        CHECK(
            abs(dot(gsl::at(reference_jacobian, a), reference.sky_direction)) <
            1.e-6 * magnitude(gsl::at(reference_jacobian, a)));
      }
    }
    {
      INFO("Lensing changes the Jacobian from its flat-space value");
      CHECK(metric_error(reference_jacobian,
                         1.0 / square(reference.launch_energy)) > 1.e-3);
    }
    Parallel::printf(
        "Kerr pixel (%g, %g): E = %.6f, S^T S = [[%.8f, %.8f], [%.8f, "
        "%.8f]]\n",
        pixel_index[0], pixel_index[1], reference.launch_energy,
        dot(reference_jacobian[0], reference_jacobian[0]),
        dot(reference_jacobian[0], reference_jacobian[1]),
        dot(reference_jacobian[1], reference_jacobian[0]),
        dot(reference_jacobian[1], reference_jacobian[1]));
    if (pixel_index[0] != 4.0) {
      continue;
    }
    {
      INFO("Step size sweep at tolerance 1e-12");
      for (const double step : angular_steps) {
        if (step == reference_step) {
          continue;
        }
        CAPTURE(step);
        const auto beam = trace(pixel_index, step, reference_tolerance);
        REQUIRE(beam.status == BeamStatus::Valid);
        check_all_escaped(beam, target_radius);
        const double difference =
            relative_difference(beam.sky_jacobian, reference_jacobian);
        Parallel::printf(
            "Kerr tol %.0e, h %.0e: rel |S - S_ref| = %.3e, max |S_A . n| = "
            "%.3e\n",
            reference_tolerance, step, difference,
            std::max(abs(dot(beam.sky_jacobian[0], beam.sky_direction)),
                     abs(dot(beam.sky_jacobian[1], beam.sky_direction))));
        CHECK(difference < 1.e-5);
      }
    }
    {
      INFO("Solver tolerance sweep at h = 2e-5");
      for (const double tolerance : {1.e-8, 1.e-10}) {
        CAPTURE(tolerance);
        const auto beam = trace(pixel_index, reference_step, tolerance);
        REQUIRE(beam.status == BeamStatus::Valid);
        check_all_escaped(beam, target_radius);
        const double difference =
            relative_difference(beam.sky_jacobian, reference_jacobian);
        Parallel::printf("Kerr tol %.0e, h %.0e: rel |S - S_ref| = %.3e\n",
                         tolerance, reference_step, difference);
        CHECK(difference < (tolerance < 1.e-9 ? 1.e-3 : 1.e-1));
      }
    }
  }
}

void test_flags() {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const TraceOptions options{};
  const auto trace_one = [](auto& background_spacetime, Camera& camera,
                            const std::array<double, 2>& pixel_index,
                            const double target_radius,
                            const TraceOptions& trace_options) {
    BeamOptions beam_options{};
    beam_options.target_radius = target_radius;
    const auto beams = trace_reference_beams(
        make_not_null(&background_spacetime), make_not_null(&camera),
        /* frame */ 0, {pixel_index}, trace_options, beam_options);
    REQUIRE(beams.size() == 1);
    return beams[0];
  };
  const auto check_no_crossing = [](const ReferenceBeam& beam) {
    CHECK(beam.status == BeamStatus::Missing);
    for (size_t k = 0; k < 5; ++k) {
      CHECK(std::isnan(gsl::at(beam.crossing_times, k)));
    }
    CHECK(std::isnan(beam.sky_jacobian[0][0]));
  };
  {
    INFO("Rays that never cross the target sphere outward are missing");
    // Camera outside the sphere, looking away from it
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{60.0, 0.0, 0.0}},
                              PerspectiveProjection{{{10.0, 10.0}}}, {{3, 3}},
                              true, 100.0);
    const auto beam = trace_one(flat, camera, {{1.0, 1.0}}, 10.0, options);
    check_no_crossing(beam);
    for (size_t k = 0; k < 5; ++k) {
      CHECK(gsl::at(beam.ray_statuses, k) == RayStatus::TimeLimitReached);
    }
  }
  {
    INFO("The escape radius takes precedence over a farther target");
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{60.0, 0.0, 0.0}},
                              PerspectiveProjection{{{10.0, 10.0}}}, {{3, 3}},
                              true, 5000.0);
    TraceOptions escape_options{};
    escape_options.escape_radius = 50.0;
    const auto beam =
        trace_one(flat, camera, {{1.0, 1.0}}, 1000.0, escape_options);
    check_no_crossing(beam);
    for (size_t k = 0; k < 5; ++k) {
      CHECK(gsl::at(beam.ray_statuses, k) == RayStatus::Escaped);
    }
  }
  {
    INFO("Capture takes precedence and leaves the beam missing");
    WrappedGr<gr::Solutions::KerrSchild> schwarzschild{
        {/* mass */ 1., /* spin */ {{0., 0., 0.}},
         /* center */ {{0., 0., 0.}}}};
    auto camera = make_camera({{20.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                              PerspectiveProjection{{{10.0, 10.0}}}, {{3, 3}},
                              true, 500.0);
    const auto beam =
        trace_one(schwarzschild, camera, {{1.0, 1.0}}, 100.0, options);
    check_no_crossing(beam);
    for (size_t k = 0; k < 5; ++k) {
      CHECK(gsl::at(beam.ray_statuses, k) == RayStatus::Captured);
    }
  }
  {
    INFO("Grazing crossings are flagged");
    // Camera just inside the sphere, looking tangentially along +y
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{30.0, 1.0, 0.0}},
                              PerspectiveProjection{{{10.0, 10.0}}}, {{1, 1}},
                              true, 100.0);
    const auto beam = trace_one(flat, camera, {{0.0, 0.0}}, 30.000001, options);
    CHECK(beam.status == BeamStatus::Grazing);
    for (size_t k = 0; k < 5; ++k) {
      CHECK(gsl::at(beam.ray_statuses, k) == RayStatus::Escaped);
    }
    CHECK(std::isnan(beam.sky_jacobian[0][0]));
  }
  {
    INFO("Poles are flagged, and the panorama seam is continuous");
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                              SphericalProjection{{{360.0, 180.0}}}, {{5, 5}},
                              false, 500.0);
    BeamOptions beam_options{};
    beam_options.target_radius = 100.0;
    const auto beams = trace_reference_beams(
        make_not_null(&flat), make_not_null(&camera), /* frame */ 0,
        {{{2.0, 0.0}}, {{2.0, 0.5}}, {{0.0, 2.0}}, {{4.0, 2.0}}}, options,
        beam_options);
    REQUIRE(beams.size() == 4);
    CHECK(beams[0].status == BeamStatus::DegeneratePole);
    CHECK(beams[0].screen.degenerate_pole);
    CHECK(std::isnan(beams[0].sky_jacobian[0][0]));
    CHECK(beams[1].status == BeamStatus::Valid);
    // Left and right edges of a full panorama both look backward
    CHECK(beams[2].status == BeamStatus::Valid);
    CHECK(beams[3].status == BeamStatus::Valid);
    CHECK_ITERABLE_APPROX(beams[2].sky_direction, beams[3].sky_direction);
    CHECK_ITERABLE_APPROX(beams[2].sky_jacobian, beams[3].sky_jacobian);
  }
  {
    INFO("Invalid inputs are rejected");
    auto orthographic = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                                    OrthographicProjection{{{2.0, 4.0}}},
                                    {{3, 5}}, true, 100.0);
    BeamOptions beam_options{};
    beam_options.target_radius = 100.0;
    CHECK_THROWS_WITH(trace_reference_beams(
                          make_not_null(&flat), make_not_null(&orthographic),
                          /* frame */ 0, {{{1.0, 1.0}}}, options, beam_options),
                      Catch::Matchers::ContainsSubstring("no angular beam"));
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                              PerspectiveProjection{{{60.0, 40.0}}}, {{3, 5}},
                              true, 100.0);
    beam_options.target_radius = 0.0;
    CHECK_THROWS_WITH(trace_reference_beams(
                          make_not_null(&flat), make_not_null(&camera),
                          /* frame */ 0, {{{1.0, 1.0}}}, options, beam_options),
                      Catch::Matchers::ContainsSubstring("target radius"));
  }
  CHECK(get_output(BeamStatus::Valid) == "Valid");
  CHECK(get_output(BeamStatus::DegeneratePole) == "DegeneratePole");
  CHECK(get_output(BeamStatus::Missing) == "Missing");
  CHECK(get_output(BeamStatus::Ambiguous) == "Ambiguous");
  CHECK(get_output(BeamStatus::Grazing) == "Grazing");
  CHECK(get_output(BeamStatus::NotSmooth) == "NotSmooth");
}

}  // namespace

// [[TimeOut, 30]]
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ReferenceBeams",
                  "[Unit][ParallelAlgorithms]") {
  test_first_outward_crossing();
  test_flags();
  test_flat_static();
  test_flat_boosted();
  test_kerr();
}

}  // namespace ray_tracing
