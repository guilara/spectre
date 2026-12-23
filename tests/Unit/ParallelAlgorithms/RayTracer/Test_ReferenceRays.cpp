// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceRays.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/StdArrayHelpers.hpp"

#include "FailureBackground.hpp"

namespace ray_tracing {
namespace {

Camera make_camera(const std::array<size_t, 2>& resolution,
                   const std::array<double, 3>& velocity) {
  return Camera{/* position */ {{30.0, 0.0, 0.0}},
                /* focus */ {{0.0, 0.0, 0.0}},
                /* up */ {{0.0, 0.0, 1.0}},
                PerspectiveProjection{{{60.0, 40.0}}},
                resolution,
                /* center_rays */ true,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                /* integration_time */ 500.0,
                /* only_upper_half */ false,
                velocity};
}

// Cartesian sky direction n = -Pi / |Pi| at launch
std::array<double, 3> launch_sky_direction(
    const Camera& camera, const std::array<double, 3>& rest_frame_direction) {
  const auto momentum = camera.launch_momentum(rest_frame_direction);
  const std::array<double, 3> pi{
      {get<0>(momentum), get<1>(momentum), get<2>(momentum)}};
  return -pi / magnitude(pi);
}

// Samples at the pixel centers and displaced by fractional offsets, also
// beyond the pixel and the image
std::vector<BeamSample> make_samples() {
  return {BeamSample{0, {{0.0, 0.0}}}, BeamSample{7, {{0.3, -0.45}}},
          BeamSample{11, {{-1.7, 1.2}}}, BeamSample{5, {{2.0, 0.0}}}};
}

std::array<double, 2> pixel_index(const BeamSample& sample,
                                  const size_t width) {
  // Same arithmetic as `trace_beams`
  return {
      {static_cast<double>(sample.ray_index % width) + sample.pixel_offset[0],
       static_cast<double>(sample.ray_index / width) + sample.pixel_offset[1]}};
}

void test_flat(const std::array<double, 3>& velocity) {
  INFO("Ordinary rays in flat spacetime travel on straight lines");
  CAPTURE(velocity);
  WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  const std::array<size_t, 2> resolution{{4, 3}};
  auto camera = make_camera(resolution, velocity);
  LightBeamOptions beam_options{};
  beam_options.target_radius = 100.0;
  const TraceOptions options{};
  const auto samples = make_samples();
  const auto rays = trace_reference_rays(make_not_null(&background_spacetime),
                                         make_not_null(&camera), 0, samples,
                                         options, beam_options);
  REQUIRE(rays.size() == samples.size());
  // Tolerance: in flat spacetime Pi is constant and the position is linear
  // in time, so the integration is exact up to roundoff
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  for (size_t s = 0; s < rays.size(); ++s) {
    CAPTURE(s);
    const auto& ray = rays[s];
    REQUIRE(ray.ray_status == RayStatus::Escaped);
    REQUIRE(ray.crossed);
    CHECK_FALSE(ray.degenerate_pole);
    CHECK_FALSE(ray.ambiguous);
    CHECK_FALSE(ray.grazing);
    // The launch is the camera's continuous projection at the displaced
    // pixel index
    const auto screen =
        camera.screen_direction(pixel_index(samples[s], resolution[0]));
    CHECK(ray.launch_direction == screen.direction);
    CHECK(ray.launch_energy == camera.launch_energy(screen.direction));
    CHECK_ITERABLE_CUSTOM_APPROX(ray.sky_direction,
                                 launch_sky_direction(camera, screen.direction),
                                 custom_approx);
    CHECK(magnitude(std::array<double, 3>{
              {ray.crossing_state[0], ray.crossing_state[1],
               ray.crossing_state[2]}}) == custom_approx(100.0));
  }
}

void test_same_as_reference_beams() {
  INFO("The central ray of a reference beam is the same ordinary ray");
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.5}},
       /* center */ {{0., 0., 0.}}}};
  const std::array<size_t, 2> resolution{{4, 3}};
  auto camera = make_camera(resolution, {{0.0, 0.0, 0.0}});
  LightBeamOptions light_beam_options{};
  light_beam_options.target_radius = 60.0;
  BeamOptions beam_options{};
  beam_options.target_radius = 60.0;
  const TraceOptions options{};
  const auto samples = make_samples();
  const auto rays = trace_reference_rays(make_not_null(&background_spacetime),
                                         make_not_null(&camera), 0, samples,
                                         options, light_beam_options);
  std::vector<std::array<double, 2>> pixel_indices{};
  for (const auto& sample : samples) {
    pixel_indices.push_back(pixel_index(sample, resolution[0]));
  }
  const auto beams = trace_reference_beams(
      make_not_null(&background_spacetime), make_not_null(&camera), 0,
      pixel_indices, options, beam_options);
  REQUIRE(beams.size() == rays.size());
  for (size_t s = 0; s < rays.size(); ++s) {
    CAPTURE(s);
    const auto& ray = rays[s];
    const auto& beam = beams[s];
    // Same launch, the same integrator and options: the same solve
    CHECK(ray.ray_status == beam.ray_statuses[0]);
    CHECK(ray.launch_direction == beam.screen.direction);
    if (ray.crossed) {
      CHECK(ray.crossing_time == approx(beam.crossing_times[0]));
      CHECK_ITERABLE_APPROX(ray.sky_direction, beam.sky_direction);
    } else {
      CHECK(std::isnan(beam.crossing_times[0]));
    }
  }
}

void test_capture() {
  INFO("A ray into the black hole is captured and has no crossing");
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.}},
       /* center */ {{0., 0., 0.}}}};
  // Odd resolution: the central pixel looks at the black hole
  auto camera = make_camera({{3, 3}}, {{0.0, 0.0, 0.0}});
  LightBeamOptions beam_options{};
  beam_options.target_radius = 60.0;
  const auto rays = trace_reference_rays(
      make_not_null(&background_spacetime), make_not_null(&camera), 0,
      {BeamSample{4, {{0.0, 0.0}}}}, TraceOptions{}, beam_options);
  REQUIRE(rays.size() == 1);
  CHECK(rays[0].ray_status == RayStatus::Captured);
  CHECK_FALSE(rays[0].crossed);
  CHECK(std::isnan(rays[0].crossing_time));
  CHECK(std::isnan(rays[0].sky_direction[0]));
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.WorkerFailures.Rays",
                  "[Unit][ParallelAlgorithms]") {
  test::FailureBackground background{};
  Camera camera{{0., 0., 0.},
                {1., 0., 0.},
                {0., 0., 1.},
                PerspectiveProjection{{60., 60.}},
                {3, 3},
                true,
                0.,
                0.,
                1,
                100.};
  const auto run = [&]() {
    return trace_reference_rays(
        make_not_null(&background), make_not_null(&camera), 0,
        {{3, {}, 0}, {4, {}, 1}, {5, {}, 2}}, {},
        LightBeamOptions{.target_radius = 20., .length_scale = 1.});
  };
  for (auto failure : {test::Fault::Missing, test::Fault::Integration}) {
    *background.fault = failure;
    const auto rays = run();
    CHECK(rays[1].ray_status == (failure == test::Fault::Missing
                                     ? RayStatus::OutsideBackground
                                     : RayStatus::Failed));
    CHECK_FALSE(rays[1].crossed);
    CHECK_FALSE(rays[1].ambiguous);
    CHECK_FALSE(rays[1].grazing);
    CHECK(std::isnan(rays[1].crossing_time));
    CHECK(std::isnan(rays[1].crossing_state[0]));
    CHECK(std::isnan(rays[1].sky_direction[0]));
    CHECK(rays[0].crossed);
    CHECK(rays[2].crossing_time == approx(-20.));
  }
  *background.fault = test::Fault::Allocation;
  CHECK_THROWS_AS(run(), std::bad_alloc);
  *background.fault = test::Fault::Invariant;
  CHECK_THROWS_AS(run(), std::overflow_error);
}

}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ReferenceRays",
                  "[Unit][ParallelAlgorithms]") {
  test_flat({{0.0, 0.0, 0.0}});
  test_flat({{-0.5, 0.2, 0.1}});
  test_same_as_reference_beams();
  test_capture();
}

}  // namespace ray_tracing
