// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include "Utilities/CleanupRoutine.hpp"

#include "DataStructures/Matrix.hpp"
#include "DataStructures/Tensor/EagerMath/CartesianToSpherical.hpp"
#include "IO/H5/Dat.hpp"
#include "IO/H5/File.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "Utilities/FileSystem.hpp"
#include "Utilities/GetOutput.hpp"

#include "FailureBackground.hpp"

namespace ray_tracing {
namespace {
class Sequence : public Camera {
 public:
  using Camera::Camera;
  bool fail = false;
  bool fatal = false;

  size_t num_rays(const size_t frame) const override {
    constexpr std::array<size_t, 6> counts{{1, 1, 6, 3, 1, 6}};
    return counts.at(frame);
  }

  tuples::tagged_tuple_from_typelist<tags> operator()(
      const size_t i,
      const BackgroundSpacetime& /*background*/) const override {
    if (fatal) {
      throw std::logic_error("source invariant");
    }
    if (fail and i == 1) {
      throw std::runtime_error("source unavailable");
    }
    return tuples::tagged_tuple_from_typelist<tags>{
        time(), tnsr::I<double, 3>{{{10. * i, time(), 0.}}},
        tnsr::i<double, 3>{{{-1., 0., 0.}}}, -4.};
  }
};

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Partitions",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  Sequence source{{0., 0., 0.},
                  {1., 0., 0.},
                  {0., 0., 1.},
                  PerspectiveProjection{{60., 40.}},
                  {6, 1},
                  true,
                  2.,
                  .5,
                  6,
                  4.};
  TraceOptions options{};
  for (const size_t steps : std::array<size_t, 3>{{0, 2, 5}}) {
    options.num_output_steps = steps;
    const std::string file = "Partitions." + std::to_string(getpid()) + ".h5";
    REQUIRE_FALSE(file_system::check_if_file_exists(file));
    const CleanupRoutine cleanup{[&file]() { std::remove(file.c_str()); }};
    trace_frames(make_not_null(&flat), make_not_null(&source), 0, 2, options,
                 file);
    CHECK(source.time() == 4.5);
    const h5::H5File<h5::AccessType::ReadOnly> output(file);
    for (size_t frame = 0; frame < 6; ++frame) {
      const auto label = "Frame" + std::to_string(frame);
      const auto& data = output.get<h5::Dat>("Camera/" + label);
      const size_t count = source.num_rays(frame) / 2;
      CHECK(data.get_dimensions()[0] == count);
      CHECK(data.get_dimensions()[1] == 9);
      if (count > 0) {
        const auto rows = data.get_data();
        CHECK(rows(0, 0) == 0.);
        CHECK(rows(0, 1) == static_cast<int>(RayStatus::TimeLimitReached));
        CHECK(rows(0, 2) == approx(4.));
        CHECK(rows(0, 3) == approx(2. + .5 * frame));
      }
      output.close_current_object();
      const auto paths = output.all_files<h5::Dat>("/");
      CHECK(std::count(paths.begin(), paths.end(),
                       "/RayTraces/" + label + "/Ray0.dat") ==
            (count > 0 and steps > 0 ? 1 : 0));
      if (count > 0 and steps > 0) {
        const auto history =
            output.get<h5::Dat>("RayTraces/" + label + "/Ray0").get_data();
        REQUIRE(history.rows() == steps);
        CHECK(history(0, 0) == 0.);
        CHECK(history(steps - 1, 0) == approx(4.));
        output.close_current_object();
      }
    }
  }

  const RayResults control("control", 6);
  const RayStatuses reasons("reasons", 6);
  const RayTraces recorded("recorded", 6, 5);
  trace_frame(control, reasons, recorded, make_not_null(&flat),
              make_not_null(&source), 2, 0, 1, options);
  for (size_t rank = 0; rank < 2; ++rank) {
    const RayResults rows("rows", 3);
    const RayStatuses status("status", 3);
    const RayTraces history("history", 3, 5);
    trace_frame(rows, status, history, make_not_null(&flat),
                make_not_null(&source), 2, rank, 2, options);
    for (size_t i = 0; i < 3; ++i) {
      const size_t index = 3 * rank + i;
      CHECK(rows(i, 0) == approx(10. * index + 4.));
      CHECK(status(i) == reasons(index));
      for (size_t k = 0; k < num_vars; ++k) {
        CHECK(rows(i, k) == control(index, k));
        for (size_t j = 0; j < 5; ++j) {
          CHECK(history(i, j, k) == recorded(index, j, k));
        }
      }
    }
  }
  CHECK(control(5, 0) == approx(54.));
}

// Synthetic flat data with independent failures at negative screen offsets.
// For a +x view and +z up, right is -y.
class LaunchBackground : public WrappedGr<gr::Solutions::Minkowski<3>> {
 public:
  bool inject = true;
  bool shifted = false;
  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3, Frame>& x, const double time,
      const std::optional<gsl::not_null<std::vector<size_t>*>> order)
      const override {
    auto fields =
        WrappedGr<gr::Solutions::Minkowski<3>>::variables(x, time, order);
    if (shifted) {
      get<gr::Tags::Shift<double, 3>>(*fields).get(0) = 2.;
      return fields;
    }
    if (inject and time == 2. and not order) {
      if (x.get(1) == 4.) {
        return std::nullopt;
      }
      if (x.get(1) == 3.) {
        get(get<gr::Tags::Lapse<double>>(*fields)) = 0.;
      }
      if (x.get(1) == 2.) {
        get<gr::Tags::Shift<double, 3>>(*fields).get(0) = 2.;
      }
      if (x.get(1) == 1.) {
        get<gr::Tags::InverseSpatialMetric<double, 3>>(*fields).get(2, 2) = -1.;
      }
      if (x.get(1) == -1.) {
        get<gr::Tags::Shift<double, 3>>(*fields).get(1) =
            std::numeric_limits<double>::quiet_NaN();
      }
    }
    return fields;
  }
};

void check_displaced_failures() {
  LaunchBackground bg{};
  bg.shifted = true;
  Camera normal{{0., 0., 0.},
                {1., 0., 0.},
                {1., 0., 1.},
                OrthographicProjection{{8., 2.}},
                {3, 1},
                false,
                2.,
                0.,
                1,
                .1,
                false,
                {-2., 0., 0.}};
  normal.initialize(0, bg);
  normal = Camera::from_observer(normal.observer_state(), normal.projection(),
                                 normal.resolution(), false, .1);
  normal.initialize(0, bg);
  CHECK(normal.four_velocity() == tnsr::A<double, 3>{{1., -2., 0., 0.}});
  CHECK(get<Tags::Momentum<double>>(normal(0, bg)).get(0) == approx(-1.));
  bg.shifted = false;
  Camera camera{{0., 0., 0.},
                {1., 0., 0.},
                {0., 0., 1.},
                OrthographicProjection{{8., 2.}},
                {9, 1},
                false,
                1.,
                1.,
                2,
                .1};
  TraceOptions options{};
  options.num_output_steps = 3;
  bg.inject = false;
  camera.initialize(1, bg);
  auto supplied =
      Camera::from_observer(camera.observer_state(), camera.projection(),
                            camera.resolution(), false, .1, false, 1., 1., 2);
  auto invalid = camera.observer_state();
  invalid.position[1] = 3.;
  bg.inject = true;
  auto bad = Camera::from_observer(invalid, camera.projection(),
                                   camera.resolution(), false, .1);
  CHECK_THROWS_AS(bad.initialize(0, bg), std::runtime_error);
  bg.inject = false;
  bad.initialize(0, bg);
  CHECK(bad.observer_state().position == invalid.position);
  for (auto* source : {&camera, &supplied}) {
    const RayResults rows("rows", 9);
    const RayStatuses status("status", 9);
    const RayTraces history("history", 9, 3);
    for (bool inject : {false, true, false}) {
      bg.inject = inject;
      trace_frame(rows, status, history, make_not_null(&bg),
                  make_not_null(source), 1, 0, 1, options);
      for (size_t i = 0; i < 9; ++i) {
        CAPTURE(inject, i);
        if (inject and (i < 4 or i == 5)) {
          CHECK(status(i) ==
                (i == 0 ? RayStatus::OutsideBackground : RayStatus::Failed));
          for (size_t j = 0; j < 7; ++j) {
            CHECK(std::isnan(rows(i, j)));
            for (size_t k = 0; k < 3; ++k) {
              CHECK(std::isnan(history(i, k, j)));
            }
          }
        } else {
          CHECK(status(i) == RayStatus::TimeLimitReached);
          CHECK(rows(i, 0) == approx(.1));
          CHECK(rows(i, 1) == approx(4. - static_cast<double>(i)));
          CHECK(rows(i, 6) == 0.);
        }
      }
    }
  }
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.WorkerFailures.Frame",
                  "[Unit][ParallelAlgorithms]") {
  check_displaced_failures();
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  Sequence source{{0., 0., 0.},
                  {1., 0., 0.},
                  {0., 0., 1.},
                  PerspectiveProjection{{60., 40.}},
                  {6, 1},
                  true,
                  2.,
                  .5,
                  6,
                  4.};
  TraceOptions options{};
  options.num_output_steps = 5;
#ifdef KOKKOS_ENABLE_OPENMP
  if (const auto* threads = std::getenv("OMP_NUM_THREADS")) {
    CHECK(Kokkos::DefaultHostExecutionSpace{}.concurrency() ==
          std::stoi(threads));
  }
#endif
  const RayResults rows("rows", 3);
  const RayStatuses status("status", 3);
  const RayTraces history("history", 3, 5);
  const auto run = [&]() {
    trace_frame(rows, status, history, make_not_null(&flat),
                make_not_null(&source), 3, 0, 1, options);
  };
  run();
  CHECK(history(1, 4, 0) == approx(14.));
  test::FailureBackground bg{};
  *bg.fault = test::Fault::All;
  trace_frame(rows, status, history, make_not_null(&bg), make_not_null(&source),
              3, 0, 1, options);
  CHECK(status(0) == RayStatus::Failed);
  CHECK(std::isnan(rows(0, 0)));
  CHECK(std::isnan(history(0, 0, 0)));
  CHECK(std::isnan(history(0, 4, 0)));
  run();
  source.fail = true;
  run();
  CHECK(status(1) == RayStatus::Failed);
  for (size_t k = 0; k < num_vars; ++k) {
    CHECK(std::isnan(rows(1, k)));
    for (size_t j = 0; j < 5; ++j) {
      CHECK(std::isnan(history(1, j, k)));
    }
  }
  for (size_t i : std::array<size_t, 2>{{0, 2}}) {
    CHECK(status(i) == RayStatus::TimeLimitReached);
    CHECK(rows(i, 0) == approx(10. * i + 4.));
    CHECK(history(i, 2, 0) == approx(10. * i + 2.));
  }
  source.fatal = true;
  CHECK_THROWS_AS(run(), std::logic_error);
  source.fatal = false;
  source.fail = false;
  options.max_redshift = -1.;
  run();
  CHECK(status(1) == RayStatus::Captured);
  CHECK(history(1, 0, 0) == 10.);
  CHECK(std::isnan(history(1, 4, 0)));
  options.max_redshift = 5.;
  run();
  CHECK(status(1) == RayStatus::TimeLimitReached);
  CHECK(history(1, 4, 0) == approx(14.));
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.EmptyHistory",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  Camera camera{{0., 0., 0.},
                {1., 0., 0.},
                {0., 0., 1.},
                PerspectiveProjection{{60., 40.}},
                {3, 1},
                true,
                2.,
                .5,
                2,
                4.};
  TraceOptions options{};
  options.num_output_steps = 2;
  const RayResults rows("rows", 0);
  const RayStatuses status("status", 0);
  const auto trace = [&](const std::optional<RayTraces>& history) {
    trace_frame(rows, status, history, make_not_null(&flat),
                make_not_null(&camera), 0, 0, 4, options);
  };
  CHECK_THROWS_AS(trace_frame(RayResults("bad", 1), status, std::nullopt,
                              make_not_null(&flat), make_not_null(&camera), 0,
                              0, 4, options),
                  std::invalid_argument);
  CHECK_THROWS_AS(partition_ranks(1, 0, 0), std::invalid_argument);
  CHECK_THROWS_AS(trace(RayTraces("wrong", 1, 2)), std::invalid_argument);
  CHECK_THROWS_AS(trace(std::nullopt), std::invalid_argument);
  CHECK_THROWS_AS(trace(RayTraces("wrong", 0, 3)), std::invalid_argument);
  trace(RayTraces("empty", 0, 2));
  options.num_output_steps = 1;
  CHECK_THROWS_AS(
      trace_frames(make_not_null(&flat), make_not_null(&camera), 0, 4, options),
      std::invalid_argument);
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.FrameSequence",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  Camera camera{{0., 0., 0.},
                {1., 0., 0.},
                {0., 0., 1.},
                PerspectiveProjection{{60., 40.}},
                {3, 1},
                true,
                2.,
                .5,
                2,
                4.};
  TraceOptions options{};
  options.num_output_steps = 3;
  const std::string file = "Unit.RayTracer.FrameSequence.h5";
  REQUIRE_FALSE(file_system::check_if_file_exists(file));
  trace_frames(make_not_null(&flat), make_not_null(&camera), 0, 1, options,
               file);
  CHECK(camera.time() == 2.5);
  {
    const h5::H5File<h5::AccessType::ReadOnly> output(file);
    for (const std::string frame : {"Frame0", "Frame1"}) {
      const auto data = output.get<h5::Dat>("Camera/" + frame).get_data();
      REQUIRE(data.rows() == 3);
      CHECK(data(1, 1) == static_cast<int>(RayStatus::TimeLimitReached));
      CHECK(data(1, 2) == approx(4.));
      CHECK(data(1, 8) == 0.);
      output.close_current_object();
      const auto trace =
          output.get<h5::Dat>("RayTraces/" + frame + "/Ray1").get_data();
      REQUIRE(trace.rows() == 3);
      CHECK(trace(1, 0) == approx(2.));
      output.close_current_object();
    }
  }
  file_system::rm(file, true);
}

void test_partition_ranks() {
  INFO("Partition rays across ranks");
  const auto maximum = std::numeric_limits<size_t>::max();
  CHECK_THROWS_AS(partition_ranks(0, 2, 2), std::invalid_argument);
  CHECK(partition_ranks(maximum, maximum - 1, maximum) ==
        std::make_pair(maximum - 1, size_t{1}));
  CHECK(partition_ranks(maximum - 1, maximum / 2, maximum) ==
        std::make_pair(maximum / 2 - 1, size_t{1}));
  const size_t half = maximum / 2 + 1;
  CHECK(partition_ranks(half, 1, 2) == std::make_pair(half / 2, half / 2));
  for (size_t num_ranks = 1; num_ranks <= 8; ++num_ranks) {
    for (size_t total_num_rays = 0; total_num_rays <= 20; ++total_num_rays) {
      CAPTURE(num_ranks);
      CAPTURE(total_num_rays);
      // Ranks must cover all rays exactly once, in order, and be balanced
      size_t expected_start = 0;
      for (size_t rank = 0; rank < num_ranks; ++rank) {
        CAPTURE(rank);
        const auto [ray_index_start, num_rays_this_rank] =
            partition_ranks(total_num_rays, rank, num_ranks);
        CHECK(ray_index_start == total_num_rays * rank / num_ranks);
        CHECK(ray_index_start == expected_start);
        CHECK(num_rays_this_rank >= total_num_rays / num_ranks);
        CHECK(num_rays_this_rank <= total_num_rays / num_ranks + 1);
        expected_start += num_rays_this_rank;
      }
      CHECK(expected_start == total_num_rays);
    }
  }
}

double radius(const RayResults& ray_results, const size_t i) {
  return sqrt(square(ray_results(i, 0)) + square(ray_results(i, 1)) +
              square(ray_results(i, 2)));
}

void test_ray_status_output() {
  CHECK(get_output(RayStatus::TimeLimitReached) == "TimeLimitReached");
  CHECK(get_output(RayStatus::Escaped) == "Escaped");
  CHECK(get_output(RayStatus::Captured) == "Captured");
  CHECK(get_output(RayStatus::OutsideBackground) == "OutsideBackground");
  CHECK(get_output(RayStatus::Failed) == "Failed");
}

void test_schwarzschild() {
  INFO("Ray tracing in Schwarzschild spacetime");
  // Trace three equatorial rays in the x-y plane (z=0) around the critical
  // impact parameter in Schwarzschild spacetime, so one ray should fall into
  // the horizon and the others should scatter.
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.}}, /* center */ {{0., 0., 0.}}}};
  const double b_critical = sqrt(27.);
  // The delta_b perturbation around the critical impact parameter must be large
  // enough to account for the error we make in starting parallel rays at finite
  // distance from the black hole.
  const double delta_b = 0.5;
  const double distance = 100.;
  // Rays are emitted from top to bottom along the up direction, so their impact
  // parameters are b_critical + 1.5 delta_b, b_critical + 0.5 delta_b, and
  // b_critical - 0.5 delta_b. A ray exactly at the critical impact parameter
  // would orbit the black hole for a long time.
  const double b_center = b_critical + 0.5 * delta_b;
  Camera camera{/* position */
                {distance, b_center, 0.},
                /* focus */ {0., b_center, 0.},
                /* up */ {0., 1., 0.},
                OrthographicProjection{{{1., 2. * delta_b}}},
                /* resolution */ {1, 3},
                /* center_rays */ false,
                /* start_time */ 0.,
                /* interval */ 0.,
                /* num frames */ 1,
                /* integration_time */ 2. * distance};
  const size_t num_rays = camera.num_rays(/* frame */ 0);
  CHECK(num_rays == 3);
  TraceOptions options{};
  options.num_output_steps = 100;
  const RayResults ray_results("ray_results", num_rays);
  const RayStatuses ray_statuses("ray_statuses", num_rays);
  const RayTraces ray_traces("ray_traces", num_rays, options.num_output_steps);
  const std::string output_file_name = "RayTracerTest_Schwarzschild.h5";
  if (file_system::check_if_file_exists(output_file_name)) {
    file_system::rm(output_file_name, true);
  }
  trace_frame(ray_results, ray_statuses, ray_traces,
              make_not_null(&background_spacetime), make_not_null(&camera),
              /* frame */ 0,
              /* rank */ 0, /* num_ranks */ 1, options, output_file_name,
              "Camera/Frame0", "RayTraces/Frame0");
  for (size_t i = 0; i < num_rays; ++i) {
    CAPTURE(i);
    CAPTURE(ray_statuses(i));
    tnsr::I<double, 3> final_position{};
    get<0>(final_position) = ray_results(i, 0);
    get<1>(final_position) = ray_results(i, 1);
    get<2>(final_position) = ray_results(i, 2);
    CAPTURE(final_position);
    // Equatorial rays should keep z = 0
    CHECK(get<2>(final_position) == approx(0.));
    if (i < 2) {
      // Ray above critical impact parameter should scatter
      CHECK(ray_statuses(i) == RayStatus::TimeLimitReached);
      const auto final_position_spherical =
          cartesian_to_spherical(final_position);
      CAPTURE(final_position_spherical);
      CHECK(get<0>(final_position_spherical) > distance / 2.);
      CHECK(get<1>(final_position_spherical) == approx(M_PI_2));
    } else {
      // Ray below critical impact parameter should end near the horizon
      CHECK(ray_statuses(i) == RayStatus::Captured);
      CHECK(radius(ray_results, i) < 2.5);
      CHECK(ray_results(i, num_vars - 1) > options.max_redshift);
    }
  }
  {
    INFO("Check traces");
    for (size_t i = 0; i < num_rays; ++i) {
      CAPTURE(i);
      // The first trace step is the initial state of the ray
      const auto initial_state = camera(i, background_spacetime);
      for (size_t d = 0; d < 3; ++d) {
        CHECK(ray_traces(i, 0, d) ==
              get<Tags::Position<double>>(initial_state).get(d));
        CHECK(ray_traces(i, 0, d + 3) ==
              get<Tags::Momentum<double>>(initial_state).get(d));
      }
      CHECK(ray_traces(i, 0, num_vars - 1) == 0.);
      for (size_t k = 0; k < num_vars; ++k) {
        CAPTURE(k);
        const double last_trace =
            ray_traces(i, options.num_output_steps - 1, k);
        if (ray_statuses(i) == RayStatus::TimeLimitReached) {
          // The last trace step is the final state of the ray
          CHECK(last_trace == ray_results(i, k));
        } else {
          // Steps after the ray stopped are NaN
          CHECK(std::isnan(last_trace));
        }
      }
    }
  }
  {
    INFO("Integrate again without intermediate output");
    // Results must be consistent with the run that recorded traces
    options.num_output_steps = 0;
    const RayResults ray_results_no_traces("ray_results_no_traces", num_rays);
    const RayStatuses ray_statuses_no_traces("ray_statuses_no_traces",
                                             num_rays);
    trace_frame(ray_results_no_traces, ray_statuses_no_traces, std::nullopt,
                make_not_null(&background_spacetime), make_not_null(&camera),
                /* frame */ 0,
                /* rank */ 0, /* num_ranks */ 1, options);
    for (size_t i = 0; i < num_rays; ++i) {
      CAPTURE(i);
      CHECK(ray_statuses_no_traces(i) == ray_statuses(i));
      for (size_t k = 0; k < num_vars; ++k) {
        CAPTURE(k);
        CHECK(ray_results_no_traces(i, k) == approx(ray_results(i, k)));
      }
    }
  }
  {
    INFO("Stop rays at escape radius");
    options.escape_radius = distance / 2.;
    const RayResults ray_results_escape("ray_results_escape", num_rays);
    const RayStatuses ray_statuses_escape("ray_statuses_escape", num_rays);
    trace_frame(ray_results_escape, ray_statuses_escape, std::nullopt,
                make_not_null(&background_spacetime), make_not_null(&camera),
                /* frame */ 0,
                /* rank */ 0, /* num_ranks */ 1, options);
    for (size_t i = 0; i < num_rays; ++i) {
      CAPTURE(i);
      if (i < 2) {
        // Rays start outside the escape radius, but are only stopped once
        // they move outward beyond it after scattering
        CHECK(ray_statuses_escape(i) == RayStatus::Escaped);
        CHECK(radius(ray_results_escape, i) > distance / 2.);
        CHECK(radius(ray_results_escape, i) < radius(ray_results, i));
      } else {
        CHECK(ray_statuses_escape(i) == RayStatus::Captured);
      }
    }
  }
  {
    INFO("Check output file");
    const h5::H5File<h5::AccessType::ReadOnly> output_file(output_file_name);
    const auto& camera_output =
        output_file.get<h5::Dat>("Camera/Frame0").get_data();
    CHECK(camera_output.columns() == num_vars + 2);
    for (size_t i = 0; i < num_rays; ++i) {
      CAPTURE(i);
      CHECK(camera_output(i, 0) == static_cast<double>(i));
      CHECK(camera_output(i, 1) ==
            static_cast<double>(static_cast<int>(ray_statuses(i))));
      for (size_t k = 0; k < num_vars; ++k) {
        CAPTURE(k);
        CHECK(camera_output(i, k + 2) == ray_results(i, k));
      }
    }
    output_file.close_current_object();
    for (size_t i = 0; i < num_rays; ++i) {
      CAPTURE(i);
      const auto& trace_output =
          output_file.get<h5::Dat>("RayTraces/Frame0/Ray" + std::to_string(i))
              .get_data();
      for (size_t j = 0; j < trace_output.rows(); ++j) {
        CAPTURE(j);
        for (size_t k = 0; k < num_vars; ++k) {
          CAPTURE(k);
          if (std::isnan(ray_traces(i, j, k))) {
            CHECK(std::isnan(trace_output(j, k)));
          } else {
            CHECK(trace_output(j, k) == ray_traces(i, j, k));
          }
        }
      }
      output_file.close_current_object();
    }
  }
  if (file_system::check_if_file_exists(output_file_name)) {
    file_system::rm(output_file_name, true);
  }
}

void test_schwarzschild_shadow() {
  INFO("Shadow of a Schwarzschild black hole");
  // A static observer at radius r sees the shadow of a Schwarzschild black hole
  // with angular radius sin(alpha) = sqrt(27) M / r * sqrt(1 - 2M / r).
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.}}, /* center */ {{0., 0., 0.}}}};
  const double distance = 10.;
  const double shadow_angle =
      asin(sqrt(27.) / distance * sqrt(1. - 2. / distance));
  // Scan the vertical direction of the screen across the shadow
  const double half_opening_angle = 1.4 * shadow_angle;
  const size_t resolution = 51;
  Camera camera{
      /* position */
      {distance, 0., 0.},
      /* focus */ {0., 0., 0.},
      /* up */ {0., 0., 1.},
      PerspectiveProjection{{{1., 2. * half_opening_angle * 180. / M_PI}}},
      /* resolution */ {1, resolution},
      /* center_rays */ false,
      /* start_time */ 0.,
      /* interval */ 0.,
      /* num frames */ 1,
      /* integration_time */ 1000.};
  TraceOptions options{};
  options.abs_tol = 1.e-8;
  options.rel_tol = 1.e-8;
  options.escape_radius = 3. * distance;
  const RayResults ray_results("ray_results", resolution);
  const RayStatuses ray_statuses("ray_statuses", resolution);
  trace_frame(ray_results, ray_statuses, std::nullopt,
              make_not_null(&background_spacetime), make_not_null(&camera),
              /* frame */ 0,
              /* rank */ 0, /* num_ranks */ 1, options);
  // The shadow angle must lie between the largest angle of a captured ray and
  // the smallest angle of an escaped ray
  double max_captured_angle = 0.;
  double min_escaped_angle = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < resolution; ++i) {
    CAPTURE(i);
    CAPTURE(ray_statuses(i));
    const double screen_y = 2. * camera.screen_coordinates(i)[1] - 1.;
    const double angle = abs(atan(screen_y * tan(half_opening_angle)));
    CAPTURE(angle);
    if (ray_statuses(i) == RayStatus::Captured) {
      max_captured_angle = std::max(max_captured_angle, angle);
    } else {
      CHECK(ray_statuses(i) == RayStatus::Escaped);
      min_escaped_angle = std::min(min_escaped_angle, angle);
    }
  }
  CAPTURE(shadow_angle);
  CHECK(max_captured_angle < shadow_angle);
  CHECK(min_escaped_angle > shadow_angle);
}

}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer",
                  "[Unit][ParallelAlgorithms]") {
  test_partition_ranks();
  test_ray_status_output();
  test_schwarzschild();
  test_schwarzschild_shadow();
}

}  // namespace ray_tracing
