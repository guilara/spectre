// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/CleanupRoutine.hpp"

#include "FailureBackground.hpp"

namespace ray_tracing {
namespace {
using Flat = WrappedGr<gr::Solutions::Minkowski<3>>;

class TestBackground : public Flat {
 public:
  std::shared_ptr<size_t> initializations = std::make_shared<size_t>(0);
  bool fail = false;
  std::unique_ptr<BackgroundSpacetime> get_clone() const override {
    return std::make_unique<TestBackground>(*this);
  }
  void initialize(std::array<double, 2> /*bounds*/) override {
    ++*initializations;
  }
  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3, Frame>& x, const double time,
      const std::optional<gsl::not_null<std::vector<size_t>*>> order)
      const override {
    if (fail and time < 0.) {
      throw std::runtime_error("synthetic failure");
    }
    if (x.get(0) >= 10. and x.get(1) >= 0.3) {
      return std::nullopt;
    }
    return Flat::variables(x, time, order);
  }
};

Camera camera(const double duration = 100.) {
  return Camera{{{0., 0., 0.}},
                {{10., 0., 0.}},
                {{0., 0., 1.}},
                PerspectiveProjection{{{60., 60.}}},
                {{3, 3}},
                true,
                0.,
                0.,
                1,
                duration};
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.TraceSession",
                  "[Unit][ParallelAlgorithms]") {
  const LightBeamOptions settings{.target_radius = 20., .length_scale = 1.};
  const auto kerr = [](const double speed) {
    return WrappedGr<gr::Solutions::KerrSchild>{gr::Solutions::KerrSchild{
        1., {{0., 0., 0.5}}, {{-30., 0., 0.}}, {{0., speed, 0.}}}};
  };
  const TraceSession static_scene(kerr(0.), camera(), 0, {}, settings);
  const TraceSession boosted(kerr(0.01), camera(), 0, {}, settings);
  CHECK(static_scene.metadata().numbers.at("BackgroundBoostY") == 0.);
  CHECK(boosted.metadata().numbers.at("BackgroundBoostY") == 0.01);
  CHECK(static_scene.beam_key() != boosted.beam_key());
  CHECK(static_scene.ray_key() != boosted.ray_key());
  auto stencil = settings;
  stencil.stencil_scale *= 2.;
  const TraceSession changed(kerr(0.), camera(), 0, {}, stencil);
  CHECK(static_scene.beam_key() != changed.beam_key());
  CHECK(static_scene.ray_key() == changed.ray_key());
  CHECK_THROWS_AS(TraceSession(Flat{}, camera(), 1, {}, settings),
                  std::invalid_argument);
  for (double invalid : {0., -1., std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::quiet_NaN()}) {
    TraceOptions bad{};
    bad.abs_tol = invalid;
    CHECK_THROWS_AS(TraceSession(Flat{}, camera(), 0, bad, settings),
                    std::invalid_argument);
  }
  const BeamSample center{4, {{0., 0.}}, 42};
  const BeamSample other{4, {{2., -0.25}}, 43};
  TestBackground bg{};
  TraceSession first(bg, camera(), 0, {}, settings);
  const auto old = first.trace_rays({center});
  REQUIRE(old.rays[0].crossed);
  bg.fail = true;
  {
    TraceOptions logged{};
    logged.verbosity = ::Verbosity::Quiet;
    TraceSession second(bg, camera(), 0, logged, settings);
    const auto close_file = [](std::FILE* file) { std::fclose(file); };
    const std::unique_ptr<std::FILE, decltype(close_file)> log(std::tmpfile(),
                                                               close_file);
    REQUIRE(log != nullptr);
    REQUIRE(std::fflush(stdout) == 0);
    const int saved = dup(STDOUT_FILENO);
    REQUIRE(saved >= 0);
    int restored = -1;
    {
      const CleanupRoutine restore{[&]() {
        std::fflush(stdout);
        restored = dup2(saved, STDOUT_FILENO);
        close(saved);
      }};
      REQUIRE(dup2(fileno(log.get()), STDOUT_FILENO) == STDOUT_FILENO);
      const auto failed = second.trace_beams({center});
      CHECK(failed.ray_status(0) == RayStatus::Failed);
      CHECK_FALSE(std::isfinite(failed.angular_determinant(0)));
    }
    REQUIRE(restored == STDOUT_FILENO);
    std::rewind(log.get());
    std::array<char, 1024> buffer{};
    const auto size = std::fread(buffer.data(), 1, buffer.size(), log.get());
    const std::string output(buffer.data(), size);
    CHECK(output.find("Integrating light beam 0 failed: synthetic failure") !=
          std::string::npos);
    CHECK(second.trace_rays({center}).rays[0].ray_status == RayStatus::Failed);
  }
  CHECK(*bg.initializations == 2);
  CHECK_FALSE(beam_cache_reusable(first.metadata()));
  const auto beam = first.trace_beams({center});
  CHECK(beam.beam_status(0) == LightBeamStatus::Valid);
  CHECK(first.trace_beams({}).size() == 0);
  CHECK(first.trace_rays({}).rays.empty());
  CHECK_THROWS_AS(first.trace_beams({center, center}), std::invalid_argument);
  CHECK_THROWS_AS(first.trace_rays({BeamSample{9, {}, 1}}),
                  std::invalid_argument);
  CHECK_THROWS_AS(first.trace_rays({BeamSample{0, {}}}), std::invalid_argument);
  CHECK_THROWS_AS(first.trace_rays({BeamSample{
                      0, {{std::numeric_limits<double>::quiet_NaN(), 0.}}, 1}}),
                  std::invalid_argument);
  const auto more = first.trace_rays({other, center});
  const auto capacities = first.capacities();
  CHECK(more.samples[1].sample_id == 42);
  CHECK(more.rays[1].crossing_state == old.rays[0].crossing_state);
  CHECK(first.trace_rays({center}).rays[0].crossed);
  CHECK(first.capacities() == capacities);
  CHECK(*bg.initializations == 2);
  CHECK(beam.sample_id(0) == 42);
  CHECK(beam.angular_determinant(0) == approx(1.));
  CHECK(first.beam_key() != first.ray_key());

  bg.fail = false;
  auto side = settings;
  side.stencil_scale = 1.;
  side.max_stencil_retries = 0;
  TraceSession unavailable(bg, camera(), 0, {}, side);
  const auto result = unavailable.trace_beams({center});
  CHECK(result.beam_status(0) == LightBeamStatus::Unavailable);
  CHECK(std::isfinite(result.time(0)));
  CHECK(result.time(0) == approx(-20.));
  CHECK(result.state(0, 0) == approx(20.));
  CHECK(result.sky_direction(0, 0) == approx(1.));
  CHECK(result.ray_status(0) == RayStatus::Escaped);
  CHECK(std::isnan(result.angular_determinant(0)));
  CHECK(std::isnan(result.sky_jacobian(0, 0, 0)));
  TraceSession short_run(Flat{}, camera(1.), 0, {}, settings);
  CHECK(short_run.trace_rays({center}).rays[0].ray_status ==
        RayStatus::TimeLimitReached);
  TraceOptions cutoff{};
  cutoff.escape_radius = 0.001;
  TraceSession early(Flat{}, camera(), 0, cutoff, settings);
  const auto escaped = early.trace_rays({center}).rays[0];
  CHECK(escaped.ray_status == RayStatus::Escaped);
  CHECK_FALSE(escaped.crossed);
  CHECK(std::isnan(escaped.sky_direction[0]));
  cutoff.max_redshift = -1.;
  TraceSession capture(Flat{}, camera(), 0, cutoff, settings);
  CHECK(capture.trace_rays({center}).rays[0].ray_status == RayStatus::Captured);
  auto grazing = settings;
  grazing.grazing_tolerance = 2.;
  TraceSession tangent(Flat{}, camera(), 0, {}, grazing);
  CHECK(tangent.trace_rays({center}).rays[0].grazing);
  CHECK(tangent.trace_beams({center}).beam_status(0) ==
        LightBeamStatus::Grazing);
  const auto roots = first_outward_crossing({-1., 1., -1., 1.});
  CHECK(roots.ambiguous);
  CHECK(roots.interval == 0);
  CHECK(capacities[0] >= 2);
  CHECK(capacities[1] >= 1);
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.WorkerFailures.Session",
                  "[Unit][ParallelAlgorithms]") {
  test::FailureBackground background{};
  const LightBeamOptions options{.target_radius = 20., .length_scale = 1.};
  TraceSession session(background, camera(), 0, {}, options);
  const std::vector<BeamSample> samples{{3, {}, 3}, {4, {}, 4}, {5, {}, 5}};
  const auto retained = session.trace_beams(samples);
  CHECK(background.starts->load() == 15);
  REQUIRE(retained.beam_status(1) == LightBeamStatus::Valid);
  *background.fault = test::Fault::Rates;
  const auto missing = session.trace_beams(samples);
  CHECK(missing.ray_status(1) == RayStatus::Escaped);
  CHECK(missing.beam_status(1) == LightBeamStatus::Unavailable);
  CHECK(missing.time(1) == approx(-20.));
  CHECK(missing.sky_direction(1, 0) == approx(1.));
  CHECK(std::isnan(missing.sky_jacobian(1, 1, 0)));
  CHECK(std::isnan(missing.angular_determinant(1)));
  *background.fault = test::Fault::Integration;
  const auto failed = session.trace_beams(samples);
  CHECK(failed.ray_status(1) == RayStatus::Failed);
  CHECK(failed.beam_status(1) == LightBeamStatus::Missing);
  CHECK(std::isnan(failed.state(1, 0)));
  CHECK(std::isnan(failed.sky_direction(1, 0)));
  CHECK(std::isnan(failed.time(1)));
  for (size_t i : std::array<size_t, 2>{{0, 2}}) {
    CHECK(failed.beam_status(i) == LightBeamStatus::Valid);
    CHECK(failed.angular_determinant(i) == approx(1.));
    CHECK(missing.sky_direction(i, 1) == retained.sky_direction(i, 1));
  }
  *background.fault = test::Fault::Allocation;
  CHECK_THROWS_AS(session.trace_beams(samples), std::bad_alloc);
  *background.fault = test::Fault::None;
  TraceSession fresh(Flat{}, camera(), 0, {}, options);
  const auto expected = fresh.trace_beams(samples);
  const auto recovered = session.trace_beams(samples);
  CHECK(retained.angular_determinant(1) == approx(1.));
  CHECK(std::isnan(failed.time(1)));
  for (size_t i = 0; i < samples.size(); ++i) {
    CHECK(recovered.beam_status(i) == LightBeamStatus::Valid);
    CHECK(recovered.time(i) == expected.time(i));
    CHECK(recovered.angular_determinant(i) == expected.angular_determinant(i));
    for (size_t k = 0; k < 3; ++k) {
      CHECK(recovered.sky_direction(i, k) == expected.sky_direction(i, k));
      for (size_t a = 0; a < 2; ++a) {
        CHECK(recovered.sky_jacobian(i, k, a) ==
              expected.sky_jacobian(i, k, a));
      }
    }
  }
}

// The first step clips to -2. For the axial ray the x-position rate is
// unity. An off-axis ray has smaller Cartesian components.
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.WorkerFailures.Numerics",
                  "[Unit][ParallelAlgorithms]") {
  Flat flat{};
  Camera scene{{{1., 0., 0.}},
               {{10., 0., 0.}},
               {{0., 0., 1.}},
               PerspectiveProjection{{{60., 60.}}},
               {{3, 3}},
               true,
               0.,
               0.,
               1,
               2.};
  TraceOptions settings{};
  // The initial estimate uses 2 * rel_tol. Only the axial component
  // has scale 3 * rel_tol, which exceeds the finite range.
  settings.rel_tol = 6.1e307;
  const LightBeamOptions options{.target_radius = 2., .length_scale = 1.};
  TraceSession session(flat, scene, 0, settings, options);
  const std::vector<BeamSample> samples{{3, {}, 3}, {4, {}, 4}, {5, {}, 5}};
  const auto rays = session.trace_rays(samples);
  const auto beams = session.trace_beams(samples);
  REQUIRE(rays.rays.size() == 3);
  REQUIRE(beams.size() == 3);
  CHECK(rays.rays[1].ray_status == RayStatus::Failed);
  CHECK_FALSE(rays.rays[1].crossed);
  CHECK(std::isnan(rays.rays[1].crossing_time));
  CHECK(beams.ray_status(1) == RayStatus::Failed);
  CHECK(beams.beam_status(1) == LightBeamStatus::Missing);
  CHECK(std::isnan(beams.time(1)));
  CHECK(std::isnan(beams.state(1, 0)));
  CHECK(std::isnan(beams.sky_direction(1, 0)));
  CHECK(std::isnan(beams.sky_jacobian(1, 0, 0)));
  CHECK(std::isnan(beams.angular_determinant(1)));
  const std::vector<BeamSample> valid{samples[0], samples[2]};
  TraceSession fresh(flat, scene, 0, settings, options);
  const auto expected = fresh.trace_beams(valid);
  const auto again = session.trace_beams(valid);
  const auto ordinary = session.trace_rays(valid);
  for (size_t i = 0; i < 2; ++i) {
    const size_t row = 2 * i;
    CHECK(rays.rays[row].ray_status == RayStatus::Escaped);
    CHECK(rays.rays[row].crossed);
    CHECK(ordinary.rays[i].crossing_state == rays.rays[row].crossing_state);
    CHECK(beams.beam_status(row) == LightBeamStatus::Valid);
    CHECK(again.time(i) == expected.time(i));
    CHECK(beams.time(row) == expected.time(i));
    CHECK(again.angular_determinant(i) == expected.angular_determinant(i));
    CHECK(beams.angular_determinant(row) == expected.angular_determinant(i));
  }
  CHECK(std::isnan(beams.time(1)));
  settings.num_output_steps = 3;
  RayResults results("results", 9);
  RayStatuses statuses("statuses", 9);
  RayTraces history("history", 9, 3);
  trace_frame(results, statuses, history, make_not_null(&flat),
              make_not_null(&scene), 0, 0, 1, settings);
  CHECK(statuses(4) == RayStatus::Failed);
  for (size_t k = 0; k < num_vars; ++k) {
    CHECK(std::isnan(results(4, k)));
    for (size_t j = 0; j < 3; ++j) {
      CHECK(std::isnan(history(4, j, k)));
    }
  }
  CHECK(statuses(3) == RayStatus::TimeLimitReached);
  CHECK(statuses(5) == RayStatus::TimeLimitReached);
}
}  // namespace
}  // namespace ray_tracing
