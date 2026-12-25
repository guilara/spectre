// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "FailureBackground.hpp"
#include "ParallelAlgorithms/RayTracer/KerrSolver.hpp"
#include "ParallelAlgorithms/RayTracer/OdeControl.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"

namespace ray_tracing {
namespace {
using namespace RayTracer_detail;
using Flat = WrappedGr<gr::Solutions::Minkowski<3>>;
using Hole = WrappedGr<gr::Solutions::KerrSchild>;

void check_norm() {
  const RayErrorChecker checker{1., .5, 2., .25, .75, 100.};
  BeamVars y{}, rate{}, err{};
  int algebra = 0;
  const auto error = [&]() {
    auto e = err;
    return checker.error(algebra, y, rate, e, -2.);
  };
  CHECK(error() == 0.);
  for (size_t i = 0; i < 7; ++i) {
    const double floor = i < 3 ? 2. : 1.;
    err[i] = floor;
    CHECK(error() == 1.);
    err[i] = std::nextafter(floor, 3.);
    CHECK(error() > 1.);
    err[i] = 0.;
    err[i + 7] = 3.;
    err[i + 14] = 4.;
    const double row_floor = std::sqrt(2.) * .25 * (i < 3 ? .02 : 1.);
    CHECK(error() == approx(5. / row_floor));
    y[i + 7] = 4.;
    rate[i + 14] = 2.;
    CHECK(error() == approx(5. / (row_floor + 6.)));
    err.fill(0.);
    y.fill(0.);
    rate.fill(0.);
  }
  err[20] = std::numeric_limits<double>::infinity();
  CHECK_THROWS_AS(error(), std::runtime_error);
  err.fill(0.);
  rate[0] = std::numeric_limits<double>::max();
  CHECK_THROWS_AS(error(), std::runtime_error);
}

void check_solver() {
  CHECK(kerr_beam_method_available(KerrBeamMethod::Internal));
  CHECK_FALSE(kerr_beam_method_available(static_cast<KerrBeamMethod>(99)));
#ifdef SPECTRE_AUTODIFF
  CHECK(kerr_beam_method_available(KerrBeamMethod::DirectionalAD));
#else
  CHECK_FALSE(kerr_beam_method_available(KerrBeamMethod::DirectionalAD));
#endif
  Flat flat{};
  TraceOptions op{};
  op.solver.backend = RayBackend::CompactKerr;
  op.solver.physical = PhysicalErrorControl{};
  CHECK_THROWS_AS(resolve_solver(flat, op, false), std::invalid_argument);
  op.solver.physical->length = 30.;
  CHECK(resolve_solver(flat, op, false).length == 30.);
  const Hole moving{gr::Solutions::KerrSchild{1., {}, {}, {{.1, 0., 0.}}}};
  CHECK_THROWS_AS(resolve_solver(moving, op, false), std::invalid_argument);
  CHECK_THROWS_AS(resolve_solver(test::FailureBackground{}, op, false),
                  std::invalid_argument);
  op.solver.physical->length.reset();
  const Hole hole{
      gr::Solutions::KerrSchild{2., {{.1, .3, .2}}, {{1., 2., 3.}}}};
  const auto solver = resolve_solver(hole, op, false);
  CHECK(solver.length == 2.);
  const KerrEquation rhs{solver.hole.value(), 100.};
  Vars y{{12., 3., 7., .2, .3, .4, 0.}}, dy{};
  rhs(y, dy, 0.);
  std::vector<size_t> hints{};
  const auto expected = geodesic_rhs(hole, y, 0., make_not_null(&hints));
  REQUIRE(expected.has_value());
  for (size_t i = 0; i < 7; ++i) {
    CHECK(dy[i] == approx(expected.value()[i]));
  }
  CHECK_THROWS_AS(rhs(Vars{{1., 2., 3.}}, dy, 0.), BackgroundUnavailable);
  BeamVars beam{}, db{};
  std::copy(y.begin(), y.end(), beam.begin());
#ifdef SPECTRE_AUTODIFF
  rhs(beam, db, 0.);
  CHECK(db[6] == approx(dy[6]));
  beam[10] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(rhs(beam, db, 0.), BeamSideUnavailable);
  CHECK(resolve_solver(hole, op, true).angular_rel == op.rel_tol);
#else
  CHECK_THROWS_AS(rhs(beam, db, 0.), std::invalid_argument);
  CHECK_THROWS_AS(resolve_solver(hole, op, true), std::invalid_argument);
#endif
  op.solver.beam_method = KerrBeamMethod::Internal;
  CHECK_THROWS_AS(resolve_solver(moving, op, true), std::invalid_argument);
  CHECK_THROWS_AS(resolve_solver(test::FailureBackground{}, op, true),
                  std::invalid_argument);
  const KerrEquation internal{solver.hole.value(), 100., op.solver.beam_method};
  beam[10] = 1.;
  beam[18] = 1.;
  internal(beam, db, 0.);
  CHECK(db[6] == approx(dy[6]));
  CHECK(db[7] != 0.);
  CHECK(db[15] != 0.);
  beam[10] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(internal(beam, db, 0.), BeamSideUnavailable);
  CHECK(resolve_solver(hole, op, true).angular_rel == op.rel_tol);
  op.solver.backend = RayBackend::Legacy;
  CHECK_THROWS_AS(resolve_solver(hole, op, true), std::invalid_argument);
  op.solver.beam_method = KerrBeamMethod::DirectionalAD;
  op.solver.backend = RayBackend::Legacy;
  op.solver.physical->angular_tolerances = {{0., 1.}};
  CHECK_THROWS_AS(resolve_solver(hole, op, true), std::invalid_argument);
  CHECK(resolve_solver(hole, op, false).angular_abs == 0.);
  op.solver.backend = RayBackend::CompactKerr;
  op.solver.physical->length = 30.;
  IntegrationHistory history{};
  CrossingSearch search{100., .001, 8};
  search.history = &history;
  for (const double duration : {-.001, 0., .001}) {
    Vars ray{{10., 0., 0., 1., 0., 0., 0.}};
    history.sample_times = {duration / 2.};
    CHECK(integrate_ray(make_not_null(&ray), 0., duration, flat, op,
                        std::nullopt, 0,
                        std::optional{make_not_null(&search)}) ==
          RayStatus::TimeLimitReached);
    CHECK(ray[0] == approx(10. + duration));
    if (duration == 0.) {
      CHECK(history.trial_steps.empty());
    } else {
      REQUIRE(history.trial_steps.size() == 1);
      CHECK(history.trial_steps.front() == duration);
      REQUIRE(history.samples.size() == 1);
      CHECK(history.samples[0][0] == approx(10. + duration / 2.));
    }
  }
}

void check_restart() {
  test::FailureBackground bg{};
  Camera camera{{{0., 0., 0.}},
                {{10., 0., 0.}},
                {{0., 0., 1.}},
                PerspectiveProjection{{{60., 60.}}},
                {{3, 3}},
                true,
                0.,
                0.,
                1,
                100.};
  TraceOptions op{};
  op.solver.physical = PhysicalErrorControl{30., {{1.e-8, 2.e-8}}};
  const LightBeamOptions settings{.target_radius = 20., .length_scale = 100.};
  TraceSession session(bg, camera, 0, op, settings);
  const std::vector<BeamSample> samples{{4, {}, 10}};
  const auto reference = session.trace_rays(samples);
  for (auto fault :
       {test::Fault::EarlySide, test::Fault::StageSide, test::Fault::Side}) {
    *bg.fault = fault;
    const auto result = session.trace_beams(samples);
    CHECK(result.beam_status(0) == LightBeamStatus::Unavailable);
    CHECK(result.time(0) == reference.rays[0].crossing_time);
    for (size_t i = 0; i < 7; ++i) {
      CHECK(result.state(0, i) == reference.rays[0].crossing_state[i]);
    }
    CHECK(std::isnan(result.angular_determinant(0)));
  }
  *bg.fault = test::Fault::Integration;
  CHECK(session.trace_beams(samples).ray_status(0) == RayStatus::Failed);
  *bg.fault = test::Fault::None;
  CHECK(session.trace_beams(samples).angular_determinant(0) == approx(1.));
}
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.KerrSolver",
                  "[Unit][ParallelAlgorithms]") {
  check_norm();
  check_solver();
  check_restart();
}
}  // namespace ray_tracing
