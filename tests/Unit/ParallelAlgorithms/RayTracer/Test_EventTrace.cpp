// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing {
namespace {
using Flat = WrappedGr<gr::Solutions::Minkowski<3>>;
struct Expansion : Flat {
  bool sides = true;
  bool flat = false;
  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3>& x, double t,
      std::optional<gsl::not_null<std::vector<size_t>*>> hints) const override {
    if (!sides && (x.get(1) != 0. || x.get(2) != 0.))
      return std::nullopt;
    auto f = Flat::variables(x, t, hints);
    if (flat)
      return f;
    const double a = 1. + .1 * t;
    for (size_t i = 0; i < 3; ++i) {
      get<gr::Tags::InverseSpatialMetric<double, 3>>(*f).get(i, i) =
          1. / (a * a);
      get<gr::Tags::ExtrinsicCurvature<double, 3>>(*f).get(i, i) = -.1 * a;
    }
    return f;
  }
};
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.EventTrace",
                  "[Unit][ParallelAlgorithms]") {
  Camera cam{{{0., 0., 0.}},
             {{1., 0., 0.}},
             {{0., 0., 1.}},
             PerspectiveProjection{{60., 60.}},
             {3, 3},
             true,
             0.,
             0.,
             1,
             9.96};
  Expansion bg{};
  bg.initialize({-9.96, 0.});
  cam.initialize(0, bg);
  TraceOptions t{};
  t.abs_tol = t.rel_tol = 1.e-11;
  t.max_redshift = .5;
  LightBeamOptions b{4.95, 7.};
  EventPolicy p{};
  const auto run = [&]() {
    return trace_event_sample(bg, cam, {1., 1.}, t, b, p);
  };
  for (auto method :
       {EventMethod::Ray, EventMethod::Tangent, EventMethod::Fan}) {
    p.method = method;
    b.target_radius = 4.95;
    t.max_redshift = .5;
    auto hit = run();
    for (const auto& m : hit.members) {
      REQUIRE(m.sky);
      CHECK(m.result.elapsed ==
            approx(10. * (1. - std::exp(-.495))).margin(2.e-8));
      CHECK(assess_source(m.result) == SourceAssessment::Crossing);
    }
    CHECK(hit.jacobian.has_value() == (method != EventMethod::Ray));
    b.target_radius = 5.1;
    auto stop = run();
    for (const auto& m : stop.members) {
      REQUIRE(m.result.event);
      CHECK(m.result.stop == PhotonStop::EnergyLimit);
      CHECK(m.result.event->state[6] == approx(.5));
      CHECK_FALSE(m.sky);
      CHECK(assess_source(m.result) == SourceAssessment::Incomplete);
    }
    CHECK_FALSE(stop.jacobian);
    b.target_radius = 52.;
    t.max_redshift = 5.;
    CHECK(run().members.front().result.stop == PhotonStop::EnergyLimit);
    p.limit_energy = false;
    CHECK(run().members.front().result.elapsed ==
          approx(10. * (1. - std::exp(-5.2))).margin(2.e-8));
    p.limit_energy = true;
  }
  p.method = EventMethod::Tangent;
  b.target_radius = 1.;
  bg.flat = true;
  bg.sides = false;
  const auto recovered = run();
  const auto& m = recovered.members.front();
  CHECK(m.attempts == 2);
  CHECK(m.probes >= 5);
  CHECK(m.sky);
  CHECK_FALSE(recovered.jacobian);
  CHECK(recovered.reason == DerivativeReason::SideFailure);
  p.restart_center = false;
  const auto single = run();
  CHECK(single.reason == DerivativeReason::SideFailure);
  CHECK(single.members.front().attempts == 1);
  CHECK(single.members.front().result.stop == PhotonStop::Failed);
  CHECK(single.members.front().result.evidence == SourceEvidence::Incomplete);
  p.restart_center = true;
  p.max_queries = m.result.queries - 1;
  auto failed = run();
  CHECK(failed.members.front().result.stop == PhotonStop::QueryLimit);
  CHECK(failed.members.front().result.queries == p.max_queries);
  CHECK(failed.members.front().attempts == 2);
  bg.sides = true;
  p.max_queries = 100000;
  auto good = run();
  REQUIRE(good.jacobian);
  p.max_queries = good.members.front().result.queries - 1;
  auto limited = run();
  CHECK(limited.reason == DerivativeReason::ReadoutFailure);
  CHECK(limited.members.front().sky);
  CHECK_FALSE(limited.jacobian);
  p.max_queries = 100000;
  p.emission = std::array{-1., 0.};
  auto endpoint = run();
  REQUIRE(endpoint.members.front().sky);
  CHECK(endpoint.reason == DerivativeReason::Boundary);
  CHECK_FALSE(endpoint.jacobian);
  p.emission = std::array{-3., -2.};
  auto missed = run();
  CHECK(assess_source(missed.members.front().result) ==
        SourceAssessment::NumericalMiss);
  p.emission = std::array{1., 2.};
  CHECK(assess_source(run().members.front().result) ==
        SourceAssessment::ModelAbsent);
  p.emission.reset();
  p.max_trials = 0;
  CHECK(run().members.front().result.stop == PhotonStop::TrialLimit);
  p.spacing = 0.;
  CHECK_THROWS_AS(run(), std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing
