// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {
SPECTRE_TEST_CASE("Unit.RayTracer.RaySources.ObserverState",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const ObserverState rest{2.,
                           {1., 2., 3.},
                           {1., 0., 0., 0.},
                           {0., 1., 0., 0.},
                           {0., 0., 0., 1.},
                           {0., 0., -1., 0.}};
  const auto make = [](const ObserverState& s) {
    return Camera::from_observer(s, PerspectiveProjection{{90., 60.}}, {3, 3},
                                 true, 1.);
  };
  auto camera = make(rest);
  CHECK(camera.has_supplied_observer());
  CHECK_THROWS_AS(camera.observer_state(), std::logic_error);
  camera.initialize(0, flat);
  CHECK(camera.observer_state().right == rest.right);
  CHECK(camera.launch_momentum(Camera::rest_frame_forward).get(0) == -1.);
  auto restored = serialize_and_deserialize(camera);
  CHECK_THROWS_AS(restored(0, flat), std::logic_error);
  restored.initialize(0, flat);
  CHECK(restored == camera);
  CHECK(restored.observer_state().epoch == 2.);
  auto scheduled =
      Camera::from_observer(rest, SphericalProjection{{360., 180.}}, {4, 3},
                            true, 1., true, 1., .5, 3);
  CHECK(scheduled.num_rays(2) == 8);
  CHECK_THROWS_AS(scheduled.initialize(1, flat), std::invalid_argument);
  scheduled.initialize(2, flat);
  CHECK(scheduled.observer_state().epoch == 2.);
  CHECK_THROWS_AS(scheduled.initialize(3, flat), std::invalid_argument);
  CHECK_THROWS_AS(scheduled.observer_state(), std::logic_error);
  CHECK_THROWS_AS(trace_frames(make_not_null(&flat), make_not_null(&scheduled),
                               0, 1, TraceOptions{}),
                  std::invalid_argument);
  const auto check = [&](ObserverState state) {
    auto supplied = make(state);
    supplied.initialize(0, flat);
    return supplied;
  };
  auto bad = rest;
  bad.epoch = -std::numeric_limits<double>::max();
  const auto overflow =
      Camera::from_observer(bad, PerspectiveProjection{{50., 70.}}, {3, 3},
                            true, std::numeric_limits<double>::max());
  CHECK_THROWS_AS(overflow.time_bounds(0), std::invalid_argument);
  CHECK_THROWS_AS(
      Camera::from_observer(rest, camera.projection(), {1, 1}, true, 0.),
      std::invalid_argument);
  bad = rest;
  bad.forward[0] = 1.;
  CHECK_THROWS_AS(check(bad), std::invalid_argument);
  bad = rest;
  bad.four_velocity[1] = 1.;
  CHECK_THROWS_AS(check(bad), std::invalid_argument);
  bad = rest;
  bad.four_velocity[0] = -1.;
  CHECK_THROWS_AS(check(bad), std::invalid_argument);
  bad = rest;
  bad.right = bad.up;
  CHECK_THROWS_AS(check(bad), std::invalid_argument);
  bad = rest;
  std::swap(bad.right, bad.up);
  CHECK_THROWS_WITH(check(bad),
                    Catch::Matchers::ContainsSubstring("handedness"));
  bad = rest;
  bad.up[2] = std::numeric_limits<double>::infinity();
  CHECK_THROWS_AS(make(bad), std::invalid_argument);
  bad = rest;
  bad.forward[1] += 32. * std::numeric_limits<double>::epsilon();
  CHECK(check(bad).observer_state().forward == bad.forward);
  bad.forward[1] += 64. * std::numeric_limits<double>::epsilon();
  CHECK_THROWS_AS(check(bad), std::invalid_argument);
  bad = rest;
  bad.four_velocity = {1.e4, std::sqrt(1.e8 - 1.), 0., 0.};
  bad.forward = {bad.four_velocity[1], 1.e4, 0., 0.};
  CHECK_THROWS_AS(check(bad), std::invalid_argument);
  // Positive roll takes right toward up, leaving the optical axis fixed.
  auto rolled = rest;
  rolled.right = rest.up;
  rolled.up = {0., 0., 1., 0.};
  const auto rotated = check(rolled);
  CHECK(rotated.launch_momentum({0., 1., 0.}) ==
        camera.launch_momentum({0., 1., 0.}));
  CHECK(rotated.launch_momentum({1., 0., 0.}).get(2) == -1.);
  CHECK(camera.launch_momentum({1., 0., 0.}).get(1) == 1.);

  // Independent Minkowski boost of the rolled triad. For the inverse
  // photon direction n the boosted spatial k is -n + (gamma -
  // gamma^2 (v.n)/(gamma+1)) v.
  using Vec = std::array<double, 3>;
  const Vec v{{.36, .48, 0.}};
  const double gamma = 1.25;
  const auto boost = [&](Vec n) {
    const double dot = v[0] * n[0] + v[1] * n[1];
    return std::array<double, 4>{
        gamma * dot, n[0] + gamma * gamma / (1. + gamma) * dot * v[0],
        n[1] + gamma * gamma / (1. + gamma) * dot * v[1], n[2]};
  };
  auto boosted = rest;
  boosted.four_velocity = {gamma, .45, .6, 0.};
  boosted.forward = boost({1., 0., 0.});
  boosted.up = boost({0., 1., 0.});
  boosted.right = boost({0., 0., 1.});
  const auto moving = check(boosted);
  CHECK_ITERABLE_APPROX(moving.velocity(), v);
  for (const Vec n : {Vec{.6, .8, 0.}, Vec{-.8, .6, 0.}, Vec{0., .6, .8}}) {
    const Vec screen{{n[2], n[0], n[1]}};
    const double dot = v[0] * n[0] + v[1] * n[1];
    const double energy = gamma * (1. - dot);
    CHECK(moving.launch_energy(screen) == approx(energy));
    const auto pi = moving.launch_momentum(screen);
    const auto leg = moving.lift(screen);
    CHECK(moving.four_velocity().get(0) - leg.get(0) == approx(energy));
    double norm = 0., measured = gamma * energy;
    for (size_t i = 0; i < 3; ++i) {
      const double k =
          -gsl::at(n, i) +
          (gamma - gamma * gamma * dot / (1. + gamma)) * gsl::at(v, i);
      CHECK(moving.four_velocity().get(i + 1) - leg.get(i + 1) == approx(k));
      CHECK(pi.get(i) == approx(k / energy));
      norm += pi.get(i) * pi.get(i);
      measured -= moving.four_velocity().get(i + 1) * k;
    }
    CHECK(norm == approx(1.));
    CHECK(measured == approx(1.));
  }
}
}  // namespace ray_tracing
