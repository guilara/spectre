// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/CameraSequence.hpp"
#include "ParallelAlgorithms/RayTracer/TransportDetail.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing {
namespace {
using Flat = WrappedGr<gr::Solutions::Minkowski<3>>;
struct Dynamic : Flat {
  bool gauge = false;
  int fault = 0;
  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3>& x, double t,
      std::optional<gsl::not_null<std::vector<size_t>*>> order) const override {
    if (fault == 1 && t > .4) {
      return std::nullopt;
    }
    auto f = Flat::variables(x, t, order);
    if (fault == 2) {
      get(get<gr::Tags::Lapse<double>>(*f)) = 0.;
    }
    if (gauge) {
      get(get<gr::Tags::Lapse<double>>(*f)) = 1. + .05 * t;
      get<gr::Tags::Shift<double, 3>>(*f).get(0) = 2. + .02 * t;
    } else {
      const double a = 1. + .1 * t;
      for (size_t i = 0; i < 3; ++i) {
        get<gr::Tags::InverseSpatialMetric<double, 3>>(*f).get(i, i) =
            1. / (a * a);
        get<gr::Tags::ExtrinsicCurvature<double, 3>>(*f).get(i, i) = -.1 * a;
      }
    }
    return f;
  }
};
ObserverState expanding(double t, double roll) {
  const double a = 1. + .1 * t, w = std::hypot(1., .5 / a), c = std::cos(roll),
               s = std::sin(roll);
  const double d = 20. * (std::asinh(.5) - std::asinh(.5 / a));
  ObserverState state{t,
                      {.3 * d, -.4 * d, 0.},
                      {w, .3 / (a * a), -.4 / (a * a), 0.},
                      {.5 / a, .6 * w / a, -.8 * w / a, 0.},
                      {0., 0., 0., 1. / a},
                      {0., -.8 / a, -.6 / a, 0.}};
  for (size_t i = 0; i < 4; ++i) {
    const double f = state.forward[i], r = state.right[i];
    state.forward[i] = c * f + s * r;
    state.right[i] = c * r - s * f;
  }
  return state;
}
using Tetrad = std::array<std::array<double, 4>, 4>;
Tetrad rows(const ObserverState& e) {
  return {e.four_velocity, e.forward, e.up, e.right};
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Transport",
                  "[Unit][ParallelAlgorithms]") {
  Dynamic bg{};
  auto ptr = make_not_null(&bg);
  std::vector<double> times{-2., -.13, 0., .21, 1.5, 3.};
  const auto initial = expanding(0., 0.);
  for (int fault : {1, 2}) {
    bg.fault = fault;
    const auto fail = transport_observer(ptr, initial, times);
    CHECK(fail.orbit.status == (fault == 1 ? TimelikeStatus::Unavailable
                                           : TimelikeStatus::InvalidMetric));
    CHECK(fail.frames.empty());
    CHECK_THROWS_AS(fail.observers(), std::runtime_error);
  }
  bg.fault = 0;
  TimelikeOptions limited{};
  limited.max_trials = 1;
  CHECK(transport_observer(ptr, initial, times, 0., limited).orbit.status ==
        TimelikeStatus::WorkLimit);
  for (double angle : {0., .43}) {
    const auto result =
        transport_observer(ptr, expanding(0., angle), times, 0., {}, true);
    REQUIRE(result.orbit.status == TimelikeStatus::Success);
    REQUIRE(result.frames.size() == times.size());
    const CameraSequence seq{result.observers(),
                             PerspectiveProjection{{60., 40.}},
                             {3, 1},
                             true,
                             1.};
    double error = 0., rhs_error = 0., end_error = 0., max_ratio = 0.;
    for (size_t n = 0; n < times.size(); ++n) {
      const double t = times[n], a = 1. + .1 * t;
      const auto& frame = result.frames[n];
      auto camera = seq.resolve(n);
      camera.initialize(n, bg);
      CHECK(camera.observer_state().epoch == t);
      const auto ref = rows(expanding(t, angle));
      const auto actual = rows(frame.raw);
      double local = 0.;
      for (size_t k = 0; k < 4; ++k) {
        for (size_t i = 0; i < 4; ++i) {
          local = std::max(local, std::abs(ref[k][i] - actual[k][i]));
        }
      }
      error = std::max(error, local);
      if (n + 1 == times.size()) {
        end_error = local;
      }
      max_ratio = std::max(max_ratio, frame.gram_ratio);
      // Gamma^0_ij = a da delta_ij, Gamma^i_0j = da/a delta^i_j.
      for (size_t j = 0; j < 3; ++j) {
        const auto& e = actual[j + 1];
        double dt = 0.;
        for (size_t i = 0; i < 3; ++i) {
          const double q = actual[0][i + 1] / actual[0][0];
          dt -= a * .1 * q * e[i + 1];
          const double de =
              frame.rates[4 * j + 1 + i] / (a * a) - .2 * e[i + 1] / a;
          rhs_error = std::max(rhs_error,
                               std::abs(de + .1 / a * (e[i + 1] + q * e[0])));
        }
        rhs_error = std::max(rhs_error, std::abs(dt - frame.rates[4 * j]));
      }
    }
    CAPTURE(angle, error, end_error, rhs_error, max_ratio,
            result.orbit.accepted, result.orbit.rejected,
            result.orbit.evaluations);
    CHECK(error < 2.e-9);
    CHECK(rhs_error < 2.e-11);
  }
  bg.gauge = true;
  const ObserverState gauge{0.,
                            {0., 0., 0.},
                            {1.25, -1.75, 0., 0.},
                            {.75, -.25, 0., 0.},
                            {0., 0., 0., 1.},
                            {0., 0., -1., 0.}};
  const auto moving = transport_observer(ptr, gauge, times);
  REQUIRE(moving.observers().size() == times.size());
  for (const auto& f : moving.frames) {
    const double t = f.raw.epoch, lapse = 1. + .05 * t, beta = 2. + .02 * t;
    CHECK(f.raw.position[0] ==
          approx(.6 * (t + .025 * t * t) - 2. * t - .01 * t * t));
    CHECK(f.raw.forward[0] == approx(.75 / lapse));
    CHECK(f.raw.forward[1] == approx(1.25 - beta * .75 / lapse));
    CHECK(f.raw.four_velocity[1] == approx(.75 - beta * 1.25 / lapse));
    CHECK(f.rates == std::array<double, 12>{});
  }
  Flat flat{};
  const auto fields = flat.variables(tnsr::I<double, 3>{0.}, 0.).value();
  const ObserverState rest{0.,
                           {0., 0., 0.},
                           {1., 0., 0., 0.},
                           {0., 1., 0., 0.},
                           {0., 0., 0., 1.},
                           {0., 0., -1., 0.}};
  auto noisy = rest;
  noisy.four_velocity[0] += 1.e-10;
  noisy.forward[0] = 2.e-10;
  noisy.up[1] = 4.e-10;
  const auto fixed = Transport_detail::assess(noisy, fields, true);
  REQUIRE(fixed.event.has_value());
  CHECK_FALSE(fixed.raw_valid);
  CHECK(fixed.velocity_change > 0.);
  CHECK(fixed.axis_change > 0.);
  CHECK(fixed.energy_scale < 1.);
  // A small dimensionless violation can require an excessive coordinate
  // correction in a boosted chart. The correction cap is independent.
  const double speed = std::sqrt(50. * 50. - 1.);
  auto boosted = rest;
  boosted.four_velocity = {50., speed, 0., 0.};
  boosted.forward = {speed, 50., 0., 0.};
  boosted.up[0] = 1.e-10;
  const auto large = Transport_detail::assess(boosted, fields, true);
  CHECK(large.orthogonality < 1.e-8);
  CHECK(large.axis_change > 1.e-7);
  CHECK_FALSE(large.event.has_value());
  CHECK(std::abs(fixed.event->forward[3] + 2.e-10) < 1.e-15);
  CHECK(std::abs(fixed.event->up[1] - 2.e-10) < 1.e-15);
  CHECK(transport_observer(make_not_null(&flat), noisy, {0.}, 0., {}, true)
            .orbit.status == TimelikeStatus::InvalidInitial);
  for (size_t i = 0; i < 6; ++i) {
    auto bad = rest;
    if (i == 0) {
      bad.right[2] = 1.;
    }
    if (i == 1) {
      bad.up = bad.forward;
    }
    if (i == 2) {
      bad.forward[1] += 1.e-6;
    }
    if (i == 3) {
      bad.four_velocity[0] = -1.;
    }
    if (i == 4) {
      bad.forward[1] = std::numeric_limits<double>::quiet_NaN();
    }
    if (i == 5) {
      bad.four_velocity[1] = 1.;
    }
    CHECK_FALSE(Transport_detail::assess(bad, fields, true).event.has_value());
  }
}
}  // namespace
}  // namespace ray_tracing
