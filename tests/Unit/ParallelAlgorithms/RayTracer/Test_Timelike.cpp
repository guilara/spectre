// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/Timelike.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicAcceleration.hpp"

namespace ray_tracing {
namespace {
using Flat = WrappedGr<gr::Solutions::Minkowski<3>>;
using Kerr = WrappedGr<gr::Solutions::KerrSchild>;

struct Expanding : Flat {
  std::array<double, 2> window{};
  int fault = 0;
  void initialize(std::array<double, 2> bounds) override { window = bounds; }
  std::array<double, 2> time_bounds() const override {
    return fault == 4 ? std::array<double, 2>{0., 1.} : window;
  }
  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3>& x, double t,
      std::optional<gsl::not_null<std::vector<size_t>*>> order) const override {
    if (t < window[0] || t > window[1]) {
      throw std::logic_error("out of range");
    }
    if (fault == 1 && t > .5) {
      return std::nullopt;
    }
    if (fault == 5) {
      throw std::runtime_error("provider failure");
    }
    auto f = Flat::variables(x, t, order);
    if (fault == 6) {
      get<gr::Tags::Shift<double, 3>>(*f).get(0) = 2.;
      return f;
    }
    const double a = 1. + .1 * t;
    for (size_t i = 0; i < 3; ++i) {
      get<gr::Tags::InverseSpatialMetric<double, 3>>(*f).get(i, i) =
          1. / (a * a);
      get<gr::Tags::ExtrinsicCurvature<double, 3>>(*f).get(i, i) = -.1 * a;
    }
    if (fault == 2) {
      get(get<gr::Tags::Lapse<double>>(*f)) = 0.;
    }
    if (fault == 3) {
      get<gr::Tags::InverseSpatialMetric<double, 3>>(*f).get(2, 2) = -1.;
    }
    return f;
  }
};

double acceleration_error(const Kerr& bg, const TimelikeSample& s) {
  using Connection = gr::Tags::SpacetimeChristoffelSecondKind<double, 3>;
  using D = tmpl::size_t<3>;
  using F = Frame::Inertial;
  using A = gr::Tags::Lapse<double>;
  using B = gr::Tags::Shift<double, 3>;
  using H = gr::Tags::InverseSpatialMetric<double, 3>;
  const tnsr::I<double, 3> x{s.position};
  const auto fields = bg.variables(x, s.epoch).value();
  const auto connection =
      bg.wrapped_solution().variables(x, s.epoch, tmpl::list<Connection>{});
  const tnsr::I<double, 3> q{{{s.rates[0], s.rates[1], s.rates[2]}}};
  const auto ref = gr::geodesic_acceleration(q, get<Connection>(connection));
  double error = 0.;
  for (size_t i = 0; i < 3; ++i) {
    double dq = 0.;
    for (size_t j = 0; j < 3; ++j) {
      const double a = get(get<A>(fields));
      const double h = get<H>(fields).get(i, j);
      dq += a * h * s.rates[3 + j] -
            q.get(j) * get<::Tags::deriv<B, D, F>>(fields).get(j, i);
      for (size_t k = 0; k < 3; ++k) {
        dq += q.get(k) * s.momentum[j] *
              (h * get<::Tags::deriv<A, D, F>>(fields).get(k) +
               a * get<::Tags::deriv<H, D, F>>(fields).get(k, i, j));
      }
    }
    error = std::max(error, std::abs(dq - ref.get(i)));
  }
  return error;
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Timelike",
                  "[Unit][ParallelAlgorithms]") {
  using Status = TimelikeStatus;
  Flat flat{};
  const TimelikeInitial rest{2., {1., 0., 0.}, {1., 0., 0., 0.}, 3.};
  auto ptr = make_not_null(&flat);
  const auto still = integrate_timelike(ptr, rest, {1., 2., 4.});
  REQUIRE(still.status == Status::Success);
  CHECK(still.branches == 2);
  CHECK(still.samples.front().position == rest.position);
  CHECK(still.samples.back().proper_time == approx(5.));
  CHECK(still.samples.front().four_velocity == rest.four_velocity);
  TimelikeOptions limited{};
  limited.max_trials = 1;
  const auto fail = integrate_timelike(ptr, rest, {1., 4.}, limited);
  CHECK(fail.status == Status::WorkLimit);
  CHECK(fail.samples.empty());
  CHECK(fail.accepted == 1);
  limited.initial_step = 1.e-30;
  CHECK(integrate_timelike(ptr, rest, {3.}, limited).status ==
        Status::StepUnderflow);
  auto late = rest;
  late.epoch = 1.e15;
  const auto clock = integrate_timelike(ptr, late, {late.epoch + 1.});
  REQUIRE(clock.status == Status::Success);
  CHECK(clock.samples.front().proper_time == approx(4.));
  auto huge = rest;
  huge.proper_time = 1.e30;
  CHECK(integrate_timelike(ptr, huge, {3.}).status == Status::SolverFailure);

  Expanding bg{};
  const TimelikeInitial start{0., {0., 0., 0.}, {std::sqrt(1.25), .3, -.4, 0.}};
  const std::vector<double> times{-2., -.13, 0., .21, 1.5, 3.};
  const auto run = [&]() {
    return integrate_timelike(make_not_null(&bg), start, times);
  };
  for (auto [fault, status] :
       std::vector<std::pair<int, Status>>{{1, Status::Unavailable},
                                           {2, Status::InvalidMetric},
                                           {3, Status::InvalidMetric},
                                           {4, Status::Unavailable},
                                           {5, Status::SolverFailure}}) {
    bg.fault = fault;
    const auto failed = run();
    CHECK(failed.status == status);
    CHECK_FALSE(failed.message.empty());
    CHECK(failed.samples.empty());
    if (fault == 1) {
      CHECK(failed.diagnostic_epoch > .5);
    }
  }
  bg.fault = 0;
  const auto result = run();
  REQUIRE(result.status == Status::Success);
  CHECK(bg.window == std::array<double, 2>{-2., 3.});
  double max_acc = 0., max_x = 0., max_tau = 0., max_l = 0., max_w = 0.,
         max_c = 0., max_n = 0.;
  for (const auto& s : result.samples) {
    const double a = 1. + .1 * s.epoch;
    const double w = std::hypot(a, .5) / a;
    const double integral = 20. * (std::asinh(.5) - std::asinh(.5 / a));
    const double tau = 10. * (std::hypot(a, .5) - std::sqrt(1.25));
    const double end_x = std::abs(s.position[1] + .4 * integral);
    const double end_tau = std::abs(s.proper_time - tau);
    CAPTURE(s.epoch, end_x, end_tau, s.constraint, s.normalization);
    max_tau = std::max(max_tau, std::abs(s.proper_time - tau));
    max_w = std::max(max_w, std::abs(s.lorentz_factor - w));
    max_c = std::max(max_c, std::abs(s.constraint));
    max_n = std::max(max_n, std::abs(s.normalization));
    max_l = std::max(max_l, std::abs(s.rates[6] + .025 / (a * a * a * w * w)));
    CHECK(s.rates[6] < 0.);
    tnsr::Abb<double, 3> connection{0.};
    for (size_t i = 0; i < 3; ++i) {
      connection.get(0, i + 1, i + 1) = a * .1;
      connection.get(i + 1, 0, i + 1) = .1 / a;
    }
    const tnsr::I<double, 3> q{{{s.rates[0], s.rates[1], s.rates[2]}}};
    const auto ref = gr::geodesic_acceleration(q, connection);
    for (size_t i = 0; i < 3; ++i) {
      max_x = std::max(max_x, std::abs(s.position[i] -
                                       integral * start.four_velocity[i + 1]));
      CHECK(std::abs(s.momentum[i] - start.four_velocity[i + 1] / w) < 2.e-10);
      max_acc = std::max(max_acc, std::abs(s.rates[i + 3] / (a * a) -
                                           .2 * q.get(i) / a - ref.get(i)));
    }
  }
  CAPTURE(max_acc, max_x, max_tau, max_l, max_w, max_c, max_n, result.accepted,
          result.rejected, result.evaluations, result.min_step,
          result.max_step);
  CHECK(max_acc < 2.e-12);
  CHECK(std::max({max_x, max_tau, max_l, max_w, max_c, max_n}) < 2.e-9);
  bg.fault = 6;
  const auto shifted = integrate_timelike(
      make_not_null(&bg), {0., {0., 0., 0.}, {1., -2., 0., 0.}}, {0., .5});
  REQUIRE(shifted.status == Status::Success);
  CHECK(shifted.samples.back().position[0] == approx(-1.));
  CHECK(shifted.samples.front().momentum[0] == 0.);

  Kerr hole{gr::Solutions::KerrSchild{1., {0., 0., .5}, {0., 0., 0.}}};
  const double rho = std::hypot(7., .5);
  const double speed = rho / (std::pow(7., 1.5) + .5);
  const double ut =
      1. / std::sqrt(1. - speed * speed -
                     2. / 7. * std::pow(1. - .5 * speed / rho, 2));
  const TimelikeInitial circular{0., {rho, 0., 0.}, {ut, 0., ut * speed, 0.}};
  const auto circle =
      integrate_timelike(make_not_null(&hole), circular, {0., .33, 6.});
  REQUIRE(circle.status == Status::Success);
  CHECK(std::abs(circle.samples.back().position[0] -
                 rho * std::cos(6. * speed / rho)) < 1.e-8);
  auto inclined = circular;
  inclined.four_velocity = {1. / std::sqrt(1. - .09 - 2. / 7.), 0., 0.,
                            .3 / std::sqrt(1. - .09 - 2. / 7.)};
  const auto generic =
      integrate_timelike(make_not_null(&hole), inclined, {0., .28, 4.});
  REQUIRE(generic.status == Status::Success);
  CHECK(generic.samples.back().position[2] > 0.);
  CHECK(generic.samples.back().position[0] < rho);
  double worst = 0.;
  for (const auto* orbit : {&circle, &generic}) {
    for (const auto& s : orbit->samples) {
      worst = std::max(worst, acceleration_error(hole, s));
    }
  }
  CAPTURE(worst);
  CHECK(worst < 2.e-12);
  Kerr schwarz{gr::Solutions::KerrSchild{1., {0., 0., 0.}, {0., 0., 0.}}};
  const auto plunge =
      integrate_timelike(make_not_null(&schwarz),
                         {0., {2., 0., 0.}, {1.5, -1., 0., 0.}}, {0., .4});
  REQUIRE(plunge.status == Status::Success);
  CHECK(plunge.samples.back().position[0] < 1.75);
  CHECK(std::abs(plunge.samples.back().normalization) < 1.e-9);
}
}  // namespace
}  // namespace ray_tracing
