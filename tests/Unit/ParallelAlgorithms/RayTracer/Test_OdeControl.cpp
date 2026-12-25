// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include "DataStructures/BoostMultiArray.hpp"

#include <array>
#include <boost/numeric/odeint.hpp>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/OdeControl.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
namespace ode = boost::numeric::odeint;
using DefaultChecker = ode::default_error_checker<double, ode::array_algebra,
                                                  ode::default_operations>;
constexpr double largest = std::numeric_limits<double>::max();
constexpr double nan_value = std::numeric_limits<double>::quiet_NaN();
constexpr double infinity = std::numeric_limits<double>::infinity();

template <typename State>
void check_normalization() {
  ode::array_algebra algebra{};
  State state{}, rate{}, difference{};
  const RayErrorChecker checked{.125, .25};
  const DefaultChecker original(.125, .25);
  for (const double h : {-2., 2.}) {
    for (size_t i = 0; i < state.size(); ++i) {
      state.at(i) = -static_cast<double>(i);
      rate.at(i) = -static_cast<double>(i + 1);
    }
    for (size_t i = 0; i < state.size(); ++i) {
      difference.fill(-.0625);
      difference.at(i) = -32.;
      State expected = difference;
      const double maximum = original.error(algebra, state, rate, expected, h);
      const double scale = .125 + .25 * (i + 2. * (i + 1));
      CHECK(maximum == 32. / scale);
      CHECK(checked.error(algebra, state, rate, difference, h) == maximum);
      CHECK(difference == expected);
    }
  }
  const RayErrorChecker unit{1., 1.};
  state.fill(0.);
  rate.fill(0.);
  difference.fill(0.);
  CHECK(unit.error(algebra, state, rate, difference, 1.) == 0.);
  for (const double threshold : {.5, 1.}) {
    for (const double e : {std::nextafter(threshold, 0.), threshold,
                           std::nextafter(threshold, infinity)}) {
      difference.back() = -e;
      const double result = unit.error(algebra, state, rate, difference, 1.);
      CHECK(result == e);
      CHECK((result > 1.) == (e > 1.));
      const ode::default_step_adjuster<double, double> adjuster{};
      CHECK((adjuster.increase_step(1., result, 5) > 1.) == (e < .5));
    }
  }
  for (size_t i = 0; i < state.size(); ++i) {
    state.at(i) = largest;
    rate.at(i) = largest;
    difference.fill(1.);
    CHECK_THROWS_AS(unit.error(algebra, state, rate, difference, 1.),
                    std::runtime_error);
    state.at(i) = 0.;
    CHECK_THROWS_AS(unit.error(algebra, state, rate, difference, -2.),
                    std::runtime_error);
    rate.at(i) = 0.;
    for (const double bad : {nan_value, infinity}) {
      state.at(i) = bad;
      CHECK_THROWS_AS(unit.error(algebra, state, rate, difference, 1.),
                      std::runtime_error);
      state.at(i) = 0.;
      rate.at(i) = bad;
      CHECK_THROWS_AS(unit.error(algebra, state, rate, difference, 1.),
                      std::runtime_error);
      rate.at(i) = 0.;
      difference.at(i) = bad;
      CHECK_THROWS_AS(unit.error(algebra, state, rate, difference, 1.),
                      std::runtime_error);
      difference.at(i) = 1.;
    }
    difference.at(i) = largest;
    CHECK_THROWS_AS(checked.error(algebra, state, rate, difference, 1.),
                    std::runtime_error);
  }
  for (const double scale : {-1., 0., nan_value, infinity}) {
    difference.fill(0.);
    const RayErrorChecker invalid{scale, 1.};
    CHECK_THROWS_AS(invalid.error(algebra, state, rate, difference, 1.),
                    std::runtime_error);
  }
  const double small = std::numeric_limits<double>::min();
  const RayErrorChecker tiny{small, 1.};
  difference.fill(-small);
  CHECK(tiny.error(algebra, state, rate, difference, 1.) == 1.);
  for (const double bad : {0., nan_value, infinity}) {
    CHECK_THROWS_AS(unit.error(algebra, state, rate, difference, bad),
                    std::runtime_error);
    CHECK_THROWS_AS(needs_clipping(0., bad, 1., 1.), std::runtime_error);
  }
}

// Calibrate an embedded error with zero initial value and rate. Its absolute
// floor then sets the exact threshold seen by the actual Boost controller.
void check_physical_trials() {
  using Stepper = ode::runge_kutta_dopri5<Vars>;
  const auto system = [](const Vars&, Vars& rate, const double time) {
    rate.fill(0.);
    rate[6] = time * time * time * time;
  };
  for (const double sign : {-1., 1.}) {
    Vars start{}, result{}, rate{}, next_rate{}, error{};
    Stepper{}.do_step(system, start, rate, 0., result, next_rate, sign, error);
    const double floor = std::abs(error[6]);
    REQUIRE(floor > 0.);
    for (const double absolute :
         {std::nextafter(floor, 0.), floor, 2. * floor, 4. * floor}) {
      ode::controlled_runge_kutta<Stepper, RayErrorChecker> controller{
          RayErrorChecker{absolute, 1., 1.}};
      Vars state{}, derivative{};
      double time = 0.;
      double step = sign;
      const auto outcome =
          controller.try_step(system, state, derivative, time, step);
      if (absolute < floor) {
        CHECK(outcome == ode::fail);
        CHECK(time == 0.);
        CHECK(state == start);
        CHECK(derivative == rate);
        CHECK(sign * step < 1.);
      } else {
        CHECK(outcome == ode::success);
        CHECK(time == sign);
        CHECK(state == result);
        CHECK(derivative == next_rate);
        CHECK((sign * step > 1.) == (absolute > 2. * floor));
      }
    }
  }
}

void check_time() {
  for (const double sign : {-1., 1.}) {
    const double t = sign * 0x1p53;
    CHECK(ray_end_time(t, 0.) == t);
    CHECK(ray_end_time(t, sign * 4.) == t + sign * 4.);
    CHECK_THROWS_AS(ray_end_time(t, sign * .25), std::runtime_error);
    CHECK_THROWS_AS(ray_end_time(sign * largest, sign * largest),
                    std::runtime_error);
    CHECK_THROWS_AS(ray_end_time(t, sign * infinity), std::runtime_error);
    CHECK_THROWS_AS(ray_end_time(nan_value, 0.), std::runtime_error);
    CHECK_THROWS_AS(check_progress(t, t, sign), std::runtime_error);
    CHECK_THROWS_AS(check_progress(t, t - sign * 4., sign), std::runtime_error);
    CHECK_THROWS_AS(needs_clipping(t, -sign * 2., t + sign * 4., sign),
                    std::runtime_error);
    CHECK_THROWS_AS(needs_clipping(t, sign * .25, t + sign * 4., sign),
                    std::runtime_error);
    CHECK_FALSE(needs_clipping(t, sign * 2., t + sign * 4., sign));
    CHECK(needs_clipping(t, sign * 8., t + sign * 2., sign));
    const double before = std::nextafter(sign * largest, 0.);
    CHECK(needs_clipping(before, sign * largest, sign * largest, sign));
    CHECK_FALSE(needs_clipping(before, sign * 0x1p971, sign * largest, sign));
  }
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.OdeControls",
                  "[Unit][ParallelAlgorithms]") {
  check_normalization<Vars>();
  check_normalization<BeamVars>();
  check_time();
  check_physical_trials();
  ode::array_algebra algebra{};
  Vars y{}, f{}, error{};
  {
    // Exercise the installed unchecked operation in isolation.
    const ScopedFpeState no_traps(false);
    y[0] = largest;
    f[0] = largest;
    error[0] = 1.;
    CHECK(std::isinf(1. + (y[0] + f[0])));
    CHECK(DefaultChecker(1., 1.).error(algebra, y, f, error, 1.) == 0.);
    CHECK(error[0] == 0.);
    y.fill(0.);
    f.fill(0.);
    error[3] = nan_value;
    error[6] = .25;
    CHECK(DefaultChecker(1., 1.).error(algebra, y, f, error, 1.) == .25);
    CHECK(std::isnan(error[3]));
    error.fill(0.);
    error[6] = largest;
    CHECK(std::isinf(DefaultChecker(.5, 1.).error(algebra, y, f, error, 1.)));
  }
  const double epoch = 0x1p53;
  CHECK(std::nextafter(epoch, infinity) - epoch == 2.);
  CHECK(epoch - std::nextafter(epoch, 0.) == 1.);
  for (const double sign : {-1., 1.}) {
    CHECK(epoch + sign * .25 == epoch);
    CHECK(epoch + sign * 4. != epoch);
    auto dense =
        ode::make_dense_output(1., 1., ode::runge_kutta_dopri5<Vars>{});
    dense.initialize(y, epoch, sign * .25);
    const auto interval = dense.do_step([](const Vars&, Vars& rate, double) {
      rate.fill(0.);
      rate[0] = 1.;
    });
    CHECK(interval.first == epoch);
    CHECK(interval.second == epoch);
    CHECK(dense.current_state()[0] == approx(sign * .25));
    CHECK(sign * dense.current_time_step() > .25);
  }
}
}  // namespace
}  // namespace ray_tracing::RayTracer_detail
