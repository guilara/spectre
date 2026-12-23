// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "Framework/TestingFramework.hpp"

#include "DataStructures/BoostMultiArray.hpp"

#include <boost/numeric/odeint.hpp>
#include <cmath>
#include <limits>

#include "../../../../../support/BeamVariation/BlockError.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.BlockError",
                  "[Unit][ParallelAlgorithms]") {
  using namespace beam_error;
  State x{}, f{}, e{};
  Groups spec{};
  for (size_t k = 0; k < 6; ++k) {
    spec[k] = {static_cast<double>(k + 1), .5};
  }
  Settings s(spec);
  CHECK(s.a[6] == 3.);
  CHECK(s.a[17] == 5.);
  CHECK(s.r[20] == .5);
  const Settings split(Pair{.25, .5}, Pair{.75, 1.});
  CHECK(split.a[6] == .25);
  CHECK(split.a[7] == .75);
  CHECK(split.r[20] == 1.);
  std::array<size_t, 6> count{};
  for (size_t i = 0; i < 21; ++i) {
    ++count[group(i)];
    for (double dt : {-.5, .5}) {
      x[i] = -1;
      f[i] = 2;
      for (double ratio : {0., .999, 1., 1.001}) {
        e.fill(0.);
        e[i] = ratio * (s.a[i] + 1);
        CHECK(normalize(s, x, f, e, dt) == approx(ratio));
      }
    }
  }
  const std::array<size_t, 6> expected{3, 3, 1, 6, 6, 2};
  CHECK(count == expected);
  Settings u(Pair{.01, 0.});
  Settings v(Pair{.01, 0.}, Pair{.01, 0.});
  CHECK(u.a == v.a);
  CHECK(u.a[20] == .01);
  CHECK(u.r[0] == 0.);
  e.fill(0.);
  e[7] = e[14] = .01;
  CHECK(normalize(u, x, f, e, -1) == 1.);
  Record a{};
  a.add(e, -1);
  CHECK(a.counts[1] == 1.);
  CHECK(a.winners[7] == 1.);
  e[8] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_WITH(normalize(u, x, f, e, -1), "Invalid estimate");
  e.fill(0.);
  x[0] = std::numeric_limits<double>::infinity();
  CHECK_THROWS_WITH(normalize(u, x, f, e, -1), "Invalid estimate");
  CHECK_THROWS_WITH(Settings(Pair{0., 1.}), "Invalid beam tolerances");
  CHECK_THROWS_WITH(Settings(Pair{1., -1.}), "Invalid beam tolerances");
  x[0] = 0.;
  CHECK_THROWS_WITH(normalize(u, x, f, e, 0.), "Invalid step");
}

namespace {
struct Checker {
  template <class Algebra>
  double error(Algebra&, const beam_error::State& state,
               const beam_error::State& rate, beam_error::State& estimate,
               double dt) const {
    return beam_error::normalize(settings, state, rate, estimate, dt);
  }
  beam_error::Settings settings;
};
}  // namespace

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.BlockStep",
                  "[Unit][ParallelAlgorithms]") {
  namespace oi = boost::numeric::odeint;
  using namespace beam_error;
  const Settings settings(Pair{1.e-10, 1.e-10}, Pair{1.e-8, 1.e-8});
  using Step = oi::runge_kutta_dopri5<State>;
  // At x=0 the initial slope alone contributes to the relative scale.
  // Here the denominator is .5 + .5 * .25 * 4 = 1 in every slot.
  oi::array_algebra algebra{};
  oi::default_error_checker<double, oi::array_algebra, oi::default_operations>
      standard(.5, .5);
  const Settings equal_blocks(Pair{.5, .5}, Pair{.5, .5});
  for (const double h : {-.25, .25}) {
    for (size_t i = 0; i < 21; ++i) {
      State initial{}, derivative{};
      derivative[i] = -4.;
      for (const double value :
           {std::nextafter(1., 0.), 1., std::nextafter(1., 2.)}) {
        State raw{};
        raw[i] = -value;
        State other = raw;
        CHECK(standard.error(algebra, initial, derivative, raw, h) == value);
        CHECK(normalize(equal_blocks, initial, derivative, other, h) == value);
        CHECK(raw == other);
      }
    }
  }
  const oi::default_step_adjuster<double, double> adjust{};
  CHECK(adjust.increase_step(-1., .5, 5) == -1.);
  CHECK(adjust.increase_step(-1., 0., 5) == approx(-4.5));
  CHECK(adjust.decrease_step(-1., 8., 4) == approx(-.45));
  CHECK(adjust.decrease_step(-1., 1000., 4) == approx(-.2));
  using Control = oi::controlled_runge_kutta<Step, Checker>;
  oi::dense_output_runge_kutta<Control> step{Control(Checker{settings})};
  State start{};
  start[0] = 1.;
  start[7] = 0.01;
  start[14] = -0.02;
  step.initialize(start, 0., -1.);
  size_t calls = 0;
  const auto rhs = [&calls](const State& y, State& rate, double) {
    ++calls;
    rate = y;
  };
  step.do_step(rhs);
  CHECK(calls > 7);
  CHECK((calls - 1) % 6 == 0);
  const auto before = calls;
  step.do_step(rhs);
  CHECK((calls - before) % 6 == 0);
  const double end = step.current_time() + .2 * step.current_time_step();
  const auto state = step.current_state();
  step.initialize(state, step.current_time(), end - step.current_time());
  step.do_step(rhs);
  CHECK(step.current_time() == end);
  CHECK(step.current_state()[0] == approx(std::exp(end)).epsilon(1.e-9));
  CHECK(step.current_state()[7] * 100. == approx(step.current_state()[0]));
  CHECK(step.current_state()[14] == approx(-2. * step.current_state()[7]));
  State x{}, f{}, e{};
  e[7] = 1.e-8;
  CHECK(normalize(settings, x, f, e, -.125) == 1.);
  e.fill(0.);
  e[14] = 1.e-8;
  CHECK(normalize(settings, x, f, e, .125) == 1.);
  f[3] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_WITH(normalize(settings, x, f, e, .1), "Invalid estimate");
}
