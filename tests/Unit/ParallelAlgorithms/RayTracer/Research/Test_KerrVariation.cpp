// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include "DataStructures/BoostMultiArray.hpp"

#include <algorithm>
#include <array>
#include <boost/numeric/odeint.hpp>
#include <cmath>
#include <vector>

#include "../../../../../support/BeamVariation/KerrJet.hpp"

namespace {
#include "../../../../../support/BeamVariation/Stages.inc"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.KerrVariation",
                  "[Unit][ParallelAlgorithms]") {
  const variation::Seven y{3., 1., 4., .9, -.7, .6, 0.};
  const variation::Seven w{200., 30., 40., .2, .3, .1, .3};
  const variation::Seven f{};
  const variation::Fields flat(y, 0., 0.);
  const variation::Seven expected{.2, .3, .1, 0., 0., 0., 0.};
  CHECK(flat.rate(y, w, f) == expected);
  for (double a : {0., .999}) {
    const variation::Fields k(y, a);
    variation::Seven u{};
    u[6] = 1.;
    CHECK(k.rate(y, u, f) == f);
    auto scaled = w;
    for (size_t i = 0; i < 3; i++) {
      scaled[i] /= 100.;
    }
    CHECK(k.rate(y, w, f) != k.rate(y, scaled, f));
    for (size_t i = 0; i < 3; i++) {
      scaled[i] *= 100.;
    }
    CHECK(k.rate(y, w, f) == k.rate(y, scaled, f));
    for (size_t i = 0; i < 3; i++) {
      for (size_t j = 0; j < 3; j++) {
        variation::Jet s;
        for (size_t m = 0; m < 3; m++) {
          s = s + k.G[i][m] * k.gamma[m][j];
        }
        CHECK(std::abs(s.z - double(i == j)) < 1.e-12);
        for (size_t l = 0; l < 3; l++) {
          CHECK(std::abs(s.g[l]) < 1.e-12);
          for (size_t m = 0; m < 3; m++) {
            CHECK(std::abs(s.h[l][m]) < 1.e-12);
            CHECK(k.G[i][j].h[l][m] == k.G[i][j].h[m][l]);
          }
        }
      }
    }
  }
}
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.CommonStages",
                  "[Unit][ParallelAlgorithms]") {
  result = Stats{};
  result.keep = true;
  set_beam_index(0);
  CHECK(index_in_batch == 0);
  using Solo = std::array<double, 21>;
  auto solo =
      oi::make_dense_output(1.e-10, 1.e-10, oi::runge_kutta_dopri5<Solo>{});
  auto both = controller<Pair>(1.e-10, 1.e-10);
  solo.initialize(Solo{}, 0., -1.);
  both.initialize(Pair{}, 0., -1.);
  const auto rhs = [](const auto& x, auto& dx, double time) {
    for (size_t i = 0; i < x.size(); i++) {
      dx[i] = i < 21 ? std::cos(time) + x[i] : std::sin(100. * time);
    }
  };
  for (int i = 0; i < 30; i++) {
    solo.do_step(rhs);
    both.do_step(rhs);
    REQUIRE(solo.current_time() == both.current_time());
    const double t = .5 * (solo.previous_time() + solo.current_time());
    Solo a{};
    Pair b{};
    solo.calc_state(t, a);
    both.calc_state(t, b);
    CHECK(std::equal(a.begin(), a.end(), b.begin()));
  }
  CHECK(result.would > 0);
  CHECK(result.tries > result.accepted);
  CHECK(result.history.size() == 30 * 39);
}
}  // namespace
