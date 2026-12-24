// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicEquation.hpp"
#include "PointwiseFunctions/RayTracing/GhGeodesicRates.hpp"
#include "Utilities/Gsl.hpp"

namespace {
using Momentum = tnsr::i<double, 3>;
using Fields = ray_tracing::GhFields<double>;
Fields flat() {
  Fields s{tnsr::aa<double, 3>(0.), tnsr::iaa<double, 3>(0.),
           tnsr::aa<double, 3>(0.)};
  s.spacetime_metric.get(0, 0) = -1.;
  for (size_t i = 1; i < 4; ++i) {
    s.spacetime_metric.get(i, i) = 1.;
  }
  return s;
}

void check_regular() {
  const Momentum p{{.6, .8, 0.}};
  auto s = flat();
  const auto f = gh_geodesic_rates(s, p).value();
  CHECK(f.position.get(0) == .6);
  CHECK(f.position.get(1) == .8);
  CHECK(f.position.get(2) == 0.);
  CHECK(f.momentum == Momentum(0.));
  CHECK(f.log_energy == 0.);
  // gamma = [[2,1,0],[1,2,0],[0,0,4]], shift=(1,-1,.5), lapse=2
  auto& g = s.spacetime_metric;
  g.get(1, 1) = 2.;
  g.get(2, 2) = 2.;
  g.get(3, 3) = 4.;
  g.get(1, 2) = 1.;
  g.get(0, 1) = 1.;
  g.get(0, 2) = -1.;
  g.get(0, 3) = 2.;
  const auto shifted = gh_geodesic_rates(s, p).value();
  CHECK(shifted.position.get(0) == approx(2. * .4 / 3. - 1.));
  CHECK(shifted.position.get(1) == approx(2. / 3. + 1.));
  CHECK(shifted.position.get(2) == -.5);
  CHECK(shifted.momentum == Momentum(0.));
  CHECK(shifted.log_energy == 0.);
  for (double expansion : {-.3, .3}) {
    s = flat();
    tnsr::II<double, 3> inverse(0.);
    tnsr::ii<double, 3> curvature(0.);
    for (size_t i = 0; i < 3; ++i) {
      g.get(i + 1, i + 1) = 4.;
      inverse.get(i, i) = .25;
      curvature.get(i, i) = -2. * expansion;
      s.pi.get(i + 1, i + 1) = -4. * expansion;
    }
    const Momentum null_p{{1.2, 1.6, 0.}};
    const auto rates = gh_geodesic_rates(s, null_p).value();
    tnsr::I<double, 3> dx{};
    Momentum dp{};
    Scalar<double> dl{};
    gr::geodesic_equation(make_not_null(&dx), make_not_null(&dp),
                          make_not_null(&dl), tnsr::I<double, 3>(0.), null_p,
                          Scalar<double>(4.), Scalar<double>(1.), Momentum(0.),
                          tnsr::I<double, 3>(0.), tnsr::iJ<double, 3>(0.),
                          inverse, tnsr::iJJ<double, 3>(0.), curvature);
    CHECK(rates.log_energy == approx(-expansion / 2.));
    CHECK(rates.log_energy == approx(get(dl)));
    CHECK_ITERABLE_APPROX(rates.position, dx);
    CHECK_ITERABLE_APPROX(rates.momentum, dp);
    for (size_t i = 0; i < 4; ++i) {
      s.pi.get(0, i) = 7. + i;
    }
    const auto changed = gh_geodesic_rates(s, null_p).value();
    CHECK(changed.position == rates.position);
    CHECK(changed.momentum == rates.momentum);
    CHECK(changed.log_energy == rates.log_energy);
  }
}

void check_invalid() {
  const Momentum p{{2., 1., 3.}};
  for (size_t i = 0; i < 4; ++i) {
    for (double sign : {0., 1.}) {
      auto s = flat();
      s.spacetime_metric.get(i, i) = i == 0 ? sign : -sign;
      CHECK_FALSE(gh_geodesic_rates(s, p).has_value());
    }
  }
  auto s = flat();
  s.spacetime_metric.get(1, 2) = 2.;
  CHECK_FALSE(gh_geodesic_rates(s, p).has_value());
  s = flat();
  s.pi.get(0, 1) = std::numeric_limits<double>::infinity();
  CHECK_FALSE(gh_geodesic_rates(s, p).has_value());
  s = flat();
  s.phi.get(2, 1, 2) = std::numeric_limits<double>::quiet_NaN();
  CHECK_FALSE(gh_geodesic_rates(s, p).has_value());
  auto bad = p;
  bad.get(0) = std::numeric_limits<double>::infinity();
  CHECK_FALSE(gh_geodesic_rates(flat(), bad).has_value());
  s = flat();
  s.pi.get(1, 1) = std::numeric_limits<double>::max();
  const int rounding = std::fegetround();
  CHECK_FALSE(gh_geodesic_rates(s, p).has_value());
  CHECK(std::fegetround() == rounding);
#if defined(__GLIBC__)
  const int mask = fegetexcept();
  CHECK_FALSE(gh_geodesic_rates(s, p).has_value());
  CHECK(fegetexcept() == mask);
#endif
}
}  // namespace

SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.GhGeodesicRates",
                  "[Unit][PointwiseFunctions]") {
  check_regular();
  check_invalid();
}
