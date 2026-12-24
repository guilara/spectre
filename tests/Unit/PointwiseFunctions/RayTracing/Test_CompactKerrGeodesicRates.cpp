// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <cstddef>
#include <limits>

#include "PointwiseFunctions/RayTracing/CompactKerrGeodesicRates.hpp"
#include "PointwiseFunctions/RayTracing/GhGeodesicRates.hpp"
#include "PointwiseFunctions/RayTracing/ThreePlusOneGeodesicRates.hpp"

SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.CompactKerrGeodesicRates",
                  "[Unit][PointwiseFunctions]") {
  using X = tnsr::I<double, 3>;
  using P = tnsr::i<double, 3>;
  const ray_tracing::KerrSchild hole{1., {{0., 0., 1.}}, {}};
  const P p{{.7, -.3, 1.2}};
  for (const double radius : {0., .5, 1.}) {
    CHECK_FALSE(compact_kerr_geodesic_rates(hole, X{{radius, 0., 0.}}, p));
  }
  const X x{{1., -2., 3.}};
  CHECK_FALSE(compact_kerr_geodesic_rates(
      hole, x, P(std::numeric_limits<double>::infinity())));
  const auto q = hole.point(x).value();
  const auto rates = compact_kerr_geodesic_rates(hole, x, p).value();
  for (const auto& other :
       {gh_geodesic_rates(q.gh_fields(), p).value(),
        three_plus_one_geodesic_rates(q.three_plus_one_fields(), p).value()}) {
    CHECK_ITERABLE_APPROX(rates.position, other.position);
    CHECK_ITERABLE_APPROX(rates.momentum, other.momentum);
    CHECK(rates.log_energy == approx(other.log_energy));
  }
  // Independently expand G using the spatial photon tangent in the force.
  const double lapse = 1. / std::sqrt(1. + 2. * q.h);
  X v{};
  double d = 0.;
  double c = 1. / lapse;
  double dl_h = 0.;
  double v_h = 0.;
  for (size_t i = 0; i < 3; ++i) {
    v.get(i) = rates.position.get(i) / lapse + 2. * q.h * lapse * q.l.get(i);
    d += q.l.get(i) * v.get(i);
    c += q.l.get(i) * rates.position.get(i) / lapse;
    dl_h += q.l.get(i) * q.deriv_h.get(i);
    v_h += v.get(i) * q.deriv_h.get(i);
  }
  CHECK(c == approx(d + lapse));
  double energy = lapse * d * d * (2. * q.h * lapse * dl_h - v_h);
  for (size_t i = 0; i < 3; ++i) {
    double force = lapse * q.deriv_h.get(i) * c * c;
    for (size_t j = 0; j < 3; ++j) {
      force += 2. * q.h * c * q.deriv_l.get(i, j) * rates.position.get(j);
      energy -=
          2. * lapse * q.h * d * v.get(i) * v.get(j) * q.deriv_l.get(i, j);
    }
    CHECK(force == approx(rates.momentum.get(i) + p.get(i) * rates.log_energy));
    energy += v.get(i) * force;
  }
  CHECK(energy == approx(rates.log_energy));
}
