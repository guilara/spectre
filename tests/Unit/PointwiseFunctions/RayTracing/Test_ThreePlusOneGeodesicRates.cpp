// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cfenv>
#include <cstddef>
#include <limits>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicEquation.hpp"
#include "PointwiseFunctions/RayTracing/GhGeodesicRates.hpp"
#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"
#include "PointwiseFunctions/RayTracing/ThreePlusOneGeodesicRates.hpp"
#include "Utilities/Gsl.hpp"

namespace {
using X = tnsr::I<double, 3>;
using P = tnsr::i<double, 3>;

void check_regular() {
  const X x{{1.5, -1., .8}};
  const P p{{.8, .25, -.6}};
  const ray_tracing::KerrSchild hole{1.3, {{.3, .4, -.5}}, {{.1, -.2, .3}}};
  const auto point = hole.point(x).value();
  auto fields = point.three_plus_one_fields();
  const auto rates = three_plus_one_geodesic_rates(fields, p).value();
  const auto gh_rates = gh_geodesic_rates(point.gh_fields(), p).value();
  X dx{};
  P dp{};
  Scalar<double> dl{};
  gr::geodesic_equation(
      make_not_null(&dx), make_not_null(&dp), make_not_null(&dl), x, p,
      Scalar<double>(3.), Scalar<double>(fields.lapse), fields.deriv_lapse,
      fields.shift, fields.deriv_shift, fields.inverse_spatial_metric,
      fields.deriv_inverse_spatial_metric, fields.extrinsic_curvature);
  CHECK_ITERABLE_APPROX(rates.position, dx);
  CHECK_ITERABLE_APPROX(rates.momentum, dp);
  CHECK(rates.log_energy == approx(get(dl)));
  CHECK_ITERABLE_APPROX(rates.position, gh_rates.position);
  CHECK_ITERABLE_APPROX(rates.momentum, gh_rates.momentum);
  CHECK(rates.log_energy == approx(gh_rates.log_energy));
  fields.spatial_metric.get(0, 0) += 4.;
  fields.deriv_spatial_metric.get(0, 1, 2) += 1.;
  const auto changed = three_plus_one_geodesic_rates(fields, p).value();
  CHECK(changed.position == rates.position);
  CHECK(changed.momentum == rates.momentum);
  CHECK(changed.log_energy == rates.log_energy);
}

void check_invalid() {
  const ray_tracing::KerrSchild flat{0., {}, {}};
  const auto fields = flat.point(X{{1., 0., 0.}})->three_plus_one_fields();
  const P p{{3., 2., 1.}};
  const double inf = std::numeric_limits<double>::infinity();
  for (double value : {0., -1., inf}) {
    auto s = fields;
    s.lapse = value;
    CHECK_FALSE(three_plus_one_geodesic_rates(s, p).has_value());
    for (size_t i = 0; i < 3; ++i) {
      s = fields;
      s.inverse_spatial_metric.get(i, i) = value;
      CHECK_FALSE(three_plus_one_geodesic_rates(s, p).has_value());
    }
  }
  auto bad = fields;
  bad.inverse_spatial_metric.get(0, 1) = 2.;
  CHECK_FALSE(three_plus_one_geodesic_rates(bad, p).has_value());
  bad = fields;
  bad.spatial_metric.get(1, 2) = inf;
  CHECK_FALSE(three_plus_one_geodesic_rates(bad, p).has_value());
  bad = fields;
  bad.deriv_inverse_spatial_metric.get(1, 2, 0) =
      std::numeric_limits<double>::quiet_NaN();
  CHECK_FALSE(three_plus_one_geodesic_rates(bad, p).has_value());
  CHECK_FALSE(three_plus_one_geodesic_rates(fields, P(inf)).has_value());
  bad = fields;
  bad.extrinsic_curvature.get(0, 0) = std::numeric_limits<double>::max();
  const int rounding = std::fegetround();
#if defined(__GLIBC__)
  const int mask = fegetexcept();
#endif
  CHECK_FALSE(three_plus_one_geodesic_rates(bad, p).has_value());
  CHECK(std::fegetround() == rounding);
#if defined(__GLIBC__)
  CHECK(fegetexcept() == mask);
#endif
  CHECK(three_plus_one_geodesic_rates(fields, p).has_value());
}
}  // namespace
SPECTRE_TEST_CASE(
    "Unit.PointwiseFunctions.RayTracing.ThreePlusOneGeodesicRates",
    "[Unit][PointwiseFunctions]") {
  check_regular();
  check_invalid();
}
