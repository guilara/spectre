// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <type_traits>

#include "DataStructures/DataBox/Prefixes.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/TaggedTuple.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/GeneralRelativity/Christoffel.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/Phi.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/Pi.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfLapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfShift.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivOfSpatialMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/TimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/InverseSpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeNormalVector.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "PointwiseFunctions/GeneralRelativity/TimeDerivativeOfSpacetimeMetric.hpp"
#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

namespace {
using Hole = ray_tracing::KerrSchild;
using Position = tnsr::I<double, 3>;
using Vector = std::array<double, 3>;
using Solution = gr::Solutions::KerrSchild;
using Lapse = gr::Tags::Lapse<DataVector>;
using Shift = gr::Tags::Shift<DataVector, 3>;
using Metric = gr::Tags::SpatialMetric<DataVector, 3>;
using DLapse = Solution::DerivLapse<DataVector>;
using DShift = Solution::DerivShift<DataVector>;
using DMetric = Solution::DerivSpatialMetric<DataVector>;
using SqrtDet = gr::Tags::SqrtDetSpatialMetric<DataVector>;
using K = gr::Tags::ExtrinsicCurvature<DataVector, 3>;
using Inverse = gr::Tags::InverseSpatialMetric<DataVector, 3>;
using DDet = gr::Tags::DerivDetSpatialMetric<DataVector, 3>;
using TraceK = gr::Tags::TraceExtrinsicCurvature<DataVector>;
using First = gr::Tags::SpatialChristoffelFirstKind<DataVector, 3>;
using Second = gr::Tags::SpatialChristoffelSecondKind<DataVector, 3>;
using Trace = gr::Tags::TraceSpatialChristoffelSecondKind<DataVector, 3>;
using Connection = gr::Tags::SpacetimeChristoffelSecondKind<DataVector, 3>;
// Classify and compare each new advertised variable before updating this list.
using Inventory =
    tmpl::list<Lapse, Tags::dt<Lapse>, DLapse, Shift, Tags::dt<Shift>, DShift,
               Metric, Tags::dt<Metric>, DMetric, SqrtDet, K, Inverse, DDet,
               TraceK, First, Second, Trace, Connection>;
static_assert(std::is_same_v<Inventory, Solution::tags<DataVector>>);

// Use an absolute floor in mass-scaled units for near-zero components.
void check_component(const char* field, const size_t component,
                     const double value, const double expected,
                     const double scale) {
  CAPTURE(field, component, value, expected, scale);
  CHECK(std::abs((value - expected) * scale) <=
        5.e-13 * std::max(1., std::abs(expected * scale)));
}

void check_primitives(const Hole& hole,
                      const ray_tracing::KerrSchildPoint<double>& point,
                      const ray_tracing::GhFields<double>& fields,
                      const double length) {
  double norm = 0.;
  double s = 0.;
  double dr = 0.;
  double dh = 0.;
  for (size_t i = 0; i < 3; ++i) {
    norm += point.l.get(i) * point.l.get(i);
    s += hole.mass * gsl::at(hole.dimensionless_spin, i) * point.l.get(i);
    dr += point.l.get(i) * point.deriv_r.get(i);
    dh += point.l.get(i) * point.deriv_h.get(i);
    double dl = 0.;
    double d_norm = 0.;
    for (size_t j = 0; j < 3; ++j) {
      dl += point.l.get(j) * point.deriv_l.get(j, i);
      d_norm += point.l.get(j) * point.deriv_l.get(i, j);
    }
    check_component("D_l l", i, dl, 0., length);
    check_component("null derivative", i, d_norm, 0., length);
  }
  check_component("null", 0, norm, 1., 1.);
  check_component("D_l r", 0, dr, 1., 1.);
  const double rr = point.r * point.r;
  const double sigma = rr + s * s;
  const double slope = hole.mass * (s * s - rr) / (sigma * sigma);
  check_component("D_l H", 0, dh, slope, length);
  const double coefficient =
      4. * point.h * slope / std::sqrt(1. + 2. * point.h);
  for (size_t a = 0; a < 4; ++a) {
    for (size_t b = 0; b < 4; ++b) {
      const double la = a == 0 ? 1. : point.l.get(a - 1);
      const double lb = b == 0 ? 1. : point.l.get(b - 1);
      check_component("rank one", 4 * a + b, fields.pi.get(a, b),
                      coefficient * la * lb, length);
    }
  }
}

void check_reference(const Hole& hole) {
  const double length = hole.mass == 0. ? 1. : hole.mass;
  const auto& spin = hole.dimensionless_spin;
  const double horizon =
      1. + std::sqrt(1. - (spin[0] * spin[0] + spin[1] * spin[1] +
                           spin[2] * spin[2]));
  CAPTURE(hole.mass, spin, hole.center);
  constexpr size_t count = 20;
  tnsr::I<DataVector, 3> coords(count);
  std::mt19937 generator{71351};
  std::uniform_real_distribution<double> random(-1., 1.);
  DataVector radii(count);
  // Prescribe r and the unit null direction independently, then construct
  // the Cartesian position. For axial spin include both poles and equator.
  for (size_t p = 0; p < count; ++p) {
    Vector n{{random(generator), random(generator), random(generator)}};
    if (p < 2) {
      n = {{0., 0., p == 0 ? 1. : -1.}};
    }
    if (p == 2) {
      n = {{1., 0., 0.}};
    }
    const double norm = std::hypot(n[0], n[1], n[2]);
    for (auto& v : n) {
      v /= norm;
    }
    radii[p] =
        length * (p == 3 ? 1.e4
                         : horizon + (p < 6 ? (p % 2 == 0 ? 1.e-5 : -1.e-5)
                                            : 4. * (1. + random(generator))));
    for (size_t i = 0; i < 3; ++i) {
      const size_t j = (i + 1) % 3;
      const size_t k = (i + 2) % 3;
      coords.get(i)[p] = gsl::at(hole.center, i) + radii[p] * gsl::at(n, i) +
                         hole.mass * (gsl::at(spin, j) * gsl::at(n, k) -
                                      gsl::at(spin, k) * gsl::at(n, j));
    }
  }
  const Solution reference(hole.mass, spin, hole.center);
  const auto ref = reference.variables(coords, 0., Inventory{});
  const auto metric =
      gr::spacetime_metric(get<Lapse>(ref), get<Shift>(ref), get<Metric>(ref));
  const auto inv = gr::inverse_spacetime_metric(
      get<Lapse>(ref), get<Shift>(ref), get<Inverse>(ref));
  const auto phi =
      gh::phi(get<Lapse>(ref), get<DLapse>(ref), get<Shift>(ref),
              get<DShift>(ref), get<Metric>(ref), get<DMetric>(ref));
  const auto pi = gh::pi(get<Lapse>(ref), get<Tags::dt<Lapse>>(ref),
                         get<Shift>(ref), get<Tags::dt<Shift>>(ref),
                         get<Metric>(ref), get<Tags::dt<Metric>>(ref), phi);
  const auto dt = gr::time_derivative_of_spacetime_metric(
      get<Lapse>(ref), get<Tags::dt<Lapse>>(ref), get<Shift>(ref),
      get<Tags::dt<Shift>>(ref), get<Metric>(ref), get<Tags::dt<Metric>>(ref));
  for (size_t p = 0; p < count; ++p) {
    const Position x{{coords.get(0)[p], coords.get(1)[p], coords.get(2)[p]}};
    CAPTURE(p, x);
    const auto point = hole.point(x);
    REQUIRE(point.has_value());
    check_component("r", 0, point->r, radii[p], 1. / length);
    const auto f = point->three_plus_one_fields();
    const auto g = point->gh_fields();
    check_primitives(hole, *point, g, length);
    const auto compare = [p](const char* name, const auto& actual,
                             const auto& expected, const double scale) {
      static_assert(std::decay_t<decltype(actual)>::size() ==
                    std::decay_t<decltype(expected)>::size());
      for (size_t i = 0; i < actual.size(); ++i) {
        check_component(name, i, actual[i], expected[i][p], scale);
      }
    };
    const auto stationary = [p](const auto& tensor) {
      for (const auto& component : tensor) {
        CHECK(component[p] == 0.);
      }
    };
    stationary(get<Tags::dt<Lapse>>(ref));
    stationary(get<Tags::dt<Shift>>(ref));
    stationary(get<Tags::dt<Metric>>(ref));
    stationary(dt);
    const Scalar<double> lapse{f.lapse};
    const auto normal = gr::spacetime_normal_vector(lapse, f.shift);
    compare("dt lapse",
            gh::time_deriv_of_lapse(lapse, f.shift, normal, g.phi, g.pi),
            get<Tags::dt<Lapse>>(ref), length);
    compare("dt shift",
            gh::time_deriv_of_shift(lapse, f.shift, f.inverse_spatial_metric,
                                    normal, g.phi, g.pi),
            get<Tags::dt<Shift>>(ref), length);
    compare("dt gamma",
            gh::time_deriv_of_spatial_metric(lapse, f.shift, g.phi, g.pi),
            get<Tags::dt<Metric>>(ref), length);
    compare("lapse", Scalar<double>{f.lapse}, get<Lapse>(ref), 1.);
    compare("shift", f.shift, get<Shift>(ref), 1.);
    compare("gamma", f.spatial_metric, get<Metric>(ref), 1.);
    compare("inverse", f.inverse_spatial_metric, get<Inverse>(ref), 1.);
    compare("d lapse", f.deriv_lapse, get<DLapse>(ref), length);
    compare("d shift", f.deriv_shift, get<DShift>(ref), length);
    compare("d gamma", f.deriv_spatial_metric, get<DMetric>(ref), length);
    compare("K", f.extrinsic_curvature, get<K>(ref), length);
    compare("g", g.spacetime_metric, metric, 1.);
    compare("Phi", g.phi, phi, length);
    compare("P", g.pi, pi, length);
    compare("dt g",
            gh::time_derivative_of_spacetime_metric(Scalar<double>{f.lapse},
                                                    f.shift, g.pi, g.phi),
            dt, length);

    // Reconstruct the remaining tags exclusively from the candidate.
    compare("sqrt det", Scalar<double>{std::sqrt(1. + 2. * point->h)},
            get<SqrtDet>(ref), 1.);
    const auto first = gr::christoffel_first_kind(f.deriv_spatial_metric);
    const auto second = gr::christoffel_second_kind(f.deriv_spatial_metric,
                                                    f.inverse_spatial_metric);
    compare("first", first, get<First>(ref), length);
    compare("second", second, get<Second>(ref), length);
    tnsr::i<double, 3> d_det{};
    tnsr::I<double, 3> trace_connection(0.);
    double trace_k = 0.;
    for (size_t i = 0; i < 3; ++i) {
      d_det.get(i) = 2. * point->deriv_h.get(i);
      for (size_t j = 0; j < 3; ++j) {
        trace_k += f.inverse_spatial_metric.get(i, j) *
                   f.extrinsic_curvature.get(i, j);
        double identity = 0.;
        for (size_t k = 0; k < 3; ++k) {
          identity +=
              f.inverse_spatial_metric.get(i, k) * f.spatial_metric.get(k, j);
          trace_connection.get(i) +=
              f.inverse_spatial_metric.get(j, k) * second.get(i, j, k);
          double derivative = 0.;
          for (size_t l = 0; l < 3; ++l) {
            for (size_t m = 0; m < 3; ++m) {
              derivative -= get<Inverse>(ref).get(i, l)[p] *
                            get<DMetric>(ref).get(k, l, m)[p] *
                            get<Inverse>(ref).get(m, j)[p];
            }
          }
          check_component("d inverse", 9 * k + 3 * i + j,
                          f.deriv_inverse_spatial_metric.get(k, i, j),
                          derivative, length);
        }
        check_component("spatial identity", 3 * i + j, identity,
                        i == j ? 1. : 0., 1.);
      }
    }
    compare("d det", d_det, get<DDet>(ref), length);
    compare("trace K", Scalar<double>{trace_k}, get<TraceK>(ref), length);
    compare("trace second", trace_connection, get<Trace>(ref), length);
    tnsr::AA<double, 3> inverse{};
    tnsr::abb<double, 3> gradient(0.);
    for (size_t a = 0; a < 4; ++a) {
      const double la = a == 0 ? -1. : point->l.get(a - 1);
      for (size_t b = a; b < 4; ++b) {
        const double lb = b == 0 ? -1. : point->l.get(b - 1);
        inverse.get(a, b) =
            (a == b ? (a == 0 ? -1. : 1.) : 0.) - 2. * point->h * la * lb;
        for (size_t i = 0; i < 3; ++i) {
          gradient.get(i + 1, a, b) = g.phi.get(i, a, b);
        }
      }
    }
    compare("inverse g", inverse, inv, 1.);
    compare("connection", gr::christoffel_second_kind(gradient, inverse),
            get<Connection>(ref), length);
    for (size_t a = 0; a < 4; ++a) {
      for (size_t b = 0; b < 4; ++b) {
        double value = 0.;
        for (size_t c = 0; c < 4; ++c) {
          value += inverse.get(a, c) * g.spacetime_metric.get(c, b);
        }
        check_component("spacetime identity", 4 * a + b, value,
                        a == b ? 1. : 0., 1.);
      }
    }
  }
}

void check_limits() {
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const Position x{{2., 0., 0.}};
  for (const Hole& bad : std::array<Hole, 6>{{{-1., {}, {}},
                                              {inf, {}, {}},
                                              {nan, {}, {}},
                                              {1., {{0., 0., 1.001}}, {}},
                                              {1., {{0., nan, 0.}}, {}},
                                              {1., {}, {{inf, 0., 0.}}}}}) {
    CHECK_FALSE(bad.valid());
    CHECK_FALSE(bad.point(x).has_value());
  }
  const Hole extremal{1., {{0., 0., 1.}}, {}};
  CHECK(extremal.valid());
  for (const double offset : {0., 0.5, 1., nan, inf}) {
    CHECK_FALSE(extremal.point(Position{{offset, 0., 0.}}).has_value());
  }
  // The naive sum of the two terms for r^2 rounds to zero here.
  for (const double z : {1.e-12, -1.e-12}) {
    const auto near_disk = extremal.point(Position{{0.5, 0., z}});
    REQUIRE(near_disk.has_value());
    CHECK(near_disk->r / std::abs(z) == approx(1. / std::sqrt(0.75)));
    CHECK(near_disk->l.get(2) == approx(std::copysign(std::sqrt(0.75), z)));
    CHECK(std::isfinite(near_disk->deriv_h.get(2)));
  }
  // Squaring the unscaled discriminant terms would underflow.
  const auto near_ring = extremal.point(Position{{1., 0., 1.e-180}});
  REQUIRE(near_ring.has_value());
  CHECK(near_ring->r * 1.e90 == approx(1.));
  CHECK(near_ring->h * 1.e-90 == approx(0.5));
  const auto far = extremal.point(Position{{1.e100, 0., 0.}});
  REQUIRE(far.has_value());
  CHECK(far->h * 1.e100 == approx(1.));
  const auto plus = extremal.point(x).value();
  const Hole opposite{1., {{0., 0., -1.}}, {}};
  CHECK(plus.l.get(1) == approx(-0.5));
  CHECK(opposite.point(x)->l.get(1) == approx(0.5));
  CHECK(plus.gh_fields().pi.get(0, 0) < 0.);
  const Hole flat{0., {}, {}};
  CHECK_FALSE(flat.point(Position{{0., 0., 0.}}).has_value());
  const auto g = flat.point(x)->gh_fields();
  for (const auto& v : g.phi) {
    CHECK(v == 0.);
  }
  for (const auto& v : g.pi) {
    CHECK(v == 0.);
  }
  for (size_t a = 0; a < 4; ++a) {
    for (size_t b = a; b < 4; ++b) {
      const double expected = a == b ? (a == 0 ? -1. : 1.) : 0.;
      CHECK(g.spacetime_metric.get(a, b) == expected);
    }
  }
  const Hole radial{2., {}, {}};
  const Position y{{2., -3., 6.}};
  const auto point = radial.point(y).value();
  const auto f = point.three_plus_one_fields();
  const double lapse = std::sqrt(7. / 11.);
  CHECK(point.r == approx(7.));
  CHECK(point.h == approx(2. / 7.));
  CHECK(f.lapse == approx(lapse));
  for (size_t i = 0; i < 3; ++i) {
    CHECK(point.deriv_h.get(i) == approx(-2. * y.get(i) / 343.));
    CHECK(f.shift.get(i) == approx(4. * y.get(i) / 77.));
    for (size_t j = 0; j < 3; ++j) {
      const double delta = i == j ? 1. : 0.;
      const double nn = y.get(i) * y.get(j) / 49.;
      CHECK(point.deriv_l.get(i, j) == approx((delta - nn) / 7.));
      CHECK(f.extrinsic_curvature.get(i, j) ==
            approx(4. * lapse / 49. * (delta - (2. + 2. / 7.) * nn)));
    }
  }
}

void check_covariance() {
  const Hole hole{1., {{.2, -.5, .4}}, {}};
  const Position x{{1.4, -.9, 2.3}};
  const auto base = hole.point(x)->gh_fields();
  // Cyclic proper rotation, translation and length rescaling.
  const Hole moved{3., {{.4, .2, -.5}}, {{.5, -1., .25}}};
  Position y{};
  for (size_t i = 0; i < 3; ++i) {
    y.get((i + 1) % 3) = 3. * x.get(i) + gsl::at(moved.center, (i + 1) % 3);
  }
  const auto transformed = moved.point(y)->gh_fields();
  for (size_t a = 0; a < 4; ++a) {
    const size_t u = a == 0 ? 0 : 1 + a % 3;
    for (size_t b = a; b < 4; ++b) {
      const size_t v = b == 0 ? 0 : 1 + b % 3;
      CHECK(transformed.spacetime_metric.get(u, v) ==
            approx(base.spacetime_metric.get(a, b)));
      CHECK(3. * transformed.pi.get(u, v) == approx(base.pi.get(a, b)));
      for (size_t i = 0; i < 3; ++i) {
        CHECK(3. * transformed.phi.get((i + 1) % 3, u, v) ==
              approx(base.phi.get(i, a, b)));
      }
    }
  }
  double previous = std::numeric_limits<double>::infinity();
  for (const double step : {.04, .02, .01, .005, .0025, .00125, .000625}) {
    double error = 0.;
    for (size_t i = 0; i < 3; ++i) {
      auto right = x;
      auto left = x;
      right.get(i) += step;
      left.get(i) -= step;
      const auto upper = hole.point(right)->gh_fields();
      const auto lower = hole.point(left)->gh_fields();
      for (size_t a = 0; a < 4; ++a) {
        for (size_t b = a; b < 4; ++b) {
          const double slope = (upper.spacetime_metric.get(a, b) -
                                lower.spacetime_metric.get(a, b)) /
                               (2. * step);
          error = std::max(error, std::abs(slope - base.phi.get(i, a, b)));
        }
      }
    }
    CAPTURE(step, error);
    CHECK(error < 0.26 * previous);
    previous = error;
  }
  CHECK(previous < 1.e-7);
}
}  // namespace

SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.KerrSchild",
                  "[Unit][PointwiseFunctions]") {
  check_limits();
  check_covariance();
  check_reference({0., {}, {}});
  check_reference({1., {}, {}});
  check_reference({2.5, {}, {{1., -2., .5}}});
  check_reference({1., {{0., 0., .5}}, {}});
  check_reference({1., {{0., 0., -.5}}, {}});
  check_reference({1., {{0., 0., .999}}, {}});
  check_reference({1., {{0., 0., -1.}}, {}});
  check_reference({.4, {{.3, -.4, .5}}, {{-.25, .5, 1.}}});
  check_reference({2., {{.35964, .47952, -.7992}}, {{3., -1., .25}}});
}
