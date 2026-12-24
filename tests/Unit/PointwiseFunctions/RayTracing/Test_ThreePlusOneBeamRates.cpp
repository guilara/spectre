// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <variant>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicEquation.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "PointwiseFunctions/RayTracing/CompactKerrBeamRates.hpp"
#include "PointwiseFunctions/RayTracing/DirectionalKerrSchild.hpp"
#include "PointwiseFunctions/RayTracing/GhBeamRates.hpp"
#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"
#include "PointwiseFunctions/RayTracing/ThreePlusOneBeamRates.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

namespace {
using Fields = ray_tracing::ThreePlusOneFields<double>;
using Sample = ray_tracing::DirectionalFields<Fields>;
using Rates = ray_tracing::GeodesicRates<double>;
using Beam = ray_tracing::DirectionalFields<Rates>;
using Failure = ray_tracing::DirectionalFailure;
using X = tnsr::I<double, 3>;
using P = tnsr::i<double, 3>;
using Seeds = std::array<P, 2>;
using Hole = ray_tracing::KerrSchild;
using Directions = ray_tracing::SpatialDirections;

template <typename Tensor>
Tensor add(Tensor base, const double factor, const Tensor& seed) {
  for (size_t i = 0; i < base.size(); ++i) {
    base[i] += factor * seed[i];
  }
  return base;
}

Fields displaced(const Fields& s, double h, const Fields& d) {
  return {
      s.lapse + h * d.lapse,
      add(s.shift, h, d.shift),
      add(s.spatial_metric, h, d.spatial_metric),
      add(s.inverse_spatial_metric, h, d.inverse_spatial_metric),
      add(s.deriv_lapse, h, d.deriv_lapse),
      add(s.deriv_shift, h, d.deriv_shift),
      add(s.deriv_spatial_metric, h, d.deriv_spatial_metric),
      add(s.deriv_inverse_spatial_metric, h, d.deriv_inverse_spatial_metric),
      add(s.extrinsic_curvature, h, d.extrinsic_curvature)};
}

Rates supplied_reference(const Fields& s, const P& p) {
  Rates f{};
  Scalar<double> dl{};
  gr::geodesic_equation(make_not_null(&f.position), make_not_null(&f.momentum),
                        make_not_null(&dl), X(0.), p, Scalar<double>(0.),
                        Scalar<double>(s.lapse), s.deriv_lapse, s.shift,
                        s.deriv_shift, s.inverse_spatial_metric,
                        s.deriv_inverse_spatial_metric, s.extrinsic_curvature);
  f.log_energy = get(dl);
  return f;
}
Rates reference(const P& p, const Scalar<double>& lapse, const P& da,
                const X& shift, const tnsr::iJ<double, 3>& db,
                const tnsr::II<double, 3>& m, const tnsr::ijj<double, 3>& dg,
                const tnsr::ii<double, 3>& curvature) {
  tnsr::iJJ<double, 3> dm(0.);
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      for (size_t k = j; k < 3; ++k) {
        for (size_t l = 0; l < 3; ++l) {
          for (size_t n = 0; n < 3; ++n) {
            dm.get(i, j, k) -= m.get(j, l) * dg.get(i, l, n) * m.get(n, k);
          }
        }
      }
    }
  }
  Rates f{};
  Scalar<double> dl{};
  gr::geodesic_equation(make_not_null(&f.position), make_not_null(&f.momentum),
                        make_not_null(&dl), X(0.), p, Scalar<double>(0.), lapse,
                        da, shift, db, m, dm, curvature);
  f.log_energy = get(dl);
  return f;
}

double slot(const Rates& f, const size_t i) {
  if (i < 3) {
    return f.position.get(i);
  }
  return i < 6 ? f.momentum.get(i - 3) : f.log_energy;
}

void close(const double value, const double expected, const double units = 1.,
           const double tolerance = 2.e-11) {
  CAPTURE(value, expected, units);
  CHECK(std::abs(value - expected) * units <=
        tolerance * std::max(1., std::abs(expected) * units));
}

template <typename Reference>
void check_rates(const Beam& beam, const double length, const Reference& ref) {
  const auto center = ref(0, 0.);
  for (size_t i = 0; i < 7; ++i) {
    close(slot(beam.center, i), slot(center, i), i < 3 ? 1. : length);
  }
  for (size_t a = 0; a < 2; ++a) {
    const auto& column = gsl::at(std::get<0>(beam.derivatives), a);
    for (double h : {.008, .004, .002, .001, .0005}) {
      const auto mm = ref(a, -2. * h);
      const auto minus = ref(a, -h);
      const auto plus = ref(a, h);
      const auto pp = ref(a, 2. * h);
      for (size_t i = 0; i < 7; ++i) {
        const double fd = (slot(mm, i) - 8. * slot(minus, i) +
                           8. * slot(plus, i) - slot(pp, i)) /
                          (12. * h);
        CAPTURE(i, a, h);
        CHECK(std::isfinite(fd));
        if (h == .0005) {
          close(slot(column, i), fd, i < 3 ? 1. : length, 2.e-8);
        }
      }
    }
  }
}

void check_kerr(const Hole& hole, const X& x, const P& p, const Directions& dx,
                const Seeds& q) {
  const auto sample = directional_three_plus_one_fields(hole, x, dx).value();
  const auto beam = three_plus_one_beam_rates(sample, p, q).value();
  const auto compact = compact_kerr_beam_rates(hole, x, p, dx, q).value();
  const auto other =
      gh_beam_rates(directional_gh_fields(hole, x, dx).value(), p, q).value();
  for (size_t i = 0; i < 7; ++i) {
    const double units = i < 3 or hole.mass == 0. ? 1. : hole.mass;
    close(slot(compact.center, i), slot(beam.center, i), units);
    close(slot(beam.center, i), slot(other.center, i), units);
    for (size_t a = 0; a < 2; ++a) {
      close(slot(gsl::at(std::get<0>(compact.derivatives), a), i),
            slot(gsl::at(std::get<0>(beam.derivatives), a), i), units);
      close(slot(gsl::at(std::get<0>(beam.derivatives), a), i),
            slot(gsl::at(std::get<0>(other.derivatives), a), i), units);
    }
  }
  using Solution = gr::Solutions::KerrSchild;
  using L = gr::Tags::Lapse<double>;
  using B = gr::Tags::Shift<double, 3>;
  using M = gr::Tags::InverseSpatialMetric<double, 3>;
  using K = gr::Tags::ExtrinsicCurvature<double, 3>;
  using DL = Solution::DerivLapse<double>;
  using DB = Solution::DerivShift<double>;
  using DG = Solution::DerivSpatialMetric<double>;
  const Solution solution(hole.mass, hole.dimensionless_spin, hole.center);
  const auto tagged = [&](size_t a, double h) {
    const auto vars = solution.variables(add(x, h, gsl::at(dx, a)), 0.,
                                         tmpl::list<L, B, M, K, DL, DB, DG>{});
    return reference(add(p, h, gsl::at(q, a)), get<L>(vars), get<DL>(vars),
                     get<B>(vars), get<DB>(vars), get<M>(vars), get<DG>(vars),
                     get<K>(vars));
  };
  check_rates(beam, hole.mass == 0. ? 1. : hole.mass, tagged);
  check_rates(compact, hole.mass == 0. ? 1. : hole.mass, tagged);
}

Fields zero() {
  return {0.,
          X(0.),
          tnsr::ii<double, 3>(0.),
          tnsr::II<double, 3>(0.),
          P(0.),
          tnsr::iJ<double, 3>(0.),
          tnsr::ijj<double, 3>(0.),
          tnsr::iJJ<double, 3>(0.),
          tnsr::ii<double, 3>(0.)};
}

// g = a^2 h with constant shift and unit lapse in h.
// a=2+z+t(.3+.4z), z=c.x. Return values or the z derivative at t=0.
Fields dynamic_fields(double z, bool variation) {
  auto s = zero();
  const double a = 2. + z;
  const P c{{.1, -.2, .05}};
  s.lapse = variation ? 1. : a;
  if (not variation) {
    s.shift = X{{.25, .1, -.2}};
    s.deriv_lapse = c;
  }
  for (size_t i = 0; i < 3; ++i) {
    s.spatial_metric.get(i, i) = variation ? 2. * a : a * a;
    s.inverse_spatial_metric.get(i, i) =
        variation ? -2. / (a * a * a) : 1. / (a * a);
    s.extrinsic_curvature.get(i, i) = variation ? -.4 : -.305 - .4 * z;
    for (size_t j = 0; j < 3; ++j) {
      s.deriv_spatial_metric.get(j, i, i) =
          2. * (variation ? 1. : a) * c.get(j);
      s.deriv_inverse_spatial_metric.get(j, i, i) =
          (variation ? 6. / a : -2.) * c.get(j) / (a * a * a);
    }
  }
  return s;
}
// At the origin of the conformal fixture, add the three independent
// perturbations used in Test_GhBeamRates. Differentiate the algebraic
// conversion on these edits without imposing spatial integrability.
void check_inconsistent(const Sample& base, const P& p, const Seeds& q) {
  const auto& s = base.center;
  const auto& c = s.deriv_lapse;
  const auto& b = s.shift;
  using Gh = ray_tracing::GhFields<double>;
  Gh g{tnsr::aa<double, 3>(0.), tnsr::iaa<double, 3>(0.),
       tnsr::aa<double, 3>(0.)};
  Gh first = g;
  Gh second = g;
  auto h = g.spacetime_metric;
  h.get(0, 0) = -1.;
  for (size_t i = 0; i < 3; ++i) {
    h.get(i + 1, i + 1) = 1.;
    h.get(0, i + 1) = b.get(i);
    h.get(0, 0) += b.get(i) * b.get(i);
  }
  for (size_t j = 0; j < 4; ++j) {
    for (size_t k = j; k < 4; ++k) {
      const double v = h.get(j, k);
      g.spacetime_metric.get(j, k) = 4. * v;
      first.spacetime_metric.get(j, k) = 4. * v;
      g.pi.get(j, k) = -.61 * v;
      first.pi.get(j, k) = -.8 * v;
      for (size_t i = 0; i < 3; ++i) {
        g.phi.get(i, j, k) = 4. * c.get(i) * v;
        first.phi.get(i, j, k) = 2. * c.get(i) * v;
      }
    }
  }
  first.spacetime_metric.get(0, 1) += .7;
  first.phi.get(1, 0, 0) -= .6;
  second.pi.get(1, 1) = .9;
  const ray_tracing::DirectionalFields<Gh> supplied{g,
                                                    std::array{first, second}};
  const auto expected = gh_beam_rates(supplied, p, q).value();

  auto converted = base;
  auto& d = std::get<0>(converted.derivatives);
  // The extra g_01 changes beta^1 by m^11 delta g_01 and lapse by
  // beta^1 delta g_01 / alpha. The original shift is constant.
  const double db = .7 / 4.;
  const double da = b.get(0) * .7 / 2.;
  d[0].shift.get(0) += db;
  d[0].lapse += da;
  for (size_t i = 0; i < 3; ++i) {
    d[0].deriv_lapse.get(i) -= c.get(i) * da / 2.;
    d[0].deriv_shift.get(i, 0) -= c.get(i) * db;
    // gamma/(2 alpha) = I. Both symmetric terms enter the diagonal.
    d[0].extrinsic_curvature.get(i, 0) -= (i == 0 ? 2. : 1.) * c.get(i) * db;
  }
  d[0].deriv_lapse.get(1) += .6 / 4.;
  d[1].extrinsic_curvature.get(0, 0) += .9 / 2.;
  const auto result = three_plus_one_beam_rates(converted, p, q).value();
  for (size_t i = 0; i < 7; ++i) {
    close(slot(result.center, i), slot(expected.center, i));
    for (size_t a = 0; a < 2; ++a) {
      close(slot(gsl::at(std::get<0>(result.derivatives), a), i),
            slot(gsl::at(std::get<0>(expected.derivatives), a), i));
    }
  }
  close(std::get<0>(result.derivatives)[0].position.get(0), -.13125);
}

void check_dynamic() {
  const P p{{2., 0., 0.}};
  const Seeds q{{P{{1., .7, .3}}, P{{0., 1., 0.}}}};
  Sample s{dynamic_fields(0., false),
           std::array{dynamic_fields(0., true), zero()}};
  const auto f = three_plus_one_beam_rates(s, p, q).value();
  check_inconsistent(s, p, q);
  check_rates(f, 1., [&](size_t a, double h) {
    return supplied_reference(dynamic_fields(a == 0 ? h : 0., false),
                              add(p, h, gsl::at(q, a)));
  });
  // On the null surface p.p=a^2 and p.Q=a delta_a. Differentiate
  // p.dp - a (partial_t a + c.dx) for each compatible column.
  const auto advect = [](const X& v) {
    return .1 * v.get(0) - .2 * v.get(1) + .05 * v.get(2);
  };
  const double adot = .3 + advect(f.center.position);
  close(2. * f.center.momentum.get(0), 2. * adot);
  for (size_t a = 0; a < 2; ++a) {
    const auto& d = gsl::at(std::get<0>(f.derivatives), a);
    double lhs = 2. * d.momentum.get(0);
    for (size_t i = 0; i < 3; ++i) {
      lhs += gsl::at(q, a).get(i) * f.center.momentum.get(i);
    }
    close(lhs, (a == 0 ? adot + .8 : 0.) + 2. * advect(d.position));
  }
  // Independent local variations of gradient slots. Neither is inferred
  // from the spatial metric, the position variation or the central fields.
  auto& columns = std::get<0>(s.derivatives);
  columns[0].deriv_inverse_spatial_metric.get(1, 0, 0) += .7;
  columns[1].deriv_shift.get(2, 0) -= .6;
  const auto changed = three_plus_one_beam_rates(s, p, q).value();
  check_rates(changed, 1., [&](size_t a, double h) {
    return supplied_reference(displaced(s.center, h, gsl::at(columns, a)),
                              add(p, h, gsl::at(q, a)));
  });
  for (size_t i = 0; i < 7; ++i) {
    CHECK(slot(changed.center, i) == slot(f.center, i));
  }
  const auto& d = std::get<0>(changed.derivatives);
  const auto& before = std::get<0>(f.derivatives);
  close(d[0].momentum.get(1) - before[0].momentum.get(1), -2.8);
  close(d[1].momentum.get(2) - before[1].momentum.get(2), -1.2);
}
void check_seeds(const P& p, const Seeds& q) {
  const auto ds = dynamic_fields(0., true);
  const auto base = dynamic_fields(0., false);
  const auto run = [&](double a, double b) {
    const Sample s{
        base, std::array{displaced(zero(), a, ds), displaced(zero(), b, ds)}};
    const Seeds seeds{{add(P(0.), b, q[0]), add(P(0.), a, q[0])}};
    return std::get<0>(
        three_plus_one_beam_rates(s, p, seeds).value().derivatives);
  };
  // A pure log-energy variation has zero sample and momentum seeds.
  const auto pure = run(1., 0.);
  for (double a : {-1., 0., 1., 1. + 1.e-10, 2.}) {
    for (double b : {0., 1.}) {
      const auto columns = run(a, b);
      for (size_t i = 0; i < 7; ++i) {
        close(slot(columns[0], i), a * slot(pure[0], i) + b * slot(pure[1], i));
        close(slot(columns[1], i), b * slot(pure[0], i) + a * slot(pure[1], i));
      }
    }
  }
  const auto opposite = run(1., -1.);
  for (size_t i = 0; i < 7; ++i) {
    close(slot(opposite[0], i), -slot(opposite[1], i));
  }
}

void check_cosmology(const Seeds& q) {
  const P p{{2., 0., 0.}};
  for (double expansion : {-.3, 0., .3}) {
    const double a = expansion == 0. ? 1. : 2.;
    auto s = zero();
    s.lapse = 1.;
    for (size_t i = 0; i < 3; ++i) {
      s.spatial_metric.get(i, i) = a * a;
      s.inverse_spatial_metric.get(i, i) = 1. / (a * a);
      s.extrinsic_curvature.get(i, i) = -a * expansion;
    }
    const Sample sample{s, std::array{zero(), zero()}};
    const auto f = three_plus_one_beam_rates(sample, p, q).value();
    const double g = -expansion / a;
    close(f.center.log_energy, g);
    for (size_t j = 0; j < 2; ++j) {
      const auto& d = gsl::at(std::get<0>(f.derivatives), j);
      const auto& seed = gsl::at(q, j);
      const double dg = 2. * g * p.get(0) * seed.get(0) / (a * a);
      close(d.log_energy, dg);
      for (size_t i = 0; i < 3; ++i) {
        close(f.center.position.get(i), p.get(i) / (a * a));
        close(f.center.momentum.get(i), -g * p.get(i));
        close(d.position.get(i), seed.get(i) / (a * a));
        close(d.momentum.get(i), -dg * p.get(i) - g * seed.get(i));
      }
    }
  }
}

void check_failures() {
  const P p{{4., 0., 0.}};
  const Seeds q{{P(0.), P(0.)}};
  Sample s{dynamic_fields(0., false), Failure::Unavailable};
  const auto center = three_plus_one_geodesic_rates(s.center, p).value();
  const auto failed = [&](const Seeds& seeds, Failure reason) {
    const int rounding = std::fegetround();
#if defined(__GLIBC__)
    const int mask = fegetexcept();
#endif
    const auto result = three_plus_one_beam_rates(s, p, seeds).value();
    CHECK(std::fegetround() == rounding);
#if defined(__GLIBC__)
    CHECK(fegetexcept() == mask);
#endif
    CHECK(std::get<Failure>(result.derivatives) == reason);
    for (size_t i = 0; i < 7; ++i) {
      CHECK(slot(result.center, i) == slot(center, i));
    }
  };
  failed(q, Failure::Unavailable);
  s.derivatives = Failure::InvalidSeed;
  failed(q, Failure::InvalidSeed);
  s.derivatives = std::array{zero(), zero()};
  auto bad = q;
  bad[1].get(2) = std::numeric_limits<double>::infinity();
  failed(bad, Failure::InvalidSeed);
  auto& column = std::get<0>(s.derivatives)[1];
  column.deriv_spatial_metric.get(0, 1, 1) =
      std::numeric_limits<double>::quiet_NaN();
  failed(q, Failure::InvalidSeed);
  column = zero();
  column.extrinsic_curvature.get(0, 0) = std::numeric_limits<double>::max();
  failed(q, Failure::Unavailable);
  column = zero();
  CHECK(std::holds_alternative<std::array<Rates, 2>>(
      three_plus_one_beam_rates(s, p, q).value().derivatives));
  s.center.inverse_spatial_metric.get(1, 1) = 0.;
  CHECK_FALSE(three_plus_one_beam_rates(s, p, q).has_value());
  s.derivatives = Failure::InvalidSeed;
  CHECK_FALSE(three_plus_one_beam_rates(s, p, q).has_value());
}

void check_covariance(const P& p, const Seeds& q, const Directions& dx) {
  const Hole hole{1., {{.3, -.4, .5}}, {}};
  const X x{{1., -2., 3.}};
  const auto f =
      three_plus_one_beam_rates(
          directional_three_plus_one_fields(hole, x, dx).value(), p, q)
          .value();
  const auto rotate = [](auto v, double scale) {
    return decltype(v){{scale * v.get(2), scale * v.get(0), scale * v.get(1)}};
  };
  const Hole other{3., {{.5, .3, -.4}}, {}};
  const Directions moved{{rotate(dx[0], 3.), rotate(dx[1], 3.)}};
  const Seeds seeds{{rotate(q[0], 1.), rotate(q[1], 1.)}};
  const auto g = three_plus_one_beam_rates(directional_three_plus_one_fields(
                                               other, rotate(x, 3.), moved)
                                               .value(),
                                           rotate(p, 1.), seeds)
                     .value();
  const auto compare = [&](const Rates& a, const Rates& b) {
    CHECK_ITERABLE_APPROX(rotate(a.position, 1.), b.position);
    CHECK_ITERABLE_APPROX(rotate(a.momentum, 1. / 3.), b.momentum);
    close(a.log_energy, 3. * b.log_energy);
  };
  compare(f.center, g.center);
  for (size_t i = 0; i < 2; ++i) {
    compare(gsl::at(std::get<0>(f.derivatives), i),
            gsl::at(std::get<0>(g.derivatives), i));
  }
  check_kerr(other, rotate(x, 3.), rotate(p, 1.), moved, seeds);
}
}  // namespace
SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.ThreePlusOneBeamRates",
                  "[Unit][PointwiseFunctions]") {
  const P p{{.7, -.3, .9}};
  const Seeds q{{P{{.4, .3, -.1}}, P{{-.6, .1, .2}}}};
  const Directions dx{{X{{.31, -.48, .82}}, X{{-.71, .26, .39}}}};
  check_dynamic();
  check_seeds(p, q);
  check_cosmology(q);
  check_failures();
  check_covariance(p, q, dx);
  const std::array<Hole, 6> holes{{{0., {}, {}},
                                   {1., {}, {}},
                                   {2.5, {}, {{1., -2., .5}}},
                                   {1., {{0., 0., .999}}, {}},
                                   {1., {{0., 0., -.999}}, {}},
                                   {.8, {{.3, -.4, .5}}, {{.2, -.3, .1}}}}};
  for (const auto& hole : holes) {
    const auto& spin = hole.dimensionless_spin;
    const double m = hole.mass == 0. ? 1. : hole.mass;
    const double horizon =
        1. + std::sqrt(1. - spin[0] * spin[0] - spin[1] * spin[1] -
                       spin[2] * spin[2]);
    Directions scaled = dx;
    for (auto& v : scaled) {
      for (auto& y : v) {
        y *= m;
      }
    }
    for (double r : {horizon - 1.e-5, horizon + 1.e-5, 1.e4}) {
      const auto& c = hole.center;
      check_kerr(hole,
                 X{{c[0] + m * r, c[1] + m * spin[2], c[2] - m * spin[1]}}, p,
                 scaled, q);
    }
  }
  for (double e : {-1.e-8, 0., 1.e-8}) {
    const Hole extremal{1., {{0., 0., 1.}}, {}};
    check_kerr(extremal, X{{0., 0., 1. + e}}, p, dx, q);
    check_kerr(extremal, X{{1. + e, 1., 1.}}, p, dx, q);
  }
}
