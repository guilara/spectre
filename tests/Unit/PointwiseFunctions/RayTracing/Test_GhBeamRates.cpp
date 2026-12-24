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

#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/ExtrinsicCurvature.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfLapse.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/SpatialDerivOfShift.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicEquation.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "PointwiseFunctions/RayTracing/DirectionalKerrSchild.hpp"
#include "PointwiseFunctions/RayTracing/GhBeamRates.hpp"
#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

namespace {
using Fields = ray_tracing::GhFields<double>;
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

Fields displaced(const Fields& f, const double h, const Fields& d) {
  return {add(f.spacetime_metric, h, d.spacetime_metric), add(f.phi, h, d.phi),
          add(f.pi, h, d.pi)};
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

// Independent map via the full spacetime inverse and GR/GH helpers.
Rates supplied_reference(const Fields& s, const P& p) {
  const auto u = determinant_and_inverse(s.spacetime_metric).second;
  const double a = 1. / std::sqrt(-u.get(0, 0));
  const Scalar<double> lapse(a);
  tnsr::A<double, 3> normal{};
  X b{};
  tnsr::II<double, 3> m{};
  tnsr::ijj<double, 3> dg{};
  for (size_t i = 0; i < 4; ++i) {
    normal.get(i) = -a * u.get(0, i);
  }
  for (size_t i = 0; i < 3; ++i) {
    b.get(i) = -a * normal.get(i + 1);
    for (size_t j = 0; j < 3; ++j) {
      m.get(i, j) = u.get(i + 1, j + 1) + normal.get(i + 1) * normal.get(j + 1);
      for (size_t k = j; k < 3; ++k) {
        dg.get(i, j, k) = s.phi.get(i, j + 1, k + 1);
      }
    }
  }
  return reference(p, lapse, gh::spatial_deriv_of_lapse(lapse, normal, s.phi),
                   b, gh::spatial_deriv_of_shift(lapse, u, normal, s.phi), m,
                   dg, gh::extrinsic_curvature(normal, s.pi, s.phi));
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
  const auto s = directional_gh_fields(hole, x, dx).value();
  const auto beam = gh_beam_rates(s, p, q).value();
  using Solution = gr::Solutions::KerrSchild;
  using L = gr::Tags::Lapse<double>;
  using B = gr::Tags::Shift<double, 3>;
  using M = gr::Tags::InverseSpatialMetric<double, 3>;
  using K = gr::Tags::ExtrinsicCurvature<double, 3>;
  using DL = Solution::DerivLapse<double>;
  using DB = Solution::DerivShift<double>;
  using DG = Solution::DerivSpatialMetric<double>;
  const Solution solution(hole.mass, hole.dimensionless_spin, hole.center);
  check_rates(beam, hole.mass == 0. ? 1. : hole.mass, [&](size_t a, double h) {
    const auto vars = solution.variables(add(x, h, gsl::at(dx, a)), 0.,
                                         tmpl::list<L, B, M, K, DL, DB, DG>{});
    return reference(add(p, h, gsl::at(q, a)), get<L>(vars), get<DL>(vars),
                     get<B>(vars), get<DB>(vars), get<M>(vars), get<DG>(vars),
                     get<K>(vars));
  });
}

Fields zero() {
  return {tnsr::aa<double, 3>(0.), tnsr::iaa<double, 3>(0.),
          tnsr::aa<double, 3>(0.)};
}

// g = a^2 h, h has unit lapse and constant shift. At t=0,
// a=2+z+t(.3+.4z), z=c.x. P=2(b.c-.3-.4z)h.
Fields dynamic_fields(const double z, const bool variation) {
  const X c{{.1, -.2, .05}};
  const X b{{.25, .1, -.2}};
  double bc = 0.;
  auto h = zero().spacetime_metric;
  h.get(0, 0) = -1.;
  for (size_t i = 0; i < 3; ++i) {
    bc += b.get(i) * c.get(i);
    h.get(0, 0) += b.get(i) * b.get(i);
    h.get(0, i + 1) = b.get(i);
    h.get(i + 1, i + 1) = 1.;
  }
  const double a = 2. + z;
  auto s = zero();
  for (size_t j = 0; j < 4; ++j) {
    for (size_t k = j; k < 4; ++k) {
      s.spacetime_metric.get(j, k) = (variation ? 2. * a : a * a) * h.get(j, k);
      s.pi.get(j, k) = 2. * (variation ? -.4 : bc - .3 - .4 * z) * h.get(j, k);
      for (size_t i = 0; i < 3; ++i) {
        s.phi.get(i, j, k) = 2. * (variation ? 1. : a) * c.get(i) * h.get(j, k);
      }
    }
  }
  return s;
}

void check_dynamic() {
  const P p{{2., 0., 0.}};
  const Seeds q{{P{{1., .7, .3}}, P{{0., 1., 0.}}}};
  Sample s{dynamic_fields(0., false),
           std::array{dynamic_fields(0., true), zero()}};
  const auto f = gh_beam_rates(s, p, q).value();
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
  // Break both integrability conditions while keeping the center fixed.
  auto& columns = std::get<0>(s.derivatives);
  columns[0].spacetime_metric.get(0, 1) += .7;
  columns[0].phi.get(1, 0, 0) -= .6;
  columns[1].pi.get(1, 1) = .9;
  const auto inconsistent = gh_beam_rates(s, p, q).value();
  check_rates(inconsistent, 1., [&](size_t a, double h) {
    return supplied_reference(displaced(s.center, h, gsl::at(columns, a)),
                              add(p, h, gsl::at(q, a)));
  });
  for (size_t i = 0; i < 7; ++i) {
    CHECK(slot(inconsistent.center, i) == slot(f.center, i));
  }
  const auto& d = std::get<0>(inconsistent.derivatives);
  CHECK(std::abs(d[0].position.get(0) -
                 std::get<0>(f.derivatives)[0].position.get(0)) > .1);
  auto stationary = s;
  // At z=0, setting dt g to zero gives P = 2 (b.c) h.
  stationary.center.pi = zero().pi;
  for (size_t i = 0; i < stationary.center.pi.size(); ++i) {
    stationary.center.pi[i] = -.0025 * s.center.spacetime_metric[i];
  }
  CHECK(std::abs(gh_beam_rates(stationary, p, q)->center.log_energy -
                 f.center.log_energy) > .1);
  for (size_t i = 0; i < 4; ++i) {
    s.center.pi.get(0, i) = 14.;
    columns[1].pi.get(0, i) = -9.;
  }
  const auto unused = gh_beam_rates(s, p, q).value();
  for (size_t i = 0; i < 7; ++i) {
    CHECK(slot(unused.center, i) == slot(f.center, i));
    CHECK(slot(std::get<0>(unused.derivatives)[1], i) == slot(d[1], i));
  }
}

void check_seeds(const P& p, const Seeds& q) {
  const auto ds = dynamic_fields(0., true);
  const auto base = dynamic_fields(0., false);
  const auto run = [&](double a, double b) {
    const Sample s{
        base, std::array{displaced(zero(), a, ds), displaced(zero(), b, ds)}};
    const Seeds seeds{{add(P(0.), b, q[0]), add(P(0.), a, q[0])}};
    return std::get<0>(gh_beam_rates(s, p, seeds).value().derivatives);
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
    s.spacetime_metric.get(0, 0) = -1.;
    for (size_t i = 1; i < 4; ++i) {
      s.spacetime_metric.get(i, i) = a * a;
      s.pi.get(i, i) = -2. * a * expansion;
    }
    const Sample sample{s, std::array{zero(), zero()}};
    const auto f = gh_beam_rates(sample, p, q).value();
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
  const auto center = gh_geodesic_rates(s.center, p).value();
  const auto failed = [&](const Seeds& seeds, Failure reason) {
    const int rounding = std::fegetround();
#if defined(__GLIBC__)
    const int mask = fegetexcept();
#endif
    const auto result = gh_beam_rates(s, p, seeds).value();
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
  column.pi.get(1, 1) = std::numeric_limits<double>::quiet_NaN();
  failed(q, Failure::InvalidSeed);
  column.pi.get(1, 1) = std::numeric_limits<double>::max();
  failed(q, Failure::Unavailable);
  column = zero();
  s.center.spacetime_metric.get(1, 1) = 0.;
  CHECK_FALSE(gh_beam_rates(s, p, q).has_value());
  s.derivatives = Failure::InvalidSeed;
  CHECK_FALSE(gh_beam_rates(s, p, q).has_value());
}

void check_covariance(const P& p, const Seeds& q, const Directions& dx) {
  const Hole hole{1., {{.3, -.4, .5}}, {}};
  const X x{{1., -2., 3.}};
  const auto f =
      gh_beam_rates(directional_gh_fields(hole, x, dx).value(), p, q).value();
  const auto rotate = [](auto v, double scale) {
    return decltype(v){{scale * v.get(2), scale * v.get(0), scale * v.get(1)}};
  };
  const Hole other{3., {{.5, .3, -.4}}, {}};
  const Directions moved{{rotate(dx[0], 3.), rotate(dx[1], 3.)}};
  const Seeds seeds{{rotate(q[0], 1.), rotate(q[1], 1.)}};
  const auto g =
      gh_beam_rates(directional_gh_fields(other, rotate(x, 3.), moved).value(),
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
SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.GhBeamRates",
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
