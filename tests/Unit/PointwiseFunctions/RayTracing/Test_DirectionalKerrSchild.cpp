// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <variant>

#include "DataStructures/DataBox/Prefixes.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/TaggedTuple.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/Phi.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeneralizedHarmonic/Pi.hpp"
#include "PointwiseFunctions/GeneralRelativity/SpacetimeMetric.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "PointwiseFunctions/RayTracing/DirectionalKerrSchild.hpp"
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
using K = gr::Tags::ExtrinsicCurvature<DataVector, 3>;
using Inverse = gr::Tags::InverseSpatialMetric<DataVector, 3>;
using Directions = ray_tracing::SpatialDirections;
using Failure = ray_tracing::DirectionalFailure;
template <typename T>
using Values = std::array<T, 120>;

// Compare every independent component. Optionally undo a cyclic rotation
// on every free spatial index, keeping spacetime index zero fixed.
template <typename T>
Values<T> pack(const ray_tracing::GhFields<T>& g,
               const ray_tracing::ThreePlusOneFields<T>& f,
               const bool rotated = false) {
  Values<T> result{};
  size_t slot = 0;
  const auto add = [&](const auto& tensor, const size_t spatial_start = 0) {
    for (size_t i = 0; i < tensor.size(); ++i) {
      auto indices = tensor.get_tensor_index(i);
      if (rotated) {
        for (size_t j = 0; j < indices.size(); ++j) {
          auto& index = gsl::at(indices, j);
          if (j < spatial_start) {
            index = (index + 1) % 3;
          } else if (index != 0) {
            index = 1 + index % 3;
          }
        }
      }
      gsl::at(result, slot++) = tensor.get(indices);
    }
  };
  add(g.spacetime_metric);
  add(g.pi);
  add(g.phi, 1);
  gsl::at(result, slot++) = f.lapse;
  add(f.shift, 1);
  add(f.spatial_metric, 2);
  add(f.inverse_spatial_metric, 2);
  add(f.deriv_lapse, 1);
  add(f.deriv_shift, 2);
  add(f.deriv_spatial_metric, 3);
  add(f.deriv_inverse_spatial_metric, 3);
  add(f.extrinsic_curvature, 2);
  REQUIRE(slot == result.size());
  return result;
}

Values<DataVector> reference(const Hole& hole,
                             const tnsr::I<DataVector, 3>& x) {
  const Solution solution(hole.mass, hole.dimensionless_spin, hole.center);
  const auto ref = solution.variables(
      x, 0.,
      tmpl::list<Lapse, Shift, Metric, DLapse, DShift, DMetric, Inverse, K,
                 Tags::dt<Lapse>, Tags::dt<Shift>, Tags::dt<Metric>>{});
  const auto phi =
      gh::phi(get<Lapse>(ref), get<DLapse>(ref), get<Shift>(ref),
              get<DShift>(ref), get<Metric>(ref), get<DMetric>(ref));
  const ray_tracing::GhFields<DataVector> g{
      gr::spacetime_metric(get<Lapse>(ref), get<Shift>(ref), get<Metric>(ref)),
      phi,
      gh::pi(get<Lapse>(ref), get<Tags::dt<Lapse>>(ref), get<Shift>(ref),
             get<Tags::dt<Shift>>(ref), get<Metric>(ref),
             get<Tags::dt<Metric>>(ref), phi)};
  const auto& m = get<Inverse>(ref);
  tnsr::iJJ<DataVector, 3> dm(x.get(0).size(), 0.);
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      for (size_t k = j; k < 3; ++k) {
        for (size_t l = 0; l < 3; ++l) {
          for (size_t n = 0; n < 3; ++n) {
            dm.get(i, j, k) -=
                m.get(j, l) * get<DMetric>(ref).get(i, l, n) * m.get(n, k);
          }
        }
      }
    }
  }
  return pack(g, {get(get<Lapse>(ref)), get<Shift>(ref), get<Metric>(ref), m,
                  get<DLapse>(ref), get<DShift>(ref), get<DMetric>(ref), dm,
                  get<K>(ref)});
}

double scale(const size_t slot, const double length) {
  return (slot >= 10 and slot < 50) or slot >= 66 ? length : 1.;
}

void close(const double value, const double expected, const double units = 1.) {
  CAPTURE(value, expected, units);
  CHECK(std::abs(value - expected) * units <=
        2.e-11 * std::max(1., std::abs(expected) * units));
}

std::array<Values<double>, 3> evaluate(const Hole& hole, const Position& x,
                                       const Directions& seeds,
                                       const bool rotated = false) {
  const auto g = directional_gh_fields(hole, x, seeds);
  const auto f = directional_three_plus_one_fields(hole, x, seeds);
  REQUIRE(g.has_value());
  REQUIRE(f.has_value());
  REQUIRE(g->derivatives.index() == 0);
  REQUIRE(f->derivatives.index() == 0);
  const auto& dg = std::get<0>(g->derivatives);
  const auto& df = std::get<0>(f->derivatives);
  return {{pack(g->center, f->center, rotated), pack(dg[0], df[0], rotated),
           pack(dg[1], df[1], rotated)}};
}

void check_sample(const Hole& hole, const Position& x,
                  const Directions& seeds) {
  CAPTURE(hole.mass, hole.dimensionless_spin, x, seeds);
  const double length = hole.mass == 0. ? 1. : hole.mass;
  const auto result = evaluate(hole, x, seeds);
  const auto ordinary = hole.point(x).value();
  const auto values =
      pack(ordinary.gh_fields(), ordinary.three_plus_one_fields());
  // One reference batch includes the center and the four sides per step
  // and direction. The maximum coordinate perturbation is 0.016 lengths.
  constexpr std::array steps{.008, .004, .002, .001, .0005};
  tnsr::I<DataVector, 3> coords(1 + 8 * steps.size());
  for (size_t i = 0; i < 3; ++i) {
    coords.get(i)[0] = x.get(i);
  }
  size_t index = 1;
  std::array<double, 2> factors{};
  for (size_t a = 0; a < 2; ++a) {
    const auto& w = gsl::at(seeds, a);
    const double norm =
        std::max({std::abs(w.get(0)), std::abs(w.get(1)), std::abs(w.get(2))});
    gsl::at(factors, a) = norm == 0. ? 1. : length / norm;
    for (const double step : steps) {
      for (const double side : {-2., -1., 1., 2.}) {
        for (size_t i = 0; i < 3; ++i) {
          coords.get(i)[index] =
              x.get(i) + step * side * gsl::at(factors, a) * w.get(i);
        }
        ++index;
      }
    }
  }
  const auto truth = reference(hole, coords);
  for (size_t slot = 0; slot < values.size(); ++slot) {
    const double units = scale(slot, length);
    const auto& ref = gsl::at(truth, slot);
    close(gsl::at(result[0], slot), gsl::at(values, slot), units);
    close(gsl::at(result[0], slot), ref[0], units);
    for (size_t a = 0; a < 2; ++a) {
      const double slope = gsl::at(gsl::at(result, a + 1), slot);
      for (size_t h = 0; h < steps.size(); ++h) {
        const size_t k = 1 + 4 * (steps.size() * a + h);
        const double fd =
            ((ref[k] - ref[k + 3]) + 8. * (ref[k + 2] - ref[k + 1])) /
            (12. * gsl::at(steps, h) * gsl::at(factors, a));
        const double error =
            std::abs(slope - fd) * units / std::max(1., std::abs(fd) * units);
        CAPTURE(slot, a, h, slope, fd);
        CHECK(error < 2.e-8 + 0.02 * std::pow(gsl::at(steps, h) / .008, 4));
        if (h + 1 == steps.size()) {
          CHECK(error < 2.e-8);
        }
      }
    }
  }
  // Stationary analytic identities use the independent reference Phi.
  for (size_t a = 0; a < 2; ++a) {
    const auto& d = gsl::at(result, a + 1);
    const auto component = [&](const auto& tensor, const size_t offset,
                               const auto... indices) {
      return offset + tensor.get_storage_index(indices...);
    };
    const auto g = ordinary.gh_fields();
    const auto f = ordinary.three_plus_one_fields();
    for (size_t i = 0; i < 4; ++i) {
      for (size_t j = i; j < 4; ++j) {
        double dg = 0.;
        const auto p = component(g.pi, 10, i, j);
        double dp = -gsl::at(d, 50) * gsl::at(truth, p)[0];
        for (size_t k = 0; k < 3; ++k) {
          const auto phi = component(g.phi, 20, k, i, j);
          dg += gsl::at(seeds, a).get(k) * gsl::at(truth, phi)[0];
          dp += gsl::at(d, 51 + k) * gsl::at(truth, phi)[0] +
                gsl::at(truth, 51 + k)[0] * gsl::at(d, phi);
        }
        close(gsl::at(d, p - 10), dg);
        close(gsl::at(d, p), dp / truth[50][0], length);
      }
    }
    for (size_t i = 0; i < 3; ++i) {
      for (size_t j = 0; j < 3; ++j) {
        double sum = 0.;
        for (size_t k = 0; k < 3; ++k) {
          const auto u = component(f.spatial_metric, 54, i, k);
          const auto v = component(f.inverse_spatial_metric, 60, k, j);
          sum += gsl::at(d, u) * gsl::at(truth, v)[0] +
                 gsl::at(truth, u)[0] * gsl::at(d, v);
        }
        close(sum, 0.);
      }
    }
  }
}

void check_symmetry(const Hole& hole, const Position& x) {
  const Position ex{{1., 0., 0.}}, ey{{0., 1., 0.}}, ez{{0., 0., 1.}};
  const auto xy = directional_gh_fields(hole, x, {{ex, ey}}).value();
  const auto zx = directional_gh_fields(hole, x, {{ez, ex}}).value();
  const auto& d = std::get<0>(xy.derivatives);
  const std::array gradients{d[0].phi, d[1].phi,
                             std::get<0>(zx.derivatives)[0].phi};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = i + 1; j < 3; ++j) {
      for (size_t a = 0; a < 4; ++a) {
        for (size_t b = a; b < 4; ++b) {
          close(gsl::at(gradients, i).get(j, a, b),
                gsl::at(gradients, j).get(i, a, b));
        }
      }
    }
  }
}

void check_transformations(const Directions& seeds) {
  const Hole hole{1., {{.3, -.4, .5}}, {}};
  const Position x{{1.4, -.9, 2.3}};
  const auto original = evaluate(hole, x, seeds);
  const Hole moved{3., {{.5, .3, -.4}}, {{.5, -1., .25}}};
  Position y{};
  Directions rotated{}, scaled{};
  for (size_t i = 0; i < 3; ++i) {
    const size_t j = (i + 1) % 3;
    y.get(j) = 3. * x.get(i) + gsl::at(moved.center, j);
    for (size_t a = 0; a < 2; ++a) {
      gsl::at(rotated, a).get(j) = gsl::at(seeds, a).get(i);
      gsl::at(scaled, a).get(j) = 3. * gsl::at(seeds, a).get(i);
    }
  }
  const auto fixed = evaluate(moved, y, rotated, true);
  const auto transformed = evaluate(moved, y, scaled, true);
  for (size_t i = 0; i < 120; ++i) {
    for (size_t a = 0; a < 3; ++a) {
      close(gsl::at(gsl::at(original, a), i),
            scale(i, 3.) * gsl::at(gsl::at(transformed, a), i));
      close(gsl::at(gsl::at(original, a), i),
            scale(i, 3.) * (a == 0 ? 1. : 3.) * gsl::at(gsl::at(fixed, a), i));
    }
  }
  for (const auto& factors :
       std::array<std::array<double, 4>, 5>{{{{0., 1., 1., 0.}},
                                             {{0., 0., 1., 0.}},
                                             {{1., 0., -1., 0.}},
                                             {{1., 0., 1., 1.e-12}},
                                             {{1.e-6, 0., 0., 1.e4}}}}) {
    Directions combined{};
    for (size_t i = 0; i < 3; ++i) {
      combined[0].get(i) =
          factors[0] * seeds[0].get(i) + factors[1] * seeds[1].get(i);
      combined[1].get(i) =
          factors[2] * seeds[0].get(i) + factors[3] * seeds[1].get(i);
    }
    const auto result = evaluate(hole, x, combined);
    for (size_t i = 0; i < 120; ++i) {
      const double u = gsl::at(original[1], i);
      const double v = gsl::at(original[2], i);
      close(gsl::at(result[1], i), factors[0] * u + factors[1] * v);
      close(gsl::at(result[2], i), factors[2] * u + factors[3] * v);
    }
  }
}

void check_failures() {
  const Hole hole{1., {{0., 0., 1.}}, {}};
  const Position zero{{0., 0., 0.}};
  const double inf = std::numeric_limits<double>::infinity();
  for (const double r :
       {0., .5, 1., inf, std::numeric_limits<double>::quiet_NaN()}) {
    const Position x{{r, 0., 0.}};
    CHECK_FALSE(directional_gh_fields(hole, x, {{zero, zero}}).has_value());
    CHECK_FALSE(
        directional_three_plus_one_fields(hole, x, {{zero, zero}}).has_value());
  }
  const Hole radial{1., {}, {}};
  // Even with a bad seed a singular or nonrepresentable center takes
  // precedence. At r=1e-160 the Schwarzschild gradient overflows.
  const Directions invalid{{Position{{inf, 0., 0.}}, zero}};
  for (const double r : {0., 1.e-160}) {
    const Position bad{{r, 0., 0.}};
    CHECK_FALSE(directional_gh_fields(radial, bad, invalid).has_value());
    CHECK_FALSE(
        directional_three_plus_one_fields(radial, bad, invalid).has_value());
  }
  const Position x{{.25, 0., 0.}};
  const auto ordinary = radial.point(x).value();
  const auto values =
      pack(ordinary.gh_fields(), ordinary.three_plus_one_fields());
  for (const double s : {inf, std::numeric_limits<double>::quiet_NaN(),
                         std::numeric_limits<double>::max()}) {
    const Directions seeds{{zero, Position{{s, 0., 0.}}}};
    const auto g = directional_gh_fields(radial, x, seeds);
    const auto f = directional_three_plus_one_fields(radial, x, seeds);
    REQUIRE(g.has_value());
    REQUIRE(f.has_value());
    const auto expected =
        std::isfinite(s) ? Failure::Unavailable : Failure::InvalidSeed;
    CHECK(std::get<Failure>(g->derivatives) == expected);
    CHECK(std::get<Failure>(f->derivatives) == expected);
    CHECK(pack(g->center, f->center) == values);
  }
}

void check_switches(const Directions& seeds) {
  const Hole hole{1., {{0., 0., 1.}}, {}};
  // At the pole q=0 with nonzero dot. At (1,1,1) q=dot and all
  // normalization candidates tie. Perturbations straddle each switch.
  for (const double delta : {-1.e-8, 0., 1.e-8}) {
    const double u = 1. + delta;
    const double length = std::max(u, 1.);
    const double z = 1. / length;
    const double v = u / length;
    const double q = .5 * (v * v - z * z);
    const double difference = .5 * (v * v + z * z) - z * z;
    CHECK((q == 0.) == (delta == 0.));
    CHECK((q > 0.) == (delta > 0.));
    CHECK((difference == 0.) == (delta == 0.));
    CHECK((difference > 0.) == (delta > 0.));
    check_sample(hole, Position{{0., 0., u}}, seeds);
    check_sample(hole, Position{{u, 1., 1.}}, seeds);
  }
  check_sample(hole, Position{{.3, .1, -.6}}, seeds);
  check_symmetry(hole, Position{{0., 0., 1.}});
}
}  // namespace

SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.DirectionalKerrSchild",
                  "[Unit][PointwiseFunctions]") {
  const Directions seeds{
      {Position{{.31, -.48, .82}}, Position{{-.71, .26, .39}}}};
  check_failures();
  check_switches(seeds);
  check_transformations(seeds);
  const std::array<Hole, 9> holes{
      {{0., {}, {}},
       {1., {}, {}},
       {2.5, {}, {{1., -2., .5}}},
       {1., {{0., 0., .5}}, {}},
       {1., {{0., 0., -.5}}, {}},
       {1., {{0., 0., .999}}, {}},
       {1., {{0., 0., -1.}}, {}},
       {.4, {{.3, -.4, .5}}, {{-.25, .5, 1.}}},
       {2., {{.35964, .47952, -.7992}}, {{3., -1., .25}}}}};
  for (const auto& hole : holes) {
    const double m = hole.mass == 0. ? 1. : hole.mass;
    const auto& spin = hole.dimensionless_spin;
    const double horizon =
        1. + std::sqrt(1. - (spin[0] * spin[0] + spin[1] * spin[1] +
                             spin[2] * spin[2]));
    for (const Vector& n : std::array<Vector, 4>{{{{0., 0., 1.}},
                                                  {{0., 0., -1.}},
                                                  {{1., 0., 0.}},
                                                  {{.36, .48, -.8}}}}) {
      for (const double r : {horizon - 1.e-5, horizon + 1.e-5, 1.e4}) {
        Position x{};
        for (size_t i = 0; i < 3; ++i) {
          const size_t j = (i + 1) % 3;
          const size_t k = (i + 2) % 3;
          x.get(i) = gsl::at(hole.center, i) +
                     m * (r * gsl::at(n, i) + gsl::at(spin, j) * gsl::at(n, k) -
                          gsl::at(spin, k) * gsl::at(n, j));
        }
        check_sample(hole, x, seeds);
      }
    }
  }
  const Position x{{2., 0., 0.}};
  const Position ex{{1., 0., 0.}};
  const auto flat = evaluate(holes[0], x, seeds);
  for (size_t i = 0; i < 120; ++i) {
    CHECK(gsl::at(flat[1], i) == 0.);
    CHECK(gsl::at(flat[2], i) == 0.);
  }
  check_sample(holes[1], x, {{ex, ex}});
  check_symmetry(holes[7], x);
  const auto radial = directional_gh_fields(holes[1], x, {{ex, ex}}).value();
  const auto& columns = std::get<0>(radial.derivatives);
  // g00=-1+2/r, Phi_x00=-2/r^2 and P00=-4 alpha/r^3.
  for (const auto& d : columns) {
    close(d.spacetime_metric.get(0, 0), -.5);
    close(d.phi.get(0, 0, 0), .5);
    close(d.pi.get(0, 0), .5 / std::sqrt(2.) * (1.5 - .125));
  }
}
