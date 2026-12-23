// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <utility>
#include <vector>

#include "DataStructures/DataBox/Prefixes.hpp"
#include "DataStructures/TaggedTuple.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/RayTracer.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "Utilities/GetOutput.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Math.hpp"
#include "Utilities/Serialization/CharmPupable.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/TMPL.hpp"

#include "FailureBackground.hpp"

namespace ray_tracing {
namespace {

using RayTracer_detail::StencilOptions;
using RayTracer_detail::Vars;
using SkyJacobian = std::array<std::array<double, 3>, 2>;
using Frame = ::Frame::Inertial;
using LapseTag = gr::Tags::Lapse<double>;
using DerivLapseTag = ::Tags::deriv<LapseTag, tmpl::size_t<3>, Frame>;
using ShiftTag = gr::Tags::Shift<double, 3, Frame>;
using DerivShiftTag = ::Tags::deriv<ShiftTag, tmpl::size_t<3>, Frame>;
using InvMetricTag = gr::Tags::InverseSpatialMetric<double, 3, Frame>;
using DerivInvMetricTag = ::Tags::deriv<InvMetricTag, tmpl::size_t<3>, Frame>;
using ExtrinsicCurvatureTag = gr::Tags::ExtrinsicCurvature<double, 3, Frame>;
using BackgroundVars =
    tuples::tagged_tuple_from_typelist<BackgroundSpacetime::tags>;

// Smooth field f = c + g.x + x^T H x / 2 + kappa x y z with known gradient and
// Hessian
struct PolynomialField {
  double constant = 0.0;
  std::array<double, 3> linear{};
  std::array<std::array<double, 3>, 3> quadratic{};
  double cubic = 0.0;

  double value(const std::array<double, 3>& x) const {
    double result = constant + cubic * x[0] * x[1] * x[2];
    for (size_t i = 0; i < 3; ++i) {
      result += gsl::at(linear, i) * gsl::at(x, i);
      for (size_t j = 0; j < 3; ++j) {
        result += 0.5 * gsl::at(gsl::at(quadratic, i), j) * gsl::at(x, i) *
                  gsl::at(x, j);
      }
    }
    return result;
  }

  std::array<double, 3> gradient(const std::array<double, 3>& x) const {
    std::array<double, 3> result{
        {cubic * x[1] * x[2], cubic * x[0] * x[2], cubic * x[0] * x[1]}};
    for (size_t i = 0; i < 3; ++i) {
      gsl::at(result, i) += gsl::at(linear, i);
      for (size_t j = 0; j < 3; ++j) {
        gsl::at(result, i) += gsl::at(gsl::at(quadratic, i), j) * gsl::at(x, j);
      }
    }
    return result;
  }

  std::array<std::array<double, 3>, 3> hessian(
      const std::array<double, 3>& x) const {
    auto result = quadratic;
    result[0][1] += cubic * x[2];
    result[1][0] += cubic * x[2];
    result[0][2] += cubic * x[1];
    result[2][0] += cubic * x[1];
    result[1][2] += cubic * x[0];
    result[2][1] += cubic * x[0];
    return result;
  }
};

using VectorFields = std::array<PolynomialField, 3>;
using SymmetricFields = std::array<std::array<PolynomialField, 3>, 3>;

// Smooth background with nonconstant lapse, shift, inverse spatial metric and
// extrinsic curvature whose derivatives are known analytically. It need not
// satisfy the Einstein equations to test the rates.
class SmoothBackground : public BackgroundSpacetime {
 public:
  SmoothBackground() = default;
  explicit SmoothBackground(CkMigrateMessage* msg) : BackgroundSpacetime(msg) {}
  SmoothBackground(PolynomialField lapse, VectorFields shift,
                   SymmetricFields inv_spatial_metric,
                   SymmetricFields extrinsic_curvature)
      : lapse_field(std::move(lapse)),
        shift_fields(std::move(shift)),
        inv_metric_fields(std::move(inv_spatial_metric)),
        extrinsic_curvature_fields(std::move(extrinsic_curvature)) {}

  auto get_clone() const -> std::unique_ptr<BackgroundSpacetime> override {
    return std::make_unique<SmoothBackground>(lapse_field, shift_fields,
                                              inv_metric_fields,
                                              extrinsic_curvature_fields);
  }

  // clang-tidy: internal charm++ warnings
  WRAPPED_PUPable_decl_base_template(BackgroundSpacetime,  // NOLINT
                                     SmoothBackground);
  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p) override { BackgroundSpacetime::pup(p); }

  std::optional<BackgroundVars> variables(
      const tnsr::I<double, 3, Frame>& x, const double /*t*/,
      const std::optional<gsl::not_null<std::vector<size_t>*>> /*block_order*/
      = std::nullopt) const override {
    const std::array<double, 3> position{{get<0>(x), get<1>(x), get<2>(x)}};
    BackgroundVars result{};
    get(get<LapseTag>(result)) = lapse_field.value(position);
    const auto lapse_gradient = lapse_field.gradient(position);
    for (size_t i = 0; i < 3; ++i) {
      get<DerivLapseTag>(result).get(i) = gsl::at(lapse_gradient, i);
      const auto& shift_field = gsl::at(shift_fields, i);
      get<ShiftTag>(result).get(i) = shift_field.value(position);
      const auto shift_gradient = shift_field.gradient(position);
      for (size_t m = 0; m < 3; ++m) {
        get<DerivShiftTag>(result).get(m, i) = gsl::at(shift_gradient, m);
      }
      for (size_t j = i; j < 3; ++j) {
        const auto& inv_metric_field =
            gsl::at(gsl::at(inv_metric_fields, i), j);
        get<InvMetricTag>(result).get(i, j) = inv_metric_field.value(position);
        const auto inv_metric_gradient = inv_metric_field.gradient(position);
        for (size_t m = 0; m < 3; ++m) {
          get<DerivInvMetricTag>(result).get(m, i, j) =
              gsl::at(inv_metric_gradient, m);
        }
        get<ExtrinsicCurvatureTag>(result).get(i, j) =
            gsl::at(gsl::at(extrinsic_curvature_fields, i), j).value(position);
      }
    }
    return result;
  }

  PolynomialField lapse_field{};
  VectorFields shift_fields{};
  SymmetricFields inv_metric_fields{};
  SymmetricFields extrinsic_curvature_fields{};
};

PUP::able::PUP_ID SmoothBackground::my_PUP_ID = 0;  // NOLINT

// Flat spacetime that is not available in a box, to test missing data
class MaskedMinkowski : public BackgroundSpacetime {
 public:
  MaskedMinkowski() = default;
  explicit MaskedMinkowski(CkMigrateMessage* msg) : BackgroundSpacetime(msg) {}
  MaskedMinkowski(const std::array<double, 3>& lower_bounds,
                  const std::array<double, 3>& upper_bounds)
      : lower(lower_bounds), upper(upper_bounds) {}

  auto get_clone() const -> std::unique_ptr<BackgroundSpacetime> override {
    return std::make_unique<MaskedMinkowski>(lower, upper);
  }

  // clang-tidy: internal charm++ warnings
  WRAPPED_PUPable_decl_base_template(BackgroundSpacetime,  // NOLINT
                                     MaskedMinkowski);
  // NOLINTNEXTLINE(google-runtime-references)
  void pup(PUP::er& p) override { BackgroundSpacetime::pup(p); }

  std::optional<BackgroundVars> variables(
      const tnsr::I<double, 3, Frame>& x, const double /*t*/,
      const std::optional<gsl::not_null<std::vector<size_t>*>> /*block_order*/
      = std::nullopt) const override {
    bool masked = true;
    for (size_t i = 0; i < 3; ++i) {
      masked = masked and x.get(i) >= gsl::at(lower, i) and
               x.get(i) <= gsl::at(upper, i);
    }
    if (masked) {
      return std::nullopt;
    }
    BackgroundVars result{};
    get(get<LapseTag>(result)) = 1.0;
    get<DerivLapseTag>(result) = tnsr::i<double, 3, Frame>(0.0);
    get<ShiftTag>(result) = tnsr::I<double, 3, Frame>(0.0);
    get<DerivShiftTag>(result) = tnsr::iJ<double, 3, Frame>(0.0);
    get<InvMetricTag>(result) = tnsr::II<double, 3, Frame>(0.0);
    for (size_t i = 0; i < 3; ++i) {
      get<InvMetricTag>(result).get(i, i) = 1.0;
    }
    get<DerivInvMetricTag>(result) = tnsr::iJJ<double, 3, Frame>(0.0);
    get<ExtrinsicCurvatureTag>(result) = tnsr::ii<double, 3, Frame>(0.0);
    return result;
  }

  std::array<double, 3> lower{};
  std::array<double, 3> upper{};
};

PUP::able::PUP_ID MaskedMinkowski::my_PUP_ID = 0;  // NOLINT

template <typename Generator>
PolynomialField random_field(const gsl::not_null<Generator*> generator,
                             const double constant, const double amplitude) {
  std::uniform_real_distribution<double> distribution(-amplitude, amplitude);
  PolynomialField field{};
  field.constant = constant;
  for (size_t i = 0; i < 3; ++i) {
    gsl::at(field.linear, i) = distribution(*generator);
    for (size_t j = 0; j <= i; ++j) {
      gsl::at(gsl::at(field.quadratic, i), j) = distribution(*generator);
      gsl::at(gsl::at(field.quadratic, j), i) =
          gsl::at(gsl::at(field.quadratic, i), j);
    }
  }
  field.cubic = distribution(*generator);
  return field;
}

template <typename Generator>
SmoothBackground random_smooth_background(
    const gsl::not_null<Generator*> generator) {
  std::uniform_real_distribution<double> distribution(-0.1, 0.1);
  VectorFields shift{};
  SymmetricFields inv_spatial_metric{};
  SymmetricFields extrinsic_curvature{};
  for (size_t i = 0; i < 3; ++i) {
    gsl::at(shift, i) = random_field(generator, distribution(*generator), 0.1);
    for (size_t j = 0; j <= i; ++j) {
      // Close to the identity, so positive definite near the origin
      gsl::at(gsl::at(inv_spatial_metric, i), j) = random_field(
          generator, i == j ? 1.0 : 0.5 * distribution(*generator), 0.1);
      gsl::at(gsl::at(inv_spatial_metric, j), i) =
          gsl::at(gsl::at(inv_spatial_metric, i), j);
      gsl::at(gsl::at(extrinsic_curvature, i), j) =
          random_field(generator, distribution(*generator), 0.1);
      gsl::at(gsl::at(extrinsic_curvature, j), i) =
          gsl::at(gsl::at(extrinsic_curvature, i), j);
    }
  }
  return SmoothBackground{random_field(generator, 1.0, 0.1), std::move(shift),
                          std::move(inv_spatial_metric),
                          std::move(extrinsic_curvature)};
}

std::array<double, 3> part(const std::array<double, 7>& entries,
                           const size_t offset) {
  return {{gsl::at(entries, offset), gsl::at(entries, offset + 1),
           gsl::at(entries, offset + 2)}};
}

// Independent oracle: the central rates of the seven-state ray
Vars oracle_center_rates(const SmoothBackground& background,
                         const Vars& state) {
  const auto x = part(state, 0);
  const auto pi = part(state, 3);
  const double lapse = background.lapse_field.value(x);
  const auto lapse_gradient = background.lapse_field.gradient(x);
  // v^i = G^ij Pi_j
  std::array<double, 3> v{};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      gsl::at(v, i) +=
          gsl::at(gsl::at(background.inv_metric_fields, i), j).value(x) *
          gsl::at(pi, j);
    }
  }
  double k_vv = 0.0;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      k_vv += gsl::at(gsl::at(background.extrinsic_curvature_fields, i), j)
                  .value(x) *
              gsl::at(v, i) * gsl::at(v, j);
    }
  }
  const double dt_log_energy = lapse * k_vv - dot(v, lapse_gradient);
  Vars result{};
  for (size_t i = 0; i < 3; ++i) {
    gsl::at(result, i) =
        lapse * gsl::at(v, i) - gsl::at(background.shift_fields, i).value(x);
    double dt_pi = -gsl::at(lapse_gradient, i) - gsl::at(pi, i) * dt_log_energy;
    for (size_t j = 0; j < 3; ++j) {
      dt_pi += gsl::at(pi, j) *
               gsl::at(gsl::at(background.shift_fields, j).gradient(x), i);
      for (size_t k = 0; k < 3; ++k) {
        dt_pi -= 0.5 * lapse * gsl::at(pi, j) * gsl::at(pi, k) *
                 gsl::at(gsl::at(gsl::at(background.inv_metric_fields, j), k)
                             .gradient(x),
                         i);
      }
    }
    gsl::at(result, 3 + i) = dt_pi;
  }
  result[6] = dt_log_energy;
  return result;
}

// Independent oracle: the analytic rates of a column W = (X, Q, U), in storage
// order (dX/dt, dQ/dt, dU/dt)
Vars oracle_column_rates(const SmoothBackground& background, const Vars& state,
                         const Vars& column) {
  const auto x = part(state, 0);
  const auto pi = part(state, 3);
  const auto position_variation = part(column, 0);
  const auto momentum_variation = part(column, 3);
  // delta f = X^m d_m f and delta(d_i f) = X^m d_m d_i f
  const auto variation = [&position_variation,
                          &x](const PolynomialField& field) {
    return dot(position_variation, field.gradient(x));
  };
  const auto gradient_variation = [&position_variation,
                                   &x](const PolynomialField& field) {
    const auto hessian = field.hessian(x);
    std::array<double, 3> result{};
    for (size_t i = 0; i < 3; ++i) {
      for (size_t m = 0; m < 3; ++m) {
        gsl::at(result, i) +=
            gsl::at(position_variation, m) * gsl::at(gsl::at(hessian, m), i);
      }
    }
    return result;
  };
  const auto inv_metric = [&background](const size_t i, const size_t j) {
    return gsl::at(gsl::at(background.inv_metric_fields, i), j);
  };
  const auto extrinsic_curvature = [&background](const size_t i,
                                                 const size_t j) {
    return gsl::at(gsl::at(background.extrinsic_curvature_fields, i), j);
  };
  const double lapse = background.lapse_field.value(x);
  const auto lapse_gradient = background.lapse_field.gradient(x);
  const double lapse_variation = variation(background.lapse_field);
  const auto lapse_gradient_variation =
      gradient_variation(background.lapse_field);
  std::array<double, 3> v{};
  std::array<double, 3> v_variation{};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      gsl::at(v, i) += inv_metric(i, j).value(x) * gsl::at(pi, j);
      gsl::at(v_variation, i) +=
          variation(inv_metric(i, j)) * gsl::at(pi, j) +
          inv_metric(i, j).value(x) * gsl::at(momentum_variation, j);
    }
  }
  double k_vv = 0.0;
  double k_variation_vv = 0.0;
  double k_v_v_variation = 0.0;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      k_vv +=
          extrinsic_curvature(i, j).value(x) * gsl::at(v, i) * gsl::at(v, j);
      k_variation_vv +=
          variation(extrinsic_curvature(i, j)) * gsl::at(v, i) * gsl::at(v, j);
      k_v_v_variation += extrinsic_curvature(i, j).value(x) * gsl::at(v, i) *
                         gsl::at(v_variation, j);
    }
  }
  const double dt_log_energy = lapse * k_vv - dot(v, lapse_gradient);
  const double dt_log_energy_variation =
      lapse_variation * k_vv + lapse * k_variation_vv +
      2.0 * lapse * k_v_v_variation - dot(v_variation, lapse_gradient) -
      dot(v, lapse_gradient_variation);
  Vars result{};
  for (size_t i = 0; i < 3; ++i) {
    gsl::at(result, i) = lapse_variation * gsl::at(v, i) +
                         lapse * gsl::at(v_variation, i) -
                         variation(gsl::at(background.shift_fields, i));
    double dt_q = -gsl::at(lapse_gradient_variation, i) -
                  gsl::at(momentum_variation, i) * dt_log_energy -
                  gsl::at(pi, i) * dt_log_energy_variation;
    for (size_t j = 0; j < 3; ++j) {
      const auto& shift_field = gsl::at(background.shift_fields, j);
      dt_q +=
          gsl::at(momentum_variation, j) * gsl::at(shift_field.gradient(x), i) +
          gsl::at(pi, j) * gsl::at(gradient_variation(shift_field), i);
      for (size_t k = 0; k < 3; ++k) {
        const double d_inv_metric = gsl::at(inv_metric(j, k).gradient(x), i);
        const double d_inv_metric_variation =
            gsl::at(gradient_variation(inv_metric(j, k)), i);
        dt_q -= 0.5 * lapse_variation * gsl::at(pi, j) * gsl::at(pi, k) *
                    d_inv_metric +
                lapse * gsl::at(momentum_variation, j) * gsl::at(pi, k) *
                    d_inv_metric +
                0.5 * lapse * gsl::at(pi, j) * gsl::at(pi, k) *
                    d_inv_metric_variation;
      }
    }
    gsl::at(result, 3 + i) = dt_q;
  }
  result[6] = dt_log_energy_variation;
  return result;
}

double max_abs_difference(const Vars& lhs, const Vars& rhs) {
  double result = 0.0;
  for (size_t r = 0; r < lhs.size(); ++r) {
    result = std::max(result, abs(gsl::at(lhs, r) - gsl::at(rhs, r)));
  }
  return result;
}

void test_rates_oracle() {
  INFO("Ray RHS and centered stencil agree with the analytic rates");
  MAKE_GENERATOR(generator);
  const auto background = random_smooth_background(make_not_null(&generator));
  const BackgroundSpacetime& base = background;
  std::uniform_real_distribution<double> distribution(-1.0, 1.0);
  const double length_scale = 2.0;
  const double time = 0.3;
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  const std::array<double, 4> stencil_scales{{1.e-3, 1.e-4, 1.e-5, 1.e-6}};
  // Largest error of the stencil over all samples, relative to the column size
  std::array<double, 4> max_errors{};
  const auto numerical_rates = [&base, &time, &length_scale](
                                   const Vars& state, const Vars& column,
                                   const double stencil_scale) {
    std::array<std::vector<size_t>, 2> side_block_orders{};
    const auto rates =
        RayTracer_detail::numerical_column_rates<BackgroundSpacetime>(
            base, state, column, time,
            StencilOptions{length_scale, stencil_scale, 0},
            make_not_null(&side_block_orders));
    REQUIRE(rates.has_value());
    return rates.value();
  };
  for (size_t sample = 0; sample < 20; ++sample) {
    CAPTURE(sample);
    // Points near the origin, where the inverse metric is positive definite.
    // The momentum need not be null: the rates are identities for any state.
    Vars state{};
    Vars column{};
    for (size_t r = 0; r < 7; ++r) {
      gsl::at(state, r) = (r < 3 ? 0.5 : 1.0) * distribution(generator);
      gsl::at(column, r) =
          (r < 3 ? length_scale : 1.0) * distribution(generator);
    }
    CAPTURE(state);
    CAPTURE(column);
    std::vector<size_t> block_order{};
    const auto center_rates =
        RayTracer_detail::geodesic_rhs<BackgroundSpacetime>(
            base, state, time, make_not_null(&block_order));
    REQUIRE(center_rates.has_value());
    CHECK_ITERABLE_CUSTOM_APPROX(center_rates.value(),
                                 oracle_center_rates(background, state),
                                 custom_approx);
    const auto expected = oracle_column_rates(background, state, column);
    const double column_size = std::max(
        magnitude(part(column, 0)) / length_scale, magnitude(part(column, 3)));
    for (size_t k = 0; k < stencil_scales.size(); ++k) {
      CAPTURE(gsl::at(stencil_scales, k));
      const double error =
          max_abs_difference(
              numerical_rates(state, column, gsl::at(stencil_scales, k)),
              expected) /
          column_size;
      gsl::at(max_errors, k) = std::max(gsl::at(max_errors, k), error);
      // O(eta^2) truncation, O(1e-16 / eta) roundoff
      CHECK(error < (gsl::at(stencil_scales, k) < 2.e-5 ? 1.e-8 : 1.e-4));
    }
    {
      INFO("The stencil is linear in the column");
      CHECK_ITERABLE_APPROX(numerical_rates(state, 2.0 * column, 1.e-5),
                            2.0 * numerical_rates(state, column, 1.e-5));
    }
    {
      INFO("Columns that only vary L have zero rate");
      CHECK(numerical_rates(state, Vars{}, 1.e-5) == Vars{});
      Vars energy_column{};
      energy_column[6] = 1.0;
      CHECK(numerical_rates(state, energy_column, 1.e-5) == Vars{});
    }
  }
  {
    INFO("Second-order convergence in the stencil scale");
    CAPTURE(max_errors);
    const double ratio = max_errors[0] / max_errors[1];
    CHECK(ratio > 30.0);
    CHECK(ratio < 300.0);
  }
}

Camera make_camera(const std::array<double, 3>& position,
                   const std::array<double, 3>& focus,
                   CameraProjection projection,
                   const std::array<size_t, 2>& resolution,
                   const bool center_rays, const double integration_time,
                   const std::array<double, 3>& velocity = {{0.0, 0.0, 0.0}}) {
  return Camera{position,
                focus,
                /* up */ {{0.0, 0.0, 1.0}},
                std::move(projection),
                resolution,
                center_rays,
                /* start_time */ 0.0,
                /* interval */ 0.0,
                /* num_frames */ 1,
                integration_time,
                /* only_upper_half */ false,
                velocity};
}

std::array<double, 3> spatial_part(const tnsr::A<double, 3>& vector) {
  return {{get<1>(vector), get<2>(vector), get<3>(vector)}};
}

std::array<double, 3> to_array(const tnsr::i<double, 3>& covector) {
  return {{get<0>(covector), get<1>(covector), get<2>(covector)}};
}

// max_{AB} |S_A . S_B - scale delta_AB| / scale
double metric_error(const SkyJacobian& sky_jacobian, const double scale) {
  double error = 0.0;
  for (size_t a = 0; a < 2; ++a) {
    for (size_t b = 0; b < 2; ++b) {
      error = std::max(
          error, abs(dot(gsl::at(sky_jacobian, a), gsl::at(sky_jacobian, b)) -
                     (a == b ? scale : 0.0)) /
                     scale);
    }
  }
  return error;
}

// max_A |S_A - S_ref_A| / max_A |S_ref_A|
double relative_difference(const SkyJacobian& sky_jacobian,
                           const SkyJacobian& reference) {
  double difference = 0.0;
  double norm = 0.0;
  for (size_t a = 0; a < 2; ++a) {
    difference = std::max(difference, magnitude(gsl::at(sky_jacobian, a) -
                                                gsl::at(reference, a)));
    norm = std::max(norm, magnitude(gsl::at(reference, a)));
  }
  return difference / norm;
}

bool all_nan(const SkyJacobian& sky_jacobian) {
  for (size_t a = 0; a < 2; ++a) {
    for (size_t i = 0; i < 3; ++i) {
      if (not std::isnan(gsl::at(gsl::at(sky_jacobian, a), i))) {
        return false;
      }
    }
  }
  return true;
}

// Checks every valid beam must pass
void check_light_beam(const LightBeam& beam, const double target_radius,
                      const double constraint_tolerance) {
  REQUIRE(beam.status == LightBeamStatus::Valid);
  CHECK(beam.ray_status == RayStatus::Escaped);
  CHECK_FALSE(std::isnan(beam.crossing_time));
  const Approx custom_approx = Approx::custom().epsilon(1.e-10).scale(1.0);
  const auto position = part(beam.crossing_state, 0);
  const auto momentum = part(beam.crossing_state, 3);
  CHECK(magnitude(position) == custom_approx(target_radius));
  CHECK_ITERABLE_APPROX(beam.sky_direction, -momentum / magnitude(momentum));
  for (size_t a = 0; a < 2; ++a) {
    CAPTURE(a);
    const auto& column = gsl::at(beam.columns, a);
    const auto& sphere_column = gsl::at(beam.sphere_columns, a);
    const auto& sky_column = gsl::at(beam.sky_jacobian, a);
    {
      INFO("The projected columns are tangent to the target sphere");
      CHECK(abs(dot(position, part(sphere_column, 0))) <=
            1.e-12 * target_radius *
                std::max(magnitude(part(column, 0)),
                         magnitude(part(sphere_column, 0))));
    }
    {
      INFO("The sky columns are tangent to the sky sphere");
      CHECK(abs(dot(beam.sky_direction, sky_column)) <=
            1.e-12 * magnitude(sky_column));
    }
    {
      INFO("The columns remain null");
      CHECK(abs(gsl::at(beam.null_constraint, a)) < constraint_tolerance);
    }
  }
}

LightBeamOptions make_light_beam_options(const double target_radius,
                                         const double stencil_scale) {
  LightBeamOptions beam_options{};
  beam_options.target_radius = target_radius;
  beam_options.length_scale = target_radius;
  beam_options.stencil_scale = stencil_scale;
  return beam_options;
}

TraceOptions make_trace_options(const double tolerance) {
  TraceOptions options{};
  options.abs_tol = tolerance;
  options.rel_tol = tolerance;
  return options;
}

void test_launch_variation() {
  INFO("Launch variation is the derivative of the launch momentum");
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.7}},
       /* center */ {{0., 0., 0.}}}};
  const Approx custom_approx = Approx::custom().epsilon(1.e-7).scale(1.0);
  for (const auto& velocity : std::vector<std::array<double, 3>>{
           {{0.0, 0.0, 0.0}}, {{-0.3, 0.1, 0.2}}}) {
    CAPTURE(velocity);
    auto camera = make_camera({{15.0, 4.0, 3.0}}, {{0.0, 0.0, 0.0}},
                              PerspectiveProjection{{{60.0, 60.0}}}, {{5, 5}},
                              true, 500.0, velocity);
    background_spacetime.initialize(camera.time_bounds(0));
    camera.initialize(0, background_spacetime);
    const auto background_vars =
        background_spacetime.variables(camera.position(), camera.time());
    REQUIRE(background_vars.has_value());
    const auto& inv_spatial_metric = get<InvMetricTag>(*background_vars);
    for (const auto& pixel_index :
         std::vector<std::array<double, 2>>{{{4.0, 0.0}}, {{1.3, 2.7}}}) {
      CAPTURE(pixel_index);
      const auto screen = camera.screen_direction(pixel_index);
      REQUIRE_FALSE(screen.degenerate_pole);
      const auto& direction = screen.direction;
      const auto momentum = to_array(camera.launch_momentum(direction));
      for (size_t a = 0; a < 2; ++a) {
        CAPTURE(a);
        const auto& tangent = gsl::at(screen.tangents, a);
        const auto variation =
            to_array(camera.launch_variation(direction, tangent));
        const double step = 1.e-4;
        const auto plus = to_array(camera.launch_momentum(
            (direction + step * tangent) / sqrt(1.0 + square(step))));
        const auto minus = to_array(camera.launch_momentum(
            (direction - step * tangent) / sqrt(1.0 + square(step))));
        CHECK_ITERABLE_CUSTOM_APPROX(variation, (plus - minus) / (2.0 * step),
                                     custom_approx);
        // The launched variation preserves G^ij Pi_i Pi_j = 1
        double constraint = 0.0;
        for (size_t i = 0; i < 3; ++i) {
          for (size_t j = 0; j < 3; ++j) {
            constraint += inv_spatial_metric.get(i, j) * gsl::at(momentum, i) *
                          gsl::at(variation, j);
          }
        }
        CHECK(abs(constraint) < 1.e-12);
      }
    }
  }
}

void test_flat_cameras() {
  INFO("Static and moving cameras in flat spacetime");
  WrappedGr<gr::Solutions::Minkowski<3>> background_spacetime{};
  const double target_radius = 100.0;
  const Approx custom_approx = Approx::custom().epsilon(1.e-9).scale(1.0);
  const auto options = make_trace_options(1.e-10);
  const auto beam_options = make_light_beam_options(target_radius, 1.e-5);
  BeamOptions reference_options{};
  reference_options.target_radius = target_radius;
  reference_options.angular_step = 2.e-5;
  const std::vector<std::array<double, 2>> pixel_indices{
      {{0.0, 1.0}}, {{4.0, 2.0}}, {{2.0, 1.5}}, {{1.25, 0.5}}};
  for (const auto& velocity : std::vector<std::array<double, 3>>{
           {{0.0, 0.0, 0.0}}, {{-0.6, 0.2, 0.0}}}) {
    CAPTURE(velocity);
    const bool moving = velocity[0] != 0.0;
    for (const auto& projection :
         {CameraProjection{PerspectiveProjection{{{60.0, 40.0}}}},
          CameraProjection{SphericalProjection{{{360.0, 180.0}}}}}) {
      CAPTURE(projection.index());
      auto camera = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                                projection, {{5, 4}}, true, 500.0, velocity);
      const auto beams = trace_light_beams(
          make_not_null(&background_spacetime), make_not_null(&camera),
          /* frame */ 0, pixel_indices, options, beam_options);
      const auto references = trace_reference_beams(
          make_not_null(&background_spacetime), make_not_null(&camera),
          /* frame */ 0, pixel_indices, make_trace_options(1.e-12),
          reference_options);
      REQUIRE(beams.size() == pixel_indices.size());
      REQUIRE(references.size() == pixel_indices.size());
      for (size_t p = 0; p < beams.size(); ++p) {
        CAPTURE(p);
        const auto& beam = beams[p];
        const auto& reference = references[p];
        REQUIRE(reference.status == BeamStatus::Valid);
        check_light_beam(beam, target_radius, 1.e-12);
        const double launch_energy = beam.launch_energy;
        CHECK(launch_energy ==
              approx(camera.launch_energy(beam.screen.direction)));
        CHECK(launch_energy == approx(reference.launch_energy));
        if (not moving) {
          CHECK(launch_energy == approx(1.0));
        }
        {
          INFO("Aberration is conformal: S^T S = I / E_c^2");
          CHECK(metric_error(beam.sky_jacobian, 1.0 / square(launch_energy)) <
                1.e-9);
        }
        {
          INFO("Agrees with the five-ray reference up to O(h^2)");
          CHECK_ITERABLE_CUSTOM_APPROX(beam.sky_direction,
                                       reference.sky_direction, custom_approx);
          CHECK(relative_difference(beam.sky_jacobian, reference.sky_jacobian) <
                1.e-8);
        }
        if (not moving) {
          INFO("Straight rays: S_A is the lifted camera axis");
          for (size_t a = 0; a < 2; ++a) {
            CHECK_ITERABLE_CUSTOM_APPROX(
                gsl::at(beam.sky_jacobian, a),
                spatial_part(camera.lift(gsl::at(beam.screen.tangents, a))),
                custom_approx);
          }
        }
      }
    }
  }
}

void test_kerr_convergence() {
  INFO("Convergence in Kerr spacetime");
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.7}},
       /* center */ {{0., 0., 0.}}}};
  const double target_radius = 100.0;
  auto camera =
      make_camera({{15.0, 4.0, 3.0}}, {{0.0, 0.0, 0.0}},
                  PerspectiveProjection{{{60.0, 60.0}}}, {{5, 5}}, true, 500.0);
  const auto trace_light = [&](const std::array<double, 2>& pixel_index,
                               const double stencil_scale,
                               const double tolerance) {
    const auto beams = trace_light_beams(
        make_not_null(&background_spacetime), make_not_null(&camera),
        /* frame */ 0, {pixel_index}, make_trace_options(tolerance),
        make_light_beam_options(target_radius, stencil_scale));
    REQUIRE(beams.size() == 1);
    return beams[0];
  };
  const auto trace_reference = [&](const std::array<double, 2>& pixel_index,
                                   const double step) {
    BeamOptions reference_options{};
    reference_options.target_radius = target_radius;
    reference_options.angular_step = step;
    const auto beams = trace_reference_beams(
        make_not_null(&background_spacetime), make_not_null(&camera),
        /* frame */ 0, {pixel_index}, make_trace_options(1.e-12),
        reference_options);
    REQUIRE(beams.size() == 1);
    REQUIRE(beams[0].status == BeamStatus::Valid);
    return beams[0];
  };
  const double nominal_stencil_scale = 1.e-5;
  const double nominal_tolerance = 1.e-10;
  // Corner pixels: about 33 degrees off the black hole
  for (const auto& pixel_index :
       std::vector<std::array<double, 2>>{{{4.0, 0.0}}, {{0.0, 4.0}}}) {
    CAPTURE(pixel_index);
    const auto reference = trace_reference(pixel_index, 2.e-5);
    const auto beam =
        trace_light(pixel_index, nominal_stencil_scale, nominal_tolerance);
    check_light_beam(beam, target_radius, 1.e-6);
    CHECK(beam.launch_energy == approx(reference.launch_energy));
    {
      INFO("The central ray matches the reference crossing");
      const Approx custom_approx = Approx::custom().epsilon(1.e-7).scale(1.0);
      CHECK(beam.crossing_time == custom_approx(reference.crossing_times[0]));
      CHECK_ITERABLE_CUSTOM_APPROX(part(beam.crossing_state, 0),
                                   reference.crossing_position, custom_approx);
      CHECK_ITERABLE_CUSTOM_APPROX(beam.sky_direction, reference.sky_direction,
                                   custom_approx);
    }
    {
      INFO("Lensing changes the Jacobian from its flat-space value");
      CHECK(metric_error(beam.sky_jacobian, 1.0 / square(beam.launch_energy)) >
            1.e-3);
    }
    CHECK(relative_difference(beam.sky_jacobian, reference.sky_jacobian) <
          1.e-6);
    if (pixel_index[0] != 4.0) {
      continue;
    }
    {
      INFO("Reference angular step sweep");
      for (const double step : {1.e-5, 4.e-5}) {
        CAPTURE(step);
        CHECK(relative_difference(
                  beam.sky_jacobian,
                  trace_reference(pixel_index, step).sky_jacobian) < 1.e-6);
      }
    }
    {
      INFO("Stencil scale sweep");
      for (const double stencil_scale : {1.e-4, 1.e-6}) {
        CAPTURE(stencil_scale);
        const auto swept =
            trace_light(pixel_index, stencil_scale, nominal_tolerance);
        check_light_beam(swept, target_radius, 1.e-6);
        CHECK(relative_difference(swept.sky_jacobian, reference.sky_jacobian) <
              1.e-6);
      }
    }
    {
      INFO("Solver tolerance sweep");
      for (const double tolerance : {1.e-6, 1.e-8}) {
        CAPTURE(tolerance);
        const auto swept =
            trace_light(pixel_index, nominal_stencil_scale, tolerance);
        check_light_beam(swept, target_radius, 1.e4 * tolerance);
        CHECK(relative_difference(swept.sky_jacobian, reference.sky_jacobian) <
              std::max(100.0 * tolerance, 1.e-6));
      }
    }
  }
}

void test_kerr_moving_camera() {
  INFO("Moving camera in Kerr spacetime");
  WrappedGr<gr::Solutions::KerrSchild> background_spacetime{
      {/* mass */ 1., /* spin */ {{0., 0., 0.7}},
       /* center */ {{0., 0., 0.}}}};
  const double target_radius = 100.0;
  // Moving mostly away from the black hole, so aberration tilts the corner
  // pixels away from it
  auto camera = make_camera({{15.0, 4.0, 3.0}}, {{0.0, 0.0, 0.0}},
                            PerspectiveProjection{{{60.0, 60.0}}}, {{5, 5}},
                            true, 500.0, {{0.2, -0.1, 0.1}});
  const std::vector<std::array<double, 2>> pixel_indices{{{4.0, 0.0}},
                                                         {{0.0, 4.0}}};
  const auto beams = trace_light_beams(
      make_not_null(&background_spacetime), make_not_null(&camera),
      /* frame */ 0, pixel_indices, make_trace_options(1.e-10),
      make_light_beam_options(target_radius, 1.e-5));
  BeamOptions reference_options{};
  reference_options.target_radius = target_radius;
  const auto references = trace_reference_beams(
      make_not_null(&background_spacetime), make_not_null(&camera),
      /* frame */ 0, pixel_indices, make_trace_options(1.e-12),
      reference_options);
  REQUIRE(beams.size() == 2);
  REQUIRE(references.size() == 2);
  for (size_t p = 0; p < beams.size(); ++p) {
    CAPTURE(p);
    REQUIRE(references[p].status == BeamStatus::Valid);
    check_light_beam(beams[p], target_radius, 1.e-6);
    CHECK(beams[p].launch_energy == approx(references[p].launch_energy));
    CHECK(relative_difference(beams[p].sky_jacobian,
                              references[p].sky_jacobian) < 1.e-6);
  }
}

void test_missing_data() {
  INFO("Missing background data");
  const double target_radius = 50.0;
  const double infinity = std::numeric_limits<double>::infinity();
  // Camera at the origin looking along +x. With L_* = 1 and eta = 1 the sides
  // of the stencil are offset by 1 along the camera axes, i.e. along y and z.
  auto beam_options = make_light_beam_options(target_radius, 1.0);
  beam_options.length_scale = 1.0;
  const auto options = make_trace_options(1.e-10);
  auto camera =
      make_camera({{0.0, 0.0, 0.0}}, {{10.0, 0.0, 0.0}},
                  PerspectiveProjection{{{60.0, 60.0}}}, {{3, 3}}, true, 100.0);
  // Center pixel and the two horizontal edges, about 21 degrees to the sides
  const std::vector<std::array<double, 2>> pixel_indices{
      {{1.0, 1.0}}, {{0.0, 1.0}}, {{2.0, 1.0}}};
  // Wall at y >= 0.3 beyond x = 10. The +y side of the central beam is inside
  // the wall at offsets 1 and 0.5, and outside at offset 0.25.
  MaskedMinkowski wall{{{10.0, 0.3, -infinity}},
                       {{infinity, infinity, infinity}}};
  {
    INFO("Shrinking the stencil recovers the beam");
    beam_options.max_stencil_retries = 2;
    const auto beams = trace_light_beams(
        make_not_null(&wall), make_not_null(&camera),
        /* frame */ 0, {pixel_indices[0]}, options, beam_options);
    REQUIRE(beams.size() == 1);
    check_light_beam(beams[0], target_radius, 1.e-12);
    for (size_t a = 0; a < 2; ++a) {
      CHECK_ITERABLE_APPROX(
          gsl::at(beams[0].sky_jacobian, a),
          spatial_part(camera.lift(gsl::at(beams[0].screen.tangents, a))));
    }
  }
  {
    INFO("Without enough retries only the beam is unavailable");
    beam_options.max_stencil_retries = 1;
    const auto beams =
        trace_light_beams(make_not_null(&wall), make_not_null(&camera),
                          /* frame */ 0, pixel_indices, options, beam_options);
    REQUIRE(beams.size() == 3);
    {
      INFO("The central ray of the unavailable beam is traced again alone");
      const auto& beam = beams[0];
      CHECK(beam.status == LightBeamStatus::Unavailable);
      CHECK(beam.ray_status == RayStatus::Escaped);
      CHECK(magnitude(part(beam.crossing_state, 0)) == approx(target_radius));
      CHECK_ITERABLE_APPROX(beam.sky_direction,
                            spatial_part(camera.lift(beam.screen.direction)));
      CHECK(std::isnan(beam.columns[0][0]));
      CHECK(std::isnan(beam.sphere_columns[1][3]));
      CHECK(all_nan(beam.sky_jacobian));
    }
    for (size_t p = 1; p < 3; ++p) {
      CAPTURE(p);
      const auto& beam = beams[p];
      const double y_direction =
          spatial_part(camera.lift(beam.screen.direction))[1];
      CAPTURE(y_direction);
      if (y_direction > 0.0) {
        INFO("A central ray that runs into the wall preserves its failure");
        CHECK(beam.status == LightBeamStatus::Missing);
        CHECK(beam.ray_status == RayStatus::OutsideBackground);
        CHECK(std::isnan(beam.crossing_time));
        CHECK(all_nan(beam.sky_jacobian));
      } else {
        INFO("A beam that stays away from the wall is not affected");
        check_light_beam(beam, target_radius, 1.e-12);
      }
    }
  }
  {
    INFO("Center failures are preserved");
    MaskedMinkowski tube{{{20.0, -0.1, -0.1}}, {{infinity, 0.1, 0.1}}};
    beam_options.max_stencil_retries = 4;
    const auto beams = trace_light_beams(
        make_not_null(&tube), make_not_null(&camera),
        /* frame */ 0, {pixel_indices[0]}, options, beam_options);
    REQUIRE(beams.size() == 1);
    CHECK(beams[0].status == LightBeamStatus::Missing);
    CHECK(beams[0].ray_status == RayStatus::OutsideBackground);
    CHECK(std::isnan(beams[0].crossing_time));
    CHECK(std::isnan(beams[0].crossing_state[0]));
    CHECK(all_nan(beams[0].sky_jacobian));
  }
}

void test_flags() {
  INFO("Flags and invalid inputs");
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const auto options = make_trace_options(1.e-10);
  const auto trace_one = [&flat, &options](Camera& camera,
                                           const std::array<double, 2>& index,
                                           const double target_radius) {
    const auto beams = trace_light_beams(
        make_not_null(&flat), make_not_null(&camera), /* frame */ 0, {index},
        options, make_light_beam_options(target_radius, 1.e-5));
    REQUIRE(beams.size() == 1);
    return beams[0];
  };
  {
    INFO("Rays that never cross the target sphere outward are missing");
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{60.0, 0.0, 0.0}},
                              PerspectiveProjection{{{10.0, 10.0}}}, {{3, 3}},
                              true, 100.0);
    const auto beam = trace_one(camera, {{1.0, 1.0}}, 10.0);
    CHECK(beam.status == LightBeamStatus::Missing);
    CHECK(beam.ray_status == RayStatus::TimeLimitReached);
    CHECK(std::isnan(beam.crossing_time));
    CHECK(all_nan(beam.sky_jacobian));
  }
  {
    INFO("Grazing crossings are flagged before dividing");
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{30.0, 1.0, 0.0}},
                              PerspectiveProjection{{{10.0, 10.0}}}, {{1, 1}},
                              true, 100.0);
    const auto beam = trace_one(camera, {{0.0, 0.0}}, 30.000001);
    CHECK(beam.status == LightBeamStatus::Grazing);
    CHECK(beam.ray_status == RayStatus::Escaped);
    // The equal-time columns are available, the projected ones are not
    CHECK_FALSE(std::isnan(beam.columns[0][3]));
    CHECK(std::isnan(beam.sphere_columns[0][0]));
    CHECK(all_nan(beam.sky_jacobian));
  }
  {
    INFO("Poles are flagged");
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                              SphericalProjection{{{360.0, 180.0}}}, {{5, 5}},
                              false, 500.0);
    const auto beam = trace_one(camera, {{2.0, 0.0}}, 100.0);
    CHECK(beam.status == LightBeamStatus::DegeneratePole);
    CHECK(beam.screen.degenerate_pole);
    CHECK(std::isnan(beam.launch_energy));
    CHECK(all_nan(beam.sky_jacobian));
  }
  {
    INFO("Invalid inputs are rejected");
    auto orthographic = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                                    OrthographicProjection{{{2.0, 4.0}}},
                                    {{3, 5}}, true, 100.0);
    CHECK_THROWS_WITH(trace_one(orthographic, {{1.0, 1.0}}, 100.0),
                      Catch::Matchers::ContainsSubstring("no angular beam"));
    auto camera = make_camera({{30.0, 0.0, 0.0}}, {{0.0, 0.0, 0.0}},
                              PerspectiveProjection{{{60.0, 40.0}}}, {{3, 5}},
                              true, 100.0);
    CHECK_THROWS_WITH(trace_one(camera, {{1.0, 1.0}}, 0.0),
                      Catch::Matchers::ContainsSubstring("target radius"));
    auto beam_options = make_light_beam_options(100.0, 1.e-5);
    beam_options.length_scale = 0.0;
    CHECK_THROWS_WITH(
        trace_light_beams(make_not_null(&flat), make_not_null(&camera),
                          /* frame */ 0, {{{1.0, 1.0}}}, options, beam_options),
        Catch::Matchers::ContainsSubstring("length scale"));
    beam_options = make_light_beam_options(100.0, 0.0);
    CHECK_THROWS_WITH(
        trace_light_beams(make_not_null(&flat), make_not_null(&camera),
                          /* frame */ 0, {{{1.0, 1.0}}}, options, beam_options),
        Catch::Matchers::ContainsSubstring("stencil scale"));
  }
  CHECK(get_output(LightBeamStatus::Valid) == "Valid");
  CHECK(get_output(LightBeamStatus::DegeneratePole) == "DegeneratePole");
  CHECK(get_output(LightBeamStatus::Missing) == "Missing");
  CHECK(get_output(LightBeamStatus::Ambiguous) == "Ambiguous");
  CHECK(get_output(LightBeamStatus::Grazing) == "Grazing");
  CHECK(get_output(LightBeamStatus::Unavailable) == "Unavailable");
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.WorkerFailures.Light",
                  "[Unit][ParallelAlgorithms]") {
  test::FailureBackground background{};
  auto camera =
      make_camera({{0., 0., 0.}}, {{1., 0., 0.}},
                  PerspectiveProjection{{{60., 60.}}}, {{3, 3}}, true, 100.);
  LightBeamOptions options{.target_radius = 20., .length_scale = 1.};
  const auto run = [&]() {
    return trace_light_beams(make_not_null(&background), make_not_null(&camera),
                             0, {{1., 1.}}, {}, options);
  };
  for (auto failure :
       {test::Fault::Constraint, test::Fault::Rates, test::Fault::Side}) {
    *background.fault = failure;
    *background.hits = 0;
    *background.starts = 0;
    const auto beam = run().at(0);
    CHECK(background.hits->load() == 1);
    CHECK(background.starts->load() == (failure == test::Fault::Side ? 6 : 5));
    CHECK(beam.ray_status == RayStatus::Escaped);
    CHECK(beam.status == LightBeamStatus::Unavailable);
    CHECK(beam.crossing_time == approx(-20.));
    CHECK(beam.crossing_state[0] == approx(20.));
    CHECK(beam.sky_direction[0] == approx(1.));
    for (size_t a = 0; a < 2; ++a) {
      CHECK(std::isnan(beam.columns.at(a)[0]));
      CHECK(std::isnan(beam.sphere_columns.at(a)[0]));
      CHECK(std::isnan(beam.sky_jacobian.at(a)[0]));
      CHECK(std::isnan(beam.null_constraint.at(a)));
    }
  }
  *background.fault = test::Fault::Event;
  *background.hits = 0;
  const auto failed = run().at(0);
  CHECK(background.hits->load() == 1);
  CHECK(failed.ray_status == RayStatus::Failed);
  CHECK(failed.status == LightBeamStatus::Missing);
  CHECK(std::isnan(failed.crossing_time));
  CHECK(std::isnan(failed.sky_direction[0]));
  options.grazing_tolerance = -1.;
  CHECK_THROWS_AS(run(), std::invalid_argument);
  options.grazing_tolerance = 1.e-3;
  options.max_stencil_retries = std::numeric_limits<size_t>::max();
  CHECK_THROWS_AS(run(), std::invalid_argument);
}

}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.LightBeams",
                  "[Unit][ParallelAlgorithms]") {
  test_rates_oracle();
  test_launch_variation();
  test_flat_cameras();
  test_kerr_convergence();
  test_kerr_moving_camera();
  test_missing_data();
  test_flags();
}

}  // namespace ray_tracing
