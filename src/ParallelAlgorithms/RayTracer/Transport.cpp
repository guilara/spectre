// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/Transport.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "DataStructures/Tensor/EagerMath/CrossProduct.hpp"
#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "DataStructures/Tensor/EagerMath/DotProduct.hpp"
#include "ParallelAlgorithms/RayTracer/TransportDetail.hpp"
#include "PointwiseFunctions/GeneralRelativity/Christoffel.hpp"
#include "PointwiseFunctions/GeneralRelativity/InverseSpacetimeMetric.hpp"

namespace ray_tracing {
std::vector<ObserverState> TransportResult::observers() const {
  if (orbit.status != TimelikeStatus::Success || frames.empty() ||
      frames.size() != orbit.samples.size()) {
    throw std::runtime_error("No complete transported orbit: " + orbit.message);
  }
  std::vector<ObserverState> result;
  result.reserve(frames.size());
  for (size_t i = 0; i < frames.size(); ++i) {
    if (!frames[i].event) {
      throw std::invalid_argument(
          "Transported frame failed camera validation at index " +
          std::to_string(i));
    }
    result.push_back(*frames[i].event);
  }
  return result;
}

namespace Transport_detail {
namespace {
using Shift = gr::Tags::Shift<double, 3>;
using Inverse = gr::Tags::InverseSpatialMetric<double, 3>;
using Lapse = gr::Tags::Lapse<double>;
template <class Tag>
using Gradient = ::Tags::deriv<Tag, tmpl::size_t<3>, Frame::Inertial>;
using Leg = std::array<double, 4>;
using Metric = tnsr::aa<double, 3>;

double inner(const Leg& a, const Leg& b, const Metric& g,
             double* const scale = nullptr) {
  double sum = 0.;
  for (size_t i = 0; i < 4; ++i) {
    for (size_t j = 0; j < 4; ++j) {
      const double term = a[i] * g.get(i, j) * b[j];
      sum += term;
      if (scale != nullptr) {
        *scale += std::abs(term);
      }
    }
  }
  return sum;
}

// For G=I+D in the admitted neighborhood, the omitted terms are O(||D||^3).
// This symmetric polynomial avoids choosing eigenvectors at a triple
// degeneracy.
ObserverState symmetric(const ObserverState& raw, const Metric& g,
                        double scale) {
  auto u = raw.four_velocity;
  for (auto& v : u) {
    v *= scale;
  }
  std::array<Leg, 3> p{raw.forward, raw.up, raw.right};
  for (auto& leg : p) {
    const double overlap = inner(u, leg, g);
    for (size_t i = 0; i < 4; ++i) {
      leg[i] += overlap * u[i];
    }
  }
  std::array<std::array<double, 3>, 3> d{};
  for (size_t a = 0; a < 3; ++a) {
    for (size_t b = 0; b <= a; ++b) {
      d[a][b] = d[b][a] = inner(p[a], p[b], g) - (a == b ? 1. : 0.);
      if (!(std::abs(d[a][b]) <= 2.e-8)) {
        throw std::domain_error("Ill-conditioned projected axes");
      }
    }
  }
  auto axes = p;
  for (size_t a = 0; a < 3; ++a) {
    for (size_t b = 0; b < 3; ++b) {
      double weight = -.5 * d[a][b];
      for (size_t k = 0; k < 3; ++k) {
        weight += .375 * d[a][k] * d[k][b];
      }
      for (size_t i = 0; i < 4; ++i) {
        axes[a][i] += weight * p[b][i];
      }
    }
  }
  return {raw.epoch, raw.position, u, axes[0], axes[1], axes[2]};
}
}  // namespace

void encode(const gsl::not_null<State*> state, const ObserverState& observer,
            const Fields& fields, const tnsr::ii<double, 3>& metric) {
  const auto& beta = get<Shift>(fields);
  size_t offset = 8;
  for (const auto& e : {observer.forward, observer.up, observer.right}) {
    (*state)[offset] = get(get<Lapse>(fields)) * e[0];
    for (size_t i = 0; i < 3; ++i) {
      double s = 0.;
      for (size_t j = 0; j < 3; ++j) {
        s += metric.get(i, j) * (e[j + 1] + beta.get(j) * e[0]);
      }
      (*state)[offset + i + 1] = s;
    }
    offset += 4;
  }
}

std::array<double, 12> rates(const State& y, const Fields& fields,
                             const tnsr::ii<double, 3>& metric) {
  const double alpha = get(get<Lapse>(fields));
  const auto& h = get<Inverse>(fields);
  const auto& dh = get<Gradient<Inverse>>(fields);
  const auto& k = get<gr::Tags::ExtrinsicCurvature<double, 3>>(fields);
  const auto& dbeta = get<Gradient<Shift>>(fields);
  tnsr::ijj<double, 3> dg{0.};
  std::array<double, 3> velocity{}, normal_rate{};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      velocity[i] += h.get(i, j) * y[j + 3];
      for (size_t l = 0; l <= j; ++l) {
        for (size_t a = 0; a < 3; ++a) {
          for (size_t b = 0; b < 3; ++b) {
            dg.get(i, j, l) -=
                metric.get(j, a) * dh.get(i, a, b) * metric.get(b, l);
          }
        }
      }
    }
  }
  const auto connection = gr::christoffel_second_kind(dg, h);
  for (size_t i = 0; i < 3; ++i) {
    normal_rate[i] = get<Gradient<Lapse>>(fields).get(i);
    for (size_t j = 0; j < 3; ++j) {
      normal_rate[i] -= alpha * k.get(i, j) * velocity[j];
    }
  }
  std::array<double, 12> result{};
  for (size_t a = 0; a < 12; a += 4) {
    const size_t offset = 8 + a;
    std::array<double, 3> raised{};
    for (size_t i = 0; i < 3; ++i) {
      for (size_t j = 0; j < 3; ++j) {
        raised[i] += h.get(i, j) * y[offset + 1 + j];
      }
      result[a] -= raised[i] * normal_rate[i];
    }
    for (size_t i = 0; i < 3; ++i) {
      double ds = -y[offset] * normal_rate[i];
      for (size_t j = 0; j < 3; ++j) {
        ds += y[offset + 1 + j] * dbeta.get(i, j) -
              alpha * k.get(i, j) * raised[j];
        for (size_t l = 0; l < 3; ++l) {
          ds +=
              alpha * velocity[j] * connection.get(l, j, i) * y[offset + 1 + l];
        }
      }
      result[a + 1 + i] = ds;
    }
  }
  return result;
}

ObserverState decode(const State& y, const TimelikeSample& sample,
                     const Fields& fields) {
  const auto& h = get<Inverse>(fields);
  const auto& beta = get<Shift>(fields);
  std::array<Leg, 3> axes{};
  size_t offset = 8;
  for (auto& e : axes) {
    e[0] = y[offset] / get(get<Lapse>(fields));
    for (size_t i = 0; i < 3; ++i) {
      e[i + 1] = -beta.get(i) * e[0];
      for (size_t j = 0; j < 3; ++j) {
        e[i + 1] += h.get(i, j) * y[offset + 1 + j];
      }
    }
    offset += 4;
  }
  return {sample.epoch, sample.position, sample.four_velocity,
          axes[0],      axes[1],         axes[2]};
}

TransportFrame assess(const ObserverState& observer, const Fields& fields,
                      bool restore) {
  TransportFrame result{};
  result.raw = observer;
  const auto inverse = gr::inverse_spacetime_metric(
      get<Lapse>(fields), get<Shift>(fields), get<Inverse>(fields));
  const auto [det, g] = determinant_and_inverse(inverse);
  const auto& u = observer.four_velocity;
  const std::array<Leg, 4> legs{u, observer.forward, observer.up,
                                observer.right};
  if (!(u[0] > 0.) || !(get(det) < 0.) || !std::isfinite(get(det))) {
    return result;
  }
  for (size_t a = 0; a < 4; ++a) {
    for (size_t b = 0; b <= a; ++b) {
      double scale = 0.;
      const double sum = inner(legs[a], legs[b], g, &scale);
      const double residual = sum - (a == b ? (a == 0 ? -1. : 1.) : 0.);
      const double allowance =
          128. * std::numeric_limits<double>::epsilon() * std::max(1., scale);
      if (!std::isfinite(sum) || !(allowance <= 1.e-9)) {
        result.gram_ratio = std::numeric_limits<double>::infinity();
        return result;
      }
      result.gram_ratio =
          std::max(result.gram_ratio, std::abs(residual) / allowance);
      if (a == 0) {
        result.normalization = residual;
      } else if (b == 0) {
        result.orthogonality =
            std::max(result.orthogonality, std::abs(residual));
      } else {
        result.spatial_error =
            std::max(result.spatial_error, std::abs(residual));
      }
    }
  }
  using Vector = tnsr::A<double, 3>;
  Vector oriented{};
  cross_product(make_not_null(&oriented), Vector{u}, Vector{observer.forward},
                Vector{observer.up}, inverse, det);
  result.right_handed =
      get(dot_product(oriented, Vector{observer.right}, g)) > 0.;
  if (!result.right_handed) {
    return result;
  }
  result.raw_valid = result.gram_ratio <= 1.;
  if (!restore) {
    if (result.raw_valid) {
      result.event = observer;
    }
    return result;
  }
  if (std::max({std::abs(result.normalization), result.orthogonality,
                result.spatial_error}) > 1.e-8) {
    return result;
  }
  const double factor = 1. / std::sqrt(1. - result.normalization);
  ObserverState corrected{};
  try {
    corrected = symmetric(observer, g, factor);
  } catch (const std::domain_error&) {
    return result;
  }
  const std::array<Leg, 4> updated{corrected.four_velocity, corrected.forward,
                                   corrected.up, corrected.right};
  for (size_t a = 0; a < 4; ++a) {
    auto& change = a == 0 ? result.velocity_change : result.axis_change;
    for (size_t i = 0; i < 4; ++i) {
      change = std::max(change, std::abs(updated[a][i] - legs[a][i]));
    }
  }
  if (std::max(result.velocity_change, result.axis_change) <= 1.e-7 &&
      assess(corrected, fields, false).raw_valid) {
    result.energy_scale = factor;
    result.event = corrected;
  }
  return result;
}
}  // namespace Transport_detail
}  // namespace ray_tracing
