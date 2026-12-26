// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/PhotonEvents.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace ray_tracing::PhotonEvents_detail {
namespace {
// DOPRI5's continuous extension is quintic in normalized step time.
// Squaring the three position components gives degree at most ten.
using Polynomial = std::array<long double, 11>;
constexpr long double guard = 256.L * std::numeric_limits<double>::epsilon();

long double value(const Polynomial& p, long double x) {
  long double y = 0.;
  for (auto it = p.rbegin(); it != p.rend(); ++it)
    y = y * x + *it;
  return y;
}

Polynomial fit(const DenseStep& step, size_t component) {
  // Newton interpolation at the actual representable fractions. Keep
  // both endpoints and check against three independent dense samples.
  constexpr std::array<size_t, 6> nodes{0, 1, 3, 5, 7, 8};
  Polynomial p{}, basis{};
  basis[0] = 1.;
  long double scale = 0.;
  for (size_t j : nodes) {
    const long double x = step.fraction[j];
    const long double y = step.state[j][component];
    scale = std::max(scale, std::abs(y));
    const auto factor = (y - value(p, x)) / value(basis, x);
    for (size_t k = 0; k <= 5; ++k)
      p[k] += factor * basis[k];
    for (size_t k = 6; k > 0; --k)
      basis[k] = basis[k - 1] - x * basis[k];
    basis[0] *= -x;
  }
  const auto tolerance =
      guard * scale +
      4 * step.spacing_error * std::abs(p[0] - step.state.back()[component]);
  for (size_t j = 0; j < 9; ++j) {
    const auto residual = value(p, step.fraction[j]) - step.state[j][component];
    if (!std::isfinite(residual) || std::abs(residual) > tolerance)
      throw PhotonStop::Ambiguous;
  }
  return p;
}

// For each eighth [a,b], bound every Lagrange numerator |u-node|
// by max(|a-node|,|b-node|)+.001 and each denominator from below
// by the nominal node distance minus .002. Summing the six products
// gives at most 6.135 for nodes {0,1,3,5,7,8}/8. Use 8, including
// padding for node rounding. Apply this to displacement from launch
// of the step. No monotonicity assumption is needed.
bool separated(const DenseStep& step, const PhotonOptions& options) {
  const auto& start = step.state.front();
  double displacement = 0., energy = 0.;
  for (size_t j = 0; j < 9; ++j) {
    if (!(std::abs(step.fraction[j] - static_cast<double>(j) / 8.) <= .001))
      return false;
    const auto& y = step.state[j];
    displacement = std::max(displacement, std::abs(y[0] - start[0]) +
                                              std::abs(y[1] - start[1]) +
                                              std::abs(y[2] - start[2]));
    energy = std::max(energy, std::abs(y[6] - start[6]));
  }
  const double radius = std::hypot(start[0], start[1], start[2]);
  const auto far = [&](double r) {
    return std::abs(radius - r) > 8. * displacement + guard * (radius + r);
  };
  return far(options.radius) &&
         (!options.escape_radius || far(*options.escape_radius)) &&
         (!options.energy_limit ||
          *options.energy_limit - start[6] >
              8. * energy + guard * std::abs(start[6]));
}

struct Root {
  long double x;
  long double error;
  bool exact;
};

struct Search {
  size_t& work;
  size_t limit;
  bool energy;
  long double noise;
  bool grazing = false;

  void charge() const {
    if (work >= limit)
      throw PhotonStop::RootLimit;
    ++work;
  }

  // p is in powers of the local fraction on [lo,hi]. Each monomial
  // ranges over [0,1], so summing signed coefficients bounds both
  // the polynomial and its derivative. Visit the earlier half first.
  std::optional<Root> first(const Polynomial& p, long double right,
                            long double lo, long double hi, size_t depth) {
    charge();
    long double lower = p[0], upper = p[0], dmin = p[1], dmax = p[1];
    for (size_t i = 1; i < p.size(); ++i) {
      lower += std::min(0.L, p[i]);
      upper += std::max(0.L, p[i]);
      if (i > 1) {
        dmin += std::min(0.L, i * p[i]);
        dmax += std::max(0.L, i * p[i]);
      }
    }
    if (!std::isfinite(lower) || !std::isfinite(upper))
      throw PhotonStop::Ambiguous;
    if (energy && p[0] > 0. && lo == 0.)
      return Root{0., 0., true};
    if (energy && lo == 0. && p[0] == 0.) {
      for (size_t j = 1; j < p.size(); ++j) {
        if (p[j] > noise)
          return Root{0., 0., true};
        if (p[j] != 0.)
          break;
      }
    }
    if (upper < -noise || lower > noise)
      return {};
    if (energy && upper <= 0. && right <= 0. && (upper == 0. || upper < -noise))
      return {};
    if (dmax < -noise)
      return {};
    if (dmin > noise) {
      // A near miss at a physical step boundary cannot justify
      // excluding a finite source. Internal splits share one value.
      if (!energy && ((lo == 0. && p[0] != 0. && std::abs(p[0]) <= noise) ||
                      (hi == 1. && right != 0. && std::abs(right) <= noise)))
        throw PhotonStop::Ambiguous;
      if (p[0] > 0. || right < 0. || (energy && right == 0.))
        return {};
      const long double error = (hi - lo) * noise / dmin + guard;
      if (error > 1.e-5L) {
        grazing = !energy;
        throw PhotonStop::Ambiguous;
      }
      if (p[0] == 0.)
        return Root{lo, error, true};
      if (right == 0.)
        return Root{hi, error, true};
      long double a = 0., b = 1.;
      for (size_t j = 0; j < 56; ++j) {
        charge();
        const auto mid = (a + b) * .5L;
        const auto y = value(p, mid);
        if (y == 0.)
          return Root{lo + (hi - lo) * mid, error, true};
        if (y > 0.)
          b = mid;
        else
          a = mid;
      }
      return Root{lo + (hi - lo) * (a + b) * .5L, error, false};
    }
    // An exactly represented concave quadratic with maximum zero
    // merely touches the energy limit.
    if (energy && p[2] < 0. && p[1] * p[1] == 4 * p[2] * p[0] &&
        std::all_of(
            p.begin() + 3, p.end(), [](long double a) { return a == 0.; }))
      return {};
    if (depth >= 48 || (dmin >= -noise && dmax <= noise)) {
      grazing = !energy;
      throw PhotonStop::Ambiguous;
    }
    Polynomial left = p, other = p;
    // Taylor shift by 1/2 then scale the variable by 1/2.
    for (size_t i = 1; i < p.size(); ++i) {
      for (size_t k = p.size() - 1; k >= i; --k)
        other[k - 1] += .5L * other[k];
    }
    for (size_t i = 1; i < p.size(); ++i) {
      left[i] /= 1u << i;
      other[i] /= 1u << i;
    }
    const auto mid = (lo + hi) * .5L;
    const auto root = first(left, other[0], lo, mid, depth + 1);
    if (root)
      return root;
    return first(other, right, mid, hi, depth + 1);
  }
};
}  // namespace

std::optional<Event> resolve(const DenseStep& step,
                             const PhotonOptions& options, bool emitting,
                             bool final_point_only, size_t& work) {
  Search search{work, options.max_root_work, false, 0.};
  try {
    search.charge();
    for (size_t j = 1; j < 9; ++j) {
      const double dx = step.fraction[j] - step.fraction[j - 1];
      if (!(dx > .06 && dx < .19))
        throw PhotonStop::Ambiguous;
    }
    if (separated(step, options))
      return {};
    Polynomial radius{};
    std::array<Polynomial, 3> position{};
    long double end_radius = 0., scale = 0.;
    for (size_t axis = 0; axis < 3; ++axis) {
      position[axis] = fit(step, axis);
      const auto& x = position[axis];
      const long double last = step.state.back()[axis];
      end_radius += last * last;
      for (size_t i = 0; i <= 5; ++i) {
        for (size_t j = 0; j <= 5; ++j)
          radius[i + j] += x[i] * x[j];
      }
    }
    for (auto a : radius)
      scale += std::abs(a);
    const auto sphere = [&](long double r, bool endpoint) {
      auto p = radius;
      p[0] -= r * r;
      search.noise = guard * (scale + r * r) +
                     8 * step.spacing_error * std::abs(end_radius - radius[0]);
      const auto right = end_radius - r * r;
      if (endpoint) {
        if (right != 0.) {
          if (std::abs(right) <= search.noise)
            throw PhotonStop::Ambiguous;
          return std::optional<Root>{};
        }
        long double slope = 0.;
        for (size_t i = 1; i < p.size(); ++i)
          slope += i * p[i];
        if (std::abs(slope) <= search.noise) {
          search.grazing = true;
          throw PhotonStop::Ambiguous;
        }
        if (slope < 0.)
          return std::optional<Root>{};
        return std::optional{Root{1., guard, true}};
      }
      return search.first(p, right, 0., 1., 0);
    };
    std::optional<Root> best{};
    Event event{};
    const auto consider = [&](const std::optional<Root>& r, PhotonStop stop) {
      if (!r)
        return;
      if (best && r->x - best->x > r->error + best->error)
        return;
      if (best && std::abs(r->x - best->x) <= r->error + best->error) {
        const bool same_sphere = stop == PhotonStop::EscapeRadius &&
                                 event.source &&
                                 options.escape_radius == options.radius;
        if (!(same_sphere || (r->exact && best->exact && r->x == best->x)))
          throw PhotonStop::Ambiguous;
        event.uncertainty =
            std::max(event.uncertainty, static_cast<double>(r->error));
      } else {
        best = r;
        event = {stop,
                 static_cast<double>(r->x),
                 static_cast<double>(r->error),
                 false,
                 false,
                 false,
                 false};
      }
      if (stop == PhotonStop::Source)
        event.source = true;
      if (stop == PhotonStop::EscapeRadius)
        event.escape = true;
      if (stop == PhotonStop::EnergyLimit)
        event.energy = true;
    };
    if (emitting || final_point_only)
      consider(sphere(options.radius, final_point_only), PhotonStop::Source);
    if (options.escape_radius)
      consider(sphere(*options.escape_radius, false), PhotonStop::EscapeRadius);
    if (options.energy_limit) {
      auto p = fit(step, 6);
      const long double limit = *options.energy_limit;
      search.energy = true;
      search.noise =
          guard * std::abs(limit) +
          4 * step.spacing_error * std::abs(step.state.back()[6] - p[0]);
      for (auto a : p)
        search.noise += guard * std::abs(a);
      p[0] -= limit;
      consider(search.first(p, step.state.back()[6] - limit, 0., 1., 0),
               PhotonStop::EnergyLimit);
    }
    if (best) {
      if (event.source || event.escape) {
        // Use the same cosine convention as CrossingSearch, with the
        // derivative of the dense position in tracing order. No extra
        // field query is needed for this conditioning diagnostic.
        long double dot = 0., speed_squared = 0.;
        for (const auto& x : position) {
          long double rate = 0.;
          for (size_t i = 5; i > 0; --i)
            rate = rate * best->x + i * x[i];
          dot += value(x, best->x) * rate;
          speed_squared += rate * rate;
        }
        const long double r =
            event.source ? options.radius : *options.escape_radius;
        event.grazing = std::abs(dot) < .001L * r * std::sqrt(speed_squared);
      }
      return event;
    }
    return {};
  } catch (PhotonStop stop) {
    return Event{stop, 0., 1., false, false, false, search.grazing};
  }
}
}  // namespace ray_tracing::PhotonEvents_detail
