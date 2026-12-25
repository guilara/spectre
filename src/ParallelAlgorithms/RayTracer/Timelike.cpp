// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/Timelike.hpp"

#include "DataStructures/BoostMultiArray.hpp"

#include <algorithm>
#include <boost/numeric/odeint.hpp>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

#include "DataStructures/Tensor/EagerMath/DeterminantAndInverse.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicEquation.hpp"
#include "Utilities/ErrorHandling/FloatingPointExceptions.hpp"

namespace ray_tracing {
namespace {
// x^i, u_i/W, ln(W/W0), elapsed proper time
using State = std::array<double, 8>;
using Fields = tuples::tagged_tuple_from_typelist<BackgroundSpacetime::tags>;
using Lapse = gr::Tags::Lapse<double>;
using Shift = gr::Tags::Shift<double, 3>;
using Inverse = gr::Tags::InverseSpatialMetric<double, 3>;
using Curvature = gr::Tags::ExtrinsicCurvature<double, 3>;
template <class Tag>
using Gradient = ::Tags::deriv<Tag, tmpl::size_t<3>, Frame::Inertial>;

struct Failure {
  TimelikeStatus status;
  const char* message;
};

template <class Range>
bool finite_values(const Range& values) {
  return std::all_of(values.begin(), values.end(),
                     [](double v) { return std::isfinite(v); });
}

struct Local {
  Fields fields;
  tnsr::ii<double, 3> metric;
  double lapse;
};

// All scratch and search hints belong to this call.
struct Orbit {
  BackgroundSpacetime& background;
  TimelikeResult& result;
  const double start;
  const double end;
  std::vector<size_t> order{};

  Local query(const State& y, double t) {
    result.diagnostic_epoch = t;
    if (!finite_values(y) || !(t >= start && t <= end)) {
      throw Failure{TimelikeStatus::SolverFailure,
                    "Nonfinite state or invalid stage time"};
    }
    ++result.evaluations;
    auto fields = background.variables(tnsr::I<double, 3>{{{y[0], y[1], y[2]}}},
                                       t, make_not_null(&order));
    if (!fields) {
      throw Failure{TimelikeStatus::Unavailable, "Missing spacetime data"};
    }
    const double a = get(get<Lapse>(*fields));
    const auto& h = get<Inverse>(*fields);
    if (!std::isfinite(a) || a <= 0. || !finite_values(h) ||
        !finite_values(get<Shift>(*fields)) ||
        !finite_values(get<Curvature>(*fields)) ||
        !finite_values(get<Gradient<Lapse>>(*fields)) ||
        !finite_values(get<Gradient<Shift>>(*fields)) ||
        !finite_values(get<Gradient<Inverse>>(*fields)) ||
        !(h.get(0, 0) > 0. &&
          h.get(0, 0) * h.get(1, 1) > h.get(0, 1) * h.get(0, 1))) {
      throw Failure{TimelikeStatus::InvalidMetric,
                    "Invalid lapse, shift, spatial metric or derivatives"};
    }
    auto [det, g] = determinant_and_inverse(h);
    if (!(get(det) > 0.) || !std::isfinite(get(det)) || !finite_values(g)) {
      throw Failure{TimelikeStatus::InvalidMetric,
                    "Singular or indefinite inverse spatial metric"};
    }
    return {std::move(*fields), std::move(g), a};
  }
};

double energy(const State& y, double w0) {
  const double w = w0 * std::exp(y[6]);
  if (!(w > 0.) || !std::isfinite(w)) {
    throw Failure{TimelikeStatus::SolverFailure,
                  "Unrepresentable Eulerian energy"};
  }
  return w;
}

State rates(const State& y, const Local& local, double w0) {
  const auto& f = local.fields;
  tnsr::I<double, 3> dx{};
  tnsr::i<double, 3> dp{};
  Scalar<double> dl{};
  // These normalized equations do not substitute the null constraint.
  gr::geodesic_equation(
      make_not_null(&dx), make_not_null(&dp), make_not_null(&dl),
      tnsr::I<double, 3>{{{y[0], y[1], y[2]}}},
      tnsr::i<double, 3>{{{y[3], y[4], y[5]}}}, Scalar<double>{y[6]},
      get<Lapse>(f), get<Gradient<Lapse>>(f), get<Shift>(f),
      get<Gradient<Shift>>(f), get<Inverse>(f), get<Gradient<Inverse>>(f),
      get<Curvature>(f));
  State r{dx.get(0), dx.get(1), dx.get(2), dp.get(0),
          dp.get(1), dp.get(2), get(dl),   local.lapse / energy(y, w0)};
  if (!finite_values(r) || r[7] <= 0.) {
    throw Failure{TimelikeStatus::SolverFailure, "Invalid timelike derivative"};
  }
  return r;
}

State initialize(const TimelikeInitial& initial, const Local& local,
                 double w0) {
  const auto& u = initial.four_velocity;
  State y{initial.position[0], initial.position[1], initial.position[2]};
  double norm = 1. - w0 * w0;
  for (size_t i = 0; i < 3; ++i) {
    const auto& b = get<Shift>(local.fields);
    double p = 0.;
    for (size_t j = 0; j < 3; ++j) {
      p += local.metric.get(i, j) * (u[j + 1] + b.get(j) * u[0]);
    }
    norm += p * (u[i + 1] + b.get(i) * u[0]);
    y[i + 3] = p / w0;
  }
  constexpr double roundoff = 128. * std::numeric_limits<double>::epsilon();
  const double bound = roundoff * std::max(1., w0 * w0);
  if (!std::isfinite(norm) || std::abs(norm) > bound || bound > 1.e-9 ||
      w0 < 1. - roundoff || !finite_values(y)) {
    throw Failure{TimelikeStatus::InvalidInitial,
                  "Nonunit or unresolved initial four-velocity"};
  }
  return y;
}

TimelikeSample sample(double t, const State& y, const Local& local, double w0,
                      double tau0) {
  const double w = energy(y, w0);
  const auto& b = get<Shift>(local.fields);
  std::array<double, 4> u{w / local.lapse};
  double c = 1. / w / w - 1.;
  for (size_t i = 0; i < 3; ++i) {
    double v = 0.;
    for (size_t j = 0; j < 3; ++j) {
      v += get<Inverse>(local.fields).get(i, j) * y[j + 3];
    }
    c += v * y[i + 3];
    u[i + 1] = w * (v - b.get(i) / local.lapse);
  }
  double n = 1. - local.lapse * local.lapse * u[0] * u[0];
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      n += local.metric.get(i, j) * (u[i + 1] + b.get(i) * u[0]) *
           (u[j + 1] + b.get(j) * u[0]);
    }
  }
  if (!finite_values(u) || !(u[0] > 0.) || !std::isfinite(c) ||
      !std::isfinite(n) || n >= 1. || !std::isfinite(tau0 + y[7]) ||
      w < 1. - 128. * std::numeric_limits<double>::epsilon()) {
    throw Failure{TimelikeStatus::SolverFailure,
                  "Invalid reconstructed observer or clock"};
  }
  return {t, {y[0], y[1], y[2]}, u, tau0 + y[7], {y[3], y[4], y[5]}, w, y[6], c,
          n, rates(y, local, w0)};
}

void branch(Orbit& orbit, const TimelikeInitial& initial, State y, double w0,
            const std::vector<double>& epochs, size_t cursor, bool forward,
            const TimelikeOptions& options) {
  auto& result = orbit.result;
  ++result.branches;
  orbit.order.clear();
  const double sign = forward ? 1. : -1.;
  const double target = forward ? epochs.back() : epochs.front();
  double t = initial.epoch;
  double step = std::min(options.initial_step, options.max_step);
  boost::numeric::odeint::runge_kutta_dopri5<State> rk{};
  const auto rhs = [&](const State& state, State& out, double time) {
    out = rates(state, orbit.query(state, time), w0);
  };
  State dy{};
  rhs(y, dy, t);
  while (t != target) {
    result.diagnostic_epoch = t;
    if (result.accepted + result.rejected >= options.max_trials) {
      throw Failure{TimelikeStatus::WorkLimit, "Trial budget exhausted"};
    }
    // Use the representable interval for both the tableau and dense output.
    double next = t + sign * std::min(step, std::abs(target - t));
    if (sign * (next - target) > 0.) {
      next = target;
    }
    if (std::abs(next - t) > options.max_step) {
      next = std::nextafter(next, t);
    }
    const double h = next - t;
    if (!(sign * h > 0.) || t + h != next) {
      throw Failure{TimelikeStatus::StepUnderflow,
                    "Cannot advance within requested time bounds"};
    }
    State trial{}, dtrial{}, error{};
    rk.do_step(rhs, y, dy, t, trial, dtrial, h, error);
    double norm = 0.;
    for (size_t i = 0; i < y.size(); ++i) {
      const double scale =
          options.abs_tol +
          options.rel_tol * std::max(std::abs(y[i]), std::abs(trial[i]));
      const double e = std::abs(error[i]) / scale;
      if (!std::isfinite(e) || !std::isfinite(scale)) {
        throw Failure{TimelikeStatus::SolverFailure,
                      "Invalid local error estimate"};
      }
      norm = std::max(norm, e);
    }
    const double factor =
        norm == 0. ? 5. : std::clamp(.9 * std::pow(norm, -.2), .2, 5.);
    step = std::min(options.max_step, std::abs(h) * factor);
    if (norm > 1.) {
      ++result.rejected;
      continue;
    }
    ++result.accepted;
    result.max_step = std::max(result.max_step, std::abs(h));
    if (result.accepted == 1 || std::abs(h) < result.min_step) {
      result.min_step = std::abs(h);
    }
    while (forward ? cursor < epochs.size() : cursor > 0) {
      const size_t index = forward ? cursor : cursor - 1;
      const double epoch = epochs[index];
      if (sign * (epoch - next) > 0.) {
        break;
      }
      State value = trial;
      if (epoch != next) {
        rk.calc_state(epoch, value, y, dy, t, trial, dtrial, next);
      }
      result.samples[index] = sample(epoch, value, orbit.query(value, epoch),
                                     w0, initial.proper_time);
      cursor = forward ? cursor + 1 : cursor - 1;
    }
    t = next;
    y = trial;
    dy = dtrial;
  }
}
}  // namespace

TimelikeResult integrate_timelike(
    const gsl::not_null<BackgroundSpacetime*> background,
    const TimelikeInitial& initial, const std::vector<double>& epochs,
    const TimelikeOptions& options) {
  const ScopedFpeState disabled(false);
  const double t = initial.epoch;
  if (epochs.empty() || !finite_values(epochs) || !std::isfinite(t) ||
      !finite_values(initial.position) ||
      !finite_values(initial.four_velocity) ||
      !std::isfinite(initial.proper_time) || initial.four_velocity[0] <= 0.) {
    throw std::invalid_argument(
        "Expected finite future initial data and nonempty finite epochs");
  }
  for (size_t i = 1; i < epochs.size(); ++i) {
    if (epochs[i] <= epochs[i - 1]) {
      throw std::invalid_argument("Epochs must increase strictly");
    }
  }
  for (double v : {options.abs_tol, options.rel_tol, options.initial_step,
                   options.max_step}) {
    if (!std::isfinite(v) || v <= 0.) {
      throw std::invalid_argument("Invalid timelike step or tolerance");
    }
  }
  const double start = std::min(t, epochs.front());
  const double end = std::max(t, epochs.back());
  if (options.max_trials == 0 || !std::isfinite(end - start)) {
    throw std::invalid_argument("Invalid trial count or interval");
  }
  TimelikeResult result{};
  result.diagnostic_epoch = t;
  try {
    background->initialize({start, end});
    const auto bounds = background->time_bounds();
    if (!(bounds[0] <= start && bounds[1] >= end)) {
      result.diagnostic_epoch = bounds[0] <= start ? end : start;
      throw Failure{TimelikeStatus::Unavailable,
                    "Requested time outside background"};
    }
    Orbit orbit{*background, result, start, end};
    const auto local = orbit.query(
        {initial.position[0], initial.position[1], initial.position[2]}, t);
    const double w0 = local.lapse * initial.four_velocity[0];
    const State y = initialize(initial, local, w0);
    result.samples.resize(epochs.size());
    const size_t split = static_cast<size_t>(
        std::lower_bound(epochs.begin(), epochs.end(), t) - epochs.begin());
    size_t right = split;
    if (split < epochs.size() && epochs[split] == t) {
      result.samples[split] = sample(t, y, local, w0, initial.proper_time);
      ++right;
    }
    if (split > 0) {
      branch(orbit, initial, y, w0, epochs, split, false, options);
    }
    if (right < epochs.size()) {
      branch(orbit, initial, y, w0, epochs, right, true, options);
    }
    for (size_t i = 0; i < epochs.size(); ++i) {
      const auto tau = result.samples[i].proper_time;
      if ((i > 0 && tau <= result.samples[i - 1].proper_time) ||
          (epochs[i] != t && !(epochs[i] > t ? tau > initial.proper_time
                                             : tau < initial.proper_time))) {
        result.diagnostic_epoch = epochs[i];
        throw Failure{TimelikeStatus::SolverFailure,
                      "Unresolved proper time increment"};
      }
    }
  } catch (const Failure& failure) {
    result.samples.clear();
    result.status = failure.status;
    result.message = failure.message;
  } catch (const std::runtime_error& error) {
    result.samples.clear();
    result.status = TimelikeStatus::SolverFailure;
    result.message = error.what();
  }
  return result;
}
}  // namespace ray_tracing
