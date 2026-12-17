// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"

// Need Boost MultiArray because it is used internally by ODEINT
#include "DataStructures/BoostMultiArray.hpp"

#include <array>
#include <boost/numeric/odeint.hpp>
#include <cmath>
#include <cstddef>
#include <functional>
#include <optional>
#include <type_traits>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicEquation.hpp"
#include "Utilities/GenerateInstantiations.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Math.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing::RayTracer_detail {

namespace {
// RHS of the geodesic equation, called by ODE integrator
template <typename BackgroundSpacetime>
struct GeodesicEquation {
  static constexpr size_t Dim = 3;
  using Frame = ::Frame::Inertial;

  void operator()(const Vars& state, Vars& dt_state, const double time) const {
    // Wrap state and dt_state in tensors. This would be cleaner with a
    // Variables state type.
    const tnsr::I<double, Dim, Frame> position{
        {{state[0], state[1], state[2]}}};
    const tnsr::i<double, Dim, Frame> momentum{
        {{state[3], state[4], state[5]}}};
    const Scalar<double> redshift{state[6]};
    tnsr::I<double, Dim, Frame> dt_position{};
    tnsr::i<double, Dim, Frame> dt_momentum{};
    Scalar<double> dt_redshift{};
    // Evaluate background at the position of the ray
    const auto background_vars = background_spacetime->variables(
        position, time, make_not_null(&block_order));
    if (not background_vars.has_value()) {
      throw BackgroundUnavailable{};
    }
    // Evaluate geodesic equation
    gr::geodesic_equation(
        make_not_null(&dt_position), make_not_null(&dt_momentum),
        make_not_null(&dt_redshift), position, momentum, redshift,
        get<gr::Tags::Lapse<double>>(*background_vars),
        get<::Tags::deriv<gr::Tags::Lapse<double>, tmpl::size_t<Dim>, Frame>>(
            *background_vars),
        get<gr::Tags::Shift<double, Dim, Frame>>(*background_vars),
        get<::Tags::deriv<gr::Tags::Shift<double, Dim, Frame>,
                          tmpl::size_t<Dim>, Frame>>(*background_vars),
        get<gr::Tags::InverseSpatialMetric<double, Dim, Frame>>(
            *background_vars),
        get<::Tags::deriv<gr::Tags::InverseSpatialMetric<double, Dim, Frame>,
                          tmpl::size_t<Dim>, Frame>>(*background_vars),
        get<gr::Tags::ExtrinsicCurvature<double, Dim, Frame>>(
            *background_vars));
    // Unwrap dt_state back into the state array
    dt_state[0] = get<0>(dt_position);
    dt_state[1] = get<1>(dt_position);
    dt_state[2] = get<2>(dt_position);
    dt_state[3] = get<0>(dt_momentum);
    dt_state[4] = get<1>(dt_momentum);
    dt_state[5] = get<2>(dt_momentum);
    dt_state[6] = get(dt_redshift);
  }

  const BackgroundSpacetime* background_spacetime;
  // Cached block order for speeding up numeric volume data interpolations
  // NOLINTNEXTLINE(spectre-mutable)
  mutable std::vector<size_t> block_order{};
};

double coordinate_radius(const Vars& state) {
  return sqrt(square(state[0]) + square(state[1]) + square(state[2]));
}
}  // namespace

template <typename BackgroundSpacetime>
RayStatus integrate_ray(
    const gsl::not_null<Vars*> ray, const double start_time,
    const double integration_time,
    const BackgroundSpacetime& background_spacetime,
    const TraceOptions& options, const std::optional<RayTraces>& ray_traces,
    const size_t trace_index,
    const std::optional<gsl::not_null<CrossingSearch*>> crossing_search) {
  namespace odeint = boost::numeric::odeint;
  using OdeState = odeint::runge_kutta_dopri5<Vars>;
  auto stepper =
      odeint::make_dense_output(options.abs_tol, options.rel_tol, OdeState{});
  const GeodesicEquation<BackgroundSpacetime> rhs{&background_spacetime};
  const double end_time = start_time + integration_time;
  // Sign of the integration direction in time
  const double direction = integration_time < 0.0 ? -1.0 : 1.0;

  // Output steps are spaced uniformly in time. The last output step is at the
  // end time.
  const size_t num_output_steps = options.num_output_steps;
  size_t num_recorded = 0;
  const auto output_time = [&](const size_t step) {
    return step + 1 == num_output_steps
               ? end_time
               : start_time + static_cast<double>(step) * integration_time /
                                  static_cast<double>(num_output_steps - 1);
  };
  const auto record = [&](const Vars& state) {
    for (size_t k = 0; k < num_vars; ++k) {
      ray_traces.value()(trace_index, num_recorded, k) = gsl::at(state, k);
    }
    ++num_recorded;
  };
  if (num_output_steps > 0) {
    record(*ray);
  }

  // There are probably smarter ways to choose the initial time step, but this
  // seems to work well enough and the adaptive stepper will take over anyway
  const double initial_dt =
      sqrt(options.abs_tol + options.rel_tol * abs(integration_time)) *
      direction;
  // Find the first outward crossing of the target sphere in the last accepted
  // step, which started at `step_start_time` in `step_start_state`. Returns
  // true and sets `*ray` to the state at the crossing if there is one.
  const auto find_crossing = [&](const gsl::not_null<CrossingSearch*> search,
                                 const Vars& step_start_state,
                                 const double step_start_time) {
    const auto radius_function = [&search](const Vars& state) {
      return square(state[0]) + square(state[1]) + square(state[2]) -
             square(search->radius);
    };
    // Sample the step in tracing order, including both ends
    const size_t num_samples = search->num_samples + 2;
    const double step_end_time = stepper.current_time();
    std::vector<double> times(num_samples);
    std::vector<double> samples(num_samples);
    Vars state{};
    for (size_t j = 0; j < num_samples; ++j) {
      if (j == 0) {
        times[j] = step_start_time;
        state = step_start_state;
      } else if (j + 1 == num_samples) {
        times[j] = step_end_time;
        state = *ray;
      } else {
        times[j] = step_start_time + static_cast<double>(j) *
                                         (step_end_time - step_start_time) /
                                         static_cast<double>(num_samples - 1);
        stepper.calc_state(times[j], state);
      }
      samples[j] = radius_function(state);
    }
    const auto crossing = first_outward_crossing(samples);
    if (not crossing.interval.has_value()) {
      return false;
    }
    // Bisect the crossing on the dense output to roundoff. `inside_time` is
    // always inside the sphere and `outside_time` on or outside it.
    double inside_time = times[crossing.interval.value()];
    double outside_time = times[crossing.interval.value() + 1];
    for (size_t iteration = 0; iteration < 200; ++iteration) {
      const double mid_time = 0.5 * (inside_time + outside_time);
      if (mid_time == inside_time or mid_time == outside_time) {
        break;
      }
      stepper.calc_state(mid_time, state);
      if (radius_function(state) < 0.0) {
        inside_time = mid_time;
      } else {
        outside_time = mid_time;
      }
    }
    stepper.calc_state(outside_time, state);
    // Flag crossings where the ray is almost tangent to the sphere
    Vars dt_state{};
    rhs(state, dt_state, outside_time);
    const double radial_velocity = state[0] * dt_state[0] +
                                   state[1] * dt_state[1] +
                                   state[2] * dt_state[2];
    const double speed =
        sqrt(square(dt_state[0]) + square(dt_state[1]) + square(dt_state[2]));
    search->time = outside_time;
    search->ambiguous = crossing.ambiguous;
    search->grazing =
        abs(radial_velocity) <
        search->grazing_tolerance * coordinate_radius(state) * speed;
    *ray = state;
    return true;
  };

  stepper.initialize(*ray, start_time, initial_dt);
  double previous_radius = coordinate_radius(*ray);
  Vars step_start_state{};
  while (direction * (end_time - stepper.current_time()) > 0.0) {
    // Don't step past the end time, so the background spacetime is only
    // evaluated within the time bounds of the ray source
    if (direction *
            (stepper.current_time() + stepper.current_time_step() - end_time) >
        0.0) {
      const Vars current_state = stepper.current_state();
      stepper.initialize(current_state, stepper.current_time(),
                         end_time - stepper.current_time());
    }
    const double step_start_time = stepper.current_time();
    if (crossing_search.has_value()) {
      step_start_state = *ray;
    }
    stepper.do_step(std::cref(rhs));
    *ray = stepper.current_state();
    // Record output steps that were covered by this step
    while (num_recorded < num_output_steps and
           direction * (output_time(num_recorded) - stepper.current_time()) <=
               0.0) {
      Vars output_state{};
      stepper.calc_state(output_time(num_recorded), output_state);
      record(output_state);
    }
    // Check termination conditions
    if ((*ray)[num_vars - 1] > options.max_redshift) {
      return RayStatus::Captured;
    }
    if (crossing_search.has_value() and
        find_crossing(crossing_search.value(), step_start_state,
                      step_start_time)) {
      return RayStatus::Escaped;
    }
    if (options.escape_radius.has_value()) {
      const double radius = coordinate_radius(*ray);
      if (radius > options.escape_radius.value() and radius > previous_radius) {
        return RayStatus::Escaped;
      }
      previous_radius = radius;
    }
  }
  // The last output step may not have been recorded yet due to roundoff in the
  // time
  while (num_recorded < num_output_steps) {
    record(*ray);
  }
  return RayStatus::TimeLimitReached;
}

// Instantiate for all backgrounds that `trace_frame` and
// `trace_reference_beams` dispatch to
static_assert(std::is_same_v<all_background_spacetimes,
                             tmpl::list<WrappedGr<gr::Solutions::KerrSchild>,
                                        WrappedGr<gr::Solutions::Minkowski<3>>,
                                        NumericData>>,
              "Update the explicit instantiations of 'integrate_ray' to match "
              "'all_background_spacetimes'.");
#define BACKGROUND(data) BOOST_PP_TUPLE_ELEM(0, data)
#define INSTANTIATE(r, data)                                                   \
  template RayStatus integrate_ray(                                            \
      gsl::not_null<Vars*> ray, double start_time, double integration_time,    \
      const BACKGROUND(data) & background_spacetime,                           \
      const TraceOptions& options, const std::optional<RayTraces>& ray_traces, \
      size_t trace_index,                                                      \
      std::optional<gsl::not_null<CrossingSearch*>> crossing_search);
GENERATE_INSTANTIATIONS(INSTANTIATE,
                        (WrappedGr<gr::Solutions::KerrSchild>,
                         WrappedGr<gr::Solutions::Minkowski<3>>, NumericData))
#undef INSTANTIATE
#undef BACKGROUND

}  // namespace ray_tracing::RayTracer_detail
