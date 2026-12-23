// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"

// Need Boost MultiArray because it is used internally by ODEINT
#include "DataStructures/BoostMultiArray.hpp"

#include <algorithm>
#include <array>
#include <boost/numeric/odeint.hpp>
#include <cmath>
#include <cstddef>
#include <functional>
#include <optional>
#include <type_traits>
#include <typeinfo>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/OdeControl.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"
#include "PointwiseFunctions/GeneralRelativity/GeodesicEquation.hpp"
#include "Utilities/GenerateInstantiations.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Math.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing::RayTracer_detail {
bool is_recoverable(const std::runtime_error& error) {
  return typeid(error) == typeid(std::runtime_error) or
         dynamic_cast<const boost::numeric::odeint::odeint_error*>(&error) !=
             nullptr;
}

template <typename BackgroundSpacetime>
std::optional<Vars> geodesic_rhs(
    const BackgroundSpacetime& background_spacetime, const Vars& state,
    const double time, const gsl::not_null<std::vector<size_t>*> block_order) {
  static constexpr size_t Dim = 3;
  using Frame = ::Frame::Inertial;
  // Wrap state and dt_state in tensors. This would be cleaner with a
  // Variables state type.
  const tnsr::I<double, Dim, Frame> position{{{state[0], state[1], state[2]}}};
  const tnsr::i<double, Dim, Frame> momentum{{{state[3], state[4], state[5]}}};
  const Scalar<double> redshift{state[6]};
  tnsr::I<double, Dim, Frame> dt_position{};
  tnsr::i<double, Dim, Frame> dt_momentum{};
  Scalar<double> dt_redshift{};
  // Evaluate background at the position of the ray
  const auto background_vars =
      background_spacetime.variables(position, time, block_order);
  if (not background_vars.has_value()) {
    return std::nullopt;
  }
  // Evaluate geodesic equation
  gr::geodesic_equation(
      make_not_null(&dt_position), make_not_null(&dt_momentum),
      make_not_null(&dt_redshift), position, momentum, redshift,
      get<gr::Tags::Lapse<double>>(*background_vars),
      get<::Tags::deriv<gr::Tags::Lapse<double>, tmpl::size_t<Dim>, Frame>>(
          *background_vars),
      get<gr::Tags::Shift<double, Dim, Frame>>(*background_vars),
      get<::Tags::deriv<gr::Tags::Shift<double, Dim, Frame>, tmpl::size_t<Dim>,
                        Frame>>(*background_vars),
      get<gr::Tags::InverseSpatialMetric<double, Dim, Frame>>(*background_vars),
      get<::Tags::deriv<gr::Tags::InverseSpatialMetric<double, Dim, Frame>,
                        tmpl::size_t<Dim>, Frame>>(*background_vars),
      get<gr::Tags::ExtrinsicCurvature<double, Dim, Frame>>(*background_vars));
  // Unwrap dt_state back into the state array
  return Vars{{get<0>(dt_position), get<1>(dt_position), get<2>(dt_position),
               get<0>(dt_momentum), get<1>(dt_momentum), get<2>(dt_momentum),
               get(dt_redshift)}};
}

template <typename BackgroundSpacetime>
std::optional<Vars> numerical_column_rates(
    const BackgroundSpacetime& background_spacetime, const Vars& center,
    const Vars& column, const double time, const StencilOptions& stencil,
    const gsl::not_null<std::array<std::vector<size_t>, 2>*>
        side_block_orders) {
  const std::array<double, 3> position_variation{
      {column[0], column[1], column[2]}};
  const std::array<double, 3> momentum_variation{
      {column[3], column[4], column[5]}};
  const double column_size =
      std::max(magnitude(position_variation) / stencil.length_scale,
               magnitude(momentum_variation));
  if (column_size == 0.0) {
    // F doesn't depend on L, so a column with only a U entry has zero rate
    return Vars{};
  }
  double epsilon = stencil.stencil_scale / column_size;
  for (size_t attempt = 0; attempt <= stencil.max_retries; ++attempt) {
    const auto plus =
        geodesic_rhs(background_spacetime, center + epsilon * column, time,
                     make_not_null(&(*side_block_orders)[0]));
    if (plus.has_value()) {
      const auto minus =
          geodesic_rhs(background_spacetime, center - epsilon * column, time,
                       make_not_null(&(*side_block_orders)[1]));
      if (minus.has_value()) {
        return (plus.value() - minus.value()) / (2.0 * epsilon);
      }
    }
    epsilon *= 0.5;
  }
  return std::nullopt;
}

namespace {
// RHS of the geodesic equation. The solve owns an initially empty search
// order. Odeint borrows this const callback through std::cref, so each
// stage can update the same lookup history until the solve returns.
template <typename BackgroundSpacetime>
struct GeodesicEquation {
  void operator()(const Vars& state, Vars& dt_state, const double time) const {
    const auto rates =
        geodesic_rhs(*background_spacetime, state, time, block_order);
    if (not rates.has_value()) {
      throw BackgroundUnavailable{};
    }
    dt_state = rates.value();
  }

  const BackgroundSpacetime* background_spacetime;
  gsl::not_null<std::vector<size_t>*> block_order;
};

// Multiply the position blocks X_A of the columns of a light beam state by
// `factor`, leaving the central ray and the other entries unchanged
BeamVars scale_column_positions(BeamVars state, const double factor) {
  for (size_t a = 1; a < 3; ++a) {
    for (size_t i = 0; i < 3; ++i) {
      gsl::at(state, a * num_vars + i) *= factor;
    }
  }
  return state;
}

// RHS of the light beam (Y, W_1, W_2), called by ODE integrator. The state is
// scaled such that the position blocks of the columns are X_A / L_*, which
// sets componentwise error scales.
// The center and four stencil sides retain separate search orders through
// stages and retries. A central restart constructs a new ordinary RHS.
template <typename BackgroundSpacetime>
struct LightBeamEquation {
  void operator()(const BeamVars& scaled_state, BeamVars& dt_scaled_state,
                  const double time) const {
    const BeamVars state =
        scale_column_positions(scaled_state, stencil.length_scale);
    Vars center{};
    for (size_t r = 0; r < num_vars; ++r) {
      gsl::at(center, r) = gsl::at(state, r);
    }
    // Compute the center once per stage
    const auto center_rates =
        geodesic_rhs(*background_spacetime, center, time, block_order);
    if (not center_rates.has_value()) {
      throw BackgroundUnavailable{};
    }
    BeamVars dt_state{};
    for (size_t r = 0; r < num_vars; ++r) {
      gsl::at(dt_state, r) = gsl::at(center_rates.value(), r);
    }
    for (size_t a = 0; a < 2; ++a) {
      Vars column{};
      for (size_t r = 0; r < num_vars; ++r) {
        gsl::at(column, r) = gsl::at(state, (a + 1) * num_vars + r);
      }
      std::optional<Vars> column_rates{};
      try {
        column_rates = numerical_column_rates(
            *background_spacetime, center, column, time, stencil,
            make_not_null(&gsl::at(*side_block_orders, a)));
      } catch (const std::runtime_error& e) {
        if (not RayTracer_detail::is_recoverable(e)) {
          throw;
        }
        throw BeamSideUnavailable{};
      }
      if (not column_rates.has_value()) {
        throw BeamSideUnavailable{};
      }
      for (size_t r = 0; r < num_vars; ++r) {
        gsl::at(dt_state, (a + 1) * num_vars + r) =
            gsl::at(column_rates.value(), r);
      }
    }
    dt_scaled_state =
        scale_column_positions(dt_state, 1.0 / stencil.length_scale);
  }

  const BackgroundSpacetime* background_spacetime;
  StencilOptions stencil;
  gsl::not_null<std::vector<size_t>*> block_order;
  gsl::not_null<std::array<std::array<std::vector<size_t>, 2>, 2>*>
      side_block_orders;
};

template <typename State>
double coordinate_radius(const State& state) {
  return sqrt(square(state[0]) + square(state[1]) + square(state[2]));
}

// Dense output retries inside do_step. Check the actual attempted step
// before each trial, including any reduction made by the Boost adjuster.
template <typename Stepper>
class RayController
    : public boost::numeric::odeint::controlled_runge_kutta<Stepper,
                                                            RayErrorChecker> {
  using Base =
      boost::numeric::odeint::controlled_runge_kutta<Stepper, RayErrorChecker>;
  using State = typename Stepper::state_type;

 public:
  RayController(const RayErrorChecker& checker, const double direction)
      : Base(checker), direction_(direction) {}

  template <typename System>
  auto try_step(System system, const State& state, const State& rate,
                double& time, State& next, State& next_rate, double& step) {
    check_progress(time, time + step, direction_);
    return Base::try_step(system, state, rate, time, next, next_rate, step);
  }

 private:
  double direction_;
};

// Integrate a ray or a light beam with the RHS `rhs`. See `integrate_ray`.
template <typename State, typename Rhs>
RayStatus integrate(
    const gsl::not_null<State*> ray, const double start_time,
    const double integration_time, const Rhs& rhs, const TraceOptions& options,
    const std::optional<RayTraces>& ray_traces, const size_t trace_index,
    const std::optional<gsl::not_null<CrossingSearch*>> crossing_search) {
  namespace odeint = boost::numeric::odeint;
  using OdeState = odeint::runge_kutta_dopri5<State>;
  using Controller = RayController<OdeState>;
  odeint::dense_output_runge_kutta<Controller> stepper{
      Controller{{options.abs_tol, options.rel_tol}, integration_time}};
  const double end_time = ray_end_time(start_time, integration_time);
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
  const auto record = [&](const State& state) {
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
  double initial_dt = 0.;
  {
    const ScopedFpeState no_traps(false);
    initial_dt =
        sqrt(options.abs_tol + options.rel_tol * abs(integration_time)) *
        direction;
  }
  // Find the first outward crossing of the target sphere in the last accepted
  // step, which started at `step_start_time` in `step_start_state`. Returns
  // true and sets `*ray` to the state at the crossing if there is one.
  const auto find_crossing = [&](const gsl::not_null<CrossingSearch*> search,
                                 const State& step_start_state,
                                 const double step_start_time) {
    const auto radius_function = [&search](const State& state) {
      return square(state[0]) + square(state[1]) + square(state[2]) -
             square(search->radius);
    };
    // Sample the step in tracing order, including both ends
    const size_t num_samples = search->num_samples + 2;
    const double step_end_time = stepper.current_time();
    std::vector<double> times(num_samples);
    std::vector<double> samples(num_samples);
    State state{};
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
    State dt_state{};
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
  State step_start_state{};
  while (direction > 0. ? stepper.current_time() < end_time
                        : stepper.current_time() > end_time) {
    const double step_start_time = stepper.current_time();
    if (needs_clipping(step_start_time, stepper.current_time_step(), end_time,
                       direction)) {
      const State current_state = stepper.current_state();
      stepper.initialize(current_state, step_start_time,
                         end_time - step_start_time);
    }
    if (crossing_search.has_value()) {
      step_start_state = *ray;
    }
    stepper.do_step(std::cref(rhs));
    // Do not publish state or interpolate a degenerate dense interval.
    check_progress(step_start_time, stepper.current_time(), direction);
    *ray = stepper.current_state();
    // Record output steps that were covered by this step
    while (num_recorded < num_output_steps and
           direction * (output_time(num_recorded) - stepper.current_time()) <=
               0.0) {
      State output_state{};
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

}  // namespace

template <typename BackgroundSpacetime>
RayStatus integrate_ray(
    const gsl::not_null<Vars*> ray, const double start_time,
    const double integration_time,
    const BackgroundSpacetime& background_spacetime,
    const TraceOptions& options, const std::optional<RayTraces>& ray_traces,
    const size_t trace_index,
    const std::optional<gsl::not_null<CrossingSearch*>> crossing_search) {
  std::vector<size_t> block_order{};
  return integrate(ray, start_time, integration_time,
                   GeodesicEquation<BackgroundSpacetime>{
                       &background_spacetime, make_not_null(&block_order)},
                   options, ray_traces, trace_index, crossing_search);
}

template <typename BackgroundSpacetime>
RayStatus integrate_light_beam(
    const gsl::not_null<BeamVars*> beam, const double start_time,
    const double integration_time,
    const BackgroundSpacetime& background_spacetime,
    const TraceOptions& options, const StencilOptions& stencil,
    const gsl::not_null<CrossingSearch*> crossing_search) {
  TraceOptions beam_options = options;
  beam_options.num_output_steps = 0;
  BeamVars scaled_beam =
      scale_column_positions(*beam, 1.0 / stencil.length_scale);
  // Preserve the center and each [column][plus, minus] history across
  // rejected steps. A separate ordinary restart starts empty.
  std::vector<size_t> block_order{};
  std::array<std::array<std::vector<size_t>, 2>, 2> side_block_orders{};
  const LightBeamEquation<BackgroundSpacetime> rhs{
      &background_spacetime, stencil, make_not_null(&block_order),
      make_not_null(&side_block_orders)};
  const RayStatus status =
      integrate(make_not_null(&scaled_beam), start_time, integration_time, rhs,
                beam_options, std::nullopt, 0, std::optional{crossing_search});
  *beam = scale_column_positions(scaled_beam, stencil.length_scale);
  return status;
}

// Instantiate for all backgrounds that `trace_frame`, `trace_reference_beams`
// and `trace_light_beams` dispatch to. The light beams also dispatch to the
// base class for other backgrounds.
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
      std::optional<gsl::not_null<CrossingSearch*>> crossing_search);          \
  template std::optional<Vars> geodesic_rhs(                                   \
      const BACKGROUND(data) & background_spacetime, const Vars& state,        \
      double time, gsl::not_null<std::vector<size_t>*> block_order);           \
  template std::optional<Vars> numerical_column_rates(                         \
      const BACKGROUND(data) & background_spacetime, const Vars& center,       \
      const Vars& column, double time, const StencilOptions& stencil,          \
      gsl::not_null<std::array<std::vector<size_t>, 2>*> side_block_orders);   \
  template RayStatus integrate_light_beam(                                     \
      gsl::not_null<BeamVars*> beam, double start_time,                        \
      double integration_time, const BACKGROUND(data) & background_spacetime,  \
      const TraceOptions& options, const StencilOptions& stencil,              \
      gsl::not_null<CrossingSearch*> crossing_search);
GENERATE_INSTANTIATIONS(INSTANTIATE, (WrappedGr<gr::Solutions::KerrSchild>,
                                      WrappedGr<gr::Solutions::Minkowski<3>>,
                                      NumericData, BackgroundSpacetime))
#undef INSTANTIATE
#undef BACKGROUND

}  // namespace ray_tracing::RayTracer_detail
