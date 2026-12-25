// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/LightBeams.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "DataStructures/DataBox/Prefixes.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "Parallel/Printf/Printf.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/KerrSolver.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "PointwiseFunctions/GeneralRelativity/Tags.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/StdArrayHelpers.hpp"

namespace ray_tracing {

std::ostream& operator<<(std::ostream& os, const LightBeamStatus status) {
  switch (status) {
    case LightBeamStatus::Valid:
      return os << "Valid";
    case LightBeamStatus::DegeneratePole:
      return os << "DegeneratePole";
    case LightBeamStatus::Missing:
      return os << "Missing";
    case LightBeamStatus::Ambiguous:
      return os << "Ambiguous";
    case LightBeamStatus::Grazing:
      return os << "Grazing";
    case LightBeamStatus::Unavailable:
      return os << "Unavailable";
    default:
      ERROR("Unknown LightBeamStatus " << static_cast<int>(status));
  }
}

namespace {
using RayTracer_detail::BeamVars;
using RayTracer_detail::Vars;

std::array<double, 3> block(const std::array<double, 7>& entries,
                            const size_t offset) {
  return {{gsl::at(entries, offset), gsl::at(entries, offset + 1),
           gsl::at(entries, offset + 2)}};
}

// 2 v^i Q_i + Pi_i Pi_j X^m d_m G^ij
double null_constraint(const BackgroundSpacetime& background_spacetime,
                       const std::array<double, 7>& state,
                       const std::array<double, 7>& column, const double time) {
  using Frame = ::Frame::Inertial;
  const tnsr::I<double, 3, Frame> position{{{state[0], state[1], state[2]}}};
  const auto background_vars = background_spacetime.variables(position, time);
  if (not background_vars.has_value()) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const auto& inv_spatial_metric =
      get<gr::Tags::InverseSpatialMetric<double, 3, Frame>>(*background_vars);
  const auto& deriv_inv_spatial_metric =
      get<::Tags::deriv<gr::Tags::InverseSpatialMetric<double, 3, Frame>,
                        tmpl::size_t<3>, Frame>>(*background_vars);
  double result = 0.0;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      double variation_inv_spatial_metric = 0.0;
      for (size_t m = 0; m < 3; ++m) {
        variation_inv_spatial_metric +=
            gsl::at(column, m) * deriv_inv_spatial_metric.get(m, i, j);
      }
      result += 2.0 * inv_spatial_metric.get(i, j) * gsl::at(state, 3 + j) *
                    gsl::at(column, 3 + i) +
                gsl::at(state, 3 + i) * gsl::at(state, 3 + j) *
                    variation_inv_spatial_metric;
    }
  }
  return result;
}

// Fill the readout of the beam from its state at the crossing
template <typename DerivedBackground>
void read_out(const gsl::not_null<LightBeam*> beam, const BeamVars& state,
              const RayTracer_detail::CrossingSearch& search,
              const bool side_unavailable,
              const std::optional<KerrSchild>& hole,
              const DerivedBackground& background_spacetime) {
  if (not search.time.has_value()) {
    beam->status = LightBeamStatus::Missing;
    return;
  }
  const double time = search.time.value();
  beam->crossing_time = time;
  for (size_t r = 0; r < num_vars; ++r) {
    gsl::at(beam->crossing_state, r) = gsl::at(state, r);
  }
  const auto& center = beam->crossing_state;
  const auto momentum = block(center, 3);
  const double momentum_norm = magnitude(momentum);
  const auto sky_direction = -momentum / momentum_norm;
  beam->sky_direction = sky_direction;
  if (side_unavailable) {
    beam->status = LightBeamStatus::Unavailable;
    return;
  }
  for (size_t a = 0; a < 2; ++a) {
    auto& column = gsl::at(beam->columns, a);
    for (size_t r = 0; r < num_vars; ++r) {
      gsl::at(column, r) = gsl::at(state, (a + 1) * num_vars + r);
    }
    gsl::at(beam->null_constraint, a) =
        null_constraint(background_spacetime, center, column, time);
  }
  // Flag the root before dividing by x . dx/dt
  if (search.ambiguous) {
    beam->status = LightBeamStatus::Ambiguous;
    return;
  }
  if (search.grazing) {
    beam->status = LightBeamStatus::Grazing;
    return;
  }
  std::vector<size_t> block_order{};
  std::optional<RayTracer_detail::Vars> rates{};
  if (hole) {
    RayTracer_detail::KerrEquation{*hole, 1.}(center, rates.emplace(), time);
  } else {
    rates = RayTracer_detail::geodesic_rhs(background_spacetime, center, time,
                                           make_not_null(&block_order));
  }
  if (not rates.has_value()) {
    beam->status = LightBeamStatus::Missing;
    return;
  }
  const auto position = block(center, 0);
  const double radial_velocity = dot(position, block(rates.value(), 0));
  for (size_t a = 0; a < 2; ++a) {
    const auto& column = gsl::at(beam->columns, a);
    auto& sphere_column = gsl::at(beam->sphere_columns, a);
    sphere_column = column - rates.value() * (dot(position, block(column, 0)) /
                                              radial_velocity);
    const auto momentum_variation = block(sphere_column, 3);
    gsl::at(beam->sky_jacobian, a) =
        -(momentum_variation -
          sky_direction * dot(sky_direction, momentum_variation)) /
        momentum_norm;
  }
  beam->status = LightBeamStatus::Valid;
}
}  // namespace

std::vector<LightBeam> trace_light_beams(
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<Camera*> camera_ptr, const size_t frame,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const TraceOptions& options, const LightBeamOptions& beam_options) {
  RayTracer_detail::validate_options(options);
  RayTracer_detail::resolve_solver(*background_spacetime_ptr, options, true);
  RayTracer_detail::validate_crossing(*camera_ptr, frame, beam_options);
  if (not(beam_options.target_radius > 0.0) or
      not std::isfinite(beam_options.target_radius)) {
    ERROR("The target radius of the light beams must be positive, but is "
          << beam_options.target_radius << ".");
  }
  if (beam_options.max_stencil_retries == std::numeric_limits<size_t>::max()) {
    throw std::invalid_argument("Invalid stencil retry count");
  }
  if (not(beam_options.length_scale > 0.0) or
      not std::isfinite(beam_options.length_scale)) {
    ERROR("The length scale of the light beams must be positive, but is "
          << beam_options.length_scale << ".");
  }
  if (not(beam_options.stencil_scale > 0.0) or
      not std::isfinite(beam_options.stencil_scale)) {
    ERROR("The stencil scale of the light beams must be positive, but is "
          << beam_options.stencil_scale << ".");
  }
  auto& background_spacetime = *background_spacetime_ptr;
  auto& camera = *camera_ptr;
  background_spacetime.initialize(camera.time_bounds(frame));
  camera.initialize(frame, background_spacetime);
  std::vector<RayTracer_detail::BeamVars> states{};
  std::vector<LightBeam> result{};
  RayTracer_detail::trace_initialized_beams(
      background_spacetime, camera, pixel_indices, options, beam_options,
      make_not_null(&states), make_not_null(&result));
  return result;
}

void RayTracer_detail::trace_initialized_beams(
    const BackgroundSpacetime& background_spacetime, const Camera& camera,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const TraceOptions& options, const LightBeamOptions& beam_options,
    const gsl::not_null<std::vector<BeamVars>*> scratch,
    const gsl::not_null<std::vector<LightBeam>*> output) {
  const auto solver = resolve_solver(background_spacetime, options, true);
  TraceOptions ray_options = options;
  ray_options.num_output_steps = 0;
  const StencilOptions stencil{beam_options.length_scale,
                               beam_options.stencil_scale,
                               beam_options.max_stencil_retries};
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::array<double, 3> nan_3{{nan, nan, nan}};
  const std::array<double, 7> nan_7{{nan, nan, nan, nan, nan, nan, nan}};

  // Screen projection and launch state. Computed serially so projection errors
  // (e.g. orthographic cameras) are raised outside the parallel loop.
  const size_t num_beams = pixel_indices.size();
  auto& beams = *output;
  beams.clear();
  beams.resize(num_beams);
  auto& launch_states = *scratch;
  launch_states.resize(num_beams);
  const auto& camera_position = camera.position();
  for (size_t p = 0; p < num_beams; ++p) {
    if (not std::isfinite(pixel_indices[p][0]) or
        not std::isfinite(pixel_indices[p][1])) {
      throw std::invalid_argument("Non-finite beam pixel");
    }
    auto& beam = beams[p];
    beam.crossing_state = nan_7;
    beam.columns = {{nan_7, nan_7}};
    beam.sphere_columns = {{nan_7, nan_7}};
    beam.sky_direction = nan_3;
    beam.sky_jacobian = {{nan_3, nan_3}};
    beam.null_constraint = {{nan, nan}};
    beam.screen =
        camera.screen_direction(pixel_indices[p], beam_options.pole_tolerance);
    if (beam.screen.degenerate_pole) {
      beam.status = LightBeamStatus::DegeneratePole;
      continue;
    }
    const auto& direction = beam.screen.direction;
    beam.launch_energy = camera.launch_energy(direction);
    const auto momentum = camera.launch_momentum(direction);
    auto& state = launch_states[p];
    state = BeamVars{};
    for (size_t i = 0; i < 3; ++i) {
      gsl::at(state, i) = camera_position.get(i);
      gsl::at(state, 3 + i) = momentum.get(i);
    }
    for (size_t a = 0; a < 2; ++a) {
      const auto variation =
          camera.launch_variation(direction, gsl::at(beam.screen.tangents, a));
      for (size_t i = 0; i < 3; ++i) {
        gsl::at(state, (a + 1) * num_vars + 3 + i) = variation.get(i);
      }
    }
  }

  const double start_time = camera.time();
  const double integration_time = -camera.integration_time();
  with_scene<analytic_background_spacetimes>(
      background_spacetime, [&](const auto& derived_background) {
        RayTracer_detail::trace_on_host(
            "Trace light beams", num_beams, [&](const size_t p) {
              auto& beam = beams[p];
              if (beam.status == LightBeamStatus::DegeneratePole) {
                return;
              }
              const auto make_search = [&beam_options]() {
                CrossingSearch search{};
                search.radius = beam_options.target_radius;
                search.grazing_tolerance = beam_options.grazing_tolerance;
                search.num_samples = beam_options.num_crossing_samples;
                return search;
              };
              const auto report_failure = [&options,
                                           &p](const std::exception& e) {
                if (options.verbosity >= ::Verbosity::Quiet) {
                  Parallel::printf("Integrating light beam %zu failed: %s\n", p,
                                   e.what());
                }
              };
              BeamVars state = launch_states[p];
              auto search = make_search();
              RayStatus ray_status = RayStatus::Failed;
              bool side_unavailable = false;
              try {
                ray_status = integrate_light_beam(
                    make_not_null(&state), start_time, integration_time,
                    derived_background, ray_options, stencil,
                    make_not_null(&search));
              } catch (const BackgroundUnavailable& /*e*/) {
                // The central ray left the background
                ray_status = RayStatus::OutsideBackground;
              } catch (const BeamSideUnavailable& /*e*/) {
                side_unavailable = true;
              } catch (const std::runtime_error& e) {
                if (not RayTracer_detail::is_recoverable(e)) {
                  throw;
                }
                ray_status = RayStatus::Failed;
                report_failure(e);
              }
              if (side_unavailable) {
                // Restart the central ray alone, so only the beam is
                // unavailable
                Vars center{};
                for (size_t r = 0; r < num_vars; ++r) {
                  gsl::at(center, r) = gsl::at(launch_states[p], r);
                }
                search = make_search();
                try {
                  ray_status = integrate_ray(
                      make_not_null(&center), start_time, integration_time,
                      derived_background, ray_options, std::nullopt, 0,
                      std::optional{make_not_null(&search)});
                } catch (const BackgroundUnavailable& /*e*/) {
                  ray_status = RayStatus::OutsideBackground;
                } catch (const std::runtime_error& e) {
                  if (not RayTracer_detail::is_recoverable(e)) {
                    throw;
                  }
                  ray_status = RayStatus::Failed;
                  report_failure(e);
                }
                for (size_t r = 0; r < num_vars; ++r) {
                  gsl::at(state, r) = gsl::at(center, r);
                }
              }
              // A ray that was stopped by another condition did not cross
              if (ray_status != RayStatus::Escaped) {
                search.time = std::nullopt;
              }
              beam.ray_status = ray_status;
              try {
                read_out(make_not_null(&beam), state, search, side_unavailable,
                         solver.hole, derived_background);
              } catch (const std::runtime_error& e) {
                if (not RayTracer_detail::is_recoverable(e)) {
                  throw;
                }
                // The center is complete before either derivative query.
                beam.columns = {{nan_7, nan_7}};
                beam.sphere_columns = {{nan_7, nan_7}};
                beam.sky_jacobian = {{nan_3, nan_3}};
                beam.null_constraint = {{nan, nan}};
                beam.status = search.ambiguous ? LightBeamStatus::Ambiguous
                              : search.grazing ? LightBeamStatus::Grazing
                                               : LightBeamStatus::Unavailable;
                if (options.verbosity >= ::Verbosity::Quiet) {
                  Parallel::printf("Reading light beam %zu failed: %s\n", p,
                                   e.what());
                }
              }
            });
      });
}

}  // namespace ray_tracing
