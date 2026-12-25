// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ReferenceBeams.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "Parallel/Printf/Printf.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/KerrSolver.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Math.hpp"
#include "Utilities/StdArrayHelpers.hpp"

namespace ray_tracing {

std::ostream& operator<<(std::ostream& os, const BeamStatus status) {
  switch (status) {
    case BeamStatus::Valid:
      return os << "Valid";
    case BeamStatus::DegeneratePole:
      return os << "DegeneratePole";
    case BeamStatus::Missing:
      return os << "Missing";
    case BeamStatus::Ambiguous:
      return os << "Ambiguous";
    case BeamStatus::Grazing:
      return os << "Grazing";
    case BeamStatus::NotSmooth:
      return os << "NotSmooth";
    default:
      ERROR("Unknown BeamStatus " << static_cast<int>(status));
  }
}

OutwardCrossing first_outward_crossing(const std::vector<double>& samples) {
  OutwardCrossing result{};
  size_t num_sign_changes = 0;
  for (size_t j = 0; j + 1 < samples.size(); ++j) {
    const bool outside = samples[j] >= 0.0;
    const bool next_outside = samples[j + 1] >= 0.0;
    if (outside != next_outside) {
      ++num_sign_changes;
      if (not outside and not result.interval.has_value()) {
        result.interval = j;
      }
    }
  }
  result.ambiguous = result.interval.has_value() and num_sign_changes > 1;
  return result;
}

std::vector<ReferenceBeam> trace_reference_beams(
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<Camera*> camera_ptr, const size_t frame,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const TraceOptions& options, const BeamOptions& beam_options) {
  RayTracer_detail::validate_options(options);
  RayTracer_detail::resolve_solver(*background_spacetime_ptr, options, false);
  RayTracer_detail::validate_crossing(*camera_ptr, frame, beam_options);
  if (not(beam_options.target_radius > 0.0) or
      not std::isfinite(beam_options.target_radius)) {
    ERROR("The target radius of the reference beams must be positive, but is "
          << beam_options.target_radius << ".");
  }
  if (not(beam_options.angular_step > 0.0) or
      not std::isfinite(beam_options.angular_step)) {
    ERROR("The angular step of the reference beams must be positive, but is "
          << beam_options.angular_step << ".");
  }
  using RayTracer_detail::BackgroundUnavailable;
  using RayTracer_detail::CrossingSearch;
  using RayTracer_detail::integrate_ray;
  using RayTracer_detail::Vars;
  auto& background_spacetime = *background_spacetime_ptr;
  auto& camera = *camera_ptr;
  background_spacetime.initialize(camera.time_bounds(frame));
  camera.initialize(frame, background_spacetime);
  TraceOptions ray_options = options;
  ray_options.num_output_steps = 0;
  const double step = beam_options.angular_step;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  constexpr size_t rays_per_beam = 5;

  // Screen projection and launch directions, ordered (central, +c_1, -c_1,
  // +c_2, -c_2). Computed serially so projection errors (e.g. orthographic
  // cameras) are raised outside the parallel loop.
  const size_t num_beams = pixel_indices.size();
  std::vector<ReferenceBeam> beams(num_beams);
  std::vector<std::array<std::array<double, 3>, rays_per_beam>>
      launch_directions(num_beams);
  for (size_t p = 0; p < num_beams; ++p) {
    if (not std::isfinite(pixel_indices[p][0]) or
        not std::isfinite(pixel_indices[p][1])) {
      throw std::invalid_argument("Non-finite beam pixel");
    }
    auto& beam = beams[p];
    beam.crossing_times = {{nan, nan, nan, nan, nan}};
    beam.crossing_position = {{nan, nan, nan}};
    beam.sky_direction = {{nan, nan, nan}};
    beam.sky_jacobian = {{{{nan, nan, nan}}, {{nan, nan, nan}}}};
    beam.screen =
        camera.screen_direction(pixel_indices[p], beam_options.pole_tolerance);
    if (beam.screen.degenerate_pole) {
      beam.status = BeamStatus::DegeneratePole;
      continue;
    }
    const auto& nu = beam.screen.direction;
    beam.launch_energy = camera.launch_energy(nu);
    auto& directions = launch_directions[p];
    directions[0] = nu;
    for (size_t a = 0; a < 2; ++a) {
      const auto& tangent = gsl::at(beam.screen.tangents, a);
      gsl::at(directions, 1 + 2 * a) =
          (nu + step * tangent) / sqrt(1.0 + square(step));
      gsl::at(directions, 2 + 2 * a) =
          (nu - step * tangent) / sqrt(1.0 + square(step));
    }
  }

  // Trace all rays of all beams in separate solves
  const size_t num_rays = rays_per_beam * num_beams;
  std::vector<Vars> ray_states(num_rays);
  std::vector<RayStatus> ray_statuses(num_rays, RayStatus::Failed);
  std::vector<CrossingSearch> searches(num_rays);
  const double start_time = camera.time();
  const double integration_time = -camera.integration_time();
  RayTracer_detail::with_scene<analytic_background_spacetimes>(
      background_spacetime, [&](const auto& derived_background) {
        RayTracer_detail::trace_on_host(
            "Trace reference beams", num_rays, [&](const size_t r) {
              const size_t p = r / rays_per_beam;
              if (beams[p].status == BeamStatus::DegeneratePole) {
                return;
              }
              const char* stage = "Launching";
              try {
                const auto momentum = camera.launch_momentum(
                    gsl::at(launch_directions[p], r % rays_per_beam));
                const auto& position = camera.position();
                ray_states[r] = {{get<0>(position), get<1>(position),
                                  get<2>(position), get<0>(momentum),
                                  get<1>(momentum), get<2>(momentum), 0.0}};
                searches[r].radius = beam_options.target_radius;
                searches[r].grazing_tolerance = beam_options.grazing_tolerance;
                searches[r].num_samples = beam_options.num_crossing_samples;
                stage = "Integrating";
                ray_statuses[r] = integrate_ray(
                    make_not_null(&ray_states[r]), start_time, integration_time,
                    derived_background, ray_options, std::nullopt, 0,
                    std::optional{make_not_null(&searches[r])});
              } catch (const BackgroundUnavailable& /*e*/) {
                ray_statuses[r] = RayStatus::OutsideBackground;
              } catch (const std::runtime_error& e) {
                if (not RayTracer_detail::is_recoverable(e)) {
                  throw;
                }
                ray_statuses[r] = RayStatus::Failed;
                if (options.verbosity >= ::Verbosity::Quiet) {
                  Parallel::printf(
                      "%s reference ray %zu of beam %zu "
                      "failed: %s\n",
                      stage, r % rays_per_beam, p, e.what());
                }
              }
              // A ray that was stopped by another condition did not cross
              if (ray_statuses[r] != RayStatus::Escaped) {
                searches[r].time = std::nullopt;
              }
            });
      });

  // Difference the sky directions at the crossings
  for (size_t p = 0; p < num_beams; ++p) {
    auto& beam = beams[p];
    if (beam.status == BeamStatus::DegeneratePole) {
      continue;
    }
    bool missing = false;
    bool ambiguous = false;
    bool grazing = false;
    std::array<std::array<double, 3>, rays_per_beam> sky_directions{};
    for (size_t k = 0; k < rays_per_beam; ++k) {
      const size_t r = rays_per_beam * p + k;
      const auto& search = searches[r];
      const auto& state = ray_states[r];
      gsl::at(beam.ray_statuses, k) = ray_statuses[r];
      if (not search.time.has_value()) {
        missing = true;
        continue;
      }
      gsl::at(beam.crossing_times, k) = search.time.value();
      ambiguous = ambiguous or search.ambiguous;
      grazing = grazing or search.grazing;
      const std::array<double, 3> momentum{{state[3], state[4], state[5]}};
      gsl::at(sky_directions, k) = -momentum / magnitude(momentum);
      if (k == 0) {
        beam.crossing_position = {{state[0], state[1], state[2]}};
        beam.sky_direction = sky_directions[0];
      }
    }
    if (missing) {
      beam.status = BeamStatus::Missing;
      continue;
    }
    if (ambiguous) {
      beam.status = BeamStatus::Ambiguous;
      continue;
    }
    if (grazing) {
      beam.status = BeamStatus::Grazing;
      continue;
    }
    beam.status = BeamStatus::Valid;
    for (size_t a = 0; a < 2; ++a) {
      const auto& plus = gsl::at(sky_directions, 1 + 2 * a);
      const auto& minus = gsl::at(sky_directions, 2 + 2 * a);
      const double difference = magnitude(plus - minus);
      const double asymmetry =
          magnitude(plus + minus - 2.0 * sky_directions[0]);
      if (not(asymmetry <=
              beam_options.smoothness_tolerance * difference + 1.e-14)) {
        beam.status = BeamStatus::NotSmooth;
      }
    }
    if (beam.status == BeamStatus::Valid) {
      for (size_t a = 0; a < 2; ++a) {
        gsl::at(beam.sky_jacobian, a) = (gsl::at(sky_directions, 1 + 2 * a) -
                                         gsl::at(sky_directions, 2 + 2 * a)) /
                                        (2.0 * step);
      }
    }
  }
  return beams;
}

}  // namespace ray_tracing
