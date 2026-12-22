// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ReferenceRays.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <typeinfo>
#include <vector>

#include "DataStructures/Tensor/Tensor.hpp"
#include "Parallel/Printf/Printf.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/Factory.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"
#include "Utilities/StdArrayHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {

namespace {
// Call `callable` with the background cast to its dynamic type if that type
// is one of the `all_background_spacetimes`, and with the base class otherwise
// (as `trace_light_beams` does)
template <typename Callable>
void call_with_background(const BackgroundSpacetime& background_spacetime,
                          const Callable& callable) {
  bool dispatched = false;
  tmpl::for_each<all_background_spacetimes>([&](auto background_type_v) {
    using Derived = tmpl::type_from<decltype(background_type_v)>;
    if (not dispatched and typeid(background_spacetime) == typeid(Derived)) {
      dispatched = true;
      callable(static_cast<const Derived&>(background_spacetime));
    }
  });
  if (not dispatched) {
    callable(background_spacetime);
  }
}
}  // namespace

std::vector<ReferenceRay> trace_reference_rays(
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<Camera*> camera_ptr, const size_t frame,
    const std::vector<BeamSample>& samples, const TraceOptions& options,
    const LightBeamOptions& beam_options) {
  if (not(beam_options.target_radius > 0.0)) {
    ERROR("The target radius of the reference rays must be positive, but is "
          << beam_options.target_radius << ".");
  }
  auto& background_spacetime = *background_spacetime_ptr;
  auto& camera = *camera_ptr;
  background_spacetime.initialize(camera.time_bounds(frame));
  camera.initialize(frame, background_spacetime);
  std::vector<RayTracer_detail::Vars> states{};
  return RayTracer_detail::trace_initialized_rays(
      background_spacetime, camera, frame, samples, options, beam_options,
      make_not_null(&states));
}

std::vector<ReferenceRay> RayTracer_detail::trace_initialized_rays(
    const BackgroundSpacetime& background_spacetime, const Camera& camera,
    const size_t frame, const std::vector<BeamSample>& samples,
    const TraceOptions& options, const LightBeamOptions& beam_options,
    const gsl::not_null<std::vector<Vars>*> scratch) {
  const size_t num_rays = camera.num_rays(frame);
  const size_t width = camera.resolution()[0];
  TraceOptions ray_options = options;
  ray_options.num_output_steps = 0;
  const double nan = std::numeric_limits<double>::quiet_NaN();

  // Screen projection and launch states, computed serially so projection
  // errors (e.g. orthographic cameras) are raised outside the parallel loop.
  // The pixel index is computed as in `trace_beams`, so equal offsets give
  // bitwise equal launches.
  const size_t num_samples = samples.size();
  std::vector<ReferenceRay> rays(num_samples);
  auto& states = *scratch;
  states.resize(num_samples);
  const auto& position = camera.position();
  for (size_t s = 0; s < num_samples; ++s) {
    const auto& sample = samples[s];
    if (sample.ray_index >= num_rays) {
      ERROR("Reference ray " << s << " has ray index " << sample.ray_index
                             << " but the frame has only " << num_rays
                             << " rays.");
    }
    if (not(std::isfinite(sample.pixel_offset[0]) and
            std::isfinite(sample.pixel_offset[1]))) {
      ERROR("Reference ray " << s << " has a non-finite pixel offset ("
                             << sample.pixel_offset[0] << ", "
                             << sample.pixel_offset[1] << ").");
    }
    const auto pixel_index = RayTracer_detail::pixel_index(sample, width);
    auto& ray = rays[s];
    ray.crossing_state = {{nan, nan, nan, nan, nan, nan, nan}};
    ray.sky_direction = {{nan, nan, nan}};
    const auto screen =
        camera.screen_direction(pixel_index, beam_options.pole_tolerance);
    ray.launch_direction = screen.direction;
    if (screen.degenerate_pole) {
      ray.degenerate_pole = true;
      continue;
    }
    ray.launch_energy = camera.launch_energy(screen.direction);
    const auto momentum = camera.launch_momentum(screen.direction);
    states[s] = {{get<0>(position), get<1>(position), get<2>(position),
                  get<0>(momentum), get<1>(momentum), get<2>(momentum), 0.0}};
  }

  const double start_time = camera.time();
  const double integration_time = -camera.integration_time();
  const Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace,
                            Kokkos::Schedule<Kokkos::Dynamic>,
                            Kokkos::IndexType<size_t>>
      policy{0, num_samples};
  call_with_background(
      background_spacetime, [&](const auto& derived_background) {
        Kokkos::parallel_for(
            "Trace reference rays", policy, [&](const size_t s) {
              auto& ray = rays[s];
              if (ray.degenerate_pole) {
                return;
              }
              CrossingSearch search{};
              search.radius = beam_options.target_radius;
              search.grazing_tolerance = beam_options.grazing_tolerance;
              search.num_samples = beam_options.num_crossing_samples;
              Vars state = states[s];
              try {
                ray.ray_status = integrate_ray(
                    make_not_null(&state), start_time, integration_time,
                    derived_background, ray_options, std::nullopt, 0,
                    std::optional{make_not_null(&search)});
              } catch (const BackgroundUnavailable& /*e*/) {
                ray.ray_status = RayStatus::OutsideBackground;
              } catch (const std::exception& e) {
                ray.ray_status = RayStatus::Failed;
                if (options.verbosity >= ::Verbosity::Quiet) {
                  Parallel::printf("Integrating reference ray %zu failed: %s\n",
                                   s, e.what());
                }
              }
              // A ray that was stopped by another condition did not cross
              if (ray.ray_status != RayStatus::Escaped or
                  not search.time.has_value()) {
                return;
              }
              ray.crossed = true;
              ray.ambiguous = search.ambiguous;
              ray.grazing = search.grazing;
              ray.crossing_time = search.time.value();
              ray.crossing_state = state;
              const std::array<double, 3> pi{{state[3], state[4], state[5]}};
              ray.sky_direction = -pi / magnitude(pi);
            });
      });
  return rays;
}

}  // namespace ray_tracing
