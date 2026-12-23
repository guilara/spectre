// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <stdexcept>
#include <typeinfo>
#include <vector>

#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceRays.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing::RayTracer_detail {
// Preserve specialization for registered scenes. Other implementations of
// the public virtual interfaces use the base implementation of the kernel.
template <typename Types, typename Base, typename Callable>
void with_scene(const Base& scene, const Callable& call) {
  bool dispatched = false;
  tmpl::for_each<Types>([&](auto type) {
    using Derived = tmpl::type_from<decltype(type)>;
    if (typeid(scene) == typeid(Derived)) {
      dispatched = true;
      call(static_cast<const Derived&>(scene));
    }
  });
  if (not dispatched) {
    call(scene);
  }
}

// The synchronous host loop joins before the exception is read. Only the
// first failing worker writes it. No synchronization on successful rows.
template <typename Worker>
void trace_on_host(const char* label, const size_t count,
                   const Worker& worker) {
  std::exception_ptr failure{};
  std::atomic_flag claimed{};
  const Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace,
                            Kokkos::Schedule<Kokkos::Dynamic>,
                            Kokkos::IndexType<size_t>>
      policy{0, count};
  Kokkos::parallel_for(label, policy, [&](const size_t i) {
    try {
      worker(i);
    } catch (...) {
      if (not claimed.test_and_set()) {
        failure = std::current_exception();
      }
    }
  });
  if (failure) {
    std::rethrow_exception(failure);
  }
}

inline void validate_options(const TraceOptions& options) {
  if (not std::isfinite(options.abs_tol) or options.abs_tol <= 0. or
      not std::isfinite(options.rel_tol) or options.rel_tol <= 0. or
      not std::isfinite(options.max_redshift) or
      (options.escape_radius and (not std::isfinite(*options.escape_radius) or
                                  *options.escape_radius <= 0.))) {
    throw std::invalid_argument("Invalid ray integration settings");
  }
}

template <typename Options>
void validate_crossing(const Camera& camera, const size_t frame,
                       const Options& settings) {
  if (frame >= camera.num_frames() or
      settings.num_crossing_samples > std::numeric_limits<size_t>::max() - 2 or
      not std::isfinite(settings.pole_tolerance) or
      settings.pole_tolerance < 0. or
      not std::isfinite(settings.grazing_tolerance) or
      settings.grazing_tolerance < 0.) {
    throw std::invalid_argument("Invalid frame or crossing settings");
  }
}

// Parent indices name pixels on the original raster even for displaced
// launches. Keep the addition in precisely the same order for both solvers.
inline std::array<double, 2> pixel_index(const BeamSample& sample,
                                         const size_t width) {
  return {
      {static_cast<double>(sample.ray_index % width) + sample.pixel_offset[0],
       static_cast<double>(sample.ray_index / width) + sample.pixel_offset[1]}};
}

// Internal kernels. The caller initializes the scene and validates the options
// before entry. Scratch and output vectors must be exclusive to this call.
std::vector<ReferenceRay> trace_initialized_rays(
    const BackgroundSpacetime& background, const Camera& camera, size_t frame,
    const std::vector<BeamSample>& samples, const TraceOptions& options,
    const LightBeamOptions& beam_options,
    gsl::not_null<std::vector<Vars>*> scratch);

void trace_initialized_beams(
    const BackgroundSpacetime& background, const Camera& camera,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const TraceOptions& options, const LightBeamOptions& beam_options,
    gsl::not_null<std::vector<BeamVars>*> scratch,
    gsl::not_null<std::vector<LightBeam>*> output);

BeamTable beam_table(const std::vector<BeamSample>& samples,
                     const std::vector<size_t>& sample_ids,
                     const std::vector<LightBeam>& beams, size_t rank);
}  // namespace ray_tracing::RayTracer_detail
