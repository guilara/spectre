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
#include <string>
#include <typeinfo>
#include <variant>
#include <vector>

#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceRays.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing::RayTracer_detail {
/// The beam and request tables share this half-open binary64 contract.
inline double table_index(const size_t value, const std::string& field) {
  if (value >= (1ULL << 53)) {
    throw std::invalid_argument(field + "=" + std::to_string(value) +
                                " must be in [0, 2^53)");
  }
  return static_cast<double>(value);
}

/// Check both the row stride and the storage of a host view before allocation.
/// A row of seven doubles also bounds all individual beam views.
inline size_t checked_rows(const size_t rows, const size_t steps = 1) {
  constexpr size_t limit =
      std::numeric_limits<std::ptrdiff_t>::max() / (num_vars * sizeof(double));
  if (steps > limit or rows > limit / (steps == 0 ? 1 : steps)) {
    throw std::overflow_error(
        "Ray view exceeds signed byte range: rows=" + std::to_string(rows) +
        ", steps=" + std::to_string(steps));
  }
  return rows;
}

/// Dispatch exact registered types and use the virtual base otherwise.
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

/// Run rows on the host. Only the first failing worker stores an exception.
/// Rethrow after the synchronous loop joins.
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

/// Reject invalid integration tolerances and stopping parameters.
inline void validate_options(const TraceOptions& options) {
  if (not std::isfinite(options.abs_tol) or options.abs_tol <= 0. or
      not std::isfinite(options.rel_tol) or options.rel_tol <= 0. or
      not std::isfinite(options.max_redshift) or
      (options.escape_radius and (not std::isfinite(*options.escape_radius) or
                                  *options.escape_radius <= 0.))) {
    throw std::invalid_argument("Invalid ray integration settings");
  }
}

/// Check the frame and crossing settings before launching workers.
template <typename Options>
void validate_crossing(const Camera& camera, const size_t frame,
                       const Options& settings) {
  // Reject even an empty partition before a beam table can be written.
  if (std::holds_alternative<OrthographicProjection>(camera.projection())) {
    throw std::invalid_argument("Orthographic projection has no angular beam");
  }
  if (frame >= camera.num_frames() or
      settings.num_crossing_samples > std::numeric_limits<size_t>::max() - 2 or
      not std::isfinite(settings.pole_tolerance) or
      settings.pole_tolerance < 0. or
      not std::isfinite(settings.grazing_tolerance) or
      settings.grazing_tolerance < 0.) {
    throw std::invalid_argument("Invalid frame or crossing settings");
  }
}

/// Convert a parent and right/down offsets to fractional pixel indices.
inline std::array<double, 2> pixel_index(const BeamSample& sample,
                                         const size_t width) {
  return {
      {static_cast<double>(sample.ray_index % width) + sample.pixel_offset[0],
       static_cast<double>(sample.ray_index / width) + sample.pixel_offset[1]}};
}

/// Trace an initialized scene in request order with exclusive launch storage.
std::vector<ReferenceRay> trace_initialized_rays(
    const BackgroundSpacetime& background, const Camera& camera, size_t frame,
    const std::vector<BeamSample>& samples, const TraceOptions& options,
    const LightBeamOptions& beam_options,
    gsl::not_null<std::vector<Vars>*> scratch);

/// Fill exclusive launch and output buffers for a validated scene.
void trace_initialized_beams(
    const BackgroundSpacetime& background, const Camera& camera,
    const std::vector<std::array<double, 2>>& pixel_indices,
    const TraceOptions& options, const LightBeamOptions& beam_options,
    gsl::not_null<std::vector<BeamVars>*> scratch,
    gsl::not_null<std::vector<LightBeam>*> output);

/// Copy rank-local results and sample identities to an owned host table.
BeamTable beam_table(const std::vector<BeamSample>& samples,
                     const std::vector<size_t>& sample_ids,
                     const std::vector<LightBeam>& beams, size_t rank);
}  // namespace ray_tracing::RayTracer_detail
