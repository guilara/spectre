// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "ParallelAlgorithms/RayTracer/ReferenceRays.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing::RayTracer_detail {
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
