// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/DirectBudget.hpp"

namespace screen_tiles {
enum class StencilPolicy;
enum class StorageModel { Streaming, Radix, Legacy };

/// Aggregate application allowances in bytes. No topology or RSS inference.
struct PhysicalFrame;
struct StoragePlan {
  size_t tiles, slots, keys, max_taps, output_bytes;
  size_t render, selection, correction, direct_limit;
  size_t required() const;
  size_t admit(size_t capacity) const;
};

/// Constant-space planning, independent of the frozen input contract.
StoragePlan plan_storage(size_t width, size_t height, size_t side,
                         size_t workers, size_t reserved, StencilPolicy policy,
                         StorageModel model, size_t chunk = 512,
                         DirectBudget budget = {},
                         const PhysicalFrame* frame = nullptr,
                         bool compact = false, size_t region = 0);
}  // namespace screen_tiles
