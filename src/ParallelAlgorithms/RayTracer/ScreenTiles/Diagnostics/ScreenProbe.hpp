// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles {
extern const Provider example_provider;
void solve_member(const FramePlan&, size_t, size_t, size_t, int, Record&);
/// Sparse compatibility probe. The common frame token binds the complete
/// input, including the bounded list of permitted physical solves.
void prepare_probe(TileState& state, const Config& c, size_t tile,
                   size_t generation, const std::string& text);
Message advance_probe(TileState& state, const Config& c, size_t tile, int pe,
                      int node, Message msg);
void finish_probe(const Config& c, size_t generation,
                  const std::vector<Totals>& results, double elapsed);
void serial_probe(size_t frame, bool quiet = true);
}  // namespace screen_tiles
