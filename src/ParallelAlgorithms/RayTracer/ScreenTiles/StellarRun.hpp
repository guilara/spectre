// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles::stars {
/// Exactly one outstanding bounded grant. No timed stops or migrations.
std::optional<Message> start(Controller& state, const Config& c, size_t workers,
                             size_t nodes, size_t count);
Message execute(TileState& state, const Config& c, size_t tile, int pe,
                Message grant);
std::optional<Message> collect(Controller& state, const Config& c,
                               const Message& reply);
}  // namespace screen_tiles::stars
