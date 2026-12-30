// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles::test {
Config inject_margin(std::array<TileState, 6>& tiles);
}
