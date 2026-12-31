// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <functional>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenMessages.hpp"

namespace screen_tiles::transport {
void monitor();
void terminal();
void checkpoint_terminal(bool rays);
void register_module();
void open(const Config& config, std::vector<uint8_t> choices,
          std::function<void(writer::Reply)> receive);
void reserve(writer::Request request);
void submit(const Config& config, size_t pe, size_t tile, image::Tile data);
void finish(writer::Ticket ticket);
void publish(writer::Proof proof);
void cancel(writer::Ticket ticket);
}  // namespace screen_tiles::transport
