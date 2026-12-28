// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <functional>
#include <string>
#include <vector>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CompactImage.hpp"

namespace screen_tiles::grouped {
using Receipt = std::vector<size_t>;
compact_image::Plan plan(size_t width, size_t height, size_t side,
                         size_t region, size_t workers);
/// False means a requested restart already has a valid published product.
bool begin(const Config& c, const std::string& source = {});
void stage(const Config& c, size_t tile,
           const std::vector<unsigned char>& shard,
           const std::function<bool(size_t)>& selected);
void seal(const Config& c, const std::string& source = {});
Receipt verify(const Config& c, size_t tile, int pe,
               const std::string& source = {});
void accept(const Config& c, size_t tile, const Receipt& receipts,
            const std::string& source = {});
void publish(const Config& c, const std::string& source = {});
struct Crop {
  size_t x, y, width, height;
};
/// Results are provisional until whole-frame validation returns.
void read(const Config& c, const compact_image::Visitor& visit = {},
          const std::string& source = {}, Crop crop = {});
}  // namespace screen_tiles::grouped
