// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <string>
#include <vector>

namespace ray_tracing::screen::diffuse {
struct Pixel;
}
namespace screen_tiles {
struct Config;
/// Compact v1, synchronous local output. Only manifest-bearing sets
/// that pass validation are complete. Consumers must use fresh directories.
namespace compact_image {
using Pixel = ray_tracing::screen::diffuse::Pixel;
using Fractions = std::array<double, 4>;
struct Plan {
  size_t tiles, disk, slot, memory;
};
Plan plan(size_t width, size_t height, size_t side, size_t workers);
void begin(const Config& config);
/// Supply the source revision only for offline historical conversions.
class Shard {
 public:
  Shard(const Config& config, size_t tile,
        const std::string& converted_from = {});
  void append(size_t index, const Pixel& pixel, const Fractions& fractions);
  void close();
  std::vector<unsigned char> release();

 private:
  std::string path_;
  size_t width_, x_, y_, columns_, count_, written_ = 0;
  std::vector<unsigned char> bytes_;
};
void publish(const Config& config, const std::string& converted_from = {});
using Visitor = std::function<void(size_t, const Pixel&, const Fractions&)>;
std::vector<unsigned char> descriptor(const Config& config,
                                      const std::string& source);
void decode(std::span<const unsigned char> record, size_t index,
            const Visitor& visit);
/// Streaming validation against an expected descriptor. Visitor results
/// remain provisional until read returns successfully.
void read(const Config& config,
          const std::function<void(size_t, const Pixel&, const Fractions&)>&
              visit = {},
          const std::string& converted_from = {});
}  // namespace compact_image
}  // namespace screen_tiles
