// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/SyntheticSky.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/Window.hpp"

namespace YAML {
class Node;
}
namespace screen_tiles::stars {
struct Detector {
  size_t width = 3840, height = 2160;
  bool full = false;
  bool operator==(const Detector&) const = default;
  template <class P>
  void pup(P& p) {
    p | width;
    p | height;
    p | full;
  }
};
struct Request {
  std::string file{}, directory{}, storage{};
  size_t attempt = 1;
  bool validate = false;
  std::string manifest{}, payload{};
  size_t budget{};
  std::string tree_format{}, catalog_storage{}, descriptor{}, inventory{};
  bool hybrid = false;
  bool elliptical = false;
  Detector detector{};
  bool operator==(const Request&) const = default;
  template <class P>
  void pup(P& p) {
    p | file;
    p | directory;
    p | storage;
    p | attempt;
    p | validate;
    p | manifest;
    p | payload;
    p | budget;
    p | tree_format;
    p | catalog_storage;
    p | descriptor;
    p | inventory;
    p | hybrid;
    p | elliptical;
    detector.pup(p);
  }
};
stellar::Spatial::Handle open_sky(const Request& request);
Request parse(const YAML::Node& root);
void check_environment();
size_t memory_required(size_t workers);
size_t memory_bytes(size_t mib);
inline constexpr size_t frame_budget = 512UL << 20;
void admit(size_t bytes, size_t workers, size_t nodes);
/// One global deposition, independent of the traversal of native tiles.
inline constexpr std::array<stellar::Box, 4> tiles{{{3734, 2054, 3744, 2080},
                                                    {3734, 2080, 3744, 2086},
                                                    {3744, 2054, 3766, 2080},
                                                    {3744, 2080, 3766, 2086}}};
struct WindowResult {
  stellar::Frame frame;
  size_t inside{}, spill{};
};
WindowResult render_window(
    const stellar::Spatial& sky, const std::vector<stellar::Site>& sites,
    const std::vector<stellar::Cell>& cells,
    const std::function<void(const stellar::Image&)>& observe = {},
    const std::optional<stellar::HybridBeam>& hybrid = {},
    const std::function<void(const stellar::Discovery&)>& discover = {});
void route(const stellar::Result& light, bool reverse,
           const std::function<void(size_t, size_t, size_t)>& pixel);
image::Plan plan(const Request& request);
void publish(const Request& request, const stellar::Result& light,
             size_t interior, size_t spill,
             const std::vector<stellar::Site>& sites);
}  // namespace screen_tiles::stars
