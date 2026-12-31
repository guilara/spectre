// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string_view>

namespace screen_tiles {
enum class Sky : uint8_t {
  UniformWhite = 1,
  CelestialDirection = 2,
  BlackWhiteCheckerboard = 4,
  AnalyticGalacticPlane = 8,
  ColoredCheckerboard = 16
};

struct Background {
  Sky sky;
  std::string_view name;
  std::array<const char*, 3> labels;
  size_t width() const { return labels[1] == nullptr ? 1 : 3; }
};

/// Canonical source and component order, independent of YAML order.
inline constexpr std::array backgrounds{
    Background{Sky::UniformWhite, "UniformWhite", {"white"}},
    Background{Sky::CelestialDirection,
               "CelestialDirection",
               {"dirR", "dirG", "dirB"}},
    Background{
        Sky::BlackWhiteCheckerboard, "BlackWhiteCheckerboard", {"checker"}},
    Background{Sky::AnalyticGalacticPlane,
               "AnalyticGalacticPlane",
               {"bandR", "bandG", "bandB"}},
    Background{Sky::ColoredCheckerboard,
               "ColoredCheckerboard",
               {"coloredR", "coloredG", "coloredB"}}};

struct Rendering {
  uint8_t mask = 0;
  bool operator==(const Rendering&) const = default;
  bool contains(Sky sky) const {
    return (mask & static_cast<uint8_t>(sky)) != 0;
  }
  void validate() const {
    if (!mask || mask > 31)
      throw std::invalid_argument(
          "Expected ScreenTiles.Rendering.Backgrounds "
          "such as [UniformWhite]");
  }
  template <class F>
  void components(F visit) const {
    validate();
    size_t source = 0;
    for (const auto& bg : backgrounds) {
      for (size_t i = 0; i < bg.width(); ++i, ++source)
        if (contains(bg.sky))
          visit(source, bg.labels[i]);
    }
  }
  // Keep the historical slot floor. Include four assessment fractions.
  size_t slot_bytes() const {
    const auto payload = (50 + 8 * count()) * 1024;
    return payload > 131072 ? payload : 131072;
  }
  size_t count() const {
    size_t n = 0;
    components([&n](size_t, const char*) { ++n; });
    return n;
  }
};
inline constexpr Rendering historical{15};
}  // namespace screen_tiles
