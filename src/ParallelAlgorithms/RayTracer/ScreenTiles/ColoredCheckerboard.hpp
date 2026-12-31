// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

namespace screen_tiles {
/// RenderBlackHole.linear_sky_colors, James et al. (2015), Fig. 10a.
/// Decode the historical sRGB swatches once, before any filtering.
inline std::array<double, 3> colored_checkerboard(
    const std::array<double, 3>& direction) {
  using RGB = std::array<double, 3>;
  static const auto palette = [] {
    constexpr std::array<unsigned, 128> swatches{
        0x3d721a, 0x958025, 0x957e16, 0x863718, 0x651820, 0x852066, 0x5c1e69,
        0x5a1b84, 0x3f1d96, 0x18339a, 0x12366a, 0x188985, 0x12774d, 0x13945b,
        0x257212, 0x2f8d13, 0x4d691e, 0x666c26, 0x705828, 0x76290f, 0x6b162b,
        0x66184a, 0x7e2672, 0x82318e, 0x663b97, 0x15156b, 0x113c80, 0x147169,
        0x329497, 0x287b5f, 0x137520, 0x3a8212, 0x426930, 0x879631, 0x8c6f29,
        0x882a1e, 0x8f1d3f, 0x7f1c4b, 0x643674, 0x764690, 0x37266c, 0x203e7e,
        0x2f5771, 0x23547c, 0x306366, 0x217a42, 0x2c7434, 0x33832a, 0x768a35,
        0x7b8a53, 0x796533, 0x6e3432, 0x993b53, 0x774560, 0x683464, 0x7f5692,
        0x4e2f6a, 0x27216b, 0x46597a, 0x407899, 0x409574, 0x347d52, 0x467759,
        0x2b6d23, 0x617039, 0x666640, 0x9b865c, 0x977b54, 0x89556b, 0x6b3050,
        0x7b5270, 0x5b4283, 0x61577c, 0x4c5572, 0x324c71, 0x3e6769, 0x548a7c,
        0x4f9068, 0x44774e, 0x587652, 0x62774e, 0x7e794f, 0x887c66, 0x935b4e,
        0x714657, 0x83617c, 0x844d87, 0x6c627d, 0x656392, 0x756e8f, 0x4d6a78,
        0x728b8f, 0x49705d, 0x4f7661, 0x4c7549, 0x5e7056, 0x787f56, 0x938d5b,
        0x8b7f65, 0x7a6b64, 0x8e6f7f, 0x856e78, 0x856690, 0x715480, 0x6b6c8b,
        0x585568, 0x646d7e, 0x69707a, 0x667b76, 0x647467, 0x608564, 0x879886,
        0x626a5f, 0x797569, 0x968b75, 0x95928b, 0x8f6c70, 0x96858f, 0x836e81,
        0x837c84, 0x5e5e78, 0x666988, 0x545a68, 0x647d84, 0x77837f, 0x64736c,
        0x537658, 0x6b8265};
    std::array<RGB, 128> result{};
    for (size_t i = 0; i < swatches.size(); ++i) {
      for (size_t j = 0; j < 3; ++j) {
        const double c = ((swatches[i] >> (16 - 8 * j)) & 255) / 255.;
        result[i][j] =
            c <= .04045 ? c / 12.92 : std::pow((c + .055) / 1.055, 2.4);
      }
    }
    return result;
  }();
  const auto [x, y, z] = direction;
  constexpr double pi = std::numbers::pi;
  const double length = std::sqrt(x * x + y * y + z * z);
  if (!(length > 0.) || !std::isfinite(length))
    throw std::invalid_argument("Invalid ColoredCheckerboard direction");
  const double t = std::acos(std::clamp(z / length, -1., 1.)) / pi * 8.;
  const double phi = std::atan2(y, x);
  const double p = (phi < 0. ? phi + 2 * pi : phi) / (2 * pi) * 16.;
  const auto distance = [](double u) {
    const double f = u - std::floor(u);
    return std::min(f, 1. - f);
  };
  const double dt = distance(t);
  if (dt < .0125 && std::fmod(p * 4., 1.) >= .5)
    return {};
  if (dt < .0375 || distance(p) < .0375)
    return {1., 1., 1.};
  return palette[16 * static_cast<size_t>(t) + static_cast<size_t>(p)];
}

/// Follow the final C8 support in exactly the order used by filter_pixel.
/// Each dark key has zero RGB. Unknown weights also stay in the denominator.
inline std::array<double, 3> filter_colored(const auto& taps, const auto& light,
                                            const auto& colored,
                                            double denominator) {
  std::array<double, 3> rgb{};
  for (const auto& [j, w] : taps)
    if (light[j])
      for (size_t k = 0; k < 3; ++k)
        rgb[k] = std::fma(w / denominator, colored[j][k], rgb[k]);
  return rgb;
}
}  // namespace screen_tiles
