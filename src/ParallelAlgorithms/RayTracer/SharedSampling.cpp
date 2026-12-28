// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace ray_tracing::screen {
namespace {
constexpr double pi = std::numbers::pi;

// Keep the original stream for all grids so cached C8-r0-v1 keys still
// select the same positions. The seed recalls camera G (4096 by 3072).
// It does not specify the dimensions of the current grid.
constexpr uint64_t legacy_sampling_seed = 0x470010000c000000ULL;
constexpr uint64_t shared_cell_offset = 1ULL << 39;
// The historical replicate stride was 2^25, with two counters per cell.
constexpr size_t legacy_cells = 1UL << 24;
constexpr size_t max_cells = 1UL << 26;

// SciPy Sobol(2, scramble=True, bits=32, seed=7562000), first eight
// coordinates multiplied by 2^32 before applying the per-cell digital shift.
constexpr std::array<std::array<uint32_t, 2>, 8> net{{{3214243545, 2814263388},
                                                      {1270416285, 1003438855},
                                                      {231972581, 3404393187},
                                                      {4194298785, 1453058488},
                                                      {3363856172, 4256049385},
                                                      {1017916008, 1642015666},
                                                      {2059843344, 2432336470},
                                                      {2397749844, 210469133}}};

// Take the upper word of SplitMix64 for counter 2 * cell + axis.
// Add modulo 2^64. Historical nonzero replicate offsets overlap the seed.
uint32_t shift(const uint64_t index) {
  constexpr uint64_t splitmix64_increment = 0x9e3779b97f4a7c15ULL;
  constexpr uint64_t splitmix64_multiplier_1 = 0xbf58476d1ce4e5b9ULL;
  constexpr uint64_t splitmix64_multiplier_2 = 0x94d049bb133111ebULL;
  // Reserve a separate high-bit namespace above the historical range.
  // Never carry cell bits into a historical replicate.
  const uint64_t counter =
      index < 2 * legacy_cells
          ? legacy_sampling_seed + shared_cell_offset + index
          : (legacy_sampling_seed | (1ULL << 63)) + shared_cell_offset +
                (index - 2 * legacy_cells);
  auto x = counter + splitmix64_increment;
  x = (x ^ (x >> 30)) * splitmix64_multiplier_1;
  x = (x ^ (x >> 27)) * splitmix64_multiplier_2;
  return static_cast<uint32_t>((x ^ (x >> 31)) >> 32);
}

Point sample(const size_t width, const uint64_t key) {
  const auto cell = key / net.size();
  const auto& b = net[key % net.size()];
  return {
      static_cast<double>(cell % width) + (b[0] ^ shift(2 * cell)) * 0x1p-32,
      static_cast<double>(cell / width) +
          (b[1] ^ shift(2 * cell + 1)) * 0x1p-32};
}

// Unlike the stream seed, these dimensions constrain the launch geometry.
// The 120-degree perspective uses a 128 by 96 parent camera. The full
// panorama uses 256 by 128 parents and a second frame near the poles.
constexpr size_t output_width = 4096;
constexpr size_t panorama_height = 2048;
constexpr size_t perspective_height = 3072;
constexpr double polar_switch = .96;

// Inner products of the original and launch spatial tetrads, row convention.
constexpr std::array<Vector, 3> perspective{
    {{0.9999999999999994, -9.612505560728628e-17, -1.7502222680973894e-18},
     {-2.853329536742107e-16, 0.9999999999999998, 1.784858847830858e-18},
     {-1.750222268097414e-18, 1.7848588478309443e-18, 1.0}}};
constexpr std::array<Vector, 3> roll{
    {{1.1401042698241895e-17, -1.6701962157962402e-16, 1.0000000000000009},
     {-8.22939760789325e-17, 0.9999999999999998, -2.7079556555259573e-16},
     {-1.0000000000000007, 8.229397607893246e-17, -8.802082119226909e-18}}};

Launch launch(const C8& grid, const uint64_t key) {
  auto p = sample(grid.width, key);
  const double u = p[0] / output_width - .5;
  // Subtract half the calibrated height in units of image width.
  const double v = p[1] / output_width - (grid.panorama ? .25 : .375);
  Vector n{};
  if (grid.panorama) {
    const double l = 2 * pi * u, t = -2 * pi * v;
    n = {std::sin(l) * std::cos(t), std::cos(l) * std::cos(t), std::sin(t)};
  } else {
    const double f = .5 / std::tan(pi / 3);
    const double length = std::sqrt(u * u + f * f + v * v);
    n = {u / length, f / length, -v / length};
  }
  const bool rotated = grid.panorama and std::abs(n[2]) > polar_switch;
  if (rotated or not grid.panorama) {
    const auto& m = rotated ? roll : perspective;
    const auto a = n;
    // Preserve the original fused three-component dot product.
    for (size_t i = 0; i < 3; ++i) {
      n[i] = std::fma(a[2], m[2][i], std::fma(a[1], m[1][i], a[0] * m[0][i]));
    }
  }
  if (grid.panorama) {
    p = {std::atan2(n[0], n[1]) * 128 / pi + 127.5,
         -std::atan2(n[2], std::sqrt(std::fma(n[1], n[1], n[0] * n[0]))) * 128 /
                 pi +
             63.5};
  } else {
    p = {n[0] / n[1] * 64 / std::tan(pi / 3) + 63.5,
         -n[2] / n[1] * 64 / std::tan(pi / 3) + 47.5};
  }
  const size_t w = grid.panorama ? 256 : 128;
  const double x =
      std::clamp(std::nearbyint(p[0]), 0., static_cast<double>(w - 1));
  const double y =
      std::clamp(std::nearbyint(p[1]), 0., grid.panorama ? 127. : 95.);
  return {key,
          static_cast<size_t>(x) + w * static_cast<size_t>(y),
          {p[0] - x, p[1] - y},
          rotated};
}
}  // namespace
size_t C8::size() const {
  if (width == 0 or height == 0 or width > max_cells / height or
      (width * height > legacy_cells and
       std::max(width, height) > (1UL << 21)) or
      (not panorama and (not std::isfinite(focal) or focal <= 0))) {
    throw std::invalid_argument("Invalid C8 grid or sampling address overflow");
  }
  return net.size() * width * height;
}
Point C8::position(uint64_t key) const {
  if (key >= size()) {
    throw std::out_of_range("C8 key");
  }
  return sample(width, key);
}
std::vector<Point> C8::positions(uint64_t first, size_t count,
                                 int threads) const {
  if (first > size() or count > size() - first or threads < 1) {
    throw std::invalid_argument("Invalid C8 range");
  }
  std::vector<Point> result(count);
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < count; ++i) {
    result[i] = sample(width, first + i);
  }
  return result;
}
double C8::solid_angle(size_t x, size_t y) const {
  size();
  if (x >= width or y >= height) {
    throw std::out_of_range("C8 pixel");
  }
  const double w = static_cast<double>(width), h = static_cast<double>(height);
  if (panorama) {
    return 2 * pi * pi / (w * h) * std::cos(pi * ((y + .5) / h - .5));
  }
  const double u = (x + .5) / w - .5, v = (y + .5 - h / 2) / w;
  const double r = std::sqrt(u * u + v * v + focal * focal);
  return focal / (w * w * r * r * r);
}
const std::string& LaunchEncoder::identity(bool rolled) const {
  if (primary.empty() or
      (grid.panorama and (polar.empty() or polar == primary)) or
      (rolled and not grid.panorama)) {
    throw std::invalid_argument("Missing or incompatible launch frame");
  }
  return rolled ? polar : primary;
}
std::vector<Launch> LaunchEncoder::encode(const std::vector<uint64_t>& keys,
                                          int threads) const {
  identity(false);
  if (threads < 1 or grid.width != output_width or
      grid.height != (grid.panorama ? panorama_height : perspective_height) or
      (not grid.panorama and grid.focal != .5 / std::tan(pi / 3))) {
    throw std::invalid_argument("Unsupported calibration");
  }
  const auto n = grid.size();
  for (auto k : keys) {
    if (k >= n) {
      throw std::out_of_range("C8 launch");
    }
  }
  std::vector<Launch> result(keys.size());
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < keys.size(); ++i) {
    result[i] = launch(grid, keys[i]);
  }
  return result;
}
}  // namespace ray_tracing::screen
