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
uint32_t shift(uint64_t index) {
  auto x = 0x470010000c000000ULL + (1ULL << 39) + index + 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return static_cast<uint32_t>((x ^ (x >> 31)) >> 32);
}
Point sample(size_t width, uint64_t key) {
  const auto cell = key / 8;
  const auto& b = net[key % 8];
  return {
      static_cast<double>(cell % width) + (b[0] ^ shift(2 * cell)) * 0x1p-32,
      static_cast<double>(cell / width) +
          (b[1] ^ shift(2 * cell + 1)) * 0x1p-32};
}
// Inner products of the original and launch spatial tetrads, row convention.
constexpr std::array<Vector, 3> perspective{
    {{0.9999999999999994, -9.612505560728628e-17, -1.7502222680973894e-18},
     {-2.853329536742107e-16, 0.9999999999999998, 1.784858847830858e-18},
     {-1.750222268097414e-18, 1.7848588478309443e-18, 1.0}}};
constexpr std::array<Vector, 3> roll{
    {{1.1401042698241895e-17, -1.6701962157962402e-16, 1.0000000000000009},
     {-8.22939760789325e-17, 0.9999999999999998, -2.7079556555259573e-16},
     {-1.0000000000000007, 8.229397607893246e-17, -8.802082119226909e-18}}};
Launch launch(const C8& grid, uint64_t key) {
  auto p = sample(grid.width, key);
  double u = p[0] / 4096 - .5, v = p[1] / 4096 - (grid.panorama ? .25 : .375);
  Vector n{};
  if (grid.panorama) {
    const double l = 2 * pi * u, t = -2 * pi * v;
    n = {std::sin(l) * std::cos(t), std::cos(l) * std::cos(t), std::sin(t)};
  } else {
    const double f = .5 / std::tan(pi / 3);
    const double length = std::sqrt(u * u + f * f + v * v);
    n = {u / length, f / length, -v / length};
  }
  const bool rotated = grid.panorama and std::abs(n[2]) > .96;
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
  if (width == 0 or height == 0 or width > (1UL << 24) / height or
      (not panorama and (not std::isfinite(focal) or focal <= 0))) {
    throw std::invalid_argument("Invalid C8 grid or replicate field overflow");
  }
  return 8 * width * height;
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
  if (threads < 1 or grid.width != 4096 or
      grid.height != (grid.panorama ? 2048 : 3072) or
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
