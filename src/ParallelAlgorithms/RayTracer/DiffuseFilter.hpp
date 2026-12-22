// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <span>
#include "ParallelAlgorithms/RayTracer/ScreenPolicy.hpp"
#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

namespace ray_tracing::screen {
enum class Origin : uint8_t {
  Dark,
  Reconstructed,
  DirectSky,
  DirectCapture,
  Unknown
};
struct Direction {
  Vector n{};
  size_t owner = absent;
  Decision decision = Decision::Outside;
  Origin origin = Origin::Unknown;
};
/// Scene includes propagation, mesh and vertex backend. The two ray keys
/// identify the calibrated cameras. Filter and sky are deliberately absent.
struct DirectionId {
  C8 grid;
  std::string scene, primary, polar;
  bool synthetic = false;
  std::string signature() const;
};
/// Contiguous full rows. Sample i has key 8 * width * first_row + i.
struct DirectionBlock {
  DirectionId id;
  size_t first_row;
  std::vector<Direction> rows;
  void validate() const;
  std::string pack() const;
  static DirectionBlock unpack(const DirectionId& expected, size_t first_row,
                               const std::string& data);
};
using Colors = std::array<double, 8>;
/// White, RGB, checker, bands in linear light.
Colors diffuse_skies(Vector n);
/// Inclusive disk in output pixels, without the common quadrature factor.
double gaussian_weight(double dx, double dy);
uint8_t display_channel(double value, double exposure = 1.);
struct Source {
  Point pixel;
  Origin origin;
  Colors light;
};
using SkyFunction = Colors (*)(Vector);
struct Tile;
struct FilteredPixel;
class LightBlock {
 private:
  friend LightBlock shade(const DirectionBlock&, SkyFunction, int);
  friend std::vector<FilteredPixel> gather(const DirectionId&, Tile,
                                           std::span<const LightBlock* const>,
                                           int, bool);
  LightBlock(const DirectionId& identity, size_t first)
      : id(identity), first_row(first) {}

  DirectionId id;
  size_t first_row;
  std::vector<Source> rows;
};
LightBlock shade(const DirectionBlock& block, SkyFunction sky, int threads = 1);
struct Tile {
  size_t x, y, width, height;
};
struct FilteredPixel {
  Colors intensity{}, flux{};
  std::array<double, 5> fractions{};
  double weight = 0., omega = 0.;
  size_t members = 0;
  uint64_t membership = 0;
};
/// Blocks may arrive in any order. Each required source row occurs once.
/// The optional digest covers ordered member keys and binary64 weights.
std::vector<FilteredPixel> gather(const DirectionId& id, Tile tile,
                                  std::span<const LightBlock* const> blocks,
                                  int threads = 1, bool audit = false);
}  // namespace ray_tracing::screen
