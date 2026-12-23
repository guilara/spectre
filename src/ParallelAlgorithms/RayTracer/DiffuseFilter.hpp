// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <span>

#include "ParallelAlgorithms/RayTracer/ScreenPolicy.hpp"
#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

namespace ray_tracing::screen {
/// How a sample acquired its final visibility.
enum class Origin : uint8_t {
  Dark,
  Reconstructed,
  DirectSky,
  DirectCapture,
  Unknown
};
/// One sample with its original mesh decision and final provenance.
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
  /// Return the identity used to validate cached directions.
  std::string signature() const;
};
/// Contiguous full rows. Sample i has key 8 * width * first_row + i.
struct DirectionBlock {
  DirectionId id;
  size_t first_row;
  std::vector<Direction> rows;
  /// Check row coverage and directional consistency.
  void validate() const;
  /// Serialize a validated block for reuse.
  std::string pack() const;
  /// Decode a block for the requested identity and first image row.
  static DirectionBlock unpack(const DirectionId& expected, size_t first_row,
                               const std::string& data);
};
using Colors = std::array<double, 8>;
/// White, RGB, checker, bands in linear light.
Colors diffuse_skies(Vector n);
/// Inclusive disk in output pixels, without the common quadrature factor.
double gaussian_weight(double dx, double dy);
/// Convert one linear intensity to an exposed display byte.
uint8_t display_channel(double value, double exposure = 1.);
/// Linear light and provenance at a continuous pixel position.
struct Source {
  Point pixel;
  Origin origin;
  Colors light;
};
using SkyFunction = Colors (*)(Vector);
struct Tile;
struct FilteredPixel;
/// Opaque shaded rows retaining the direction identity.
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
/// Evaluate the sky on resolved directions before gathering tiles.
LightBlock shade(const DirectionBlock& block, SkyFunction sky, int threads = 1);
/// Output rectangle in pixels from the upper left corner.
struct Tile {
  size_t x, y, width, height;
};
/// Linear intensities, solid-angle fluxes and provenance per pixel.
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
