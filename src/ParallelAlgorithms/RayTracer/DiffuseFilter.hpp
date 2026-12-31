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
  /// Unit source vector only for a resolved sky origin.
  Vector n{};
  /// Selected mesh face row or absent.
  size_t owner = absent;
  /// Mesh decision before any direct solve.
  Decision decision = Decision::Outside;
  /// Final provenance after fallback.
  Origin origin = Origin::Unknown;
};
/// Scene includes propagation, mesh and vertex backend. The two ray keys
/// identify the calibrated cameras. Filter and sky are deliberately absent.
struct DirectionId {
  /// Sample grid and projection.
  C8 grid;
  /// Mesh and propagation identity.
  std::string scene;
  /// Primary ordinary camera key.
  std::string primary;
  /// Polar camera key for panoramic launches.
  std::string polar;
  /// Keep synthetic fixtures separate from physical caches.
  bool synthetic = false;
  /// Return the identity used to validate cached directions.
  std::string signature() const;
};
/// Contiguous full rows. Sample i has key 8 * width * first_row + i.
struct DirectionBlock {
  /// Identity required for reuse of these directions.
  DirectionId id;
  /// Zero-based output row where the block starts.
  size_t first_row;
  /// Owned samples in increasing global key order.
  std::vector<Direction> rows;
  /// Check row coverage and directional consistency.
  void validate() const;
  /// Serialize a validated block for reuse.
  std::string pack() const;
  /// Decode a block for the requested identity and first image row.
  static DirectionBlock unpack(const DirectionId& expected, size_t first_row,
                               const std::string& data);
};
/// Eight linear channels per sky sample, in diffuse_skies order.
using Colors = std::array<double, 8>;
/// White, RGB, checker, bands in linear light.
Colors diffuse_skies(Vector n);
/// White also checks support closure. Skip unused source patterns.
struct DiffuseSignals {
  bool direction = true;
  bool checker = true;
  bool band = true;
  Colors operator()(Vector n) const;
};
/// Inclusive disk in output pixels, without the common quadrature factor.
double gaussian_weight(double dx, double dy);
/// Convert one linear intensity to an exposed display byte.
uint8_t display_channel(double value, double exposure = 1.);
/// Linear light and provenance at a continuous pixel position.
struct Source {
  /// Position in continuous output pixels.
  Point pixel;
  /// Visibility source used for weight fractions.
  Origin origin;
  /// Linear sky channels, zero for dark or unresolved samples.
  Colors light;
};
/// Evaluate the eight channels on a unit source direction.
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
  /// First column.
  size_t x;
  /// First row.
  size_t y;
  /// Number of columns.
  size_t width;
  /// Number of rows.
  size_t height;
};
/// Linear intensities, solid-angle fluxes and provenance per pixel.
struct FilteredPixel {
  /// Normalized linear channels, NaN with unknown weight.
  Colors intensity{};
  /// Intensity times pixel solid angle.
  Colors flux{};
  /// Normalized weight by Origin in enumeration order.
  std::array<double, 5> fractions{};
  /// Sum of kernel weights including dark and unresolved samples.
  double weight = 0.;
  /// Output pixel solid angle in steradians.
  double omega = 0.;
  /// Number of samples with nonzero weight.
  size_t members = 0;
  /// Audit digest of ordered keys and weights when requested.
  uint64_t membership = 0;
};
/// Blocks may arrive in any order. Each required source row occurs once.
/// The optional digest covers ordered member keys and binary64 weights.
std::vector<FilteredPixel> gather(const DirectionId& id, Tile tile,
                                  std::span<const LightBlock* const> blocks,
                                  int threads = 1, bool audit = false);
}  // namespace ray_tracing::screen
