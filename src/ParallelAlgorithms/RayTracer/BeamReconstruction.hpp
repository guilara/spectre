// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenMesh.hpp"

namespace ray_tracing::screen {
/// Ordinary ray outcome, independent of derivative validity.
enum class Visibility { Unknown = -1, Captured = 0, Sky = 1 };
/// Valid means both angular columns exist. Store each column as a Vector.
/// Axes are ordered camera tangents and their cross product is the view ray.
struct Node {
  /// Central outcome independent of the stencil.
  Visibility visibility;
  /// Both angular columns can be used.
  bool valid;
  /// Unit source direction for an escaped sky sample.
  Vector direction;
  /// Derivatives of the direction along the camera axes.
  Basis derivative;
  /// Oriented tangent vectors at the camera ray.
  Basis axes;
};
/// Beam samples in mesh site order for one scene and projection.
struct Nodes {
  /// Identity that must match the mesh.
  std::string scene;
  /// Use the panoramic camera convention.
  bool panorama;
  /// One record per physical site in mesh order.
  std::vector<Node> rows;
};
/// Ten vector-valued triangular Bernstein controls.
using Cubic = std::array<Vector, 10>;
/// Cubic ordering is 300,030,003,210,120,021,012,102,201,111.
/// Child i spans vertices i, (i+1)%3 and the centroid.
struct Patch {
  /// Hermite control vectors before normalization.
  Cubic hermite{};
  /// Three Clough-Tocher subpatches in cyclic edge order.
  std::array<Cubic, 3> children{};
  /// Hermite fit passed its validity checks.
  bool has_h = false;
  /// Clough-Tocher fit passed its validity checks.
  bool has_ct = false;
  /// All three centers were captured.
  bool dark = false;
  /// Vertices are neither uniformly sky nor uniformly captured.
  bool mixed = false;
  /// Maximum linearized edge excursion in radians, NaN if undefined.
  double travel = 0;
};
/// Both bases are column-major. Determinant and singular values refer to
/// angular columns alone. Conditioning does not certify inversion.
struct Differential {
  /// Source derivatives per camera radian in the oriented tangent basis.
  Basis angular{};
  /// Source derivatives per output pixel, right then down.
  Basis pixel{};
  /// Signed angular area ratio from the scalar triple product.
  double determinant = 0;
  /// Smaller singular value of the angular map.
  double small = 0;
  /// Larger singular value of the angular map.
  double large = 0;
  /// Both angular singular values are finite.
  bool available = false;
  /// Positive largest singular value and ratio at least 1e-8.
  bool conditioned = false;
};
/// Use the reconstructed unit direction only when valid.
struct Value {
  /// Normalized source direction when valid.
  Vector direction{};
  /// Selected subpatch index if applicable.
  size_t child = absent;
  /// A usable forward direction was computed.
  bool valid = false;
};
/// Fit both normalized cubic models, with nodes aligned to mesh site rows.
std::vector<Patch> fit(const ScreenMesh& mesh, const Nodes& nodes,
                       int threads = 1);
/// Evaluate a chart patch. Points for perspective queries are in output pixels.
Value evaluate(const Geometry& geometry, const Face& face, const Patch& patch,
               Point position, Vector ray, bool ct,
               Differential* derivative = nullptr);
}  // namespace ray_tracing::screen
