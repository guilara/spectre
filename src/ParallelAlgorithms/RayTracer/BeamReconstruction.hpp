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
  Visibility visibility;
  bool valid;
  Vector direction;
  Basis derivative, axes;
};
/// Beam samples in mesh site order for one scene and projection.
struct Nodes {
  std::string scene;
  bool panorama;
  std::vector<Node> rows;
};
using Cubic = std::array<Vector, 10>;
/// Cubic ordering is 300,030,003,210,120,021,012,102,201,111.
/// Child i spans vertices i, (i+1)%3 and the centroid.
struct Patch {
  Cubic hermite{};
  std::array<Cubic, 3> children{};
  bool has_h = false, has_ct = false, dark = false, mixed = false;
  double travel = 0;
};
/// Both bases are column-major. Determinant and singular values refer to
/// angular columns alone. Conditioning does not certify inversion.
struct Differential {
  Basis angular{}, pixel{};
  double determinant = 0, small = 0, large = 0;
  bool available = false, conditioned = false;
};
/// Use the reconstructed unit direction only when valid.
struct Value {
  Vector direction{};
  size_t child = absent;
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
