// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstdint>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BeamReconstruction.hpp"

namespace ray_tracing::screen {
/// Unit-width score, prior to applying output width. Only eligible
/// faces can pass the diffuse threshold.
struct Diagnostics {
  /// Maximum angular disagreement of the two fits in radians.
  double angle;
  /// Transported derivative error scaled by the square root of face area.
  double gradient;
  /// Quarter of the larger discrepancy in radians.
  double eta;
  /// Minimum sampled angular scale per image width.
  double limit;
  /// Discrepancy divided by the floored angular scale.
  double score;
  /// An incident edge neighbor vetoes the sky fit.
  bool neighbor;
  /// Sky prerequisites passed before the width test.
  bool eligible;
  /// Face and all existing edge neighbors are captured.
  bool all_dark;
  /// Native support and width-dependent diffuse mask.
  Classification decision;
};
/// Apply the diffuse gate to a single patch. Angle and scaled gradient are
/// in radians. Limit is the minimum angular scale per image width. A sky
/// decision requires eligibility and a width-scaled score strictly below 0.1.
Diagnostics classify_v1(const Patch& patch, double angle, double gradient,
                        double limit, bool neighbor, bool all_dark,
                        size_t width);
/// Evaluate the seven probes and neighbor veto in input face order.
/// Supply one patch per face and a positive thread count.
std::vector<Diagnostics> screen_v1(const ScreenMesh& mesh,
                                   const std::vector<Patch>& patches,
                                   int threads = 1);
/// Sample disposition before ordinary fallback.
enum class Decision : int {
  Conflict = -3,
  Missing = -2,
  Withheld = -1,
  Capture = 0,
  Sky = 1,
  Outside = -4
};
/// A forward direction is meaningful only for an approved sky sample.
struct Prediction {
  /// Outcome before direct tracing.
  Decision decision;
  /// Reconstructed direction for a sky decision only.
  Value value;
};
/// Read-only after construction. Predict with locations from this model.
/// Only approved sky has a forward value. H is optional for comparisons.
class Reconstruction {
 public:
  /// Own the mesh and fit the supplied nodes once.
  Reconstruction(ScreenMesh mesh, const Nodes& nodes, int threads = 1);
  /// Borrow the indexed mesh.
  const ScreenMesh& mesh() const { return mesh_; }
  /// Borrow fitted patches in face order.
  const std::vector<Patch>& patches() const { return patches_; }
  /// Borrow gate results in face order.
  const std::vector<Diagnostics>& diagnostics() const { return diagnostics_; }
  /// Locate continuous pixels with classification conflict detection.
  std::vector<Location> locate(const std::vector<Point>& pixels,
                               int threads = 1) const;
  /// Evaluate a location, optionally computing both derivative bases.
  Prediction predict(const Location& location,
                     Differential* derivative = nullptr,
                     bool hermite = false) const;

 private:
  ScreenMesh mesh_;
  std::vector<Patch> patches_;
  std::vector<Diagnostics> diagnostics_;
  std::vector<Classification> classes_;
};
/// One unresolved sample and its original continuous pixel position.
struct Request {
  /// Sample identity within this scene.
  uint64_t key;
  /// Original continuous output coordinates, right and down.
  Point pixel;
  /// Unresolved decision that triggered the request.
  Decision reason;
};
/// Unique requests in encounter order and input-to-request indices.
struct Queue {
  /// Scene identity shared by all queued samples.
  std::string scene;
  /// One entry per unresolved key in encounter order.
  std::vector<Request> requests;
  /// Request row per input, or absent for resolved samples.
  std::vector<size_t> scatter;
};
/// Queue missing, withheld and conflicting samples for ordinary tracing.
/// Repeated keys must have identical coordinates and decisions.
/// First-occurrence order. Scatter holds absent for already resolved samples.
Queue fallback(const std::string& scene, const std::vector<uint64_t>& keys,
               const std::vector<Point>& pixels,
               const std::vector<Decision>& decisions);
}  // namespace ray_tracing::screen
