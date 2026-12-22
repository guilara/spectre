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
  double angle, gradient, eta, limit, score;
  bool neighbor, eligible, all_dark;
  Classification decision;
};
Diagnostics classify_v1(const Patch& patch, double angle, double gradient,
                        double limit, bool neighbor, bool all_dark,
                        size_t width);
std::vector<Diagnostics> screen_v1(const ScreenMesh& mesh,
                                   const std::vector<Patch>& patches,
                                   int threads = 1);
enum class Decision : int {
  Conflict = -3,
  Missing = -2,
  Withheld = -1,
  Capture = 0,
  Sky = 1,
  Outside = -4
};
struct Prediction {
  Decision decision;
  Value value;
};
/// Read-only after construction. Predict with locations from this model.
/// Only approved sky has a forward value. H is optional for comparisons.
class Reconstruction {
 public:
  Reconstruction(ScreenMesh mesh, const Nodes& nodes, int threads = 1);
  const ScreenMesh& mesh() const { return mesh_; }
  const std::vector<Patch>& patches() const { return patches_; }
  const std::vector<Diagnostics>& diagnostics() const { return diagnostics_; }
  std::vector<Location> locate(const std::vector<Point>& pixels,
                               int threads = 1) const;
  Prediction predict(const Location& location,
                     Differential* derivative = nullptr,
                     bool hermite = false) const;

 private:
  ScreenMesh mesh_;
  std::vector<Patch> patches_;
  std::vector<Diagnostics> diagnostics_;
  std::vector<Classification> classes_;
};
struct Request {
  uint64_t key;
  Point pixel;
  Decision reason;
};
struct Queue {
  std::string scene;
  std::vector<Request> requests;
  std::vector<size_t> scatter;
};
/// First-occurrence order. Scatter holds absent for already resolved samples.
Queue fallback(const std::string& scene, const std::vector<uint64_t>& keys,
               const std::vector<Point>& pixels,
               const std::vector<Decision>& decisions);
}  // namespace ray_tracing::screen
