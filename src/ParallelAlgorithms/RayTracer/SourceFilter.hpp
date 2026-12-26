// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
#include "ParallelAlgorithms/RayTracer/PhotonEvents.hpp"

namespace ray_tracing::screen {
/// One fixed owner from a validated photon table. A displacement means
/// first-order reconstruction. Only a valid derivative supplies pixel columns.
struct SourceNode {
  double weight;
  SourceEvidence evidence;
  PhotonStop stop;
  bool flagged;
  Point displacement;
  Vector sky;
  std::optional<Basis> columns;
};

/// Per-node masks in input order. A prediction can provide light while
/// remaining geometrically uncertain. Assessment refers to the target.
struct Contribution {
  double fraction;
  SourceEvidence evidence;
  bool usable;
  bool uncertain;
  bool missing;
};

/// Flux in linear units times steradians. All eight diffuse channels are
/// bounded by one. The upper endpoint assumes accepted values are correct.
struct SourcePixel {
  Colors known{};
  Colors upper{};
  Colors flux{};
  std::array<double, 4> assessment{};
  std::array<double, 3> partition{};
  std::vector<Contribution> nodes{};
};

/// Preserve unresolved weight. Preview explicitly substitutes zero for it.
SourcePixel filter_sources(double omega, std::span<const SourceNode> nodes,
                           bool preview_zero = false);
}  // namespace ray_tracing::screen
