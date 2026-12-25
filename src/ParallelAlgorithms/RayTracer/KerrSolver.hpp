// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once
#include <optional>
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"

namespace ray_tracing {
/// Build capability only. The background is checked separately at dispatch.
/// Ordinary compact rays do not require a beam method.
bool kerr_beam_method_available(KerrBeamMethod method);
}  // namespace ray_tracing

namespace ray_tracing::RayTracer_detail {
/// Resolved from the actual analytic solution, never from a cache label.
struct ResolvedSolver {
  std::optional<KerrSchild> hole{};
  double length = 0.;
  double angular_abs = 0.;
  double angular_rel = 0.;
};
ResolvedSolver resolve_solver(const BackgroundSpacetime& background,
                              const TraceOptions& options, bool beam);
/// Compact inertial rates. The two angular position blocks are stored
/// divided by storage_length. The center is never rescaled.
struct KerrEquation {
  KerrSchild hole;
  double storage_length;
  KerrBeamMethod method = KerrBeamMethod::DirectionalAD;
  void operator()(const Vars& y, Vars& dy, double time) const;
  void operator()(const BeamVars& y, BeamVars& dy, double time) const;
};
}  // namespace ray_tracing::RayTracer_detail
