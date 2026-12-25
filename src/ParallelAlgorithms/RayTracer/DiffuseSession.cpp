// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/DiffuseSession.hpp"
#include <cmath>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen {
DirectionBlock reconstruct_c8(const Reconstruction& model,
                              const DirectionId& id, size_t first_row,
                              size_t count, int threads) {
  id.signature();
  const auto& g = model.mesh().geometry();
  detail::require(g.scene == id.scene and g.width == id.grid.width and
                  g.height == id.grid.height and
                  g.panorama == id.grid.panorama and
                  (g.panorama or g.focal == id.grid.focal) and
                  first_row <= g.height and count <= g.height - first_row);
  const auto p =
      id.grid.positions(first_row * 8 * g.width, count * 8 * g.width, threads);
  const auto loc = model.locate(p, threads);
  DirectionBlock result{id, first_row, {}};
  result.rows.resize(p.size());
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < p.size(); ++i) {
    const auto a = model.predict(loc[i]);
    result.rows[i] = {a.value.direction, loc[i].face, a.decision,
                      a.decision == Decision::Sky       ? Origin::Reconstructed
                      : a.decision == Decision::Capture ? Origin::Dark
                                                        : Origin::Unknown};
  }
  return result;
}
Queue pending_c8(const DirectionBlock& block) {
  block.validate();
  const auto start = block.first_row * 8 * block.id.grid.width;
  std::vector<Point> p;
  std::vector<uint64_t> keys;
  std::vector<Decision> decisions;
  for (size_t i = 0; i < block.rows.size(); ++i) {
    const auto& r = block.rows[i];
    if (r.origin == Origin::Unknown and r.decision != Decision::Outside) {
      keys.push_back(start + i);
      p.push_back(block.id.grid.position(start + i));
      decisions.push_back(r.decision);
    }
  }
  return fallback(block.id.scene, keys, p, decisions);
}
DirectionBlock resolve_c8(DirectionBlock block, TraceSession& session,
                          bool rolled) {
  const auto& id = block.id;
  const LaunchEncoder enc{id.grid, id.primary, id.polar};
  detail::require(not session.has_supplied_observer() and not id.synthetic and
                  beam_cache_reusable(session.metadata()) and
                  session.ray_key() == enc.identity(rolled));
  const auto& m = session.metadata().numbers;
  detail::require(
      m.at("ResolutionRight") == (id.grid.panorama ? 256 : 128) and
      m.at("ResolutionDown") == (id.grid.panorama ? 128 : 96) and
      m.at("CenterRays") == 1 and
      std::abs(m.at("ProjectionParameter1") -
               (id.grid.panorama ? 180. : 104.82182106205009)) < 1.e-12 and
      m.at("ProjectionParameter0") == (id.grid.panorama ? 360 : 120) and
      std::abs(m.at("CameraUpZ") - (rolled ? 0. : 1.)) < 1.e-12);
  const auto queue = pending_c8(block);
  std::vector<uint64_t> keys;
  for (const auto& r : queue.requests) {
    keys.push_back(r.key);
  }
  std::vector<BeamSample> samples;
  for (const auto& a : enc.encode(keys)) {
    if (a.rolled == rolled) {
      samples.push_back({a.parent, a.offset, a.key});
    }
  }
  if (samples.empty()) {
    return block;
  }
  const auto rays = session.trace_rays(samples);
  for (size_t i = 0; i < samples.size(); ++i) {
    auto& r = block.rows.at(samples[i].sample_id.value() -
                            8 * block.first_row * id.grid.width);
    const auto& a = rays.rays[i];
    if (a.ray_status == RayStatus::Captured) {
      r.origin = Origin::DirectCapture;
    } else if (a.ray_status == RayStatus::Escaped and a.crossed and
               not a.grazing and not a.ambiguous and not a.degenerate_pole) {
      r.origin = Origin::DirectSky;
      r.n = a.sky_direction;
    }
  }
  block.validate();
  return block;
}
}  // namespace ray_tracing::screen
