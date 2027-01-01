// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarPlan.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/TiledMesh.hpp"
namespace screen_tiles::stars {
// The plan outlives this view. Neither centers nor a catalogue are needed.
inline stellar::tiles::Layout geometry_view(const SamplePlan& plan) {
  auto d = plan.donors();
  stellar::tiles::Layout layout{d, [&plan](stellar::Box b, const auto& emit) {
                                  plan.visit(b, [&](int, int, auto p) {
                                    for (size_t j = 0; j < 8; ++j) {
                                      auto q = 8 * p.value() + j;
                                      auto [x, y] = plan.position(q);
                                      emit({plan.site_rank(q), x, y});
                                    }
                                  });
                                }};
  if (!plan.detector().full)
    layout.window = {{plan.output().left, plan.output().top}};
  return layout;
}
}  // namespace screen_tiles::stars
