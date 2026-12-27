// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"

namespace screen_tiles {
Launch analytic_launch(const ray_tracing::ObserverState& observer, double spin,
                       ray_tracing::screen::diffuse::Kind kind, size_t key) {
  using namespace ray_tracing;
  namespace d = ray_tracing::screen::diffuse;
  const auto point = d::event_pixel({256, 128, "", ""}, kind, key);
  const bool tangent = kind == d::Kind::Center;
  WrappedGr<gr::Solutions::KerrSchild> background{
      gr::Solutions::KerrSchild{1., {0., 0., spin}, {}}};
  auto camera = Camera::from_observer(
      observer, SphericalProjection{{360., 180.}}, {256, 128}, true, 220.);
  background.initialize(camera.time_bounds(0));
  camera.initialize(0, background);
  TraceOptions t{};
  t.abs_tol = t.rel_tol = 1.e-9;
  t.solver.backend = RayBackend::CompactKerr;
  t.solver.beam_method = KerrBeamMethod::Internal;
  EventPolicy policy{};
  policy.method = tangent ? EventMethod::Tangent : EventMethod::Ray;
  policy.max_trials = 12000;
  policy.max_queries = 90000;
  policy.max_root_work = 150000;
  policy.restart_center = false;

  return {point, trace_event_sample(background, camera, point, t,
                                    LightBeamOptions{100., 100.}, policy)};
}
}  // namespace screen_tiles
