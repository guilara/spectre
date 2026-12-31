// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PhysicalFrame.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/PerspectiveFilter.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"

namespace screen_tiles {
Launch analytic_launch(const ray_tracing::ObserverState& observer, double spin,
                       ray_tracing::screen::diffuse::Kind kind, size_t key) {
  PhysicalFrame f{};
  f.event = observer;
  f.spin = spin;
  return analytic_launch(f, kind, key);
}
namespace {
std::atomic<size_t> primary_starts{0}, ordinary_starts{0};
using namespace ray_tracing;
namespace d = ray_tracing::screen::diffuse;
screen::PerspectiveFilter plane(const PhysicalFrame& f) {
  return {f.width, f.height, f.horizontal,
          f.margin ? screen::PerspectiveBoundary::Margin
                   : screen::PerspectiveBoundary::Clip};
}
struct Prepared {
  screen::Point point;
  WrappedGr<gr::Solutions::KerrSchild> background;
  Camera camera;
  Prepared(const PhysicalFrame& f, d::Kind kind, size_t key)
      : point(f.horizontal != 0.
                  ? (kind == d::Kind::Center ? plane(f).center(key)
                                             : plane(f).sample(key))
                  : d::event_pixel({f.width, f.height, "", ""}, kind, key)),
        background(gr::Solutions::KerrSchild{f.mass, {0., 0., f.spin}, {}}),
        camera(Camera::from_observer(
            f.event,
            f.horizontal != 0.
                ? CameraProjection{plane(f).projection()}
                : CameraProjection{SphericalProjection{{360., 180.}}},
            {f.width, f.height}, true, f.duration)) {
    background.initialize(camera.time_bounds(0));
    camera.initialize(0, background);
  }
};
}  // namespace
std::array<double, 21> initial_data(const PhysicalFrame& f, size_t id) {
  const auto n = f.centers();
  const bool center = id < n;
  Prepared p(f, center ? d::Kind::Center : d::Kind::Direct,
             center ? id : id - n);
  const auto s = p.camera.screen_direction(p.point);
  if (s.degenerate_pole)
    throw std::invalid_argument("Degenerate launch pole");
  const auto momentum = p.camera.launch_momentum(s.direction);
  std::array<double, 21> data{p.point[0], p.point[1]};
  data[11] = p.camera.launch_energy(s.direction);
  for (size_t i = 0; i < 3; ++i) {
    data[2 + i] = s.direction[i];
    data[12 + i] = momentum.get(i);
  }
  for (size_t a = 0; a < 2; ++a) {
    auto variation = p.camera.launch_variation(s.direction, s.tangents[a]);
    for (size_t i = 0; i < 3; ++i) {
      data[5 + 3 * a + i] = s.tangents[a][i];
      data[15 + 3 * a + i] = variation.get(i);
    }
  }
  return data;
}
LaunchCounts launch_counts() {
  return {primary_starts.load(std::memory_order_relaxed),
          ordinary_starts.load(std::memory_order_relaxed)};
}
Launch analytic_launch(const PhysicalFrame& f, d::Kind kind, size_t key) {
  if (f.horizontal != 0.) {
    if (kind != d::Kind::Center && kind != d::Kind::Direct)
      throw std::invalid_argument("Unknown perspective member");
    if (kind == d::Kind::Direct) {
      // A context-only address cannot be purchased, even by a bad mask.
      const auto [x, y] = plane(f).sample(key);
      if (!(screen::gaussian_weight(
                x - std::clamp(std::round(x), 0., double(f.width - 1)),
                y - std::clamp(std::round(y), 0., double(f.height - 1))) > 0.))
        throw std::invalid_argument("Ineligible perspective direct key");
    }
  }
  Prepared p(f, kind, key);
  TraceOptions t{};
  t.abs_tol = f.absolute;
  t.rel_tol = f.relative;
  t.max_redshift = f.energy;
  if (f.escape > 0.)
    t.escape_radius = f.escape;
  t.solver.backend = RayBackend::CompactKerr;
  t.solver.beam_method = KerrBeamMethod::Internal;
  EventPolicy policy{};
  policy.method =
      kind == d::Kind::Center ? EventMethod::Tangent : EventMethod::Ray;
  policy.max_trials = f.trials;
  policy.max_queries = f.queries;
  policy.max_root_work = f.roots;
  policy.restart_center = false;
  auto& starts = kind == d::Kind::Center ? primary_starts : ordinary_starts;
  starts.fetch_add(1, std::memory_order_relaxed);
  return {p.point,
          trace_event_sample(p.background, p.camera, p.point, t,
                             LightBeamOptions{f.target, f.target}, policy)};
}
}  // namespace screen_tiles
