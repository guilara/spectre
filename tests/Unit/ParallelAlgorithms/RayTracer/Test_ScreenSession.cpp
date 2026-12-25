// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenSession.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

#include "FailureBackground.hpp"

namespace ray_tracing::screen {
namespace {
using namespace detail;
std::vector<Site> square() {
  const double q = cube_scale, d = q / 4;
  return {
      {10, {-d, q, d}}, {20, {d, q, d}}, {30, {d, q, -d}}, {40, {-d, q, -d}}};
}
const std::vector<Triangle> triangles{{{30, 40, 10}, 6}, {{10, 20, 30}, 6}};

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenSession",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  Camera camera{{{0., 0., 0.}},
                {{1., 0., 0.}},
                {{0., 0., 1.}},
                PerspectiveProjection{{{90., 90.}}},
                {{4, 4}},
                true,
                0.,
                0.,
                1,
                100.};
  TraceSession session(
      flat, camera, 0, {},
      LightBeamOptions{.target_radius = 20., .length_scale = 20.});
  const Geometry g{false, 8, 8, .5, session.beam_key(), true};
  camera.initialize(0, flat);
  TraceSession supplied(
      flat,
      Camera::from_observer(camera.observer_state(), camera.projection(),
                            camera.resolution(), true, 100.),
      0, {}, LightBeamOptions{.target_radius = 20., .length_scale = 20.});
  CHECK(supplied.beam_key() == session.beam_key());
  CHECK_THROWS_AS(camera_sample(g, supplied, {4., 4.}, 100),
                  std::invalid_argument);
  const ScreenMesh mesh(g, square(), triangles);
  std::vector<BeamSample> samples;
  for (const auto& s : mesh.sites()) {
    samples.push_back(camera_sample(g, session, g.pixel(unit(s.q)), s.id));
  }
  const auto edge = camera_sample(g, session, {0., 8.}, 77);
  CHECK(edge.ray_index == 12);
  CHECK(edge.pixel_offset == Point{{-.5, .5}});
  CHECK(edge.sample_id == 77);
  const auto beams = session.trace_beams(samples);
  CHECK_THROWS_AS(session_nodes(mesh, session, beams, "stale"),
                  std::invalid_argument);
  auto nodes = session_nodes(mesh, session, beams, session.beam_key());
  for (const auto& n : nodes.rows) {
    REQUIRE(n.valid);
  }
  const Reconstruction model(mesh, nodes);
  CHECK(model.mesh().geometry().scene == session.beam_key());
  REQUIRE(model.diagnostics().size() == 2);
  CHECK(model.diagnostics()[0].decision.mask == 1);
  REQUIRE(model.patches()[0].has_ct);
  const auto loc = model.locate({{3.5, 4.5}});
  CHECK(model.predict(loc[0]).decision == Decision::Sky);
  nodes.rows[1].valid = false;
  const Reconstruction partial(mesh, nodes);
  const auto l = partial.locate({{4.5, 3.5}});
  const auto decision = partial.predict(l[0]).decision;
  REQUIRE(decision == Decision::Missing);
  const auto queue =
      fallback(g.scene, {100, 101, 100}, {{4.5, 3.5}, {3.5, 4.5}, {4.5, 3.5}},
               {decision, Decision::Sky, decision});
  const auto approved = model.predict(loc[0]).value.direction;
  auto wrong = camera_sample(g, session, {4.5, 3.5}, 100);
  wrong.pixel_offset[0] += .01;
  CHECK_THROWS_AS(resolve(g, session, queue, std::vector<Answer>(3), {wrong}),
                  std::invalid_argument);
  CHECK(queue.requests.size() == 1);
  const auto answers =
      resolve(g, session, queue, {{}, {Visibility::Sky, approved}, {}},
              {camera_sample(g, session, {4.5, 3.5}, 100)});
  CHECK(answers[0].visibility == Visibility::Sky);
  CHECK(answers[0].direction == answers[2].direction);
  CHECK(answers[1].direction == approved);
  test::FailureBackground bg{};
  TraceSession failing(
      bg, camera, 0, {},
      LightBeamOptions{.target_radius = 20., .length_scale = 20.});
  const Geometry synthetic{false, 8, 8, .5, failing.beam_key(), true};
  const auto repeated = fallback(
      synthetic.scene, {100, 101, 100}, {{4.5, 3.5}, {3.5, 4.5}, {4.5, 3.5}},
      {Decision::Missing, Decision::Sky, Decision::Missing});
  *bg.fault = test::Fault::All;
  CHECK_THROWS_AS(resolve(synthetic, failing, repeated, answers, {}),
                  std::invalid_argument);
  CHECK(bg.starts->load() == 0);
  // An identified scene that stops before the sky still scatters unknowns.
  TraceSession short_run(
      flat, camera, 0, {},
      LightBeamOptions{.target_radius = 200., .length_scale = 20.});
  auto distant = g;
  distant.scene = short_run.beam_key();
  auto pending = queue;
  pending.scene = distant.scene;
  const auto unavailable = resolve(distant, short_run, pending, answers, {});
  CHECK(unavailable[0].visibility == Visibility::Unknown);
  CHECK(unavailable[2].visibility == Visibility::Unknown);
  CHECK(unavailable[1].direction == approved);
  const auto restored = resolve(g, session, queue, unavailable, {});
  CHECK(restored[0].visibility == Visibility::Sky);
  CHECK(restored[0].direction == answers[0].direction);
  CHECK(restored[2].direction == answers[2].direction);
  auto mismatched = g;
  mismatched.focal = 1.;
  CHECK_THROWS_AS(camera_sample(mismatched, session, {4., 4.}, 100),
                  std::invalid_argument);
  mismatched = g;
  mismatched.scene = "stale";
  CHECK_THROWS_AS(camera_sample(mismatched, session, {4., 4.}, 100),
                  std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen
