// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseSession.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing::screen {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.DiffuseSession",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  double opening = 360. * std::atan(.25) / std::numbers::pi;
  Camera camera{{{0., 0., 0.}},
                {{1., 0., 0.}},
                {{0., 0., 1.}},
                PerspectiveProjection{{{opening, opening}}},
                {{4, 4}},
                true,
                0.,
                0.,
                1,
                100.};
  TraceSession session(
      flat, camera, 0, {},
      LightBeamOptions{.target_radius = 20., .length_scale = 20.});
  Geometry g{false, 1, 1, 2., session.beam_key(), true};
  double q = cube_scale, d = q / 4;
  ScreenMesh mesh(
      g,
      {{10, {-d, q, d}}, {20, {d, q, d}}, {30, {d, q, -d}}, {40, {-d, q, -d}}},
      {{{30, 40, 10}, 6}, {{10, 20, 30}, 6}});
  std::vector<BeamSample> samples;
  for (const auto& site : mesh.sites()) {
    samples.push_back(camera_sample(g, session, g.pixel(site.q), site.id));
  }
  auto beams = session.trace_beams(samples);
  auto nodes = session_nodes(mesh, session, beams, session.beam_key());
  for (const auto& n : nodes.rows) {
    REQUIRE(n.valid);
  }
  nodes.rows[0].valid = false;
  DirectionId id{{1, 1, false, 2.}, g.scene, session.ray_key(), "", true};
  auto block = reconstruct_c8(Reconstruction(mesh, nodes), id, 0, 1);
  CHECK_THROWS_AS(resolve_c8(block, session, false), std::invalid_argument);
  CHECK_THROWS_AS(resolve_c8(block, session, true), std::invalid_argument);
  auto queue = pending_c8(block);
  REQUIRE(queue.requests.size() == 8);
  auto answers = resolve(g, session, queue, std::vector<Answer>(8));
  for (size_t i = 0; i < 8; i++) {
    REQUIRE(answers[i].visibility == Visibility::Sky);
    block.rows[i].n = answers[i].direction;
    block.rows[i].origin = Origin::DirectSky;
  }
  auto light =
      shade(DirectionBlock::unpack(id, 0, block.pack()), diffuse_skies);
  const LightBlock* window[] = {&light};
  auto pixel = gather(id, {0, 0, 1, 1}, window).at(0);
  CHECK(pixel.members == 8);
  CHECK(pixel.intensity[0] == 1.);
  CHECK(pixel.flux[0] == .25);
}
}  // namespace
}  // namespace ray_tracing::screen
