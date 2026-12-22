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
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Diffuse",
                  "[Unit][ParallelAlgorithms]") {
  const C8 grid{4096, 3072, false, .5 / std::tan(std::numbers::pi / 3)};
  CHECK(grid.position(0) == Point{{.742712159641087, .9687099799048156}});
  CHECK(grid.position(grid.size() - 1) ==
        Point{{4095 + .8499513317365199, 3071 + .25536827091127634}});
  CHECK(grid.positions(8, 0).empty());
  CHECK_THROWS_AS(grid.position(grid.size()), std::out_of_range);
  CHECK_THROWS_AS(grid.positions(grid.size(), 1), std::invalid_argument);
  const C8 bad{4096, 4097, false, .5};
  CHECK_THROWS_AS(bad.size(), std::invalid_argument);
  const LaunchEncoder enc{{4096, 2048, true, 0.}, "frame", "roll"};
  const auto l = enc.encode({0, 4096 * 1024 * 8, 0});
  CHECK(l[0].rolled);
  CHECK_FALSE(l[1].rolled);
  CHECK(l[2].offset == l[0].offset);
  CHECK_THROWS_AS(enc.encode({enc.grid.size()}), std::out_of_range);
  CHECK(diffuse_skies({1., 0., 0.})[4] == 1.);
  CHECK(diffuse_skies({1., -1.e-12, 0.})[4] == 0.);
  CHECK(diffuse_skies({1., 1.e-12, 0.})[4] == 1.);
  CHECK(gaussian_weight(0., 2.) == std::exp(-4.));
  CHECK(gaussian_weight(std::nextafter(2., 3.), 0.) == 0.);
  CHECK(display_channel(.25) == 128);
  CHECK(display_channel(1., 0.) == 0);
  const DirectionId id{{1, 1, false, .5}, "mesh", "camera", "", true};
  DirectionBlock b{id, 0, {}};
  b.rows.resize(
      8, Direction{{1., 0., 0.}, 0, Decision::Sky, Origin::Reconstructed});
  b.rows[0] = {{}, 0, Decision::Capture, Origin::Dark};
  auto data = b.pack();
  const auto light = shade(DirectionBlock::unpack(id, 0, data), diffuse_skies);
  const LightBlock* lines[] = {&light};
  const auto r = gather(id, {0, 0, 1, 1}, lines)[0];
  CHECK(r.members == 8);
  CHECK(r.intensity[0] == approx(1 - r.fractions[0]));
  CHECK(r.flux[0] == approx(4 * r.intensity[0]));
  b.rows[1] = {{}, 0, Decision::Missing, Origin::Unknown};
  const auto unknown = shade(b, diffuse_skies);
  const LightBlock* other[] = {&unknown};
  const auto a = gather(id, {0, 0, 1, 1}, other)[0];
  CHECK(std::isnan(a.intensity[0]));
  CHECK(a.weight == r.weight);
  CHECK(a.fractions[4] > 0.);
  CHECK(pending_c8(b).requests.size() == 1);
  auto stale = id;
  stale.synthetic = false;
  CHECK_THROWS_AS(DirectionBlock::unpack(stale, 0, data),
                  std::invalid_argument);
  CHECK_THROWS_AS(gather(stale, {0, 0, 1, 1}, lines), std::invalid_argument);
  data.back() ^= 1;
  CHECK_THROWS_AS(DirectionBlock::unpack(id, 0, data), std::invalid_argument);
  CHECK_THROWS_AS(DirectionBlock::unpack(id, 0, data.substr(1)),
                  std::invalid_argument);
}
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
