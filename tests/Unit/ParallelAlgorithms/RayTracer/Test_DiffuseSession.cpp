// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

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

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.CalibratedFallback",
                  "[Unit][ParallelAlgorithms]") {
  WrappedGr<gr::Solutions::Minkowski<3>> flat{};
  const auto camera = [](const Vector& up) {
    return Camera{{0., 0., 0.},
                  {1., 0., 0.},
                  up,
                  SphericalProjection{{360., 180.}},
                  {256, 128},
                  true,
                  0.,
                  0.,
                  1,
                  100.};
  };
  const LightBeamOptions options{.target_radius = 20., .length_scale = 20.};
  TraceSession primary(flat, camera({0., 0., 1.}), 0, {}, options);
  auto original = camera({0., 0., 1.});
  original.initialize(0, flat);
  TraceSession supplied(
      flat,
      Camera::from_observer(original.observer_state(), original.projection(),
                            original.resolution(), true, 100.),
      0, {}, options);
  CHECK(supplied.ray_key() == primary.ray_key());
  TraceSession polar(flat, camera({0., -1., 0.}), 0, {}, options);
  REQUIRE(primary.ray_key() != polar.ray_key());
  const DirectionId id{{4096, 2048, true, 0.},
                       "flat",
                       primary.ray_key(),
                       polar.ray_key(),
                       false};
  // One row per latitude, only two deferred samples in each. A roll by
  // 90 degrees maps right to -z and up to -y in the flat world frame.
  for (const size_t row : {size_t{0}, size_t{1024}}) {
    const bool rolled = row == 0;
    DirectionBlock block{id, row, std::vector<Direction>(32768)};
    block.rows[3] = {{1., 0., 0.}, 42, Decision::Sky, Origin::Reconstructed};
    block.rows[8].decision = Decision::Missing;
    block.rows.back().decision = Decision::Conflict;
    CHECK_THROWS_AS(resolve_c8(block, primary, true), std::invalid_argument);
    CHECK_THROWS_AS(resolve_c8(block, supplied, false), std::invalid_argument);
    CHECK_THROWS_AS(resolve_c8(block, polar, false), std::invalid_argument);
    const auto first = resolve_c8(block, primary, false);
    CHECK(pending_c8(first).requests.size() ==
          (rolled ? size_t{2} : size_t{0}));
    const auto result = resolve_c8(first, polar, true);
    CHECK(pending_c8(result).requests.empty());
    CHECK(result.rows[3].n == block.rows[3].n);
    CHECK(result.rows[3].owner == 42);
    CHECK(result.rows[3].origin == Origin::Reconstructed);
    CHECK(result.rows[4].origin == Origin::Unknown);
    for (const size_t i : {size_t{8}, size_t{32767}}) {
      const auto p = id.grid.position(row * 32768 + i);
      const double lon = std::numbers::pi * (p[0] / 2048. - 1.);
      const double lat = std::numbers::pi * (.5 - p[1] / 2048.);
      const Vector expected{std::cos(lon) * std::cos(lat),
                            -std::sin(lon) * std::cos(lat), std::sin(lat)};
      CHECK(result.rows[i].origin == Origin::DirectSky);
      CHECK(result.rows[i].decision == block.rows[i].decision);
      // Only roundoff from spherical conversion and flat straight lines.
      for (size_t k = 0; k < 3; ++k) {
        CHECK(std::abs(result.rows[i].n[k] - expected[k]) < 2.e-13);
      }
    }
    CHECK(resolve_c8(result, primary, false).pack() == result.pack());
  }
}
}  // namespace
}  // namespace ray_tracing::screen
