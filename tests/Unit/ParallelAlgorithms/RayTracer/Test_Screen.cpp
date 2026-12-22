// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenSession.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing::screen {
namespace {
using namespace detail;
std::vector<Site> square() {
  const double q = cube_scale, d = q / 4;
  return {
      {10, {-d, q, d}}, {20, {d, q, d}}, {30, {d, q, -d}}, {40, {-d, q, -d}}};
}
const std::vector<Triangle> triangles{{{30, 40, 10}, 6}, {{10, 20, 30}, 6}};

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Screen",
                  "[Unit][ParallelAlgorithms]") {
  const Geometry g{false, 8, 8, .5, "flat", true};
  const ScreenMesh mesh(g, square(), triangles);
  const auto tie = mesh.locate({4, 4}, {{1, 1}, {1, -1}});
  CHECK(tie.count == 2);
  CHECK(tie.conflict);
  CHECK(tie.face == 1);
  CHECK(mesh.locate({4, 4.0000000001}).face == 0);
  CHECK(mesh.locate({4, 3.9999999999}).face == 1);
  CHECK(mesh.locate({3, 3}).count == 2);
  CHECK(mesh.locate({1, 1}).face == absent);
  CHECK(mesh.locate_batch({}).empty());
  CHECK(mesh.faces()[0].neighbors[2] == 1);
  CHECK(mesh.faces()[0].local_edges[2] == 2);
  CHECK_THROWS_AS(ScreenMesh(g, square(), {{{10, 30, 20}, 6}}),
                  std::invalid_argument);
  CHECK_THROWS_AS(
      ScreenMesh(g, square(), {{{10, 20, 30}, 6}, {{10, 20, 30}, 6}}),
      std::invalid_argument);
  CHECK_THROWS_AS(ScreenMesh(g, square(), {{{10, 20, 50}, 6}}),
                  std::invalid_argument);
  auto sites = square();
  sites[0].q[0] = std::numeric_limits<double>::infinity();
  CHECK_THROWS_AS(ScreenMesh(g, sites, triangles), std::invalid_argument);
  Nodes nodes{"flat", false, {}};
  for (const auto& site : mesh.sites()) {
    const auto v = unit(site.q);
    nodes.rows.push_back(
        {Visibility::Sky, true, v, tangent_basis(v), tangent_basis(v)});
  }
  auto patches = fit(mesh, nodes);
  for (size_t i = 0; i < 2; ++i) {
    const auto& face = mesh.faces()[i];
    const auto& patch = patches[i];
    REQUIRE(patch.has_ct);
    for (bool ct : {true, false}) {
      for (size_t j = 0; j < 3; ++j) {
        const auto pos = face.location[j];
        const auto ray = g.ray(pos);
        Differential d;
        const auto y = evaluate(g, face, patch, pos, ray, ct, &d);
        CHECK(length(add(y.direction, scale(ray, -1))) < 1.e-12);
        CHECK(d.determinant == approx(1.));
        CHECK(d.conditioned);
        for (const auto& col : d.angular) {
          CHECK(std::abs(dot(col, y.direction)) < 1.e-13);
        }
      }
    }
  }
  Differential a{}, b{};
  const auto x =
      evaluate(g, mesh.faces()[0], patches[0], {4, 4}, tie.ray, true, &a);
  const auto y =
      evaluate(g, mesh.faces()[1], patches[1], {4, 4}, tie.ray, true, &b);
  CHECK(angle(x.direction, y.direction) < 1.e-12);
  for (size_t k = 0; k < 2; ++k) {
    CHECK(length(add(a.angular[k], scale(b.angular[k], -1))) < 1.e-12);
  }
  // Two children meet along the radial segment from vertex 1.
  const Point radial{4.5, 3.5};
  const Point near{4.5, std::nextafter(3.5, 3.)};
  const auto left =
      evaluate(g, mesh.faces()[1], patches[1], radial, g.ray(radial), true, &a);
  const auto right =
      evaluate(g, mesh.faces()[1], patches[1], near, g.ray(near), true, &b);
  CHECK(left.child == 1);
  CHECK(right.child == 0);
  CHECK(angle(left.direction, right.direction) < 1.e-13);
  for (size_t j = 0; j < 2; ++j) {
    CHECK(length(add(a.angular[j], scale(b.angular[j], -1))) < 1.e-12);
  }
  Nodes dark{"flat", false, {}};
  dark.rows.resize(4, Node{Visibility::Captured, false, {}, {}, {}});
  const Reconstruction black(mesh, dark);
  CHECK(black.predict(black.locate({{4, 4}})[0]).decision == Decision::Capture);
  dark.rows[3].visibility = Visibility::Unknown;
  const Reconstruction border(mesh, dark);
  CHECK(border.predict(border.locate({{4.5, 3.5}})[0]).decision ==
        Decision::Withheld);
  CHECK(border.predict(border.locate({{3.5, 4.5}})[0]).decision ==
        Decision::Missing);

  // Degree-elevated affine polynomial (u, v, 1), normalized at u=v=1/4.
  Patch linear{};
  linear.has_h = true;
  linear.hermite = {{{0, 0, 1},
                     {1, 0, 1},
                     {0, 1, 1},
                     {1. / 3, 0, 1},
                     {2. / 3, 0, 1},
                     {2. / 3, 1. / 3, 1},
                     {1. / 3, 2. / 3, 1},
                     {0, 2. / 3, 1},
                     {0, 1. / 3, 1},
                     {1. / 3, 1. / 3, 1}}};
  const auto value = evaluate(g, mesh.faces()[1], linear, {4, 3.5},
                              g.ray({4, 3.5}), false, &a);
  const auto expected = unit({.25, .25, 1});
  CHECK(angle(value.direction, expected) < 1.e-13);
  CHECK(length(add(a.pixel[0], scale(project({.5, 0, 0}, expected),
                                     -1 / std::sqrt(1.125)))) < 1.e-13);
  linear.hermite = {};
  CHECK_FALSE(
      evaluate(g, mesh.faces()[1], linear, {4, 4}, tie.ray, false).valid);
  nodes.scene = "other";
  CHECK_THROWS_AS(fit(mesh, nodes), std::invalid_argument);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  Patch p{};
  p.has_h = true;
  p.has_ct = true;
  const auto gate = [&](double eta, double lim) {
    return classify_v1(p, 4 * eta, nan, lim, false, false, 1).decision.mask;
  };
  CHECK(gate(std::nextafter(2.5e-15, 0.), 1) == -1);
  CHECK(gate(2.5e-15, 1) == -1);
  CHECK(gate(std::nextafter(2.5e-15, 1.), 1) == 1);
  CHECK(gate(1.e-12, std::nextafter(1.e-10, 0.)) == -1);
  CHECK(gate(1.e-12, 1.e-10) == -1);
  CHECK(gate(1.e-12, std::nextafter(1.e-10, 1.)) == 1);
  CHECK(gate(.1, 1) == -1);
  CHECK(gate(std::nextafter(.1, 0.), 1) == 1);
  CHECK(gate(std::nextafter(.1, 1.), 1) == -1);
  CHECK(gate(nan, 1) == -1);
  CHECK(classify_v1(p, nan, .04, 1, false, false, 1).decision.mask == 1);
  p.travel = std::nextafter(std::numbers::pi, 4.);
  CHECK(gate(.01, 1) == -1);
  p.travel = std::numbers::pi;
  CHECK(gate(.01, 1) == -1);
  p.travel = std::nextafter(std::numbers::pi, 0.);
  CHECK(gate(.01, 1) == 1);
  const auto queue =
      fallback("flat", {3, 5, 3}, {{1, 1}, {2, 2}, {1, 1}},
               {Decision::Conflict, Decision::Sky, Decision::Conflict});
  CHECK(queue.requests.size() == 1);
  CHECK(queue.scatter == std::vector<size_t>{0, absent, 0});
  CHECK_THROWS_AS(fallback("flat", {1, 1}, {{1, 1}, {2, 1}},
                           {Decision::Missing, Decision::Missing}),
                  std::invalid_argument);
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenCube",
                  "[Unit][ParallelAlgorithms]") {
  const Geometry g{true, 16, 8, 0., "sphere"};
  std::vector<Site> sites;
  std::vector<Triangle> faces;
  for (size_t i = 0; i < 8; ++i) {
    Vector q{};
    for (size_t j = 0; j < 3; ++j) {
      q[j] = (i & (size_t{1} << j)) ? cube_scale : -cube_scale;
    }
    sites.push_back({i, q});
  }
  for (size_t i = 0; i < 6; ++i) {
    const size_t a = i / 2;
    const size_t base = (i % 2 == 0 ? size_t{1} << a : 0);
    const size_t u = size_t{1} << ((a + 1) % 3), v = size_t{1} << ((a + 2) % 3);
    const size_t l = base + (i % 2 == 0 ? 0 : v),
                 r = base + (i % 2 == 0 ? v : 0);
    faces.push_back({{l, l + u, r + u}, i});
    faces.push_back({{r + u, r, l}, i});
  }
  const ScreenMesh mesh(g, sites, faces, 3);
  CHECK(mesh.locate({0, 4}).face == mesh.locate({16, 4}).face);
  CHECK(mesh.locate({4, 0}).face == absent);
  CHECK(mesh.locate({4, 8}).face == absent);
  CHECK(mesh.locate({4, 9}).face == absent);
  CHECK(mesh.locate_ray(unit({1, 1, 0})).count == 2);
  for (const auto& s : sites) {
    const auto owner = mesh.locate_ray(unit(s.q));
    REQUIRE(owner.count >= 3);
    for (const auto& f : mesh.faces()) {
      if (std::find(f.key.begin(), f.key.end(), s.id) != f.key.end()) {
        CHECK_FALSE(f.key < mesh.faces()[owner.face].key);
      }
    }
  }
  faces.pop_back();
  CHECK_THROWS_AS(ScreenMesh(g, sites, faces), std::invalid_argument);
}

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
  const ScreenMesh mesh(g, square(), triangles);
  std::vector<BeamSample> samples;
  for (const auto& s : mesh.sites()) {
    samples.push_back(camera_sample(g, session, g.pixel(unit(s.q)), s.id));
  }
  const auto beams = session.trace_beams(samples);
  CHECK_THROWS_AS(session_nodes(mesh, session, beams, "stale"),
                  std::invalid_argument);
  auto nodes = session_nodes(mesh, session, beams, session.beam_key());
  for (const auto& n : nodes.rows) {
    REQUIRE(n.valid);
  }
  const Reconstruction model(mesh, nodes);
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
  const auto answers =
      resolve(g, session, queue, {{}, {Visibility::Sky, approved}, {}},
              {camera_sample(g, session, {4.5, 3.5}, 100)});
  CHECK(answers[0].visibility == Visibility::Sky);
  CHECK(answers[0].direction == answers[2].direction);
  CHECK(answers[1].direction == approved);
}
}  // namespace
}  // namespace ray_tracing::screen
