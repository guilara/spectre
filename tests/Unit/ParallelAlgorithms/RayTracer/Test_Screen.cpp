// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenSession.hpp"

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
  // Exhaust every closed triangle on the half-pixel grid. The shared
  // diagonal is owned by the smaller physical key in either row order.
  auto reversed = triangles;
  std::reverse(reversed.begin(), reversed.end());
  const ScreenMesh permuted(g, square(), reversed, 3);
  std::vector<Point> pixels;
  for (int y = 5; y <= 11; ++y) {
    for (int x = 5; x <= 11; ++x) {
      pixels.push_back({.5 * x, .5 * y});
    }
  }
  const auto batch = permuted.locate_batch(pixels);
  REQUIRE(batch.size() == pixels.size());
  for (size_t i = 0; i < pixels.size(); ++i) {
    const auto [x, y] = pixels[i];
    const bool inside = x >= 3 and x <= 5 and y >= 3 and y <= 5;
    const size_t count = inside ? (x == y ? 2 : 1) : 0;
    CHECK(batch[i].count == count);
    CHECK(mesh.locate(pixels[i]).count == count);
    if (inside) {
      CHECK(batch[i].face == (x >= y ? 0 : 1));
      CHECK(mesh.locate(pixels[i]).face == (x >= y ? 1 : 0));
    }
  }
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
  Nodes constant = nodes;
  for (auto& node : constant.rows) {
    node.direction = {0., 1., 0.};
    node.derivative = {};
  }
  const auto uniform = fit(mesh, constant);
  for (const auto& patch : uniform) {
    REQUIRE(patch.has_ct);
    for (const auto& child : patch.children) {
      for (const auto& control : child) {
        CHECK_ITERABLE_APPROX(control, (Vector{{0., 1., 0.}}));
      }
    }
  }
  // Linear radial jets change one Bezier control's sign while the
  // vertex directions and the edge midpoint remain in one hemisphere.
  for (size_t i = 0; i < constant.rows.size(); ++i) {
    auto& node = constant.rows[i];
    for (size_t j = 0; j < 2; ++j) {
      node.derivative[j] = {0., -12. * node.axes[j][0], 0.};
    }
  }
  const auto unsafe = fit(mesh, constant);
  CHECK_FALSE(unsafe[1].has_h);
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

  nodes.scene = "other";
  CHECK_THROWS_AS(fit(mesh, nodes), std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen
