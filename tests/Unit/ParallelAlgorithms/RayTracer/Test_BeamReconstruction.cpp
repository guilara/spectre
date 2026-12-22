// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BeamReconstruction.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen {
namespace {
using namespace detail;
std::vector<Site> square() {
  const double q = cube_scale, d = q / 4;
  return {
      {10, {-d, q, d}}, {20, {d, q, d}}, {30, {d, q, -d}}, {40, {-d, q, -d}}};
}
const std::vector<Triangle> triangles{{{30, 40, 10}, 6}, {{10, 20, 30}, 6}};

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.BeamReconstruction",
                  "[Unit][ParallelAlgorithms]") {
  const Geometry g{false, 8, 8, .5, "flat", true};
  const ScreenMesh mesh(g, square(), triangles);
  const auto tie = mesh.locate({4, 4}, {{1, 1}, {1, -1}});
  Differential a{};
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

  const double sign = a.determinant;
  // Map each child control point to the parent affine field. All three
  // polynomials must agree at the centroid and on each internal edge.
  linear.has_ct = true;
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 10; ++j) {
      const auto& local = linear.hermite[j];
      const double u = local[0], v = local[1];
      const auto& left = linear.hermite[i];
      const auto& right = linear.hermite[(i + 1) % 3];
      for (size_t k = 0; k < 3; ++k) {
        linear.children[i][j][k] =
            (1 - u - v) * left[k] + u * right[k] + v * linear.hermite[9][k];
      }
    }
  }
  for (const Point uv :
       {Point{.25, .25}, Point{.5, .25}, Point{.25, .5}, Point{.125, .375},
        Point{.375, .125}, Point{.375, .5}, Point{1. / 3, 1. / 3}}) {
    const Point p{3 + 2 * (uv[0] + uv[1]), 3 + 2 * uv[1]};
    Differential d{};
    const auto ct = evaluate(g, mesh.faces()[1], linear, p, g.ray(p), true, &d);
    REQUIRE(ct.valid);
    const double norm = std::sqrt(1 + uv[0] * uv[0] + uv[1] * uv[1]);
    CHECK(ct.direction[0] == approx(uv[0] / norm));
    CHECK(ct.direction[1] == approx(uv[1] / norm));
    CHECK(ct.direction[2] == approx(1 / norm));
    REQUIRE(d.available);
    CHECK(d.pixel[0][2] == approx(-.5 * uv[0] / (norm * norm * norm)));
  }
  REQUIRE(sign != 0.);
  for (auto& c : linear.hermite) {
    c[0] = -c[0];
  }
  REQUIRE(
      evaluate(g, mesh.faces()[1], linear, {4, 3.5}, g.ray({4, 3.5}), false, &a)
          .valid);
  CHECK(a.determinant == approx(-sign));
  for (auto& c : linear.hermite) {
    c[0] = 0.;
  }
  REQUIRE(
      evaluate(g, mesh.faces()[1], linear, {4, 3.5}, g.ray({4, 3.5}), false, &a)
          .valid);
  CHECK_FALSE(a.conditioned);
  CHECK(std::abs(a.determinant) < 1.e-14);
  linear.hermite = {};
  CHECK_FALSE(
      evaluate(g, mesh.faces()[1], linear, {4, 4}, tie.ray, false).valid);
}
}  // namespace
}  // namespace ray_tracing::screen
