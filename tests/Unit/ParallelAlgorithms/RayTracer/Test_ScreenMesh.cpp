// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMesh.hpp"

namespace ray_tracing::screen {
namespace {
using detail::unit;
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
  CHECK(mesh.sites().size() == 8);
  CHECK(mesh.geometry().width == 16);
  const auto basis = tangent_basis({1., 0., 0.});
  CHECK(basis[0] == Vector{{0., 0., 1.}});
  CHECK(basis[1] == Vector{{0., -1., 0.}});
  CHECK(tangent_basis({-1., 0., 0.})[0] == Vector{{0., 0., -1.}});
  for (size_t chart = 0; chart < 6; ++chart) {
    Vector normal{};
    normal[chart / 2] = chart % 2 == 0 ? 1. : -1.;
    const auto columns = chart_columns(chart, normal);
    CHECK(detail::cross(columns[0], columns[1]) == normal);
    CHECK(chart_point(chart, normal) == Point{{0., 0.}});
    const auto shifted =
        unit(detail::add(normal, detail::scale(columns[0], .25)));
    CHECK(chart_point(chart, shifted)[0] == approx(.25));
  }
  CHECK_THROWS_AS(chart_columns(7, {1., 0., 0.}), std::invalid_argument);
  faces.pop_back();
  CHECK_THROWS_AS(ScreenMesh(g, sites, faces), std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen
