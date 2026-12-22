// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once
#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>
namespace ray_tracing::screen {
using Point = std::array<double, 2>;
using Vector = std::array<double, 3>;
using Triple = std::array<size_t, 3>;
using Basis = std::array<Vector, 2>;
inline constexpr size_t absent = std::numeric_limits<size_t>::max();
inline constexpr double cube_scale = 4194304.;
/// Coordinates start at the upper left pixel corner. Focal length is
/// measured in image widths. The scene ID must include the beam backend.
struct Geometry {
  bool panorama;
  size_t width, height;
  double focal;
  std::string scene;
  bool dyadic_pixels = false;
  Vector ray(Point pixel) const;
  Point pixel(Vector ray) const;
  Basis pixel_columns(Vector ray) const;
};
/// A single physical vertex. A cube edge vertex belongs to both charts.
struct Site {
  size_t id;
  Vector q;
};
struct Triangle {
  Triple ids;
  size_t chart;
};
/// Local edge j goes from vertex j to (j+1)%3. Open edges use absent.
/// x is in fitting coordinates. Perspective location uses output pixels.
struct Face {
  Triple rows, key;
  size_t chart;
  std::array<Point, 3> x, location;
  Triple neighbors{absent, absent, absent}, local_edges{absent, absent, absent};
  double solid_angle;
};
struct Location {
  size_t face = absent, count = 0;
  Point local{};
  Vector ray{};
  bool conflict = false;
};
/// Native support and diffuse acceptance, each sky (1), dark (0) or absent
/// (-1).
struct Classification {
  int native = -1, mask = -1;
  bool operator==(const Classification&) const = default;
};
/// Immutable. Face rows retain input order, physical site IDs survive
/// permutations.
class ScreenMesh {
 public:
  ScreenMesh(Geometry geometry, std::vector<Site> sites,
             const std::vector<Triangle>& triangles, size_t bins = 64);
  const Geometry& geometry() const { return geometry_; }
  const std::vector<Face>& faces() const { return faces_; }
  const std::vector<Site>& sites() const { return sites_; }
  Location locate(Point pixel,
                  const std::vector<Classification>& classes = {}) const;
  Location locate_ray(Vector ray,
                      const std::vector<Classification>& classes = {}) const;
  std::vector<Location> locate_batch(
      const std::vector<Point>& pixels,
      const std::vector<Classification>& classes = {}, int threads = 1) const;

 private:
  Location search(Point pixel, Vector ray,
                  const std::vector<Classification>& classes) const;
  size_t bin(double x, double extent) const;
  Geometry geometry_;
  std::vector<Site> sites_;
  std::vector<Face> faces_;
  size_t bins_;
  std::vector<std::vector<size_t>> index_;
};
Basis tangent_basis(Vector ray);
Point chart_point(size_t chart, Vector ray);
Basis chart_columns(size_t chart, Vector ray);
}  // namespace ray_tracing::screen
