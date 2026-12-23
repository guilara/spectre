// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace ray_tracing::screen {
/// Coordinate pair in the chart or raster specified by the caller.
using Point = std::array<double, 2>;
/// Three Cartesian components ordered right, forward and up on the camera.
using Vector = std::array<double, 3>;
/// Three indices in vertex or edge order.
using Triple = std::array<size_t, 3>;
/// Two vector columns in the order of the input coordinates.
using Basis = std::array<Vector, 2>;
/// Sentinel for an invalid row, edge or subpatch index.
inline constexpr size_t absent = std::numeric_limits<size_t>::max();
/// Absolute normal coordinate of a cube face in lattice units.
inline constexpr double cube_scale = 4194304.;
/// Coordinates start at the upper left pixel corner. Focal length is
/// measured in image widths. The scene ID must include the beam backend.
struct Geometry {
  /// Use longitude and latitude instead of a perspective plane.
  bool panorama;
  /// Horizontal pixel count.
  size_t width;
  /// Vertical pixel count.
  size_t height;
  /// Perspective focal length in image widths.
  double focal;
  /// Identity of the scene including vertex propagation.
  std::string scene;
  /// Require perspective sites on the 1/8192 pixel lattice.
  bool dyadic_pixels = false;
  /// Unit camera direction for a continuous (right, down) pixel position.
  Vector ray(Point pixel) const;
  /// Project a unit ray. Perspective rays must point forward.
  Point pixel(Vector ray) const;
  /// Direction derivatives for right and down displacements of one image
  /// width. Divide each column by width for derivatives per pixel.
  Basis pixel_columns(Vector ray) const;
};
/// A single physical vertex. A cube edge vertex belongs to both charts.
struct Site {
  /// Persistent vertex key independent of storage row.
  size_t id;
  /// Unnormalized camera ray in cube or plane coordinates.
  Vector q;
};
/// Three physical site IDs in one chart.
struct Triangle {
  /// Vertex keys in positive chart orientation.
  Triple ids;
  /// Cube face (0 to 5) or perspective plane (6).
  size_t chart;
};
/// Local edge j goes from vertex j to (j+1)%3. Open edges use absent.
/// x is in fitting coordinates. Perspective location uses output pixels.
struct Face {
  /// Site rows in local vertex order.
  Triple rows;
  /// Sorted physical IDs for ownership ties.
  Triple key;
  /// Projection chart shared by the three corners.
  size_t chart;
  /// Chart coordinates of the three interpolation nodes.
  std::array<Point, 3> x;
  /// Coordinates for containment in pixels or cube chart units.
  std::array<Point, 3> location;
  /// Adjacent face rows by edge, or absent.
  Triple neighbors{absent, absent, absent};
  /// Matching edge in each neighbor, or absent.
  Triple local_edges{absent, absent, absent};
  /// Oriented spherical area in steradians.
  double solid_angle;
};
/// The selected face row is absent when count is zero. At shared points the
/// smallest sorted vertex key wins. Different incident classifications set
/// conflict even though the selected owner remains deterministic.
struct Location {
  /// Winning face row or absent.
  size_t face = absent;
  /// Number of containing faces before tie breaking.
  size_t count = 0;
  /// Query in the winning chart, in pixels for perspective.
  Point local{};
  /// Unit camera direction of the query.
  Vector ray{};
  /// Incident faces disagree on support or acceptance.
  bool conflict = false;
};
/// Native support and diffuse acceptance, each sky (1), dark (0) or absent
/// (-1).
struct Classification {
  /// Native reconstruction support.
  int native = -1;
  /// Diffuse gate result before ordinary fallback.
  int mask = -1;
  /// Compare both native support and diffuse acceptance.
  bool operator==(const Classification&) const = default;
};
/// Immutable. Face rows retain input order, physical site IDs survive
/// permutations.
class ScreenMesh {
 public:
  /// Build the index with bins subdivisions per coordinate.
  ScreenMesh(Geometry geometry, std::vector<Site> sites,
             const std::vector<Triangle>& triangles, size_t bins = 64);
  /// Borrow the projection and scene identity.
  const Geometry& geometry() const { return geometry_; }
  /// Borrow faces in triangle input order.
  const std::vector<Face>& faces() const { return faces_; }
  /// Borrow sites in node table order.
  const std::vector<Site>& sites() const { return sites_; }
  /// Locate a pixel, wrapping panorama longitude. Supply one classification
  /// per face to detect conflicts, or an empty vector for geometry alone.
  Location locate(Point pixel,
                  const std::vector<Classification>& classes = {}) const;
  /// Locate a unit camera direction with the same tie rules as locate().
  Location locate_ray(Vector ray,
                      const std::vector<Classification>& classes = {}) const;
  /// Locate pixels in input order using a positive host thread count.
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
/// Oriented orthonormal tangents whose cross product is the unit ray.
Basis tangent_basis(Vector ray);
/// Project onto a cube face (0 through 5) or the forward plane (6).
/// The ray must lie in the selected chart with positive projection scale.
Point chart_point(size_t chart, Vector ray);
/// Derivatives of the unit direction with respect to the chart coordinates.
Basis chart_columns(size_t chart, Vector ray);
}  // namespace ray_tracing::screen
