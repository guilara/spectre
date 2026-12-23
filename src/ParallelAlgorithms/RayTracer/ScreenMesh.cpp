// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenMesh.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <set>
#include <utility>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen {
using namespace detail;
namespace {
constexpr double tau = 2 * std::numbers::pi;
Basis axes(size_t c) {
  require(c <= 6);
  if (c == 6) {
    return {{{1, 0, 0}, {0, 0, -1}}};
  }
  Basis a{};
  a[0][(c / 2 + 1) % 3] = 1;
  a[1][(c / 2 + 2) % 3] = c % 2 == 0 ? 1 : -1;
  return a;
}
bool contains(const Face& f, Point p) {
  for (size_t i = 0; i < 3; ++i) {
    const auto a = f.location[i], d = delta(f.location[(i + 1) % 3], a),
               t = delta(p, a);
    const double u = d[0] * t[1], v = d[1] * t[0];
    if (f.chart != 6) {
      if (u - v < -4.e-14 * (std::abs(d[0]) + std::abs(d[1]))) {
        return false;
      }
    } else if (std::abs(u - v) <= 1.e-14 * (std::abs(u) + std::abs(v))) {
      // Exact on the 2^-13 pixel lattice, with extra precision near ties.
      if (d[0] * (static_cast<long double>(p[1]) - a[1]) <
          d[1] * (static_cast<long double>(p[0]) - a[0])) {
        return false;
      }
    } else if (u < v) {
      return false;
    }
  }
  return true;
}
}  // namespace
Vector Geometry::ray(Point p) const {
  const double x = p[0] / width - .5, y = (p[1] - .5 * height) / width;
  if (not panorama) {
    return unit({x, focal, -y});
  }
  return {std::sin(tau * x) * std::cos(tau * y),
          std::cos(tau * x) * std::cos(tau * y), -std::sin(tau * y)};
}
Point Geometry::pixel(Vector v) const {
  if (not panorama) {
    return {.5 * width + width * focal * v[0] / v[1],
            .5 * height - width * focal * v[2] / v[1]};
  }
  return {width * (.5 + std::atan2(v[0], v[1]) / tau),
          .5 * height - width * std::atan2(v[2], std::hypot(v[0], v[1])) / tau};
}
Basis Geometry::pixel_columns(Vector v) const {
  if (not panorama) {
    return {scale(project({1, 0, 0}, v), v[1] / focal),
            scale(project({0, 0, -1}, v), v[1] / focal)};
  }
  const double l = std::atan2(v[0], v[1]);
  return {
      scale({v[1], -v[0], 0}, tau),
      scale({v[2] * std::sin(l), v[2] * std::cos(l), -std::hypot(v[0], v[1])},
            tau)};
}
Basis tangent_basis(Vector v) {
  Vector a{};
  a[static_cast<size_t>(std::min_element(v.begin(), v.end(),
                                         [](double x, double y) {
                                           return std::abs(x) < std::abs(y);
                                         }) -
                        v.begin())] = 1;
  const auto b = unit(cross(v, a));
  return {b, cross(v, b)};
}
Point chart_point(size_t c, Vector v) {
  const auto a = axes(c);
  const double s = c == 6 ? v[1] : std::abs(v[c / 2]);
  require(s > 0);
  return {dot(v, a[0]) / s, dot(v, a[1]) / s};
}
Basis chart_columns(size_t c, Vector v) {
  auto a = axes(c);
  const double s = c == 6 ? v[1] : std::abs(v[c / 2]);
  for (auto& x : a) {
    x = scale(project(x, v), s);
  }
  return a;
}
size_t ScreenMesh::bin(double x, double extent) const {
  return static_cast<size_t>(
      std::clamp(x / extent * bins_, 0., static_cast<double>(bins_ - 1)));
}
ScreenMesh::ScreenMesh(Geometry geometry, std::vector<Site> sites,
                       const std::vector<Triangle>& triangles, size_t bins)
    : geometry_(std::move(geometry)), sites_(std::move(sites)), bins_(bins) {
  const auto& g = geometry_;
  const bool plane = not g.panorama;
  require(g.width > 0 and g.height > 0 and not g.scene.empty() and bins > 0 and
          bins <= 1024 and
          (plane ? (g.focal > 0 and std::isfinite(g.focal))
                 : g.height == g.width / 2 and g.width % 2 == 0));
  index_.resize((plane ? 1 : 6) * bins * bins);
  std::map<size_t, size_t> rows;
  std::set<Vector> points;
  for (size_t i = 0; i < sites_.size(); ++i) {
    const auto& s = sites_[i];
    const auto v = unit(s.q);
    require(rows.emplace(s.id, i).second and points.insert(s.q).second);
    if (plane) {
      require(s.q[1] == cube_scale);
      const auto p = g.pixel(v);
      require(p[0] >= -1.e-9 and p[0] <= g.width + 1.e-9 and p[1] >= -1.e-9 and
              p[1] <= g.height + 1.e-9);
    } else {
      for (double x : s.q) {
        require(std::abs(x) <= cube_scale and x == std::round(x));
      }
    }
  }
  std::set<Triple> keys;
  std::map<std::array<size_t, 2>, std::pair<size_t, size_t>> edges;
  faces_.reserve(triangles.size());
  for (const auto& t : triangles) {
    const size_t n = faces_.size(), c = t.chart;
    require(plane ? c == 6 : c < 6);
    auto& f = faces_.emplace_back();
    f.chart = c;
    f.key = t.ids;
    std::sort(f.key.begin(), f.key.end());
    require(keys.insert(f.key).second);
    std::array<Vector, 3> v{};
    size_t x0 = bins, y0 = bins, x1 = 0, y1 = 0;
    for (size_t j = 0; j < 3; ++j) {
      require(rows.contains(t.ids[j]));
      f.rows[j] = rows.at(t.ids[j]);
      const auto q = sites_[f.rows[j]].q;
      v[j] = unit(q);
      require(plane or q[c / 2] == (c % 2 == 0 ? cube_scale : -cube_scale));
      f.x[j] = chart_point(c, q);
      auto p = plane ? g.pixel(v[j]) : f.x[j];
      if (plane and g.dyadic_pixels) {
        for (auto& x : p) {
          const double exact = std::round(x * 8192.) / 8192.;
          require(std::abs(x - exact) < 1.e-9);
          x = exact;
        }
      }
      f.location[j] = p;
      if (not plane) {
        p[0] += 1;
        p[1] += 1;
      }
      const double w = plane ? g.width : 2, h = plane ? g.height : 2;
      x0 = std::min(x0, bin(p[0] - 1.e-10, w));
      x1 = std::max(x1, bin(p[0] + 1.e-10, w));
      y0 = std::min(y0, bin(p[1] - 1.e-10, h));
      y1 = std::max(y1, bin(p[1] + 1.e-10, h));
    }
    const auto a = delta(f.x[1], f.x[0]), b = delta(f.x[2], f.x[0]);
    const double l = std::max({std::hypot(a[0], a[1]), std::hypot(b[0], b[1]),
                               std::hypot(a[0] - b[0], a[1] - b[1])});
    require(det(a, b) > 1.e-9 * l * l);
    f.solid_angle =
        2 * std::atan2(dot(v[0], cross(v[1], v[2])),
                       1 + dot(v[0], v[1]) + dot(v[1], v[2]) + dot(v[2], v[0]));
    require(f.solid_angle > 0);
    for (size_t j = 0; j < 3; ++j) {
      const auto i = t.ids[j], k = t.ids[(j + 1) % 3];
      std::array<size_t, 2> edge{std::min(i, k), std::max(i, k)};
      const auto [it, fresh] = edges.emplace(edge, std::pair{n, j});
      if (not fresh) {
        const auto [other, l2] = it->second;
        auto& prev = faces_[other];
        require(prev.neighbors[l2] == absent and
                prev.rows[l2] == f.rows[(j + 1) % 3]);
        prev.neighbors[l2] = n;
        prev.local_edges[l2] = j;
        f.neighbors[j] = other;
        f.local_edges[j] = l2;
      }
    }
    for (size_t y = y0; y <= y1; ++y) {
      for (size_t x = x0; x <= x1; ++x) {
        index_[((plane ? 0 : c) * bins + y) * bins + x].push_back(n);
      }
    }
  }
  if (not plane) {
    for (const auto& f : faces_) {
      for (auto n : f.neighbors) {
        require(n != absent);
      }
    }
  }
}

Location ScreenMesh::locate(Point p,
                            const std::vector<Classification>& classes) const {
  require(classes.empty() or classes.size() == faces_.size());
  Location out{};
  const auto& g = geometry_;
  const bool plane = not g.panorama;
  if (not std::isfinite(p[0]) or not std::isfinite(p[1]) or p[1] < 0 or
      p[1] > g.height) {
    return out;
  }
  if (plane) {
    if (p[0] < 0 or p[0] > g.width) {
      return out;
    }
  } else {
    if (p[1] == 0 or p[1] == g.height) {
      return out;
    }
    p[0] = std::fmod(p[0], g.width);
    if (p[0] < 0) {
      p[0] += g.width;
    }
  }
  return search(p, g.ray(p), classes);
}
Location ScreenMesh::locate_ray(
    Vector ray, const std::vector<Classification>& classes) const {
  require(classes.empty() or classes.size() == faces_.size());
  require(std::abs(length(ray) - 1) < 1.e-12);
  if (not geometry_.panorama) {
    if (ray[1] <= 0) {
      return {};
    }
    return locate(geometry_.pixel(ray), classes);
  }
  return search({}, ray, classes);
}
Location ScreenMesh::search(Point p, Vector ray,
                            const std::vector<Classification>& classes) const {
  Location out{};
  out.ray = ray;
  const auto& g = geometry_;
  const bool plane = not g.panorama;
  const auto visit = [&](size_t c, Point x) {
    const auto ix = bin(plane ? x[0] : 1 + x[0], plane ? g.width : 2),
               iy = bin(plane ? x[1] : 1 + x[1], plane ? g.height : 2);
    for (size_t i : index_[(c * bins_ + iy) * bins_ + ix]) {
      if (not contains(faces_[i], x)) {
        continue;
      }
      ++out.count;
      if (out.face != absent and not classes.empty() and
          classes[out.face] != classes[i]) {
        out.conflict = true;
      }
      if (out.face == absent or faces_[i].key < faces_[out.face].key) {
        out.face = i;
        out.local = x;
      }
    }
  };
  if (plane) {
    visit(0, p);
  } else {
    const auto& v = out.ray;
    const double m = std::max({std::abs(v[0]), std::abs(v[1]), std::abs(v[2])});
    for (size_t a = 0; a < 3; ++a) {
      if (std::abs(v[a]) >= m - 2.e-14) {
        const auto c = 2 * a + (v[a] < 0);
        visit(c,
              {v[(a + 1) % 3] / m, v[(a + 2) % 3] * (v[a] < 0 ? -1 : 1) / m});
      }
    }
    if (out.face != absent) {
      out.local = chart_point(faces_[out.face].chart, v);
    }
  }
  return out;
}
std::vector<Location> ScreenMesh::locate_batch(
    const std::vector<Point>& p, const std::vector<Classification>& classes,
    int threads) const {
  require(threads > 0 and (classes.empty() or classes.size() == faces_.size()));
  std::vector<Location> out(p.size());
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < p.size(); ++i) {
    out[i] = locate(p[i], classes);
  }
  return out;
}
}  // namespace ray_tracing::screen
