// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/BeamReconstruction.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen {
using namespace detail;
namespace {
bool positive(const Cubic& c, Vector axis) {
  return std::all_of(c.begin(), c.end(),
                     [&](Vector v) { return dot(v, axis) > 1.e-8; });
}
Vector mean(Vector a, Vector b, Vector c) {
  return scale(add(add(a, b), c), 1. / 3);
}
Patch construct(const ScreenMesh& mesh, const Nodes& data, const Face& f) {
  Patch patch{};
  std::array<Vector, 3> rays{}, n{};
  std::array<Basis, 3> jets{};
  auto& h = patch.hermite;
  patch.has_h = true;
  patch.dark = true;
  bool sky = true;
  for (size_t i = 0; i < 3; ++i) {
    const auto row = f.rows[i];
    const auto& node = data.rows[row];
    rays[i] = unit(mesh.sites()[row].q);
    n[i] = node.direction;
    h[i] = n[i];
    patch.dark &= node.visibility == Visibility::Captured;
    sky &= node.visibility == Visibility::Sky;
    patch.has_h &= node.valid;
    const auto columns = chart_columns(f.chart, rays[i]);
    for (size_t a = 0; a < 2; ++a) {
      jets[i][a] = combine(node.derivative, components(node.axes, columns[a]));
    }
  }
  patch.mixed = not(sky or patch.dark);
  Vector axis = add(add(n[0], n[1]), n[2]);
  axis = scale(axis, 1 / std::max(length(axis), 1.e-100));
  for (size_t i = 0; i < 3; ++i) {
    const size_t j = (i + 1) % 3;
    const auto a = combine(jets[i], delta(f.x[j], f.x[i])),
               b = combine(jets[j], delta(f.x[i], f.x[j]));
    h[3 + 2 * i] = add(n[i], scale(a, 1. / 3));
    h[4 + 2 * i] = add(n[j], scale(b, 1. / 3));
    const auto q = add(scale(add(n[i], n[j]), .5), scale(add(a, b), .25));
    h[9] = add(h[9], scale(q, 1. / 3));
    patch.has_h &= dot(n[i], n[j]) > 0 and dot(q, axis) > 1.e-8;
    for (size_t k : {i, j}) {
      const auto& node = data.rows[f.rows[k]];
      if (not node.valid) {
        patch.travel = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      const auto projected = project(rays[k == i ? j : i], rays[k]);
      if (not(length(projected) > 0)) {
        patch.travel = std::numeric_limits<double>::quiet_NaN();
        continue;
      }
      const auto tangent = unit(projected);
      patch.travel = std::max(
          patch.travel,
          length(combine(node.derivative, components(node.axes, tangent))) *
              angle(rays[i], rays[j]));
    }
  }
  patch.has_h &= positive(h, axis);
  if (not patch.has_h) {
    return patch;
  }
  // Solve the Bernstein constraints directly. Each outer edge fixes four
  // controls, and each endpoint jet fixes a control toward the centroid.
  auto& children = patch.children;
  for (size_t i = 0; i < 3; ++i) {
    const size_t j = (i + 1) % 3, k = (i + 2) % 3;
    auto& c = children[i];
    c[0] = n[i];
    c[1] = n[j];
    c[3] = h[3 + 2 * i];
    c[4] = h[4 + 2 * i];
    c[8] = mean(c[0], c[3], h[4 + 2 * k]);
    c[5] = mean(c[1], c[4], h[3 + 2 * j]);
    // Direction from edge midpoint to centroid. The normal component
    // uses the mean endpoint jet, the tangential one the cubic trace.
    const auto e = delta(f.x[j], f.x[i]), d = delta(f.x[k], f.x[i]);
    const double l = std::hypot(e[0], e[1]);
    const Point normal{-e[1] / l, e[0] / l};
    const auto gn =
        scale(add(combine(jets[i], normal), combine(jets[j], normal)), .5);
    const auto gt =
        scale(add(add(c[4], c[1]), scale(add(c[0], c[3]), -1)), .75);
    const auto midpoint =
        scale(add(add(c[0], c[1]), scale(add(c[3], c[4]), 3)), .125);
    const auto inward =
        add(scale(gn, det(e, d) / (3 * l)),
            scale(gt, ((d[0] * e[0] + d[1] * e[1]) / (l * l) - .5) / 3));
    c[9] = add(scale(add(midpoint, scale(inward, 1. / 3)), 2),
               scale(add(c[8], c[5]), -.5));
  }
  // C1 across each radial segment determines the inner ring and center.
  for (size_t i = 0; i < 3; ++i) {
    auto& c = children[i];
    auto& prev = children[(i + 2) % 3];
    c[7] = mean(c[8], c[9], prev[9]);
    prev[6] = c[7];
  }
  patch.has_ct = true;
  for (auto& c : children) {
    c[2] = mean(children[0][7], children[1][7], children[2][7]);
    patch.has_ct &= positive(c, axis);
  }
  return patch;
}
}  // namespace
std::vector<Patch> fit(const ScreenMesh& mesh, const Nodes& nodes,
                       int threads) {
  require(nodes.scene == mesh.geometry().scene and
          nodes.panorama == mesh.geometry().panorama and
          nodes.rows.size() == mesh.sites().size() and threads > 0);
  for (size_t i = 0; i < nodes.rows.size(); ++i) {
    const auto& n = nodes.rows[i];
    require(n.visibility == Visibility::Sky or
            n.visibility == Visibility::Captured or
            n.visibility == Visibility::Unknown);
    require(std::isfinite(length(n.direction)));
    for (size_t j = 0; j < 2; ++j) {
      require(std::isfinite(length(n.derivative[j])) and
              std::isfinite(length(n.axes[j])));
    }
    if (n.valid) {
      require(n.visibility == Visibility::Sky and
              std::abs(length(n.direction) - 1) < 1.e-8);
      for (auto a : n.axes) {
        require(std::abs(length(a) - 1) < 1.e-8);
      }
      require(dot(cross(n.axes[0], n.axes[1]), unit(mesh.sites()[i].q)) >
              1 - 1.e-8);
    }
  }
  std::vector<Patch> out(mesh.faces().size());
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < out.size(); ++i) {
    out[i] = construct(mesh, nodes, mesh.faces()[i]);
  }
  return out;
}

Value evaluate(const Geometry& g, const Face& f, const Patch& patch, Point p,
               Vector ray, bool ct, Differential* result) {
  if (result != nullptr) {
    *result = {};
  }
  if (not(ct ? patch.has_ct : patch.has_h)) {
    return {};
  }
  const auto& x = f.location;
  const auto a = delta(x[1], x[0]), b = delta(x[2], x[0]), t = delta(p, x[0]);
  const double area = det(a, b);
  const auto divide = [&](double z) {
    return g.panorama ? z / area : z * (1 / area);
  };
  const double v = divide(det(t, b)), w = divide(det(a, t));
  const Vector bary{1 - v - w, v, w};
  const size_t r = static_cast<size_t>(
      std::min_element(bary.begin(), bary.end()) - bary.begin());
  const size_t k = ct ? (r + 1) % 3 : 0, j = (k + 1) % 3;
  const double u = ct ? bary[k] - bary[r] : bary[0],
               y = ct ? bary[j] - bary[r] : v, z = ct ? 3 * bary[r] : w;
  const auto& c = ct ? patch.children[k] : patch.hermite;
  const auto triple = [&](double l, double m) {
    return g.panorama ? 3 * l * l * m : l * l * m * 3;
  };
  const std::array<double, 10> weights{
      u * u * u,    y * y * y,
      z * z * z,    triple(u, y),
      triple(y, u), triple(y, z),
      triple(z, y), triple(z, u),
      triple(u, z), g.panorama ? 6 * u * y * z : u * y * z * 6};
  Vector raw{};
  for (size_t i = 0; i < 10; ++i) {
    raw = add(raw, scale(c[i], weights[i]));
  }
  const double norm = length(raw);
  if (not(norm > 1.e-100 and std::isfinite(norm))) {
    return {};
  }
  const Vector n = g.panorama ? unit(raw) : scale(raw, 1 / norm);
  Value value{n, ct ? k : absent, true};
  if (result == nullptr) {
    return value;
  }
  // Quadratic Bernstein nets for the three partial derivatives.
  const auto partial = [&](Triple corners, Triple edges) {
    Vector s =
        add(add(scale(c[corners[0]], u * u), scale(c[corners[1]], y * y)),
            scale(c[corners[2]], z * z));
    return scale(
        add(s,
            scale(add(add(scale(c[edges[0]], u * y), scale(c[edges[1]], y * z)),
                      scale(c[edges[2]], z * u)),
                  2)),
        3);
  };
  const auto du = partial({0, 4, 7}, {3, 9, 8}),
             dy = partial({3, 1, 6}, {4, 5, 9}),
             dz = partial({8, 5, 2}, {9, 6, 7});
  Basis grad{};
  for (size_t i = 0; i < 2; ++i) {
    const double dv = (i == 0 ? b[1] : -b[0]) / area,
                 dw = (i == 0 ? -a[1] : a[0]) / area;
    const Vector d{-dv - dw, dv, dw};
    const auto col = add(add(scale(du, ct ? d[k] - d[r] : d[0]),
                             scale(dy, ct ? d[j] - d[r] : dv)),
                         scale(dz, ct ? 3 * d[r] : dw));
    grad[i] = scale(project(col, n), 1 / norm);
  }
  const auto basis = tangent_basis(ray);
  const auto pixel = g.pixel_columns(ray);
  auto columns = g.panorama ? chart_columns(f.chart, ray) : pixel;
  if (not g.panorama) {
    for (auto& col : columns) {
      col = scale(col, 1. / g.width);
    }
  }
  const auto m = components(basis, columns[0]),
             l = components(basis, columns[1]);
  const double jac = det(m, l);
  if (not(jac > 0)) {
    return value;
  }
  auto& s = result->angular;
  s = {combine(grad, {l[1] / jac, -m[1] / jac}),
       combine(grad, {-l[0] / jac, m[0] / jac})};
  for (size_t i = 0; i < 2; ++i) {
    result->pixel[i] =
        scale(combine(s, components(basis, pixel[i])), 1. / g.width);
  }
  result->determinant = dot(n, cross(s[0], s[1]));
  const double aa = dot(s[0], s[0]), bb = dot(s[1], s[1]);
  result->large =
      std::sqrt(.5 * (aa + bb + std::hypot(aa - bb, 2 * dot(s[0], s[1]))));
  result->small =
      result->large > 0 ? length(cross(s[0], s[1])) / result->large : 0;
  result->available =
      std::isfinite(result->large) and std::isfinite(result->small);
  result->conditioned = result->available and result->large > 0 and
                        result->small >= 1.e-8 * result->large;
  return value;
}
}  // namespace ray_tracing::screen
