// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "TiledMesh.hpp"
#include <algorithm>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <stdexcept>
#include <tuple>

namespace stellar::tiles {
namespace {
using I = int64_t;
using W = boost::multiprecision::int256_t;
using L = boost::multiprecision::int512_t;
constexpr I scale = I{1} << 32;
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Uncertified stellar topology");
}
I fixed(double x) {
  check(std::abs(x) < (1 << 26) && std::trunc(x * scale) == x * scale);
  return static_cast<I>(x * scale);
}
struct P {
  size_t rank;
  I x, y;
};
P point(Point p) { return {p.rank, fixed(p.x), fixed(p.y)}; }
auto cross(P a, P b, P c) {
  return __int128(b.x - a.x) * (c.y - a.y) - __int128(b.y - a.y) * (c.x - a.x);
}
// The largest (x,rank) in a cocircular circuit is inserted last
// and wins the tie. All synthetic vertices precede real sites.
bool inside(P a, P b, P c, P p) {
  I x = a.x - p.x, y = a.y - p.y, u = b.x - p.x, v = b.y - p.y, h = c.x - p.x,
    k = c.y - p.y;
  auto det = [](auto X, auto Y, auto U, auto V, auto H, auto K) {
    return (X * X + Y * Y) * (U * K - V * H) +
           (U * U + V * V) * (H * Y - K * X) +
           (H * H + K * K) * (X * V - Y * U);
  };
  const double d =
      det(double(x), double(y), double(u), double(v), double(h), double(k));
  const double m = double(std::max({std::abs(x), std::abs(y), std::abs(u),
                                    std::abs(v), std::abs(h), std::abs(k)}));
  if (std::abs(d) > 1.e-12 * m * m * m * m)
    return d > 0;
  return det(W(x), W(y), W(u), W(v), W(h), W(k)) >= 0;
}
bool contains(Box b, P a, P c, P d) {
  auto test = [](I sum, I lo, I hi) {
    return 3 * scale * lo <= sum && sum < 3 * scale * hi;
  };
  return test(a.x + c.x + d.x, b.left, b.right) &&
         test(a.y + c.y + d.y, b.top, b.bottom);
}
bool intersects(Box q, P a, P b, P c) {
  I x = q.left * scale, y = q.top * scale, u = q.right * scale,
    v = q.bottom * scale;
  if (std::max({a.x, b.x, c.x}) < x || std::min({a.x, b.x, c.x}) > u ||
      std::max({a.y, b.y, c.y}) < y || std::min({a.y, b.y, c.y}) > v)
    return false;
  auto side = [&](P s, P t) {
    return cross(s, t, {0, t.y > s.y ? x : u, t.x > s.x ? v : y}) >= 0;
  };
  return side(a, b) && side(b, c) && side(c, a);
}
// Nearest point in each missing rectangle in homogeneous coordinates.
bool clear(P a, P b, P c, const std::vector<Box>& missing) {
  if (missing.empty())
    return true;
  W x = b.x - a.x, y = b.y - a.y, u = c.x - a.x, v = c.y - a.y;
  W d = 2 * (x * v - u * y), s = x * x + y * y, t = u * u + v * v,
    X = s * v - t * y, Y = t * x - s * u;
  L radius = L(X) * X + L(Y) * Y;
  for (auto r : missing) {
    W dx = X - std::clamp(X, d * (scale * r.left - a.x),
                          d * (scale * r.right - a.x));
    W dy = Y - std::clamp(Y, d * (scale * r.top - a.y),
                          d * (scale * r.bottom - a.y));
    if (L(dx) * dx + L(dy) * dy <= radius)
      return false;
  }
  return true;
}
using Indices = std::array<int, 3>;
struct Face {
  Indices p, n;
};
struct Rim {
  int a, b, other, slot;
};
// Walk to the new site, flood its connected cavity, stitch the rim.
// Each insertion adds exactly two faces in the enclosing triangle.
std::vector<Face> triangulate(const std::vector<P>& p, int count) {
  std::vector<Face> f;
  f.reserve(2 * count + 1);
  f.push_back({{count, count + 1, count + 2}, {-1, -1, -1}});
  std::vector<int> link(p.size(), -1), bad;
  std::vector<bool> mark(2 * count + 1);
  std::vector<Rim> rim;
  int hint = 0;
  for (int i = 0; i < count; ++i) {
    auto z = p[i];
    for (size_t step = 0;; ++step) {
      check(step < f.size());
      auto v = f[hint].p;
      int j = 0;
      while (j < 3 && cross(p[v[j]], p[v[(j + 1) % 3]], z) >= 0)
        ++j;
      if (j == 3)
        break;
      hint = f[hint].n[j];
      check(hint >= 0);
    }
    bad.assign(1, hint);
    mark[hint] = true;
    for (size_t k = 0; k < bad.size(); ++k) {
      for (int n : f[bad[k]].n)
        if (n >= 0 && !mark[n]) {
          auto v = f[n].p;
          if (inside(p[v[0]], p[v[1]], p[v[2]], z)) {
            mark[n] = true;
            bad.push_back(n);
          }
        }
    }
    rim.clear();
    for (int m : bad)
      for (int j = 0; j < 3; ++j) {
        int n = f[m].n[j];
        if (n >= 0 && mark[n])
          continue;
        int slot = 0;
        if (n >= 0) {
          while (slot < 3 && f[n].n[slot] != m)
            ++slot;
          check(slot < 3);
        }
        rim.push_back({f[m].p[j], f[m].p[(j + 1) % 3], n, slot});
      }
    check(rim.size() == bad.size() + 2);
    for (int j = 0; j < 2; ++j) {
      bad.push_back(int(f.size()));
      f.emplace_back();
    }
    for (size_t j = 0; j < rim.size(); ++j) {
      auto [a, b, n, slot] = rim[j];
      check(cross(p[a], p[b], z) > 0 && link[a] == -1);
      hint = bad[j];
      mark[hint] = false;
      link[a] = hint;
      f[hint] = {{a, b, i}, {n, -1, -1}};
      if (n >= 0)
        f[n].n[slot] = hint;
    }
    for (auto e : rim) {
      int a = link[e.a], b = link[e.b];
      check(b >= 0);
      f[a].n[1] = b;
      f[b].n[2] = a;
    }
    for (auto e : rim)
      link[e.a] = -1;
  }
  return f;
}
bool valid(Box b) { return b.left < b.right && b.top < b.bottom; }
Box clip(Box b, Box q) {
  return {std::max(b.left, q.left), std::max(b.top, q.top),
          std::min(b.right, q.right), std::min(b.bottom, q.bottom)};
}
bool within(Box b, Box q) {
  return valid(b) && b.left >= q.left && b.top >= q.top && b.right <= q.right &&
         b.bottom <= q.bottom;
}
std::vector<Box> difference(Box q, Box b) {
  if (!valid(b))
    return {q};
  std::vector<Box> v;
  for (Box r : {Box{q.left, q.top, q.right, b.top},
                Box{q.left, b.bottom, q.right, q.bottom},
                Box{q.left, b.top, b.left, b.bottom},
                Box{b.right, b.top, q.right, b.bottom}})
    if (valid(r))
      v.push_back(r);
  return v;
}
}  // namespace
Box ownership(Box d, Box c, Box b) {
  check(within(b, c) && within(c, d));
  return {b.left == c.left ? d.left : b.left, b.top == c.top ? d.top : b.top,
          b.right == c.right ? d.right : b.right,
          b.bottom == c.bottom ? d.bottom : b.bottom};
}
bool owns(Box r, Point a, Point b, Point c) {
  check(within(r, {-8000000, -8000000, 8000000, 8000000}));
  return contains(r, point(a), point(b), point(c));
}
Mesh certify(const Layout& layout, Box r, int initial, size_t limit) {
  Box d = layout.domain;
  check(within(r, d) && within(d, {-4000000, -4000000, 4000000, 4000000}) &&
        initial >= 0 && initial <= 8000000 && limit <= 1000000);
  Mesh out;
  int extent = 1 + std::max({std::abs(d.left), std::abs(d.top),
                             std::abs(d.right), std::abs(d.bottom)});
  for (int w = initial;; w = std::max(1, 2 * w)) {
    ++out.rounds;
    out.band = w;
    Box local = clip(d, {r.left - w, r.top - w, r.right + w, r.bottom + w});
    Box inner = d;
    // Include a narrow global perimeter for provisional hull disks.
    if (out.rounds > 1 && (local.left == d.left || local.right == d.right ||
                           local.top == d.top || local.bottom == d.bottom))
      inner = {d.left + 1, d.top + 1, d.right - 1, d.bottom - 1};
    auto boxes = difference(d, inner);
    auto middle = clip(inner, local);
    if (valid(middle))
      boxes.push_back(middle);
    auto missing =
        valid(inner) ? difference(inner, middle) : std::vector<Box>{};
    std::vector<P> p;
    for (auto box : boxes)
      layout.enumerate(box, [&](Point z) {
        if (p.size() == limit)
          throw std::length_error("Stellar halo site limit");
        check(z.x >= box.left && z.x < box.right && z.y >= box.top &&
              z.y < box.bottom);
        p.push_back(point(z));
      });
    out.generated += p.size();
    out.peak = std::max(out.peak, p.size());
    std::sort(p.begin(), p.end(), [](P a, P b) { return a.rank < b.rank; });
    for (size_t i = 1; i < p.size(); ++i)
      check(p[i - 1].rank != p[i].rank);
    std::sort(p.begin(), p.end(),
              [](P a, P b) { return std::tie(a.x, a.y) < std::tie(b.x, b.y); });
    for (size_t i = 1; i < p.size(); ++i)
      check(p[i - 1].x != p[i].x || p[i - 1].y != p[i].y);
    std::sort(p.begin(), p.end(), [](P a, P b) {
      return std::tie(a.x, a.rank) < std::tie(b.x, b.rank);
    });
    int n = int(p.size());
    if (layout.window) {
      auto [x, y] = *layout.window;
      check(d.left == x - 6.0 && d.top == y - 6.0 && d.right == x + 38.0 &&
            d.bottom == y + 38.0);
      p.push_back(point({0, x - 734., y - 554.}));
      p.push_back(point({0, x + 766., y - 554.}));
      p.push_back(point({0, x + 16., y + 946.}));
    } else {
      double e = 4. * extent;
      p.push_back(point({0, -e, -e}));
      p.push_back(point({0, 2 * e, -e}));
      p.push_back(point({0, -e, 2 * e}));
    }
    auto f = triangulate(p, n);
    std::vector<Key>().swap(out.cells);
    out.covering = 0;
    bool complete = true, physical = false;
    for (auto face : f) {
      auto [i, j, k] = face.p;
      P a = p[i], b = p[j], c = p[k];
      if (intersects(r, a, b, c)) {
        ++out.covering;
        if (!clear(a, b, c, missing)) {
          complete = false;
          break;
        }
      }
      if (std::max({i, j, k}) < n) {
        physical = true;
        if (contains(r, a, b, c)) {
          Key key{a.rank, b.rank, c.rank};
          std::sort(key.begin(), key.end());
          out.cells.push_back(key);
        }
      }
    }
    if (complete && physical && out.covering) {
      std::sort(out.cells.begin(), out.cells.end());
      return out;
    }
    check(!missing.empty() && w < 8000000);
  }
}
}  // namespace stellar::tiles
