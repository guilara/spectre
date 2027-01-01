// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Window.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>

namespace stellar {
namespace {
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Invalid Camera A stellar window or join");
}
using Triple = std::array<size_t, 3>;
struct Disk {
  Triple indices;
  long double x, y, radius_squared;
};
Disk circle(const std::vector<Site>& p, Triple t) {
  const auto& a = p[t[0]];
  const long double x = p[t[1]].x - a.x, y = p[t[1]].y - a.y,
                    u = p[t[2]].x - a.x, v = p[t[2]].y - a.y;
  const auto d = 2 * (x * v - y * u);
  check(std::abs(d) > 1.e-18L);
  const auto r = x * x + y * y, s = u * u + v * v;
  const auto h = (r * v - s * y) / d, k = (s * x - r * u) / d;
  return {t, a.x + h, a.y + k, h * h + k * k};
}
using Edge = std::pair<size_t, size_t>;
void edges(std::map<Edge, size_t>& counts, Triple t) {
  for (size_t k = 0; k < 3; ++k)
    check(++counts[std::minmax(t[k], t[(k + 1) % 3])] <= 2);
}
// Sweep in increasing x. A closed circumdisk permanently to the left
// cannot contain any future point. Keep invalid vertices in the topology.
std::vector<Cell> triangulate(std::vector<Site>& points) {
  const size_t n = points.size();
  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](auto a, auto b) {
    return std::tie(points[a].x, a) < std::tie(points[b].x, b);
  });
  points.push_back({0, 3000, 1500, {}});
  points.push_back({0, 4500, 1500, {}});
  points.push_back({0, 3750, 3000, {}});
  std::vector<Disk> active{circle(points, {n, n + 1, n + 2})};
  std::vector<Triple> finished;
  const auto finish = [&](Disk disk) {
    auto t = disk.indices;
    std::sort(t.begin(), t.end());
    if (t.back() >= n)
      return;
    // Points outside the 44-square cannot change incident cells here.
    const auto [a, b, c] = t;
    const auto& p = points;
    if (std::max({p[a].x, p[b].x, p[c].x}) >= stamps.left &&
        std::min({p[a].x, p[b].x, p[c].x}) <= stamps.right &&
        std::max({p[a].y, p[b].y, p[c].y}) >= stamps.top &&
        std::min({p[a].y, p[b].y, p[c].y}) <= stamps.bottom) {
      const auto r = std::sqrt(disk.radius_squared) + 1.e-8L;
      check(disk.x - r > stamps.left - 2 && disk.x + r < stamps.right + 2 &&
            disk.y - r > stamps.top - 2 && disk.y + r < stamps.bottom + 2);
    }
    finished.push_back(t);
  };
  for (auto i : order) {
    std::map<Edge, size_t> cavity;
    size_t keep = 0;
    for (auto disk : active) {
      const long double x = points[i].x - disk.x, y = points[i].y - disk.y;
      const auto margin = 1.e-14L * (1 + disk.radius_squared);
      if (x > 0 && x * x > disk.radius_squared + margin)
        finish(disk);
      else if (x * x + y * y <= disk.radius_squared)
        edges(cavity, disk.indices);
      else
        active[keep++] = disk;
    }
    check(!cavity.empty());
    active.resize(keep);
    for (const auto& [edge, count] : cavity)
      if (count == 1)
        active.push_back(circle(points, {edge.first, edge.second, i}));
    check(active.size() + finished.size() <= 2 * n + 1);
  }
  for (auto disk : active)
    finish(disk);
  points.resize(n);
  std::sort(finished.begin(), finished.end());
  std::vector<Cell> result;
  std::map<Edge, size_t> counts;
  std::vector<bool> seen(n);
  for (const auto& t : finished) {
    for (auto k : t)
      seen[k] = true;
    edges(counts, t);
    result.push_back({result.size(), t});
  }
  check(std::all_of(seen.begin(), seen.end(), [](bool v) { return v; }) &&
        n + finished.size() == counts.size() + 1);
  for (const auto& [edge, count] : counts)
    if (count == 1) {
      const auto& a = points[edge.first];
      const auto& b = points[edge.second];
      check(std::max(a.x, b.x) < stamps.left ||
            std::min(a.x, b.x) > stamps.right ||
            std::max(a.y, b.y) < stamps.top ||
            std::min(a.y, b.y) > stamps.bottom);
    }
  return result;
}
}  // namespace
Geometry make_window(const std::function<std::array<double, 2>(Id)>& position) {
  Geometry window;
  window.sites.reserve(window_sites + 3);
  for (int y = stamps.top - 2; y < stamps.bottom + 2; ++y)
    for (int x = stamps.left - 2; x < stamps.right + 2; ++x)
      for (int slot = 0; slot < 8; ++slot) {
        const Id q = 8 * (3840 * y + x) + slot;
        const auto [u, v] = position(q);
        check(u >= x && u < x + 1 && v >= y && v < y + 1);
        window.sites.push_back({q, u, v, {}});
        const double dx = u - .5 -
                          std::clamp(std::round(u - .5), double(crop.left),
                                     double(crop.right - 1));
        const double dy = v - .5 -
                          std::clamp(std::round(v - .5), double(crop.top),
                                     double(crop.bottom - 1));
        if (dx * dx + dy * dy <= 4)
          window.eligible.push_back(q);
      }
  check(window.eligible.size() == 9753);
  window.cells = triangulate(window.sites);
  return window;
}
void install_answers(Geometry& w, std::span<const Reply> predictions,
                     std::span<const Id> selected,
                     std::span<const Reply> direct) {
  check(w.sites.size() == window_sites &&
        predictions.size() == w.sites.size() && selected.size() == 975 &&
        selected.size() == direct.size());
  for (size_t i = 0; i < selected.size(); ++i) {
    check(
        (!i || selected[i] > selected[i - 1]) && selected[i] == direct[i].key &&
        std::binary_search(w.eligible.begin(), w.eligible.end(), selected[i]));
  }
  for (size_t i = 0; i < predictions.size(); ++i)
    check(predictions[i].key == w.sites[i].id);
  size_t j = 0;
  for (size_t i = 0; i < w.sites.size(); ++i) {
    auto& site = w.sites[i];
    site.prediction = predictions[i].answer;
    site.correction.reset();
    if (j < selected.size() && selected[j] == site.id)
      site.correction = direct[j++].answer;
  }
  check(j == direct.size());
}
}  // namespace stellar
