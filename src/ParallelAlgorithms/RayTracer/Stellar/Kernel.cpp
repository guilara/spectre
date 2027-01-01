// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Kernel.hpp"
#include "OrderedRuns.hpp"
#include "TileKernel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace stellar {
namespace {
using Triple = std::array<size_t, 3>;
void require(bool ok) {
  if (!ok)
    throw std::invalid_argument("Invalid stellar kernel input");
}
double dot(const Vector& a, const Vector& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
Vector cross(const Vector& a, const Vector& b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}
// Expand about the first vertex to reduce cancellation in small sky caps.
double determinant(const Vector& a, Vector b, Vector c) {
  for (size_t i = 0; i < 3; ++i) {
    b[i] -= a[i];
    c[i] -= a[i];
  }
  return dot(a, cross(b, c));
}
double norm(const Vector& a) { return std::sqrt(dot(a, a)); }
Vector unit(Vector v) {
  const double n = norm(v);
  require(n > 0 and std::isfinite(n));
  for (auto& x : v)
    x /= n;
  return v;
}
double distance(Vector a, const Vector& b) {
  for (size_t i = 0; i < 3; ++i)
    a[i] -= b[i];
  return norm(a);
}
void add(Vector& a, const Vector& b, double weight) {
  for (size_t i = 0; i < 3; ++i) {
    a[i] += b[i] * weight;
    if (!std::isfinite(a[i]))
      throw std::overflow_error("Stellar flux overflow");
  }
}
bool contains(Box b, int x, int y) {
  return x >= b.left and x < b.right and y >= b.top and y < b.bottom;
}
size_t index(Box b, int x, int y) {
  return static_cast<size_t>(y - b.top) * (b.right - b.left) + (x - b.left);
}
void stamp(const Settings& s, const Image& image, Result& out, Box crop) {
  const double den = s.fwhm / std::sqrt(4 * std::log(2.0));
  const auto integral = [den](int p, double x) {
    return 0.5 * (std::erf((p + 1 - x) / den) - std::erf((p - x) / den));
  };
  const int x = static_cast<int>(std::floor(image.x)),
            y = static_cast<int>(std::floor(image.y));
  double total = 0;
  for (int j = y - s.radius; j <= y + s.radius; ++j) {
    for (int i = x - s.radius; i <= x + s.radius; ++i) {
      const double w = integral(i, image.x) * integral(j, image.y);
      total += w;
      if (contains(s.tile, i, j)) {
        add(out.pixels[index(s.tile, i, j)], image.flux, w);
        if (s.split_exterior) {
          auto& split = contains(crop, x, y) ? out.interior : out.exterior;
          add(split[index(s.tile, i, j)], image.flux, w);
        }
        add(out.retained, image.flux, w);
      } else if (contains({0, 0, s.width, s.height}, i, j)) {
        add(out.adjacent, image.flux, w);
      } else
        add(out.clipped, image.flux, w);
    }
  }
  add(out.tail, image.flux, std::max(0., 1 - total));
}
using tiles::Triangle;
auto edge(const Triple& t, size_t i) {
  const size_t a = t[(i + 1) % 3], b = t[(i + 2) % 3];
  return std::make_pair(std::min(a, b), std::max(a, b));
}
Triangle prepare(Cell cell, const std::vector<Site>& sites, double limit) {
  Triangle t{cell};
  const auto& a = sites[cell.sites[0]];
  const auto& b = sites[cell.sites[1]];
  const auto& c = sites[cell.sites[2]];
  t.area = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
  if (std::abs(t.area) < 1.e-10)
    t.reason |= geometry;
  for (size_t i = 0; i < 3; ++i) {
    const auto& p = sites[cell.sites[i]];
    const auto& q = sites[cell.sites[(i + 1) % 3]];
    if (std::hypot(p.x - q.x, p.y - q.y) > 1.6)
      t.reason |= geometry;
    const auto& r = p.correction ? *p.correction : p.prediction;
    if (r.state != State::valid)
      t.reason |= r.state == State::captured ? capture : missing;
    else
      t.v[i] = unit(r.direction);
  }
  if (t.reason != 0)
    return t;
  for (size_t i = 0; i < 3; ++i) {
    if (distance(t.v[i], t.v[(i + 1) % 3]) > limit)
      t.reason |= wide;
  }
  t.det = determinant(t.v[0], t.v[1], t.v[2]);
  double longest = 0;
  for (size_t i = 0; i < 3; ++i)
    longest = std::max(longest, distance(t.v[i], t.v[(i + 1) % 3]));
  if (std::abs(t.det) < std::max(1.e-16, 1.e-8 * longest * longest))
    t.reason |= singular;
  return t;
}
}  // namespace
double beam_weight(double dx, double dy) {
  constexpr double variance = .6 * .6;
  static const double scale =
      1 / (2 * std::acos(-1.) * variance * (-std::expm1(-2 / variance)));
  const double r2 = dx * dx + dy * dy;
  return r2 <= 4 ? scale * std::exp(-.5 * r2 / variance) : 0.;
}
Transfer inverse(const Settings& s, int x, int y, const Primary& beam,
                 const Vector& direction) {
  auto fail = [](Failure reason) {
    Transfer r{};
    r.failure = reason;
    return r;
  };
  if (beam.sky.state != State::valid)
    return fail(beam.sky.state == State::captured ? Failure::captured
                                                  : Failure::absent);
  const auto& n = beam.sky.direction;
  const auto& a = beam.axes;
  const auto& c = beam.columns;
  const Vector ray{x + .5 - s.width * .5, s.focal, s.height * .5 - y - .5};
  const double length = norm(ray);
  if (!(distance(unit(ray), beam.launch) < 1.e-8 &&
        distance(cross(a[0], a[1]), beam.launch) < 1.e-8 &&
        std::abs(norm(a[0]) - 1) < 1.e-8 && std::abs(norm(a[1]) - 1) < 1.e-8 &&
        std::abs(dot(a[0], a[1])) < 1.e-8 && std::abs(norm(n) - 1) < 1.e-8 &&
        std::abs(dot(c[0], n)) < 1.e-8 && std::abs(dot(c[1], n)) < 1.e-8))
    return fail(Failure::frame);
  // Project d(unit(ray)) onto the launch axes. The radial term vanishes.
  Vector u{}, v{};
  for (size_t k = 0; k < 3; ++k) {
    u[k] = (a[0][0] * c[0][k] + a[1][0] * c[1][k]) / length;
    v[k] = -(a[0][2] * c[0][k] + a[1][2] * c[1][k]) / length;
  }
  // Scalar triple products implement oriented 2D determinants without
  // choosing longitude or a preferred tangent at a pole.
  const double det = dot(n, cross(u, v)),
               area = s.focal / (length * length * length);
  if (!(std::isfinite(det) && std::abs(det) > 1.e-10 * area &&
        std::abs(det) > 1.e-6 * (dot(u, u) + dot(v, v))))
    return fail(Failure::condition);
  const double z = dot(n, direction);
  if (!(z > 0))
    return fail(Failure::chart);
  Vector delta{};
  for (size_t k = 0; k < 3; ++k)
    delta[k] = direction[k] / z - n[k];
  Transfer r{dot(n, cross(delta, v)) / det, dot(n, cross(u, delta)) / det,
             area / std::abs(det), det > 0 ? 1 : -1};
  if (!std::isfinite(r.dx) || !std::isfinite(r.dy))
    return fail(Failure::chart);
  return r;
}
namespace {
void unresolved(Result& out, size_t k, Failure f) {
  ++out.beam_counts[static_cast<size_t>(f)];
  out.incomplete = true;
  out.mask[k] |= f == Failure::captured    ? capture
                 : f == Failure::absent    ? missing
                 : f == Failure::condition ? singular
                                           : numerical;
}
constexpr auto by_pair = [](const Deposit& a, const Deposit& b) {
  return std::tie(a.pixel, a.source, a.cell) <
         std::tie(b.pixel, b.source, b.cell);
};
using Pending = detail::OrderedRuns<Deposit, decltype(by_pair)>;
template <class Sites>
void receive(const Settings& s, const Discovery& d, const Triangle& t,
             const Sites& sites, Result& out, Pending& pending, Box crop) {
  constexpr double tolerance = .25;
  int i = int(std::floor(d.x)), j = int(std::floor(d.y));
  for (int y = std::max(j - 3, s.tile.top);
       y <= std::min(j + 3, s.tile.bottom - 1); ++y)
    for (int x = std::max(i - 3, s.tile.left);
         x <= std::min(i + 3, s.tile.right - 1); ++x) {
      const double sx = d.x - (x + .5), sy = d.y - (y + .5);
      if (std::hypot(sx, sy) > 2 + tolerance + 1.e-10)
        continue;
      const Id pixel = Id(y) * s.width + x;
      const auto primary = s.hybrid->primary(pixel);
      const auto r = inverse(s, x, y, primary, d.star.direction);
      const double residual = std::hypot(r.dx - sx, r.dy - sy);
      auto failure = r.failure;
      if (failure == Failure::none) {
        if (r.parity != d.parity)
          failure = Failure::parity;
        else if (residual > tolerance)
          failure = Failure::residual;
        else
          for (auto id : t.cell.sites) {
            const auto& site = sites[id];
            if (!site.correction)
              continue;
            auto w = inverse(s, x, y, primary, site.correction->direction);
            if (w.failure != Failure::none ||
                std::hypot(w.dx - (site.x - (x + .5)),
                           w.dy - (site.y - (y + .5))) > tolerance)
              failure = Failure::witness;
          }
      }
      if (failure != Failure::none) {
        unresolved(out, index(s.tile, x, y), failure);
        continue;
      }
      double weight = beam_weight(r.dx, r.dy);
      if (weight == 0)
        continue;
      pending.push({pixel, d.star.id, d.cell, r, weight, residual, d.star.xyz,
                    contains(crop, i, j)});
    }
}
void deposit(const Settings& s, Result& out, Pending& pending) {
  // A group may span every run. Only its first value and ambiguity matter.
  std::optional<Deposit> first;
  bool conflict = false;
  auto commit = [&] {
    const auto& p = *first;
    size_t k = index(s.tile, int(p.pixel % s.width), int(p.pixel / s.width));
    if (conflict)
      unresolved(out, k, Failure::conflict);
    else {
      ++out.beam_counts[0];
      double scale = p.transfer.mu * p.weight;
      add(out.pixels[k], p.xyz, scale);
      add(out.retained, p.xyz, scale);
      if (s.split_exterior)
        add((p.interior ? out.interior : out.exterior)[k], p.xyz, scale);
      if (s.hybrid->observe)
        s.hybrid->observe(p);
    }
  };
  pending.finish([&](const Deposit& p) {
    if (first && first->pixel == p.pixel && first->source == p.source) {
      conflict = true;
    } else {
      if (first)
        commit();
      first = p;
      conflict = false;
    }
    return true;
  });
  if (first)
    commit();
  out.pending_pairs = pending.size();
  out.pair_peak = pending.peak();
  out.pair_passes = pending.passes();
}
}  // namespace
namespace {
template <class Wins, class Emit, class Reject>
void find_light(const Settings& s, const Triangle& t,
                const std::vector<Site>& sites, const Query& query, Wins wins,
                Emit emit, Reject reject) {
  const auto& ids = t.cell.sites;
  Vector center{};
  for (const auto& v : t.v)
    add(center, v, 1);
  center = unit(center);
  // Positive combinations remain in a cap smaller than a hemisphere.
  double radius = 0;
  for (const auto& v : t.v)
    radius = std::max(radius, distance(center, v));
  radius += 1.e-12;
  std::optional<Id> last;
  size_t seen = 0;
  bool unstable = false;
  const bool complete = query(center, radius, [&](const Source& star) {
    if (seen++ >= s.max_candidates)
      throw std::length_error("Stellar candidate limit");
    require(!last or star.id > *last);
    last = star.id;
    for (double f : star.xyz)
      require(f >= 0 and std::isfinite(f));
    const auto n = unit(star.direction);
    if (distance(center, n) > radius)
      return;
    Vector w{};
    for (size_t i = 0; i < 3; ++i)
      w[i] = determinant(n, t.v[(i + 1) % 3], t.v[(i + 2) % 3]) / t.det;
    const double sum = w[0] + w[1] + w[2];
    if (sum <= 0)
      return;
    size_t near = 0;
    for (auto& a : w) {
      a /= sum;
      if (a < -1.e-10)
        return;
      if (a <= 1.e-10)
        ++near;
    }
    const auto low =
        static_cast<size_t>(std::min_element(w.begin(), w.end()) - w.begin());
    const auto high =
        static_cast<size_t>(std::max_element(w.begin(), w.end()) - w.begin());
    if ((near == 1 and !wins(low)) or (near == 2 and !wins(high + 3)))
      return;
    Vector v{};
    double x = 0, y = 0;
    for (size_t i = 0; i < 3; ++i) {
      add(v, t.v[i], w[i]);
      x += sites[ids[i]].x * w[i];
      y += sites[ids[i]].y * w[i];
    }
    if (distance(unit(v), n) > 1.e-9) {
      unstable = true;
      return;
    }
    if (x < -1.e9 or x > 1.e9 or y < -1.e9 or y > 1.e9) {
      unstable = true;
      return;
    }
    const Discovery discovery{
        {star.id, n, star.xyz}, t.cell.id, x, y, t.area * t.det > 0 ? 1 : -1};
    if (s.discover)
      s.discover(discovery);

    if (s.hybrid) {
      emit(discovery, Image{});
      return;
    }
    const double length =
        std::hypot(s.focal, x - s.width * 0.5, y - s.height * 0.5);
    // Source solid angle per pixel is |det V / det D| / |Vw|^3.
    const double mu = s.focal / std::pow(length, 3) * std::abs(t.area / t.det) *
                      std::pow(norm(v), 3);
    require(mu > 0 and std::isfinite(mu));
    Image image{star.id, t.cell.id, x, y, mu, t.area * t.det > 0 ? 1 : -1, {}};
    add(image.flux, star.xyz, mu);
    emit(discovery, image);
  });
  if (!complete)
    reject(query_failure);
  if (unstable)
    reject(numerical);
}
}  // namespace
Result render(const Settings& s, const std::vector<Site>& sites,
              const std::vector<Cell>& cells, const Query& query,
              const std::function<void(const Image&)>& observe) {
  const Box b = s.tile;
  require(s.width <= 100000000 and s.height <= 100000000 and b.left >= 0 and
          b.top >= 0 and b.right <= s.width and b.bottom <= s.height and
          b.right > b.left and b.bottom > b.top);
  require(s.focal > 1.e-8 and s.focal < 1.e12 and s.fwhm >= 1.e-6 and
          s.fwhm <= 1000 and s.radius >= 0 and s.radius <= 64 and
          s.edge_radians > 0 and s.edge_radians <= 1);
  require(sites.size() <= s.max_sites and cells.size() <= s.max_cells and
          static_cast<size_t>(b.right - b.left) <=
              s.max_pixels / (b.bottom - b.top));
  Result out;
  const auto batch = s.hybrid ? s.hybrid->batch : 0;
  std::vector<Deposit> buffer;
  if (s.hybrid) {
    require(s.radius >= 3 && bool(s.hybrid->primary));
    require(batch > 0 && batch <= pair_limit);
    buffer.reserve(batch);
    require(buffer.capacity() <= pair_limit);
    out.hybrid = true;
  }
  Pending pending(buffer, batch, pair_scratch_bytes / sizeof(Deposit), by_pair);
  const size_t count =
      static_cast<size_t>(b.right - b.left) * (b.bottom - b.top);
  out.pixels.resize(count);
  if (s.split_exterior) {
    out.interior.resize(count);
    out.exterior.resize(count);
  }
  out.mask.resize(count);
  std::set<Id> keys;
  for (const auto& p : sites)
    require(keys.insert(p.id).second and std::abs(p.x) < 1.e9 and
            std::abs(p.y) < 1.e9);
  std::set<Triple> unique;
  std::vector<Triangle> mesh;
  mesh.reserve(cells.size());
  for (const auto& cell : cells) {
    auto sorted = cell.sites;
    std::sort(sorted.begin(), sorted.end());
    require(sorted[2] < sites.size() and sorted[0] != sorted[1] and
            sorted[1] != sorted[2] and unique.insert(sorted).second);
    mesh.push_back(prepare(cell, sites, 2 * std::sin(s.edge_radians / 2)));
  }
  std::sort(mesh.begin(), mesh.end(),
            [](const auto& a, const auto& z) { return a.cell.id < z.cell.id; });
  std::map<std::pair<size_t, size_t>, Id> edges;
  std::map<size_t, Id> vertices;
  std::optional<Id> previous;
  for (const auto& t : mesh) {
    require(previous != t.cell.id);
    previous = t.cell.id;
    if (t.reason != 0)
      continue;
    for (size_t i = 0; i < 3; ++i) {
      edges.emplace(edge(t.cell.sites, i), t.cell.id);
      vertices.emplace(t.cell.sites[i], t.cell.id);
    }
  }
  const int r = s.radius;
  for (int y = b.top; y < b.bottom; ++y)
    for (int x = b.left; x < b.right; ++x) {
      if (mesh.empty() or !contains(s.coverage, x - r, y - r) or
          !contains(s.coverage, x + r, y + r)) {
        out.mask[index(b, x, y)] |= halo;
        out.incomplete = true;
        ++out.rejected[5];
      }
    }
  for (const auto& t : mesh) {
    const auto& ids = t.cell.sites;
    auto reject = [&](unsigned reason) {
      out.incomplete = true;
      for (size_t i = 0; i < 8; ++i)
        if (reason & (1u << i))
          ++out.rejected[i];
      // Bound the cell before clipping. A tile edge is not a footprint.
      int l = std::numeric_limits<int>::max(), u = l;
      int h = std::numeric_limits<int>::lowest(), d = h;
      for (auto k : ids) {
        const int x = static_cast<int>(std::floor(sites[k].x)),
                  y = static_cast<int>(std::floor(sites[k].y));
        l = std::min(l, x);
        h = std::max(h, x);
        u = std::min(u, y);
        d = std::max(d, y);
      }
      // Coordinates have magnitude below 1e9 and r is at most 64.
      l = std::max(l - r, b.left);
      h = std::min(h + r, b.right - 1);
      u = std::max(u - r, b.top);
      d = std::min(d + r, b.bottom - 1);
      if (l > h or u > d)
        return;
      for (int y = u; y <= d; ++y)
        for (int x = l; x <= h; ++x)
          out.mask[index(b, x, y)] |= reason;
    };
    if (t.reason != 0) {
      reject(t.reason);
      continue;
    }
    find_light(
        s, t, sites, query,
        [&](size_t k) {
          return k < 3 ? edges.at(edge(ids, k)) == t.cell.id
                       : vertices.at(ids[k - 3]) == t.cell.id;
        },
        [&](const Discovery& discovery, const Image& image) {
          ++out.images;
          if (s.hybrid)
            receive(s, discovery, t, sites, out, pending, b);
          else {
            stamp(s, image, out, b);
            if (observe)
              observe(image);
          }
        },
        reject);
  }
  if (s.hybrid)
    deposit(s, out, pending);
  return out;
}

namespace tiles {
Triangle assess(const Settings& s, Cell c, const std::vector<Site>& sites) {
  for (auto i : c.sites)
    require(i < sites.size());
  return prepare(c, sites, 2 * std::sin(s.edge_radians / 2));
}
void search(const Settings& s, const Triangle& t,
            const std::vector<Site>& sites,
            const std::function<bool(size_t)>& winners, const Query& query,
            const Send& send) {
  auto reject = [&](unsigned reason) {
    int l = 1000000000, h = -l, u = l, d = h;
    for (auto i : t.cell.sites) {
      const Site& p = sites.at(i);
      int x = int(std::floor(p.x)), y = int(std::floor(p.y));
      l = std::min(l, x);
      h = std::max(h, x);
      u = std::min(u, y);
      d = std::max(d, y);
    }
    int r = s.radius;
    Packet packet{{l - r, u - r, h + r + 1, d + r + 1}, reason};
    packet.light.cell = t.cell.id;
    send(packet);
  };
  if (t.reason)
    return reject(t.reason);
  find_light(
      s, t, sites, query, [&](size_t k) { return winners(k); },
      [&](const Discovery& light, const Image& image) {
        int x = int(std::floor(light.x)), y = int(std::floor(light.y)),
            r = s.hybrid ? 3 : s.radius;
        Packet packet{{x - r, y - r, x + r + 1, y + r + 1}, 0, light, image};
        if (s.hybrid)
          for (size_t j = 0; j < 3; ++j)
            packet.witnesses[j] = sites[t.cell.sites[j]];
        send(packet);
      },
      reject);
}
Result reduce(const Settings& s, Box crop, std::vector<Packet>& incoming,
              bool empty) {
  const Box b = s.tile;
  require(s.width <= 100000000 and s.height <= 100000000 and b.left >= 0 and
          b.top >= 0 and b.right <= s.width and b.bottom <= s.height and
          b.right > b.left and b.bottom > b.top);
  require(s.focal > 1.e-8 and s.focal < 1.e12 and s.fwhm >= 1.e-6 and
          s.fwhm <= 1000 and s.radius >= 0 and s.radius <= 64 and
          s.edge_radians > 0 and s.edge_radians <= 1);
  require(static_cast<size_t>(b.right - b.left) <=
          s.max_pixels / (b.bottom - b.top));
  Result out;
  const auto batch = s.hybrid ? s.hybrid->batch : 0;
  std::vector<Deposit> buffer;
  if (s.hybrid) {
    require(s.radius >= 3 && bool(s.hybrid->primary));
    require(batch > 0 && batch <= pair_limit);
    buffer.reserve(batch);
    require(buffer.capacity() <= pair_limit);
    out.hybrid = true;
  }
  Pending pending(buffer, batch, pair_scratch_bytes / sizeof(Deposit), by_pair);
  const size_t count =
      static_cast<size_t>(b.right - b.left) * (b.bottom - b.top);
  out.pixels.resize(count);
  if (s.split_exterior) {
    out.interior.resize(count);
    out.exterior.resize(count);
  }
  out.mask.resize(count);
  const int r = s.radius;
  for (int y = b.top; y < b.bottom; ++y)
    for (int x = b.left; x < b.right; ++x) {
      if (empty or !contains(s.coverage, x - r, y - r) or
          !contains(s.coverage, x + r, y + r)) {
        out.mask[index(b, x, y)] |= halo;
        out.incomplete = true;
        ++out.rejected[5];
      }
    }

  std::sort(incoming.begin(), incoming.end(),
            [](const Packet& a, const Packet& z) {
              return std::tie(a.light.cell, a.light.star.id, a.reason) <
                     std::tie(z.light.cell, z.light.star.id, z.reason);
            });
  for (const auto& packet : incoming) {
    if (packet.reason) {
      auto q = packet.bounds;
      for (int y = std::max(q.top, b.top); y < std::min(q.bottom, b.bottom);
           ++y)
        for (int x = std::max(q.left, b.left); x < std::min(q.right, b.right);
             ++x)
          out.mask[index(b, x, y)] |= packet.reason;
      out.incomplete = true;
    } else if (s.hybrid) {
      Triangle t{{packet.light.cell, {0, 1, 2}}};
      receive(s, packet.light, t, packet.witnesses, out, pending, crop);
    } else
      stamp(s, packet.image, out, crop);
  }
  if (s.hybrid)
    deposit(s, out, pending);
  return out;
}
}  // namespace tiles
}  // namespace stellar
