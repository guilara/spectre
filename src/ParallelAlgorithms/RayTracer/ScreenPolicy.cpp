// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenPolicy.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"

namespace ray_tracing::screen {
using namespace detail;
Diagnostics classify_v1(const Patch& p, double a, double b, double limit,
                        bool neighbor, bool all_dark, size_t width) {
  const double eta = .25 * std::fmax(a, b),
               score = eta / std::max(limit, 1.e-14);
  const bool eligible = p.has_ct and p.has_h and not p.mixed and
                        not neighbor and p.travel < std::numbers::pi and
                        limit > 1.e-10 and eta > 2.5e-15;
  return {
      a,
      b,
      eta,
      limit,
      score,
      neighbor,
      eligible,
      all_dark,
      {p.has_ct ? 1 : (p.dark ? 0 : -1),
       eligible and score * width < .1 ? 1 : (p.dark and all_dark ? 0 : -1)}};
}
namespace {
Diagnostics probe(const ScreenMesh& mesh, const std::vector<Patch>& patches,
                  size_t i) {
  const auto& p = patches[i];
  const auto& face = mesh.faces()[i];
  bool neighbor = false, dark = p.dark;
  for (auto j : face.neighbors) {
    if (j != absent) {
      neighbor |= p.has_ct and (not patches[j].has_ct or not patches[j].has_h);
      dark &= patches[j].dark;
    }
  }
  const auto& g = mesh.geometry();
  double a = 0, b = 0, limit = std::numeric_limits<double>::infinity();
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  constexpr double third = 1. / 3, major = .4 + .2;
  constexpr std::array<Vector, 10> weights{{{1, 0, 0},
                                            {0, 1, 0},
                                            {0, 0, 1},
                                            {.5, .5, 0},
                                            {0, .5, .5},
                                            {.5, 0, .5},
                                            {third, third, third},
                                            {major, .2, .2},
                                            {.2, major, .2},
                                            {.2, .2, major}}};
  for (size_t k = 0; k < weights.size(); ++k) {
    Vector q{};
    for (size_t j = 0; j < 3; ++j) {
      q = add(q, scale(mesh.sites()[face.rows[j]].q, weights[k][j]));
    }
    const auto v = unit(q);
    if (k < 7) {
      const auto columns = g.pixel_columns(v);
      limit = std::min(
          limit, std::sqrt(std::abs(dot(v, cross(columns[0], columns[1])))));
    }
    if (k < 3) {
      continue;
    }
    if (not p.has_ct or not p.has_h) {
      a = nan;
      b = nan;
      continue;
    }
    Differential h{}, ct{};
    const auto pos = g.panorama ? chart_point(face.chart, v) : g.pixel(v);
    const auto x = evaluate(g, face, p, pos, v, false, &h),
               y = evaluate(g, face, p, pos, v, true, &ct);
    if (not x.valid or not y.valid) {
      a = nan;
      b = nan;
      continue;
    }
    a = std::max(a, angle(x.direction, y.direction));
    const double den = 1 + dot(x.direction, y.direction);
    if (den <= 1.e-10 or not h.available or not ct.available) {
      b = nan;
      continue;
    }
    double error = 0;
    for (size_t j = 0; j < 2; ++j) {
      const auto u = ct.angular[j];
      const auto transported = add(
          u, scale(add(x.direction, y.direction), -dot(x.direction, u) / den));
      const auto diff = add(h.angular[j], scale(transported, -1));
      error += dot(diff, diff);
    }
    b = std::max(b, std::sqrt(error) * std::sqrt(face.solid_angle));
  }
  return classify_v1(p, a, b, limit, neighbor, dark, g.width);
}
}  // namespace
std::vector<Diagnostics> screen_v1(const ScreenMesh& mesh,
                                   const std::vector<Patch>& patches,
                                   int threads) {
  require(patches.size() == mesh.faces().size() and threads > 0);
  std::vector<Diagnostics> out(patches.size());
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
  for (size_t i = 0; i < out.size(); ++i) {
    out[i] = probe(mesh, patches, i);
  }
  return out;
}
Reconstruction::Reconstruction(ScreenMesh mesh, const Nodes& nodes, int threads)
    : mesh_(std::move(mesh)),
      patches_(fit(mesh_, nodes, threads)),
      diagnostics_(screen_v1(mesh_, patches_, threads)) {
  for (const auto& d : diagnostics_) {
    classes_.push_back(d.decision);
  }
}
std::vector<Location> Reconstruction::locate(const std::vector<Point>& pixels,
                                             int threads) const {
  return mesh_.locate_batch(pixels, classes_, threads);
}
Prediction Reconstruction::predict(const Location& l, Differential* derivative,
                                   bool hermite) const {
  if (derivative != nullptr) {
    *derivative = {};
  }
  if (l.face == absent) {
    return {Decision::Outside, {}};
  }
  const auto c = classes_.at(l.face);
  if (l.conflict) {
    return {Decision::Conflict, {}};
  }
  if (c.native < 0) {
    return {Decision::Missing, {}};
  }
  if (c.mask != 1) {
    return {c.mask == 0 ? Decision::Capture : Decision::Withheld, {}};
  }
  const auto v =
      evaluate(mesh_.geometry(), mesh_.faces()[l.face], patches_[l.face],
               l.local, l.ray, not hermite, derivative);
  return {v.valid ? Decision::Sky : Decision::Missing, v};
}
Queue fallback(const std::string& scene, const std::vector<uint64_t>& keys,
               const std::vector<Point>& pixels,
               const std::vector<Decision>& decisions) {
  require(not scene.empty() and keys.size() == pixels.size() and
          keys.size() == decisions.size());
  Queue out{scene, {}, std::vector<size_t>(keys.size(), absent)};
  std::unordered_map<uint64_t, size_t> first;
  // Canonical streams have strictly increasing keys. Only halos or arbitrary
  // order need a duplicate index.
  const bool unique_order =
      std::adjacent_find(keys.begin(), keys.end(), [](uint64_t a, uint64_t b) {
        return a >= b;
      }) == keys.end();
  if (not unique_order) {
    first.reserve(keys.size());
  }
  for (size_t i = 0; i < keys.size(); ++i) {
    const auto p = pixels[i];
    const auto d = decisions[i];
    require(std::isfinite(p[0]) and std::isfinite(p[1]));
    if (not unique_order) {
      const auto [it, fresh] = first.emplace(keys[i], i);
      if (not fresh) {
        const auto j = it->second;
        if (not(p == pixels[j] and d == decisions[j])) {
          throw std::invalid_argument(
              "Invalid screen geometry, identity or input: inconsistent "
              "coordinates or decisions for key " +
              std::to_string(keys[i]));
        }
        out.scatter[i] = out.scatter[j];
        continue;
      }
    }
    if (d == Decision::Withheld or d == Decision::Missing or
        d == Decision::Conflict) {
      out.scatter[i] = out.requests.size();
      out.requests.push_back({keys[i], p, d});
    }
  }
  return out;
}
}  // namespace ray_tracing::screen
