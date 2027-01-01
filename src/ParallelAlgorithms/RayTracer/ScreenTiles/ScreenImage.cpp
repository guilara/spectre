// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Rendering.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/SyntheticIdentity.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace screen_tiles::image {
namespace {
void require(bool valid) {
  if (!valid) {
    throw std::invalid_argument("Invalid screen image");
  }
}
void text(const std::string& value) {
  require(!value.empty() && value.size() < 256 &&
          std::all_of(value.begin(), value.end(),
                      [](char c) { return c >= 32 && c <= 126; }));
}
}  // namespace
Id flat_minor_version(const Image& a) {
  if (a.legacy.empty())
    return 0;
  std::set<std::string> labels;
  for (const auto& c : a.channels)
    require(labels.insert(c.name).second);
  require(!labels.empty());
  // Image 1.0 has exactly the original eight labels in historical order.
  // Image 1.1 permits component permutation, including within RGB triplets.
  bool original = a.channels.size() == 8;
  size_t pos = 0;
  for (const auto& bg : backgrounds) {
    if (!labels.contains(bg.labels[0])) {
      if (historical.contains(bg.sky))
        original = false;
      continue;
    }
    for (size_t i = 0; i < bg.width(); ++i) {
      require(labels.erase(bg.labels[i]) == 1);
      original = original && a.channels[pos].name == bg.labels[i];
      ++pos;
    }
  }
  require(labels.empty());
  return original ? 0 : 1;
}
void validate(const Plan& p) {
  const auto& a = p.image;
  for (const auto* v :
       {&a.run, &a.camera, &a.sequence, &a.exposure, &a.pass, &a.config,
        &a.observer, &a.projection, &a.model, &a.selection, &a.length_unit}) {
    text(*v);
  }
  require(std::isfinite(a.epoch));
  if (a.proper_time) {
    require(std::isfinite(*a.proper_time));
    text(a.clock_origin);
  } else {
    require(a.clock_origin.empty());
  }
  if (a.stellar) {
    const auto& m = *a.stellar;
    require(
        stellar::supported(m.manifest, m.payload) &&
        ((m.tree_format.empty() && m.catalog_storage.empty()) ||
         (((m.tree_format == "InMemoryKDTree" && m.descriptor.empty()) ||
           (m.tree_format == "PersistentKDTree" && m.descriptor.size() == 64 &&
            m.descriptor.find_first_not_of("0123456789abcdef") ==
                std::string::npos)) &&
          m.catalog_storage == "Resident")) &&
        m.orientation == "SyntheticInertialCameraA" &&
        (((m.reconstruction == "ProjectedTriangles045" ||
           m.reconstruction == "Triangulated045") &&
          m.psf == "FloorGaussian1.5Radius4") ||
         ((m.reconstruction == "HybridBeam045" ||
           m.reconstruction == "EllipticalBeam") &&
          m.psf == "ClosedGaussianSigma0.6Radius2UnitPhaseMean")) &&
        (m.storage == "Regenerate" || m.storage == "Retain") && m.x == 3734 &&
        m.y == 2054 && m.native_width == 3840 && m.native_height == 2160 &&
        a.width == 32 && a.height == 32 && p.side == 32 && p.nodes == 1 &&
        a.legacy.empty() && a.channels.size() == 3 && m.spill <= m.images &&
        a.model == "Synthetic-v2.1-g1");
    for (size_t i = 0; i < 3; ++i) {
      const auto& c = a.channels[i];
      require(c.name == std::string(1, "XYZ"[i]) && c.unit == "relative-Y" &&
              c.space == "CIE-XYZ" && c.role == "integrated");
    }
  }
  const bool legacy = !a.legacy.empty();
  if (legacy) {
    text(a.legacy);
  }
  require(legacy || a.channels.size() == 1 || a.channels.size() == 3);
  const auto minor = flat_minor_version(a);
  std::set<std::string> names;
  for (size_t i = 0; i < a.channels.size(); ++i) {
    const auto& c = a.channels[i];
    text(c.name);
    text(c.space);
    text(c.role);
    require((a.stellar || c.unit == "model") && names.insert(c.name).second &&
            (!minor || (c.space == "linear" && c.role == "component")));
  }
  require(a.width > 0 && a.height > 0 && a.width <= 65536 &&
          a.height <= 65536 && p.side > 0 && p.side <= 32 && p.nodes > 0 &&
          p.nodes <= 256 && p.attempt > 0);
  const auto n =
      ((a.width + p.side - 1) / p.side) * ((a.height + p.side - 1) / p.side);
  require(n <= 65536 && p.owners.size() == n);
  for (auto owner : p.owners) {
    require(owner < p.nodes);
  }
  require(a.visible_keys <= max_visible_keys &&
          a.exterior_keys <= max_exterior_keys);
  const auto keys = a.visible_keys + a.exterior_keys;
  require(a.choices.size() == (keys + 7) / 8);
  require(keys > 0 ? a.selection != "none" && a.selection != "unavailable"
                   : a.selection == (legacy ? "unavailable" : "none"));
  if (keys % 8 != 0) {
    require((a.choices.back() >> (keys % 8)) == 0);
  }
}
Rectangle rectangle(const Plan& p, Id tile) {
  require(tile < p.owners.size() && p.side > 0 && p.side <= 32 &&
          p.image.width > 0 && p.image.width <= 65536 && tile < 65536);
  const auto cols = (p.image.width + p.side - 1) / p.side;
  const auto x = (tile % cols) * p.side;
  const auto y = (tile / cols) * p.side;
  require(y < p.image.height);
  return {x, y, std::min(p.side, p.image.width - x),
          std::min(p.side, p.image.height - y)};
}
void validate(const Image& a, const Tile& t, Id n) {
  const auto k = a.channels.size();
  if (a.stellar) {
    require(n == 1024 && k == 3 && t.integrated_xyz.size() == 3 * n &&
            t.support.size() == n && t.causes.empty() && t.omega.empty() &&
            t.unknown.empty() && t.assessment.empty() && t.means.empty());
    for (double x : t.integrated_xyz)
      require(std::isfinite(x) && x >= 0);
    for (auto mask : t.support)
      require((mask & ~159u) == 0);
    return;
  }
  require(t.integrated_xyz.empty() && t.support.empty());
  const bool diffuse = !a.legacy.empty();
  require(
      n > 0 && n <= 1024 && (diffuse ? k > 0 && k <= 11 : k == 1 || k == 3) &&
      t.omega.size() == n && t.unknown.size() == n && t.causes.size() == n &&
      t.means.size() == n * k && t.assessment.size() == (diffuse ? 4 * n : 0));
  for (Id i = 0; i < n; ++i) {
    const double u = t.unknown[i];
    const auto c = t.causes[i];
    require(std::isfinite(t.omega[i]) && t.omega[i] > 0. && u >= 0. &&
            u <= 1. + 1.e-12);
    if (diffuse) {
      require(c == (u == 0. ? Legacy : (Legacy | Unclassified)));
      double sum = 0.;
      for (Id j = 0; j < 4; ++j) {
        const double f = t.assessment[4 * i + j];
        require(f >= 0.);
        sum += f;
      }
      require(std::abs(sum - 1.) <= 1.e-12 &&
              t.assessment[4 * i + 2] + t.assessment[4 * i + 3] <= u + 1.e-12);
    } else {
      require(c > 0 && c < Legacy &&
              ((c & (Miss | Incomplete | Unavailable | Failed |
                     InvalidPrediction | Ambiguous | Unclassified)) != 0) ==
                  (u > 0.) &&
              (u >= 1. || (c & (Light | Absent)) != 0));
    }
    for (Id j = 0; j < k; ++j) {
      const auto v = t.means[k * i + j];
      require(std::isfinite(v) && (diffuse || (c & Light) != 0 || v == 0.));
    }
  }
}
double strict_mean(double preview, double unknown) {
  return unknown == 0. ? preview : std::numeric_limits<double>::quiet_NaN();
}
double flux(double omega, double preview, double unknown) {
  return omega * strict_mean(preview, unknown);
}
}  // namespace screen_tiles::image
