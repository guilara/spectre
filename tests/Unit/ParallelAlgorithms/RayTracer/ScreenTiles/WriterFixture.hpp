// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace screen_tiles::writer_fixture {
using namespace screen_tiles::image;
namespace fs = std::filesystem;
constexpr Id base = (1ULL << 53) + 17;
inline Plan fixture(Id side, Id channels, Id attempt) {
  Plan p{};
  auto& a = p.image;
  a.run = "test";
  a.camera = channels == 1 ? "left" : "right";
  a.sequence = "pair";
  a.exposure = "instant";
  a.pass = "corrected";
  a.config = "synthetic-v1";
  a.observer = "static-v1";
  a.model = "table-v1";
  a.projection = "perspective-v1";
  a.selection = "sample-v1";
  a.length_unit = "M";
  a.frame = base;
  a.epoch = 5.;
  a.width = 65;
  a.height = 33;
  if (channels == 1) {
    a.proper_time = 3.;
    a.clock_origin = "start";
  }
  a.visible_keys = 8;
  a.exterior_keys = 3;
  a.choices = {129, 4};
  for (Id i = 0; i < channels; ++i) {
    a.channels.push_back(
        {"m" + std::to_string(i), "model", "linear", "component"});
  }
  p.generation = base + 1;
  p.attempt = attempt;
  p.side = side;
  p.nodes = 3;
  const Id count =
      ((a.width + side - 1) / side) * ((a.height + side - 1) / side);
  for (Id i = 0; i < count; ++i) {
    p.owners.push_back(i % 5 == 0 ? 1 : 0);
  }
  return p;
}
inline Tile pixels(const Plan& p, Id id) {
  const auto r = rectangle(p, id);
  Tile t;
  for (Id y = r.y; y < r.y + r.height; ++y) {
    for (Id x = r.x; x < r.x + r.width; ++x) {
      const Id j = y * p.image.width + x;
      const Id k = j % 7;
      t.omega.push_back(0x1p-20);
      t.unknown.push_back(
          std::array<double, 7>{0., 1., .25, 0x1p-1074, 1., 0., 0.}[k]);
      t.causes.push_back(std::array<uint16_t, 7>{1, 16, 17, 9, 64, 2, 1}[k]);
      for (Id c = 0; c < p.image.channels.size(); ++c) {
        t.means.push_back(k == 0 ? -0.
                          : (k == 1 || k == 4 || k == 5)
                              ? 0.
                              : static_cast<double>(j + 3 * c) / 4096.);
      }
    }
  }
  return t;
}
}  // namespace screen_tiles::writer_fixture
