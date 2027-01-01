// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include "Kernel.hpp"
namespace stellar::tiles {
using Key = std::array<size_t, 3>;
struct Point {
  size_t rank;
  double x, y;
};
using Enumerate = std::function<void(Box, const std::function<void(Point)>&)>;
struct Layout {
  Box domain;
  Enumerate enumerate;
  // Set only for the historical 44-square window.
  std::optional<std::array<int, 2>> window{};
};
struct Mesh {
  std::vector<Key> cells;
  size_t generated = 0, peak = 0, rounds = 0, covering = 0;
  int band = 0;
};
Box ownership(Box domain, Box crop, Box tile);
bool owns(Box region, Point a, Point b, Point c);
Mesh certify(const Layout&, Box region, int initial = 1, size_t limit = 65536);
}  // namespace stellar::tiles
