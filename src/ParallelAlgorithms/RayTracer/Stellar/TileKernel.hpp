// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include "Kernel.hpp"
namespace stellar::tiles {
struct Triangle {
  Cell cell;
  std::array<Vector, 3> v{};
  double area = 0, det = 0;
  unsigned reason = 0;
};
struct Packet {
  Box bounds;
  unsigned reason{};
  Discovery light{};
  Image image{};
  std::array<Site, 3> witnesses{};
};
using Send = std::function<void(const Packet&)>;
Triangle assess(const Settings&, Cell, const std::vector<Site>&);
void search(const Settings&, const Triangle&, const std::vector<Site>&,
            const std::function<bool(size_t)>& winners, const Query&,
            const Send&);
Result reduce(const Settings&, Box crop, std::vector<Packet>&, bool empty);
}  // namespace stellar::tiles
