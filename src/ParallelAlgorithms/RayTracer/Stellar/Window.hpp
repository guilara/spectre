// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <span>
#include "Kernel.hpp"
namespace stellar {
/// Native Camera A. Site positions are in detector edge coordinates.
inline constexpr Box crop{3734, 2054, 3766, 2086};
inline constexpr Box stamps{3730, 2050, 3770, 2090};
inline constexpr size_t context_centers = 48 * 48;
inline constexpr size_t window_sites = 44 * 44 * 8;
struct Geometry {
  std::vector<Site> sites;
  std::vector<Cell> cells;
  std::vector<Id> eligible;
};
/// Supply the maintained global C8 position function, never crop-local keys.
Geometry make_window(const std::function<std::array<double, 2>(Id)>& position);
/// One complete generation. Replies must follow the installed mask in q order.
struct Reply {
  Id key;
  Answer answer;
};
void install_answers(Geometry& window, std::span<const Reply> predictions,
                     std::span<const Id> selected,
                     std::span<const Reply> direct);
}  // namespace stellar
