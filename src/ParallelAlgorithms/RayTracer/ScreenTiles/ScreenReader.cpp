// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"

#include <algorithm>

namespace screen_tiles::image {
namespace detail {
Receipt scan(const std::filesystem::path& root, Plan& p, Id node,
             const Visitor& visit, std::optional<Rectangle> crop,
             Integrity integrity) {
  auto expected = index(p, node);
  if (expected.rows.empty()) {
    return {node, 0, 0, 0};
  }
  File file(pack(root, p, node), false);
  auto actual = expected;
  const auto result = seal(file, p, node, actual);
  H5G_info_t info{};
  check(H5Gget_info(file.handle.get(), &info) >= 0 &&
        info.nlinks == (p.image.legacy.empty() ? 7U : 8U));
  for (size_t i = 0; i < actual.rows.size(); ++i) {
    const auto& row = actual.rows[i];
    auto& want = expected.rows[i];
    want.back() = row.back();
    check(row == want);
    const Rectangle r{row[1], row[2], row[3], row[4]};
    Rectangle window = r;
    bool hit = true;
    if (crop) {
      const auto x = std::max(r.x, crop->x);
      const auto y = std::max(r.y, crop->y);
      const auto right = std::min(r.x + r.width, crop->x + crop->width);
      const auto bottom = std::min(r.y + r.height, crop->y + crop->height);
      hit = x < right && y < bottom;
      if (hit) {
        window = {x, y, right - x, bottom - y};
      }
    }
    if (!hit && integrity == Integrity::Quick) {
      continue;
    }
    Tile tile;
    columns(file, p, row, actual.pixels, tile, &tile);
    validate(p.image, tile, row[6]);
    check(checksum(tile) == row.back());
    if (hit && visit) {
      visit(r, window, tile);
    }
  }
  file.handle.close();
  return result;
}
void verify(const std::filesystem::path& root,
            const std::filesystem::path& path, Plan& p, const Visitor& visit,
            std::optional<Rectangle> crop, Integrity integrity) {
  File file(path, false);
  std::vector<Receipt> receipts;
  manifest(file, p, receipts);
  file.handle.close();
  if (crop) {
    check(crop->x < p.image.width && crop->y < p.image.height &&
          crop->width > 0 && crop->height > 0);
    crop->width = std::min(crop->width, p.image.width - crop->x);
    crop->height = std::min(crop->height, p.image.height - crop->y);
  }
  for (Id i = 0; i < p.nodes; ++i) {
    check(scan(root, p, i, visit, crop, integrity) == receipts[i]);
  }
}
}  // namespace detail
Plan read(const std::filesystem::path& root, const Visitor& visit,
          std::optional<Rectangle> crop, Integrity integrity) {
  Plan p{};
  detail::verify(root, root / "frame.h5", p, visit, crop, integrity);
  return p;
}
}  // namespace screen_tiles::image
