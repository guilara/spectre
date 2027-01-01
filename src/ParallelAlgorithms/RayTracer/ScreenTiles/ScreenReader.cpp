// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"

#include <algorithm>
#include <cstdlib>
#include <stdexcept>

namespace screen_tiles::image {
namespace fs = std::filesystem;
namespace {
std::string component(const std::string& value, bool legacy = false) {
  if (value.empty() || value.size() > 255 ||
      value.find('\0') != std::string::npos) {
    throw std::invalid_argument("Invalid image path identifier");
  }
  const char* digits = legacy ? "0123456789abcdef" : "0123456789ABCDEF";
  std::string result;
  for (const unsigned char c : value) {
    if (!legacy && ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') ||
                    (c >= '0' && c <= '9') || c == '-' || c == '_')) {
      result += c;
    } else {
      if (!legacy)
        result += '%';
      result += digits[c >> 4];
      result += digits[c & 15];
    }
  }
  return result;
}

// Reserve room for the longest attempt and pack names, including separators.
void check_length(const fs::path& dir) {
  const auto longest = fs::absolute(dir) / "attempt-18446744073709551615" /
                       "pack-18446744073709551615.h5";
  if (longest.string().size() >= 4096 ||
      std::any_of(longest.begin(), longest.end(), [](const auto& part) {
        return part.native().size() > 255;
      })) {
    throw std::invalid_argument("Image output path or component too long");
  }
}

std::array<fs::path, 2> candidates(const fs::path& root, const Image& a) {
  const auto current = manifest_path(root, a);
  const auto old = root / ("run-" + component(a.run, true)) /
                   ("camera-" + component(a.camera, true)) /
                   ("sequence-" + component(a.sequence, true)) /
                   ("frame-" + std::to_string(a.frame)) /
                   ("exposure-" + component(a.exposure, true)) /
                   ("pass-" + component(a.pass, true));
  check_length(old);
  return {current, old / "frame.h5"};
}

// The configured root is trusted. Never follow links in generated components.
bool occupied(const fs::path& root, const fs::path& path) {
  auto part = root;
  for (const auto& name : path.lexically_relative(root)) {
    part /= name;
    const auto status = fs::symlink_status(part);
    if (fs::is_symlink(status)) {
      throw std::runtime_error("Symlink in image output: " + part.string());
    }
    if (!fs::exists(status))
      return false;
    if (part != path && !fs::is_directory(status)) {
      throw std::runtime_error(
          "Image output exists: " + part.string() +
          ". Use a separate working directory or output root.");
    }
  }
  return true;
}
}  // namespace

fs::path manifest_path(const fs::path& root, const Image& a) {
  if (root.empty() ||
      root.string().find_first_of("\r\n\0", 0, 3) != std::string::npos) {
    throw std::invalid_argument("Invalid image output root");
  }
  auto number = std::to_string(a.frame);
  if (number.size() < 6)
    number.insert(0, 6 - number.size(), '0');
  auto dir = root / component(a.camera) / ("frame-" + number);
  if (a.exposure != "instant" || a.pass != "corrected") {
    dir /= "exposure-" + component(a.exposure);
    dir /= "pass-" + component(a.pass);
  }
  check_length(dir);
  return dir / "frame.h5";
}

void check_destination(const fs::path& root, const Image& a, Id attempt) {
  for (const auto& path : candidates(root, a)) {
    const auto staging =
        path.parent_path() / ("attempt-" + std::to_string(attempt));
    const bool winner_exists = occupied(root, path);
    if (winner_exists && (std::getenv("SPECTRE_SCREEN_DEADLINE") ||
                          std::getenv("SPECTRE_SCREEN_RESTART_CENTERS") ||
                          std::getenv("SPECTRE_SCREEN_RESTART_RAYS") ||
                          std::getenv("SPECTRE_SCREEN_STOP_AFTER_RAYS") ||
                          std::getenv("SPECTRE_SCREEN_STOP_AFTER_CENTERS"))) {
      const auto winner = find_manifest(root, a);
      throw std::runtime_error("Verified existing frame " + winner.string() +
                               ". Refusing checkpoint operation.");
    }
    if (winner_exists || occupied(root, staging)) {
      throw std::runtime_error(
          "Frame " + std::to_string(a.frame) +
          " output exists: " + path.parent_path().string() +
          ". Use a separate working directory or output root.");
    }
  }
}

std::optional<fs::path> published_path(const fs::path& root, const Image& a) {
  fs::path winner;
  for (const auto& path : candidates(root, a)) {
    if (occupied(root, path)) {
      if (!winner.empty())
        throw std::runtime_error("Ambiguous image manifests in both layouts");
      winner = path;
    }
  }
  if (winner.empty())
    return std::nullopt;
  return winner;
}

bool same_plan(Plan& expected, Plan& actual) {
  return detail::identity(expected) == detail::identity(actual);
}

fs::path find_manifest(const fs::path& root, const Image& a) {
  const auto path = published_path(root, a);
  if (!path)
    throw std::runtime_error("No published image manifest");
  const auto& winner = *path;
  const auto plan = read(winner);
  const auto& b = plan.image;
  if (a.run != b.run || a.camera != b.camera || a.sequence != b.sequence ||
      a.frame != b.frame || a.exposure != b.exposure || a.pass != b.pass) {
    throw std::runtime_error(
        "Conflicting image identity. Use a separate working directory or "
        "output root.");
  }
  return winner;
}

namespace detail {
Receipt scan(const std::filesystem::path& root, Plan& p, Id node,
             const Visitor& visit, std::optional<Rectangle> crop,
             Integrity integrity, std::optional<Id> digest) {
  auto expected = index(p, node);
  if (expected.rows.empty()) {
    return {node, 0, 0, 0};
  }
  const auto path = pack(root, p, node);
  check(!fs::is_symlink(path.parent_path()) && !fs::is_symlink(path));
  File file(path, false);
  auto actual = expected;
  const auto result = seal(file, p, node, actual, digest);
  H5G_info_t info{};
  check(H5Gget_info(file.handle.get(), &info) >= 0 &&
        info.nlinks ==
            (p.image.stellar ? 5U : (p.image.legacy.empty() ? 7U : 8U)));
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
  const auto digest = manifest(file, p, receipts);
  file.handle.close();
  if (crop) {
    check(crop->x < p.image.width && crop->y < p.image.height &&
          crop->width > 0 && crop->height > 0);
    crop->width = std::min(crop->width, p.image.width - crop->x);
    crop->height = std::min(crop->height, p.image.height - crop->y);
  }
  for (Id i = 0; i < p.nodes; ++i) {
    check(scan(root, p, i, visit, crop, integrity, digest) == receipts[i]);
  }
}
}  // namespace detail
Plan read(const std::filesystem::path& root, const Visitor& visit,
          std::optional<Rectangle> crop, Integrity integrity) {
  Plan p{};
  const auto manifest =
      root.filename() == "frame.h5" ? root : root / "frame.h5";
  if (fs::is_symlink(manifest) || !fs::is_regular_file(manifest)) {
    throw std::runtime_error("Expected a published manifest: " +
                             manifest.string());
  }
  detail::verify(manifest.parent_path(), manifest, p, visit, crop, integrity);
  return p;
}
}  // namespace screen_tiles::image
