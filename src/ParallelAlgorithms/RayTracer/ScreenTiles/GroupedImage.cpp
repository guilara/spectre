// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/GroupedImage.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdio>
#include <fcntl.h>
#include <filesystem>
#include <initializer_list>
#include <numeric>
#include <span>
#include <stdexcept>
#include <unistd.h>

#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles::grouped {
namespace {
namespace fs = std::filesystem;
using Bytes = std::vector<unsigned char>;
using View = std::span<const unsigned char>;
constexpr size_t row = 112, header = 96, receipt = 32;
void require(bool ok) {
  if (!ok)
    throw std::runtime_error("Invalid or incomplete Grouped image");
}
size_t hash(View b) {
  size_t h = 14695981039346656037ULL;
  for (auto x : b)
    h = (h ^ x) * 1099511628211ULL;
  return h;
}
void set(Bytes& b, size_t i, size_t value) {
  for (size_t j = 0; j < 8; ++j)
    b.at(8 * i + j) = static_cast<unsigned char>(value >> (8 * j));
}
size_t get(View b, size_t i) {
  require(i < b.size() / 8);
  size_t v = 0;
  for (size_t j = 0; j < 8; ++j)
    v |= size_t(b[8 * i + j]) << (8 * j);
  return v;
}
Bytes words(std::initializer_list<size_t> fields) {
  Bytes b(fields.size() * 8);
  size_t i = 0;
  for (auto x : fields)
    set(b, i++, x);
  return b;
}
void append(Bytes& b, size_t value) {
  b.resize(b.size() + 8);
  set(b, b.size() / 8 - 1, value);
}
std::string root(const Config& c) {
  return "grouped_" + std::to_string(c.generation);
}
std::string dir(const Config& c, size_t attempt = 0) {
  return root(c) + "/a" +
         std::to_string(attempt ? attempt : c.snapshot.attempt) + "/";
}
void write_at(const std::string& name, View b, size_t offset = 0,
              bool fresh = true) {
  const int fd =
      ::open(name.c_str(),
             O_WRONLY | O_NOFOLLOW | (fresh ? O_CREAT | O_EXCL : 0), 0600);
  require(fd >= 0);
  const auto n = ::pwrite(fd, b.data(), b.size(), static_cast<off_t>(offset));
  const int status = ::close(fd);
  require(status == 0 && n == static_cast<ssize_t>(b.size()));
}
void read_at(const std::string& name, std::span<unsigned char> b,
             size_t offset = 0) {
  const int fd = ::open(name.c_str(), O_RDONLY | O_NOFOLLOW);
  require(fd >= 0);
  const auto n = ::pread(fd, b.data(), b.size(), static_cast<off_t>(offset));
  const int status = ::close(fd);
  require(status == 0 && n == static_cast<ssize_t>(b.size()));
}
Bytes load(const std::string& name, size_t size) {
  require(fs::is_regular_file(fs::symlink_status(name)) &&
          fs::file_size(name) == size);
  Bytes b(size);
  read_at(name, b);
  return b;
}
void create(const std::string& name, size_t size) {
  write_at(name, {});
  fs::resize_file(name, size);
}
size_t count(const Config& c) {
  return plan(c.width, c.height, c.side, c.snapshot.region, 1).tiles;
}
Bytes descriptor(const Config& c, const std::string& source) {
  auto d = compact_image::descriptor(c, source);
  set(d, 0, 0x32474d495453UL);
  set(d, 1, 2);
  set(d, 5, c.snapshot.region);
  set(d, 6, count(c));
  return d;
}
// Rank a coordinate among the union of the two sets of grid lines.
// A coincident boundary contributes only once.
size_t interval(size_t x, size_t tile, size_t region) {
  return x / tile + x / region - x / std::lcm(tile, region);
}
// Each intersection is visited twice, first in tile order and then
// in region order. Both passes hash its rows in global raster order.
void fragments(const Config& c, Crop box, View payload, bool producer) {
  const auto side = c.snapshot.region;
  const auto other = producer ? side : c.side;
  const size_t columns = 1 + interval(c.width - 1, c.side, side);
  size_t covered = 0;
  const auto file = dir(c) + "fragments";
  for (size_t y = box.y; y < box.y + box.height;) {
    const auto bottom = std::min(box.y + box.height, (1 + y / other) * other);
    for (size_t x = box.x; x < box.x + box.width;) {
      const auto right = std::min(box.x + box.width, (1 + x / other) * other);
      const size_t index =
          interval(y, c.side, side) * columns + interval(x, c.side, side);
      size_t digest = hash(words(
          {c.frame, c.generation, c.snapshot.attempt, x, y, right, bottom}));
      for (size_t j = y; j < bottom; ++j) {
        const size_t start = (j - box.y) * box.width + x - box.x;
        digest =
            (digest ^ hash(payload.subspan(row * start, row * (right - x)))) *
            1099511628211ULL;
      }
      if (producer)
        write_at(file, words({digest}), 8 * index, false);
      else {
        Bytes bytes(8);
        read_at(file, bytes, 8 * index);
        require(get(bytes, 0) == digest);
      }
      covered += (right - x) * (bottom - y);
      x = right;
    }
    y = bottom;
  }
  require(covered == box.width * box.height);
}
struct Region {
  size_t id, x, y, w, h;
  std::string file;
  Bytes prefix;
  Region(const Config& c, size_t r, size_t identity) : id(r) {
    require(r < count(c));
    const size_t s = c.snapshot.region, cols = 1 + (c.width - 1) / s;
    x = r % cols * s;
    y = r / cols * s;
    w = std::min(s, c.width - x);
    h = std::min(s, c.height - y);
    file = std::to_string(r) + ".sti2";
    prefix = words({0x32454c495453UL, 2, identity, c.generation, r, x, y, w, h,
                    w * h, row * w * h, 0});
  }
  Bytes assemble(const Config& c) const {
    Bytes b(header + row * w * h);
    std::copy(prefix.begin(), prefix.end(), b.begin());
    for (size_t j = 0; j < h; ++j)
      read_at(dir(c) + "plane",
              std::span(b).subspan(header + j * w * row, w * row),
              row * ((y + j) * c.width + x));
    fragments(c, {x, y, w, h}, View(b).subspan(header), false);
    set(b, 11, hash(View(b).subspan(header)));
    return b;
  }
  size_t inspect(const Config& c, View b,
                 const compact_image::Visitor& visit = {},
                 Crop crop = {}) const {
    require(b.size() == header + row * w * h &&
            std::equal(prefix.begin(), prefix.end() - 8, b.begin()) &&
            get(b, 11) == hash(b.subspan(header)));
    for (size_t j = 0; j < h; ++j)
      for (size_t i = 0; i < w; ++i) {
        const bool inside = x + i >= crop.x && x + i < crop.x + crop.width &&
                            y + j >= crop.y && y + j < crop.y + crop.height;
        const compact_image::Visitor empty{};
        compact_image::decode(b.subspan(header + (j * w + i) * row, row),
                              (y + j) * c.width + x + i,
                              inside ? visit : empty);
      }
    return hash(b);
  }
  Bytes proof(size_t attempt, size_t digest) const {
    auto b = prefix;
    append(b, attempt);
    append(b, digest);
    append(b, 1);
    return words({id, digest, 1, hash(b)});
  }
};
}  // namespace
compact_image::Plan plan(size_t width, size_t height, size_t side,
                         size_t region, size_t workers) {
  const auto base = compact_image::plan(width, height, side, workers);
  if (!region || region > 512)
    throw std::invalid_argument("Invalid Grouped side");
  const size_t n = (1 + (width - 1) / region) * (1 + (height - 1) / region);
  const size_t cells = (width + 4) * (height + 4);
  // One outstanding Release per eligible PE. Two region buffers for
  // assembly and readback. Include tile scratch and receipt copies.
  const size_t slot =
      base.slot +
      2 * (header + row * std::min(region, width) * std::min(region, height)) +
      65536;
  const size_t disk = 8 * (1 + interval(width - 1, side, region)) *
                          (1 + interval(height - 1, side, region)) +
                      2 * row * width * height + (header + 2 * receipt) * n +
                      2 * cells + 4096;
  return {n, disk, slot,
          base.memory + std::min(workers, base.tiles) * slot + 4 * cells +
              512 * n + 131072};
}
bool begin(const Config& c, const std::string& source) {
  const auto& s = c.snapshot;
  require(s.attempt && s.recover < s.attempt &&
          (!s.recover || s.operation == Operation::Synthetic));
  const auto d = descriptor(c, source);
  const auto p = plan(c.width, c.height, c.side, s.region, 1);
  if (!fs::create_directory(root(c)))
    require(fs::is_directory(fs::symlink_status(root(c))));
  if (fs::exists(root(c) + "/manifest")) {
    require(s.recover != 0);
    read(c, {}, source);
    std::printf("GROUP_COMPLETE,%zu\n", c.generation);
    return false;
  }
  if (s.recover) {
    const auto old = dir(c, s.recover);
    require(
        fs::is_directory(fs::symlink_status(old.substr(0, old.size() - 1))) &&
        load(old + "descriptor", d.size()) == d);
  }
  require(fs::space(".").available >= p.disk && fs::create_directory(dir(c)));
  write_at(dir(c) + "descriptor", d);
  create(dir(c) + "plane", row * c.width * c.height);
  create(dir(c) + "fragments",
         8 * (1 + interval(c.width - 1, c.side, s.region)) *
             (1 + interval(c.height - 1, c.side, s.region)));
  create(dir(c) + "mask", s.frame->centers());
  create(dir(c) + "receipts", receipt * p.tiles);
  return true;
}
void stage(const Config& c, size_t tile, const Bytes& shard,
           const std::function<bool(size_t)>& selected) {
  const auto l = c.layout();
  const auto r = l.rectangle(tile);
  const View b(shard);
  require(b.size() == header + row * r.width * r.height &&
          get(b, 0) == 0x31454c495453UL && get(b, 1) == 1 &&
          get(b, 9) == r.width * r.height &&
          get(b, 10) == row * r.width * r.height && get(b, 4) == tile &&
          get(b, 3) == c.generation &&
          get(b, 2) == hash(compact_image::descriptor(c, {})) &&
          get(b, 5) == r.x && get(b, 6) == r.y && get(b, 7) == r.width &&
          get(b, 8) == r.height && get(b, 11) == hash(b.subspan(header)));
  Bytes scratch(r.width * row);
  for (size_t j = 0; j < r.height; ++j) {
    const size_t offset = row * ((r.y + j) * c.width + r.x);
    auto bytes = b.subspan(header + j * scratch.size(), scratch.size());
    write_at(dir(c) + "plane", bytes, offset, false);
    read_at(dir(c) + "plane", scratch, offset);
    require(std::equal(scratch.begin(), scratch.end(), bytes.begin()));
  }
  fragments(c, {r.x, r.y, r.width, r.height}, b.subspan(header), true);
  const auto ids = l.owned(tile);
  Bytes mask(ids.size());
  for (size_t i = 0; i < ids.size(); ++i) {
    require(l.owner(ids[i]) == tile && (!i || ids[i] > ids[i - 1]));
    for (size_t j = 0; j < 8; ++j)
      if (selected(8 * ids[i] + j))
        mask[i] |= static_cast<unsigned char>(1U << j);
  }
  for (size_t i = 0; i < ids.size();) {
    size_t end = i + 1;
    while (end < ids.size() && ids[end] == ids[end - 1] + 1)
      ++end;
    write_at(dir(c) + "mask", View(mask).subspan(i, end - i), ids[i], false);
    Bytes check(end - i);
    read_at(dir(c) + "mask", check, ids[i]);
    require(std::equal(check.begin(), check.end(),
                       mask.begin() + static_cast<ptrdiff_t>(i)));
    i = end;
  }
}
void seal(const Config& c, const std::string& source) {
  auto d = descriptor(c, source);
  require(load(dir(c) + "descriptor", d.size()) == d);
  const auto mask = load(dir(c) + "mask", c.snapshot.frame->centers());
  size_t k = 0;
  for (auto x : mask)
    k += static_cast<size_t>(std::popcount(x));
  require(source.empty() ? k == c.direct.limit(c.keys()) : k == 0);
  d.reserve(mask.size() + 512);
  append(d, source.empty() ? 1 : 0);
  d.insert(d.end(), mask.begin(), mask.end());
  const auto sum = hash(d);
  auto end = words({sum});
  d.insert(d.end(), end.begin(), end.end());
  write_at(dir(c) + "decision", d);
  require(load(dir(c) + "decision", d.size()) == d);
  if (c.snapshot.recover) {
    bool same = false;
    try {
      same = load(dir(c, c.snapshot.recover) + "decision", d.size()) == d;
    } catch (const std::runtime_error&) {
      same = false;
    }
    std::printf("GROUP_MATCH,%d\n", int(same));
    if (same)
      write_at(dir(c) + "reuse", end);
  }
}
Receipt verify(const Config& c, size_t tile, int pe,
               const std::string& source) {
  const auto tiles = c.layout().count();
  require(tile < tiles);
  const auto identity = hash(descriptor(c, source));
  Receipt results;
  for (size_t r = tile; r < count(c); r += tiles) {
    auto now = []() {
      return std::chrono::duration<double>(
                 std::chrono::steady_clock::now().time_since_epoch())
          .count();
    };
    const double start = c.snapshot.quiet ? 0. : now();
    const Region region(c, r, identity);
    const auto path = dir(c) + region.file;
    const auto b = region.assemble(c);
    bool reuse = false;
    const auto old = dir(c, c.snapshot.recover) + region.file;
    if (c.snapshot.recover && fs::exists(dir(c) + "reuse")) {
      try {
        reuse = load(old, b.size()) == b;
      } catch (const std::runtime_error&) {
        reuse = false;
      }
    }
    if (reuse)
      fs::create_hard_link(old, path);
    else
      write_at(path, b);
    const double written = c.snapshot.quiet ? 0. : now();
    const auto actual = load(path, b.size());
    require(actual == b);
    const auto digest = region.inspect(c, actual);
    const auto proof = region.proof(c.snapshot.attempt, digest);
    for (size_t j = 0; j < 4; ++j)
      results.push_back(get(proof, j));
    if (!c.snapshot.quiet) {
      std::printf("GROUP_TIMING,%zu,%.12f,%.12f,%.12f,%zu\n", r, start, written,
                  now(), b.capacity() + actual.capacity());
      std::printf("GROUP_VERIFIED,%zu,%zu,%d,%zu,%d\n", r, tile, pe, b.size(),
                  int(reuse));
    }
  }
  return results;
}
void accept(const Config& c, size_t tile, const Receipt& receipts,
            const std::string& source) {
  const auto tiles = c.layout().count();
  require(tile < tiles);
  const auto identity = hash(descriptor(c, source));
  const size_t n = count(c);
  const size_t expected = tile < n ? 1 + (n - 1 - tile) / tiles : 0;
  require(receipts.size() == 4 * expected);
  size_t i = 0;
  for (size_t r = tile; r < count(c); r += tiles) {
    const auto b =
        Region(c, r, identity).proof(c.snapshot.attempt, receipts[i + 1]);
    for (size_t j = 0; j < 4; ++j)
      require(receipts[i++] == get(b, j));
    const auto file = dir(c) + "receipts";
    Bytes prior(receipt);
    read_at(file, prior, receipt * r);
    require(get(prior, 2) == 0);
  }
  // Validate the entire message before advancing the journal.
  for (size_t j = 0; j < expected; ++j) {
    const auto r = receipts[4 * j];
    const auto b =
        Region(c, r, identity).proof(c.snapshot.attempt, receipts[4 * j + 1]);
    write_at(dir(c) + "receipts", b, receipt * r, false);
  }
}
void publish(const Config& c, const std::string& source) {
  auto d = descriptor(c, source);
  const auto identity = hash(d);
  const auto proofs = load(dir(c) + "receipts", receipt * count(c));
  for (size_t r = 0; r < count(c); ++r) {
    const auto b = Region(c, r, identity)
                       .proof(c.snapshot.attempt, get(proofs, 4 * r + 1));
    require(std::equal(b.begin(), b.end(),
                       proofs.begin() + static_cast<ptrdiff_t>(r * receipt)));
  }
  append(d, c.snapshot.attempt);
  d.insert(d.end(), proofs.begin(), proofs.end());
  append(d, hash(d));
  const auto pending = dir(c) + "sealed";
  write_at(pending, d);
  require(load(pending, d.size()) == d);
  fs::create_hard_link(pending, root(c) + "/manifest");
}
void read(const Config& c, const compact_image::Visitor& visit,
          const std::string& source, Crop crop) {
  const auto d = descriptor(c, source);
  const auto n = count(c);
  const auto b = load(root(c) + "/manifest", 512 + receipt * n);
  require(std::equal(d.begin(), d.end(), b.begin()) &&
          hash(View(b).first(b.size() - 8)) == get(b, 63 + 4 * n));
  const auto a = get(b, 62);
  require(a > 0);
  const auto path = dir(c, a);
  require(
      fs::is_directory(fs::symlink_status(path.substr(0, path.size() - 1))));
  if (!crop.width && !crop.height && !crop.x && !crop.y)
    crop = {0, 0, c.width, c.height};
  require(crop.width && crop.height && crop.x < c.width && crop.y < c.height &&
          crop.width <= c.width - crop.x && crop.height <= c.height - crop.y);
  const auto identity = hash(d);
  for (size_t r = 0; r < n; ++r) {
    const Region region(c, r, identity);
    auto data = load(path + region.file, header + row * region.w * region.h);
    const auto proof = region.proof(a, region.inspect(c, data, visit, crop));
    require(std::equal(proof.begin(), proof.end(),
                       b.begin() + static_cast<ptrdiff_t>(504 + r * receipt)));
  }
}
}  // namespace screen_tiles::grouped
