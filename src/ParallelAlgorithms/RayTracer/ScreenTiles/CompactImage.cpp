// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/CompactImage.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <limits>
#include <span>
#include <stdexcept>
#include <unistd.h>
#include <utility>

#include "Informer/InfoFromBuild.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles::compact_image {
namespace {
namespace fs = std::filesystem;
using Bytes = std::vector<unsigned char>;
using View = std::span<const unsigned char>;
constexpr size_t header = 96, row = 112, metadata = 512;
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
void require(bool ok) {
  if (!ok)
    throw std::runtime_error("Invalid or incomplete compact image");
}
uint64_t hash(View bytes) {
  uint64_t h = 14695981039346656037ULL;
  for (auto b : bytes)
    h = (h ^ b) * 1099511628211ULL;
  return h;
}
void put(Bytes& b, uint64_t x) {
  for (unsigned i = 0; i < 64; i += 8)
    b.push_back(static_cast<unsigned char>(x >> i));
}
uint64_t get(View b, size_t offset) {
  require(offset <= b.size() && b.size() - offset >= 8);
  uint64_t x = 0;
  for (unsigned i = 0; i < 8; ++i)
    x |= uint64_t(b[offset + i]) << (8 * i);
  return x;
}
void store(const std::string& path, View b) {
  const int fd = ::open(path.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0600);
  if (fd < 0)
    throw std::runtime_error("Cannot create " + path);
  const auto n = ::write(fd, b.data(), b.size());
  const int status = ::close(fd);
  if (status != 0 || n != static_cast<ssize_t>(b.size()))
    throw std::runtime_error("Compact write failed: " + path);
}
Bytes load(const std::string& path, size_t length) {
  require(fs::is_regular_file(fs::symlink_status(path)) &&
          fs::file_size(path) == length);
  std::ifstream in(path, std::ios::binary);
  Bytes b(length);
  require(bool(in.read(reinterpret_cast<char*>(b.data()),
                       static_cast<std::streamsize>(length))));
  return b;
}
std::string root(const Config& c) {
  return "compact_" + std::to_string(c.generation);
}
std::string file(const Config& c, size_t tile) {
  return root(c) + "/" + std::to_string(tile) + ".sti";
}
Plan checked(const Config& c) {
  auto p = plan(c.width, c.height, c.side, 1);
  auto& s = c.snapshot;
  require(c.direct.kind != DirectBudget::Kind::Legacy && s.frame && s.compact &&
          c.generation && s.frame->width == c.width &&
          s.frame->height == c.height &&
          (s.operation == Operation::Synthetic ||
           s.operation == Operation::Render) &&
          c.frame == s.frame->decision(c.direct.limit(c.keys())));
  return p;
}
// Fixed descriptor. Layout and generation are separate from the decision.
Bytes describe(const Config& c, const std::string& source) {
  const auto p = checked(c);
  const auto& f = *c.snapshot.frame;
  const bool synthetic = c.snapshot.operation == Operation::Synthetic;
  require(source.empty() || !synthetic);
  const auto rev = source.empty() ? git_description() : source;
  require(!rev.empty() && rev.size() <= 64);
  Bytes b;
  b.reserve(metadata);
  for (uint64_t v :
       std::array<uint64_t, 20>{0x31474d495453ULL,
                                1,
                                row,
                                c.width,
                                c.height,
                                c.side,
                                p.tiles,
                                c.generation,
                                synthetic        ? 1UL
                                : source.empty() ? 2UL
                                                 : 3UL,
                                f.trajectory(),
                                f.sampling(),
                                c.frame,
                                f.centers(),
                                c.keys(),
                                c.direct.limit(c.keys()),
                                static_cast<uint64_t>(c.direct.kind),
                                c.direct.value,
                                c.direct.denominator,
                                f.margin,
                                std::bit_cast<uint64_t>(f.horizontal)})
    put(b, v);
  auto real = [&](double x) {
    require(std::isfinite(x));
    put(b, std::bit_cast<uint64_t>(x));
  };
  for (double x : {f.mass, f.spin, f.event.epoch, f.target, f.duration,
                   f.energy, f.escape, f.absolute, f.relative})
    real(x);
  for (double x : f.event.position)
    real(x);
  for (auto leg :
       {f.event.four_velocity, f.event.forward, f.event.up, f.event.right})
    for (double x : leg)
      real(x);
  for (auto x : {f.trials, f.queries, f.roots})
    put(b, x);
  put(b, rev.size());
  b.insert(b.end(), rev.begin(), rev.end());
  b.resize(60 * 8);
  put(b, 1);  // diffuse_skies v1
  put(b, f.horizontal != 0. ? 0x50474101 : 0x414d5331);
  return b;
}
struct Rect {
  size_t x, y, w, h;
};
Rect rectangle(const Config& c, size_t tile) {
  require(tile < checked(c).tiles);
  size_t cols = (c.width - 1) / c.side + 1;
  size_t x = tile % cols * c.side, y = tile / cols * c.side;
  return {x, y, std::min(c.side, c.width - x), std::min(c.side, c.height - y)};
}
Bytes prefix(const Config& c, size_t tile, uint64_t identity) {
  auto r = rectangle(c, tile);
  Bytes b;
  b.reserve(header);
  for (auto x : std::array<uint64_t, 11>{0x31454c495453ULL, 1, identity,
                                         c.generation, tile, r.x, r.y, r.w, r.h,
                                         r.w * r.h, row * r.w * r.h})
    put(b, x);
  return b;
}
void validate(const Pixel& p, const Fractions& f) {
  require(std::isfinite(p.omega) && p.omega > 0 && p.unknown >= 0 &&
          p.unknown <= 1. + 1.e-12);
  double total = 0.;
  for (auto v : f) {
    require(v >= 0.);
    total += v;
  }
  require(std::abs(total - 1.) <= 1.e-12 && f[2] + f[3] <= p.unknown + 1.e-12);
  for (size_t i = 0; i < 8; ++i) {
    double v = p.preview_zero[i];
    require(std::isfinite(v));
    if (p.unknown > 0.)
      require(std::isnan(p.intensity[i]) && std::isnan(p.flux[i]));
    else
      require(std::bit_cast<uint64_t>(v) ==
                  std::bit_cast<uint64_t>(p.intensity[i]) &&
              std::isfinite(p.flux[i]) &&
              std::bit_cast<uint64_t>(p.omega * v) ==
                  std::bit_cast<uint64_t>(p.flux[i]));
  }
}
using Visitor = std::function<void(size_t, const Pixel&, const Fractions&)>;
uint64_t scan(const Config& c, uint64_t identity, const Visitor& visit,
              bool complete) {
  const auto count = checked(c).tiles;
  size_t files = 0;
  for (const auto& entry : fs::directory_iterator(root(c))) {
    require(entry.is_regular_file());
    ++files;
  }
  require(files == count + size_t(complete));
  uint64_t digest = 14695981039346656037ULL;
  for (size_t t = 0; t < count; ++t) {
    auto r = rectangle(c, t);
    auto bytes = load(file(c, t), header + row * r.w * r.h);
    const auto expected = prefix(c, t, identity);
    require(std::equal(expected.begin(), expected.end(), bytes.begin()));
    auto payload = View(bytes).subspan(header);
    const auto sum = hash(payload);
    require(get(bytes, 88) == sum);
    digest = (digest ^ sum) * 1099511628211ULL;
    for (size_t i = 0; i < r.w * r.h; ++i) {
      decode(payload.subspan(i * row, row),
             (r.y + i / r.w) * c.width + r.x + i % r.w, visit);
    }
  }
  return digest;
}
}  // namespace
Bytes descriptor(const Config& c, const std::string& source) {
  return describe(c, source);
}
void decode(View payload, size_t index, const Visitor& visit) {
  require(payload.size() == row);
  size_t offset = 0;
  auto real = [&]() {
    auto v = get(payload, offset);
    offset += 8;
    return std::bit_cast<double>(v);
  };
  Pixel p{};
  p.denominator = std::numeric_limits<double>::quiet_NaN();
  p.omega = real();
  p.unknown = real();
  for (size_t j = 0; j < 8; ++j) {
    p.preview_zero[j] = real();
    p.intensity[j] = p.unknown > 0. ? std::numeric_limits<double>::quiet_NaN()
                                    : p.preview_zero[j];
    p.flux[j] = p.omega * p.intensity[j];
  }
  Fractions f{};
  for (auto& x : f)
    x = real();
  validate(p, f);
  if (visit)
    visit(index, p, f);
}
Plan plan(size_t width, size_t height, size_t side, size_t workers) {
  // Bounds also cover all products below, including partial edge owners.
  static_assert(sizeof(size_t) >= 8);
  require(width && height && width <= (1UL << 26) / height && side &&
          side <= 128 && workers);
  const size_t tiles = ((width - 1) / side + 1) * ((height - 1) / side + 1);
  const size_t slot =
      65536 + header + row * std::min(side, width) * std::min(side, height);
  return {
      tiles, metadata + header * tiles + row * width * height, slot,
      tiles * 8 * (side + 4) * (side + 4) + std::min(tiles, workers) * slot};
}
void begin(const Config& c) {
  auto p = checked(c);
  require(fs::space(".").available >= p.disk && fs::create_directory(root(c)));
}
Shard::Shard(const Config& c, size_t tile, const std::string& source)
    : path_(file(c, tile)), width_(c.width) {
  auto r = rectangle(c, tile);
  x_ = r.x;
  y_ = r.y;
  columns_ = r.w;
  count_ = r.w * r.h;
  bytes_ = prefix(c, tile, hash(descriptor(c, source)));
  bytes_.reserve(header + row * count_);
  put(bytes_, 0);
}
void Shard::append(size_t index, const Pixel& p, const Fractions& f) {
  require(written_ < count_ && index == (y_ + written_ / columns_) * width_ +
                                            x_ + written_ % columns_);
  validate(p, f);
  auto real = [&](double x) { put(bytes_, std::bit_cast<uint64_t>(x)); };
  real(p.omega);
  real(p.unknown);
  for (auto x : p.preview_zero)
    real(x);
  for (auto x : f)
    real(x);
  ++written_;
}
Bytes Shard::release() {
  require(written_ == count_ && bytes_.size() == header + count_ * row);
  auto sum = hash(View(bytes_).subspan(header));
  for (unsigned i = 0; i < 8; ++i)
    bytes_[88 + i] = static_cast<unsigned char>(sum >> (8 * i));
  return std::move(bytes_);
}
void Shard::close() {
  auto complete = release();
  try {
    store(path_, complete);
  } catch (...) {
    bytes_ = std::move(complete);
    throw;
  }
}
void publish(const Config& c, const std::string& source) {
  auto b = descriptor(c, source);
  put(b, scan(c, hash(b), {}, false));
  put(b, hash(b));
  const auto tmp = root(c) + "/pending";
  store(tmp, b);
  require(load(tmp, metadata) == b);
  fs::create_hard_link(tmp, root(c) + "/manifest");
  fs::remove(tmp);
}
void read(const Config& c, const Visitor& visit, const std::string& source) {
  const auto b = load(root(c) + "/manifest", metadata);
  const auto expected = descriptor(c, source);
  require(std::equal(expected.begin(), expected.end(), b.begin()) &&
          hash(View(b).first(504)) == get(b, 504));
  require(scan(c, hash(expected), visit, true) == get(b, 496));
}
}  // namespace screen_tiles::compact_image
