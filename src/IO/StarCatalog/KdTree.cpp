// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/KdTree.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <boost/hash2/sha2.hpp>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <sys/mman.h>
#include <unistd.h>
#include <utility>
#include <vector>

#include "IO/StarCatalog/Catalog.hpp"
#include "IO/StarCatalog/CatalogIo.hpp"

namespace star_catalog {
namespace {
namespace fs = std::filesystem;
using Vector = std::array<double, 3>;
using Hash = boost::hash2::sha2_256;
constexpr size_t header = 176;
constexpr size_t stride = 60;
constexpr uint32_t leaf = 32;
constexpr size_t limit = 1024 * max_rows;

void require(bool ok, const char* message) {
  if (not ok) {
    throw std::runtime_error(message);
  }
}

template <class T>
T load(const char* p) {
  std::array<char, sizeof(T)> bytes{};
  std::memcpy(bytes.data(), p, bytes.size());
  if constexpr (std::endian::native == std::endian::big) {
    std::reverse(bytes.begin(), bytes.end());
  }
  return std::bit_cast<T>(bytes);
}

template <class T>
void put(char* p, T value) {
  auto bytes = std::bit_cast<std::array<char, sizeof(T)>>(value);
  if constexpr (std::endian::native == std::endian::big) {
    std::reverse(bytes.begin(), bytes.end());
  }
  std::memcpy(p, bytes.data(), bytes.size());
}

}  // namespace
namespace detail {
std::shared_ptr<const char> mapping(const fs::path& path, size_t size) {
  require(fs::is_regular_file(fs::symlink_status(path)) and
              fs::file_size(path) == size,
          "Invalid mapped file");
  if (size == 0) {
    return {};
  }
  const int fd = ::open(path.c_str(), O_RDONLY | O_CLOEXEC | O_NOFOLLOW);
  require(fd >= 0, "Cannot open mapped file");
  void* addr = ::mmap(nullptr, size, PROT_READ, MAP_SHARED, fd, 0);
  ::close(fd);
  require(addr != MAP_FAILED, "Cannot map file");
  return {static_cast<char*>(addr), [size](char* p) { ::munmap(p, size); }};
}

std::shared_ptr<const char> resident_copy(const fs::path& path, size_t size) {
  auto source = mapping(path, size);
  auto data =
      std::shared_ptr<char>(new char[size], std::default_delete<char[]>());
  if (size)
    std::memcpy(data.get(), source.get(), size);
  return data;
}
}  // namespace detail
namespace {
using detail::mapping;
uint32_t nodes(uint32_t n) {
  if (n == 0) {
    return 0;
  }
  if (n <= leaf) {
    return 1;
  }
  return 1 + nodes(n / 2) + nodes(n - n / 2);
}

std::string digest(const char* data, size_t size) {
  Hash hash;
  hash.update(data, size);
  return boost::hash2::to_string(hash.result());
}

// Project once per build or verification. Bind exact pre-projection
// coordinates and identifiers as well as the external snapshot digest.
struct Projection {
  std::vector<Vector> xyz;
  std::string prefix;
};

Projection project(const KdSource& source) {
  validate(source.footprint);
  require(source.count <= limit and source.at and
              source.base_sha256.size() == 64 and
              source.base_sha256.find_first_not_of("0123456789abcdef") ==
                  std::string::npos,
          "Invalid KD source");
  const auto n = static_cast<uint32_t>(source.count);
  Projection result{std::vector<Vector>(n), std::string(header, '\0')};
  auto* p = result.prefix.data();
  std::memcpy(p, "DR4KD1LE", 8);
  put(p + 8, n);
  put(p + 12, nodes(n));
  put(p + 16, leaf);
  put(p + 20, static_cast<uint32_t>(header + 4 * n));
  put(p + 24, source.footprint.center.ra);
  put(p + 32, source.footprint.center.dec);
  put(p + 40, source.footprint.radius);
  result.prefix.replace(48, 64, source.base_sha256);
  Hash hash;
  std::vector<int64_t> ids(n);
  for (uint32_t i = 0; i < n; ++i) {
    auto row = source.at(i);
    require(row.source_id >= 0, "Negative KD identifier");
    ids[i] = row.source_id;
    result.xyz[i] = detail::project_direction(row.position);
    char raw[24];
    put(raw, row.source_id);
    put(raw + 8, row.position.ra);
    put(raw + 16, row.position.dec);
    hash.update(raw, sizeof(raw));
  }
  std::sort(ids.begin(), ids.end());
  require(std::adjacent_find(ids.begin(), ids.end()) == ids.end(),
          "Duplicate KD identifier");
  result.prefix.replace(112, 64, boost::hash2::to_string(hash.result()));
  return result;
}

struct Box {
  Vector lo{2, 2, 2};
  Vector hi{-2, -2, -2};
  void add(const Vector& point) {
    for (size_t k = 0; k < 3; ++k) {
      lo[k] = std::min(lo[k], point[k]);
      hi[k] = std::max(hi[k], point[k]);
    }
  }
  size_t axis() const {
    size_t best = 0;
    for (size_t k = 1; k < 3; ++k) {
      if (hi[k] - lo[k] > hi[best] - lo[best]) {
        best = k;
      }
    }
    return best;
  }
};

struct Builder {
  const std::vector<Vector>& xyz;
  std::vector<uint32_t> order;
  char* tree;
  uint32_t next = 0;

  void split(uint32_t begin, uint32_t end) {
    auto* p = tree + stride * next++;
    Box box;
    for (uint32_t i = begin; i < end; ++i) {
      box.add(xyz[order[i]]);
    }
    put(p, begin);
    put(p + 4, end);
    for (size_t k = 0; k < 3; ++k) {
      put(p + 12 + 8 * k, box.lo[k]);
      put(p + 36 + 8 * k, box.hi[k]);
    }
    auto first = order.begin() + begin;
    auto last = order.begin() + end;
    if (end - begin <= leaf) {
      std::sort(first, last);
      put(p + 8, uint32_t{0});
      return;
    }
    const auto mid = begin + (end - begin) / 2;
    const auto k = box.axis();
    std::nth_element(
        first, order.begin() + mid, last, [&](uint32_t a, uint32_t b) {
          return xyz[a][k] == xyz[b][k] ? a < b : xyz[a][k] < xyz[b][k];
        });
    split(begin, mid);
    put(p + 8, next);
    split(mid, end);
  }
};

// Check canonical median partitions including equal-coordinate ties.
// The extrema carry original ordinals so validation stays linear.
struct Extrema {
  using Key = std::pair<double, uint32_t>;
  std::array<Key, 3> lo{}, hi{};
  void add(const Vector& point, uint32_t row, bool first) {
    for (size_t k = 0; k < 3; ++k) {
      const Key key{point[k], row};
      lo[k] = first ? key : std::min(lo[k], key);
      hi[k] = first ? key : std::max(hi[k], key);
    }
  }
};

struct Verifier {
  const std::vector<Vector>& xyz;
  const char* order;
  const char* tree;
  std::vector<bool> seen;
  uint32_t next = 0;

  Extrema inspect(uint32_t begin, uint32_t end) {
    const auto* p = tree + stride * next++;
    const auto right = load<uint32_t>(p + 8);
    require(load<uint32_t>(p) == begin and load<uint32_t>(p + 4) == end,
            "KD range");
    Extrema bounds{};
    if (end - begin <= leaf) {
      require(right == 0, "KD leaf");
      uint32_t last = 0;
      for (uint32_t i = begin; i < end; ++i) {
        const auto row = load<uint32_t>(order + 4 * i);
        require(
            row < xyz.size() and not seen[row] and (i == begin or last < row),
            "KD permutation");
        seen[row] = true;
        bounds.add(xyz[row], row, i == begin);
        last = row;
      }
    } else {
      const auto mid = begin + (end - begin) / 2;
      const auto left = inspect(begin, mid);
      require(right == next, "KD topology");
      const auto other = inspect(mid, end);
      Box box;
      for (size_t k = 0; k < 3; ++k) {
        bounds.lo[k] = std::min(left.lo[k], other.lo[k]);
        bounds.hi[k] = std::max(left.hi[k], other.hi[k]);
        box.lo[k] = bounds.lo[k].first;
        box.hi[k] = bounds.hi[k].first;
      }
      const auto axis = box.axis();
      require(left.hi[axis] < other.lo[axis], "KD partition");
    }
    for (size_t k = 0; k < 3; ++k) {
      require(load<double>(p + 12 + 8 * k) == bounds.lo[k].first and
                  load<double>(p + 36 + 8 * k) == bounds.hi[k].first,
              "KD bounds");
    }
    return bounds;
  }
};

std::shared_ptr<const char> verify(const fs::path& file,
                                   const Projection& projected,
                                   const std::string& pin,
                                   bool resident = false) {
  const auto n = static_cast<uint32_t>(projected.xyz.size());
  const auto size = header + 4 * n + stride * nodes(n);
  auto bytes =
      resident ? detail::resident_copy(file, size) : mapping(file, size);
  require(digest(bytes.get(), size) == pin, "KD checksum");
  require(std::string_view(bytes.get(), header) == projected.prefix,
          "KD source or version");
  if (n != 0) {
    const auto* order = bytes.get() + header;
    Verifier verifier{projected.xyz, order, order + 4 * n,
                      std::vector<bool>(n)};
    verifier.inspect(0, n);
  }
  return bytes;
}
}  // namespace

KdSource catalog_source(const fs::path& directory, const std::string& pin) {
  const Catalog catalog(directory, pin);
  const auto n = std::accumulate(catalog.shell_counts().begin(),
                                 catalog.shell_counts().end(), size_t{0});
  auto bytes = mapping(directory / "rows", n * 56);
  return {n, catalog.footprint(), pin, [bytes, n](size_t i) {
            if (i >= n) {
              throw std::out_of_range("KD base row");
            }
            const auto* p = bytes.get() + 56 * i;
            return KdRow{load<int64_t>(p),
                         {load<double>(p + 8), load<double>(p + 16)}};
          }};
}

std::string KdTree::build(const fs::path& directory, const KdSource& source) {
  auto projected = project(source);
  const auto n = static_cast<uint32_t>(source.count);
  std::string data = projected.prefix;
  data.resize(header + 4 * n + stride * nodes(n));
  Builder builder{projected.xyz, std::vector<uint32_t>(n),
                  data.data() + header + 4 * n};
  if (n != 0) {
    std::iota(builder.order.begin(), builder.order.end(), 0u);
    builder.split(0, n);
    for (uint32_t i = 0; i < n; ++i) {
      put(data.data() + header + 4 * i, builder.order[i]);
    }
  }
  const auto pin = digest(data.data(), data.size());
  require(fs::create_directory(directory), "KD destination exists");
  const auto pending = directory / "pending";
  std::ofstream out(pending, std::ios::binary);
  out.exceptions(std::ios::failbit | std::ios::badbit);
  out.write(data.data(), static_cast<std::streamsize>(data.size()));
  out.close();
  verify(pending, projected, pin);
  fs::rename(pending, directory / "tree");
  return pin;
}

KdTree::KdTree(const fs::path& directory, KdSource source,
               const std::string& pin, bool resident)
    : source_(std::move(source)),
      bytes_(verify(directory / "tree", project(source_), pin, resident)) {}

KdStats KdTree::candidates(Cone cone,
                           const std::function<bool(size_t)>& emit) const {
  validate(cone);
  KdStats stats{ConeIndex({}, source_.footprint).lookup(cone).coverage};
  if (source_.count == 0) {
    return stats;
  }
  const auto center = detail::project_direction(cone.center);
  const double radius = detail::cover_chord(cone.radius);
  const auto* order = bytes_.get() + header;
  const auto* tree = order + 4 * source_.count;
  std::array<uint32_t, 32> stack{};
  size_t top = 1;
  while (top != 0) {
    const auto node = stack[--top];
    ++stats.nodes;
    const auto* p = tree + stride * node;
    double distance = 0;
    for (size_t k = 0; k < 3; ++k) {
      const double delta =
          center[k] - std::clamp(center[k], load<double>(p + 12 + 8 * k),
                                 load<double>(p + 36 + 8 * k));
      distance += delta * delta;
    }
    if (distance > radius * radius) {
      continue;
    }
    const auto right = load<uint32_t>(p + 8);
    if (right != 0) {
      stack[top++] = right;
      stack[top++] = node + 1;
      continue;
    }
    const auto end = load<uint32_t>(p + 4);
    for (auto i = load<uint32_t>(p); i < end; ++i) {
      ++stats.candidates;
      if (not emit(load<uint32_t>(order + 4 * i))) {
        stats.cancelled = true;
        return stats;
      }
    }
  }
  return stats;
}

KdStats KdTree::visit(
    Cone cone, const std::function<bool(Match, Membership)>& emit) const {
  const detail::PreparedCone prepared(cone);
  size_t fallbacks = 0;
  auto stats = candidates(cone, [&](size_t i) {
    const auto row = source_.at(i);
    if (const auto fast = prepared.filter(row.position)) {
      return *fast == Membership::Outside or emit({row.source_id, i}, *fast);
    }
    const auto result = classify(row.position, cone);
    fallbacks += result.used_fallback;
    return result.membership == Membership::Outside or
           emit({row.source_id, i}, result.membership);
  });
  stats.fallbacks = fallbacks;
  return stats;
}
}  // namespace star_catalog
