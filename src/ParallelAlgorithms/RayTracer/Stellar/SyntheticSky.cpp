// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "SyntheticSky.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <boost/hash2/sha2.hpp>
#include <chrono>
#include <cmath>
#include <fcntl.h>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <sys/stat.h>
#include <type_traits>
#include <unistd.h>

namespace stellar {
namespace {
using Hash = boost::hash2::sha2_256;
void require(bool test, const char* message) {
  if (!test)
    throw std::runtime_error(message);
}
struct File {
  int fd;
  explicit File(int handle) : fd(handle) {
    require(fd >= 0, "Cannot open synthetic input");
  }
  File(const File&) = delete;
  File& operator=(const File&) = delete;
  ~File() { ::close(fd); }
};
std::vector<unsigned char> read_file(int root, const std::string& name,
                                     size_t limit) {
  File file(openat(root, name.c_str(),
                   O_RDONLY | O_NOFOLLOW | O_CLOEXEC | O_NONBLOCK));
  struct stat info{};
  require(fstat(file.fd, &info) == 0 && S_ISREG(info.st_mode) &&
              info.st_size > 0 && static_cast<uintmax_t>(info.st_size) <= limit,
          "Invalid synthetic file size or type");
  std::vector<unsigned char> bytes(info.st_size);
  for (size_t n = 0; n < bytes.size();) {
    auto read_count = ::read(file.fd, bytes.data() + n, bytes.size() - n);
    require(read_count > 0, "Incomplete synthetic block");
    n += read_count;
  }
  unsigned char extra{};
  require(::read(file.fd, &extra, 1) == 0,
          "Synthetic file changed during read");
  return bytes;
}
std::string digest(const std::vector<unsigned char>& bytes) {
  Hash hash;
  hash.update(bytes.data(), bytes.size());
  return boost::hash2::to_string(hash.result());
}
template <class T>
T little(const unsigned char* data) {
  using Bits = std::conditional_t<sizeof(T) == 8, uint64_t, uint32_t>;
  Bits bits = 0;
  for (size_t i = 0; i < sizeof(T); ++i)
    bits |= Bits(data[i]) << (8 * i);
  return std::bit_cast<T>(bits);
}
Vector rotate(const std::array<Vector, 3>& basis, const Vector& p) {
  Vector v{};
  for (size_t i = 0; i < 3; ++i)
    for (size_t k = 0; k < 3; ++k)
      v[i] += basis[i][k] * p[k];
  return v;
}
Vector sky_direction(double longitude, double latitude, bool inertial_only) {
  constexpr std::array<Vector, 3> inertial{
      {{-0.9523387636784229, -0.29122349174800477, 0.09077310752393906},
       {0.2867768279650522, -0.7533288562984731, 0.5918231874557952},
       {-0.10397081387464338, 0.5896477864981214, 0.8009404208429676}}};
  constexpr double degree = std::numbers::pi / 180.;
  const double a = longitude * degree, b = latitude * degree;
  auto sky = rotate(inertial, {cos(a) * cos(b), sin(a) * cos(b), sin(b)});
  if (inertial_only)
    return sky;
  auto result = rotate(camera_a, sky);
  const double norm = std::hypot(result[0], result[1], result[2]);
  for (auto& v : result)
    v /= norm;
  return result;
}
// Accumulate only cap bounds in the first kernel traversal. No hidden
// longitude discontinuity or extrapolation beyond the actual query boxes.
struct Bounds {
  Vector low{2, 2, 2}, high{-2, -2, -2};
  static constexpr double pad = 1.e-12;
  bool include(const Vector& p, double r, const Sink&) {
    for (size_t k = 0; k < 3; ++k) {
      low[k] = std::min(low[k], p[k] - r - pad);
      high[k] = std::max(high[k], p[k] + r + pad);
    }
    return true;
  }
  bool contains(const Vector& p) const {
    for (size_t k = 0; k < 3; ++k)
      if (p[k] < low[k] || p[k] > high[k])
        return false;
    return true;
  }
};
Source decode_row(std::span<const unsigned char, 48>, size_t, bool);
std::vector<Source> load(const std::filesystem::path& path,
                         const Bounds& bounds, size_t capacity,
                         Statistics& stats, bool index = false,
                         std::string_view expected_manifest = manifest_pin,
                         std::string_view expected_payload = payload_pin) {
  ++stats.opens;
  require(path.is_absolute() && path.filename() == "manifest.json" &&
              path.native().find('\0') == std::string::npos,
          "Expected absolute full synthetic manifest path");
  constexpr int flags = O_DIRECTORY | O_RDONLY | O_NOFOLLOW | O_CLOEXEC;
  File dir(::open("/", flags));
  for (const auto& part : path.parent_path().relative_path()) {
    require(part != ".." && part != ".", "Noncanonical synthetic path");
    File next(openat(dir.fd, part.c_str(), flags));
    std::swap(next.fd, dir.fd);
  }
  const auto metadata = read_file(dir.fd, "manifest.json", 1048576);
  require(digest(metadata) == expected_manifest, "Wrong synthetic manifest");
  const auto seal = read_file(dir.fd, "manifest.complete", 65);
  stats.metadata_bytes += metadata.size() + seal.size();
  stats.files += 2;
  require(std::string(seal.begin(), seal.end()) ==
              std::string(expected_manifest) + "\n",
          "Unsealed synthetic product");
  // Only the byte-exact externally pinned canonical JSON is accepted.
  // File names are generated locally and never taken from JSON paths.
  std::string_view json(reinterpret_cast<const char*>(metadata.data()),
                        metadata.size());
  Hash payload;
  std::vector<Source> sources;
  sources.reserve(capacity);
  for (size_t block = 0; block < 200; ++block) {
    const auto name = std::to_string(1000 + block).substr(1) + ".bin";
    const auto data = read_file(dir.fd, name, 4800000);
    ++stats.files;
    require(data.size() == 4800000, "Short synthetic block");
    const auto entry = json.find("\"file\": \"" + name + "\"");
    require(entry != json.npos, "Missing synthetic record");
    json.remove_prefix(entry);
    const auto key = json.find("\"sha\": \"");
    require(key < json.find('}') && json.substr(key + 8, 64) == digest(data),
            "Damaged synthetic block");
    payload.update(data.data(), data.size());
    stats.bytes += data.size();
    for (size_t pos = 0; pos < data.size(); pos += 48) {
      auto s =
          decode_row(std::span<const unsigned char, 48>(data.data() + pos, 48),
                     stats.rows++, index);
      if (index || bounds.contains(s.direction)) {
        require(sources.size() < capacity,
                "Synthetic candidate capacity exhausted");
        sources.push_back(s);
      }
    }
  }
  require(boost::hash2::to_string(payload.result()) == expected_payload,
          "Wrong synthetic payload");
  ++stats.authentications;
  ++stats.passes;
  stats.candidates = sources.size();
  return sources;
}
Source decode_row(std::span<const unsigned char, 48> row, size_t index,
                  bool index_only) {
  constexpr std::array<size_t, 10> ends{2400000,  2700000,  2840000,  2900000,
                                        3000000,  10500000, 14000000, 16000000,
                                        19000000, 20000000};
  constexpr std::array<unsigned, 10> codes{0, 6, 7, 8, 9, 1, 2, 3, 4, 5};
  const auto id = little<Id>(row.data());
  const auto expected = (Id{1} << 63) + index +
                        (index >= 2400000 && index < 3000000 ? 17600000 : 0);
  require(
      index < ends.back() && id == expected &&
          row[24] == codes[std::upper_bound(ends.begin(), ends.end(), index) -
                           ends.begin()],
      "Wrong synthetic identity");
  const double lon = little<double>(&row[8]), lat = little<double>(&row[16]);
  const unsigned temperature = row[26] + 256u * row[27];
  const double extinction = little<float>(&row[28]),
               luminosity = little<float>(&row[32]);
  require(std::abs(lon) <= 180 && std::abs(lat) <= 90 && row[25] <= 4 &&
              temperature >= 3200 && temperature <= 30000 &&
              temperature % 50 == 0 && extinction >= 0 && extinction <= 4 &&
              std::isfinite(luminosity) && luminosity > 0,
          "Invalid synthetic photometry or position");
  Vector xyz{};
  for (size_t k = 0; k < 3; ++k) {
    xyz[k] = little<float>(&row[36 + 4 * k]);
    require(xyz[k] > 0 && std::isfinite(xyz[k]), "Invalid synthetic XYZ");
  }
  require(xyz[1] <= luminosity * 1.000001, "Invalid synthetic attenuation");
  return {id, sky_direction(lon, lat, index_only), xyz};
}
}  // namespace
Source decode_synthetic(std::span<const unsigned char, 48> row, size_t index) {
  return decode_row(row, index, false);
}
Spatial::Handle Spatial::open(const std::filesystem::path& path,
                              size_t available, std::string_view manifest,
                              std::string_view payload) {
  require(supported(manifest, payload), "Unsupported synthetic identity");
  require(available >= startup_budget, "Insufficient catalogue budget");
  Startup stats{};
  auto input = authenticate(path, manifest, payload, stats);
  return Handle(new Spatial(std::move(input), stats));
}
std::vector<Source> Spatial::authenticate(const std::filesystem::path& path,
                                          std::string_view manifest,
                                          std::string_view payload,
                                          Startup& stats) {
  auto start = std::chrono::steady_clock::now();
  auto data = load(path, Bounds{}, rows, stats.input, true, manifest, payload);
  stats.load_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
          .count();
  require(data.size() == rows, "Incomplete index");
  return data;
}
void verify_synthetic(const std::filesystem::path& path) {
  Statistics stats{};
  load(path, Bounds{}, 0, stats);
}
Frame render_synthetic(const std::filesystem::path& path,
                       const Settings& settings, const std::vector<Site>& sites,
                       const std::vector<Cell>& cells, size_t capacity,
                       const std::function<void(const Image&)>& observe) {
  require(capacity <= 100000 && capacity <= settings.max_candidates,
          "Invalid synthetic source capacity");
  Bounds bounds;
  render(settings, sites, cells,
         [&](const auto& p, double r, const Sink& sink) {
           return bounds.include(p, r, sink);
         });
  Statistics stats{};
  auto sources = load(path, bounds, capacity, stats);
  const auto compare = [](const Source& a, const Source& b) {
    return a.direction[0] < b.direction[0];
  };
  std::sort(sources.begin(), sources.end(), compare);
  std::vector<const Source*> hits;
  hits.reserve(capacity);
  auto light = render(
      settings, sites, cells,
      [&](const Vector& p, double r, const Sink& sink) {
        ++stats.queries;
        hits.clear();
        const double radius = r + Bounds::pad;
        auto first = std::lower_bound(
            sources.begin(), sources.end(), p[0] - radius,
            [](const Source& a, double x) { return a.direction[0] < x; });
        for (; first != sources.end() && first->direction[0] <= p[0] + radius;
             ++first) {
          if (std::abs(first->direction[1] - p[1]) <= radius &&
              std::abs(first->direction[2] - p[2]) <= radius)
            hits.push_back(&*first);
        }
        std::sort(hits.begin(), hits.end(),
                  [](auto a, auto b) { return a->id < b->id; });
        for (const auto* hit : hits)
          sink(*hit);
        stats.delivered += hits.size();
        return true;
      },
      observe);
  return {std::move(light), stats};
}
}  // namespace stellar
