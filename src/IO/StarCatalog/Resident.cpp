// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "IO/StarCatalog/Resident.hpp"
#include <boost/hash2/sha2.hpp>
#include <boost/json.hpp>
#include <fstream>
#include <sstream>
#include "IO/StarCatalog/CatalogIo.hpp"
namespace star_catalog {
namespace {
namespace fs = std::filesystem;
void require(bool ok) {
  if (!ok)
    throw std::invalid_argument("Invalid resident Gaia release or capacity");
}
constexpr auto response_pin =
    "21e8d7dd679933b595165bbf82de9557f9ef90b1777c11dab2ef8c1fc6039d8d";
std::string digest(const fs::path& file) {
  require(fs::canonical(file) == file && fs::is_regular_file(file) &&
          fs::file_size(file) <= 1120000000);
  std::ifstream in(file, std::ios::binary);
  boost::hash2::sha2_256 hash;
  std::array<char, 65536> buffer{};
  while (in.read(buffer.data(), buffer.size()) || in.gcount())
    hash.update(buffer.data(), in.gcount());
  require(in.eof() && !in.bad());
  return boost::hash2::to_string(hash.result());
}
std::vector<Component> release(const fs::path& file, const std::string& pin,
                               bool full) {
  const bool all =
      pin == "b1115232830a16a4937c16bc23e62b945c3462215bdec3449c8a0bc98b6a05ee";
  require(
      all ||
      pin ==
          "4fa44f0ea1e5c2a24b258682e1858a678926a232cdcc15e0714157c8fed19a68");
  require(file.filename() == (all ? "AllSky.yaml" : "LMC.yaml") &&
          fs::canonical(file) == file);
  auto root = file.parent_path();
  auto list = root / "Checksums" / (file.stem().string() + ".sha256");
  require(fs::canonical(list) == list);
  auto bytes = detail::read_file(list);
  require(detail::hash(bytes) == pin);
  std::istringstream lines(bytes);
  std::string expected;
  for (std::string line; std::getline(lines, line);) {
    auto path = root / line.substr(66);
    if (path == file)
      expected = line.substr(0, 64);
    else if (full)
      require(digest(path) == line.substr(0, 64));
  }
  auto doc = detail::read_file(file);
  require(doc.size() < 16384 && detail::hash(doc) == expected);
  // The pinned inventories fix the entire schema and coverage, including
  // the unfiltered closed 12 degree Original and complementary Exterior.
  auto json = boost::json::parse(doc);
  auto& entries = json.at("populations").as_array();
  require(entries.size() == (all ? 2 : 1) &&
          json.at("response").at(1).as_string() == response_pin);
  std::vector<Component> result;
  for (auto& e : entries) {
    auto product = [&](const char* key) {
      auto& pair = e.at(key).as_array();
      return PinnedDirectory{(root / pair[0].as_string().c_str()).parent_path(),
                             pair[1].as_string().c_str()};
    };
    size_t n = e.at("rows").to_number<size_t>();
    require(n == (result.empty() ? 19474958 : 20000000));
    result.push_back({product("base"), product("index"), product("fits"), n});
  }
  return result;
}
}  // namespace
size_t Resident::required(size_t a, size_t b) {
  static_assert(sizeof(Fit) == 16);
  require(a > 0 && a <= 20000000 && b <= 20000000);
  // Bound DR4KD1LE by 16 bytes per record plus header and final leaves.
  // Validation includes the transient file mapping, projection and IDs.
  return (a + b) * 88 + (b ? 2 : 1) * 4096 + 188404608 + std::max(a, b) * 64 +
         (256UL << 20);
}
size_t Resident::inspect(const fs::path& file, const std::string& pin) {
  auto parts = release(file, pin, false);
  return required(parts[0].count, parts.size() == 2 ? parts[1].count : 0);
}
Resident Resident::open(const fs::path& file, const std::string& pin,
                        size_t budget) {
  require(budget >= inspect(file, pin));
  return Resident(release(file, pin, true),
                  file.parent_path() / "Response/local.bin", budget);
}
Resident::Resident(const std::vector<Component>& parts,
                   const fs::path& response, size_t budget) {
  require((parts.size() == 1 || parts.size() == 2) &&
          budget >=
              required(parts[0].count, parts.size() == 2 ? parts[1].count : 0));
  for (auto& c : parts) {
    require(c.count > 0);
    populations_.push_back(
        Lookup::resident(c.base, c.index, {c.fits, FitModel::D1}, c.count));
  }
  if (parts.size() == 2) {
    size_t j = 0;
    for (size_t i = 0; i < parts[0].count; ++i) {
      auto id = population(0).at(i).observation.source_id;
      while (j < parts[1].count &&
             population(1).at(j).observation.source_id < id)
        ++j;
      require(j == parts[1].count ||
              population(1).at(j).observation.source_id != id);
    }
  }
  response_.emplace(FitModel::D1, response, response_pin, true);
}
bool Resident::visit(
    Cone cone, size_t capacity,
    const std::function<bool(size_t, const Star&)>& emit) const {
  for (size_t i = 0; i < populations_.size(); ++i) {
    auto stats = population(i).visit(cone, [&](const Star& row) {
      require(capacity > 0);
      --capacity;
      return emit(i, row);
    });
    require(stats.product_reads == 0 && stats.product_bytes == 0);
    if (stats.cancelled)
      return false;
  }
  return true;
}
}  // namespace star_catalog
