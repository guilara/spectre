// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "SyntheticIndex.hpp"
#include <algorithm>
#include <boost/hash2/sha2.hpp>
#include <chrono>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <utility>

namespace stellar {
namespace {
namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
void require(bool ok) {
  if (!ok)
    throw std::runtime_error("Invalid or incomplete synthetic KD product");
}
std::string hash(std::string_view s) {
  boost::hash2::sha2_256 h;
  h.update(s.data(), s.size());
  return boost::hash2::to_string(h.result());
}
std::string bytes(const fs::path& p, size_t limit) {
  require(fs::is_regular_file(fs::symlink_status(p)) && fs::canonical(p) == p);
  auto n = fs::file_size(p);
  require(n <= limit);
  std::string s(n, '\0');
  std::ifstream in(p, std::ios::binary);
  require(in.read(s.data(), n) && in.peek() == EOF);
  return s;
}
void store(const fs::path& path, std::string_view s) {
  std::ofstream out;
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out.open(path, std::ios::binary);
  out.write(s.data(), s.size());
  out.close();
}
void put(std::string& s, size_t x) {
  for (int k = 0; k < 4; ++k)
    s.push_back(static_cast<char>((x >> (8 * k)) & 255));
}
size_t ordinal(std::string_view s, size_t i) {
  size_t n = 0;
  for (size_t j = 0; j < 4; ++j)
    n |= size_t(static_cast<unsigned char>(s[144 + 4 * i + j])) << (8 * j);
  return n;
}
std::string header(size_t n, std::string_view m, std::string_view p) {
  require(n > 0 && n <= Spatial::rows && m.size() == 64 && p.size() == 64);
  std::string s = "SKD1INS1";
  put(s, n);
  put(s, 16);
  s += m;
  s += p;
  return s;
}
std::string descriptor(std::string_view path, std::string_view tree,
                       std::string_view m, std::string_view p) {
  require(!path.empty() && path.size() < 4096 &&
          path.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRS"
                                 "TUVWXYZ0123456789/._ -") == path.npos &&
          path.front() != '/');
  return "Format: SKD1INS1\nTree: tree.bin\nTreeSHA256: " + std::string(tree) +
         "\nManifestSHA256: " + std::string(m) +
         "\nPayloadSHA256: " + std::string(p) + "\nSource: \"" +
         std::string(path) + "\"\n";
}
struct Product {
  fs::path source;
  std::string tree;
};
Product inspect(const fs::path& file, std::string_view pin, std::string_view m,
                std::string_view p) {
  require(file.filename() == "SyntheticSky.yaml" && supported(m, p));
  const auto s = bytes(file, 8192);
  require(hash(s) == pin);
  const auto key = s.find("TreeSHA256: "), src = s.find("Source: \"");
  require(key != s.npos && src != s.npos && s.size() >= src + 11);
  auto tree = s.substr(key + 12, 64),
       path = s.substr(src + 9, s.size() - src - 11);
  require(s == descriptor(path, tree, m, p));
  return {(file.parent_path() / path).lexically_normal(), tree};
}
size_t verify(std::span<const Source> rows, size_t axis,
              Vector low = {-2, -2, -2}, Vector high = {2, 2, 2}) {
  auto valid = [&](const Source& row) {
    for (size_t k = 0; k < 3; ++k)
      require(row.direction[k] >= low[k] - 1.e-13 &&
              row.direction[k] <= high[k] + 1.e-13);
  };
  if (rows.size() <= 16) {
    for (auto& r : rows)
      valid(r);
    return 1;
  }
  const auto mid = rows.size() / 2;
  valid(rows[mid]);
  auto pivot = rows[mid].direction[axis];
  auto l = high, h = low;
  l[axis] = std::min(l[axis], pivot);
  h[axis] = std::max(h[axis], pivot);
  return 1 + verify(rows.first(mid), (axis + 1) % 3, low, l) +
         verify(rows.subspan(mid + 1), (axis + 1) % 3, h, high);
}
size_t restore(const fs::path& file, std::vector<Source>& rows,
               const std::string& tree, std::string_view m, std::string_view p,
               Startup& stats) {
  const auto start = Clock::now();
  const auto n = rows.size();
  auto data = bytes(file.parent_path() / "tree.bin", 144 + 4 * n);
  require(data.size() == 144 + 4 * n && hash(data) == tree &&
          data.starts_with(header(n, m, p)));
  std::vector<bool> used(n);
  for (size_t i = 0; i < n; ++i) {
    auto k = ordinal(data, i);
    require(k < n && !used[k]);
    used[k] = true;
  }
  for (size_t i = 0; i < n; ++i)
    if (used[i]) {
      auto saved = rows[i];
      auto j = i;
      while (true) {
        used[j] = false;
        auto k = ordinal(data, j);
        if (k == i)
          break;
        rows[j] = rows[k];
        j = k;
      }
      rows[j] = saved;
    }
  auto nodes = verify(rows, 0);
  stats.index_bytes = data.size();
  stats.index_seconds =
      std::chrono::duration<double>(Clock::now() - start).count();
  return nodes;
}
}  // namespace
size_t SyntheticIndex::disk_required(size_t n) {
  require(n <= Spatial::rows);
  return 4 * n + 144 + 16384;
}
IndexReceipt SyntheticIndex::write(const Spatial& sky, const fs::path& source,
                                   const fs::path& out, std::string_view m,
                                   std::string_view p, size_t disk) {
  const auto n = sky.data_.size();
  require(supported(m, p) && disk >= disk_required(n) && out.is_absolute() &&
          out == out.lexically_normal() &&
          fs::canonical(out.parent_path()) == out.parent_path() &&
          source.filename() == "manifest.json" &&
          fs::canonical(source) == source);
  auto path = source.lexically_relative(out).generic_string();
  require(path.starts_with("../") &&
          out.lexically_relative(source.parent_path()).begin()->string() ==
              "..");
  auto nodes = verify(sky.data_, 0);
  auto h = header(n, m, p);
  std::string data;
  data.reserve(144 + 4 * n);
  data = h;
  for (const auto& s : sky.data_) {
    Id key = s.id - (Id{1} << 63);
    if (key >= 20000000)
      key -= 17600000;
    require(key < n);
    put(data, key);
  }
  const auto digest = hash(data), doc = descriptor(path, digest, m, p);
  const auto size = data.size();
  require(fs::create_directory(out));
  store(out / "tree.pending", data);
  std::string().swap(data);
  {
    auto check = bytes(out / "tree.pending", size);
    require(hash(check) == digest && check.starts_with(h) &&
            check.size() == size);
    std::vector<bool> seen(n);
    for (size_t i = 0; i < n; ++i) {
      size_t j = ordinal(check, i);
      require(j < n && !seen[j]);
      seen[j] = true;
    }
  }
  fs::create_hard_link(out / "tree.pending", out / "tree.bin");
  fs::remove(out / "tree.pending");
  store(out / "descriptor.pending", doc);
  require(bytes(out / "descriptor.pending", 8192) == doc);
  fs::create_hard_link(out / "descriptor.pending", out / "SyntheticSky.yaml");
  fs::remove(out / "descriptor.pending");
  return {hash(doc), digest, nodes, size, sky.startup(), source};
}
IndexReceipt SyntheticIndex::build(const fs::path& src, const fs::path& out,
                                   std::string_view m, std::string_view p,
                                   size_t budget) {
  require(!fs::exists(out) && budget >= Spatial::persistent_budget);
  auto disk = fs::space(out.parent_path()).available;
  require(disk >= disk_required(Spatial::rows));
  return write(*Spatial::open(src, budget, m, p), src, out, m, p, disk);
}
Spatial::Handle SyntheticIndex::open(const fs::path& file, std::string_view pin,
                                     std::string_view m, std::string_view p,
                                     size_t budget, IndexReceipt* receipt) {
  require(budget >= Spatial::persistent_budget);
  auto product = inspect(file, pin, m, p);
  Startup stats{};
  auto data = Spatial::authenticate(product.source, m, p, stats);
  const auto nodes = restore(file, data, product.tree, m, p, stats);
  auto handle = Spatial::Handle(new Spatial(std::move(data), stats, true));
  if (receipt)
    *receipt = {std::string(pin),  product.tree,      nodes,
                stats.index_bytes, handle->startup(), product.source};
  return handle;
}
Spatial::Handle SyntheticIndex::fixture(const fs::path& file,
                                        std::string_view pin,
                                        std::span<const Source> rows) {
  require(rows.size() <= 100000);
  auto product = inspect(file, pin, manifest_pin, payload_pin);
  std::vector<Source> data(rows.begin(), rows.end());
  Startup stats;
  for (size_t i = 0; i < rows.size(); ++i)
    require(rows[i].id == (Id{1} << 63) + i);
  restore(file, data, product.tree, manifest_pin, payload_pin, stats);
  return Spatial::Handle(new Spatial(std::move(data), stats, true));
}
}  // namespace stellar
