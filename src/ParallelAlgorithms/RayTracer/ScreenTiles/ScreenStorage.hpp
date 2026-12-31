// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <filesystem>
#include <hdf5.h>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"

namespace screen_tiles::image::detail {
void check(bool ok);
class Handle {
 public:
  Handle(hid_t value, herr_t (*release)(hid_t));
  Handle(const Handle&) = delete;
  Handle& operator=(const Handle&) = delete;
  ~Handle();
  void close();
  hid_t get() const { return value_; }

 private:
  hid_t value_;
  herr_t (*release_)(hid_t);
};

struct File {
  File(const std::filesystem::path& path, bool writing);
  Handle handle;
  bool writing;
};
/// Canonical little-endian bytes on supported hosts.
struct Hash {
  Id value = 14695981039346656037ULL;
  void append(const void* data, size_t bytes);
};
using Row = std::array<Id, 8>;
struct Index {
  std::vector<Row> rows;
  Id pixels = 0;
};
std::filesystem::path directory(const std::filesystem::path& root,
                                const Plan& plan);
std::filesystem::path pack(const std::filesystem::path& root, const Plan& plan,
                           Id node);
Index index(const Plan& plan, Id node);
Id identity(Plan& plan, File* file = nullptr);
void columns(File& file, const Plan& plan, const Row& row, Id total,
             const Tile& data, Tile* output);
Id checksum(const Tile& tile);
Receipt seal(File& file, Plan& plan, Id node, Index& entries,
             std::optional<Id> digest = {});
Receipt scan(const std::filesystem::path& root, Plan& plan, Id node,
             const Visitor& visit = {}, std::optional<Rectangle> crop = {},
             Integrity integrity = Integrity::Full,
             std::optional<Id> digest = {});
Id manifest(File& file, Plan& plan, std::vector<Receipt>& receipts);
void verify(const std::filesystem::path& root,
            const std::filesystem::path& path, Plan& plan,
            const Visitor& visit = {}, std::optional<Rectangle> crop = {},
            Integrity integrity = Integrity::Full);
}  // namespace screen_tiles::image::detail
