// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include <string>
#include "SyntheticSky.hpp"
namespace stellar {
struct IndexReceipt {
  std::string descriptor, tree;
  size_t nodes{}, bytes{};
  Startup startup{};
  std::filesystem::path source{};
};
class SyntheticIndex {
 public:
  static IndexReceipt build(const std::filesystem::path& source,
                            const std::filesystem::path& output,
                            std::string_view manifest, std::string_view payload,
                            size_t available);
  static Spatial::Handle open(const std::filesystem::path&,
                              std::string_view descriptor,
                              std::string_view manifest,
                              std::string_view payload, size_t available,
                              IndexReceipt* receipt = nullptr);
  static size_t disk_required(size_t rows);
  // Small deterministic fixtures use the same codec with ordinal IDs.
  static IndexReceipt write(const Spatial&, const std::filesystem::path&,
                            const std::filesystem::path&, std::string_view,
                            std::string_view, size_t disk);
  static Spatial::Handle fixture(const std::filesystem::path&, std::string_view,
                                 std::span<const Source>);
};
}  // namespace stellar
