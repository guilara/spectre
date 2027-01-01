// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>

#include "IO/StarCatalog/ConeIndex.hpp"

namespace star_catalog {
struct KdRow {
  int64_t source_id;
  Direction position;
};

/// An authenticated immutable Gaia DR4 snapshot. The accessor must
/// remain valid, repeatable and thread-safe for the handle's lifetime.
struct KdSource {
  size_t count;
  Cone footprint;
  std::string base_sha256;
  std::function<KdRow(size_t)> at;
};

/// Verify and map the existing base without changing its row order.
KdSource catalog_source(const std::filesystem::path& directory,
                        const std::string& manifest_sha256);

struct KdStats {
  Coverage coverage;
  size_t nodes = 0;
  size_t candidates = 0;
  size_t fallbacks = 0;
  bool cancelled = false;
};

/// Optional immutable mapped sidecar. Build in an absent directory
/// and keep the returned digest independently of the index file.
class KdTree {
 public:
  static std::string build(const std::filesystem::path& directory,
                           const KdSource& source);
  KdTree(const std::filesystem::path& directory, KdSource source,
         const std::string& index_sha256, bool resident = false);
  /// Deterministic left-first traversal, distinct from Catalog ID order.
  /// Return false to cancel. Exceptions propagate. No retained callback.
  KdStats visit(Cone cone,
                const std::function<bool(Match, Membership)>& emit) const;
  /// Conservative leaf superset for diagnostics. Includes outside rows.
  KdStats candidates(Cone cone, const std::function<bool(size_t)>& emit) const;

 private:
  KdSource source_;
  std::shared_ptr<const char> bytes_;
};
}  // namespace star_catalog
