// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

#include "IO/StarCatalog/ConeIndex.hpp"

namespace star_catalog {
/// Trusted external synthetic stripe plan. Each receipt remains base-v1.
struct Stripe {
  double lower;
  double upper;
  std::filesystem::path receipt;
  std::filesystem::path cache;
  std::string sha256;
};

struct BuildResult {
  std::string manifest_sha256;
  double verification_seconds;
  size_t peak_run_bytes;
  size_t peak_merge_inputs;
};

/// Publish to an absent directory. Pin the returned digest separately.
BuildResult build_catalog(const std::filesystem::path& destination,
                          std::vector<Stripe> stripes, size_t expected_count,
                          size_t block_rows, size_t fan_in);

struct QueryStats {
  Coverage coverage;
  size_t blocks;
  size_t candidates;
  size_t fallbacks;
};

/// Fully verify at open. Files must remain immutable for all visits.
class Catalog {
 public:
  Catalog(const std::filesystem::path& directory, const std::string& pin);
  /// Calls visitor in increasing ID order for inside and unresolved
  /// records. References expire when the callback returns.
  QueryStats visit(
      Cone cone,
      const std::function<void(const Observation&, Membership)>& visitor) const;
  /// Like visit, with the authenticated base ordinal. False stops traversal.
  QueryStats visit_indexed(
      Cone cone,
      const std::function<bool(size_t, const Observation&, Membership)>&
          visitor) const;
  Cone footprint() const { return footprint_; }
  const std::vector<size_t>& shell_counts() const { return counts_; }

 private:
  std::filesystem::path root_;
  Cone footprint_{};
  std::vector<size_t> counts_;
  size_t rows_{};
  size_t block_{};
};
}  // namespace star_catalog
