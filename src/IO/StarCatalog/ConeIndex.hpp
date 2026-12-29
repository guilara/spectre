// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "IO/StarCatalog/ReadObservations.hpp"

namespace star_catalog {
enum class Coverage { Contained, PartialOrOutside, Unknown };
struct Match {
  int64_t source_id;
  size_t original_row;
  bool operator==(const Match&) const = default;
};

struct Matches {
  Coverage coverage;
  std::vector<Match> candidates;
  std::vector<Match> inside;
  std::vector<Match> unresolved;
  size_t fallbacks = 0;
};

/// Immutable declination index. Owns only positions, IDs and original
/// ordinals. Each result owns its lists in exact numeric source-ID order.
/// Coverage describes geometric footprint containment only.
class ConeIndex {
 public:
  explicit ConeIndex(const std::vector<Observation>& rows,
                     std::optional<Cone> footprint = std::nullopt);
  Matches lookup(Cone cone, bool force_fallback = false) const;

 private:
  struct Entry {
    Direction position;
    Match match;
  };
  std::vector<Entry> entries_;
  std::optional<Cone> footprint_;
};
}  // namespace star_catalog
