// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/ConeIndex.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <tuple>

namespace star_catalog {
namespace {
Coverage coverage(const Cone query, const std::optional<Cone>& footprint) {
  if (not footprint) {
    return Coverage::Unknown;
  }
  if (footprint->radius == 180) {
    return Coverage::Contained;
  }
  const double gap = footprint->radius - query.radius;
  if (gap < 0) {
    return Coverage::PartialOrOutside;
  }
  // Bound the rounded subtraction on both sides. A query exactly
  // concentric with the footprint also works for a zero gap.
  const double lower = std::nextafter(gap, 0.);
  const double upper = std::nextafter(gap, 180.);
  if (classify(query.center, {footprint->center, lower}).membership ==
      Membership::Inside) {
    return Coverage::Contained;
  }
  if (classify(query.center, {footprint->center, upper}).membership ==
      Membership::Outside) {
    return Coverage::PartialOrOutside;
  }
  return Coverage::Unknown;
}
}  // namespace

ConeIndex::ConeIndex(const std::vector<Observation>& rows,
                     std::optional<Cone> footprint)
    : footprint_(footprint) {
  if (footprint_) {
    validate(*footprint_);
  }
  if (rows.size() > max_rows) {
    throw std::length_error("Index row limit");
  }
  std::set<int64_t> ids;
  entries_.reserve(rows.size());
  for (const auto& row : rows) {
    validate({row.position, 0});
    if (row.source_id < 0 or not ids.insert(row.source_id).second) {
      throw std::invalid_argument("Invalid or repeated source ID");
    }
    entries_.push_back({row.position, {row.source_id, entries_.size()}});
  }
  std::sort(entries_.begin(), entries_.end(),
            [](const Entry& a, const Entry& b) {
              return std::tie(a.position.dec, a.match.source_id) <
                     std::tie(b.position.dec, b.match.source_id);
            });
}

Matches ConeIndex::lookup(const Cone cone, const bool force_fallback) const {
  const auto [low, high] = declination_bounds(cone);
  const auto first = std::lower_bound(
      entries_.begin(), entries_.end(), low,
      [](const Entry& e, double d) { return e.position.dec < d; });
  Matches result{};
  result.coverage = coverage(cone, footprint_);
  for (auto it = first; it != entries_.end() and it->position.dec <= high;
       ++it) {
    result.candidates.push_back(it->match);
    const auto decision = classify(it->position, cone, force_fallback);
    result.fallbacks += decision.used_fallback;
    if (decision.membership == Membership::Inside) {
      result.inside.push_back(it->match);
    }
    if (decision.membership == Membership::Unresolved) {
      result.unresolved.push_back(it->match);
    }
  }
  for (auto* list : {&result.candidates, &result.inside, &result.unresolved}) {
    std::sort(list->begin(), list->end(), [](const Match& a, const Match& b) {
      return a.source_id < b.source_id;
    });
  }
  return result;
}
}  // namespace star_catalog
