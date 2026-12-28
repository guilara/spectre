// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <string>

namespace screen_tiles {
/// A limit on distinct ordinary attempts. Legacy reserves every candidate.
struct DirectBudget {
  enum class Kind { Legacy, Absolute, Fraction };
  Kind kind = Kind::Legacy;
  size_t value = 0;
  size_t denominator = 1;
  bool operator==(const DirectBudget&) const = default;
  static DirectBudget parse(const std::string& text);
  size_t limit(size_t population) const;
  void check_request(size_t population, size_t requested) const;
};
}  // namespace screen_tiles
