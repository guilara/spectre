// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <algorithm>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace screen_tiles::retention {
enum Field : uint64_t { Beam = 1, Refinement = 2, Endpoints = 4 };

struct Period {
  uint64_t interval, offset;
};

/// Constructed once on the input side. Only global IDs enter selection.
class Rule {
 public:
  Rule(const std::vector<std::string>& fields, std::optional<Period> every,
       std::optional<std::vector<uint64_t>> frames)
      : every_(every) {
    for (const auto& name : fields) {
      if (name == "Beam")
        mask_ |= Beam;
      else if (name == "Refinement")
        mask_ |= Refinement;
      else if (name == "Endpoints")
        mask_ |= Endpoints;
      else
        throw std::invalid_argument("Unknown Diagnostics field " + name);
    }
    if (!mask_ || (!every && !frames))
      throw std::invalid_argument(
          "Diagnostics requires Fields and Every or Frames");
    if (every && !every->interval)
      throw std::invalid_argument("Every.Interval must be positive");
    if (frames) {
      ids_.swap(*frames);
      std::sort(ids_.begin(), ids_.end());
      if (ids_.empty() ||
          std::adjacent_find(ids_.begin(), ids_.end()) != ids_.end())
        throw std::invalid_argument("Frames must be nonempty with unique IDs");
    }
  }
  const std::vector<uint64_t>& ids() const { return ids_; }
  uint64_t resolve(uint64_t id) const {
    if (every_ && id >= every_->offset &&
        (id - every_->offset) % every_->interval == 0)
      return mask_;
    return std::binary_search(ids_.begin(), ids_.end(), id) ? mask_ : 0;
  }

 private:
  uint64_t mask_ = 0;
  std::optional<Period> every_;
  std::vector<uint64_t> ids_{};
};

struct Policy {
  std::vector<Rule> rules{};
  uint64_t resolve(uint64_t id) const {
    uint64_t mask = 0;
    for (const auto& rule : rules)
      mask |= rule.resolve(id);
    return mask;
  }
};

inline uint64_t add(uint64_t a, uint64_t b) {
  if (b > std::numeric_limits<uint64_t>::max() - a)
    throw std::overflow_error("Retention byte sum overflow");
  return a + b;
}
inline uint64_t multiply(uint64_t a, uint64_t b) {
  if (a && b > std::numeric_limits<uint64_t>::max() / a)
    throw std::overflow_error("Retention byte product overflow");
  return a * b;
}
struct Estimate {
  uint64_t image, choices, beam, refinement, endpoints;
  uint64_t total() const {
    return add(add(image, choices), add(add(beam, refinement), endpoints));
  }
};
inline Estimate estimate(uint64_t mask, uint64_t width, uint64_t height,
                         uint64_t centers, uint64_t keys, uint64_t direct,
                         uint64_t channels = 8) {
  return {multiply(add(50, multiply(8, channels)), multiply(width, height)),
          centers, mask & Beam ? multiply(120, centers) : 0,
          mask & Refinement ? multiply(25, keys) : 0,
          mask & Endpoints ? multiply(136, add(centers, direct)) : 0};
}
}  // namespace screen_tiles::retention
