// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace screen_tiles::checkpoint {
/// One controller per execution. Call only at validated global joins.
/// The caller supplies elapsed monotonic seconds, including persistence.
class Deadline {
 public:
  enum class Gate { Start, Centers, Selected, Rays, Closed };
  enum class Action { Proceed, StopCenters, StopRays, Refuse, LostRays };
  enum class Source { Fresh, Centers, Rays };

  using Seconds = std::array<double, 8>;
  static Seconds parse(const std::string& yaml);

  Deadline(const Seconds& seconds, Source source, size_t generation)
      : source_(source), generation_(generation), seconds_(seconds) {
    for (const double value : seconds_)
      if (!std::isfinite(value) || value <= 0. || value > 4294967295.)
        throw std::invalid_argument("Expected finite positive deadline times");
  }

  double remaining(double elapsed) const { return seconds_[0] - elapsed; }
  double reserve() const { return seconds_[1]; }

  Action decide(Gate gate, size_t generation, double elapsed) {
    if (gate != next_ || gate == Gate::Closed || generation != generation_ ||
        !std::isfinite(elapsed) || elapsed < last_)
      throw std::logic_error("Stale deadline decision");
    last_ = elapsed;
    next_ = Gate::Closed;
    const auto [budget, margin, centers, parent, select, rays, child, image] =
        seconds_;
    const double available = budget - elapsed - margin;
    const bool restoring = source_ == Source::Rays;
    const double through_rays = rays + (restoring ? image : child);
    const auto insufficient =
        source_ == Source::Fresh ? Action::StopCenters : Action::Refuse;
    switch (gate) {
      case Gate::Start:
        if (available <
            centers +
                (source_ == Source::Fresh ? parent : select + through_rays))
          return Action::Refuse;
        next_ = Gate::Centers;
        break;
      case Gate::Centers:
        if (available < select + through_rays)
          return insufficient;
        next_ = Gate::Selected;
        break;
      case Gate::Selected:
        if (available < through_rays)
          return insufficient;
        next_ = Gate::Rays;
        break;
      case Gate::Rays:
        if (available < image) {
          if (restoring)
            return Action::Refuse;
          return available >= child ? Action::StopRays : Action::LostRays;
        }
        break;
      case Gate::Closed:
      default:
        throw std::logic_error("Closed deadline");
    }
    return Action::Proceed;
  }

 private:
  Source source_;
  size_t generation_;
  Seconds seconds_{};
  Gate next_ = Gate::Start;
  double last_ = 0.;
};
}  // namespace screen_tiles::checkpoint
