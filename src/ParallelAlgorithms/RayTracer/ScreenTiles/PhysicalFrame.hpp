// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <pup.h>
#include <string>

#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"

namespace screen_tiles {
struct Config;
enum class Operation { Validate, Synthetic, Replay, Render };

/// Resolved PhysicalFrame v1. No observer construction history or solver state.
struct PhysicalFrame {
  ray_tracing::ObserverState event{};
  double mass = 1., spin = 0., target = 100., duration = 220., energy = 5.,
         escape = 0., absolute = 1.e-9, relative = 1.e-9;
  size_t trials = 12000, queries = 90000, roots = 150000;
  size_t width = 256, height = 128;
  double horizontal = 0.;
  bool margin = false;
  size_t eligible = 0;
  size_t centers() const {
    return margin ? (width + 4) * (height + 4) : width * height;
  }
  size_t keys() const {
    return horizontal != 0. ? eligible : 8 * width * height;
  }
  uint64_t trajectory() const;
  uint64_t sampling() const;
  uint64_t decision(size_t count) const;
  void pup(PUP::er& p);
};

struct ImageOptions {
  std::string directory, run, camera, sequence;
  size_t frame = 0, slots = 1;
  std::optional<double> proper_time{};
  std::string clock_origin{};
  bool operator==(const ImageOptions&) const = default;
  void pup(PUP::er& p);
};
struct Snapshot {
  std::shared_ptr<const PhysicalFrame> frame{};
  Operation operation = Operation::Validate;
  size_t batch = 1, planning_workers = 0, archive_token = 0;
  bool compact = false;
  bool quiet = false;
  template <typename Format>
  void comparison_log(Format&& format) const {
    if (!quiet)
      format();
  }
  size_t region = 0, attempt = 1, recover = 0;
  std::optional<ImageOptions> image{};
  bool operator==(const Snapshot& other) const;
  void pup(PUP::er& p);
};

/// Coordinate velocity for an instantaneous circular equatorial snapshot.
std::array<double, 3> orbit_velocity(const PhysicalFrame& f, bool prograde);
void orient(PhysicalFrame& f, const std::array<double, 3>& focus,
            const std::array<double, 3>& up,
            const std::array<double, 3>& velocity);
/// Validate the event and representative launches without evolving any member.
void validate_physical(const Config& config);
void check_outputs(const Config& config);
}  // namespace screen_tiles
