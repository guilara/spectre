// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerMask.hpp"

namespace screen_tiles {
using Priority = std::array<uint8_t, 25>;
using Score = ray_tracing::screen::diffuse::Score;

/// Most significant byte first. No stored key array is needed for a scan.
Priority priority(const Score& score, uint64_t q);

/// Digits 0..24 select the cutoff. Digit 25 checks the installed decisions.
struct Round {
  uint64_t frame{}, generation{}, population{}, target{}, residual{}, matches{},
      digit{};
  Priority prefix{};
  bool operator==(const Round&) const = default;
  template <class P>
  void pup(P& p) {
    p | frame;
    p | generation;
    p | population;
    p | target;
    p | residual;
    p | matches;
    p | digit;
    p | prefix;
  }
};

struct Histogram {
  Round round{};
  std::array<uint64_t, 256> bins{};
  uint64_t contributors{}, examined{}, selected{}, decisions{}, fields{},
      missed_boundary{};
  template <class P>
  void pup(P& p) {
    p | round;
    p | bins;
    p | contributors;
    p | examined;
    p | selected;
    p | decisions;
    p | fields;
    p | missed_boundary;
  }
};

struct Combine {
  Histogram operator()(Histogram a, const Histogram& b) const;
};

/// Fixed-size controller state. Expected checksums are vetoes only.
struct Selection {
  Round round;
  std::optional<std::array<uint64_t, 2>> expected;
  bool complete = false;
  Selection(uint64_t frame, uint64_t generation, uint64_t population,
            uint64_t target, std::optional<std::array<uint64_t, 2>> veto = {});
  void accept(const Histogram& sum, size_t owners);
};

/// Scan the rectangle in local order. Only the final round allocates a mask.
Histogram scan(const Round& round, const OwnerMask::Layout& layout, size_t tile,
               std::span<const Score> scores, std::optional<OwnerMask>& mask);
}  // namespace screen_tiles
