// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

#include "IO/StarCatalog/SphericalGeometry.hpp"

namespace star_catalog {
inline constexpr size_t max_rows = 32768;

/// Gaia DR4 base-v1 in receipt order. Null bits follow the nine archive
/// columns, least significant first. Rates in electrons/s (G, BP, RP).
struct Observation {
  int64_t source_id;
  Direction position;
  float magnitude;
  std::array<double, 3> flux;
  uint8_t g_origin;
  uint8_t colour_origin;
  uint16_t nulls;
};

namespace detail {
Observation decode_observation(std::string_view data, Cone footprint,
                               double low, double high);
}  // namespace detail

struct Observations {
  Cone footprint;
  std::string revision;
  std::vector<double> exclusive_limits;
  std::vector<size_t> shell_counts;
  std::vector<Observation> rows;
};

/// Verify a pinned v1 or ESA local v2 receipt against a stationary cache.
/// For v2 first verify the complete ESA manifest and use its stripe pins.
/// These attest local delivery only. No archive snapshot is implied.
/// Returns owned data or throws on any missing, malformed or unsupported
/// input. The acquisition footprint is independent of science queries.
Observations read_observations(const std::filesystem::path& receipt,
                               const std::filesystem::path& cache,
                               const std::string& expected_sha256);
}  // namespace star_catalog
