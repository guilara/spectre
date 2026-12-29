// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "IO/StarCatalog/ReadObservations.hpp"

namespace star_catalog {
/// Gaia development v2 fields. Only status 1 passes the unity domain
/// gates. Status 2 requires explicit preview consent.
struct Fit {
  float log_amplitude = std::numeric_limits<float>::quiet_NaN();
  uint16_t shape = 65535;
  uint8_t status = 0;
  uint8_t flags = 0;
  uint16_t residual = 65535;
  int16_t excess = -32768;
  uint32_t id_check = 0;
};

/// Independent of colour availability. Returns NaN for unusable G.
double g_rate(const Observation& row);

class Photometry {
 public:
  using Rates = std::array<double, 3>;
  /// Natural log unit rates in G, BP, RP order, 31 A0 per template.
  explicit Photometry(std::vector<Rates> grid);
  Fit fit(const Observation& row) const;

 private:
  std::vector<Rates> grid_;
  std::vector<size_t> order_;
};

namespace detail {
void set_solution(Fit& result, uint16_t shape, double amplitude_log,
                  double rms);
void set_excess(Fit& result, double excess);
}  // namespace detail
}  // namespace star_catalog
