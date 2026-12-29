// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Photometry.hpp"

#include <algorithm>
#include <boost/crc.hpp>
#include <cfenv>
#include <cmath>
#include <iterator>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace star_catalog {
namespace {
bool usable(const Observation& row, const size_t i) {
  return (row.nulls & (16u << i)) == 0 and std::isfinite(row.flux[i]) and
         row.flux[i] > 0;
}

double corrected_excess(const double g, const double bp, const double rp) {
  // Archive v3.4 Vega zero points, independent of model passbands.
  const double x =
      std::clamp(-2.5 * std::log10(bp / rp) + 25.3313 - 24.7747, -0.5, 6.);
  const double baseline =
      x <= 3.5
          ? (((-0.00128923966 * x - 0.000260736309) * x + 0.0498526892) * x +
             0.0271248296) *
                    x +
                1.23624948
          : (-0.015321080796383049 * x + 0.27303299315310786) * x +
                0.9693039928500836;
  return (bp + rp) / g - baseline;
}
}  // namespace

double g_rate(const Observation& row) {
  if (usable(row, 0)) {
    return row.flux[0];
  }
  if ((row.nulls & 16) != 0 and (row.nulls & 8) == 0 and
      std::isfinite(row.magnitude)) {
    const double g = std::pow(10., 0.4 * (25.623715 - row.magnitude));
    if (g > 0 and std::isfinite(g)) {
      return g;
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

void detail::set_excess(Fit& result, const double excess) {
  if (excess >= 0.1) {
    result.flags |= 4;
  }
  result.excess = static_cast<int16_t>(
      std::clamp(std::nearbyint(excess * 1000.), -32767., 32767.));
}

void detail::set_solution(Fit& result, const uint16_t shape,
                          const double amplitude_log, const double rms) {
  result.log_amplitude = static_cast<float>(amplitude_log);
  result.shape = shape;
  result.residual =
      static_cast<uint16_t>(std::min(65534., std::nearbyint(rms * 10000.)));
  result.flags |= (rms > 0.01 ? 1 : 0) | (shape % 31 == 30 ? 2 : 0);
  result.status = (result.flags & 3) != 0 ? 2 : 1;
}

Photometry::Photometry(std::vector<Rates> grid) : grid_(std::move(grid)) {
  if (grid_.empty() or grid_.size() > 59024 or grid_.size() % 31 != 0 or
      std::fegetround() != FE_TONEAREST) {
    throw std::invalid_argument("Invalid photometry grid or rounding");
  }
  for (const auto& rates : grid_) {
    for (const double value : rates) {
      if (not(std::abs(value) <= 1000.)) {
        throw std::invalid_argument("Invalid unit log rate");
      }
    }
  }
  order_.resize(grid_.size());
  std::iota(order_.begin(), order_.end(), size_t{0});
  std::sort(order_.begin(), order_.end(), [this](size_t a, size_t b) {
    return grid_[a][0] - grid_[a][1] < grid_[b][0] - grid_[b][1];
  });
}

Fit Photometry::fit(const Observation& row) const {
  Fit result{};
  boost::crc_32_type crc;
  for (size_t i = 0; i < 8; ++i) {
    crc.process_byte(static_cast<unsigned char>(
        static_cast<uint64_t>(row.source_id) >> (8 * i)));
  }
  result.id_check = crc.checksum();
  const bool bp = usable(row, 1);
  const bool rp = usable(row, 2);
  result.flags = (row.g_origin != 1 or row.colour_origin > 1 ? 8 : 0) |
                 (bp ? 0 : 32) | (rp ? 0 : 64);
  const double g = g_rate(row);
  if (not std::isfinite(g)) {
    result.flags |= 128;
    return result;
  }
  if ((row.nulls & 16) != 0) {
    result.flags |= 16;
  }
  if (not(bp and rp)) {
    result.status = bp or rp ? 3 : 4;
    return result;
  }
  if ((row.nulls & 16) == 0) {
    detail::set_excess(result, corrected_excess(g, row.flux[1], row.flux[2]));
  }
  const Rates logs{std::log(g), std::log(row.flux[1]), std::log(row.flux[2])};
  const double color = logs[0] - logs[1];
  double best = std::numeric_limits<double>::infinity();
  size_t winner = grid_.size();
  double amplitude = 0.;
  // Search outwards on both sides of the measured G-BP log ratio.
  auto middle = std::lower_bound(
      order_.begin(), order_.end(), color,
      [this](size_t s, double c) { return grid_[s][0] - grid_[s][1] < c; });
  const auto scan = [&](auto first, auto last) {
    for (; first != last; ++first) {
      const size_t s = *first;
      const auto& p = grid_[s];
      // (x-y)^2 <= 2(x^2+y^2) also after centering. Allow slack
      // for projection roundoff, never for comparing final scores.
      const double delta = color - (p[0] - p[1]);
      if (0.5 * delta * delta > best + 1.e-10 * (1. + best)) {
        break;
      }
      double x = logs[0] - p[0], y = logs[1] - p[1], z = logs[2] - p[2];
      const double a = (x + y + z) / 3.;
      x -= a;
      y -= a;
      z -= a;
      const double score =
          x * x + y * y + z * z + 1.e-6 * (static_cast<double>(s % 31) / 10.);
      if (score < best or (score == best and s < winner)) {
        best = score;
        winner = s;
        amplitude = a;
      }
    }
  };
  scan(middle, order_.end());
  scan(std::make_reverse_iterator(middle), order_.rend());
  if (winner == grid_.size()) {
    result.flags |= 128;
    return result;
  }
  detail::set_solution(result, static_cast<uint16_t>(winner), amplitude,
                       std::sqrt(best / 3.));
  return result;
}
}  // namespace star_catalog
