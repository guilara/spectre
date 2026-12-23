// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace beam_error {
using State = std::array<double, 21>;
using Pair = std::array<double, 2>;
using Groups = std::array<Pair, 6>;
constexpr size_t group(size_t i) {
  return (i < 7 ? 0u : 3u) + (i % 7 < 3 ? 0u : (i % 7 < 6 ? 1u : 2u));
}
struct Settings {
  State a{}, r{};
  explicit Settings(const Groups& input) {
    for (size_t i = 0; i < 21; ++i) {
      const auto& pair = input[group(i)];
      a[i] = pair[0];
      r[i] = pair[1];
      if (not(a[i] > 0 and r[i] >= 0 and std::isfinite(a[i] + 0.) and
              std::isfinite(r[i]))) {
        throw std::invalid_argument("Invalid beam tolerances");
      }
    }
  }
  Settings(Pair geo, Pair beam)
      : Settings(Groups{geo, geo, geo, beam, beam, beam}) {}
  explicit Settings(Pair both) : Settings(both, both) {}
};
struct Record {
  // Counters, winning components, then power-of-two histograms.
  std::array<double, 32> counts{};
  State winners{};
  std::array<std::array<double, 65>, 10> hist{};
  void add(const State& e, double step) {
    std::array<double, 10> m{};
    for (size_t i = 0; i < 21; ++i) {
      m[group(i)] = std::max(m[group(i)], e[i]);
    }
    double g = m[6] = std::max({m[0], m[1], m[2]});
    double b = m[7] = std::max({m[3], m[4], m[5]});
    m[8] = b ? g / b : 0;
    m[9] = std::abs(step);
    for (size_t i = 0; i < m.size(); ++i) {
      const int bin = m[i] == 0 ? 0 : std::clamp(std::ilogb(m[i]) + 49, 1, 64);
      ++hist[i][static_cast<size_t>(bin)];
    }
    auto& c = counts;
    ++c[0];
    ++winners[static_cast<size_t>(std::max_element(e.begin(), e.end()) -
                                  e.begin())];
    c[1] += std::count(e.begin(), e.end(), std::max(g, b)) > 1;
    c[2] += g == b;
    c[3] += g == 0;
    c[4] += b == 0;
    c[5] += g > 1 and b <= 1;
    c[6] += g <= 1 and b > 1;
    c[7] += g > 1 and b > 1;
    c[8] += b > g;
    if (b > g) {
      c[9] += m[8] <= .01;
      c[10] += m[8] <= .1;
      c[11] += m[8] <= .5;
      c[12] += m[8] >= .9;
    }
    c[13] += std::min(g, b) >= .9;
    c[14] += std::max(g, b) > 1 and std::max({m[0], m[1], m[3], m[4]}) <= 1;
    c[15] += m[2] > 1 and std::max({m[0], m[1], b}) <= 1;
    c[16] += m[5] > 1 and std::max({m[3], m[4], g}) <= 1;
    for (size_t i = 0; i < 9; ++i) {
      c[17 + i] = std::max(c[17 + i], m[i]);
    }
    for (size_t i = 0; i < 3; ++i) {
      const double v =
          std::max(g, b / std::array<double, 3>{10, 100, 10000}[i]);
      c[26 + i] += std::max(g, b) > 1 and v <= 1;
      if (v > 0) {
        c[29 + i] += std::pow(std::max(g, b) / v, .2);
      }
    }
  }
};
struct Audit {
  Record accept{}, reject{};
  size_t streak{}, longest{}, clips{}, calls{}, retries{};
  double start{}, last{};
  std::vector<double> history{};
  bool trace{}, legacy{}, silent{};
  void observe(const State& x, const State& f, const State& raw,
               const State& err, double dt) {
    if (start == 0) {
      start = dt;
    }
    last = dt;
    const bool ok = *std::max_element(err.begin(), err.end()) <= 1;
    streak = ok ? 0 : streak + 1;
    longest = std::max(streak, longest);
    if (not silent) {
      (ok ? accept : reject).add(err, dt);
    }
    if (trace) {
      history.push_back(dt);
      for (auto q : {&x, &f, &raw, &err}) {
        history.insert(history.end(), q->begin(), q->end());
      }
    }
  }
};
inline double normalize(const Settings& s, const State& x, const State& f,
                        State& e, double dt) {
  double worst = 0;
  if (not std::isfinite(dt) or dt == 0) {
    throw std::runtime_error("Invalid step");
  }
  for (size_t i = 0; i < 21; ++i) {
    const double d =
        s.a[i] + s.r[i] * (std::abs(x[i]) + std::abs(dt) * std::abs(f[i]));
    e[i] = std::abs(e[i]) / d;
    if (not(d > 0 and std::isfinite(d) and std::isfinite(e[i]))) {
      throw std::runtime_error("Invalid estimate");
    }
    worst = std::max(worst, e[i]);
  }
  return worst;
}
}  // namespace beam_error
