// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <vector>

namespace stellar {
using Vector = std::array<double, 3>;
using Id = std::uint64_t;
enum class State { valid, captured, unavailable };
struct Answer {
  State state = State::unavailable;
  Vector direction{};
};
struct Site {
  Id id;
  double x, y;
  Answer prediction;
  // Engaged only for purchased replies, including failed purchases.
  std::optional<Answer> correction{};
};
struct Cell {
  Id id;
  std::array<size_t, 3> sites;
};
struct Source {
  Id id;
  Vector direction, xyz;
};
struct Image {
  Id source, cell;
  double x, y, mu;
  int parity;
  Vector flux;
};
struct Box {
  int left, top, right, bottom;
};
struct Primary {
  Answer sky;
  Vector launch;
  std::array<Vector, 2> axes, columns;
};
struct Discovery {
  Source star;
  Id cell;
  double x, y;
  int parity;
};
enum class Failure {
  none,
  absent,
  captured,
  frame,
  condition,
  chart,
  parity,
  residual,
  witness,
  conflict
};
struct Transfer {
  double dx{}, dy{}, mu{};
  int parity{};
  Failure failure{};
};
struct Deposit {
  Id pixel, source, cell;
  Transfer transfer;
  double weight, residual;
  Vector xyz;
  bool interior;
};
// Maximum in-memory run. The scratch allowance applies per merge file.
inline constexpr size_t pair_limit = 65536;
inline constexpr size_t pair_scratch_bytes = 512UL << 20;
struct HybridBeam {
  std::function<Primary(Id)> primary;
  std::function<void(const Deposit&)> observe{};
  size_t batch = pair_limit;
};
struct Settings {
  int width, height;
  double focal;
  Box tile, coverage;
  double edge_radians = 0.045;
  double fwhm = 1.5;
  int radius = 4;
  size_t max_sites = 1000000, max_cells = 2000000, max_pixels = 4194304,
         max_candidates = 20000000;
  bool split_exterior = false;
  std::optional<HybridBeam> hybrid{};
  std::function<void(const Discovery&)> discover{};
};
enum Mask : unsigned {
  missing = 1,
  capture = 2,
  geometry = 4,
  wide = 8,
  singular = 16,
  halo = 32,
  query_failure = 64,
  numerical = 128
};
struct Result {
  std::vector<Vector> pixels{};
  // Optional split by image centre relative to the requested tile.
  std::vector<Vector> interior{}, exterior{};
  std::vector<unsigned> mask{};
  std::array<size_t, 8> rejected{};
  std::array<size_t, 10> beam_counts{};
  bool hybrid = false;
  bool elliptical = false;
  bool incomplete = false;
  size_t images = 0, pending_pairs = 0, pair_peak = 0, pair_passes = 0;
  Vector retained{}, adjacent{}, clipped{}, tail{};
};
Transfer inverse(const Settings&, int x, int y, const Primary&,
                 const Vector& direction);
double beam_weight(double dx, double dy);
// Synchronous complete cap query (centre and chord radius). Return false on
// incomplete coverage. Deliver unique ascending IDs through the sink.
using Sink = std::function<void(const Source&)>;
using Query = std::function<bool(const Vector&, double, const Sink&)>;
Result render(const Settings& settings, const std::vector<Site>& sites,
              const std::vector<Cell>& cells, const Query& query,
              const std::function<void(const Image&)>& observe = {});
}  // namespace stellar
