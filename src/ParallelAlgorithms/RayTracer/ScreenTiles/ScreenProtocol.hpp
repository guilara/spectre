// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <pup.h>
#include <pup_stl.h>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/DirectBudget.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PhysicalFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"

namespace ray_tracing::screen::diffuse {
class Partition;
struct Center;
struct Terminal;
struct Pixel;
struct Score;
}  // namespace ray_tracing::screen::diffuse

#ifdef SPECTRE_SCREEN_STELLAR
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarFrame.hpp"
#endif
namespace screen_tiles {
namespace stars {
struct Run;
}
using Ids = std::vector<size_t>;
enum class StencilPolicy { Retain, Regenerate };
struct Config {
  size_t width, height, side, frame, generation, frames, seed, shuffle, chunk,
      reverse, capacity, mode, verify, fault;
  StencilPolicy policy = StencilPolicy::Retain;
  DirectBudget direct{};
  Snapshot snapshot{};
  // Reverse order, removed before sending any tile messages.
  std::vector<Snapshot> upcoming{};
#ifdef SPECTRE_SCREEN_STELLAR
  std::optional<stars::Request> stellar_request{};
#endif
  ray_tracing::screen::diffuse::Partition layout() const;
  size_t keys() const {
    return snapshot.frame ? snapshot.frame->keys() : 8 * width * height;
  }
  void pup(PUP::er& p);
  bool operator==(const Config&) const = default;
  void check_binding() const;
  void check_successor(const Config& next) const;
  size_t validate(size_t workers, bool distributed = false, size_t reserved = 0,
                  size_t pending_slots = 0,
                  struct LaneStorage* lane = nullptr) const;
  Ids placement(size_t workers, const Ids& excluded) const;
};

enum class Kind {
  Prepare,
  Publish,
  Render,
  Pull,
  Reply,
  Done,
  Release,
  ContinueBatch,
  Centers,
  Scores,
  More,
  Rays,
  Correct,
  Install,
  Select,
  RestoreRays
};
enum class Stream { Boundary, Forward, Reverse, Direct, Rebuild };
struct Totals {
  size_t pixels = 0, keys = 0, taps = 0, selected = 0, dirty = 0, strict = 0,
         scalar = 0;
  uint64_t image = 0, geometry = 0;
  long double weight = 0, mixing = 0, area_mixing = 0;
  double compute = 0, elapsed = 0, service = 0;
  size_t storage = 0, request_buffers = 0;
  std::array<size_t, 5> packets{}, records{}, bytes{}, remote{}, inactive{},
      cross_packets{}, cross_bytes{};
  void pup(PUP::er& p);
};
/// Pull and Reply share the ordered key list. A reply acknowledges its pull.
struct Message {
  Config config{};
  size_t generation = 0, source = 0, destination = 0, ordinal = 0, count = 0;
  Kind kind = Kind::Prepare;
  Stream stream = Stream::Boundary;
  int pe = -1, node = -1;
  bool idle = false;
  double service = 0;
  Ids ids{};
  std::vector<double> data{};
  Totals totals{};
  std::vector<uint8_t> decisions{};
  uint64_t checksum = 0;
  void pup(PUP::er& p);
  size_t bytes() const;
};
struct TileState;
struct LiveFrame;
struct FrameRanking;
struct Selection;
struct Histogram;
struct Round;
struct FramePlan;
struct Record;
struct Replay;
/// Longest processing time first with stable tile and worker ties.
Ids cost_placement(const Ids& costs, const Ids& eligible);
using FrameSink = void(const Config&, size_t, const std::vector<Totals>&,
                       double);

/// Application callbacks. Only values and IDs, never function pointers, travel
/// in messages. A provider is supplied by the executable on each action.
struct Provider {
  bool (&selected)(size_t mode, size_t key);
  ray_tracing::screen::diffuse::Center (&center)(
      const ray_tracing::screen::diffuse::Partition&, size_t);
  ray_tracing::screen::diffuse::Terminal (&direct)(const Config&, size_t);
  void (&check_pixel)(size_t, const ray_tracing::screen::diffuse::Partition&,
                      size_t, const ray_tracing::screen::diffuse::Pixel&);
  void (&after_service)(Message&);
  Message (&probe)(TileState&, const Config&, size_t, int, int, Message);
  FrameSink& finish;
  void (&solve)(const FramePlan&, size_t, size_t, size_t, int, Record&);
  void (*replay)(std::shared_ptr<Replay>&, size_t, size_t, Record&,
                 const FramePlan*) = nullptr;
  // Optional synchronous observers for injected-record parity tests.
  void (*before_correction)(size_t, unsigned char, const double*) = nullptr;
  void (*owner_scores)(const ray_tracing::screen::diffuse::Score*,
                       size_t) = nullptr;
  void (*corrected_pixel)(size_t, bool,
                          const ray_tracing::screen::diffuse::Pixel&) = nullptr;
};
struct Workspace;
struct Probe;
/// Analytic owners retain records until release. No active migration.
struct TileState {
  image::Tile output{};
  size_t generation = 0;
  Kind next = Kind::Prepare;
  Ids boundary{};
  std::vector<double> values{};
  std::shared_ptr<Workspace> work{};
  std::shared_ptr<Probe> probe{};
  std::shared_ptr<LiveFrame> live{};
  void pup(PUP::er& p);
  /// Logical and reserved bytes by category, excluding shared control blocks,
  /// allocator overhead, tree links and transport. Sample once per owner.
  std::array<std::array<size_t, 2>, 15> storage() const;
  // Failed writer attempts are terminal. Never resume a partial pull.
  void cancel_correction();
  Histogram contribute(const Config& c, size_t tile, const Round& round);
  Message advance(const Config& c, size_t tile, int pe, int node, Message input,
                  const Provider& provider);
};
/// Stage barrier and one active destination per actual PE.
struct Controller {
#ifdef SPECTRE_SCREEN_STELLAR
  std::shared_ptr<stars::Run> stellar_run{};
#endif
  std::vector<Snapshot> pending{};
  bool published = false;
  bool advance_frame(Config& c, size_t previous);
  std::vector<uint8_t> choices{};
  std::shared_ptr<class ImageFlow> output{};
  size_t generation = 0, completed = 0, committed = 0;
  Kind stage = Kind::Prepare;
  Ids owners{}, seen{}, slots{}, excluded{};
  std::vector<Totals> results{};
  double start = 0;
  std::shared_ptr<FrameRanking> ranking{};
  std::shared_ptr<Selection> selection{};
  // Keep the final population audit and migration veto after selection.
  std::optional<size_t> selected_target{};
  std::vector<Message> reduce(const Config& c, const Histogram& sum);
  void pup(PUP::er& p);
  std::vector<Message> begin(const Config& c, size_t workers, size_t tiles,
                             const Ids& reserved = {},
                             bool report_startup = true);
  std::vector<Message> accept(const Config& c, const Message& done,
                              FrameSink& finish);

 private:
  std::vector<Message> schedule(const Config& c);
};
}  // namespace screen_tiles
