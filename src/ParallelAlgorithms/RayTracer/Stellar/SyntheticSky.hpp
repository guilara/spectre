// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <filesystem>
#include <memory>
#include <span>
#include <string_view>
#include "Kernel.hpp"
#include "SyntheticIdentity.hpp"

namespace stellar {
/// Packed schema 1, physical row number, Camera A field orientation.
Source decode_synthetic(std::span<const unsigned char, 48> row, size_t index);
/// Authenticated full v2.1 only. No callback sees uncommitted light.
struct Statistics {
  size_t bytes{}, rows{}, candidates{}, queries{}, delivered{};
  size_t opens{}, authentications{}, passes{}, files{}, metadata_bytes{},
      visits{}, examined{}, high_water{}, tests{}, full_scans{};
  size_t merge_passes{}, spilled_rows{}, max_hits{};
  double traversal_seconds{}, filter_seconds{}, deposit_seconds{};
};
struct Frame {
  Result light;
  Statistics statistics;
};
void verify_synthetic(const std::filesystem::path& path);
using Rotation = std::array<Vector, 3>;
inline constexpr Rotation camera_a{
    {{0.03394881259706229, -0.3535440081353463, 0.9348016433633628},
     {0.9892465745007974, -0.12125387747239756, -0.08178454643969806},
     {0.1422627602771993, 0.9275258117753398, 0.3456257738201958}}};
inline constexpr Rotation identity_rotation{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};

struct Startup {
  Statistics input;
  size_t partitions{}, index_bytes{};
  double index_seconds{};
  size_t builds{}, resident_bytes{};
  double load_seconds{}, build_seconds{};
};

/// One workspace per simultaneous visitor. No recursive reuse.
/// Capacity bounds one sorted run. Zero allows only empty results.
/// Additional runs use anonymous temporary files and one final ordered merge.
class Scratch {
 public:
  explicit Scratch(size_t capacity);
  Scratch(const Scratch&) = delete;
  Scratch& operator=(const Scratch&) = delete;

 private:
  friend class Spatial;
  size_t limit_;
  std::vector<std::uint32_t> hits_;
  bool active_ = false;
};

/// Immutable process-local inertial tree. Share the returned owner, never
/// serialize it. Query counters and scratch belong to the calling reader.
class Spatial {
 public:
  using Handle = std::shared_ptr<const Spatial>;
  static constexpr size_t rows = 20000000;
  static constexpr size_t startup_budget = rows * sizeof(Source) + (8UL << 20);
  static constexpr size_t persistent_budget =
      startup_budget + 4 * rows + (4UL << 20);
  static Handle open(const std::filesystem::path&, size_t available,
                     std::string_view manifest, std::string_view payload);
  /// Small geometry fixtures only. Strictly increasing unsigned synthetic IDs.
  static Handle fixture(std::span<const Source>);
  /// Exact, ascending closed-support hits. Invalid beams throw here.
  /// Use render_elliptical for per-pixel reliability diagnostics.
  bool ellipse(const Rotation&, const Settings&, int x, int y, const Primary&,
               Scratch&, Statistics&, const std::function<bool(const Source&)>&,
               bool cap_control = false) const;
  Spatial(const Spatial&) = delete;
  Spatial& operator=(const Spatial&) = delete;
  const Startup& startup() const { return startup_; }
  /// Inclusive padded Cartesian superset of the chord cap, ascending IDs.
  /// A false callback cancels delivery. Exceptions propagate. Discard any
  /// provisional output on cancellation or failure.
  bool visit(const Rotation&, const Vector&, double, Scratch&, Statistics&,
             const std::function<bool(const Source&)>&) const;

 private:
  friend class SyntheticIndex;
  static std::vector<Source> authenticate(const std::filesystem::path&,
                                          std::string_view, std::string_view,
                                          Startup&);
  Spatial(std::vector<Source>&&, Startup, bool prepared = false);
  std::vector<Source> data_;
  Startup startup_;
};
/// No mesh or image associations. Callbacks are provisional until success.
Frame render_elliptical(const Spatial&, const Settings&, const HybridBeam&,
                        size_t capacity, const Rotation& field = camera_a,
                        bool cap_control = false);
Frame render_synthetic(const Spatial&, const Settings&,
                       const std::vector<Site>&, const std::vector<Cell>&,
                       size_t capacity,
                       const std::function<void(const Image&)>& observe = {},
                       const Rotation& field = camera_a);
/// Reopens every input on each call. A failure throws without a partial frame.
Frame render_synthetic(const std::filesystem::path& manifest,
                       const Settings& settings, const std::vector<Site>& sites,
                       const std::vector<Cell>& cells, size_t capacity,
                       const std::function<void(const Image&)>& observe = {});
}  // namespace stellar
