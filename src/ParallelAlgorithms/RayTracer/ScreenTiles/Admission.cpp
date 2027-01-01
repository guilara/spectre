// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

#include "ParallelAlgorithms/RayTracer/PerspectiveFilter.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CompactImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/GroupedImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

namespace screen_tiles {
namespace {
void admit_lane(StoragePlan& plan, const Snapshot& snapshot, size_t chunk,
                size_t pending_slots) {
  using retention::add;
  using retention::multiply;
  const auto& image = snapshot.image.value();
  if (!snapshot.frame || !image.slots || image.slots > 64 || !snapshot.batch ||
      snapshot.batch > 64)
    throw std::invalid_argument("Invalid retention lane bounds");
  auto& lane = plan.lane;
  // Controller, active configuration, plan and transition copy. Each tile
  // has settings and a LiveFrame. Allow 12 plan copies per active slot
  // for commands, replies, serialization and queued completion descriptors.
  lane.plans =
      multiply(sizeof(RetentionPlan),
               add(add(4, pending_slots),
                   add(multiply(2, plan.tiles), multiply(12, plan.slots))));
  const auto mask = snapshot.retention.mask();
  lane.credits = mask ? std::min({plan.slots, image.slots, size_t{64}}) : 0;
  auto buffers = [&](capture::Phase phase) {
    return capture::layout(phase, mask, snapshot.frame->centers(),
                           plan.direct_limit, plan.slots, lane.credits,
                           snapshot.batch, chunk);
  };
  lane.centers = buffers(capture::Phase::Centers);
  lane.priorities = buffers(capture::Phase::Priorities);
  lane.endpoints = buffers(capture::Phase::Direct);
  // One slab, reused only after drain. Reserve the largest layout throughout
  // the frame, even during ordinary correction and publication.
  lane.arena = std::max(
      {lane.centers.bytes(), lane.priorities.bytes(), lane.endpoints.bytes()});
  // Pending snapshots keep their vector capacity across frame transitions.
  // The inline retention plan in each slot is already included in plans.
  const auto pending =
      multiply(pending_slots, sizeof(Snapshot) - sizeof(RetentionPlan));
  const auto resident = add(add(lane.plans, pending), lane.arena);
  plan.render = add(plan.render, resident);
  plan.selection = add(plan.selection, resident);
  plan.correction = add(plan.correction, resident);
  // Existing image buffers can overlap the correction phase.
  plan.correction =
      add(plan.correction,
          add(add(multiply(4, snapshot.frame->centers()),
                  multiply(plan.tiles, 128)),
              add(multiply(image.slots, 4 * image.rendering.slot_bytes()),
                  8388608)));
}
}  // namespace

size_t StoragePlan::required() const {
  return std::max({render, selection, correction});
}

size_t StoragePlan::admit(size_t capacity) const {
  const size_t need = required();
  if (capacity < need) {
    const char* stage = need == render      ? "render"
                        : need == selection ? "selection"
                                            : "correction";
    throw std::invalid_argument(
        std::string("ScreenTiles aggregate ") + stage + " requires " +
        std::to_string(need) + " bytes, Capacity is " +
        std::to_string(capacity) + " bytes for direct limit " +
        std::to_string(direct_limit));
  }
  return need;
}

StoragePlan plan_storage(size_t width, size_t height, size_t side,
                         size_t workers, size_t reserved, StencilPolicy policy,
                         StorageModel model, size_t chunk, DirectBudget budget,
                         const PhysicalFrame* frame, bool compact,
                         size_t region, const Snapshot* snapshot,
                         size_t pending_slots) {
  // Check operands before arithmetic. With <= 2^26 cells and tiles,
  // <= 2^31 PEs and side <= 128 even 2^30 bytes per tile fits size_t.
  static_assert(std::numeric_limits<size_t>::digits >= 64);
  const bool plane = frame && frame->horizontal != 0.;
  if (plane) {
    using namespace ray_tracing::screen;
    const PerspectiveFilter grid(width, height, frame->horizontal,
                                 frame->margin ? PerspectiveBoundary::Margin
                                               : PerspectiveBoundary::Clip);
    if (frame->width != width || frame->height != height ||
        grid.eligible() != frame->eligible || model != StorageModel::Radix ||
        budget.kind == DirectBudget::Kind::Legacy)
      throw std::invalid_argument("Invalid perspective plan");
  }
  const size_t keys =
      plane ? frame->eligible
            : ray_tracing::screen::C8{width, height, true, 0.}.size();
  if ((model == StorageModel::Streaming &&
       budget.kind != DirectBudget::Kind::Legacy) ||
      (!plane && (width < 4 || width % 2 || height < 2)) || !side ||
      side > 128 ||
      workers > static_cast<size_t>(std::numeric_limits<int>::max()) ||
      reserved >= workers || !chunk || chunk > 512 ||
      (policy != StencilPolicy::Retain &&
       policy != StencilPolicy::Regenerate) ||
      (model != StorageModel::Streaming && model != StorageModel::Radix &&
       model != StorageModel::Legacy)) {
    throw std::invalid_argument("Invalid ScreenTiles storage plan");
  }
  if (snapshot && snapshot->light_storage != PredictedLightStorage::Retain &&
      !snapshot->rebuild_light())
    throw std::invalid_argument("Invalid PredictedLightStorage");
  const bool rebuild = snapshot && snapshot->rebuild_light();
  if (rebuild &&
      (!plane || !frame->margin || !compact || region || !snapshot->image ||
       snapshot->image->slots != 1 || snapshot->frame.get() != frame ||
       snapshot->retention.mask() ||
       (snapshot->operation != Operation::Render &&
        snapshot->operation != Operation::Validate) ||
       policy != StencilPolicy::Regenerate || side != 32 || chunk != 512))
    throw std::invalid_argument(
        "PredictedLightStorage: Regenerate requires Margin, StencilPolicy: "
        "Regenerate, TileSide: 32, MaxRecordsPerMessage: 512, WriterSlots: 1 "
        "and no diagnostics");
  const size_t n = width * height;
  const size_t donors = plane ? frame->centers() : n;
  const size_t tiles = ((width - 1) / side + 1) * ((height - 1) / side + 1);
  const size_t active = std::min(workers - reserved, tiles);
  StoragePlan plan{tiles, active, keys, 200 * n,           152 * 8 * n,
                   0,     0,      0,    budget.limit(keys)};
  const size_t area = std::min(width, side) * std::min(height, side);
  const size_t padded =
      (std::min(width, side) + 8) * (std::min(height, side) + 8);
  // Charge even partial owners for full halos. Include control arrays,
  // placement scratch, strips, acknowledgments and per-tile state.
  const size_t halo = (side + 4) * (side + 4);
  const size_t control =
      workers * 64 + tiles * (8192 + 24 * std::min(area, 8 * side));
  // Existing padded workspace allowance covers overlapping construction,
  // transpose, receipt vectors, predictions and output rows. One credit per
  // active destination, including both endpoints and serialization buffers.
  const size_t slot = 32768 * padded + 1048576;
  plan.render = control + active * slot;
  if (region && (!compact || region > 512))
    throw std::invalid_argument("Invalid Grouped region");
  if (compact && (!frame || model != StorageModel::Radix))
    throw std::invalid_argument("Compact requires a physical frame");
  if (model == StorageModel::Streaming)
    return plan;

  // Per stream at most one short request per source plus full chunks.
  // Never more nonempty requests than keys. Allow four streams and
  // an empty acknowledgment each. A padded rectangle can split at poles.
  const size_t requests = 1 + std::min(8 * halo, 8 * halo / chunk + 64);
  const size_t ledger = tiles * 4 * requests * 128;
  // 8 lights per padded cell. Scores, mixtures, pixels and mask per
  // resident pixel. Reserve vector growth for the latter two arrays.
  const bool colored =
      snapshot && snapshot->image &&
      snapshot->image->rendering.contains(Sky::ColoredCheckerboard);
  const size_t light = retention::multiply(halo, 8 * (colored ? 104 : 80));
  const size_t parked = control + ledger + tiles * (rebuild ? 128 : light) +
                        donors * (8 * 56 + 1 + (plane ? 8 : 0)) +
                        n * (64 + 512);
  // Up to 200 ordered entries, 112 initially reserved, doubling to 224.
  // Growth overlap is charged to the active construction slot.
  const size_t stencil = n * (224 * 16 + 16) + tiles * (8 + 64 * halo);
  const size_t resident =
      parked + (policy == StencilPolicy::Retain ? stencil : 0);
  // Aggregate worst case, including every ordinary record in one process.
  const size_t centers = donors * 512;
  // One retained map node, 5 doubles (up to 8 capacity), one pending
  // ID and insertion slack per authorized key. No distribution discount.
  // Subscription vectors and the served ledger remain population-sized.
  const size_t ordinary = plan.direct_limit * 384;
  const size_t selector =
      model == StorageModel::Legacy
          ? std::max<size_t>(67108864, keys * 256)
          : sizeof(Selection) + (tiles + workers + 1) *
                                    (4 * sizeof(Histogram) + 2 * sizeof(Round));
  plan.render = resident + centers + active * slot + selector;
  plan.selection = resident + centers + selector;
  plan.correction = resident + ordinary + active * slot + selector;
  if (rebuild) {
    // No parked light. Render slots overlap, Correct uses one grant.
    // The service map moves intact. Its nodes overlap every direct answer.
    // Reserve 128 bytes per tile above for its handle and map header.
    plan.render =
        retention::add(plan.render, retention::multiply(active, light));
    plan.correction =
        retention::add(plan.correction, retention::add(centers, light));
  }
  if (compact) {
    auto output = compact_image::plan(width, height, side, active);
    if (region)
      output = grouped::plan(width, height, side, region, active);
    plan.output_bytes = output.disk;
    plan.render += output.memory;
    plan.selection += output.memory;
    plan.correction += output.memory;
  }
  if (snapshot && snapshot->image)
    admit_lane(plan, *snapshot, chunk, pending_slots);
  return plan;
}
}  // namespace screen_tiles
