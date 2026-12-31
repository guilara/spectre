// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageTransport.hpp"
#include <atomic>
#include <chrono>
#include <utility>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"
#include "ScreenService.decl.h"

namespace screen_tiles::transport {
namespace {
// Single non-migrating Execute phase. Initialized before Ready and immutable
// thereafter. The callback queues an action on the owning singleton.
CProxy_ScreenWriter service;
std::function<void(writer::Reply)> route;
size_t service_slots = 0;
std::atomic<bool> active{false}, stopped{false}, rays_stop{false};
void drained(void*, void* message) {
  if (message != nullptr)
    CkFreeMsg(message);
  if (active)
    CkAbort("ScreenTiles quiesced before HDF5 terminal status");
  const auto counts = launch_counts();
  std::printf("SOLVER_STARTS,%zu,%zu\n", counts.primary, counts.ordinary);
  if (stopped) {
    const auto now = std::chrono::steady_clock::now().time_since_epoch();
    std::printf("%s_QUIESCENCE,%.12f\n", rays_stop ? "RAYS" : "CENTERS",
                std::chrono::duration<double>(now).count());
  }
  std::puts(stopped ? (rays_stop ? "RAYS_DRAINED" : "CENTERS_DRAINED")
                    : "IMAGE_DRAINED");
  checkpoint::drained(stopped);
}
void receive(void*, void* message) {
  route(writer::Reply::take(static_cast<CkDataMsg*>(message)));
}
}  // namespace
void monitor() {
  if (active.exchange(true))
    throw std::logic_error("Overlapping screen observations");
  CkStartQD(CkCallback(drained, nullptr));
}
void terminal() { active = false; }
void checkpoint_terminal(bool rays) {
  if (!active || route || stopped.exchange(true))
    throw std::logic_error("Unexpected checkpoint terminal");
  rays_stop = rays;
  terminal();
}
void register_module() { _registerScreenService(); }
void open(const Config& c, std::vector<uint8_t> choices,
          std::function<void(writer::Reply)> receive_reply) {
  if (CkNumNodes() != 1 ||
      (route && service_slots != c.snapshot.image.value().slots)) {
    throw std::logic_error(
        "HDF5 requires one Charm node and fixed service limits");
  }
  const auto& settings = c.snapshot.image.value();
  auto plan = image_plan(c, std::move(choices));
  const auto bytes = settings.slots * settings.rendering.slot_bytes();
  image::check_destination(settings.directory, plan.image, plan.attempt);
  const auto path = image::manifest_path(settings.directory, plan.image)
                        .parent_path()
                        .string();
  if (!route) {
    service_slots = settings.slots;
    service = CProxy_ScreenWriter::ckNew(
        writer::Limits{1, 64, settings.slots, 0, bytes}, true);
    route = std::move(receive_reply);
  }
  std::printf("IMAGE_PATH,%s\n", path.c_str());
  std::printf("IMAGE_OPEN,%zu,%zu,%zu,%zu,%zu\n", plan.generation, plan.attempt,
              plan.owners.size(), plan.image.choices.size(), settings.slots);
  service[0].open(writer::Start{0, bytes, path, std::move(plan)},
                  CkCallback(receive, nullptr));
}
void reserve(writer::Request r) {
  service[0].reserve(r, CkCallback(receive, nullptr));
}
void submit(const Config& c, size_t pe, size_t tile, image::Tile data) {
  writer::Request r{{0, c.generation, c.snapshot.attempt}, 0, pe % 64, tile};
  service[0].submit(writer::Payload{r, std::move(data)});
}
void finish(writer::Ticket ticket) { service[0].finish(ticket); }
void publish(writer::Proof proof) { service[0].publish(proof); }
void cancel(writer::Ticket ticket) { service[0].cancel(ticket); }
}  // namespace screen_tiles::transport
