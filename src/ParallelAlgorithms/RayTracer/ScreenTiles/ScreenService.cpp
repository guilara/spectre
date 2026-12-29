// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <array>
#include <memory>
#include <mutex>
#include <utility>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenMessages.hpp"

#include "ScreenService.decl.h"

namespace {
namespace image = screen_tiles::image;
using namespace screen_tiles::writer;
// Sole HDF5 users in the isolated driver. This gate does not cover observers.
std::mutex& io_gate() {
  static std::mutex gate;
  return gate;
}
struct Lane {
  Start start;
  CkCallback control;
  Ledger ledger;
  Directory directory;
  std::unique_ptr<image::PackWriter> pack;
  std::optional<CkCallback> waiting;
  double writes = 0., close = 0.;
  double waiting_since = 0., waited = 0.;
  Lane(Start description, CkCallback callback)
      : start(std::move(description)),
        control(callback),
        ledger(start.plan, start.lane, 0, start.capacity),
        directory(start.plan, start.lane) {}
  ~Lane() {
    if (pack) {
      std::lock_guard guard(io_gate());
      pack.reset();
    }
  }
  Ticket ticket() const {
    return {start.lane, start.plan.generation, start.plan.attempt};
  }
};
}  // namespace
// Plain nonmigratable Charm nodegroup. No live state is serialized.
class ScreenWriter : public CBase_ScreenWriter {
  std::mutex state_;
  std::array<std::unique_ptr<Lane>, 2> lanes_;
  std::array<bool, 2> claimed_{};
  // Slots are never rebound. A late reply cannot enter another attempt.
  Lane* find(Ticket ticket) {
    std::lock_guard lock(state_);
    if (ticket.lane >= lanes_.size()) {
      return nullptr;
    }
    auto* lane = lanes_[ticket.lane].get();
    return lane != nullptr && lane->ticket() == ticket ? lane : nullptr;
  }
  void fail(Lane& lane) {
    {
      std::lock_guard lock(state_);
      auto phase = lane.ledger.phase();
      if (phase == Phase::Done || phase == Phase::Failed ||
          phase == Phase::Draining || phase == Phase::Publishing) {
        return;
      }
      lane.ledger.cancel(lane.ticket());
      lane.waiting.reset();
      if (lane.ledger.phase() == Phase::Draining) {
        return;
      }
    }
    discard(lane);
  }
  static void discard(Lane& lane) {
    {
      std::lock_guard guard(io_gate());
      lane.pack.reset();
    }
    Reply{Event::Failed, {lane.ticket()}}.send(lane.control);
  }

 public:
  explicit ScreenWriter(bool isolated) {
    if (!isolated || CkNumNodes() != 1 || CkNumPes() > 2) {
      CkAbort("ScreenWriter requires isolated local execution");
    }
  }
  void open(Start description, CkCallback reply) {
    Ticket t{description.lane, description.plan.generation,
             description.plan.attempt};
    try {
      if (t.lane >= 2 || description.plan.nodes != 1 ||
          description.root.empty()) {
        throw std::invalid_argument("Invalid isolated plan");
      }
      {
        std::lock_guard lock(state_);
        if (std::exchange(claimed_[t.lane], true)) {
          throw std::invalid_argument("Duplicate start");
        }
      }
      auto lane = std::make_unique<Lane>(std::move(description), reply);
      {
        std::lock_guard guard(io_gate());
        image::begin(lane->start.root, lane->start.plan);
        lane->pack = std::make_unique<image::PackWriter>(lane->start.root,
                                                         lane->start.plan, 0);
      }
      {
        std::lock_guard lock(state_);
        lanes_[t.lane] = std::move(lane);
      }
    } catch (const std::exception&) {
      Reply{Event::Failed, {t}}.send(reply);
      return;
    }
    Reply{Event::Ready, {t}}.send(reply);
  }
  void reserve(Request r, CkCallback grant) {
    auto* lane = find(r.ticket);
    if (!lane) {
      Reply{Event::Failed, r}.send(grant);
      return;
    }
    try {
      std::lock_guard lock(state_);
      if (!lane->ledger.reserve(r)) {
        lane->waiting = grant;
        lane->waiting_since = CkWallTimer();
        return;
      }
    } catch (const std::exception&) {
      fail(*lane);
      return;
    }
    Reply{Event::Grant, r}.send(grant);
  }
  void submit(Payload payload) {
    const auto r = payload.request;
    auto* lane = find(r.ticket);
    if (!lane) {
      return;
    }
    try {
      std::lock_guard lock(state_);
      lane->ledger.start(r);
    } catch (const std::exception&) {
      fail(*lane);
      return;
    }
    bool ok = true;
    const auto start = CkWallTimer();
    try {
      std::lock_guard guard(io_gate());
      lane->pack->submit(r.ticket.generation, r.ticket.attempt, r.tile,
                         payload.data);
    } catch (const std::exception&) {
      ok = false;
    }
    payload.data = {};
    std::optional<Request> next;
    std::optional<CkCallback> callback;
    {
      std::lock_guard lock(state_);
      lane->writes += CkWallTimer() - start;
      next = lane->ledger.complete(ok);
      ok = lane->ledger.phase() != Phase::Failed;
      callback = std::exchange(lane->waiting, std::nullopt);
      if (next) {
        lane->waited += CkWallTimer() - lane->waiting_since;
      }
    }
    if (!ok) {
      discard(*lane);
      return;
    }
    Reply{Event::Ack, r}.send(lane->control);
    if (next) {
      Reply{Event::Grant, *next}.send(callback.value());
    }
  }
  void finish(Ticket ticket) {
    auto* lane = find(ticket);
    if (!lane) {
      return;
    }
    Reply response{Event::Sealed, {ticket}};
    try {
      {
        std::lock_guard lock(state_);
        lane->ledger.seal(ticket);
      }
      const auto start = CkWallTimer();
      {
        std::lock_guard guard(io_gate());
        if (!lane->pack) {
          throw std::runtime_error("Cancelled pack");
        }
        response.receipt = lane->pack->finish();
        lane->pack.reset();
      }
      {
        std::lock_guard lock(state_);
        lane->ledger.sealed(response.receipt);
        lane->close = CkWallTimer() - start;
      }
    } catch (const std::exception&) {
      fail(*lane);
      return;
    }
    response.send(lane->control);
  }
  void publish(Proof proof) {
    auto* lane = find(proof.ticket);
    if (!lane) {
      return;
    }
    Reply response{Event::Published, {proof.ticket}};
    std::vector<image::Receipt> receipts;
    try {
      std::lock_guard lock(state_);
      lane->directory.accept(proof.ticket, proof.receipt);
      receipts = lane->directory.finish();
      lane->ledger.commit(proof.ticket, proof.receipt);
      response.peak = lane->ledger.peak();
      response.waits = lane->ledger.waits();
      response.waited = lane->waited;
      response.count = lane->ledger.count();
      response.writing = lane->writes;
      response.closing = lane->close;
    } catch (const std::exception&) {
      fail(*lane);
      return;
    }
    const auto start = CkWallTimer();
    try {
      std::lock_guard guard(io_gate());
      image::publish(lane->start.root, lane->start.plan, receipts);
    } catch (const std::exception&) {
      response.event = Event::Failed;
    }
    response.publication = CkWallTimer() - start;
    {
      std::lock_guard lock(state_);
      lane->ledger.published(response.event == Event::Published);
    }
    response.send(lane->control);
  }
  void cancel(Ticket t) {
    if (auto* lane = find(t)) {
      fail(*lane);
    }
  }
};
#include "ScreenService.def.h"
