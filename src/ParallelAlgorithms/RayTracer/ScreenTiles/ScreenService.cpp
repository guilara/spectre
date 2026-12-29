// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <memory>
#include <mutex>
#include <tuple>
#include <utility>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenMessages.hpp"

#include "ScreenService.decl.h"

namespace {
namespace image = screen_tiles::image;
using namespace screen_tiles::writer;
using screen_tiles::writer::detail::Acquire;
Acquire observer;
std::mutex binding;
bool standalone = false;
std::shared_ptr<void> isolated_guard() {
  static std::mutex gate;
  return std::make_shared<std::lock_guard<std::mutex>>(gate);
}
struct Waiter {
  CkCallback callback;
  double since = 0.;
};
struct Lane {
  const Ticket id;
  Start start;
  CkCallback control;
  Ledger ledger;
  Directory directory;
  std::unique_ptr<image::PackWriter> pack;
  std::vector<Waiter> waiting;
  double writes = 0., close = 0., waited = 0.;
  bool cancelled = false;
  ~Lane() {
    if (pack) {
      std::terminate();
    }
  }  // A live pack cannot cross phase shutdown.
  Lane(Ticket t, Start description, CkCallback callback, Limits limits)
      : id(t),
        start(std::move(description)),
        control(callback),
        ledger(start.plan, start.lane, 0, start.capacity, limits),
        directory(start.plan, start.lane),
        waiting(limits.producers) {}
};
struct Slot {
  std::optional<Ticket> last;
  bool claimed = false;
  std::shared_ptr<Lane> lane;
};
}  // namespace
void screen_tiles::writer::detail::install(Acquire acquire) {
  std::lock_guard lock(binding);
  if (standalone || observer || !acquire) {
    CkAbort("Invalid screen observer binding");
  }
  observer = std::move(acquire);
}
class ScreenWriter : public CBase_ScreenWriter {
  std::mutex state_;
  Limits limits_;
  std::vector<Slot> lanes_;
  Acquire acquire_;
  std::shared_ptr<Lane> find(Ticket ticket) {
    std::lock_guard lock(state_);
    if (ticket.lane >= lanes_.size()) {
      return {};
    }
    auto& slot = lanes_[ticket.lane];
    return slot.last == ticket ? slot.lane : nullptr;
  }
  void retire(Ticket t) {
    std::lock_guard lock(state_);
    auto& slot = lanes_[t.lane];
    slot.lane.reset();
    slot.claimed = false;
  }
  void fail(Lane& lane) {
    {
      std::lock_guard lock(state_);
      auto phase = lane.ledger.phase();
      if (phase == Phase::Done || phase == Phase::Failed ||
          phase == Phase::Draining || phase == Phase::Publishing) {
        return;
      }
      if (phase == Phase::Sealing) {
        lane.cancelled = true;
        return;
      }
      lane.ledger.cancel(lane.id);
      if (lane.ledger.phase() == Phase::Draining) {
        return;
      }
    }
    discard(lane);
  }
  void discard(Lane& lane) {
    {
      auto guard = acquire_();
      lane.pack.reset();
    }
    retire(lane.id);
    Reply{Event::Failed, {lane.id}}.send(lane.control);
  }

 public:
  ScreenWriter(Limits limits, bool isolated) : limits_(limits) {
    limits.validate();
    std::lock_guard lock(binding);
    if (CkNumNodes() != 1 || isolated == static_cast<bool>(observer)) {
      CkAbort("Invalid ScreenWriter topology or lock mode");
    }
    standalone = isolated;
    acquire_ = isolated ? Acquire{isolated_guard} : observer;
    lanes_.resize(limits.lanes);
  }
  void open(Start description, CkCallback reply) {
    Ticket t{description.lane, description.plan.generation,
             description.plan.attempt};
    bool claimed = false;
    try {
      if (t.lane >= limits_.lanes || description.plan.nodes != 1 ||
          description.root.empty()) {
        throw std::invalid_argument("Invalid local plan");
      }
      {
        std::lock_guard lock(state_);
        auto& slot = lanes_[t.lane];
        if (slot.claimed || (slot.last && std::tie(t.generation, t.attempt) <=
                                              std::tie(slot.last->generation,
                                                       slot.last->attempt))) {
          throw std::invalid_argument("Busy or stale start");
        }
        slot.last = t;
        slot.claimed = claimed = true;
      }
      auto lane =
          std::make_shared<Lane>(t, std::move(description), reply, limits_);
      {
        auto guard = acquire_();
        image::begin(lane->start.root, lane->start.plan);
        lane->pack = std::make_unique<image::PackWriter>(
            lane->start.root, std::move(lane->start.plan), 0);
      }
      std::lock_guard lock(state_);
      lanes_[t.lane].lane = std::move(lane);
    } catch (const std::exception&) {
      if (claimed) {
        retire(t);
      }
      Reply{Event::Failed, {t}}.send(reply);
      return;
    }
    Reply{Event::Ready, {t}}.send(reply);
  }
  void reserve(Request r, CkCallback grant) {
    auto lane = find(r.ticket);
    if (!lane) {
      Reply{Event::Failed, r}.send(grant);
      return;
    }
    try {
      std::lock_guard lock(state_);
      if (!lane->ledger.reserve(r)) {
        lane->waiting[r.producer] = {grant, CkWallTimer()};
        return;
      }
    } catch (const Busy&) {
      Reply{Event::Pressure, r}.send(grant);
      return;
    } catch (const std::exception&) {
      fail(*lane);
      return;
    }
    Reply{Event::Grant, r}.send(grant);
  }
  void submit(Payload payload) {
    const auto r = payload.request;
    auto lane = find(r.ticket);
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
      auto guard = acquire_();
      lane->pack->submit(r.ticket.generation, r.ticket.attempt, r.tile,
                         payload.data);
    } catch (const std::exception&) {
      ok = false;
    }
    payload.data = {};
    std::optional<Request> next;
    std::optional<CkCallback> callback;
    double delay = 0.;
    {
      std::lock_guard lock(state_);
      lane->writes += CkWallTimer() - start;
      next = lane->ledger.complete(r, ok);
      if (lane->ledger.phase() == Phase::Draining) {
        return;
      }
      ok = lane->ledger.phase() != Phase::Failed;
      if (next) {
        auto& waiter = lane->waiting[next->producer];
        callback = waiter.callback;
        delay = CkWallTimer() - waiter.since;
        lane->waited += delay;
      }
    }
    if (!ok) {
      discard(*lane);
      return;
    }
    Reply{Event::Ack, r}.send(lane->control);
    if (next) {
      Reply reply{Event::Grant, *next};
      reply.waited = delay;
      reply.send(callback.value());
    }
  }
  void finish(Ticket ticket) {
    auto lane = find(ticket);
    if (!lane) {
      return;
    }
    Reply response{Event::Sealed, {ticket}};
    try {
      std::lock_guard lock(state_);
      lane->ledger.seal(ticket);
    } catch (const std::exception&) {
      fail(*lane);
      return;
    }
    const auto start = CkWallTimer();
    try {
      auto guard = acquire_();
      response.receipt = lane->pack->finish(&lane->start.plan);
      lane->pack.reset();
    } catch (const std::exception&) {
      response.event = Event::Failed;
    }
    {
      std::lock_guard lock(state_);
      try {
        if (lane->cancelled || response.event == Event::Failed) {
          throw std::runtime_error("Seal aborted");
        }
        lane->ledger.sealed(response.receipt);
        lane->close = CkWallTimer() - start;
      } catch (const std::exception&) {
        lane->ledger.cancel(ticket);
        response.event = Event::Failed;
      }
    }
    if (response.event == Event::Failed) {
      discard(*lane);
      return;
    }
    response.send(lane->control);
  }
  void publish(Proof proof) {
    auto lane = find(proof.ticket);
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
      response.depth = lane->ledger.depth();
      response.concurrency = lane->ledger.concurrency();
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
      auto guard = acquire_();
      image::publish(lane->start.root, std::move(lane->start.plan), receipts);
    } catch (const std::exception&) {
      response.event = Event::Failed;
    }
    response.publication = CkWallTimer() - start;
    {
      std::lock_guard lock(state_);
      lane->ledger.published(response.event == Event::Published);
    }
    retire(proof.ticket);
    response.send(lane->control);
  }
  void cancel(Ticket t) {
    if (auto lane = find(t)) {
      fail(*lane);
    }
  }
};
#include "ScreenService.def.h"
