// Distributed under the MIT License.
// See LICENSE.txt for details.

// Opt-in, single-node transport regression. Never register as a CTest launch.
#include "TestTrace.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdio>
#include <cstring>
#include <source_location>
#include <utility>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/PriorityLane.hpp"
#include "PriorityDelivery.decl.h"

using namespace screen_tiles::capture;
using Lane = PriorityLane;
using R = Lane::Return;
enum class Step { Init, Ready, Data, Ack, Finish, Released };
struct Ticket {
  Grant grant;
  Step step;
  unsigned id;
  size_t length;
};
class Transfer : public CMessage_Transfer {
 public:
  Ticket ticket{};
  Lane::Packet bytes{};
};
CProxy_Source source;

namespace {
// One explicit message transfers access to the lane. The sender does no
// further lane work after publication. A parked object never grants access.
std::atomic<Transfer*> transit{};
std::array<uint8_t, 7> coverage{};
Lane lane(coverage, Lane::required(7, 2), 9007199254741009ULL, 42, 1, 1);
CProxy_Sink destination;
bool control = false;
unsigned events = 0, sent = 0, live = 0;
constexpr size_t extent = sizeof(envelope) + ALIGN_DEFAULT(sizeof(Transfer));
constexpr size_t charge = extent + sizeof(CmiChunkHeader);
static_assert(charge <= Lane::message_limit);

void require(bool ok,
             std::source_location loc = std::source_location::current()) {
  if (!ok) {
    std::fprintf(stderr, "Invariant failed PE %d line %u\n", CkMyPe(),
                 loc.line());
    CkAbort("Priority retirement failure");
  }
}
void trace(const char* action, Ticket t = {}) {
  const auto& g = t.grant;
  require(++events <= 96 && live <= 2);
  if (screen_tiles::test_trace())
    std::printf(
        "EV %u %d %s %u %u %lu %zu %lu %lu %lu %lu %lu %zu %zu %u %u %zu %u "
        "%zu "
        "%zu %d\n",
        events, CkMyPe(), action, t.id, unsigned(t.step), g.header.serial,
        g.slot, g.header.owner, g.header.binding, g.header.generation,
        g.header.attempt, g.header.count, lane.outstanding(), lane.live_bytes(),
        lane.pending(0), lane.pending(1), lane.covered(), live, live * charge,
        t.length, int(lane.cancelled()));
  if (screen_tiles::test_trace())
    std::fflush(stdout);
}
void confirm(Ticket t, R r, const char* action) {
  lane.confirm(t.grant, r);
  trace(action, t);
}
Transfer* create(Step step, Grant g = {}) {
  require(live < 2 && sent < 12 && !transit.load());
  auto* m = new Transfer;
  ++live;
  m->ticket = {g, step, ++sent,
               step == Step::Data ? 64 + 48 * g.header.count : 0};
  return m;
}
Transfer* publish(Transfer* m) {
  trace("send", m->ticket);
  require(transit.exchange(m) == nullptr);
  return m;
}
Ticket accept_transfer(Transfer* m, int pe) {
  require(transit.exchange(nullptr) == m && CkMyPe() == pe && CkMyNode() == 0);
  const auto t = m->ticket;
  require(t.id == sent && int(t.id % 2) == pe && t.length <= m->bytes.size());
  trace("receive", t);
  return t;
}
void dispose(Transfer* m) {
  const auto t = m->ticket;
  // Read-only observations on the pinned multicore build. No release hooks.
  auto* env = UsrToEnv(m);
  require(CmiGetReference(env) == 1 && env->getTotalsize() == extent &&
          CmiSize(env) == extent && live > 0);
  trace("exclusive", t);
  delete m;
  --live;
  trace("deleted", t);
}
}  // namespace

class Sink : public CBase_Sink {
  Transfer* parked = nullptr;
  std::span<const PriorityRow> retained{};

 public:
  Sink(Transfer* m) {
    require(accept_transfer(m, 1).step == Step::Init);
    dispose(m);
    destination = thisProxy;  // Direct branch ID, no virtual-ID forwarding.
    source.returned(publish(create(Step::Ready)));
  }
  void accept(Transfer* m) {
    const auto t = accept_transfer(m, 1);
    const auto g = t.grant;
    if (t.step == Step::Finish) {
      dispose(m);
      if (control) {
        require(lane.cancelled() && retained.size() == 3 &&
                retained.front().address.key == 3);
        retained = {};
        confirm(t, R::Service, "service");
      } else {
        require(parked && parked->ticket.grant == g);
        const auto data = parked->ticket;
        dispose(std::exchange(parked, nullptr));
        confirm(data, R::Data, "data");
      }
      source.returned(publish(create(Step::Released, g)));
      return;
    }
    require(t.step == Step::Data);
    lane.receive(g, std::span{m->bytes}.first(t.length));
    trace("verified", t);
    retained = lane.borrow(g);
    require(retained.size() == g.header.count &&
            retained.back().address.key ==
                std::min<uint64_t>(3 * g.header.serial, 7) - 1);
    if (control && g.header.serial == 2) {
      trace("hold-service", t);
    } else {
      retained = {};
      confirm(t, R::Service, "service");
    }
    if (!control && g.header.serial == 1) {
      parked = m;
      trace("hold-data", t);
    } else {
      dispose(m);
      confirm(t, R::Data, "data");
    }
    source.returned(publish(create(Step::Ack, g)));
  }
};

class Source : public CBase_Source {
  Grant a{}, b{}, current{};
  Transfer* parked = nullptr;
  std::array<PriorityRow, 3> rows{};
  void producer_return(Ticket t) {
    require(rows.front().address.key == 3 * (t.grant.header.serial - 1));
    rows = {};
    confirm(t, R::Producer, "producer");
  }
  void submit(Grant g) {
    current = g;
    auto* m = create(Step::Data, g);
    const auto t = m->ticket;
    // Canonical boundary score with mixing and influence both one.

    for (size_t i = 0; i < g.header.count; ++i) {
      auto& row = rows[i];
      row.address = {9007199254741009ULL, 3 * (g.header.serial - 1) + i};
      row.priority.fill(0xff);
      row.priority[0] = 0;
      row.priority[1] = row.priority[9] = 0xc0;
      row.priority[2] = row.priority[10] = 0x0f;
      std::fill(row.priority.begin() + 17, row.priority.end(), 0);
      row.priority.back() = static_cast<uint8_t>(row.address.key);
    }
    lane.submit(g, std::span{rows}.first(g.header.count),
                std::span{m->bytes}.first(t.length));
    trace("submit", t);
    if (g != b)
      confirm(t, R::Done, "done");
    destination.accept(publish(m));
  }

 public:
  Source(CkArgMsg* args) {
    require(CkNumPes() == 2 && CkNumNodes() == 1 && CkMyPe() == 0 &&
            args->argc == 2);
    control = std::strcmp(args->argv[1], "control") == 0;
    require(control || std::strcmp(args->argv[1], "data") == 0);
    delete args;
    source = thisProxy;
    std::printf("LIMIT %zu %zu %zu %zu\n", sizeof(Lane), charge,
                Lane::required(7, 2), sizeof(Ticket));
    CProxy_Sink::ckNew(publish(create(Step::Init)), 1);
  }
  void returned(Transfer* m) {
    const auto t = accept_transfer(m, 0);
    const auto g = t.grant;
    if (t.step == Step::Ready) {
      dispose(m);
      a = lane.reserve(8, 3).value();
      b = lane.reserve(9, 3).value();
      submit(a);
      return;
    }
    if (t.step == Step::Released) {
      require(g == (control ? b : a));
      dispose(m);
      confirm(t, R::Control, "control");
      require(!live && !lane.outstanding() && lane.success() != control &&
              lane.covered() == (control ? 0 : 7) && !transit.load());
      trace("drain", t);
      CkExit();
      return;
    }
    require(t.step == Step::Ack && g == current);
    confirm(t, R::Ack, "ack");
    if (control && g == a) {
      parked = m;
      trace("hold-control", t);
    } else {
      dispose(m);
      if ((!control && g != a) || (control && g != b))
        confirm(t, R::Control, "control");
    }
    if (g == a) {
      producer_return(t);
      submit(b);
      return;
    }
    if (g == b) {
      confirm(t, R::Done, "done");
      require(!lane.reserve(10, 1) && lane.live_bytes() == 416);
      trace("denied", t);
      if (control) {
        lane.cancel();
        trace("cancel", t);
        const auto old = parked->ticket;
        dispose(std::exchange(parked, nullptr));
        confirm(old, R::Control, "control");
        producer_return(t);
        destination.accept(publish(create(Step::Finish, b)));
      } else {
        producer_return(t);
        const auto c = lane.reserve(10, 1).value();
        require(c.slot == b.slot && lane.live_bytes() == 320);
        trace("admitted", {c, Step::Data, 0, 112});
        submit(c);
      }
      return;
    }
    producer_return(t);
    require(lane.covered() == 7 && !lane.success() && lane.outstanding() == 1);
    trace("covered-held", t);
    destination.accept(publish(create(Step::Finish, a)));
  }
};
#include "PriorityDelivery.def.h"
