// Distributed under the MIT License.
// See LICENSE.txt for details.

// Opt-in alternative main for PriorityDelivery.ci. Never register as CTest.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <source_location>
#include <utility>
#include "InjectedOwners.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerPriorities.hpp"
#ifndef OFFLINE
#include "PriorityDelivery.decl.h"
CProxy_Source source;
CProxy_Sink destination;
#else
struct CMessage_Transfer {};
#endif

using namespace screen_tiles;
using namespace screen_tiles::capture;
using Lane = PriorityLane;
using Arena = OwnerPriorities<2640, true>;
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

namespace {
constexpr uint64_t frame = 9007199254741009ULL;
constexpr size_t budget = 16832;
#ifdef OFFLINE
constexpr size_t extent = 384, charge = 400;
int worker = 0;
int pe() { return worker; }
#else
constexpr size_t extent = sizeof(envelope) + ALIGN_DEFAULT(sizeof(Transfer));
constexpr size_t charge = extent + sizeof(CmiChunkHeader);
int pe() { return CkMyPe(); }
#endif
static_assert(sizeof(Transfer) == 296 && extent == 384 && charge == 400);
static_assert(sizeof(Arena) == 12736 && sizeof(Ticket) == 88);
struct Channel {
  std::atomic<Transfer*> transit{};
  unsigned events = 0, serial = 0, live = 0, seq[2]{};
  bool cancel = false;
} channel;
struct Remote {
  Transfer* parked = nullptr;
  Lane::Packet service{};
  std::span<const uint8_t> held{};
  Grant grant{};
} remote;
struct Local {
  std::unique_ptr<Arena> arena;
  Grant a{}, b{}, current{};
  Transfer* parked = nullptr;
  unsigned packets = 0, tails = 0;
} local;
static_assert(sizeof(Channel) + sizeof(Remote) + sizeof(Local) <= 1024);
// Fixture lifetime is separate from transport, as in the serial test.
std::array<TileState, 6> tiles;
void need(bool ok, std::source_location loc = std::source_location::current()) {
  if (!ok) {
    std::fprintf(stderr, "FAIL %d %u\n", pe(), loc.line());
    std::abort();
  }
}
template <class F>
void reject(F f) {
  try {
    f();
  } catch (const std::invalid_argument&) {
    return;
  }
  need(false);
}
void event(const char* action, const Ticket& t) {
  auto& c = channel;
  auto& g = t.grant;
  auto& h = g.header;
  need(++c.events <= (c.cancel ? 128u : 18000u) && c.live <= 2);
  std::printf(
      "EV %u %d %u %s %u %u %zu %zu %lu %lu %lu %lu %lu %lu %lu %lu %u %zu\n",
      c.events, pe(), ++c.seq[pe()], action, t.id, unsigned(t.step), t.length,
      g.slot, h.version_phase, h.binding, h.generation, h.attempt, h.owner,
      h.serial, h.count, h.checksum, c.live, c.live * charge);
}
void state(const char* action, const Ticket& t) {
  need(pe() == 0);
  auto& a = *local.arena;
  event(action, t);
  need(a.live_bytes() <= 416);
  std::printf("STATE %u %zu %zu %u %u\n", channel.events, a.live_bytes(),
              a.covered(), a.pending(0), a.pending(1));
}
void confirm(const Ticket& t, R r, const char* name) {
  local.arena->confirm(t.grant, r);
  state(name, t);
}
Transfer* make(Step kind, Grant g = {}) {
  auto& c = channel;
  need(!c.transit.load() && c.live < 2 && c.serial < (c.cancel ? 10u : 1552u));
  auto* m = new Transfer;
  ++c.live;
  m->ticket = {
      g, kind, ++c.serial,
      (kind == Step::Data || kind == Step::Ack) ? 64 + 48 * g.header.count : 0};
  event("alloc", m->ticket);
  return m;
}
Transfer* publish(Transfer* m) {
  event("send", m->ticket);
  need(channel.transit.exchange(m) == nullptr);
  return m;
}
Ticket take(Transfer* m, int dest) {
  need(channel.transit.exchange(nullptr) == m && pe() == dest);
#ifndef OFFLINE
  need(CkMyNode() == 0);
#endif
  const auto t = m->ticket;
  need(t.id == channel.serial && int(t.id % 2) == dest && t.length <= 208);
  event("recv", t);
  return t;
}
void destroy(Transfer* m) {
  const auto t = m->ticket;
#ifndef OFFLINE
  auto* e = UsrToEnv(m);
  need(CmiGetReference(e) == 1 && e->getTotalsize() == extent &&
       CmiSize(e) == extent);
#endif
  event("sole", t);
  delete m;
  need(channel.live > 0);
  --channel.live;
  event("deleted", t);
}
uint64_t word(const uint8_t* p) {
  uint64_t v = 0;
  for (int j = 7; j >= 0; --j)
    v = v * 256 + p[j];
  return v;
}
void inspect(const Ticket& t, std::span<const uint8_t> bytes) {
  const auto& h = t.grant.header;
  need(h.count > 0 && h.count <= 3 && bytes.size() == 64 + 48 * h.count);
  const auto* p = bytes.data();
  need(word(p) == 258 && word(p + 8) == h.binding &&
       word(p + 16) == h.generation && word(p + 24) == h.attempt &&
       word(p + 32) == h.owner && word(p + 40) == h.serial &&
       word(p + 48) == h.count &&
       word(p + 56) == Lane::digest(bytes.subspan(64)));
  for (size_t i = 0; i < h.count; ++i) {
    const auto* row = p + 64 + 48 * i;
    need(word(row) == frame && word(row + 8) < 2640);
    char hex[97]{};
    for (size_t j = 0; j < 48; ++j)
      std::snprintf(hex + 2 * j, 3, "%02x", unsigned(row[j]));
    std::printf("ROW %u %zu %s\n", t.id, i, hex);
  }
}
Transfer* service(Transfer* m, const Ticket& t) {
  const auto g = t.grant;
  if (t.step == Step::Finish) {
    destroy(m);
    if (channel.cancel) {
      need(remote.grant == g && remote.held.size() == 208);
      need(word(remote.held.data() + 56) ==
           Lane::digest(remote.held.subspan(64)));
      remote.held = {};
      remote.service = {};
      event("last-read", t);
    } else {
      need(remote.parked && remote.parked->ticket.grant == g);
      destroy(std::exchange(remote.parked, nullptr));
    }
    return make(Step::Released, g);
  }
  need(t.step == Step::Data && remote.held.empty());
  std::copy_n(m->bytes.begin(), t.length, remote.service.begin());
  remote.held = std::span{remote.service}.first(t.length);
  inspect(t, remote.held);
  event("read", t);
  const bool park = !channel.cancel && g.header.serial == 1;
  const bool hold =
      channel.cancel && g.header.attempt == 1 && g.header.serial == 2;
  if (park) {
    need(!remote.parked);
    remote.parked = m;
    event("park-data", t);
  } else
    destroy(m);
  auto* ack = make(Step::Ack, g);
  std::copy(remote.held.begin(), remote.held.end(), ack->bytes.begin());
  if (hold) {
    remote.grant = g;
    event("park-view", t);
  } else {
    remote.held = {};
    remote.service = {};
    event("last-read", t);
  }
  return ack;
}
void blocked(const Ticket& t) {
  auto& a = *local.arena;
  reject([&] { a.close(); });
  reject([&] { a.begin(2, 1); });
  reject([&] { a.begin(1, 2); });
  reject([&] { a.with_scratch(Phase::Centers, [](auto) {}); });
  state("blocked", t);
}
Transfer* submit(Grant g) {
  auto& l = local;
  l.current = g;
  auto* m = make(Step::Data, g);
  const auto t = m->ticket;
  l.arena->export_wire(g, std::span{m->bytes}.first(t.length));
  ++l.packets;
  if (t.length == 112)
    ++l.tails;
  state("submit", t);
  confirm(t, R::Producer, "producer");
  if (g.header.serial != 2)
    confirm(t, R::Done, "done");
  if (g.header.attempt == 2) {
    reject([&] { l.arena->confirm(l.a, R::Done); });
    state("stale", t);
    l.arena->cancel();
    state("cancel", t);
  }
  return m;
}
void drain(const Ticket& t) {
  auto& l = local;
  need(channel.live == 0 && !channel.transit.load() && !l.parked);
  need(l.arena->success() != channel.cancel);
  state("drain", t);
  l.arena->close();
  l.arena->with_scratch(Phase::Direct,
                        [](auto scratch) { need(scratch.size() == 144); });
  event("closed", t);
}
#ifdef OFFLINE
void negative(const Ticket& t, const Lane::Packet& packet) {
  auto& a = *local.arena;
  auto g = t.grant;
  const auto bytes = std::span{packet}.first(t.length);
  reject([&] { a.accept_echo(g, bytes.first(t.length - 1)); });
  ++g.header.owner;
  reject([&] { a.accept_echo(g, bytes); });
  g = t.grant;
  ++g.header.attempt;
  reject([&] { a.accept_echo(g, bytes); });
  g = t.grant;
  for (size_t i = 64; i < t.length; ++i) {
    auto changed = packet;
    changed[i] ^= 1;
    auto digest = Lane::digest(std::span{changed}.subspan(64, t.length - 64));
    for (size_t k = 0; k < 8; ++k)
      changed[56 + k] = uint8_t(digest >> (8 * k));
    reject([&] { a.accept_echo(g, std::span{changed}.first(t.length)); });
  }
}
#endif
Transfer* returned_to_owner(Transfer* m, const Ticket& t) {
  auto& l = local;
  auto& a = *l.arena;
  auto g = t.grant;
  if (t.step == Step::Ready) {
    destroy(m);
    l.a = a.produce(tiles).value();
    return submit(l.a);
  }
  if (t.step == Step::Released) {
    need(g == (channel.cancel ? l.b : l.a));
    destroy(m);
    confirm(t, channel.cancel ? R::Service : R::Data,
            channel.cancel ? "service" : "data");
    confirm(t, R::Control, "control");
    drain(t);
    if (!channel.cancel)
      return nullptr;
    // Only a synthetic rebind, exactly as in the serial fixture.
    for (auto& tile : tiles)
      tile.live->plan.snapshot.attempt = 2;
    a.begin(1, 2);
    state("retry", t);
    return submit(a.produce(tiles).value());
  }
  need(t.step == Step::Ack && g == l.current);
  const bool first = g == l.a;
  const bool second = g.header.serial == 2;
  if (second)
    l.b = g;
#ifdef OFFLINE
  if (first || t.length == 112)
    negative(t, m->bytes);
#endif
  a.accept_echo(g, std::span{m->bytes}.first(t.length));
#ifdef OFFLINE
  reject([&] { a.accept_echo(g, std::span{m->bytes}.first(t.length)); });
#endif
  state("verified", t);
  confirm(t, R::Ack, "ack");
  if (second)
    confirm(t, R::Done, "done");
  if (!(channel.cancel && second))
    confirm(t, R::Service, "service");
  if (!first || channel.cancel)
    confirm(t, R::Data, "data");
  if (channel.cancel && first) {
    l.parked = m;
    event("park-ack", t);
  } else {
    destroy(m);
  }
  if (first)
    return submit(a.produce(tiles).value());
  if (channel.cancel && second) {
    need(a.live_bytes() == 416 && !a.produce(tiles));
    state("denied", t);
    a.cancel();
    state("cancel", t);
    blocked(t);
    const auto old = l.parked->ticket;
    destroy(std::exchange(l.parked, nullptr));
    confirm(old, R::Control, "control");
    blocked(t);
    return make(Step::Finish, g);
  }
  if (channel.cancel) {
    need(g.header.attempt == 2 && a.covered() == 0);
    confirm(t, R::Control, "control");
    drain(t);
    return nullptr;
  }
  constexpr std::array<unsigned, 5> before_tail{189, 348, 592, 695, 773};
  const bool pressure = std::find(before_tail.begin(), before_tail.end(),
                                  l.packets) != before_tail.end();
  if (pressure) {
    need(a.live_bytes() == 416 && !a.produce(tiles));
    state("denied", t);
  }
  confirm(t, R::Control, "control");
  auto next = a.produce(tiles);
  if (pressure)
    need(next && next->header.count == 1 && a.live_bytes() == 320);
  if (next) {
    need(next->slot == l.b.slot);
    return submit(*next);
  }
  need(l.packets == 774 && l.tails == 5 && a.covered() == 2312 && !a.success());
  blocked(t);
  return make(Step::Finish, l.a);
}
Transfer* start(bool cancel) {
  channel.cancel = cancel;
  auto c = screen_tiles::test::inject_margin(tiles);
  need(c.frame == 4398052664007164070ULL && c.snapshot.image->frame == frame &&
       c.keys() == 2312);
  const auto binding =
      RetentionPlan::bind(*c.snapshot.image, c.snapshot.operation, c.frame,
                          retention::Refinement)
          .binding();
  std::array<uint8_t, 2640> plan{};
  auto layout = c.layout();
  for (size_t p = 0; p < 198; ++p)
    for (const auto& tap : layout.plane()->occurrences(p))
      if (tap.weight > 0)
        plan.at(tap.key) = 1 + layout.sample_owner(tap.key);
  for (size_t q = 0; q < plan.size(); ++q)
    if (tiles[layout.sample_owner(q)].live->selected(q))
      std::printf("MASK %zu\n", q);
  need(Arena::required(plan.size()) == budget);
  const auto envelope_limit = retention::multiply(2, 512);
  need(retention::add(sizeof(Arena), retention::add(envelope_limit, 3072)) ==
       budget);
#ifdef OFFLINE
  reject([&] { Arena::create(budget - 1, frame, binding, 6, plan); });
  bool overflow = false;
  try {
    Arena::required(SIZE_MAX);
  } catch (const std::overflow_error&) {
    overflow = true;
  }
  need(overflow);
  std::array<uint8_t, 8> empty{}, coverage{};
  Lane zero(coverage, Lane::required(8, 2), frame, binding, 1, 1, empty);
  need(zero.success() && zero.outstanding() == 0);
#endif
  local.arena = Arena::create(budget, frame, binding, 6, plan);
  local.arena->begin(1, 1);
  std::printf("LIMIT %zu %zu %zu %zu %zu %zu %zu %zu %lu\n", budget,
              sizeof(Arena), Arena::working_bytes(), charge, sizeof(Ticket),
              sizeof(Local), sizeof(Remote), sizeof(Channel), binding);
  return make(Step::Init);
}
void finish() {
  need(!channel.live && !channel.transit.load());
  need(local.packets == (channel.cancel ? 3u : 774u));
  local.arena.reset();
  std::printf("PASS %u %u %u %u\n", channel.events, channel.serial,
              local.packets, local.tails);
  std::fflush(stdout);
}
bool mode(const char* name) {
  need(!std::strcmp(name, "data") || !std::strcmp(name, "control"));
  return !std::strcmp(name, "control");
}
}  // namespace
#ifdef OFFLINE
int main(int argc, char** argv) {
  need(argc == 2);
  auto* m = publish(start(mode(argv[1])));
  while (m) {
    worker = 1 - worker;
    const auto t = take(m, worker);
    if (t.step == Step::Init) {
      destroy(m);
      m = make(Step::Ready);
    } else
      m = worker ? service(m, t) : returned_to_owner(m, t);
    if (m)
      publish(m);
  }
  finish();
}
#else
class Sink : public CBase_Sink {
 public:
  Sink(Transfer* m) {
    need(take(m, 1).step == Step::Init);
    destroy(m);
    destination = thisProxy;
    source.returned(publish(make(Step::Ready)));
  }
  void accept(Transfer* m) {
    auto t = take(m, 1);
    auto* next = service(m, t);
    source.returned(publish(next));
  }
};
class Source : public CBase_Source {
 public:
  Source(CkArgMsg* args) {
    need(CkNumPes() == 2 && CkNumNodes() == 1 && pe() == 0 && args->argc == 2);
    bool cancel = mode(args->argv[1]);
    delete args;
    source = thisProxy;
    CProxy_Sink::ckNew(publish(start(cancel)), 1);
  }
  void returned(Transfer* m) {
    auto t = take(m, 0);
    if (auto* next = returned_to_owner(m, t))
      destination.accept(publish(next));
    else {
      finish();
      CkExit();
    }
  }
};
#include "PriorityDelivery.def.h"
#endif
