// Distributed under the MIT License.
// See LICENSE.txt for details.

// Private alternative main for PriorityDelivery.ci, linked with Test_Companion.
#include "TestTrace.hpp"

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
#include "ParallelAlgorithms/RayTracer/ScreenTiles/PriorityDiscovery.hpp"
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
using R = Lane::Return;
using Arena = PriorityDiscovery<2640, 6>;
enum class Step {
  Init,
  Ready,
  Pull,
  Rows,
  Data,
  Echo,
  Proof,
  End,
  Exhausted,
  Finish,
  Released
};
struct Ticket {
  Grant g{};
  Step step{};
  unsigned id{};
  size_t cursor{}, length{};
  bool operator==(const Ticket&) const = default;
};
class Transfer : public CMessage_Transfer {
 public:
  Ticket t{};
  Lane::Packet bytes{};
};

// Split only the synchronous pull at the request and result boundaries.
// The real discovery object owns geometry, roster, credits and verification.
namespace screen_tiles::capture {
struct DiscoveryTest {
  static size_t tile(Arena& a) { return a.s_.tile; }
  static unsigned pending(Arena& a, size_t slot) {
    return a.active().pending(slot);
  }
  static size_t count(Arena& a) {
    const auto& o = a.owner(tile(a));
    Arena::require(!o.terminal && o.expected >= o.issued);
    return std::min<size_t>(3, o.expected - o.issued);
  }
  static std::optional<Grant> reserve(Arena& a) {
    auto& lane = a.active();
    Arena::require(!lane.cancelled() && count(a));
    return lane.reserve(tile(a), count(a));
  }
  static void advance(Arena& a, const Ticket& t) {
    auto& s = a.s_;
    Arena::require(t.g.header.owner == s.tile && t.cursor >= s.cursor &&
                   t.cursor - s.cursor <= 2640 - s.visits.local);
    s.visits.local += t.cursor - s.cursor;
    s.cursor = t.cursor;
  }
  static void terminal(Arena& a, const Ticket& t) {
    Arena::require(!count(a) && !t.g.header.count);
    advance(a, t);
    a.terminal(t.g.header.owner, t.g.header.generation, t.g.header.attempt);
  }
  static void submit(Arena& a, const Ticket& t, std::span<const uint8_t> body) {
    auto& s = a.s_;
    const auto n = count(a);
    Arena::require(n && n == t.g.header.count && t.g.header.owner == s.tile &&
                   body.size() == 64 + 48 * n);
    auto& o = a.owners_.at(s.tile);
    auto last = o.last;
    for (size_t i = 0; i < n; ++i) {
      auto& row = s.scratch[i];
      std::memcpy(&row, body.data() + 64 + 48 * i, 48);
      const auto q = row.address.key;
      Arena::require(q < 2640 && a.eligible(q) &&
                     s.layout.sample_owner(q) == s.tile &&
                     ((!i && !o.issued) || last < q));
      last = q;
    }
    auto out = a.body(t.g);
    a.active().submit(t.g, std::span{s.scratch}.first(n), out);
    Arena::require(std::equal(body.begin(), body.end(), out.begin()));
    advance(a, t);
    o.issued += n;
    s.visits.checked += n;
    o.last = last;
  }
};
}  // namespace screen_tiles::capture

namespace {
using Access = DiscoveryTest;
constexpr size_t frame = 9007199254741009ULL, binding = 3180866542507813193ULL;
constexpr size_t extra = 2 * 512 + 3072 + 2 * 4 * 4096, budget = 14336 + extra;
static_assert(std::endian::native == std::endian::little);
static_assert(sizeof(Arena) == 12288 && sizeof(Ticket) == 96 &&
              sizeof(Transfer) == 304);
#ifdef OFFLINE
int worker = 0;
int pe() { return worker; }
#else
int pe() { return CkMyPe(); }
static_assert(sizeof(envelope) == 80 &&
              ALIGN_DEFAULT(sizeof(Transfer)) == 304 &&
              sizeof(CmiChunkHeader) == 16);
#endif
void need(bool ok, std::source_location loc = std::source_location::current()) {
  if (!ok) {
    std::fprintf(stderr, "FAIL %d %u\n", pe(), loc.line());
    std::abort();
  }
}
void check(bool ok) {
  if (!ok)
    throw std::invalid_argument("Split delivery");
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

// In-place setup handoff. After Init publication only the assigned endpoint
// accesses a tile. No TileState pointer or view travels in any message.
std::array<TileState, 6> frozen;
struct Producer {
  size_t cursor{}, last{};
  bool assigned{}, terminal{};
  Grant evidence{};
  Lane::Packet original{};
  bool held{};
};
struct Endpoint {
  std::array<Producer, 3> owners{};
  unsigned depth{}, peak{};
};
std::array<Endpoint, 2> endpoints;
struct Authority {
  std::unique_ptr<Arena> a;
  Grant current{}, first{};
  size_t serial{};
} central;
struct Channel {
  std::atomic<unsigned> transit{};
  Ticket expected{};
  unsigned id{}, events{}, live{}, seq[2]{};
} bus;
Transfer* parked = nullptr;
constexpr auto fixed =
    sizeof(endpoints) + sizeof(central) + sizeof(bus) + sizeof(parked);
static_assert(fixed <= 3072);
#ifndef OFFLINE
static_assert(fixed + sizeof(source) + sizeof(destination) <= 3072);
#endif
int target(const Ticket& t) {
  switch (t.step) {
    case Step::Init:
    case Step::Data:
    case Step::Finish:
      return 1;
    case Step::Pull:
    case Step::Echo:
    case Step::End:
      return int(t.g.header.owner % 2);
    default:
      return 0;
  }
}
void event(const char* name, const Ticket& t) {
  auto& h = t.g.header;
  need(++bus.events <= 40000 && bus.live <= 2);
  ++bus.seq[pe()];
  if (screen_tiles::test_trace())
    std::printf(
        "E %u %d %u %s %u %d %lu %lu %lu %lu %lu %lu %lu %lu %zu %zu %u\n",
        bus.events, pe(), bus.seq[pe()], name, t.id, int(t.step), t.g.slot,
        h.version_phase, h.binding, h.generation, h.attempt, h.owner, h.serial,
        h.count, t.cursor, t.length, bus.live);
}
Transfer* make(Step step, Grant g = {}, size_t cursor = 0,
               std::span<const uint8_t> body = {}) {
  need(!bus.transit.load() && bus.live < 2 && bus.id < 3886 &&
       body.size() <= 208);
  auto* m = new Transfer;
  ++bus.live;
  m->t = {g, step, ++bus.id, cursor, body.size()};
  std::copy(body.begin(), body.end(), m->bytes.begin());
  if (screen_tiles::test_trace())
    std::printf("NEW %u %p\n", bus.id, static_cast<void*>(m));
  event("alloc", m->t);
  return m;
}
void destroy(Transfer* m) {
  const auto t = m->t;
#ifndef OFFLINE
  auto* e = UsrToEnv(m);
  need(CmiGetReference(e) == 1 && CmiSize(e) == 384 &&
       e->getTotalsize() == 384);
#endif
  if (screen_tiles::test_trace())
    std::printf("FINAL %u %p\n", t.id, static_cast<void*>(m));
  event("sole", t);
  delete m;
  --bus.live;
  event("delete", t);
}
Transfer* publish(Transfer* m) {
  bus.expected = m->t;
  event("send", m->t);
  need(bus.transit.exchange(m->t.id) == 0);
  return m;
}
void route(const Ticket& t, int dest) {
  check(t == bus.expected && target(t) == dest && t.length <= 208);
  if (t.step == Step::Init || t.step == Step::Ready) {
    check(t.g == Grant{} && !t.length);
    return;
  }
  const auto& h = t.g.header;
  check(h.version_phase == 258 && h.binding == binding && h.generation == 1 &&
        h.attempt == 1 && h.owner < 6 && h.count <= 3 && !h.checksum &&
        t.g.slot < 2);
  const bool end = t.step == Step::End || t.step == Step::Exhausted;
  check(end == (h.count == 0));
  const bool body = t.step >= Step::Rows && t.step <= Step::Proof;
  check(t.length == (body ? 64 + 48 * h.count : 0));
}
void validate(const Grant& g, std::span<const uint8_t> b) {
  check(b.size() == 64 + 48 * g.header.count);
  auto h = g.header;
  h.checksum = Lane::digest(b.subspan(64));
  check(!std::memcmp(&h, b.data(), 64));
}
void compare(const Producer& p, const Ticket& t, std::span<const uint8_t> b) {
  check(p.held && p.evidence == t.g && p.cursor == t.cursor);
  validate(t.g, b);
  check(std::equal(b.begin(), b.end(), p.original.begin()));
}
void assign() {
  for (size_t i = static_cast<size_t>(pe()); i < 6; i += 2) {
    const auto& x = frozen[i];
    need(x.work.use_count() == 1 && x.live.use_count() == 1 && x.live->mask &&
         !x.probe);
    auto& p = endpoints[static_cast<size_t>(pe())].owners[i / 2];
    need(!std::exchange(p.assigned, true));
    if (screen_tiles::test_trace()) {
      size_t bytes = 0;
      auto storage = x.storage();
      for (auto v : storage)
        bytes += v[1];
      const auto& mask = *x.live->mask;
      std::printf("OWN %d %zu %zu %zu %zu %zu\n", pe(), i, bytes,
                  storage[12][1], storage[5][1], mask.bytes().size());
      for (size_t j = 0; j < mask.bytes().size(); ++j) {
        for (size_t k = 0; k < 8; ++k) {
          const auto q = 8 * mask.center_at(j) + k;
          std::printf("BIT %zu %zu %d\n", i, q, int(x.live->selected(q)));
        }
      }
    }
  }
}
Transfer* produce(const Ticket& t) {
  const auto& h = t.g.header;
  auto& p = endpoints[static_cast<size_t>(pe())].owners.at(h.owner / 2);
  check(p.assigned && !p.terminal && !p.held && t.cursor == p.cursor &&
        (h.count ? h.serial > p.last : h.serial >= p.last));
  auto next = [&] {
    return next_priority(frozen[h.owner], h.owner, h.generation, h.attempt,
                         frame, h.binding, p.cursor);
  };
  if (!h.count) {
    check(!next());
    p.terminal = true;
    event("empty", t);
    return make(Step::Exhausted, t.g, p.cursor);
  }
  for (size_t i = 0; i < h.count; ++i) {
    auto row = next().value();
    std::memcpy(p.original.data() + 64 + 48 * i, &row, 48);
  }
  auto body = std::span{p.original}.first(64 + 48 * h.count);
  auto header = h;
  header.checksum = Lane::digest(body.subspan(64));
  std::memcpy(body.data(), &header, 64);
  p.evidence = t.g;
  p.last = h.serial;
  p.held = true;
  event("produced", t);
  return make(Step::Rows, t.g, p.cursor, body);
}
void state(const char* name, const Ticket& t) {
  auto& a = *central.a;
  event(name, t);
  need(a.live_bytes() <= 416);
  if (screen_tiles::test_trace())
    std::printf("STATE %u %zu %zu %u %u\n", bus.events, a.live_bytes(),
                a.covered(), Access::pending(a, 0), Access::pending(a, 1));
}
void confirm(const Ticket& t, R r, const char* name) {
  central.a->confirm(t.g, r);
  state(name, t);
}
void blocked(const Ticket& t) {
  auto& a = *central.a;
  reject([&] { a.close(); });
  reject([&] { a.begin(1, 2); });
  reject([&] { a.with_scratch(Phase::Direct, [](auto) {}); });
  state("blocked", t);
}
Transfer* request(const Ticket& cause) {
  auto& a = *central.a;
  const auto tile = Access::tile(a);
  if (tile == 6) {
    need(a.covered() == 2312 && a.live_bytes() == 208 && !a.success() &&
         !a.visits().audit);
    blocked(cause);
    return make(Step::Finish, central.first);
  }
  if (!Access::count(a)) {
    auto end = central.current;
    end.header.owner = tile;
    end.header.count = 0;
    central.current = end;
    return make(Step::End, end, a.cursor());
  }
  const auto g = Access::reserve(a).value();
  need(g.header.serial == ++central.serial &&
       g.slot == size_t(central.serial > 1));
  central.current = g;
  if (central.serial == 1)
    central.first = g;
  auto* m = make(Step::Pull, g, a.cursor());
  state("reserve", m->t);
  return m;
}
Transfer* handle(Transfer* m) {
  need(bus.transit.exchange(0) == m->t.id);
  const auto t = m->t;
  const auto g = t.g;
  const auto& h = g.header;
  route(t, pe());
#ifdef OFFLINE
  reject([&] { route(t, 1 - pe()); });
  auto wrong = t;
  ++wrong.g.header.serial;
  reject([&] { route(wrong, pe()); });
  wrong = t;
  wrong.g.header.owner ^= 1;
  reject([&] { route(wrong, pe()); });
  wrong = t;
  wrong.step = t.step == Step::Echo ? Step::Proof : Step::Echo;
  reject([&] { route(wrong, pe()); });
#endif
  if (screen_tiles::test_trace())
    std::printf("ARRIVE %u %p\n", t.id, static_cast<void*>(m));
  event("recv", t);
  if (screen_tiles::test_trace())
    std::printf("DEPTH %u %u\n", t.id,
                endpoints[static_cast<size_t>(pe())].depth);
  Lane::Packet copy{};
  if (t.length) {
    std::copy_n(m->bytes.begin(), t.length, copy.begin());
    if (screen_tiles::test_trace()) {
      std::printf("WIRE %u ", t.id);
      for (size_t j = 0; j < t.length; ++j)
        std::printf("%02x", unsigned(copy[j]));
      std::printf("\n");
    }
  }
  auto body = std::span{copy}.first(t.length);
  if (t.length)
    validate(g, body);
  event("read", t);
  if (t.step == Step::Data && h.serial == 1) {
    need(!parked);
    parked = m;
    event("park", t);
  } else
    destroy(m);
  switch (t.step) {
    case Step::Init:
      assign();
      return make(Step::Ready);
    case Step::Pull:
    case Step::End:
      return produce(t);
    case Step::Data: {
      auto* next = make(Step::Echo, g, t.cursor, body);
      copy = {};
      event("service-end", t);
      return next;
    }
    case Step::Echo: {
      auto& p = endpoints[static_cast<size_t>(pe())].owners.at(h.owner / 2);
#ifdef OFFLINE
      auto altered = copy;
      altered[80] ^= 1;
      auto repaired = h;
      repaired.checksum =
          Lane::digest(std::span{altered}.subspan(64, t.length - 64));
      std::memcpy(altered.data(), &repaired, 64);
      auto bad = std::span{altered}.first(t.length);
      validate(g, bad);
      reject([&] { compare(p, t, bad); });
#endif
      compare(p, t, body);
      event("matched", t);
      p.original = {};
      p.held = false;
      p.evidence = {};
#ifdef OFFLINE
      reject([&] { compare(p, t, body); });
#endif
      return make(Step::Proof, g, t.cursor, body);
    }
    case Step::Finish:
      need(parked && parked->t.g == g);
      destroy(std::exchange(parked, nullptr));
      return make(Step::Released, g);
    default:
      break;
  }
  need(pe() == 0);
  auto& a = *central.a;
  if (t.step == Step::Ready)
    return request(t);
  if (t.step == Step::Released) {
    need(g == central.first && !bus.live);
    confirm(t, R::Data, "data");
#ifdef OFFLINE
    reject([&] { a.confirm(t.g, R::Data); });
    reject([&] { a.close(); });
    reject([&] { a.with_scratch(Phase::Direct, [](auto) {}); });
#endif
    confirm(t, R::Control, "control");
    need(a.success());
    a.close();
    const auto v = a.visits();
    need(v.candidates == 39600 && v.positive == 19930 && v.census == 2640 &&
         v.checked == 2312 && v.local == 2640 && v.audit == 2640);
    a.with_scratch(Phase::Direct,
                   [](auto scratch) { need(scratch.size() == 144); });
#ifdef OFFLINE
    a.begin(1, 2);
    reject([&] { a.receive(g, body); });
    reject([&] { a.confirm(g, R::Control); });
    auto unused = Access::reserve(a).value();
    need(unused.header.attempt == 2);
    a.cancel();
    need(!a.live_bytes());
    a.close();
    std::fprintf(stderr,
                 "stale after drain and producing cancellation passed\n");
#endif
    event("closed", t);
    need(bus.id == 3886 && central.serial == 774);
    std::printf("PASS %u %u %zu %zu %zu %zu %zu %zu\n", bus.id, bus.events,
                v.candidates, v.positive, v.census, v.local, v.checked,
                v.audit);
    std::fflush(stdout);
    return nullptr;
  }
  check(g == central.current);
  if (t.step == Step::Exhausted) {
    Access::terminal(a, t);
    event("terminal", t);
    return request(t);
  }
  if (t.step == Step::Rows) {
    Access::submit(a, t, body);
    confirm(t, R::Done, "done");
    return make(Step::Data, g, t.cursor, body);
  }
  check(t.step == Step::Proof && t.cursor == a.cursor());
  a.receive(g, body);
  copy = {};
  state("verified", t);
  confirm(t, R::Producer, "producer");
  confirm(t, R::Service, "service");
  confirm(t, R::Ack, "ack");
  if (h.serial == 1)
    return request(t);
  confirm(t, R::Data, "data");
#ifdef OFFLINE
  reject([&] { a.confirm(t.g, R::Data); });
  reject([&] { a.close(); });
  reject([&] { a.with_scratch(Phase::Direct, [](auto) {}); });
#endif
  if (Access::count(a) == 1) {
    const auto before = a.cursor();
    need(a.live_bytes() == 416 && !Access::reserve(a) && before == a.cursor() &&
         central.serial == h.serial);
    state("denied", t);
  }
  confirm(t, R::Control, "control");
  return request(t);
}
Transfer* start() {
  auto c = test::inject_margin(frozen);
  need(c.frame == 4398052664007164070ULL && c.snapshot.image->frame == frame &&
       c.keys() == 2312 && c.width == 18 && c.height == 11 && c.side == 7);
  auto create = [&](size_t n) {
    check(n >= extra);
    return Arena::create(n - extra, c);
  };
#ifdef OFFLINE
  reject([&] { create(budget - 1); });
  try {
    retention::add(Arena::required(2640, 6), SIZE_MAX);
    need(false);
  } catch (const std::overflow_error&) {
  }
#endif
  central.a = create(budget);
  auto& a = *central.a;
  a.begin(1, 1);
  std::printf("LIMIT %zu %zu %zu %zu %zu %zu %zu %zu %zu\n", budget,
              sizeof(Arena), sizeof(Producer), sizeof(Endpoint),
              sizeof(Authority), sizeof(Channel), sizeof(Transfer),
              sizeof(TileState), fixed);
  auto layout = c.layout();
  if (screen_tiles::test_trace())
    for (size_t q = 0; q < 2640; ++q)
      std::printf("MEMBER %zu %zu %d\n", q, layout.sample_owner(q),
                  int(a.eligible(q)));
  assign();
  return make(Step::Init);
}
// Separate depth guard survives publication. No handler state or message
// is read after send. Same-worker calls may nest only along local edges.
struct Entry {
  Endpoint& e = endpoints[static_cast<size_t>(pe())];
  Entry() {
    need(++e.depth <= 4);
    e.peak = std::max(e.peak, e.depth);
  }
  ~Entry() { --e.depth; }
};
}  // namespace
#ifdef OFFLINE
namespace {
Transfer* local_call(Transfer* m) {
  Entry guard;
  auto* next = handle(m);
  if (!next)
    return nullptr;
  publish(next);
  return target(next->t) == pe() ? local_call(next) : next;
}
}  // namespace
int main() {
  auto* m = publish(start());
  while (m) {
    worker = target(m->t);
    m = local_call(m);
  }
  need(endpoints[0].peak >= 3 && endpoints[1].peak >= 2);
  if (screen_tiles::test_trace())
    std::fprintf(stderr, "nested %u %u\n", endpoints[0].peak,
                 endpoints[1].peak);
}
#else
namespace {
void send_next(Transfer* m) {
  if (!m) {
    CkExit();
    return;
  }
  if (target(m->t))
    destination.accept(publish(m));
  else
    source.returned(publish(m));
}
}  // namespace
class Sink : public CBase_Sink {
 public:
  Sink(Transfer* m) {
    need(pe() == 1 && CkMyNode() == 0);
    Entry guard;
    destination = thisProxy;
    send_next(handle(m));
  }
  void accept(Transfer* m) {
    need(pe() == 1);
    Entry guard;
    send_next(handle(m));
  }
};
class Source : public CBase_Source {
 public:
  Source(CkArgMsg* args) {
    need(pe() == 0 && CkNumNodes() == 1 && CkNumPes() == 2 && args->argc == 2 &&
         !std::strcmp(args->argv[1], "split"));
    delete args;
    source = thisProxy;
    CProxy_Sink::ckNew(publish(start()), 1);
  }
  void returned(Transfer* m) {
    need(pe() == 0);
    Entry guard;
    send_next(handle(m));
  }
};
#include "PriorityDelivery.def.h"
#endif
