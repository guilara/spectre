// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "TestTrace.hpp"

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <limits>
#include <memory>
#include <optional>
#include <pup.h>
#include <span>
#include <stdexcept>
#include "DataStructures/DataBox/Tag.hpp"
#include "Framework/ActionTesting.hpp"
#include "Framework/TestHelpers.hpp"
#include "Parallel/Phase.hpp"
#include "Parallel/PhaseDependentActionList.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerMask.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

namespace {
using namespace screen_tiles;
// Private, serialized event loop. No proxies, files or renderer actions.
namespace diagnostic {
using capture::Credits;
using capture::Grant;
using capture::Phase;
constexpr size_t batch = 3;
constexpr size_t stride = sizeof(capture::PriorityRow);
constexpr size_t header = sizeof(capture::Header);
constexpr uint64_t observation = (1ULL << 53) + 17;
constexpr std::array<size_t, 7> owners{0, 0, 0, 64, 64, 64, 1};

void require(bool ok) {
  if (!ok)
    throw std::logic_error("Invalid local diagnostic transition");
}

size_t bytes(size_t count) {
  const auto n = retention::add(header, retention::multiply(count, stride));
  require(count && count <= batch);
  return n;
}

// Same little-endian ticket and priority rows as the private v2 companion.
// The trusted envelope length is local, never taken from the wire.
struct Packet {
  std::array<uint8_t, header + batch * stride> data{};
  size_t length = 0;
  void put(size_t offset, uint64_t word) {
    for (size_t i = 0; i < 8; ++i)
      data.at(offset + i) = static_cast<uint8_t>(word >> (8 * i));
  }
  uint64_t get(size_t offset) const {
    uint64_t word = 0;
    for (size_t i = 0; i < 8; ++i)
      word |= uint64_t(data.at(offset + i)) << (8 * i);
    return word;
  }
  uint64_t checksum() const {
    image::detail::Hash hash{};
    hash.append(data.data() + header, length - header);
    return hash.value;
  }
  void pup(PUP::er& p) {
    require(length >= header && length <= data.size());
    p(data.data(), header);
    require(bytes(get(48)) == length);
    p(data.data() + header, length - header);
  }
};

enum class Half { Sender, Service };
enum class State { Free, Reserved, Queued, Reading, Returned, Lost };
struct Cell {
  Packet source{}, decoded{};
  std::array<uint8_t, header + batch * stride> packed{}, incoming{};
  // Indexed completion queue. No enqueue on a repeated notification.
  std::optional<Grant> sender{}, service{};
  State state = State::Free;
  size_t first = 0;
};

class Lane {
 public:
  static std::unique_ptr<Lane> create(size_t limit) {
    require(limit >= sizeof(Lane));
    return std::unique_ptr<Lane>(new Lane{});
  }
  bool drained() const {
    return !busy && (!credits || credits->outstanding() == 0) &&
           std::all_of(cells.begin(), cells.end(), [](const Cell& c) {
             return c.state == State::Free && !c.sender && !c.service;
           });
  }
  bool complete() const {
    return credits && !credits->cancelled() && drained() &&
           std::all_of(seen.begin(), seen.begin() + expected,
                       [](bool v) { return v; });
  }
  void begin(size_t next, size_t count) {
    require(next > generation && count <= owners.size() && drained() &&
            (!credits || credits->cancelled() || complete()));
    const auto model =
        capture::layout(Phase::Priorities, 2, 1, 0, 2, 2, batch, batch);
    require(model.packet == capture::aligned(bytes(batch)) &&
            sizeof(Lane) <= model.bytes());
    credits.emplace(std::span<Credits::Slot>(slots), model, model.bytes(),
                    Phase::Priorities, observation, next, 1, batch);
    generation = next;
    expected = count;
    seen.fill(false);
    trace("begin");
  }
  std::optional<Grant> reserve(size_t first, size_t count) {
    bytes(count);
    require(credits && !credits->cancelled() && first < expected &&
            count <= expected - first && !complete());
    for (size_t j = 0; j < count; ++j)
      require(owners[first + j] == owners[first]);
    auto g = credits->acquire(owners[first], count);
    if (g) {
      auto& c = cells.at(g->slot);
      require(c.state == State::Free);
      c.state = State::Reserved;
      c.first = first;
    }
    trace(g ? "reserve" : "pressure");
    return g;
  }
  void send(const Grant& g) {
    require(credits && credits->producing(g));
    auto& c = cells.at(g.slot);
    require(c.state == State::Reserved);
    auto& p = c.source;
    const auto& h = g.header;
    p.length = bytes(h.count);
    size_t offset = 0;
    for (auto word : {h.version_phase, h.binding, h.generation, h.attempt,
                      h.owner, h.serial, h.count}) {
      p.put(offset, word);
      offset += 8;
    }
    for (size_t j = 0; j < h.count; ++j) {
      const auto key = c.first + j;
      const auto row = header + j * stride;
      p.put(row, observation);
      p.put(row + 8, key);
      const auto digits = priority(Score{true, double(generation), 1.}, key);
      std::copy(digits.begin(), digits.end(), p.data.data() + row + 16);
      std::fill_n(p.data.data() + row + 41, 7, 0);
    }
    p.put(56, p.checksum());
    PUP::sizer size;
    size | p;
    require(size.size() == p.length);
    PUP::toMem pack(c.packed.data());
    pack | p;
    require(pack.size() == p.length);
    std::copy_n(c.packed.data(), p.length, c.incoming.data());
    credits->submit(g);
    c.sender = g;
    c.state = State::Queued;
    trace("queued");
  }
  // A delayed reader borrows decoded storage until finish returns. A failed
  // decode still owes the service handback.
  void read(const Grant& g, bool corrupt = false) {
    auto& c = match(g);
    require(!busy && c.state == State::Queued);
    busy = true;
    c.state = State::Reading;
    auto& p = c.decoded;
    p.length = bytes(g.header.count);
    if (corrupt)
      c.incoming[header] ^= 1;
    try {
      PUP::fromMem unpack(c.incoming.data());
      unpack | p;
      const auto& h = g.header;
      require(unpack.size() == p.length && p.get(0) == h.version_phase &&
              p.get(8) == h.binding && p.get(16) == h.generation &&
              p.get(24) == h.attempt && p.get(32) == h.owner &&
              p.get(40) == h.serial && p.get(48) == h.count &&
              p.get(56) == p.checksum());
    } catch (...) {
      cancel();
      throw;
    }
    trace("reading");
  }
  void finish(const Grant& g) {
    auto& c = match(g);
    require(busy && c.state == State::Reading);
    if (!credits->cancelled()) {
      const auto& p = c.decoded;
      for (size_t j = 0; j < g.header.count; ++j) {
        const auto row = header + j * stride;
        const auto key = p.get(row + 8);
        if (key != c.first + j || key >= expected || seen[key] ||
            owners[key] != g.header.owner || p.get(row) != observation ||
            p.data[row + 16] != 0 ||
            big(p, row + 17) != ~std::bit_cast<uint64_t>(1.) ||
            big(p, row + 25) != ~std::bit_cast<uint64_t>(double(generation)) ||
            big(p, row + 33) != key ||
            !std::all_of(p.data.data() + row + 41, p.data.data() + row + 48,
                         [](uint8_t v) { return v == 0; })) {
          cancel();
          break;
        }
        seen[key] = true;
      }
    }
    busy = false;
    c.state = State::Returned;
    c.service = g;
    trace("returned");
  }
  void dispatch(const Grant& g, Half which) {
    auto& c = match(g);
    auto& event = which == Half::Sender ? c.sender : c.service;
    require(event && *event == g);
    event.reset();
    if (which == Half::Sender) {
      // Only the independent incoming copy can be used from here on.
      c.source.data.fill(0xff);
      c.packed.fill(0xff);
    }
    if (!c.sender && !c.service && c.state == State::Returned) {
      credits->release(g);
      c.state = State::Free;
    }
    trace(which == Half::Sender ? "sender" : "service");
  }
  void cancel() {
    require(credits.has_value());
    // Only this synchronous producer exists. No borrow survives send().
    credits->cancel();
    for (auto& c : cells)
      if (c.state == State::Reserved)
        c.state = State::Free;
    trace("cancel");
  }
  void lose_confirmation(const Grant& g) {
    auto& c = match(g);
    require(c.service.has_value());
    c.service.reset();
    c.state = State::Lost;
    cancel();
    trace("lost");
  }

 private:
  Lane() = default;
  static uint64_t big(const Packet& p, size_t offset) {
    uint64_t word = 0;
    for (size_t i = 0; i < 8; ++i)
      word = (word << 8) | p.data.at(offset + i);
    return word;
  }
  Cell& match(const Grant& g) {
    require(g.slot < slots.size() && slots[g.slot].grant == g &&
            (slots[g.slot].state == Credits::State::Submitted ||
             slots[g.slot].state == Credits::State::Cancelling));
    return cells[g.slot];
  }
  void trace(const char* action) const {
    size_t live = 0, callbacks = 0, queued = 0, wire = 0;
    for (size_t i = 0; i < cells.size(); ++i) {
      const auto& c = cells[i];
      if (c.state != State::Free) {
        ++live;
        if (screen_tiles::test_trace())
          wire += bytes(slots[i].grant.header.count);
      }
      callbacks += size_t(bool(c.sender)) + size_t(bool(c.service));
      queued += size_t(c.state == State::Queued);
    }
    require(credits->outstanding() == live && callbacks <= 4 && queued <= 2);
    if (screen_tiles::test_trace())
      std::printf(
          "QUEUE gen=%zu event=%s grants=%zu wire=%zu held=%zu queued=%zu "
          "callbacks=%zu busy=%d covered=%zu complete=%d drained=%d\n",
          generation, action, live, wire,
          live * (sizeof(Cell) + sizeof(Credits::Slot)), queued, callbacks,
          int(busy), size_t(std::count(seen.begin(), seen.end(), true)),
          int(complete()), int(drained()));
  }
  std::array<Credits::Slot, 2> slots{};
  std::array<Cell, 2> cells{};
  std::optional<Credits> credits{};
  std::array<bool, owners.size()> seen{};
  size_t expected = 0, generation = 0;
  bool busy = false;
};

std::array<Grant, 2> exercise(Lane& lane) {
  constexpr auto sender = Half::Sender;
  constexpr auto service = Half::Service;
  if (screen_tiles::test_trace())
    std::printf(
        "BUDGET lane=%zu cell=%zu slot=%zu packet=%zu full=%zu partial=%zu\n",
        sizeof(Lane), sizeof(Cell), sizeof(Credits::Slot), sizeof(Packet),
        bytes(3), bytes(1));
  if (screen_tiles::test_trace())
    std::printf(
        "CONTROL grant=%zu event=%zu credits=%zu sizer=%zu packer=%zu "
        "reader=%zu\n",
        sizeof(Grant), sizeof(std::optional<Grant>),
        sizeof(std::optional<Credits>), sizeof(PUP::sizer), sizeof(PUP::toMem),
        sizeof(PUP::fromMem));
  CHECK_THROWS_AS(Lane::create(sizeof(Lane) - 1), std::logic_error);
  // Even an invalid wire count must be rejected before reading the rows.
  Packet bad{};
  Packet destination{};
  destination.length = bytes(1);
  auto decode = [&] {
    PUP::fromMem reader(bad.data.data());
    reader | destination;
  };
  bad.length = bytes(1);
  bad.data[header] = 1;
  bad.put(48, 2);
  CHECK_THROWS_AS(decode(), std::logic_error);
  bad.put(48, 4);
  CHECK_THROWS_AS(decode(), std::logic_error);
  CHECK_THROWS_AS(PUP::size(bad), std::logic_error);
  bad.put(48, std::numeric_limits<size_t>::max());
  CHECK_THROWS_AS(PUP::size(bad), std::overflow_error);
  CHECK_THROWS_AS(decode(), std::overflow_error);
  CHECK(destination.data[header] == 0);
  lane.begin(1, 0);
  CHECK(lane.complete());
  lane.begin(2, 7);
  CHECK_THROWS_AS(lane.reserve(0, 4), std::logic_error);
  CHECK_THROWS_AS(lane.reserve(0, std::numeric_limits<size_t>::max()),
                  std::overflow_error);
  CHECK_THROWS_AS(lane.reserve(2, 2), std::logic_error);
  CHECK_THROWS_AS(lane.begin(3, 0), std::logic_error);
  const auto a = lane.reserve(0, 3).value();
  const auto b = lane.reserve(3, 3).value();
  lane.send(a);
  lane.send(b);
  CHECK_FALSE(lane.reserve(6, 1));
  lane.read(b);
  CHECK_THROWS_AS(lane.read(a), std::logic_error);
  CHECK_THROWS_AS(lane.dispatch(b, service), std::logic_error);
  lane.finish(b);
  lane.read(a);
  lane.finish(a);
  lane.dispatch(b, service);
  CHECK_THROWS_AS(lane.dispatch(b, service), std::logic_error);
  CHECK_FALSE(lane.reserve(6, 1));
  lane.dispatch(b, sender);
  const auto tail = lane.reserve(6, 1).value();
  CHECK(tail.slot == b.slot);
  lane.send(tail);
  CHECK_THROWS_AS(lane.dispatch(b, sender), std::logic_error);
  lane.dispatch(tail, sender);
  lane.read(tail);
  lane.finish(tail);
  lane.dispatch(tail, service);
  lane.dispatch(a, sender);
  CHECK_FALSE(lane.complete());
  CHECK_THROWS_AS(lane.begin(3, 0), std::logic_error);
  lane.dispatch(a, service);
  CHECK(lane.complete());

  lane.begin(3, 3);
  const auto fresh = lane.reserve(0, 3).value();
  lane.send(fresh);
  CHECK_THROWS_AS(lane.dispatch(a, sender), std::logic_error);
  using capture::Header;
  for (auto field : {&Header::binding, &Header::generation, &Header::attempt,
                     &Header::version_phase, &Header::owner, &Header::serial,
                     &Header::count}) {
    auto stale = fresh;
    ++(stale.header.*field);
    CHECK_THROWS_AS(lane.dispatch(stale, sender), std::logic_error);
  }
  lane.dispatch(fresh, sender);
  lane.read(fresh);
  lane.finish(fresh);
  lane.dispatch(fresh, service);
  CHECK(lane.complete());
  CHECK_THROWS_AS(lane.begin(3, 0), std::logic_error);

  lane.begin(4, 3);
  const auto local = lane.reserve(0, 3).value();
  lane.cancel();
  CHECK_THROWS_AS(lane.send(local), std::logic_error);
  CHECK(lane.drained());
  CHECK_FALSE(lane.complete());

  lane.begin(5, 7);
  const auto cancelled = lane.reserve(0, 3).value();
  lane.send(cancelled);
  lane.cancel();
  CHECK_THROWS_AS(lane.begin(6, 0), std::logic_error);
  lane.read(cancelled);
  lane.dispatch(cancelled, sender);
  lane.finish(cancelled);
  CHECK_FALSE(lane.drained());
  lane.dispatch(cancelled, service);
  CHECK(lane.drained());
  CHECK_FALSE(lane.complete());

  lane.begin(6, 3);
  const auto damaged = lane.reserve(0, 3).value();
  lane.send(damaged);
  CHECK_THROWS_AS(lane.read(damaged, true), std::logic_error);
  lane.finish(damaged);
  lane.dispatch(damaged, service);
  lane.dispatch(damaged, sender);
  CHECK_FALSE(lane.complete());

  lane.begin(7, 7);
  for (size_t i = 0; i < 2; ++i) {
    const auto repeated = lane.reserve(0, 3).value();
    lane.send(repeated);
    lane.read(repeated);
    lane.finish(repeated);
    lane.dispatch(repeated, sender);
    lane.dispatch(repeated, service);
    CHECK(lane.drained());
    CHECK_FALSE(lane.complete());
  }
  CHECK_THROWS_AS(lane.reserve(3, 3), std::logic_error);
  lane.begin(8, 7);
  const auto x = lane.reserve(0, 3).value();
  const auto y = lane.reserve(3, 3).value();
  lane.send(x);
  lane.send(y);
  CHECK_FALSE(lane.reserve(6, 1));
  return {x, y};
}

}  // namespace diagnostic

struct Local : db::SimpleTag {
  using type = Controller;
};
struct StartFlow {
  template <class Component, class Tags, class M>
  static void apply(db::DataBox<Tags>& box, const Parallel::GlobalCache<M>&,
                    int, Config c) {
    db::mutate<Local>(
        [&](auto state) {
          auto config = c;
          config.upcoming.push_back(c.snapshot);
          ++config.upcoming.back().image->frame;
          config.upcoming.back().retention = RetentionPlan::bind(
              *config.upcoming.back().image, c.snapshot.operation, c.frame, 0);
          CHECK(serialize_and_deserialize(config) == config);
          state->pending = std::exchange(config.upcoming, {});
          state->generation = c.generation + 1;
          state->published = true;
          CHECK_FALSE(state->advance_frame(config, c.generation - 1));
          CHECK_THROWS_AS(state->advance_frame(config, c.generation),
                          std::invalid_argument);
          state->stage = Kind::Release;
          state->seen = {1, 1};
          CHECK(state->advance_frame(config, c.generation));
          CHECK(config.generation == c.generation + 1);
          CHECK(config.snapshot.image->frame == c.snapshot.image->frame + 1);
          CHECK(state->seen.empty());
          CHECK_FALSE(state->advance_frame(config, c.generation));
          // Old owner traffic must fail before changing a new generation.
          TileState tile{};
          tile.generation = config.generation;
          tile.next = Kind::Centers;
          state->generation = config.generation;
          state->owners = {0};
          state->seen = {0};
          state->slots = {0};
          for (auto kind : {Kind::Prepare, Kind::ContinueBatch, Kind::Pull,
                            Kind::Reply, Kind::Release}) {
            Message old{c, c.generation, 0, 0, 0, 0, kind};
            CHECK_THROWS_AS(
                tile.advance(config, 0, 0, 0, old, example_provider),
                std::invalid_argument);
            CHECK(tile.next == Kind::Centers);
            CHECK(tile.generation == config.generation);
          }
          Message late{config,     c.generation,     0, 0, 0, 0,
                       Kind::Done, Stream::Boundary, 0, 0};
          CHECK_THROWS_AS(state->accept(config, late, example_provider.finish),
                          std::invalid_argument);
          CHECK(state->completed == 0);
          CHECK(state->seen.front() == 0);
          state->output = std::make_shared<ImageFlow>(c);
          auto& flow = *state->output;
          for (size_t i = 0; i < 2; ++i) {
            Message m{c, c.generation, 0, i, 0, 0, Kind::Correct};
            flow.enqueue(m, i);
            CHECK_THROWS_AS(flow.enqueue(m, i), std::logic_error);
          }
          CHECK_FALSE(flow.reserve());
          flow.ready();
        },
        make_not_null(&box));
  }
};
template <class M>
struct Mock {
  using metavariables = M;
  using chare_type = ActionTesting::MockArrayChare;
  using array_index = int;
  using phase_dependent_action_list = tmpl::list<Parallel::PhaseActions<
      Parallel::Phase::Initialization,
      tmpl::list<ActionTesting::InitializeDataBox<tmpl::list<Local>>>>>;
};
struct Meta {
  using component_list = tmpl::list<Mock<Meta>>;
};
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ImageOutput",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  Config c{8, 4, 4, 12, 9, 1, 113, 0, 2, 0, 100000000, 6, 1, 0};
  auto f = std::make_shared<PhysicalFrame>();
  f->width = 8;
  f->height = 4;
  c.snapshot.frame = f;
  c.snapshot.compact = true;
  constexpr size_t global = (1UL << 53) + 17;
  c.snapshot.image =
      ImageOptions{"root", "run", "camera", "sequence", global, 1};
  c.snapshot.image->rendering = screen_tiles::Rendering{15};
  auto& settings = *c.snapshot.image;
  auto p = image_plan(c, std::vector<uint8_t>(32));
  const auto key = image::manifest_path("root", p.image);
  CHECK_FALSE(p.image.proper_time);
  for (auto origin : {0UL, global - 5}) {
    const auto offset = global - origin;
    settings.frame = origin + offset;
    ++c.snapshot.attempt;
    ++c.generation;
    auto next = image_plan(c, p.image.choices);
    CHECK(next.image.frame == global);
    CHECK(next.image.config == p.image.config);
    CHECK(image::manifest_path("root", next.image) == key);
  }
  for (auto field :
       {&image::Image::run, &image::Image::camera, &image::Image::sequence,
        &image::Image::exposure, &image::Image::pass}) {
    auto other = p.image;
    (other.*field) += "x";
    const bool omitted =
        field == &image::Image::run || field == &image::Image::sequence;
    CHECK((image::manifest_path("root", other) == key) == omitted);
  }
  settings.proper_time = 4.5;
  settings.clock_origin = "origin";
  c.frame = f->decision(c.direct.limit(c.keys()));
  c.snapshot.retention =
      RetentionPlan::bind(settings, c.snapshot.operation, c.frame, 0);
  CHECK(serialize_and_deserialize(c) == c);
  CHECK(image_plan(c, p.image.choices).image.proper_time == 4.5);
  Message local{c, c.generation, 1, 0, static_cast<size_t>(Kind::Rays),
                1, Kind::Done};
  local.decisions.resize(16);
  local.decisions[0] = 4;
  local.checksum =
      OwnerMask(c.layout(), 1, local.decisions).checksum(c.frame, c.generation);
  std::vector<uint8_t> mask;
  collect_mask(c, serialize_and_deserialize(local), mask);
  CHECK(mask.at(4) == 4);
  ++local.checksum;
  CHECK_THROWS_AS(collect_mask(c, local, mask), std::logic_error);
  ActionTesting::MockRuntimeSystem<Meta> runner{{}};
  ActionTesting::emplace_component_and_initialize<Mock<Meta>>(&runner, 0,
                                                              {Controller{}});
  ActionTesting::simple_action<Mock<Meta>, StartFlow>(make_not_null(&runner), 0,
                                                      c);
  const auto& controller =
      ActionTesting::get_databox_tag<Mock<Meta>, Local>(runner, 0);
  auto& flow = *controller.output;
  auto a = flow.reserve().value();
  auto b = flow.reserve().value();
  CHECK(a.tile == 0);
  CHECK(b.tile == 1);
  CHECK_THROWS_AS(flow.finish(), std::logic_error);
  auto stale = a;
  --stale.ticket.attempt;
  CHECK_THROWS_AS(flow.grant(stale), std::logic_error);
  flow.pressure(b);
  CHECK_FALSE(flow.reserve());
  CHECK(flow.grant(a).destination == 0);
  CHECK_THROWS_AS(flow.grant(a), std::logic_error);
  auto interrupted = flow;
  interrupted.failed();
  CHECK(interrupted.terminal());
  CHECK_FALSE(interrupted.reserve());
  CHECK_FALSE(flow.ack(a));
  CHECK_THROWS_AS(flow.ack(a), std::logic_error);
  CHECK(flow.reserve() == b);
  CHECK(flow.grant(b).destination == 1);
  Message done{
      c,          c.generation,   1, 0, static_cast<size_t>(Kind::Correct), 0,
      Kind::Done, Stream::Direct, 1, 0};
  CHECK_FALSE(flow.done(done));
  CHECK_THROWS_AS(flow.done(done), std::logic_error);
  CHECK(flow.ack(b)->source == 1);
  done.source = 0;
  done.pe = 0;
  CHECK(flow.done(done)->source == 0);
  flow.finish();
  flow.sealed();
  flow.published();
  CHECK(flow.terminal());
  CHECK_THROWS_AS(flow.failed(), std::logic_error);
  CHECK_THROWS_AS(flow.published(), std::logic_error);

  auto diagnostic_lane = diagnostic::Lane::create(sizeof(diagnostic::Lane));
  const auto held = diagnostic::exercise(*diagnostic_lane);
  // Drive the real Correct scheduler through the final Rays completion.
  // PE 64 aliases PE 0, while PE 1 can finish independently.
  for (bool ack_first : {false, true}) {
    CHECK_FALSE(diagnostic_lane->reserve(6, 1));
    auto cfg = c;
    cfg.width = 12;
    auto physical = std::make_shared<PhysicalFrame>(*f);
    physical->width = cfg.width;
    cfg.snapshot.frame = physical;
    cfg.snapshot.image->slots = 2;
    cfg.snapshot.operation = Operation::Synthetic;
    cfg.frame = physical->decision(cfg.direct.limit(cfg.keys()));
    cfg.snapshot.retention = RetentionPlan::bind(
        *cfg.snapshot.image, cfg.snapshot.operation, cfg.frame, 0);
    Controller ctrl{};
    ctrl.generation = cfg.generation;
    ctrl.owners = {0, 64, 1};
    ctrl.slots.assign(65, 3);
    ctrl.seen.assign(3, 0);
    ctrl.results.resize(3);
    ctrl.stage = Kind::Rays;
    ctrl.selected_target = 0;
    auto receipt = [&](size_t tile, Kind stage) {
      Message result{cfg,
                     cfg.generation,
                     tile,
                     0,
                     static_cast<size_t>(stage),
                     0,
                     Kind::Done,
                     Stream::Direct,
                     static_cast<int>(ctrl.owners[tile]),
                     0};
      result.totals.pixels = 16;
      result.totals.keys = 128;
      return result;
    };
    auto accept = [&](const Message& m) {
      return ctrl.accept(cfg, m, example_provider.finish);
    };
    for (size_t tile = 0; tile < 3; ++tile)
      ctrl.slots[ctrl.owners[tile]] = tile;
    std::vector<Message> commands;
    for (size_t tile = 0; tile < 3; ++tile) {
      auto r = receipt(tile, Kind::Rays);
      r.decisions.resize(16);
      r.checksum = OwnerMask(cfg.layout(), tile, r.decisions)
                       .checksum(cfg.frame, cfg.generation);
      commands = accept(r);
    }
    REQUIRE(ctrl.output);
    auto& lane = *ctrl.output;
    REQUIRE(commands.size() == 2);
    CHECK(commands[0].destination == 0);
    CHECK(commands[1].destination == 2);
    for (const auto& command : commands)
      lane.enqueue(command, ctrl.owners.at(command.destination));
    lane.ready();
    const auto zero = lane.reserve().value();
    const auto one = lane.reserve().value();
    CHECK_FALSE(lane.reserve());
    CHECK(lane.outstanding() == 2);
    CHECK(zero.producer == 0);
    CHECK(one.producer == 1);
    CHECK(lane.grant(zero).destination == 0);
    CHECK(lane.grant(one).destination == 2);
    const auto first = receipt(0, Kind::Correct);
    auto stale_request = zero;
    ++stale_request.ticket.attempt;
    CHECK_THROWS_AS(lane.ack(stale_request), std::logic_error);
    auto stale_done = first;
    --stale_done.generation;
    CHECK_THROWS_AS(lane.done(stale_done), std::logic_error);
    if (ack_first) {
      CHECK_FALSE(lane.ack(zero));
      CHECK_THROWS_AS(lane.ack(zero), std::logic_error);
    } else {
      CHECK_FALSE(lane.done(first));
      CHECK_THROWS_AS(lane.done(first), std::logic_error);
    }
    CHECK_FALSE(lane.done(receipt(2, Kind::Correct)));
    const auto other = lane.ack(one).value();
    CHECK(accept(other).empty());
    CHECK_THROWS_AS(accept(other), std::invalid_argument);
    CHECK(lane.outstanding() == (ack_first ? 0 : 1));
    CHECK(ctrl.slots[1] == 3);
    CHECK(ctrl.slots[0] == 0);
    CHECK(ctrl.slots[64] == 3);
    CHECK_FALSE(lane.reserve());
    CHECK_THROWS_AS(lane.finish(), std::logic_error);
    auto joined = (ack_first ? lane.done(first) : lane.ack(zero)).value();
    CHECK(lane.outstanding() == 0);
    joined.pe = 64;
    CHECK_THROWS_AS(accept(joined), std::invalid_argument);
    joined.pe = 0;
    commands = accept(joined);
    REQUIRE(commands.size() == 1);
    CHECK(commands.front().destination == 1);
    CHECK(ctrl.slots[64] == 1);
    lane.enqueue(commands.front(), 64);
    const auto alias = lane.reserve().value();
    CHECK(lane.outstanding() == 1);
    CHECK(alias.producer == 0);
    CHECK(alias.tile == 1);
    CHECK(lane.grant(alias).destination == 1);
    CHECK_FALSE(lane.ack(alias));
    auto last = lane.done(receipt(1, Kind::Correct)).value();
    CHECK(last.pe == 64);
    const auto release = accept(last);
    CHECK(ctrl.stage == Kind::Release);
    CHECK(release.size() == 3);
    CHECK_THROWS_AS(accept(last), std::invalid_argument);
    CHECK_THROWS_AS(lane.ack(alias), std::out_of_range);
    // Complete the release barrier without a physical or synthetic solve.
    const auto finish =
        +[](const Config&, size_t, const std::vector<Totals>&, double) {};
    for (const auto& cmd : release) {
      CHECK(cmd.kind == Kind::Release);
      CHECK(ctrl.accept(cfg, receipt(cmd.destination, Kind::Release), *finish)
                .empty());
    }
    CHECK(ctrl.generation == cfg.generation + 1);
    CHECK(lane.outstanding() == 0);
    lane.finish();
    lane.sealed();
    lane.published();
    CHECK(lane.terminal());
    CHECK_FALSE(diagnostic_lane->reserve(6, 1));
    if (screen_tiles::test_trace())
      std::printf(
          "IMAGE_ALIAS ackFirst=%d independent=1 aliasAfterJoin=1 "
          "published=1\n",
          int(ack_first));
    CHECK_FALSE(lane.reserve());
  }
  for (const auto& grant : held) {
    diagnostic_lane->dispatch(grant, diagnostic::Half::Sender);
    diagnostic_lane->read(grant);
    diagnostic_lane->finish(grant);
  }
  diagnostic_lane->dispatch(held[0], diagnostic::Half::Service);
  // All rows arrive. An absent handback still vetoes completion and reuse.
  const auto final_packet = diagnostic_lane->reserve(6, 1).value();
  diagnostic_lane->send(final_packet);
  diagnostic_lane->read(final_packet);
  diagnostic_lane->finish(final_packet);
  diagnostic_lane->dispatch(final_packet, diagnostic::Half::Service);
  diagnostic_lane->dispatch(final_packet, diagnostic::Half::Sender);
  CHECK_FALSE(diagnostic_lane->complete());
  diagnostic_lane->lose_confirmation(held[1]);
  diagnostic_lane->cancel();  // Repeated timeout cannot imply handback.
  CHECK_THROWS_AS(diagnostic_lane->dispatch(held[1], diagnostic::Half::Service),
                  std::logic_error);
  CHECK_FALSE(diagnostic_lane->drained());
  CHECK_THROWS_AS(diagnostic_lane->reserve(6, 1), std::logic_error);
  CHECK_FALSE(diagnostic_lane->complete());
  CHECK_THROWS_AS(diagnostic_lane->begin(9, 0), std::logic_error);
}
