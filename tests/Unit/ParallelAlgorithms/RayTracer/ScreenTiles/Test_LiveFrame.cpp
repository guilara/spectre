// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/Replay.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/SphericalFilter.hpp"

namespace {
using namespace screen_tiles;
// Independently form the expected scores for a uniform incomplete sky.
// The mock never enters a solver, including for the eight purchases.
std::string fixture(bool distributed) {
  namespace d = ray_tracing::screen::diffuse;
  const std::string fields =
      "Projection=Spherical(AngularExtent)\nProjectionParameter0=360\n"
      "ProjectionParameter1=180\nCenterRays=1\nOnlyUpperHalf=0\n"
      "ResolutionRight=256\nResolutionDown=128\nNumRays=32768\nBackground="
      "flat\n"
      "Epoch=0\nCameraPositionX=0\nCameraRightX=1\nTargetRadius=100\n"
      "Solver=fixture\nAbsTol=1e-9\nRelTol=1e-9\nIntegrationTime=1\n";
  const d::Frame f{
      256, 128,
      fields + "EventMethod=Tangent\nEvolution=DOPRI5/21\nRestartCenter=0\n",
      fields + "EventMethod=Ray\nEvolution=DOPRI5/7\n"};
  d::Batch<d::Center> b{{f.identity(), d::Kind::Center, 0, 1, {}}, {}};
  const ray_tracing::screen::SphericalFilter grid(256, 128, false);
  for (size_t p = 0; p < 32768; ++p) {
    d::Center center{};
    center.result.stop = ray_tracing::PhotonStop::TimeLimit;
    center.launch =
        grid.direction({double(p % 256) + .5, double(p / 256) + .5});
    b.request.keys.push_back(p);
    b.rows.push_back({p, {1, 1, 0}, d::Status::Completed, center});
  }
  const d::Renderer renderer(f, b.request, b, 100000000);
  auto order = d::rank(renderer.scores(), d::Policy::AmSigma);
  Ids mask(4096);
  constexpr uint64_t start = 14695981039346656037ULL;
  auto update = [](uint64_t h, uint64_t x) {
    return (h ^ x) * 1099511628211ULL;
  };
  uint64_t all = start, prefix = start, bits = start, scores = start;
  for (size_t i = 0; i < order.size(); ++i) {
    const auto q = order[i];
    all = update(all, q);
    if (i < 8) {
      prefix = all;
      mask[q / 64] |= 1UL << (q % 64);
    }
    for (double x : {0., renderer.scores()[i].influence, 0., -1., -1.})
      scores = update(scores, std::bit_cast<uint64_t>(x));
  }
  for (auto word : mask)
    bits = update(bits, word);
  std::ostringstream text;
  text << "0 1 2 0 0 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1 1 1 8 ";
  if (distributed) {
    const OwnerMask::Layout layout(256, 128, 64);
    uint64_t decisions = 0, fields_hash = 0;
    for (size_t t = 0; t < 8; ++t) {
      decisions ^= OwnerMask(layout, t, OwnerMask::extract(layout, t, mask))
                       .checksum(8, 1);
      auto h = update(start, t);
      for (auto p : layout.pixels(t))
        for (size_t j = 0; j < 8; ++j)
          for (double x :
               {0., renderer.scores()[8 * p + j].influence, 0., -1., -1.})
            h = update(h, std::bit_cast<uint64_t>(x));
      fields_hash ^= h;
    }
    text << "Radix1 " << decisions << ' ' << fields_hash;
  } else {
    text << all << ' ' << prefix << ' ' << bits << ' ' << scores;
  }
  return text.str();
}
void incomplete(const FramePlan&, size_t id, size_t, size_t, int, Record& r) {
  r.begin();
  std::vector<double> row(id < 32768 ? 21 : 5);
  row[0] = 3.;
  row[1] = 3.;
  if (id < 32768)
    row[20] = 3.;
  r.commit(std::move(row), {1, 1, 0});
}
void check_frame(Config c, bool distributed = false) {
  namespace fs = std::filesystem;
  const auto path = fs::current_path() / "Test_LiveFrame_output";
  REQUIRE(fs::create_directory(path));
  struct Restore {
    fs::path previous;
    ~Restore() { fs::current_path(previous); }
  } restore{fs::current_path()};
  fs::current_path(path);
  // Exercise the diagnostic stream without access to external records.
  ReplayRow row{};
  row[65] = 1.;
  row[69] = 5.;
  row[60] = 1.;
  std::ofstream("events_0", std::ios::binary)
      .write(reinterpret_cast<const char*>(row.data()), sizeof(row));
  std::shared_ptr<Replay> stream;
  Record restored{};
  replay_member(stream, 0, 0, restored);
  CHECK(restored.fields.size() == 21);
  CHECK(restored.work.queries == 5);
  Record missing{};
  CHECK_THROWS_AS(replay_member(stream, 0, 1, missing), std::ios_base::failure);
  CHECK(missing.state == Record::State::Pending);
  stream.reset();
  CHECK(fs::file_size("restored_0") == sizeof(row));
  const auto text = fixture(distributed) + (c.mode == 6 ? " 16" : "");
  std::ofstream("ScreenRequests.txt") << text;
  uint64_t token = 14695981039346656037ULL;
  for (unsigned char x : text)
    token = (token ^ x) * 1099511628211ULL;
  c.frame = token >> 1;
  c.reverse = 1;
  const auto& e = example_provider;
  const Provider mock{e.selected,      e.center, e.direct, e.check_pixel,
                      e.after_service, e.probe,  e.finish, incomplete};
  Controller ctrl{};
  std::array<TileState, 8> tiles{};
  auto queue = ctrl.begin(c, 2, 8, {}, false);
  size_t chunks = 0;
  bool delayed = false, progress = false;
  size_t batched = 0;
  ray_tracing::EventDispatch denied(false);
  denied.start = -1.;
  size_t installed = 0, empty = 0, returned = 0;
  bool late_forward = false, late_reverse = false, late_direct = false;
  size_t actions = 0;
  while (!queue.empty()) {
    auto msg = std::move(queue.back());
    queue.pop_back();
    auto i = msg.destination;
    REQUIRE(++actions < 10000);
    // Hold one consumer credit behind the other PE until that PE drains.
    if (!delayed && msg.kind == Kind::Reply && !queue.empty()) {
      delayed = true;
      queue.insert(queue.begin(), std::move(msg));
      continue;
    }
    if (msg.kind == Kind::Install) {
      CHECK(msg.decisions.size() == 4096);
      CHECK(msg.ids.empty());
      msg = serialize_and_deserialize(msg);
      ++installed;
    }
    if (msg.kind == Kind::Rays)
      CHECK(installed == tiles.size());
    if (msg.kind == Kind::Reply && msg.stream == Stream::Direct) {
      msg = serialize_and_deserialize(msg);
      auto attempt = [&](Message m) {
        return tiles.at(i).advance(c, i, static_cast<int>(i % 2), 0,
                                   std::move(m), mock);
      };
      auto bad = msg;
      if (!bad.data.empty()) {
        returned += msg.data.size() / 5;
        bad.data.clear();
        CHECK_THROWS_AS(attempt(bad), std::invalid_argument);
      } else
        ++empty;
      bad = msg;
      bad.checksum ^= 1;
      CHECK_THROWS_AS(attempt(bad), std::invalid_argument);
      bad = msg;
      bad.kind = Kind::Release;
      bad.decisions.clear();
      CHECK_THROWS_AS(attempt(bad), std::invalid_argument);
      if (!msg.ids.empty()) {
        bad = msg;
        bad.decisions[0] ^= 1;
        CHECK_THROWS_AS(attempt(bad), std::invalid_argument);
        bad = msg;
        bad.ids[0] = 262144;
        CHECK_THROWS_AS(attempt(bad), std::invalid_argument);
      }
    }
    const auto& owner_state = tiles.at(i);
    if (msg.kind == Kind::Pull && !msg.ids.empty()) {
      if (owner_state.next == Kind::Install ||
          owner_state.next == Kind::Select) {
        late_forward |= msg.stream == Stream::Forward;
        late_reverse |= msg.stream == Stream::Reverse;
        CHECK(owner_state.live->records.size() == 4096);
        CHECK_FALSE(owner_state.values.empty());
      }
      if (owner_state.next == Kind::Release) {
        CHECK_FALSE(owner_state.work);
        CHECK(msg.stream == Stream::Direct);
        late_direct = true;
      }
    }
    if (msg.kind == Kind::Rays) {
      CHECK_FALSE(ctrl.selection);
      CHECK(ctrl.selected_target == 8);
      CHECK_THROWS_AS(serialize_and_deserialize(ctrl), std::invalid_argument);
      if (ctrl.ranking) {
        CHECK(ctrl.ranking->scores.capacity() == 0);
        CHECK(ctrl.ranking->received.capacity() == 0);
        CHECK(ctrl.ranking->mask.capacity() == 0);
      }
      CHECK(owner_state.live->completed_centers == 4096);
      CHECK(owner_state.live->records.empty());
      CHECK(owner_state.live->served.empty());
      const auto bytes = owner_state.storage();
      for (size_t bin : {0UL, 1UL, 2UL, 3UL, 4UL, 7UL, 8UL, 9UL, 10UL})
        CHECK(bytes[bin][1] == 0);
      const bool rebuild = c.policy == StencilPolicy::Regenerate;
      CHECK((bytes[6][1] == 0) == rebuild);
      CHECK_THROWS_AS(serialize_and_deserialize(owner_state),
                      std::invalid_argument);
      CHECK(bytes[5][1] == 4096);
      CHECK(bytes[12][0] ==
            32768 * sizeof(ray_tracing::screen::diffuse::Score));
      CHECK(bytes[11][0] > 0);
    }
    auto reply = tiles.at(i).advance(c, i, static_cast<int>(i % 2), 0,
                                     std::move(msg), mock);
    if (reply.kind == Kind::Pull && reply.stream == Stream::Direct) {
      CHECK(tiles[i].storage()[6][0] > 0);
      CHECK(tiles[i].live->completed_centers == 4096);
    }
    batched += reply.kind == Kind::ContinueBatch;
    if (delayed && !queue.empty() && reply.kind == Kind::Done)
      progress = true;
    if (reply.kind == Kind::Done || reply.kind == Kind::Scores) {
      if (ctrl.stage == Kind::Install) {
        reply = serialize_and_deserialize(reply);
        auto wrong = reply;
        ++wrong.count;
        CHECK_THROWS_AS(ctrl.accept(c, wrong, mock.finish),
                        std::invalid_argument);
      }
      chunks += reply.kind == Kind::Scores;
      for (auto& next : ctrl.accept(c, reply, mock.finish))
        queue.push_back(std::move(next));
      size_t rounds = 0;
      while (ctrl.stage == Kind::Select) {
        REQUIRE(++rounds <= 26);
        REQUIRE(queue.empty());
        REQUIRE(ctrl.selection);
        CHECK_FALSE(ctrl.ranking);
        CHECK_THROWS_AS(serialize_and_deserialize(ctrl), std::invalid_argument);
        CHECK_THROWS_AS(ctrl.accept(c, reply, mock.finish),
                        std::invalid_argument);
        const auto r = ctrl.selection->round;
        auto stale = r;
        ++stale.generation;
        CHECK_THROWS_AS(tiles[0].contribute(c, 0, stale),
                        std::invalid_argument);
        Histogram sum{r};
        for (auto owner : {4UL, 1UL, 6UL, 0UL, 7UL, 2UL, 5UL, 3UL}) {
          auto& state = tiles[owner];
          CHECK(state.storage()[12][0] ==
                32768 * sizeof(ray_tracing::screen::diffuse::Score));
          sum = Combine{}(sum, state.contribute(c, owner, r));
          CHECK(state.live->completed_centers == 4096);
          CHECK(state.live->records.empty());
          CHECK_THROWS_AS(state.contribute(c, owner, r), std::invalid_argument);
          if (owner == 5)
            CHECK_THROWS_AS(ctrl.reduce(c, sum), std::invalid_argument);
        }
        if (r.digit == 25) {
          auto bad = sum;
          bad.decisions ^= 1;
          CHECK_THROWS_AS(ctrl.reduce(c, bad), std::invalid_argument);
          CHECK(ctrl.stage == Kind::Select);
          installed = tiles.size();
        }
        queue = ctrl.reduce(c, sum);
        CHECK_THROWS_AS(ctrl.reduce(c, sum), std::invalid_argument);
      }
    } else
      queue.push_back(std::move(reply));
  }
  CHECK(denied.end == 0.);
  CHECK(empty > 0);
  CHECK(returned >= 8);
  CHECK(installed == tiles.size());
  CHECK(delayed);
  CHECK(progress);
  CHECK(late_forward);
  CHECK(late_reverse);
  CHECK(late_direct);
  CHECK_FALSE(ctrl.selected_target);
  // 64 centers per tile and at most eight direct members in this pilot.
  if (c.mode == 6)
    CHECK(batched == 8 * 3);
  CHECK(chunks == (distributed ? 0 : 512));
  CHECK(ctrl.generation == 2);
  CHECK_FALSE(ctrl.ranking);
  CHECK_FALSE(ctrl.selection);
  if (distributed)
    CHECK_FALSE(fs::exists("order_1"));
  else
    CHECK(fs::file_size("order_1") == 262144 * 8);
  size_t selected = 0;
  for (size_t i = 0; i < tiles.size(); ++i) {
    CHECK_FALSE(tiles[i].live);
    CHECK_FALSE(tiles[i].work);
    CHECK(tiles[i].storage() == TileState{}.storage());
    Message stale{c, 1, 0, i, 0, 0, Kind::Pull, Stream::Direct, 0, 0};
    CHECK_THROWS_AS(tiles[i].advance(c, i, 0, 0, stale, mock),
                    std::invalid_argument);
    CHECK(ctrl.results[i].strict == 0);
    selected += ctrl.results[i].selected;
    CHECK(fs::file_size("baseline_1_" + std::to_string(i)) == 4096 * 67 * 8);
    CHECK(fs::file_size("tile_1_" + std::to_string(i)) == 4096 * 85 * 8);
  }
  CHECK(selected == 8);
  fs::current_path(restore.previous);
  fs::remove_all(path);
}
void mock_member(const FramePlan&, size_t id, size_t, size_t tile, int,
                 Record& r) {
  CHECK(tile == 0);
  CHECK(id < 32768);
  r.begin();
  r.commit(std::vector<double>(21), {3, 1, 0});
}
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.LiveFrame",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  Config c{256, 128, 64, 17, 1, 1, 113, 0, 512, 0, 2147483648, 4, 1, 0};
  CHECK(c.validate(4) <= c.capacity);
  for (auto field :
       {&Config::chunk, &Config::verify, &Config::side, &Config::capacity}) {
    auto bad = c;
    bad.*field = 0;
    CHECK_THROWS_AS(bad.validate(4), std::invalid_argument);
  }
  auto shuffled = c;
  shuffled.shuffle = 1;
  CHECK(shuffled.placement(4, {}) != c.placement(4, {}));
  const std::string input =
      "0 1 2 0 0 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1 1 1 8 1 2 3 4";
  CHECK_THROWS_AS(FramePlan::parse(c, input), std::invalid_argument);
  uint64_t hash = 14695981039346656037ULL;
  for (unsigned char b : input)
    hash = (hash ^ b) * 1099511628211ULL;
  c.frame = hash >> 1;
  auto plan = FramePlan::parse(c, input);
  CHECK(plan.snapshot.quiet);
  auto verbose = c;
  verbose.snapshot.quiet = false;
  CHECK_FALSE(FramePlan::parse(verbose, input).snapshot.quiet);
  auto denied_config = c;
  denied_config.direct = DirectBudget::parse("CountV1 Absolute 7");
  CHECK_THROWS_WITH(FramePlan::parse(denied_config, input),
                    Catch::Matchers::ContainsSubstring("exceed DirectBudget"));
  CHECK(plan.observer.position[0] == 2.);
  CHECK(plan.count == 8);
  auto bad = c;
  ++bad.generation;
  CHECK_THROWS_AS(FramePlan::parse(bad, input), std::invalid_argument);
  TileState tile{};
  tile.live = std::make_shared<LiveFrame>(plan);
  tile.generation = 1;
  tile.next = Kind::Centers;
  CHECK_THROWS_AS(serialize_and_deserialize(tile), std::invalid_argument);
  const auto& e = example_provider;
  const Provider mock{e.selected,      e.center, e.direct, e.check_pixel,
                      e.after_service, e.probe,  e.finish, mock_member};
  auto step = [&](Message msg) {
    return tile.advance(c, 0, 0, 0, std::move(msg), mock);
  };
  Message start{c, 1, 0, 0, 0, 0, Kind::Centers};
  auto next = step(start);
  CHECK(next.kind == Kind::ContinueBatch);
  CHECK_THROWS_AS(step(start), std::invalid_argument);
  auto copy = next;
  next = step(next);
  CHECK_THROWS_AS(step(copy), std::invalid_argument);
  while (next.kind == Kind::ContinueBatch)
    next = step(next);
  CHECK(next.kind == Kind::Done);
  auto& live = *tile.live;
  CHECK(live.records.size() == 4096);
  Message pull{c, 1, 0, 0, 0, 1, Kind::Pull, Stream::Boundary, 0, 0};
  pull.ids = {8};
  CHECK(step(pull).data == std::vector<double>{3.});
  CHECK_THROWS_AS(step(pull), std::invalid_argument);
  CHECK(live.records.at(7).work.queries == 3);
  CHECK(live.payload(8, Stream::Forward)[0] == 3.);
  CHECK_THROWS_AS(live.payload(64, Stream::Forward), std::out_of_range);
  Message rays{c, 1, 0, 0, 0, 0, Kind::Rays};
  CHECK_THROWS_AS(live.authorize(rays, 0), std::invalid_argument);
  tile.next = Kind::Install;
  Message install{c, 1, 0, 0, 0, 8, Kind::Install, Stream::Direct};
  install.decisions.resize(4096);
  install.decisions[0] = 255;
  install.checksum =
      OwnerMask({256, 128, 64}, 0, install.decisions).checksum(c.frame, 1);
  for (int fault = 0; fault < 7; ++fault) {
    auto broken = install;
    if (fault == 0)
      broken.decisions.pop_back();
    if (fault == 1)
      broken.decisions.push_back(0);
    if (fault == 2)
      std::swap(broken.decisions[0], broken.decisions[1]);
    if (fault == 3)
      ++broken.destination;
    if (fault == 4)
      ++broken.generation;
    if (fault == 5)
      ++broken.count;
    if (fault == 6)
      broken.stream = Stream::Forward;
    CHECK_THROWS_AS(step(broken), std::invalid_argument);
    CHECK_FALSE(live.mask);
  }
  auto partial = live.records.extract(0);
  CHECK_THROWS_AS(step(install), std::invalid_argument);
  CHECK_FALSE(live.completed_centers);
  live.records.insert(std::move(partial));
  CHECK(step(serialize_and_deserialize(install)).checksum == install.checksum);
  CHECK(live.records.empty());
  CHECK(live.completed_centers == 4096);
  CHECK_THROWS_AS(step(pull), std::invalid_argument);
  CHECK(live.served.empty());
  CHECK_THROWS_AS(step(install), std::invalid_argument);
  CHECK_THROWS_AS(live.selected(512), std::invalid_argument);
  auto stale = rays;
  stale.config.direct = denied_config.direct;
  CHECK_THROWS_AS(live.authorize(stale, 0), std::invalid_argument);
  live.plan.count = 7;
  CHECK_THROWS_AS(live.authorize(rays, 0), std::invalid_argument);
  CHECK(live.pending.empty());
  live.plan.count = 8;
  // A failed callback consumes its entry. No retry or replacement.
  auto failed = tile;
  failed.live = std::make_shared<LiveFrame>(live);
  const Provider fail{
      e.selected,
      e.center,
      e.direct,
      e.check_pixel,
      e.after_service,
      e.probe,
      e.finish,
      *+[](const FramePlan&, size_t, size_t, size_t, int, Record& record) {
        record.begin();
        throw std::runtime_error("Injected direct failure");
      }};
  CHECK_THROWS_WITH(failed.advance(c, 0, 0, 0, rays, fail),
                    "Injected direct failure");
  CHECK(failed.live->cursor == 0);
  CHECK(failed.live->records.size() == 1);
  CHECK_THROWS_AS(failed.advance(c, 0, 0, 0, rays, fail),
                  std::invalid_argument);
  Message skipped{
      c, 1, 0, 0, 1, static_cast<size_t>(Kind::Rays), Kind::ContinueBatch};
  CHECK_THROWS_AS(failed.advance(c, 0, 0, 0, skipped, fail),
                  std::invalid_argument);
  CHECK(failed.live->records.size() == 1);
  live.authorize(rays, 0);
  CHECK(live.pending.size() == 8);
  CHECK(live.selected(7));
  CHECK_FALSE(live.selected(8));
  CHECK_THROWS_AS(live.payload(8, Stream::Direct), std::invalid_argument);
  CHECK_THROWS_AS(live.payload(0, Stream::Direct), std::out_of_range);
  live.records[32768].begin();
  CHECK_THROWS_AS(live.payload(0, Stream::Direct), std::invalid_argument);
  live.records.at(32768).commit({3., 1., 0., 0., 0.}, {1, 1, 0});
  CHECK(live.payload(0, Stream::Direct).size() == 5);
  // The same committed polar corner can be read by the local destination,
  // its wrapped and reflected neighbors and another logical tile.
  tile.next = Kind::Release;
  for (size_t consumer : {0UL, 3UL, 2UL, 1UL}) {
    Message request{c,
                    1,
                    consumer,
                    0,
                    0,
                    2,
                    Kind::Pull,
                    Stream::Direct,
                    static_cast<int>(consumer % 2),
                    0};
    request.ids = {0, 8};
    const auto response = serialize_and_deserialize(step(request));
    CHECK(response.decisions == OwnerMask::Bytes{1});
    CHECK(response.data == live.records.at(32768).fields);
    CHECK(response.destination == consumer);
    CHECK_THROWS_AS(step(request), std::invalid_argument);
  }
  CHECK(live.records.size() == 1);
  CHECK(live.served.size() == 4);
  Message missing{c, 1, 3, 0, 1, 1, Kind::Pull, Stream::Direct, 1, 0};
  missing.ids = {1};
  CHECK_THROWS_AS(step(missing), std::out_of_range);
  // The diagnostic callback rejects a second attempt at record.begin(),
  // before constructing the dispatch monitor or touching the solver.
  {
    ray_tracing::EventDispatch denied(false);
    denied.start = -1.;
    CHECK_THROWS_AS(e.solve(plan, 32768, 1, 0, 0, live.records.at(32768)),
                    std::invalid_argument);
    CHECK(denied.end == 0.);
  }
  CHECK(live.records.at(32768).state == Record::State::Complete);
  Controller ctrl{};
  ctrl.ranking = std::make_shared<FrameRanking>(plan);
  CHECK_THROWS_AS(serialize_and_deserialize(ctrl), std::invalid_argument);
  auto& rank = *ctrl.ranking;
  CHECK_THROWS_AS(rank.freeze(1), std::invalid_argument);
  Message scores{c, 1, 5, 0, 0, 512, Kind::Scores};
  CHECK_THROWS_AS(rank.collect(scores), std::invalid_argument);
  for (size_t i = 0; i < 512; ++i)
    scores.data.insert(scores.data.end(), {1., 2., 1., 0., 0.});
  auto more = rank.collect(serialize_and_deserialize(scores));
  CHECK(more.ordinal == 512);
  CHECK(more.destination == 5);
  CHECK(rank.scores.at(8 * (256 * 64 + 64)).influence == 2.);
  CHECK_THROWS_AS(rank.collect(scores), std::invalid_argument);
  CHECK_THROWS_AS(ctrl.accept(c, scores, e.finish), std::invalid_argument);
  // All scores tied. Check the canonical first eight IDs and reject
  // the incorrect order digest before releasing the bitmap.
  rank.received.assign(8, 32768);
  rank.scores.assign(262144, rank.scores.at(8 * (256 * 64 + 64)));
  CHECK_THROWS_AS(rank.freeze(1), std::invalid_argument);
  REQUIRE(rank.mask.size() == 4096);
  CHECK(rank.mask[0] == 255);
  check_frame(c);
  check_frame(c, true);
  c.policy = StencilPolicy::Regenerate;
  c.direct = DirectBudget::parse("CountV1 Absolute 8");
  check_frame(c, true);
  c.mode = 6;
  check_frame(c);
}
