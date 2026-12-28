// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cstddef>
#include <cstdint>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/Replay.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"

namespace {
using namespace screen_tiles;
ReplayRow event(size_t key) {
  ReplayRow r{};
  r[0] = static_cast<double>(key);
  r[65] = 1.;
  r[69] = key == 0 ? 90000. : 3.;
  r[60] = 1.;
  return r;
}
void mock(std::shared_ptr<Replay>&, size_t, size_t id, Record& r,
          const FramePlan*) {
  CHECK_THROWS_AS(ray_tracing::EventDispatch(false), std::logic_error);
  restore_member(event(id), id, r);
}
void fail(std::shared_ptr<Replay>&, size_t, size_t id, Record& r,
          const FramePlan*) {
  if (id == 2)
    throw std::runtime_error("Injected replay failure");
  restore_member(event(id), id, r);
}
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenReplay",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  Config c{256, 128, 128, 1, 1, 1, 113, 0, 512, 0, 2147483648, 5, 1, 0};
  CHECK(serialize_and_deserialize(c) == c);
  CHECK(c.placement(6, {}) == Ids{0, 1});
  c.shuffle = 2;
  CHECK(c.placement(6, {}) == Ids{0, 3});
  c.side = 64;
  c.shuffle = 1;
  CHECK(c.placement(4, {}) == c.placement(4, {}));
  CHECK(c.placement(4, {}) != Ids{0, 1, 2, 3, 0, 1, 2, 3});
  // LPT gives loads 9, 8 + 1, 5 + 3 + 1. First minimum wins.
  CHECK(cost_placement({9, 8, 5, 3, 1, 1}, {1, 2, 3}) == Ids{1, 2, 3, 3, 2, 3});
  CHECK_THROWS_AS(cost_placement({0}, {1}), std::invalid_argument);
  CHECK_THROWS_AS(cost_placement({1}, {}), std::invalid_argument);
  CHECK_THROWS_AS(cost_placement({std::numeric_limits<size_t>::max(), 1}, {0}),
                  std::invalid_argument);
  for (auto s : {16UL, 32UL, 64UL, 128UL}) {
    c.side = s;
    const auto budget = c.validate(6);
    auto bad = c;
    bad.capacity = budget - 1;
    CHECK_THROWS_AS(bad.validate(6), std::invalid_argument);
    bad.capacity = c.capacity + 1;
    CHECK(bad.validate(6) == budget);
    FramePlan p{};
    p.side = s;
    FrameRanking rank(p);
    Message scores{c, 1, rank.received.size() - 1, 0, 0, 512, Kind::Scores};
    for (size_t i = 0; i < 512; ++i)
      scores.data.insert(scores.data.end(), {0., 2., 0., 0., 0.});
    CHECK(rank.collect(scores).ordinal == 512);
    CHECK(rank.scores.at(8 * ((128 - s) * 256 + 256 - s)).influence == 2.);
  }
  c.side = 48;
  CHECK_THROWS_AS(c.validate(1), std::invalid_argument);
  c.side = 128;
  c.shuffle = 3;
  const std::string pose =
      "0 1 2 0 0 1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1 1 0 10929 1 2 3 4 ";
  auto parse = [&](const std::string& suffix) {
    uint64_t h = 14695981039346656037ULL;
    for (unsigned char x : pose + suffix)
      h = (h ^ x) * 1099511628211ULL;
    c.frame = h >> 1;
    return FramePlan::parse(c, pose + suffix);
  };
  CHECK_THROWS_AS(parse("2 3 2"), std::invalid_argument);
  CHECK_THROWS_AS(parse("4 3"), std::invalid_argument);
  const auto plan = parse("4 3 2");
  CHECK(plan.costs == Ids{3, 2});
  CHECK(plan.batch == 4);
  auto row = event(0);
  Record r{};
  CHECK_THROWS_AS(restore_member(row, 1, r), std::invalid_argument);
  row[16] = 2.;
  CHECK_THROWS_AS(restore_member(row, 0, r), std::invalid_argument);
  row = event(32768);
  row[60] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(restore_member(row, 32768, r), std::invalid_argument);
  row[81] = 1.;
  row[84] = 3.;
  restore_member(row, 32768, r);
  CHECK(r.fields == std::vector<double>{3., 1., 0., 0., 0.});
  const auto& e = example_provider;
  auto run = [&](auto callback) {
    TileState tile{};
    tile.generation = 1;
    tile.next = Kind::Centers;
    tile.live = std::make_shared<LiveFrame>(plan);
    const Provider provider{e.selected,    e.center,        e.direct,
                            e.check_pixel, e.after_service, e.probe,
                            e.finish,      e.solve,         callback};
    Message msg{c, 1, 0, 0, 0, 0, Kind::Centers};
    auto advance = [&](Message m) {
      return tile.advance(c, 0, 0, 0, m, provider);
    };
    auto first = advance(msg);
    CHECK(first.kind == Kind::ContinueBatch);
    CHECK(first.ordinal == 4);
    CHECK(tile.live->actions == 1);
    CHECK(tile.live->records.at(0).work.queries == 90000);
    // Simulate an irregular last batch and delayed duplicate credit.
    tile.live->pending.resize(7);
    auto done = advance(serialize_and_deserialize(first));
    CHECK(done.kind == Kind::Done);
    CHECK(tile.live->records.size() == 7);
    CHECK_THROWS_AS(advance(first), std::invalid_argument);
  };
  run(mock);
  CHECK_THROWS_WITH(run(fail), "Injected replay failure");
}
