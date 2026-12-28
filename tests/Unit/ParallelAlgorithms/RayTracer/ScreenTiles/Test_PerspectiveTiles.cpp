// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.PerspectiveTiles",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  namespace d = ray_tracing::screen::diffuse;
  PhysicalFrame f{};
  f.event.position = {10., 0., 0.};
  f.horizontal = 90.;
  f.width = 18;
  f.height = 11;
  f.margin = true;
  f.eligible = 2312;
  orient(f, {0., 1., 0.}, {0., 0., 1.}, {});
  Config c{18, 11,  16, f.decision(231), 5, 1, 113,
           0,  512, 0,  536870912,       6, 1, 0};
  c.direct = DirectBudget::parse("CountV1 Fraction 1 10");
  c.snapshot.operation = Operation::Synthetic;
  c.snapshot.frame = std::make_shared<const PhysicalFrame>(f);
  const auto l = c.layout();
  REQUIRE(l.cells() == 330);
  CHECK(l.plane()->eligible() == 2312);
  CHECK(c.keys() == 2312);
  CHECK(serialize_and_deserialize(c) == c);
  const auto need = c.validate(2, true);
  c.capacity = need;
  CHECK(c.validate(2, true) == need);
  --c.capacity;
  CHECK_THROWS_AS(c.validate(2, true), std::invalid_argument);
  ++c.capacity;
  auto bad = c;
  bad.snapshot.operation = Operation::Render;
  CHECK(bad.validate(2, true) == need);
  CHECK(serialize_and_deserialize(bad) == bad);
  CHECK_FALSE(serialize_and_deserialize(bad) == c);
  TileState tile{};
  CHECK(tile.advance(bad, 0, 0, 0, Message{bad, bad.generation, 0, 0},
                     example_provider)
            .kind == Kind::Done);
  CHECK(tile.next == Kind::Centers);
  CHECK(tile.live->records.empty());
  for (const std::string prefix : {"render_baseline_", "render_tile_"}) {
    const auto path = prefix + std::to_string(bad.generation) + "_0";
    REQUIRE_FALSE(std::filesystem::exists(path));
    REQUIRE(std::ofstream(path, std::ios::app).good());
    CHECK_THROWS_WITH(check_outputs(bad), "Output collision: " + path);
    CHECK_NOTHROW(check_outputs(c));
    CHECK(std::filesystem::remove(path));
  }
  bad.snapshot.operation = Operation::Replay;
  CHECK_THROWS_AS(bad.validate(2, true), std::invalid_argument);
  bad = c;
  bad.frame++;
  CHECK_THROWS_AS(bad.validate(2, true), std::invalid_argument);
  auto wrong = f;
  wrong.eligible++;
  bad = c;
  bad.snapshot.frame = std::make_shared<const PhysicalFrame>(wrong);
  CHECK_THROWS_AS(bad.validate(2, true), std::invalid_argument);
  CHECK_THROWS_AS(l.sample_owner(2640), std::invalid_argument);
  CHECK_THROWS_AS(initial_data(f, 2970), std::out_of_range);
  auto clip = f;
  clip.margin = false;
  clip.eligible = 1584;
  CHECK(clip.sampling() == f.sampling());
  CHECK(clip.decision(0) != f.decision(0));
  for (auto p : {0UL, 17UL, 180UL, 197UL}) {
    CHECK(initial_data(f, p) == initial_data(clip, p));
    const auto q = p * 8 + 7;
    const auto data = initial_data(f, 330 + q);
    CHECK(data == initial_data(clip, 198 + q));
    const auto v = l.plane()->sample_direction(q);
    CHECK(std::equal(v.begin(), v.end(), data.begin() + 2));
  }
  CHECK(initial_data(f, 198)[0] == -2.);
  CHECK(initial_data(f, 198)[1] == -2.);
  CHECK(initial_data(f, 330)[0] > -.5);
  std::set<size_t> unique;
  for (size_t t = 0; t < 2; ++t) {
    const auto ids = l.owned(t);
    CHECK(OwnerMask::payload_size(l, t) == ids.size());
    for (auto p : ids) {
      CHECK(unique.insert(p).second);
      const auto xy = l.plane()->center(p);
      CHECK(l.owner(p) == size_t(xy[0] >= 16.));
    }
    OwnerMask::Bytes bytes(ids.size());
    bytes.back() = 128;
    OwnerMask mask(l, t, bytes);
    CHECK(mask.selected(ids.back() * 8 + 7));
    CHECK(mask.count() == 1);
  }
  CHECK(unique.size() == 330);
  const auto corner = l.plane()->cell(-2, -2);
  CHECK(d::neighbors(l, corner) ==
        std::array<size_t, 4>{corner, corner + 1, corner, corner + 22});
  CHECK(d::neighbors(l, corner + 1)[0] == corner);
  const auto footprint = l.plane()->occurrences(0);
  CHECK(std::none_of(footprint.begin(), footprint.end(),
                     [&](auto tap) { return tap.key / 8 == corner; }));
  auto plan = FramePlan::read(c);
  REQUIRE(plan.count == 231);
  REQUIRE(plan.population() == 330);
  {
    ray_tracing::EventDispatch guard(false);
    guard.start = -1.;
    for (auto id : {198UL, 330UL, 331UL}) {
      Record record{};
      solve_member(plan, id, 5, 0, 0, record);
      REQUIRE(record.state == Record::State::Complete);
      CHECK(record.fields.size() == (id == 198 ? 21 : 5));
      CHECK(record.fields[0] == (id == 331 ? 0. : 3.));
    }
    CHECK(guard.start == -1.);
    CHECK(guard.end == 0.);
  }
  // An edge owner can commit more than eight times its visible area.
  Controller control{};
  c.side = 8;
  c.direct = DirectBudget::parse("CountV1 Absolute 2311");
  c.frame = f.decision(2311);
  control.stage = Kind::Rays;
  control.generation = c.generation;
  control.selected_target = 2311;
  control.owners = c.placement(2, {});
  control.slots = {0, 1};
  control.seen.resize(6);
  control.results.resize(6);
  Message done{c,          c.generation,   0, 0, size_t(Kind::Rays), 801,
               Kind::Done, Stream::Direct, 0, 0};
  CHECK_THROWS_AS(control.accept(c, done, example_provider.finish),
                  std::invalid_argument);
  done.count = 711;
  control.accept(c, serialize_and_deserialize(done), example_provider.finish);
  CHECK(control.committed == 711);
  // A manufactured tie with a zero-use prefix and one exterior winner.
  const d::Partition tiny(1, 1, 1, 90., true);
  std::vector<Score> scores(200);
  scores[9].influence = scores[10].influence = 1.;
  Selection selector(5, 1, 2, 1);
  std::optional<OwnerMask> mask;
  for (size_t i = 0; i < 26; ++i)
    selector.accept(scan(selector.round, tiny, 0, scores, mask), 1);
  REQUIRE(mask);
  CHECK(mask->selected(9));
  CHECK_FALSE(mask->selected(10));
  CHECK_THROWS_AS(Selection(5, 1, 2, 3), std::invalid_argument);
}
