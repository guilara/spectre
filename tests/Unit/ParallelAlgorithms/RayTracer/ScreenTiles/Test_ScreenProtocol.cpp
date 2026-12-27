// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <stdexcept>
#include <utility>
#include <vector>

#include "DataStructures/DataBox/Tag.hpp"
#include "Framework/ActionTesting.hpp"
#include "Framework/TestHelpers.hpp"
#include "Parallel/Phase.hpp"
#include "Parallel/PhaseDependentActionList.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

namespace {
using namespace screen_tiles;
constexpr Config config{8, 4, 2, 17, 1, 2, 113, 1, 2, 1, 100000000, 1, 0, 0};
struct State : db::SimpleTag {
  using type = TileState;
};
struct Prepare {
  template <class Component, class Tags, class M>
  static void apply(db::DataBox<Tags>& box, const Parallel::GlobalCache<M>&,
                    int id, Message msg) {
    db::mutate<State>(
        [&](auto state) {
          auto done = state->advance(config, static_cast<size_t>(id), 0, 0,
                                     std::move(msg), example_provider);
          CHECK(done.kind == Kind::Done);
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
      tmpl::list<ActionTesting::InitializeDataBox<tmpl::list<State>>>>>;
};
struct Meta {
  using component_list = tmpl::list<Mock<Meta>>;
};
}  // namespace
SPECTRE_TEST_CASE("Unit.Executables.ScreenProtocol", "[Unit][Parallel]") {
  using namespace screen_tiles;
  // One owner, changing rectangle sizes and opposite synthetic masks.
  // The last strip is still owed until the next Prepare barrier.
  TileState reused{};
  for (size_t gen : {1UL, 2UL}) {
    auto frame = config;
    frame.width = gen == 1 ? 32 : 4;
    frame.height = frame.width / 2;
    frame.side = frame.width;
    frame.mode = gen == 1 ? 2 : 0;
    frame.chunk = 512;
    frame.generation = gen;
    frame.frames = 1;
    Controller controller{};
    auto jobs = controller.begin(frame, 1, 1);
    while (!jobs.empty()) {
      auto msg = std::move(jobs.back());
      jobs.pop_back();
      const bool preparing = msg.kind == Kind::Prepare;
      auto response =
          reused.advance(frame, 0, 0, 0, std::move(msg), example_provider);
      if (preparing) {
        CHECK(reused.values.capacity() == 0);
        CHECK(reused.boundary.empty());
      }
      if (response.kind == Kind::Done)
        jobs = controller.accept(frame, response, example_provider.finish);
      else
        jobs.push_back(std::move(response));
    }
    const auto bytes = reused.storage();
    CHECK(bytes[0][0] == 24 * reused.boundary.size());
    CHECK(bytes[0][1] ==
          8 * (reused.values.capacity() + reused.boundary.capacity()));
    for (size_t i = 1; i < bytes.size(); ++i)
      CHECK(bytes[i][1] == 0);
    CHECK(controller.results[0].selected == (gen == 1 ? 4096 : 0));
  }
  TileState empty{};
  empty.boundary.reserve(17);
  empty.boundary.push_back(1);
  CHECK(empty.storage()[0][0] == sizeof(size_t));
  CHECK(empty.storage()[0][1] == empty.boundary.capacity() * sizeof(size_t));
  TileState moved = std::move(empty);
  CHECK(moved.storage()[0][1] >= 17 * sizeof(size_t));
  auto c = config;
  auto fault = c;
  fault.fault = 1;
  CHECK_THROWS_AS(example_provider.direct(fault, 0), std::runtime_error);
  Message damaged{};
  damaged.config.fault = 2;
  damaged.data = {1.};
  example_provider.after_service(damaged);
  CHECK(damaged.data.empty());
  CHECK(c.placement(2, {1}) == Ids(8, 0));
  CHECK_THROWS_AS(c.placement(1, {0}), std::invalid_argument);
  for (auto field : {&Config::chunk, &Config::side, &Config::capacity,
                     &Config::generation, &Config::frame, &Config::frames}) {
    auto bad = c;
    bad.*field = 0;
    CHECK_THROWS_AS(bad.validate(2), std::invalid_argument);
  }
  auto odd = c;
  odd.width = 65;
  odd.height = 33;
  CHECK_THROWS_AS(odd.validate(1), std::invalid_argument);
  Controller ctrl{};
  auto ready = ctrl.begin(c, 2, 8);
  CHECK(ready.size() == 2);
  CHECK_THROWS_AS(ctrl.begin(c, 2, 8), std::invalid_argument);
  ActionTesting::MockRuntimeSystem<Meta> runner{{}};
  ActionTesting::emplace_component_and_initialize<Mock<Meta>>(&runner, 0,
                                                              {TileState{}});
  ActionTesting::simple_action<Mock<Meta>, Prepare>(make_not_null(&runner), 0,
                                                    ready[0]);
  CHECK(
      ActionTesting::get_databox_tag<Mock<Meta>, State>(runner, 0).generation ==
      1);
  auto copy = serialize_and_deserialize(ctrl);
  CHECK(copy.owners == ctrl.owners);
  std::array<TileState, 8> tiles{};
  std::vector<Message> queue = ready;
  size_t replies = 0, done = 0;
  bool duplicate = false;
  while (!queue.empty()) {
    auto m = serialize_and_deserialize(queue.back());
    queue.pop_back();
    CHECK(m.bytes() > 0);
    auto id = m.destination;
    auto advance = [&](const Message& input) {
      return tiles[id].advance(c, id, static_cast<int>(id % 2), 0, input,
                               example_provider);
    };
    if (m.kind == Kind::Reply) {
      ++replies;
      auto bad = m;
      bad.generation = 0;
      CHECK_THROWS_AS(advance(bad), std::invalid_argument);
      bad = m;
      bad.ordinal++;
      CHECK_THROWS_AS(advance(bad), std::invalid_argument);
      bad = m;
      bad.count++;
      CHECK_THROWS_AS(advance(bad), std::invalid_argument);
      if (!m.ids.empty()) {
        bad = m;
        bad.ids[0]++;
        CHECK_THROWS_AS(advance(bad), std::invalid_argument);
      }
    } else if (m.kind == Kind::Pull && !m.ids.empty()) {
      auto bad = m;
      bad.ids.front() = 99999;
      CHECK_THROWS_AS(advance(bad), std::invalid_argument);
    }
    auto out = advance(m);
    if (m.kind == Kind::Reply) {
      CHECK_THROWS_AS(advance(m), std::invalid_argument);
      if (!m.data.empty()) {
        m.data.front() += 1.;
        CHECK_THROWS_AS(advance(m), std::invalid_argument);
      }
    }
    if (out.kind == Kind::Done) {
      ++done;
      auto more = ctrl.accept(c, serialize_and_deserialize(out),
                              example_provider.finish);
      CHECK_THROWS_AS(ctrl.accept(c, out, example_provider.finish),
                      std::invalid_argument);
      duplicate = true;
      queue.insert(queue.end(), more.begin(), more.end());
    } else
      queue.push_back(std::move(out));
    REQUIRE(done + replies < 10000);
  }
  CHECK(duplicate);
  CHECK(replies > 100);
  CHECK(done == 48);
  CHECK(ctrl.generation == 3);
  for (auto& t : tiles) {
    CHECK_FALSE(t.work);
    CHECK(serialize_and_deserialize(t).values == t.values);
  }
  auto stale = ready[0];
  CHECK_THROWS_AS(tiles[0].advance(c, 0, 0, 0, stale, example_provider),
                  std::invalid_argument);
}
