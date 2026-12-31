// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <optional>
#include "DataStructures/DataBox/Tag.hpp"
#include "Framework/ActionTesting.hpp"
#include "Framework/TestingFramework.hpp"
#include "Parallel/Phase.hpp"
#include "Parallel/PhaseDependentActionList.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Rendering.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/WriterProtocol.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"
#include "WriterFixture.hpp"

namespace {
using namespace screen_tiles::writer_fixture;
using namespace screen_tiles::writer;
struct Local {
  std::optional<Ledger> value;
  void pup(PUP::er&) {
    if (value) {
      throw std::logic_error("Cannot migrate active writer");
    }
  }
};
struct State : db::SimpleTag {
  using type = Local;
};
struct Reserve {
  template <class Component, class Tags, class M>
  static void apply(db::DataBox<Tags>& box, const Parallel::GlobalCache<M>&,
                    size_t, Request r) {
    db::mutate<State>(
        [&](auto ledger) {
          if (!ledger->value) {
            ledger->value.emplace(fixture(32, 1, 1), 0, 1, 26624);
          }
          ledger->value->reserve(r);
        },
        make_not_null(&box));
  }
};
template <class M>
struct Mock {
  using metavariables = M;
  using chare_type = ActionTesting::MockNodeGroupChare;
  using array_index = size_t;
  using phase_dependent_action_list = tmpl::list<Parallel::PhaseActions<
      Parallel::Phase::Initialization,
      tmpl::list<ActionTesting::InitializeDataBox<tmpl::list<State>>>>>;
};
struct Meta {
  using component_list = tmpl::list<Mock<Meta>>;
};
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.ScreenWriter.Protocol",
                  "[Unit][Parallel]") {
  using namespace screen_tiles::writer;
  const auto p = fixture(32, 1, 1);
  for (uint8_t bits = 1; bits < 32; ++bits) {
    auto plan = p;
    auto& a = plan.image;
    a.channels.clear();
    a.legacy = "Diffuse";
    const screen_tiles::Rendering selection{bits};
    selection.components([&](size_t, const char* name) {
      a.channels.push_back({name, "model", "linear", "component"});
    });
    const auto bytes = (50 + 8 * selection.count()) * 1024;
    Limits limits{};
    limits.bytes = selection.slot_bytes();
    CHECK_NOTHROW(Ledger(plan, 0, 1, bytes, limits));
    CHECK_THROWS_AS(Ledger(plan, 0, 1, bytes - 1, limits),
                    std::invalid_argument);
    a.channels.push_back(a.channels.front());
    CHECK_THROWS_AS(screen_tiles::image::validate(plan), std::invalid_argument);
  }
  const Ticket t{0, p.generation, 1}, bad{1, p.generation, 1};
  Request r{t, 1, 0, 5}, other{t, 1, 1, 0};
  CHECK_THROWS_AS(Ledger(p, 0, 1, 0), std::invalid_argument);
  CHECK_THROWS_AS(Ledger(p, 0, 1, 26623), std::invalid_argument);
  CHECK_THROWS_AS(Ledger(p, 0, 1, 131073), std::invalid_argument);
  Ledger ledger(p, 0, 1, 26624);
  ActionTesting::MockRuntimeSystem<Meta> runner{{}};
  ActionTesting::emplace_array_component_and_initialize<Mock<Meta>>(
      &runner, ActionTesting::NodeId{0}, ActionTesting::LocalCoreId{0}, 0,
      {Local{}});
  for (auto req : {r, other}) {
    ActionTesting::simple_action<Mock<Meta>, Reserve>(make_not_null(&runner), 0,
                                                      req);
  }
  const auto& queued =
      ActionTesting::get_databox_tag<Mock<Meta>, State>(runner, 0).value;
  REQUIRE(queued.has_value());
  CHECK(queued->bytes() == 26);
  CHECK(queued->waits() == 1);
  ledger = *queued;
  Local active{ledger};
  PUP::sizer sizing;
  CHECK_THROWS_AS(active.pup(sizing), std::logic_error);
  CHECK_THROWS_AS(ledger.seal(t), std::invalid_argument);
  CHECK_THROWS_AS(ledger.reserve(r), std::invalid_argument);
  CHECK_THROWS_AS(ledger.start(other), std::invalid_argument);
  ledger.start(r);
  CHECK_THROWS_AS(ledger.start(r), std::invalid_argument);
  CHECK(ledger.complete(r, true) == other);
  CHECK(ledger.peak() == 26624);
  CHECK_THROWS_AS(ledger.reserve(r), std::invalid_argument);
  ledger.start(other);
  CHECK_FALSE(ledger.complete(other, true));
  CHECK(ledger.bytes() == 0);
  CHECK(ledger.count() == 2);
  ledger.seal(t);
  Receipt receipt{1, 2, 1025, 6};
  CHECK_THROWS_AS(ledger.sealed({1, 2, 1024, 0}), std::invalid_argument);
  ledger.sealed(receipt);
  CHECK_THROWS_AS(ledger.commit(bad, receipt), std::invalid_argument);
  CHECK_THROWS_AS(ledger.commit(t, {1, 2, 1025, 7}), std::invalid_argument);
  ledger.commit(t, receipt);
  CHECK_THROWS_AS(ledger.cancel(t), std::invalid_argument);
  ledger.published(true);
  CHECK(ledger.phase() == Phase::Done);
  CHECK_THROWS_AS(ledger.complete(other, true), std::invalid_argument);
  CHECK_THROWS_AS(ledger.reserve(other), std::invalid_argument);
  for (int mode = 0; mode < 3; mode++) {
    Ledger interrupted(p, 0, 1, 131072);
    CHECK_THROWS_AS(interrupted.reserve({bad, 1, 0, 5}), std::invalid_argument);
    CHECK_THROWS_AS(interrupted.reserve({t, 0, 0, 5}), std::invalid_argument);
    CHECK(interrupted.reserve(r));
    CHECK_FALSE(interrupted.reserve(other));
    if (mode == 0) {
      interrupted.cancel(t);
    } else {
      interrupted.start(r);
      if (mode == 1) {
        interrupted.cancel(t);
        CHECK(interrupted.phase() == Phase::Draining);
        CHECK(interrupted.bytes() == 26);
      }
      CHECK_FALSE(interrupted.complete(r, mode == 1));
    }
    CHECK(interrupted.bytes() == 0);
    CHECK(interrupted.phase() == Phase::Failed);
    CHECK_THROWS_AS(interrupted.seal(t), std::invalid_argument);
  }
  const Limits expanded{3, 5, 2, 1, 53248};
  for (auto invalid :
       {Limits{0}, Limits{9}, Limits{2, 0}, Limits{1, 65}, Limits{2, 2, 3},
        Limits{1, 2, 1, 3}, Limits{1, 2, 1, 0, UINT64_MAX}}) {
    CHECK_THROWS_AS(invalid.validate(), std::invalid_argument);
  }
  const Ticket third{2, p.generation, 1};
  Request a{third, 0, 0, 1}, b{third, 0, 1, 2}, c{third, 0, 2, 3},
      d{third, 0, 3, 4};
  Ledger multi(p, 2, 0, 53248, expanded);
  CHECK(multi.reserve(a));
  CHECK(multi.reserve(b));
  CHECK_FALSE(multi.reserve(c));
  CHECK_THROWS_AS(multi.reserve(d), Busy);
  CHECK_THROWS_AS(multi.reserve({third, 0, 2, 4}), std::invalid_argument);
  CHECK_THROWS_AS(multi.reserve({third, 0, 5, 4}), std::invalid_argument);
  CHECK(multi.depth() == 1);
  CHECK(multi.concurrency() == 2);
  multi.start(a);
  multi.start(b);
  auto drain = multi;
  drain.cancel(third);
  CHECK_FALSE(drain.complete(a, true));
  CHECK(drain.phase() == Phase::Draining);
  CHECK_FALSE(drain.complete(b, false));
  CHECK(drain.phase() == Phase::Failed);
  CHECK(drain.bytes() == 0);
  CHECK(multi.complete(b, true) == c);
  CHECK_FALSE(multi.reserve(d));
  CHECK(multi.complete(a, true) == d);
  multi.cancel(third);
  CHECK(multi.bytes() == 0);
  Ledger tight(p, 2, 0, 26624, expanded);
  CHECK(tight.reserve(a));
  CHECK_FALSE(tight.reserve(b));
  CHECK(tight.concurrency() == 1);
  CHECK_THROWS_AS(tight.complete(a, true), std::invalid_argument);
  Ledger empty(p, 0, 2, 1);
  empty.seal(t);
  empty.sealed({2, 0, 0, 0});
  auto failure = empty;
  empty.commit(t, {2, 0, 0, 0});
  empty.published(false);
  CHECK(empty.phase() == Phase::Failed);
  failure.cancel(t);
  CHECK(failure.phase() == Phase::Failed);
  Directory directory(p, 0);
  CHECK_THROWS_AS(directory.accept(bad, receipt), std::invalid_argument);
  directory.accept(t, receipt);
  CHECK_THROWS_AS(directory.accept(t, receipt), std::invalid_argument);
  CHECK_THROWS_AS(directory.accept(t, {2, 0, 0, 1}), std::invalid_argument);
  directory.accept(t, {2, 0, 0, 0});
  CHECK_THROWS_AS(directory.finish(), std::invalid_argument);
  directory.accept(t, {0, 4, 1120, 9});
  CHECK(directory.finish().size() == 2);
  CHECK_THROWS_AS(directory.finish(), std::invalid_argument);
  auto data = pixels(p, 5);
  CHECK(data.omega.size() == 1);
}
