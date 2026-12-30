// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <memory>
#include "DataStructures/DataBox/Tag.hpp"
#include "Framework/ActionTesting.hpp"
#include "Framework/TestHelpers.hpp"
#include "Parallel/Phase.hpp"
#include "Parallel/PhaseDependentActionList.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerMask.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

namespace {
using namespace screen_tiles;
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
  auto& settings = *c.snapshot.image;
  auto p = image_plan(c, std::vector<uint8_t>(32));
  const auto key = observation_path("root", p.image);
  CHECK_FALSE(p.image.proper_time);
  for (auto origin : {0UL, global - 5}) {
    const auto offset = global - origin;
    settings.frame = origin + offset;
    ++c.snapshot.attempt;
    ++c.generation;
    auto next = image_plan(c, p.image.choices);
    CHECK(next.image.frame == global);
    CHECK(next.image.config == p.image.config);
    CHECK(observation_path("root", next.image) == key);
  }
  for (auto field :
       {&image::Image::run, &image::Image::camera, &image::Image::sequence,
        &image::Image::exposure, &image::Image::pass}) {
    auto other = p.image;
    (other.*field) += "x";
    CHECK(observation_path("root", other) != key);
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

  // Drive the real Correct scheduler through the final Rays completion.
  // PE 64 aliases PE 0, while PE 1 can finish independently.
  for (bool ack_first : {false, true}) {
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
    CHECK_FALSE(lane.reserve());
  }
}
