// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>
#include <yaml-cpp/yaml.h>
#include "Framework/TestHelpers.hpp"
#include "Framework/TestingFramework.hpp"
#include "Informer/InfoFromBuild.hpp"
#include "Options/ParseOptions.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ColoredCheckerboard.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"

namespace {
using namespace screen_tiles;
Config parse(const std::string& text) {
  Options::Parser<tmpl::list<screen_tiles::OptionTags::ScreenTiles>> p{"Test"};
  // These fragments have no top-level suggested-value report.
  Options::Context context{};
  context.top_level = false;
  p.parse(Options::Option{YAML::Load(text), context});
  return p.get<screen_tiles::OptionTags::ScreenTiles>();
}
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.InputOptions",
                  "[Unit][Parallel]") {
  const std::string input = R"(ScreenTiles:
  Task: Validate
  Rendering:
    PredictedLightStorage: Retain
    Backgrounds:
      - UniformWhite
      - CelestialDirection
      - BlackWhiteCheckerboard
      - AnalyticGalacticPlane
  Background: {KerrSchild: {Mass: 1, SpinZ: 0}}
  Camera:
    Projection: FullSphere
    Resolution: [18, 11]
    Observer:
      Frame: 9007199254741009
      Epoch: 0
      Position: [10, 0, 0]
      Motion: Static
      LookAt: [0, 1, 0]
      Up: [0, 0, 1]
  Refinement: {SharedSamples: {Fraction: [1, 10]}}
  Integration:
    SourceRadius: 100
    Lookback: 220
    EnergyLimit: 5
    EscapeRadius: None
    Numerics: Standard
  Output: {Directory: images, Run: demo, Camera: front, Sequence: preview}
)";
  const auto c = parse(input);
  std::printf(
      "ABI Snapshot=%zu Config=%zu FramePlan=%zu LiveFrame=%zu Message=%zu "
      "StoragePlan=%zu Controller=%zu Wire=%zu\n",
      sizeof(Snapshot), sizeof(Config), sizeof(FramePlan), sizeof(LiveFrame),
      sizeof(Message), sizeof(StoragePlan), sizeof(Controller),
      Message{c}.bytes());
  CHECK(c.side == 32);
  CHECK(c.snapshot.image->frame == 9007199254741009UL);
  CHECK(serialize_and_deserialize(c) == c);

  CHECK(c.capacity == 2147483648UL);
  CHECK(c.snapshot.planning_workers == 0);
  CHECK(c.snapshot.frame->escape == 0.);
  CHECK(c.direct.limit(c.keys()) == 158);
  auto change = [&input](const std::string& key, const std::string& value) {
    auto edited = input;
    REQUIRE(edited.find(key) != std::string::npos);
    edited.replace(edited.find(key), key.size(), value);
    return parse(edited);
  };
  auto with = [&input](const std::string& options) {
    return parse(input + "  Parallelization: {" + options + "}\n");
  };
  CHECK(c.snapshot.quiet);
  const auto prefix = input.substr(0, input.find("  Rendering:"));
  const auto rest = input.substr(input.find("  Background:"));
  for (const std::string block :
       {"", "Rendering:", "Rendering: null", "Rendering: {}",
        "Rendering: {Backgrounds: null}", "Rendering: {Backgrounds: []}",
        "Rendering: {Backgrounds: UniformWhite}",
        "Rendering: {Backgrounds: [0]}",
        "Rendering: {Backgrounds: [UniformWhite, UniformWhite]}",
        "Rendering: {Backgrounds: [UniformWhite], Exposure: 2}",
        "Rendering: {Backgrounds: [BadSky]}",
        "Rendering: {Backgrounds: [{StarCatalog: {File: x}}]}"}) {
    CHECK_THROWS_WITH(parse(prefix + "  " + block + "\n" + rest),
                      Catch::Matchers::ContainsSubstring(
                          "ScreenTiles.Rendering.Backgrounds"));
  }
  using namespace ray_tracing::screen;
  const Vector north{0., 0., 1.};
  const Vector marks{1., 1., 1.};
  CHECK(colored_checkerboard(north) == marks);
  const Vector first{.9, .2, .3};
  const Vector second{.9, -.2, .3};
  CHECK(colored_checkerboard(first) != colored_checkerboard(second));
  const auto filtered = [&](DiffuseSignals signals) {
    const std::array<diffuse::Contribution, 4> row{{{1., signals(first)},
                                                    {2., signals(second)},
                                                    {2., Colors{}},
                                                    {3., std::nullopt}}};
    return diffuse::filter_pixel(.25, row);
  };
  const auto reference = filtered({});
  const std::array<std::pair<size_t, double>, 4> taps{
      {{0, 1.}, {1, 2.}, {2, 2.}, {3, 3.}}};
  const std::array<std::optional<Colors>, 4> support{
      diffuse_skies(first), diffuse_skies(second), Colors{}, std::nullopt};
  const std::array<Vector, 4> swatches{colored_checkerboard(first),
                                       colored_checkerboard(second), Vector{},
                                       marks};
  const auto rgb =
      filter_colored(taps, support, swatches, reference.denominator);
  for (size_t k = 0; k < 3; ++k)
    CHECK(rgb[k] == approx((swatches[0][k] + 2. * swatches[1][k]) / 8.));
  for (uint8_t bits = 1; bits < 32; ++bits) {
    Rendering selection{bits};
    auto node = YAML::Load(input);
    auto names = node["ScreenTiles"]["Rendering"]["Backgrounds"];
    names = YAML::Node(YAML::NodeType::Sequence);
    for (auto it = backgrounds.rbegin(); it != backgrounds.rend(); ++it)
      if (selection.contains(it->sky))
        names.push_back(std::string(it->name));
    const auto reverse = parse(YAML::Dump(node));
    names = YAML::Node(YAML::NodeType::Sequence);
    for (const auto& bg : backgrounds)
      if (selection.contains(bg.sky))
        names.push_back(std::string(bg.name));
    const auto cfg = serialize_and_deserialize(parse(YAML::Dump(node)));
    CHECK(cfg == reverse);
    CHECK(cfg.snapshot.image->rendering == selection);
    CHECK(cfg.frame == c.frame);
    CHECK((cfg.snapshot.retention == c.snapshot.retention) ==
          (selection == historical));
    const auto pixel =
        filtered({selection.contains(Sky::CelestialDirection),
                  selection.contains(Sky::BlackWhiteCheckerboard),
                  selection.contains(Sky::AnalyticGalacticPlane)});
    CHECK(pixel.unknown == .375);
    const auto selected_rgb =
        selection.contains(Sky::ColoredCheckerboard)
            ? filter_colored(taps, support, swatches, pixel.denominator)
            : Vector{};
    selection.components([&](size_t j, const char*) {
      if (j < 8) {
        CHECK(pixel.preview_zero[j] == reference.preview_zero[j]);
        CHECK(std::isnan(pixel.intensity[j]));
        CHECK(std::isnan(pixel.flux[j]));
      } else {
        CHECK(selected_rgb[j - 8] == rgb[j - 8]);
      }
    });
    CHECK(retention::estimate(0, 5, 3, 1, 1, 1, selection.count()).image ==
          15 * (50 + 8 * selection.count()));
  }
  auto output = [&](const std::string& extra) {
    return change("Sequence: preview", "Sequence: preview, " + extra);
  };
  const auto comparison = output("Logging: Comparison, Diagnostics: []");
  CHECK_FALSE(comparison.snapshot.quiet);
  const auto quiet = output("Logging: Quiet");
  CHECK(quiet == c);
  CHECK(quiet.frame == c.frame);
  CHECK(serialize_and_deserialize(quiet) == quiet);
  size_t formatted = 0;
  quiet.snapshot.comparison_log([&] { ++formatted; });
  CHECK(formatted == 0);
  comparison.snapshot.comparison_log([&] { ++formatted; });
  CHECK(formatted == 1);
  const auto with_beam = output(
      "Diagnostics: [{Fields: [Beam], Every: {Interval: 1}, "
      "Frames: [18446744073709551615]}]");
  CHECK(with_beam.snapshot.retention.mask() == 1);
  CHECK(with_beam.frame == c.frame);
  CHECK(with_beam != c);
  CHECK(quiet.snapshot.retention == c.snapshot.retention);
  static_assert(sizeof(RetentionPlan) == 32);
  auto bind = [](Config& cfg, uint64_t id, uint64_t mask) {
    auto& s = cfg.snapshot;
    s.image->frame = id;
    s.retention = RetentionPlan::bind(*s.image, s.operation, cfg.frame, mask);
  };
  for (uint64_t mask = 0; mask < 8; ++mask) {
    for (bool silent : {false, true}) {
      auto cfg = c;
      cfg.snapshot.quiet = silent;
      bind(cfg, 9007199254740993UL, mask);
      auto next = cfg;
      ++next.generation;
      bind(next, 9007199254740994UL, mask);
      auto last = next;
      ++last.generation;
      bind(last, std::numeric_limits<uint64_t>::max(), mask ^ 7);
      CHECK(cfg.snapshot.retention != next.snapshot.retention);
      cfg.check_successor(next);
      next.check_successor(last);
      CHECK_THROWS_AS(cfg.check_successor(last), std::invalid_argument);
      CHECK_THROWS_AS(cfg.check_successor(cfg), std::invalid_argument);
      auto wrong = next;
      wrong.snapshot.retention = cfg.snapshot.retention;
      CHECK_THROWS_AS(cfg.check_successor(wrong), std::invalid_argument);
      CHECK_THROWS_AS(Controller{}.begin(wrong, 1, 1), std::invalid_argument);
      wrong = next;
      wrong.snapshot.image->camera += "x";
      CHECK_THROWS_AS(Controller{}.begin(wrong, 1, 1), std::invalid_argument);
      wrong = next;
      ++wrong.frame;
      CHECK_THROWS_AS(Controller{}.begin(wrong, 1, 1), std::invalid_argument);
      wrong = next;
      ++wrong.snapshot.image->frame;
      CHECK_THROWS_AS(Controller{}.begin(wrong, 1, 1), std::invalid_argument);
      const auto msg = serialize_and_deserialize(Message{cfg, cfg.generation});
      CHECK(msg.config == cfg);
      CHECK(msg.config.snapshot.retention.mask() == mask);
      CHECK(msg.config.snapshot.quiet == silent);
      CHECK(msg.config.snapshot.compact);
      CHECK(FramePlan::read(cfg).snapshot == cfg.snapshot);
      cfg.upcoming = {last.snapshot, next.snapshot};
      CHECK(serialize_and_deserialize(cfg) == cfg);
      Controller state{};
      state.pending = std::exchange(cfg.upcoming, {});
      CHECK(serialize_and_deserialize(state).pending == state.pending);
      CHECK_FALSE(state.advance_frame(cfg, cfg.generation));
      state.stage = Kind::Release;
      state.generation = next.generation;
      state.published = true;
      state.pending.back() = wrong.snapshot;
      CHECK_THROWS_AS(state.advance_frame(cfg, cfg.generation),
                      std::invalid_argument);
      CHECK(state.pending.size() == 2);
      state.pending.back() = next.snapshot;
      CHECK(state.advance_frame(cfg, cfg.generation));
      CHECK(cfg == next);
      state.stage = Kind::Release;
      state.generation = last.generation;
      state.published = true;
      CHECK(state.advance_frame(cfg, cfg.generation));
      CHECK(cfg == last);
      CHECK(state.pending.empty());
    }
  }
  // Corrupt version, mandatory-image bit and reserved field bit.
  for (uint64_t bit : {1UL << 16, 1UL << 8, 8UL}) {
    auto bad = c;
    auto wire = std::bit_cast<std::array<uint64_t, 4>>(bad.snapshot.retention);
    wire.front() ^= bit;
    bad.snapshot.retention = std::bit_cast<RetentionPlan>(wire);
    CHECK_THROWS_AS(Controller{}.begin(bad, 1, 1), std::invalid_argument);
    CHECK_THROWS_AS(Message{bad}.bytes(), std::invalid_argument);
  }
  CHECK_THROWS_AS(
      RetentionPlan::bind(*c.snapshot.image, Operation::Validate, c.frame, 8),
      std::invalid_argument);
  auto restricted = with_beam;
  restricted.snapshot.operation = Operation::Render;
  CHECK_THROWS_AS(Controller{}.begin(restricted, 1, 1), std::invalid_argument);
  for (const std::string value :
       {"-1", "-0", "1.5", "18446744073709551616", "0x10", "01", "true", "null",
        "[]", "{}", "1e3", "'7'", "!!float 1"}) {
    CAPTURE(value);
    CHECK_THROWS_WITH(
        change("9007199254741009", value),
        Catch::Matchers::ContainsSubstring("While parsing option ScreenTiles"));
    CHECK_THROWS_WITH(
        output("Diagnostics: [{Fields: [Beam], Frames: [" + value + "]}]"),
        Catch::Matchers::ContainsSubstring("While parsing option ScreenTiles"));
    CHECK_THROWS_WITH(
        output("Diagnostics: [{Fields: [Beam], Every: {Interval: 2, Offset: " +
               value + "}}]"),
        Catch::Matchers::ContainsSubstring("While parsing option ScreenTiles"));
  }
  for (const std::string extra :
       {"Logging: Loud", "Diagnostics: null", "Diagnostics: {}",
        "Diagnostics: [{Fields: [], Frames: [1]}]",
        "Diagnostics: [{Fields: [History], Frames: [1]}]",
        "Diagnostics: [{Fields: [Beam]}]",
        "Diagnostics: [{Fields: [Beam], Frames: [1,1]}]",
        "Diagnostics: [{Fields: [Beam], Frames: [], Every: {Interval: 1}}]",
        "Diagnostics: [{Fields: [Beam], Every: {}}]",
        "Diagnostics: [{Fields: [Beam], Every: {Interval: 0}}]",
        "Diagnostics: [{Fields: [Beam], Every: {Interval: -1}}]",
        "Diagnostics: [{Fields: [Beam], Every: {Interval: 1.2}}]",
        "Diagnostics: [{Fields: [Beam], Every: {Interval: "
        "18446744073709551616}}]"}) {
    CAPTURE(extra);
    CHECK_THROWS_WITH(output(extra), Catch::Matchers::ContainsSubstring(
                                         "While parsing option ScreenTiles"));
  }
  auto render = input;
  render.replace(render.find("Validate"), 8, "Render");
  render.insert(render.find("Sequence:"), "Logging: Quiet, ");
  CHECK(parse(render).snapshot.quiet);
  render.insert(render.find("Sequence:"),
                "Diagnostics: [{Fields: [Beam], Frames: [0]}], ");
  CHECK_THROWS_WITH(parse(render),
                    Catch::Matchers::ContainsSubstring("Use Task: Validate"));

  using retention::Period;
  using retention::Policy;
  using retention::Rule;
  const Policy movie{{Rule({"Beam", "Refinement", "Endpoints"}, Period{60, 0},
                           std::vector<uint64_t>{239, 0})}};
  std::vector<uint64_t> selected;
  for (uint64_t id = 0; id < 240; ++id) {
    CHECK(Policy{}.resolve(id) == 0);
    if (movie.resolve(id)) {
      CHECK(movie.resolve(id) == 7);
      selected.push_back(id);
    }
  }
  CHECK(selected == std::vector<uint64_t>{0, 60, 120, 180, 239});
  const Policy sparse{{Rule({"Endpoints"}, Period{60, 7}, std::nullopt)}};
  CHECK(sparse.resolve(7) == 4);
  CHECK(sparse.resolve(8) == 0);
  CHECK(sparse.resolve(67) == 4);
  CHECK(sparse.resolve(150) == 0);
  constexpr auto max = std::numeric_limits<uint64_t>::max();
  const Policy edge{{Rule({"Beam"}, Period{2, max - 2}, std::nullopt),
                     Rule({"Refinement"}, Period{1, 0}, std::nullopt),
                     Rule({"Endpoints"}, std::nullopt,
                          std::vector<uint64_t>{max, 9007199254740993UL})}};
  CHECK(edge.resolve(max - 2) == 3);
  CHECK(edge.resolve(max - 1) == 2);
  CHECK(edge.resolve(max) == 7);
  CHECK(edge.resolve(9007199254740993UL) == 6);
  CHECK(edge.resolve(9007199254740994UL) == 2);
  CHECK_THROWS_AS(retention::estimate(0, max, 2, 1, 1, 1), std::overflow_error);
  CHECK_THROWS_AS(retention::estimate(4, 1, 1, max, 1, 1), std::overflow_error);
  CHECK_THROWS_AS(retention::estimate(0, 1, 1, max, 1, 1).total(),
                  std::overflow_error);
  CHECK(with("RendererMemoryLimitMiB: 73").capacity == 73 * 1048576);
  CHECK(with("RendererMemoryLimitBytes: 536870913").capacity == 536870913);
  CHECK(with("RendererMemoryLimitBytes: 2147483648") == c);
  CHECK(with("PlanningWorkers: 2").snapshot.planning_workers == 2);
  CHECK(with("PlanningWorkers: Auto") == c);
  CHECK(with("Placement: Block").shuffle == 2);
  CHECK(with("Placement: Shuffled").shuffle == 1);
  CHECK(with("StencilPolicy: Retain").policy == StencilPolicy::Retain);
  CHECK(change("None", "120").snapshot.frame->escape == 120.);
  for (const std::string option :
       {"WriterSlots: 65", "TileSide: 0", "TileSide: 33", "Seed: 1, Seed: 2",
        "Seeeed: 1", "PlanningWorkers: 0", "PlanningWorkers: 2147483648",
        "Attempt: 0", "Generation: 0", "Generation: 18446744073709551615",
        "MaxRecordsPerMessage: 513", "MaxTrajectoriesPerAction: 65",
        "RendererMemoryLimitBytes: 0",
        "RendererMemoryLimitBytes: 536870913, RendererMemoryLimitMiB: 512",
        "RendererMemoryLimitMiB: 0", "RendererMemoryLimitMiB: 1.5",
        "RendererMemoryLimitMiB: 17592186044416", "Placement: Auto",
        "StencilPolicy: Bad"}) {
    CAPTURE(option);
    CHECK_THROWS_WITH(with(option), Catch::Matchers::ContainsSubstring(
                                        "While parsing option ScreenTiles"));
  }
  CHECK_THROWS_WITH(change("None", "0"),
                    Catch::Matchers::ContainsSubstring("EscapeRadius"));
  CHECK_THROWS_WITH(change("Lookback", "Lookbak"),
                    Catch::Matchers::ContainsSubstring("Lookbak"));
  CHECK_THROWS_WITH(
      change("Task: Validate", ""),
      Catch::Matchers::ContainsSubstring("While parsing option ScreenTiles"));
  CHECK_THROWS_WITH(change("Task: Validate", "Task: Synthetic"),
                    Catch::Matchers::ContainsSubstring("Specify Task"));
  CHECK_THROWS_WITH(parse("ScreenTiles:\n  Diagnostic: Validate\n" + rest),
                    Catch::Matchers::ContainsSubstring("Specify Task"));
  CHECK_THROWS_WITH(
      parse(input + "  Diagnostic: Synthetic\n"),
      Catch::Matchers::ContainsSubstring("While parsing option ScreenTiles"));
  CHECK_THROWS_WITH(
      parse(input + "  PhysicalFrame: {}\n"),
      Catch::Matchers::ContainsSubstring("PhysicalFrame excludes"));
  CHECK_THROWS_WITH(parse(input + "  Mode: 6\n"),
                    Catch::Matchers::ContainsSubstring("Mode"));
  CHECK_THROWS_WITH(
      parse(input + "  Parallelization: []\n"),
      Catch::Matchers::ContainsSubstring("Parallelization must be a map"));
  CHECK_THROWS_WITH(
      parse(input + "  Parallelization: {}\n  Parallelization: {}\n"),
      Catch::Matchers::ContainsSubstring("Duplicate Parallelization"));
  CHECK_THROWS_WITH(parse(input + "  Task: Render\n"),
                    Catch::Matchers::ContainsSubstring("Task"));
  CHECK_THROWS_WITH(
      change("Lookback", "Lookbak"),
      Catch::Matchers::ContainsSubstring("While parsing option Integration"));
  CHECK_THROWS_WITH(change("FullSphere", "FishEye"),
                    Catch::Matchers::ContainsSubstring("Camera.Projection"));
  CHECK_THROWS_WITH(change("Standard", "Fast"),
                    Catch::Matchers::ContainsSubstring("Numerics requires"));
  CHECK_THROWS_WITH(change("18, 11", "17, 11"),
                    Catch::Matchers::ContainsSubstring("even width"));
  CHECK_THROWS_WITH(change("18, 11", "65536, 65536"),
                    Catch::Matchers::ContainsSubstring("Camera.Resolution"));
  CHECK_THROWS_WITH(change("Static", "Tetrad"),
                    Catch::Matchers::ContainsSubstring("Motion requires"));
  CHECK_THROWS_WITH(change("demo", "bad/run"),
                    Catch::Matchers::ContainsSubstring("identifier"));
  CHECK_THROWS_WITH(
      change("Observer:", "Trajectory: {Events: []}\n    Observer:"),
      Catch::Matchers::ContainsSubstring("While parsing option ScreenTiles"));
  for (const std::string motion :
       {"Prograde", "Retrograde", "{CoordinateVelocity: [0, 0.1, 0]}"}) {
    CHECK(change("Static", motion).snapshot.frame->event.four_velocity[2] !=
          0.);
  }
  CHECK(change("FullSphere",
               "{Perspective: {HorizontalDegrees: 90, Boundary: Clip}}")
            .keys() == c.keys());
  for (const std::string edit :
       {"Count: 1585", "Count: -1", "Fraction: [1, 0]", "Fraction: [2, 1]",
        "Count: 1, Fraction: [1, 10]"}) {
    CAPTURE(edit);
    CHECK_THROWS_WITH(
        change("Fraction: [1, 10]", edit),
        Catch::Matchers::ContainsSubstring("While parsing option ScreenTiles"));
  }
  CHECK(change("Fraction: [1, 10]", "Count: 0").direct.limit(c.keys()) == 0);
  CHECK(change("[1, 10]", "[18446744073709551614, 18446744073709551615]")
            .direct.limit(c.keys()) == c.keys() - 1);

  auto deck = [](const std::string& name) {
    auto node = YAML::LoadAllFromFile(unit_test_src_path() +
                                      "/../InputFiles/RayTracing/Screen" +
                                      name + ".yaml")
                    .at(1);
    node.remove("ResourceInfo");
    return node;
  };
  const auto still = parse(YAML::Dump(deck("Still")));
  CHECK(still.snapshot.quiet);
  CHECK_FALSE(still.snapshot.rebuild_light());
  for (const std::string invalid :
       {"", "PredictedLightStorage: null", "PredictedLightStorage: retain",
        "PredictedLightStorag: Regenerate", "PredictedLightStorage: Auto",
        "PredictedLightStorage: Retain\n    PredictedLightStorage: Retain"}) {
    CHECK_THROWS_WITH(
        change("PredictedLightStorage: Retain", invalid),
        Catch::Matchers::ContainsSubstring("PredictedLightStorage: Retain"));
  }
  CHECK_THROWS_WITH(change("PredictedLightStorage: Retain",
                           "PredictedLightStorage: Regenerate"),
                    Catch::Matchers::ContainsSubstring("requires Margin"));
  auto regenerated = deck("Still");
  auto task = regenerated["ScreenTiles"];
  task["Rendering"]["PredictedLightStorage"] = "Regenerate";
  const auto regen = serialize_and_deserialize(parse(YAML::Dump(regenerated)));
  CHECK(regen.snapshot.rebuild_light());
  CHECK(regen.frame == still.frame);
  CHECK(regen.snapshot.retention == still.snapshot.retention);
  CHECK_FALSE(regen == still);
  task["Task"] = "Validate";
  CHECK(parse(YAML::Dump(regenerated)).snapshot.rebuild_light());
  for (const auto* invalid :
       {"{TileSide: 16}", "{WriterSlots: 2}", "{MaxRecordsPerMessage: 64}",
        "{StencilPolicy: Retain}"}) {
    task["Parallelization"] = YAML::Load(invalid);
    CHECK_THROWS_WITH(parse(YAML::Dump(regenerated)),
                      Catch::Matchers::ContainsSubstring("requires Margin"));
  }
  CHECK(still == parse(YAML::Dump(deck("Expert"))));
  auto timed = deck("Sequence");
  auto subset = YAML::Clone(timed);
  subset["ScreenTiles"]["Rendering"]["PredictedLightStorage"] = "Regenerate";
  subset["ScreenTiles"]["Rendering"]["Backgrounds"] =
      YAML::Load("[ColoredCheckerboard]");
  const auto later = serialize_and_deserialize(parse(YAML::Dump(subset)));
  REQUIRE(later.upcoming.size() == 2);
  CHECK(later.snapshot.rebuild_light());
  CHECK(later.upcoming.front().rebuild_light());
  for (const auto& event : later.upcoming)
    CHECK(event.image->rendering.mask == 16);
  const auto sequence = parse(YAML::Dump(timed));
  CHECK(sequence.upcoming.size() == 2);
  CHECK(sequence.snapshot.quiet);
  CHECK(sequence.upcoming.front().quiet);
  CHECK(serialize_and_deserialize(sequence) == sequence);
  timed["ScreenTiles"]["Output"]["Logging"] = "Quiet";
  const auto muted = parse(YAML::Dump(timed));
  CHECK(muted == sequence);
  CHECK(muted.upcoming.at(1).quiet);
  timed["ScreenTiles"]["Output"]["Logging"] = "Comparison";
  const auto verbose = serialize_and_deserialize(parse(YAML::Dump(timed)));
  CHECK_FALSE(verbose.snapshot.quiet);
  CHECK_FALSE(verbose.upcoming.at(0).quiet);
  CHECK_FALSE(verbose.upcoming.at(1).quiet);
  CHECK(serialize_and_deserialize(muted) == muted);

  // Inject a completed primary. A repeat must fail before any launch
  // or request trace, including on the last event in Comparison.
  auto check_plan = [](Config config, bool silent) {
    for (;;) {
      const auto plan = FramePlan::read(config);
      REQUIRE(plan.snapshot.operation == Operation::Render);
      size_t calls = 0;
      plan.snapshot.comparison_log([&] { ++calls; });
      CHECK(calls == size_t(!silent));
      Record primary{};
      primary.begin();
      primary.commit(std::vector<double>(21), {3, 1, 0});
      ray_tracing::EventDispatch denied(false);
      denied.start = -1.;
      CHECK_THROWS_AS(solve_member(plan, 0, config.generation, 0, 0, primary),
                      std::invalid_argument);
      CHECK(denied.start == -1.);
      CHECK(primary.state == Record::State::Complete);
      CHECK(primary.work.attempts == 1);
      if (config.upcoming.empty())
        break;
      config.snapshot = config.upcoming.back();
      config.upcoming.pop_back();
      ++config.generation;
      config.frame =
          config.snapshot.frame->decision(config.direct.limit(config.keys()));
    }
  };
  check_plan(still, true);
  check_plan(sequence, true);
  check_plan(verbose, false);
  auto trajectory = timed["ScreenTiles"]["Camera"]["Trajectory"];
  trajectory["ClockOrigin"] = "";
  CHECK_THROWS_WITH(parse(YAML::Dump(timed)),
                    Catch::Matchers::ContainsSubstring("clock origin"));
  trajectory["ClockOrigin"] = "origin";
  trajectory["TimedEvents"][2]["ProperTime"] = 0;
  CHECK_THROWS_WITH(parse(YAML::Dump(timed)),
                    Catch::Matchers::ContainsSubstring("ProperTime must"));
  trajectory["TimedEvents"][2]["ProperTime"] = 2;
  trajectory["TimedEvents"][2].remove("ProperTime");
  CHECK_THROWS_WITH(parse(YAML::Dump(timed)),
                    Catch::Matchers::ContainsSubstring("ProperTime"));

  auto model = deck("SelfTest");
  auto settings = model["ScreenTiles"];
  settings["Output"] = YAML::Load(
      "{Directory: images, Run: demo, Camera: front, Sequence: preview}");
  settings["Parallelization"] = YAML::Load("{TileSide: 7, Generation: 9711}");
  auto camera = settings["Camera"];
  camera["Observer"]["Frame"] = 9007199254741009UL;
  camera["Observer"]["LookAt"][1] = 1;
  const auto asymmetric = parse(YAML::Dump(model));
  CHECK(asymmetric.side == 7);
  auto margin = asymmetric;
  margin.snapshot.operation = Operation::Validate;
  margin.verify = 0;
  margin.snapshot.quiet = true;
  margin.snapshot.image->slots = 1;
  bind(margin, 67, 0);
  LaneStorage lane;
  const auto ordinary = margin.validate(1, true, 0, 0, &lane);
  CHECK(lane.plans == 28 * sizeof(RetentionPlan));
  CHECK(ordinary == 18561930 + lane.plans);
  CHECK(lane.credits == 0);
  CHECK(lane.arena == 0);
  CHECK(lane.centers.flight == 0);
  CHECK(margin.validate(1, true, 0, 239) == ordinary + 239 * sizeof(Snapshot));
  const auto overflow_slots =
      std::numeric_limits<size_t>::max() / sizeof(Snapshot) + 1;
  CHECK_THROWS_AS(margin.validate(1, true, 0, overflow_slots),
                  std::overflow_error);
  CHECK_THROWS_AS(
      margin.validate(1, true, 0, std::numeric_limits<size_t>::max()),
      std::overflow_error);
  bind(margin, 67, 7);
  const auto all = margin.validate(1, true, 0, 0, &lane);
  CHECK(lane.credits == 1);
  CHECK(lane.centers.scratch == 16 * 272);
  CHECK(lane.centers.flight == 4 * (64 + 512 * 272));
  CHECK(lane.priorities.scratch == 512 * 48);
  CHECK(lane.endpoints.scratch == 16 * 152);
  CHECK(all == ordinary + lane.arena);
  CHECK(lane.arena == lane.centers.bytes());
  // A more expensive future mask must also pass the real allocation
  // before Validate returns, even when the current event fits.
  auto first_frame = margin;
  bind(first_frame, 7, 0);
  Controller timeline{};
  timeline.pending.reserve(3);
  timeline.pending.push_back(margin.snapshot);
  const auto backing = timeline.pending.capacity() * sizeof(Snapshot);
  first_frame.capacity = ordinary + backing;
  CHECK_THROWS_AS(timeline.begin(first_frame, 1, 1, {}, false),
                  std::invalid_argument);
  CHECK(timeline.owners.empty());
  first_frame.capacity = all + backing - 1;
  CHECK_THROWS_AS(timeline.begin(first_frame, 1, 1, {}, false),
                  std::invalid_argument);
  CHECK(timeline.owners.empty());
  first_frame.capacity = all + backing;
  CHECK(timeline.begin(first_frame, 1, 1, {}, false).empty());
  timeline.pending.front().image->camera = "wrong";
  CHECK_THROWS_AS(timeline.begin(first_frame, 1, 1, {}, false),
                  std::invalid_argument);
  margin.capacity = all;
  CHECK(Controller{}.begin(margin, 1, 1, {}, false).empty());
  CHECK_THROWS_AS(Controller{}.begin(margin, 2, 1, {}, false),
                  std::invalid_argument);
  --margin.capacity;
  CHECK_THROWS_AS(Controller{}.begin(margin, 1, 1, {}, false),
                  std::invalid_argument);
  margin.capacity = c.capacity;
  margin.snapshot.image->slots = 64;
  margin.validate(65, true, 0, 0, &lane);
  CHECK(lane.credits == 6);
  margin.validate(65, true, 63, 0, &lane);
  CHECK(lane.credits == 2);
  margin.snapshot.image->slots = 65;
  CHECK_THROWS_AS(margin.validate(1, true), std::invalid_argument);
  CHECK(asymmetric.generation == 9711);
  CHECK(asymmetric.snapshot.operation == Operation::Synthetic);
  CHECK(asymmetric.snapshot.image->frame == 9007199254741009UL);
  settings["Parallelization"]["PlanningWorkers"] = 2;
  CHECK_THROWS_WITH(
      parse(YAML::Dump(model)),
      Catch::Matchers::ContainsSubstring("PlanningWorkers requires"));
  settings["Parallelization"].remove("PlanningWorkers");
  auto events = YAML::Clone(
      deck("Sequence")["ScreenTiles"]["Camera"]["Trajectory"]["TimedEvents"]);
  for (size_t i = 0; i < events.size(); ++i) {
    events[i].remove("ProperTime");
    events[i]["Frame"] = 9007199254741009UL + i;
  }
  events[1]["Top"][3] = -1;
  events[1]["Right"][2] = -1;
  camera.remove("Observer");
  camera["Trajectory"]["Events"] = events;
  const auto actual = parse(YAML::Dump(model));
  REQUIRE(actual.upcoming.size() == 2);
  CHECK(actual.upcoming.back().image->frame == 9007199254741010UL);
  CHECK_FALSE(actual.upcoming.back().image->proper_time.has_value());
  CHECK(actual.upcoming.back().frame->event.up[3] == -1.);
  CHECK(serialize_and_deserialize(actual) == actual);
  settings["Parallelization"]["Generation"] = 18446744073709551613UL;
  CHECK_THROWS_WITH(parse(YAML::Dump(model)),
                    Catch::Matchers::ContainsSubstring("Generation must"));
  settings["Parallelization"]["Generation"] = 9711;
  events[2]["Epoch"] = 1;
  CHECK_THROWS_WITH(parse(YAML::Dump(model)),
                    Catch::Matchers::ContainsSubstring("Epoch must"));
  events[2]["Epoch"] = 2;
  events[2]["Frame"] = 9007199254741010UL;
  CHECK_THROWS_WITH(parse(YAML::Dump(model)),
                    Catch::Matchers::ContainsSubstring("Frame indices"));
  events[2]["Frame"] = 0;
  CHECK_THROWS_WITH(parse(YAML::Dump(model)),
                    Catch::Matchers::ContainsSubstring("Frame indices"));
  events[2]["Frame"] = 9007199254741011UL;
  events[2]["Right"][2] = 2;
  CHECK_THROWS_WITH(
      parse(YAML::Dump(model)),
      Catch::Matchers::ContainsSubstring("Frame 9007199254741011"));
  events.remove(2);
  events.remove(1);
  const auto single = parse(YAML::Dump(model));
  camera["Observer"] = events[0];
  camera.remove("Trajectory");
  CHECK(parse(YAML::Dump(model)) == single);
}
