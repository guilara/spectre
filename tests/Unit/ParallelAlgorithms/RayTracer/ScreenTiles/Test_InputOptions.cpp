// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <cstdint>
#include <limits>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>
#include "Framework/TestHelpers.hpp"
#include "Framework/TestingFramework.hpp"
#include "Informer/InfoFromBuild.hpp"
#include "Options/ParseOptions.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"

namespace {
using namespace screen_tiles;
Config parse(const std::string& text) {
  Options::Parser<tmpl::list<OptionTags::ScreenTiles>> p{"Test"};
  p.parse(text);
  return p.get<OptionTags::ScreenTiles>();
}
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.InputOptions",
                  "[Unit][Parallel]") {
  const std::string input = R"(ScreenTiles:
  Task: Validate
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
  CHECK_FALSE(c.snapshot.quiet);
  auto output = [&](const std::string& extra) {
    return change("Sequence: preview", "Sequence: preview, " + extra);
  };
  CHECK(output("Logging: Comparison, Diagnostics: []") == c);
  const auto quiet = output("Logging: Quiet");
  CHECK(quiet.snapshot.quiet);
  CHECK(quiet.frame == c.frame);
  CHECK(serialize_and_deserialize(quiet) == quiet);
  size_t formatted = 0;
  quiet.snapshot.comparison_log([&] { ++formatted; });
  CHECK(formatted == 0);
  c.snapshot.comparison_log([&] { ++formatted; });
  CHECK(formatted == 1);
  CHECK(output("Diagnostics: [{Fields: [Beam], Every: {Interval: 1}, "
               "Frames: [18446744073709551615]}]") == c);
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
  CHECK_THROWS_WITH(change("Task: Validate", "Diagnostic: Validate"),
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
  CHECK(parse(YAML::Dump(deck("Still"))) == parse(YAML::Dump(deck("Expert"))));
  auto timed = deck("Sequence");
  const auto sequence = parse(YAML::Dump(timed));
  CHECK(sequence.upcoming.size() == 2);
  CHECK(serialize_and_deserialize(sequence) == sequence);
  timed["ScreenTiles"]["Output"]["Logging"] = "Quiet";
  const auto muted = parse(YAML::Dump(timed));
  CHECK(muted.upcoming.at(1).quiet);
  CHECK(serialize_and_deserialize(muted) == muted);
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
