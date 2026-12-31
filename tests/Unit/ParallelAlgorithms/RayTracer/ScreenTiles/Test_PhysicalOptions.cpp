// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <string>
#include "Options/ParseOptions.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.PhysicalOptions",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  const std::string rendering = R"(  Rendering:
    Backgrounds:
      - UniformWhite
      - CelestialDirection
      - BlackWhiteCheckerboard
      - AnalyticGalacticPlane
)";
  const std::string input = R"(ScreenTiles:
  Logging: Quiet
  Rendering:
    Backgrounds:
      - UniformWhite
      - CelestialDirection
      - BlackWhiteCheckerboard
      - AnalyticGalacticPlane
  PhysicalFrame:
    Projection: FullSphere
    Width: 18
    Height: 9
    Generation: 5
    DirectBudget: CountV1 Fraction 1 10
    Side: 8
    Chunk: 128
    Capacity: 536870913
    StencilPolicy: Regenerate
    Seed: 5
    Shuffle: 0
    Background: {Mass: 2, SpinZ: 0.5}
    Observer:
      Epoch: 1
      Position: [10, 0, 0]
      Motion: Velocity
      Velocity: [0, 0.1, 0]
      LookAt: [0, 0, 0]
      Up: [0, 0, 1]
    Solver:
      TargetRadius: 100
      Lookback: 220
      EnergyLimit: 5
      EscapeRadius: 120
      AbsoluteTolerance: 1.e-9
      RelativeTolerance: 1.e-9
      MaxTrials: 12000
      MaxQueries: 90000
      MaxRootWork: 150000
    Execution: {Action: Validate, Batch: 4, PlanningWorkers: 2}
)";
  auto parse = [](const std::string& text) {
    Options::Parser<tmpl::list<OptionTags::ScreenTiles>> p{"Test"};
    // These fragments have no top-level suggested-value report.
    Options::Context context{};
    context.top_level = false;
    p.parse(Options::Option{YAML::Load(text), context});
    return p.get<OptionTags::ScreenTiles>();
  };
  CHECK_THROWS_WITH(parse("ScreenTiles: {PhysicalFrame: {Trajectory: {}}}"),
                    Catch::Matchers::ContainsSubstring("Camera.Trajectory"));
  auto hdf = input.substr(0, input.find("    Execution:"));
  hdf.erase(hdf.find(rendering), rendering.size());
  CHECK_THROWS_WITH(
      parse(hdf + "    Execution: {Action: Synthetic, Output: HDF5}"),
      Catch::Matchers::ContainsSubstring("Diagnostic: Synthetic"));
  const auto replay_image = parse(hdf + R"(    ArchiveToken: 17
    Execution:
      Action: Replay
      Output: HDF5
      Batch: 4
      WriterSlots: 2
      Image:
        Directory: images
        Run: demo
        Camera: front
        Sequence: archive
        Frame: 9007199254741009
        ProperTime: 2.5
        ClockOrigin: start
)");
  CHECK(replay_image.snapshot.operation == Operation::Replay);
  CHECK(replay_image.snapshot.archive_token == 17);
  CHECK(replay_image.capacity == 536870913);
  CHECK(replay_image.snapshot.image->slots == 2);
  CHECK(replay_image.snapshot.image->proper_time == 2.5);
  auto perspective = input;
  perspective.replace(perspective.find("FullSphere"), 10, "Perspective");
  CHECK_THROWS_WITH(parse(perspective),
                    Catch::Matchers::ContainsSubstring(
                        "Expected FullSphere or grouped Perspective"));
  perspective.replace(perspective.find("Perspective"), 11,
                      "{Perspective: {HorizontalDegrees: 90}}");
  CHECK_THROWS_WITH(parse(perspective),
                    Catch::Matchers::ContainsSubstring("requires EligibleV1"));
  perspective.replace(perspective.find("CountV1"), 7, "EligibleV1");
  const auto margin = parse(perspective);
  CHECK(margin.snapshot.frame->margin);
  CHECK_FALSE(margin.snapshot.compact);
  auto product = perspective;
  product.insert(product.find("Action:"), "Output: Compact, ");
  CHECK(parse(product).snapshot.compact);
  auto grouped = product;
  grouped.replace(grouped.find("Compact"), 7, "Grouped");
  CHECK(parse(grouped).snapshot.region == 256);
  grouped.insert(grouped.find("Action:"), "RegionSide: 0, ");
  CHECK_THROWS_WITH(parse(grouped),
                    Catch::Matchers::ContainsSubstring("Empty Grouped region"));
  auto replay = product;
  replay.erase(replay.find(rendering), rendering.size());
  replay.replace(replay.find("Validate"), 8, "Replay");
  CHECK_THROWS_WITH(parse(replay), Catch::Matchers::ContainsSubstring(
                                       "Compact Replay is unsupported"));
  product.replace(product.find("Compact"), 7, "Lossy");
  CHECK_THROWS_WITH(parse(product), Catch::Matchers::ContainsSubstring(
                                        "Unknown physical Output"));
  CHECK(margin.keys() > 18 * 9 * 8);
  auto clip = perspective;
  clip.insert(clip.find("}}"), ", Boundary: Clip");
  CHECK(parse(clip).keys() == 18 * 9 * 8);
  clip.replace(clip.find("Clip"), 4, "Mirror");
  CHECK_THROWS_WITH(parse(clip), Catch::Matchers::ContainsSubstring(
                                     "Expected Margin or Clip"));
  perspective.replace(perspective.find("Validate"), 8, "Render");
  perspective.replace(perspective.find("PlanningWorkers: 2"), 18,
                      "PlanningWorkers: 0");
  CHECK(parse(perspective).snapshot.operation == Operation::Render);
  perspective.erase(perspective.find(rendering), rendering.size());
  CHECK_THROWS_WITH(parse(perspective), Catch::Matchers::ContainsSubstring(
                                            "Rendering.Backgrounds"));
  perspective.replace(perspective.find("Render"), 6, "Replay");
  CHECK_THROWS_WITH(parse(perspective),
                    Catch::Matchers::ContainsSubstring("Perspective Replay"));
  auto defaults = input;
  for (const std::string key :
       {"    Shuffle: 0\n", "    Seed: 5\n", ", PlanningWorkers: 2"})
    defaults.erase(defaults.find(key), key.size());
  const auto basic = parse(defaults);
  CHECK(basic.snapshot.planning_workers == 0);
  CHECK(basic.shuffle == 0);
  auto c = parse(input);
  CHECK(basic.frame == c.frame);
  REQUIRE(c.snapshot.frame);
  CHECK(c.snapshot.frame->mass == 2.);
  CHECK(c.snapshot.frame->event.epoch == 1.);
  CHECK(c.snapshot.frame->escape == 120.);
  CHECK(c.direct.limit(18 * 9 * 8) == 129);
  CHECK(c.placement(1, {}).size() == 1);
  CHECK_THROWS_WITH(parse(input + "  Mode: 5\n"),
                    Catch::Matchers::ContainsSubstring("excludes legacy"));
  CHECK_THROWS_WITH(parse(input + "    Width: 4\n"),
                    Catch::Matchers::ContainsSubstring("Width"));
}
