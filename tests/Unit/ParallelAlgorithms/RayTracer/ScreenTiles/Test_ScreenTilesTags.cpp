// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <stdexcept>
#include <string>
#include <type_traits>

#include "DataStructures/TaggedTuple.hpp"
#include "Framework/TestHelpers.hpp"
#include "Options/ParseOptions.hpp"
#include "Parallel/CreateFromOptions.hpp"
#include "Parallel/InitializationTag.hpp"
#include "Parallel/TypeTraits.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Actions/Exchange.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Components.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Tags.hpp"
#include "Utilities/TMPL.hpp"

namespace {
using Settings = screen_tiles::Tags::Settings;
using Tile = screen_tiles::Tags::Local<screen_tiles::TileState>;
using Control = screen_tiles::Tags::Local<screen_tiles::Controller>;
static_assert(Parallel::untemplated_initialization_tag<Settings>);
static_assert(Parallel::untemplated_initialization_tag<Tile>);
static_assert(Parallel::untemplated_initialization_tag<Control>);
struct Meta {
  using settings_tag = Settings;
  using tile_actions = tmpl::list<screen_tiles::Register>;
};
using Array = screen_tiles::ScreenTile<Meta>;
using Singleton = screen_tiles::FrameControl<Meta>;
static_assert(Parallel::is_array_v<Array> and
              Parallel::is_singleton_v<Singleton>);
static_assert(std::is_same_v<Array::array_index, int>);
static_assert(std::is_same_v<Array::simple_tags_from_options,
                             tmpl::list<Settings, Tile>>);
static_assert(std::is_same_v<Singleton::simple_tags_from_options,
                             tmpl::list<Settings, Control>>);

auto parse(const std::string& input) {
  using Leaves = Settings::option_tags;
  Options::Parser<Leaves> parser("Screen tile test");
  // These fragments have no top-level suggested-value report.
  Options::Context context{};
  context.top_level = false;
  parser.parse(Options::Option{YAML::Load(input), context});
  const auto options = parser.apply<Leaves>([](auto... values) {
    return tuples::tagged_tuple_from_typelist<Leaves>{values...};
  });
  return Parallel::create_from_options<void>(
      options, tmpl::list<Settings, Tile, Control>{});
}
}  // namespace

SPECTRE_TEST_CASE("Unit.Executables.ScreenTilesTags", "[Unit][Parallel]") {
  const std::string input =
      "ScreenTiles:\n"
      "  Width: 256\n  Height: 128\n  Side: 64\n"
      "  Frame: 17\n  Generation: 5\n  Frames: 2\n"
      "  Seed: 113\n  Shuffle: 1\n  Chunk: 7\n  Reverse: 0\n"
      "  Capacity: 1073741824\n  Mode: 3\n  Verify: 0\n  Fault: 1\n";
  const auto tags = parse(input);
  const screen_tiles::Config expected{256, 128, 64, 17,         5, 2, 113,
                                      1,   7,   0,  1073741824, 3, 0, 1};
  const auto& c = tuples::get<Settings>(tags);
  CHECK(c == expected);
  CHECK(c.snapshot.quiet);
  CHECK(tuples::get<Settings>(parse(input + "  Logging: Quiet\n")) == c);
  const auto detail = parse(input + "  Logging: Comparison\n");
  CHECK_FALSE(tuples::get<Settings>(detail).snapshot.quiet);
  CHECK_THROWS_WITH(parse(input + "  Logging: Loud\n"),
                    Catch::Matchers::ContainsSubstring("Quiet or Comparison"));
  const auto capped = parse(input + "  DirectBudget: CountV1 Fraction 1 10\n");
  const auto& config = tuples::get<Settings>(capped);
  CHECK(config.direct.limit(262144) == 26214);
  CHECK(serialize_and_deserialize(config) == config);
  CHECK_THROWS_AS(config.validate(1), std::invalid_argument);
  CHECK_THROWS_WITH(
      parse(input +
            "  DirectBudget: Legacy\n  DirectBudget: CountV1 Absolute 2\n"),
      Catch::Matchers::ContainsSubstring("DirectBudget"));
  const auto regen = parse(input + "  StencilPolicy: Regenerate\n");
  const auto& changed = tuples::get<Settings>(regen);
  CHECK(changed.policy == screen_tiles::StencilPolicy::Regenerate);
  CHECK(serialize_and_deserialize(changed) == changed);
  CHECK(tuples::get<Settings>(parse(input + "  StencilPolicy: Retain\n")) == c);
  CHECK_THROWS_WITH(parse(input + "  StencilPolicy: Compact\n"),
                    Catch::Matchers::ContainsSubstring("StencilPolicy"));
  CHECK_THROWS_WITH(
      parse(input + "  StencilPolicy: Retain\n  StencilPolicy: Regenerate\n"),
      Catch::Matchers::ContainsSubstring("StencilPolicy"));
  CHECK(serialize_and_deserialize(c) == expected);
  CHECK(c.validate(4) > 0);
  const auto study = parse(
      "ScreenTiles:\n  Width: 256\n  Height: 128\n  Side: 128\n  Frame: 17\n  "
      "Generation: 1\n  Frames: 1\n  Seed: 113\n  Shuffle: 2\n  Chunk: 512\n  "
      "Reverse: 0\n  Capacity: 2147483648\n  Mode: 5\n  Verify: 1\n  Fault: "
      "0\n");
  CHECK(tuples::get<Settings>(study).validate(6) > 0);
  CHECK(tuples::get<Tile>(tags).next == screen_tiles::Kind::Prepare);
  CHECK_FALSE(tuples::get<Tile>(tags).probe);
  CHECK(tuples::get<Control>(tags).owners.empty());
  CHECK(tuples::get<Control>(tags).generation == 0);
  CHECK_THROWS_WITH(parse(input.substr(0, input.find("  Fault:"))),
                    Catch::Matchers::ContainsSubstring("Fault"));
  CHECK_THROWS_WITH(parse("Width: 256\n"),
                    Catch::Matchers::ContainsSubstring(
                        "Option 'Width' is not a valid option"));
  auto invalid = input;
  invalid.replace(invalid.find("Chunk: 7"), 8, "Chunk: 513");
  CHECK_THROWS_AS(tuples::get<Settings>(parse(invalid)).validate(1),
                  std::invalid_argument);
}
