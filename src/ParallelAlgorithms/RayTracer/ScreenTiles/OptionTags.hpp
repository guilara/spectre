// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <algorithm>

#include <cstddef>

#include <string>
#include <type_traits>
#include <vector>
#include "Options/ParseOptions.hpp"
#include "Options/String.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "Utilities/TMPL.hpp"

namespace screen_tiles::OptionTags {
Config parse_physical(const Options::Option& option);
Config parse_input(const Options::Option& option, bool report);
void validate_clock(double time, const std::string& origin);
void validate_image_options(const Config& config);
void validate_sequence(const PhysicalFrame& frame,
                       std::vector<ray_tracing::ObserverState> events);
struct ScreenTiles {
  using type = Config;
  static constexpr Options::String help{
      "Task: Render or Validate requires Rendering.Backgrounds, e.g. "
      "[UniformWhite], and Rendering.PredictedLightStorage: Retain or "
      "Regenerate. Diagnostic: Synthetic uses its fixed fixture. Supply "
      "Background.KerrSchild, Camera (Projection, Resolution and Observer "
      "or Trajectory), Refinement.SharedSamples, Integration and Output. "
      "Parallelization is optional. MaxRecordsPerMessage limits a packet. "
      "MaxTrajectoriesPerAction bounds work before yielding. "
      "RendererMemoryLimitMiB covers managed renderer storage across this "
      "process, not RSS or a per-PE limit. See ScreenExpert.yaml. "
      "Use Camera.Trajectory for sequences. PhysicalFrame is reserved for "
      "Replay and non-HDF5 studies. Flat controls are diagnostic only. "
      "Output.Logging (legacy Logging) defaults to Quiet. Use Comparison "
      "for detailed traces. StarCatalog requires File, TreeFormat "
      "(InMemoryKDTree or PersistentKDTree), Storage (Resident) and "
      "external pins. Synthetic Reconstruction requires Triangulated, "
      "HybridBeam or EllipticalBeam and the matching PSF. See "
      "ScreenStars.yaml. FullSensor and Gaia D1 are Validate only."};
};
struct Width {
  using type = size_t;
  static constexpr Options::String help{
      "Panorama width in pixels, even and at least 4."};
};
struct Height {
  using type = size_t;
  static constexpr Options::String help{
      "Panorama height in pixels, at least 2."};
};
struct Side {
  using type = size_t;
  static constexpr Options::String help{
      "Tile side 1 to 64. Study modes also support 128."};
};
struct Frame {
  using type = size_t;
  static constexpr Options::String help{
      "Positive frame identifier. For modes 3 through 6 use the request file "
      "token."};
};
struct Generation {
  using type = size_t;
  static constexpr Options::String help{
      "Positive first generation number for message validation."};
};
struct Frames {
  using type = size_t;
  static constexpr Options::String help{
      "Number of successive generations (1 to 16)."};
};
struct Seed {
  using type = size_t;
  static constexpr Options::String help{
      "Seed for placement shuffling only. Sampling is unchanged."};
};
struct Shuffle {
  using type = size_t;
  static constexpr Options::String help{
      "PE placement. 0 cyclic, 1 shuffled. Study modes add 2 blocks and 3 "
      "weighted."};
};
struct Chunk {
  using type = size_t;
  static constexpr Options::String help{
      "Records per message (1 to 512). The probe file sets the solve batch."};
};
struct Reverse {
  using type = size_t;
  static constexpr Options::String help{
      "Use 1 to reverse issue order or 0 for forward order."};
};
struct Capacity {
  using type = size_t;
  static constexpr Options::String help{
      "Aggregate renderer admission budget in bytes."};
};
struct Mode {
  using type = size_t;
  static constexpr Options::String help{
      "Synthetic corrections (0 none, 1 every 97th key starting at zero, 2 "
      "all), 3 sparse, 4 analytic, 5 replay or 6 timed analytic."};
};
struct Verify {
  using type = size_t;
  static constexpr Options::String help{
      "Write tile comparisons (1 up to 196608 pixels, 0 off)."};
};
struct Fault {
  using type = size_t;
  static constexpr Options::String help{
      "Test injection. Use 0 normally, 1 for failure or 2 for a short reply."};
};
struct StencilPolicy {
  using type = std::string;
  static constexpr Options::String help{
      "Retain (default) or Regenerate the stencil before correction."};
};
struct DirectBudget {
  using type = std::string;
  static constexpr Options::String help{
      "CountV1 or perspective EligibleV1, Absolute K or Fraction A B."};
};
using Required =
    tmpl::list<Width, Height, Side, Frame, Generation, Frames, Seed, Shuffle,
               Chunk, Reverse, Capacity, Mode, Verify, Fault>;
using Leaves = tmpl::push_back<Required, StencilPolicy, DirectBudget>;
}  // namespace screen_tiles::OptionTags

namespace Options {
template <>
struct create_from_yaml<screen_tiles::Config> {
  template <typename Metavariables>
  static screen_tiles::Config create(const Option& option) {
    // All Parser leaves are required. Supply only the missing default on
    // a private copy, retaining duplicate and unknown key diagnostics.
    using namespace screen_tiles;
    auto node = YAML::Clone(option.node());
    // Both legacy schemas lack the modern Output map.
    bool quiet = true;
    if (node.IsMap() && node["Logging"].IsDefined() &&
        (node["PhysicalFrame"].IsDefined() || node["Mode"].IsDefined())) {
      const auto logging =
          Option{node["Logging"], option.context()}.parse_as<std::string>();
      if (logging != "Quiet" && logging != "Comparison")
        PARSE_ERROR(option.context(), "Logging must be Quiet or Comparison");
      quiet = logging == "Quiet";
      node.remove("Logging");
    }
    if (node.IsMap() && node["PhysicalFrame"].IsDefined()) {
      // Legacy comparison dumps have a fixed eight-component layout.
      const auto legacy = node["PhysicalFrame"];
      if (legacy.IsMap() && legacy["Execution"].IsDefined() &&
          legacy["Execution"].IsMap() &&
          legacy["Execution"]["Action"].IsDefined() &&
          (legacy["Execution"]["Action"].Scalar() == "Render" ||
           legacy["Execution"]["Action"].Scalar() == "Validate")) {
        const auto block = node["Rendering"];
        const auto example =
            "Legacy physical tasks require ScreenTiles.Rendering.Backgrounds: "
            "[UniformWhite, CelestialDirection, BlackWhiteCheckerboard, "
            "AnalyticGalacticPlane]. Use Task: Render for subsets.";
        if (!block.IsDefined() || !block.IsMap() || block.size() != 1 ||
            !block["Backgrounds"].IsDefined() ||
            !block["Backgrounds"].IsSequence())
          PARSE_ERROR(option.context(), example);
        const auto names = block["Backgrounds"];
        if (names.size() != 4)
          PARSE_ERROR(option.context(), example);
        for (const auto& bg : backgrounds)
          if (historical.contains(bg.sky) &&
              std::count_if(names.begin(), names.end(), [&](const auto& entry) {
                return entry.IsScalar() && entry.Scalar() == bg.name;
              }) != 1)
            PARSE_ERROR(option.context(), example);
        node.remove("Rendering");
      }
      if (node.size() != 1)
        PARSE_ERROR(option.context(), "PhysicalFrame excludes legacy settings");
      auto config = screen_tiles::OptionTags::parse_physical(
          Option{node["PhysicalFrame"], option.context()});
      config.snapshot.quiet = quiet;
      return config;
    }
    if (node.IsMap() &&
        (node["Task"].IsDefined() || node["Diagnostic"].IsDefined() ||
         node["Camera"].IsDefined() || node["Integration"].IsDefined() ||
         node["Refinement"].IsDefined() || node["Background"].IsDefined() ||
         node["Output"].IsDefined() || node["Parallelization"].IsDefined())) {
      // Standalone parser calls have no executable startup to report.
      return screen_tiles::OptionTags::parse_input(
          option, !std::is_same_v<Metavariables, NoSuchType>);
    }
    if (node.IsMap() && !node["StencilPolicy"].IsDefined())
      node["StencilPolicy"] = "Retain";
    if (node.IsMap() && !node["DirectBudget"].IsDefined())
      node["DirectBudget"] = "Legacy";
    Parser<screen_tiles::OptionTags::Leaves> parser(
        screen_tiles::OptionTags::ScreenTiles::help);
    parser.parse(Option{node, option.context()});
    const auto value = parser.get<screen_tiles::OptionTags::StencilPolicy>();
    if (value != "Retain" && value != "Regenerate")
      PARSE_ERROR(option.context(),
                  "StencilPolicy must be Retain or Regenerate");
    const auto direct = screen_tiles::DirectBudget::parse(
        parser.get<screen_tiles::OptionTags::DirectBudget>());
    auto config = parser.apply<screen_tiles::OptionTags::Required>(
        [&value, direct](auto... args) {
          return Config{args...,
                        value == "Retain" ? StencilPolicy::Retain
                                          : StencilPolicy::Regenerate,
                        direct};
        });
    config.snapshot.quiet = quiet;
    return config;
  }
};
}  // namespace Options
