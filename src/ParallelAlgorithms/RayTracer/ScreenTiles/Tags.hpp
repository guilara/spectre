// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "DataStructures/DataBox/Tag.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "Utilities/TMPL.hpp"

namespace screen_tiles::Tags {
struct Settings : db::SimpleTag {
  using type = Config;
  using option_tags = tmpl::list<OptionTags::ScreenTiles>;
  static constexpr bool pass_metavariables = false;
  static Config create_from_options(const Config& config) { return config; }
};
template <class State>
struct Local : db::SimpleTag {
  using type = State;
  using option_tags = tmpl::list<>;
  static constexpr bool pass_metavariables = false;
  static State create_from_options() { return {}; }
};
}  // namespace screen_tiles::Tags
