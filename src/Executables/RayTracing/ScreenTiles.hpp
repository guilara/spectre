// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <pup.h>

#include "Options/String.hpp"
#include "Parallel/ExitCode.hpp"
#include "Parallel/Phase.hpp"
#include "Parallel/PhaseControl/ExecutePhaseChange.hpp"
#include "Parallel/TypeTraits.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Actions/Exchange.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Components.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Tags.hpp"
#include "Utilities/TMPL.hpp"

namespace screen_tiles {

struct Metavariables {
  using settings_tag = Tags::Settings;
  using tile_actions = tmpl::list<Register>;
  static inline const auto& provider = example_provider;
  // Execute starts with the tile count reduction. Start admits tiles,
  // Deliver handles messages and Collect advances each stage barrier.
  using component_list =
      tmpl::list<FrameControl<Metavariables>, ScreenTile<Metavariables>>;
  static constexpr Options::String help{
      "Render an HDF5 camera with Task: Render. Task: Validate and Diagnostic: "
      "Synthetic integrate no trajectories. See ScreenStill.yaml and "
      "ScreenExpert.yaml. Use Camera.Trajectory for sequences."};
  static constexpr std::array<Parallel::Phase, 3> default_phase_order{
      {Parallel::Phase::Initialization, Parallel::Phase::Execute,
       Parallel::Phase::Exit}};
  void pup(PUP::er&) {}
};
static_assert(Parallel::is_array_v<ScreenTile<Metavariables>>);
static_assert(Parallel::is_singleton_v<FrameControl<Metavariables>>);
}  // namespace screen_tiles

// The safe joins are simple actions inside Execute. Once they have verified
// a timed stop, use Main's normal Exit phase, including termination checks,
// Kokkos finalization and launcher status. ScreenTiles has no trigger list.
namespace PhaseControl {
template <>
inline std::optional<Parallel::Phase> arbitrate_phase_change(
    const gsl::not_null<tuples::tagged_tuple_from_typelist<
        get_phase_change_tags<screen_tiles::Metavariables>>*>
        decisions,
    const Parallel::Phase phase,
    const Parallel::GlobalCache<screen_tiles::Metavariables>&) {
  static_assert(
      !tmpl::list_contains_v<
          Parallel::GlobalCache<screen_tiles::Metavariables>::const_tags_list,
          Tags::PhaseChangeAndTriggers>);
  if (phase == Parallel::Phase::Execute &&
      screen_tiles::checkpoint::timed_stop_requested()) {
    tuples::get<Parallel::Tags::ExitCode>(*decisions) =
        Parallel::ExitCode::ContinueFromCheckpoint;
    return Parallel::Phase::Exit;
  }
  return std::nullopt;
}
}  // namespace PhaseControl
