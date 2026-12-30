// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <unordered_set>
#include <vector>

#include "DataStructures/TaggedTuple.hpp"
#include "Parallel/Algorithms/AlgorithmArray.hpp"
#include "Parallel/Algorithms/AlgorithmSingleton.hpp"
#include "Parallel/DistributedObject.hpp"
#include "Parallel/GlobalCache.hpp"
#include "Parallel/Phase.hpp"
#include "Parallel/PhaseDependentActionList.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Actions/Exchange.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Tags.hpp"
#include "Utilities/TMPL.hpp"

namespace screen_tiles {
template <class M>
struct ScreenTile {
  using chare_type = Parallel::Algorithms::Array;
  static constexpr bool checkpoint_data = true;
  using metavariables = M;
  using phase_dependent_action_list =
      tmpl::list<Parallel::PhaseActions<Parallel::Phase::Execute,
                                        typename M::tile_actions>>;
  using simple_tags_from_options =
      tmpl::list<typename M::settings_tag, Tags::Local<TileState>>;
  using array_index = int;
  using array_allocation_tags = tmpl::list<>;
  static void execute_next_phase(Parallel::Phase phase,
                                 const Parallel::CProxy_GlobalCache<M>& cache) {
    Parallel::get_parallel_component<ScreenTile<M>>(
        *Parallel::local_branch(cache))
        .start_phase(phase);
  }
  static void allocate_array(
      Parallel::CProxy_GlobalCache<M>& cache,
      const tuples::tagged_tuple_from_typelist<simple_tags_from_options>&
          options,
      const tuples::tagged_tuple_from_typelist<array_allocation_tags>& = {},
      const std::unordered_set<size_t>& excluded = {}) {
    auto& local = *Parallel::local_branch(cache);
    auto& proxy = Parallel::get_parallel_component<ScreenTile<M>>(local);
    auto owners = tuples::get<typename M::settings_tag>(options).placement(
        static_cast<size_t>(local.number_of_procs()),
        Ids(excluded.begin(), excluded.end()));
    auto initial = options;
    // Release the backing storage too. Tiles carry only their active plan.
    std::vector<Snapshot>{}.swap(
        tuples::get<typename M::settings_tag>(initial).upcoming);
    for (size_t i = 0; i < owners.size(); ++i)
      proxy[static_cast<int>(i)].insert(cache, initial, owners[i]);
    proxy.doneInserting();
  }
};
template <class M>
struct FrameControl {
  using chare_type = Parallel::Algorithms::Singleton;
  static constexpr bool checkpoint_data = true;
  using metavariables = M;
  using phase_dependent_action_list = tmpl::list<
      Parallel::PhaseActions<Parallel::Phase::Execute, tmpl::list<>>>;
  using simple_tags_from_options =
      tmpl::list<typename M::settings_tag, Tags::Local<Controller>>;
  static void execute_next_phase(Parallel::Phase phase,
                                 const Parallel::CProxy_GlobalCache<M>& cache) {
    Parallel::get_parallel_component<FrameControl<M>>(
        *Parallel::local_branch(cache))
        .start_phase(phase);
  }
};
}  // namespace screen_tiles
