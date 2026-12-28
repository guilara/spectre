// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <optional>
#include <utility>

#include "DataStructures/DataBox/DataBox.hpp"
#include "DataStructures/TaggedTuple.hpp"
#include "Parallel/AlgorithmExecution.hpp"
#include "Parallel/DistributedObject.hpp"
#include "Parallel/GlobalCache.hpp"
#include "Parallel/Invoke.hpp"
#include "Parallel/Reduction.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Actions/Select.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Tags.hpp"
#include "Utilities/Functional.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

namespace screen_tiles {
template <class M>
struct ScreenTile;
template <class M>
struct FrameControl;
struct Deliver;
struct Collect;
template <class M>
void send(const Parallel::GlobalCache<M>& cache, Message msg) {
  const int target = static_cast<int>(msg.destination);
  Parallel::simple_action<Deliver>(
      Parallel::get_parallel_component<ScreenTile<M>>(cache)[target],
      std::move(msg));
}
struct Deliver {
  template <class Component, class DbTags, class M>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, const int id,
                    Message msg) {
    auto c = db::get<typename M::settings_tag>(box);
    Message out{};
    db::mutate<Tags::Local<TileState>>(
        [&](auto state) {
          out = state->advance(c, static_cast<size_t>(id), cache.my_proc(),
                               cache.my_node(), std::move(msg), M::provider);
        },
        make_not_null(&box));
    if (out.kind == Kind::Done || out.kind == Kind::Scores) {
      auto proxy = Parallel::get_parallel_component<FrameControl<M>>(cache);
      Parallel::simple_action<Collect>(proxy, std::move(out));
    } else {
      send(cache, std::move(out));
    }
  }
};
struct Collect {
  template <class Component, class DbTags, class M, class Index>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, const Index&,
                    const Message& msg) {
    auto c = db::get<typename M::settings_tag>(box);
    db::mutate<Tags::Local<Controller>>(
        [&](auto state) {
          dispatch_round(cache, *state,
                         state->accept(c, msg, M::provider.finish));
        },
        make_not_null(&box));
  }
};
struct Start {
  template <class Component, class DbTags, class M, class Index>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, const Index&,
                    size_t count) {
    auto c = db::get<typename M::settings_tag>(box);
    db::mutate<Tags::Local<Controller>>(
        [&](auto state) {
          const auto& ignored = cache.get_resource_info().procs_to_ignore();
          for (auto& out :
               state->begin(c, static_cast<size_t>(cache.number_of_procs()),
                            count, Ids(ignored.begin(), ignored.end())))
            send(cache, std::move(out));
        },
        make_not_null(&box));
  }
};
struct Register {
  template <class DbTags, class... Inboxes, class M, class List,
            class Component>
  static Parallel::iterable_action_return_t apply(
      db::DataBox<DbTags>&, const tuples::TaggedTuple<Inboxes...>&,
      const Parallel::GlobalCache<M>& cache, const int id, const List&,
      const Component*) {
    const Parallel::ReductionData<
        Parallel::ReductionDatum<size_t, funcl::Plus<>>>
        one{1ul};
    const auto& proxy =
        Parallel::get_parallel_component<ScreenTile<M>>(cache)[id];
    Parallel::contribute_to_reduction<Start>(
        one, proxy, Parallel::get_parallel_component<FrameControl<M>>(cache));
    return {Parallel::AlgorithmExecution::Pause, std::nullopt};
  }
};
}  // namespace screen_tiles
