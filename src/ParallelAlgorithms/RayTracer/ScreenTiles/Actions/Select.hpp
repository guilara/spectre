// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "DataStructures/DataBox/DataBox.hpp"
#include "Parallel/GlobalCache.hpp"
#include "Parallel/Invoke.hpp"
#include "Parallel/Reduction.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageTransport.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Tags.hpp"
#include "Utilities/Gsl.hpp"

namespace screen_tiles {
template <class M>
struct ScreenTile;
template <class M>
struct FrameControl;
template <class M>
void send(const Parallel::GlobalCache<M>& cache, Message msg);
struct AdvanceSelection;

struct CountDigit {
  template <class Component, class DbTags, class M>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, int id,
                    const Round& round) {
    const auto c = db::get<typename M::settings_tag>(box);
    if (c.snapshot.image && round.generation < c.generation) {
      return;
    }
    Histogram local{};
    db::mutate<Tags::Local<TileState>>(
        [&](auto state) {
          local = state->contribute(c, static_cast<size_t>(id), round);
        },
        make_not_null(&box));
    using Data =
        Parallel::ReductionData<Parallel::ReductionDatum<Histogram, Combine>>;
    Parallel::contribute_to_reduction<AdvanceSelection>(
        Data{std::move(local)},
        Parallel::get_parallel_component<ScreenTile<M>>(cache)[id],
        Parallel::get_parallel_component<FrameControl<M>>(cache));
  }
};

template <class M>
void dispatch_round(const Parallel::GlobalCache<M>& cache,
                    const Controller& state, std::vector<Message> messages) {
  if (state.stage == Kind::Select) {
    auto tiles = Parallel::get_parallel_component<ScreenTile<M>>(cache);
    Parallel::simple_action<CountDigit>(tiles, state.selection->round);
  }
  for (auto& msg : messages)
    send(cache, std::move(msg));
}

struct AdvanceSelection {
  template <class Component, class DbTags, class M, class Index>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, const Index&,
                    const Histogram& sum) {
    const auto c = db::get<typename M::settings_tag>(box);
    db::mutate<Tags::Local<Controller>>(
        [&](auto state) {
          if (c.snapshot.image && sum.round.generation < c.generation) {
            return;
          }
          auto messages = state->reduce(c, sum);
          if (state->stage == Kind::Select && !state->selection) {
            transport::checkpoint_terminal(false);
            return;
          }
          dispatch_round(cache, *state, std::move(messages));
        },
        make_not_null(&box));
  }
};
}  // namespace screen_tiles
