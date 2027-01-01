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
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Actions/Output.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Actions/Select.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Tags.hpp"
#include "Utilities/Functional.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TMPL.hpp"

#ifdef SPECTRE_SCREEN_STELLAR
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarRun.hpp"
#endif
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
    const auto& before = db::get<typename M::settings_tag>(box);
    if (before.snapshot.image && msg.generation < before.generation) {
      return;
    }
    if (before.snapshot.image && msg.kind == Kind::Prepare &&
        msg.generation == before.generation + 1) {
      const auto& old = db::get<Tags::Local<TileState>>(box);
      if (old.generation != before.generation || old.next != Kind::Prepare ||
          old.live || old.work || msg.config.generation != msg.generation ||
          msg.destination != static_cast<size_t>(id) ||
          !msg.config.snapshot.image || !msg.config.upcoming.empty()) {
        throw std::logic_error("Invalid frame transition");
      }
      before.check_successor(msg.config);
      db::mutate<typename M::settings_tag>(
          [&](auto settings) { *settings = msg.config; }, make_not_null(&box));
    }
    auto c = db::get<typename M::settings_tag>(box);
    Message out{};
    db::mutate<Tags::Local<TileState>>(
        [&](auto state) {
#ifdef SPECTRE_SCREEN_STELLAR
          if (c.stellar_request) {
            out = stars::execute(*state, c, static_cast<size_t>(id),
                                 cache.my_proc(), std::move(msg));
            return;
          }
#endif
          const bool correcting =
              msg.kind == Kind::Correct ||
              (c.snapshot.rebuild_light() &&
               (state->next == Kind::Correct || state->next == Kind::Release));
          try {
            out = state->advance(c, static_cast<size_t>(id), cache.my_proc(),
                                 cache.my_node(), std::move(msg), M::provider);
            if (c.snapshot.image && out.kind == Kind::Done &&
                out.ordinal == static_cast<size_t>(Kind::Correct))
              transport::submit(c, static_cast<size_t>(cache.my_proc()),
                                static_cast<size_t>(id),
                                std::exchange(state->output, image::Tile{}));
          } catch (...) {
            if (c.snapshot.image) {
              std::fprintf(stderr, "FRAME_FAILED,%zu\n",
                           c.snapshot.image->frame);
            }
            if (c.snapshot.image && correcting) {
              if (c.snapshot.rebuild_light())
                state->cancel_correction();
              transport::cancel({0, c.generation, c.snapshot.attempt});
            }
            throw;
          }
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
#ifdef SPECTRE_SCREEN_STELLAR
          if (c.stellar_request) {
            try {
              if (auto command = stars::collect(*state, c, msg))
                send(cache, std::move(*command));
            } catch (...) {
              state->stellar_run.reset();
              throw;
            }
            return;
          }
#endif
          if (c.snapshot.image && msg.generation < c.generation) {
            return;
          }
          if (c.snapshot.image && msg.kind == Kind::Done &&
              msg.ordinal == static_cast<size_t>(Kind::Correct)) {
            if (!state->output || state->output->terminal()) {
              return;
            }
            try {
              if (auto joined = state->output->done(msg)) {
                collect_tile(cache, *state, c, *joined);
              }
            } catch (...) {
              transport::cancel(state->output->ticket);
              throw;
            }
          } else
            collect_tile(cache, *state, c, msg);
        },
        make_not_null(&box));
  }
};
struct Start {
  template <class Component, class DbTags, class M, class Index>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, const Index&,
                    size_t count) {
    db::mutate<Tags::Local<Controller>, typename M::settings_tag>(
        [&](auto state, auto settings) {
          auto& c = *settings;
          if (state->generation || !state->owners.empty()) {
            throw std::logic_error("Duplicate screen initialization");
          }
#ifdef SPECTRE_SCREEN_STELLAR
          if (c.stellar_request) {
            if (auto command = stars::start(*state, c, cache.number_of_procs(),
                                            cache.number_of_nodes(), count))
              send(cache, std::move(*command));
            return;
          }
#endif
          c.check_binding();
          const auto& excluded = cache.get_resource_info().procs_to_ignore();
          const Ids reserved(excluded.begin(), excluded.end());
          if (c.snapshot.image && cache.number_of_nodes() != 1)
            throw std::invalid_argument("HDF5 requires one Charm node");
          if (c.snapshot.image && c.snapshot.operation != Operation::Validate)
            transport::monitor();
          checkpoint::initialize(
              c, static_cast<size_t>(cache.number_of_procs()), reserved);
          state->pending = std::exchange(c.upcoming, {});
          for (auto& out :
               state->begin(c, static_cast<size_t>(cache.number_of_procs()),
                            count, reserved))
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
