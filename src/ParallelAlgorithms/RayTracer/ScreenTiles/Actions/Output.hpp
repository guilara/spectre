// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstdio>
#include <stdexcept>
#include <utility>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Actions/Select.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageTransport.hpp"

namespace screen_tiles {
struct WriterNotice;
inline void request_tiles(ImageFlow& flow) {
  while (auto r = flow.reserve()) {
    transport::reserve(*r);
  }
}
template <class M>
void collect_tile(const Parallel::GlobalCache<M>& cache, Controller& state,
                  const Config& c, const Message& msg) {
  const bool opening = c.snapshot.image && state.stage == Kind::Rays;
  auto next = state.accept(c, msg, M::provider.finish);
  if ((state.stage == Kind::Centers || state.stage == Kind::Rays) &&
      !state.owners.empty() && state.completed == state.owners.size()) {
    // Only a verified checkpoint can return a latched join.
    transport::checkpoint_terminal(state.stage == Kind::Rays);
    return;
  }
  if (!state.output) {
    dispatch_round(cache, state, std::move(next));
    return;
  }
  auto& flow = *state.output;
  if (state.stage == Kind::Correct) {
    if (opening) {
      auto proxy = Parallel::get_parallel_component<FrameControl<M>>(cache);
      transport::open(
          c, std::move(state.choices), [proxy](writer::Reply reply) {
            auto target = proxy;
            Parallel::simple_action<WriterNotice>(target, std::move(reply));
          });
    }
    for (auto& command : next) {
      auto pe = state.owners.at(command.destination);
      flow.enqueue(std::move(command), pe);
    }
    request_tiles(flow);
  } else if (state.generation != c.generation) {
    flow.finish();
    transport::finish(flow.ticket);
  } else {
    dispatch_round(cache, state, std::move(next));
  }
}
// Release has joined every tile and the service retires its lane before
// Published. A queued continuation also lets the last callback return.
struct NextFrame {
  template <class Component, class DbTags, class M, class Index>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, const Index&,
                    size_t previous) {
    db::mutate<Tags::Local<Controller>, typename M::settings_tag>(
        [&](auto state, auto settings) {
          auto& c = *settings;
          if (!state->published || c.generation != previous) {
            return;
          }
          const auto count = state->owners.size();
          const auto frame = c.snapshot.image->frame;
          const bool more = state->advance_frame(c, previous);
          std::printf("FRAME_DRAIN,%zu,%zu,%zu\n", frame, previous, count);
          if (!more) {
            transport::terminal();
            return;
          }
          const auto& ignored = cache.get_resource_info().procs_to_ignore();
          for (auto& out :
               state->begin(c, static_cast<size_t>(cache.number_of_procs()),
                            count, Ids(ignored.begin(), ignored.end()))) {
            send(cache, std::move(out));
          }
        },
        make_not_null(&box));
  }
};
struct WriterNotice {
  template <class Component, class DbTags, class M, class Index>
  static void apply(db::DataBox<DbTags>& box,
                    const Parallel::GlobalCache<M>& cache, const Index&,
                    const writer::Reply& reply) {
    const auto& c = db::get<typename M::settings_tag>(box);
    db::mutate<Tags::Local<Controller>>(
        [&](auto state) {
          if (!state->output)
            return;
          auto& flow = *state->output;
          const auto& r = reply.request;
          if (r.ticket != flow.ticket || flow.terminal()) {
            return;
          }
          using writer::Event;
          try {
            switch (reply.event) {
              case Event::Ready:
                flow.ready();
                break;
              case Event::Grant:
                send(cache, flow.grant(r));
                break;
              case Event::Pressure:
                flow.pressure(r);
                if (!c.snapshot.quiet)
                  std::printf("IMAGE_PRESSURE,%zu\n", r.tile);
                break;
              case Event::Ack:
                if (auto done = flow.ack(r)) {
                  collect_tile(cache, *state, c, *done);
                }
                break;
              case Event::Sealed:
                flow.sealed();
                transport::publish({flow.ticket, reply.receipt});
                break;
              case Event::Published: {
                flow.published();
                state->published = true;
                auto control =
                    Parallel::get_parallel_component<FrameControl<M>>(cache);
                Parallel::simple_action<NextFrame>(control, c.generation);
                state->output.reset();
                std::printf(
                    "IMAGE_PUBLISHED,%zu,%zu,%zu,%zu,%zu,%.9f,%.9f,%.9f\n",
                    r.ticket.generation, r.ticket.attempt, reply.count,
                    reply.concurrency, reply.peak, reply.writing, reply.closing,
                    reply.publication);
                const auto& settings = c.snapshot.image.value();
                const auto manifest = image::manifest_path(
                    settings.directory, image_identity(settings));
                checkpoint::image_published(manifest);
                std::printf("IMAGE_MANIFEST,%s\n", manifest.c_str());
                std::fflush(stdout);
                return;
              }
              default:
                throw std::logic_error("Unexpected ScreenWriter response");
              case Event::Failed:
                std::fprintf(stderr, "FRAME_FAILED,%zu\n",
                             c.snapshot.image->frame);
                flow.failed();
                transport::terminal();
                throw std::runtime_error(
                    "HDF5 ScreenWriter failed. Check the destination, "
                    "permissions, attempt and existing frame.h5. No overwrite "
                    "or automatic retry.");
            }
            request_tiles(flow);
          } catch (...) {
            if (!flow.terminal()) {
              transport::cancel(flow.ticket);
            }
            throw;
          }
        },
        make_not_null(&box));
  }
};
}  // namespace screen_tiles
