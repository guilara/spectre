// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <map>
#include <set>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles {
struct Record {
  enum class State { Pending, Running, Complete, Failed };
  void begin();
  void commit(std::vector<double> payload,
              ray_tracing::screen::diffuse::Work counters);
  State state = State::Pending;
  std::set<size_t> remaining{};
  std::vector<double> fields{};
  ray_tracing::screen::diffuse::Work work{};
};

using Results = std::map<size_t, Record>;
using Groups = std::map<std::pair<size_t, Stream>, Ids>;

/// Construct canonical per-owner chunks, then optionally reverse issue order.
std::vector<Message> make_pulls(const Config& c, size_t tile, size_t generation,
                                Groups groups);
/// Answer only committed keys. Consume subscriptions after all checks pass.
void serve_results(Results& store, Kind stage, bool rendering, int pe, int node,
                   Message& msg);
size_t validate_reply(const Message& expected, const Message& msg);
/// Serialize one completed member into the same 5 or 21 fields as the tile
/// service.
std::vector<double> result_fields(
    const ray_tracing::EventSample& sample,
    const ray_tracing::screen::diffuse::Reply<
        ray_tracing::screen::diffuse::Terminal>& terminal,
    bool tangent);
}  // namespace screen_tiles
