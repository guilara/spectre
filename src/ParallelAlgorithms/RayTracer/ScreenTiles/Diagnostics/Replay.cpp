// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/Replay.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenResults.hpp"

namespace screen_tiles {
struct Replay {
  std::ifstream input;
  std::ofstream output;
  explicit Replay(size_t tile) {
    input.exceptions(std::ios::badbit | std::ios::failbit);
    output.exceptions(std::ios::badbit | std::ios::failbit);
    input.open("events_" + std::to_string(tile), std::ios::binary);
    output.open("restored_" + std::to_string(tile), std::ios::binary);
  }
};
void restore_member(const ReplayRow& row, size_t id, Record& record) {
  if (id >= 294912 || row[0] != double(id) || row[65] != 1. || row[71] != 0. ||
      !(row[69] >= 1. && row[69] <= 90000.) || row[69] != std::floor(row[69]) ||
      (row[84] != 0. && row[84] != 3.) ||
      (row[81] != 0. && row[81] != 1. && row[81] != 3.) ||
      (row[81] == 0.) != (row[84] == 0.))
    throw std::invalid_argument("Invalid replay event");
  std::vector<double> fields{row[84], row[81]};
  auto append = [&](size_t first, size_t n, bool missing) {
    for (size_t i = first; i < first + n; ++i) {
      if (!missing && !std::isfinite(row[i]))
        throw std::invalid_argument("Missing replay field");
      fields.push_back(missing ? 0. : row[i]);
    }
  };
  append(60, 3, row[84] != 0.);
  if (id < 32768) {
    if (row[16] != 0. && row[16] != 3.)
      throw std::invalid_argument("Invalid replay columns");
    append(3, 9, false);
    append(17, 6, row[16] != 0.);
    fields.push_back(row[16]);
  }
  record.begin();
  record.commit(std::move(fields), {static_cast<uint64_t>(row[69]), 1, 0});
}
void replay_member(std::shared_ptr<Replay>& stream, size_t tile, size_t id,
                   Record& record, const FramePlan* plan) {
  std::array<double, 21> data{};
  if (plan) {
    PhysicalFrame old{};
    old.event = plan->observer;
    old.spin = plan->spin;
    data = initial_data(*plan->snapshot.frame, id);
    using Bits = std::array<uint64_t, 21>;
    if (std::bit_cast<Bits>(data) != std::bit_cast<Bits>(initial_data(old, id)))
      throw std::invalid_argument("Replay launch mismatch");
  }
  if (!stream)
    stream = std::make_shared<Replay>(tile);
  ReplayRow row{};
  stream->input.read(reinterpret_cast<char*>(row.data()), sizeof(row));
  if (plan) {
    auto same = [&](size_t i, double value) {
      if (std::bit_cast<uint64_t>(row[i]) != std::bit_cast<uint64_t>(value))
        throw std::invalid_argument("Replay launch field mismatch for event " +
                                    std::to_string(id) + " field " +
                                    std::to_string(i));
    };
    for (size_t i = 0; i < 11; ++i)
      same(1 + i, data[i]);
    same(85, data[11]);
    for (size_t i = 0; i < 3; ++i) {
      same(39 + i, plan->snapshot.frame->event.position[i]);
      same(42 + i, data[12 + i]);
    }
  }
  restore_member(row, id, record);
  stream->output.write(reinterpret_cast<const char*>(row.data()), sizeof(row));
}
}  // namespace screen_tiles
