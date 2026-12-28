// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <memory>

namespace screen_tiles {
struct Record;
struct Replay;
struct FramePlan;
/// Native doubles in physical owner order. Each row contains the encoded
/// key, two launch coordinates and the 88 diagnostic event fields.
using ReplayRow = std::array<double, 91>;
void restore_member(const ReplayRow& row, size_t id, Record& record);
void replay_member(std::shared_ptr<Replay>& stream, size_t tile, size_t id,
                   Record& record, const FramePlan* plan = nullptr);
}  // namespace screen_tiles
