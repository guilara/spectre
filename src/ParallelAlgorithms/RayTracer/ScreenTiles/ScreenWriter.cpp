// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace screen_tiles::image {
using detail::check;
void begin(const std::filesystem::path& root, const Plan& plan) {
  validate(plan);
  check(std::filesystem::create_directories(detail::directory(root, plan)));
}
struct PackWriter::State {
  std::filesystem::path root;
  Plan plan;
  Id node;
  detail::Index entries;
  std::vector<bool> seen;
  detail::File file;
  bool active = true;
  State(const std::filesystem::path& path, Plan p, Id producer)
      : root(path),
        plan(std::move(p)),
        node(producer),
        entries(detail::index(plan, node)),
        seen(entries.rows.size()),
        file(detail::pack(root, plan, node), true) {}
};
PackWriter::PackWriter(const std::filesystem::path& root, Plan plan, Id node) {
  validate(plan);
  check(std::find(plan.owners.begin(), plan.owners.end(), node) !=
        plan.owners.end());
  state_ = std::make_unique<State>(root, std::move(plan), node);
}
PackWriter::~PackWriter() = default;
void PackWriter::submit(Id generation, Id attempt, Id tile, const Tile& data) {
  auto& s = *state_;
  check(std::exchange(s.active, false) && generation == s.plan.generation &&
        attempt == s.plan.attempt);
  auto& rows = s.entries.rows;
  const auto it =
      std::lower_bound(rows.begin(), rows.end(), tile,
                       [](const auto& row, Id id) { return row[0] < id; });
  check(it != rows.end() && it->front() == tile);
  const auto i = static_cast<size_t>(it - rows.begin());
  check(!s.seen[i]);
  validate(s.plan.image, data, (*it)[6]);
  it->back() = detail::checksum(data);
  detail::columns(s.file, s.plan, *it, s.entries.pixels, data, nullptr);
  s.seen[i] = true;
  s.active = true;
}
Receipt PackWriter::finish(Plan* sealed_plan) {
  auto& s = *state_;
  check(std::exchange(s.active, false) &&
        std::find(s.seen.begin(), s.seen.end(), false) == s.seen.end());
  const auto result = detail::seal(s.file, s.plan, s.node, s.entries);
  s.file.handle.close();
  check(detail::scan(s.root, s.plan, s.node) == result);
  if (sealed_plan != nullptr) {
    *sealed_plan = std::move(s.plan);
  }
  return result;
}
void publish(const std::filesystem::path& root, Plan plan,
             const std::vector<Receipt>& receipts) {
  validate(plan);
  std::vector<Receipt> table;
  for (Id i = 0; i < plan.nodes; ++i) {
    table.push_back({i, 0, 0, 0});
  }
  for (const auto& r : receipts) {
    check(r.node < plan.nodes && r.tiles != 0 && table[r.node].tiles == 0);
    table[r.node] = r;
  }
  const auto pending = detail::directory(root, plan) / "pending.h5";
  // Report a known collision once, before HDF5 dumps its error stack.
  // File still uses H5F_ACC_EXCL to reject a concurrent creator.
  if (std::filesystem::exists(std::filesystem::symlink_status(pending)))
    throw std::runtime_error("Pending manifest already exists at " +
                             pending.string());
  detail::File file(pending, true);
  detail::manifest(file, plan, table);
  file.handle.close();
  Plan reopened{};
  detail::verify(root, pending, reopened);
  check(detail::identity(plan) == detail::identity(reopened));
  std::filesystem::create_hard_link(pending, root / "frame.h5");
}
}  // namespace screen_tiles::image
