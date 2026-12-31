// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles::checkpoint {
/// Immutable after Start. Each tile writes or reads only its own file.
class Centers {
 public:
  Centers(const std::filesystem::path& directory, bool restart,
          const Config& config, size_t workers, const Ids& reserved,
          const std::string& executable_hash, const std::string& input_hash);
  bool restarting() const { return restart_; }
  void save(const TileState& state, size_t tile, size_t pe) const;
  void restore(TileState& state, size_t tile, size_t pe) const;
  void publish(const Controller& controller) const;

 private:
  std::filesystem::path shard(size_t tile) const;
  std::string header(size_t tile) const;
  std::string inspect(size_t tile, LiveFrame* target) const;
  std::string manifest(std::vector<std::string>* hashes) const;
  std::filesystem::path root_;
  bool restart_;
  Config config_;
  Ids owners_;
  std::string identity_;
  std::vector<std::string> digests_{};
};

/// Only the single-process multicore executable installs a session.
void initialize(const Config& c, size_t workers, const Ids& reserved);
const Centers* current();
}  // namespace screen_tiles::checkpoint
