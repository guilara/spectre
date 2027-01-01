// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>
#include <filesystem>
#include <span>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Deadline.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace screen_tiles::checkpoint {
/// A committed Centers parent and an optional sparse Rays child.
class Centers {
 public:
  Centers(const std::filesystem::path& directory, bool restart,
          const Config& config, size_t workers, const Ids& reserved,
          const std::string& executable_hash, const std::string& input_hash,
          bool rays = false, const std::string& runtime = {});
  // On a timed Centers restart the parent is read but the child is new.
  void prepare_child();
  bool restoring_rays() const { return restore_child_; }
  void check_choices(const std::vector<uint8_t>& choices) const;
  bool restarting() const { return restart_; }
  void save(const TileState& state, size_t tile, size_t pe) const;
  void restore(TileState& state, size_t tile, size_t pe) const;
  void publish(const Controller& controller);
  bool rays() const { return !proofs_.empty(); }
  void bind_selection(size_t tile, const Round& round,
                      std::span<const Score> scores, const OwnerMask& mask);
  void save_rays(const TileState& state, size_t tile, size_t pe);
  void restore_rays(TileState& state, size_t tile, size_t pe);
  void finish_rays(const Controller& controller) const;

 private:
  std::filesystem::path shard(size_t tile) const;
  std::string header(size_t tile) const;
  std::string inspect(size_t tile, LiveFrame* target) const;
  std::string manifest(std::vector<std::string>* hashes) const;
  // Each tile binds its own slot before the last Select reduction.
  struct Proof {
    std::string selection{}, mask_hash{}, checksum{};
    size_t count{};
    bool bound{}, restored{};
  };
  Proof read_rays(size_t tile, LiveFrame* target,
                  std::vector<uint8_t>* choices = nullptr) const;
  std::string ray_header(size_t tile) const;
  void verify_rays();
  std::vector<Proof> proofs_{};
  std::string parent_{}, choices_{};
  std::filesystem::path root_;
  bool restart_, restore_child_;
  Config config_;
  Ids owners_;
  std::string identity_;
  std::vector<std::string> digests_{};
};

/// Read-only preflight during native --check-options.
void inspect_recovery(const Config& config);
/// Only the single-process multicore executable installs a session.
void initialize(const Config& c, size_t workers, const Ids& reserved);
Centers* current();
/// Controller only. True latches a verified stop before the next dispatch.
bool stop_at(Deadline::Gate gate, const Controller& controller);
/// Called only after the transport watchdog observes quiescence.
void drained(bool stopped);
bool timed_stop_requested();
void image_published(const std::filesystem::path& path);
}  // namespace screen_tiles::checkpoint
