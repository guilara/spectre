// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstdint>
#include <optional>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"

namespace screen_tiles::writer {
using image::Id;
struct Ticket {
  Id lane{}, generation{}, attempt{};
  bool operator==(const Ticket&) const = default;
  template <class P>
  void pup(P& p) {
    p | lane;
    p | generation;
    p | attempt;
  }
};
struct Request {
  Ticket ticket;
  Id node{}, producer{}, tile{};
  bool operator==(const Request&) const = default;
  template <class P>
  void pup(P& p) {
    ticket.pup(p);
    p | node;
    p | producer;
    p | tile;
  }
};
enum class Phase {
  Open,
  Writing,
  Sealing,
  Sealed,
  Publishing,
  Done,
  Draining,
  Failed
};
/// Bounded admission state. No payloads, handles, locking or messaging.
class Ledger {
 public:
  Ledger(const image::Plan& plan, Id lane, Id node, Id bytes);
  bool reserve(const Request& request);
  void start(const Request& request);
  std::optional<Request> complete(bool success);
  void seal(Ticket ticket);
  void sealed(const image::Receipt& receipt);
  void commit(Ticket ticket, const image::Receipt& receipt);
  void published(bool success);
  void cancel(Ticket ticket);
  Phase phase() const { return phase_; }
  Id bytes() const { return bytes_; }
  Id peak() const { return peak_; }
  Id waits() const { return waits_; }
  Id count() const { return count_; }

 private:
  void grant(const Request& request);
  Ticket ticket_;
  Id node_, expected_ = 0, pixels_ = 0, bytes_ = 0, peak_ = 0, waits_ = 0,
            count_ = 0;
  std::vector<Id> sizes_;
  std::optional<Request> current_, pending_;
  image::Receipt receipt_{};
  Phase phase_ = Phase::Open;
};
/// Require an explicit row from every owner, including empty ones.
/// The codec rechecks the checksum against the reopened pack.
class Directory {
 public:
  explicit Directory(const image::Plan& plan, Id lane);
  void accept(Ticket ticket, const image::Receipt& receipt);
  std::vector<image::Receipt> finish();

 private:
  Ticket ticket_;
  std::vector<image::Receipt> rows_;
  std::vector<bool> seen_;
  bool finished_ = false;
};
}  // namespace screen_tiles::writer
