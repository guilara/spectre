// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/WriterProtocol.hpp"
#include <algorithm>
#include <stdexcept>

namespace screen_tiles::writer {
namespace {
void require(bool ok) {
  if (!ok) {
    throw std::invalid_argument("Invalid ScreenWriter transition");
  }
}
}  // namespace
void Limits::validate() const {
  require(lanes >= 1 && lanes <= 8 && producers >= 1 && producers <= 64 &&
          slots >= 1 && slots <= producers && pending <= producers &&
          bytes > 0 && bytes <= 138 * 1024 * slots);
}
Ledger::Ledger(const image::Plan& p, Id lane, Id node, Id bytes, Limits limits)
    : ticket_{lane, p.generation, p.attempt}, node_(node), limits_(limits) {
  limits.validate();
  image::validate(p);
  require(lane < limits.lanes && node < p.nodes && bytes > 0 &&
          bytes <= limits.bytes);
  const Id stride =
      18 + 8 * p.image.channels.size() + (p.image.legacy.empty() ? 0 : 32);
  sizes_.resize(p.owners.size());
  for (Id i = 0; i < p.owners.size(); ++i) {
    if (p.owners[i] != node) {
      continue;
    }
    auto r = image::rectangle(p, i);
    sizes_[i] = r.width * r.height * stride;
    require(sizes_[i] <= bytes);
    limits_.slots = std::min(limits_.slots, bytes / sizes_[i]);
    ++expected_;
    pixels_ += r.width * r.height;
  }
}
void Ledger::grant(const Request& r) {
  active_.push_back({r});
  bytes_ += sizes_[r.tile];
  peak_ = std::max(peak_, bytes_);
  concurrency_ = std::max<Id>(concurrency_, active_.size());
}
bool Ledger::reserve(const Request& r) {
  require((phase_ == Phase::Open || phase_ == Phase::Writing) &&
          r.ticket == ticket_ && r.node == node_ &&
          r.producer < limits_.producers && r.tile < sizes_.size() &&
          sizes_[r.tile] != 0);
  const auto distinct = [&r](const Request& old) {
    require(old.tile != r.tile && old.producer != r.producer);
  };
  for (const auto& c : active_) {
    distinct(c.request);
  }
  for (const auto& q : pending_) {
    distinct(q);
  }
  if (active_.size() == limits_.slots) {
    if (pending_.size() == limits_.pending) {
      throw Busy{};
    }
    pending_.push_back(r);
    depth_ = std::max<Id>(depth_, pending_.size());
    ++waits_;
    return false;
  }
  grant(r);
  return true;
}
void Ledger::start(const Request& r) {
  require(phase_ == Phase::Open || phase_ == Phase::Writing);
  for (auto& c : active_) {
    if (c.request == r) {
      require(!c.writing);
      c.writing = true;
      phase_ = Phase::Writing;
      return;
    }
  }
  require(false);
}
std::optional<Request> Ledger::complete(const Request& r, bool success) {
  auto it = std::find_if(active_.begin(), active_.end(), [&](const Credit& c) {
    return c.writing && c.request == r;
  });
  require(it != active_.end());
  bytes_ -= sizes_[r.tile];
  active_.erase(it);
  if (!success || phase_ == Phase::Draining) {
    phase_ = Phase::Writing;
    cancel(ticket_);
    return {};
  }
  sizes_[r.tile] = 0;
  ++count_;
  if (std::none_of(active_.begin(), active_.end(),
                   [](const Credit& c) { return c.writing; })) {
    phase_ = Phase::Open;
  }
  if (pending_.empty()) {
    return {};
  }
  const Request next = pending_.front();
  pending_.pop_front();
  grant(next);
  return next;
}
void Ledger::seal(Ticket t) {
  require(t == ticket_ && phase_ == Phase::Open && count_ == expected_ &&
          active_.empty() && pending_.empty());
  phase_ = Phase::Sealing;
}
void Ledger::sealed(const image::Receipt& r) {
  require(phase_ == Phase::Sealing && r.node == node_ && r.tiles == expected_ &&
          r.pixels == pixels_ && (expected_ != 0 || r.checksum == 0));
  receipt_ = r;
  phase_ = Phase::Sealed;
}
void Ledger::commit(Ticket t, const image::Receipt& r) {
  require(phase_ == Phase::Sealed && t == ticket_ && r == receipt_);
  phase_ = Phase::Publishing;
}
void Ledger::published(bool success) {
  require(phase_ == Phase::Publishing);
  phase_ = success ? Phase::Done : Phase::Failed;
}
void Ledger::cancel(Ticket t) {
  require(t == ticket_ && phase_ != Phase::Done &&
          phase_ != Phase::Publishing && phase_ != Phase::Failed &&
          phase_ != Phase::Draining);
  pending_.clear();
  std::erase_if(active_, [this](const Credit& c) {
    if (c.writing) {
      return false;
    }
    bytes_ -= sizes_[c.request.tile];
    return true;
  });
  phase_ = active_.empty() ? Phase::Failed : Phase::Draining;
}
Directory::Directory(const image::Plan& p, Id lane)
    : ticket_{lane, p.generation, p.attempt} {
  image::validate(p);
  rows_.resize(p.nodes);
  seen_.resize(p.nodes);
  for (Id i = 0; i < p.nodes; ++i) {
    rows_[i].node = i;
  }
  for (Id i = 0; i < p.owners.size(); ++i) {
    auto& row = rows_[p.owners[i]];
    auto r = image::rectangle(p, i);
    ++row.tiles;
    row.pixels += r.width * r.height;
  }
}
void Directory::accept(Ticket ticket, const image::Receipt& r) {
  require(!finished_ && ticket == ticket_ && r.node < rows_.size() &&
          !seen_[r.node]);
  auto& row = rows_[r.node];
  require(row.tiles == r.tiles && row.pixels == r.pixels &&
          (r.tiles != 0 || r.checksum == 0));
  row.checksum = r.checksum;
  seen_[r.node] = true;
}
std::vector<image::Receipt> Directory::finish() {
  require(!finished_ &&
          std::find(seen_.begin(), seen_.end(), false) == seen_.end());
  finished_ = true;
  std::vector<image::Receipt> result;
  for (auto r : rows_) {
    if (r.tiles != 0) {
      result.push_back(r);
    }
  }
  return result;
}
}  // namespace screen_tiles::writer
