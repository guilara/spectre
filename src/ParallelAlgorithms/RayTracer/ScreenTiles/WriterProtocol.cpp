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
Ledger::Ledger(const image::Plan& p, Id lane, Id node, Id bytes)
    : ticket_{lane, p.generation, p.attempt}, node_(node) {
  image::validate(p);
  require(lane < 2 && node < p.nodes && bytes > 0 && bytes <= 131072);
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
    ++expected_;
    pixels_ += r.width * r.height;
  }
}
void Ledger::grant(const Request& r) {
  current_ = r;
  bytes_ = sizes_[r.tile];
  peak_ = std::max(peak_, bytes_);
}
bool Ledger::reserve(const Request& r) {
  require((phase_ == Phase::Open || phase_ == Phase::Writing) &&
          r.ticket == ticket_ && r.node == node_ && r.producer < 2 &&
          r.tile < sizes_.size() && sizes_[r.tile] != 0 && !pending_);
  if (current_) {
    require(current_->tile != r.tile && current_->producer != r.producer);
    pending_ = r;
    ++waits_;
    return false;
  }
  grant(r);
  return true;
}
void Ledger::start(const Request& r) {
  require(phase_ == Phase::Open && current_ == r);
  phase_ = Phase::Writing;
}
std::optional<Request> Ledger::complete(bool success) {
  require(phase_ == Phase::Writing || phase_ == Phase::Draining);
  bytes_ = 0;
  if (!success || phase_ == Phase::Draining) {
    phase_ = Phase::Failed;
    current_.reset();
    pending_.reset();
    return {};
  }
  sizes_[current_->tile] = 0;
  ++count_;
  current_.reset();
  phase_ = Phase::Open;
  if (pending_) {
    grant(*pending_);
    pending_.reset();
  }
  return current_;
}
void Ledger::seal(Ticket t) {
  require(t == ticket_ && phase_ == Phase::Open && count_ == expected_ &&
          !current_ && !pending_);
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
  pending_.reset();
  if (phase_ == Phase::Writing) {
    phase_ = Phase::Draining;
    return;
  }
  current_.reset();
  bytes_ = 0;
  phase_ = Phase::Failed;
}
Directory::Directory(const image::Plan& p, Id lane)
    : ticket_{lane, p.generation, p.attempt} {
  image::validate(p);
  require(lane < 2);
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
