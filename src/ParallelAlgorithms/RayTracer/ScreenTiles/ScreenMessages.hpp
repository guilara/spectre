// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <charm++.h>
#include <cstring>
#include <functional>
#include <memory>
#include <pup_stl.h>
#include <stdexcept>
#include <string>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/WriterProtocol.hpp"

namespace screen_tiles::writer {
/// Bind once before construction in a single-node, non-checkpointing phase.
/// The supplier resolves the local observer anew for each calling entry.
namespace detail {
using Acquire = std::function<std::shared_ptr<void>()>;
void install(Acquire acquire);
}  // namespace detail
/// Count before allocation. Only the startup message carries proof bytes.
template <class P, class Sequence>
void bounded(P& p, Sequence& sequence, Id limit) {
  Id n = sequence.size();
  p | n;
  if (n > limit) {
    CkAbort("Oversize ScreenWriter message");
  }
  if (p.isUnpacking()) {
    sequence.resize(n);
  }
  if (n != 0) {
    p(sequence.data(), n);
  }
}
struct Start {
  Id lane{}, capacity{};
  std::string root;
  image::Plan plan;
  template <class P>
  void pup(P& p) {
    p | lane;
    p | capacity;
    bounded(p, root, 4096);
    auto& a = plan.image;
    for (auto* field :
         {&a.run, &a.camera, &a.sequence, &a.exposure, &a.pass, &a.config,
          &a.observer, &a.projection, &a.model, &a.selection, &a.length_unit,
          &a.clock_origin, &a.legacy}) {
      bounded(p, *field, 255);
    }
    p | a.frame;
    p | a.width;
    p | a.height;
    p | a.epoch;
    bool proper = a.proper_time.has_value();
    p | proper;
    if (p.isUnpacking()) {
      a.proper_time.reset();
    }
    if (proper) {
      double t = a.proper_time.value_or(0.);
      p | t;
      a.proper_time = t;
    }
    Id k = a.channels.size();
    p | k;
    if (k == 0 || k > 11) {
      CkAbort("Invalid channel count");
    }
    if (p.isUnpacking()) {
      a.channels.resize(k);
    }
    for (auto& c : a.channels) {
      for (auto* s : {&c.name, &c.unit, &c.space, &c.role}) {
        bounded(p, *s, 255);
      }
    }
    p | a.visible_keys;
    p | a.exterior_keys;
    bounded(p, a.choices,
            (image::max_visible_keys + image::max_exterior_keys) / 8);
    p | plan.generation;
    p | plan.attempt;
    p | plan.side;
    p | plan.nodes;
    bounded(p, plan.owners, 65536);
  }
};
struct Payload {
  Request request;
  image::Tile data;
  template <class P>
  void pup(P& p) {
    request.pup(p);
    bounded(p, data.omega, 1024);
    bounded(p, data.unknown, 1024);
    bounded(p, data.causes, 1024);
    bounded(p, data.means, 11 * 1024);
    bounded(p, data.assessment, 4096);
  }
};
struct Proof {
  Ticket ticket;
  image::Receipt receipt;
  template <class P>
  void pup(P& p) {
    ticket.pup(p);
    p | receipt.node;
    p | receipt.tiles;
    p | receipt.pixels;
    p | receipt.checksum;
  }
};
enum class Event : Id {
  Ready,
  Grant,
  Ack,
  Sealed,
  Published,
  Failed,
  Pressure
};
/// Local multicore notifications contain value fields only.
struct Reply {
  Event event{};
  Request request{};
  image::Receipt receipt{};
  Id depth{}, concurrency{}, peak{}, waits{}, count{};
  double writing{}, closing{}, publication{}, waited{};
  void pup(PUP::er& p) {
    p | event;
    request.pup(p);
    p | receipt.node;
    p | receipt.tiles;
    p | receipt.pixels;
    p | receipt.checksum;
    p | depth;
    p | concurrency;
    p | peak;
    p | waits;
    p | count;
    p | writing;
    p | closing;
    p | publication;
    p | waited;
  }
  void send(const CkCallback& callback) const {
    callback.send(sizeof(Reply), this);
  }
  static Reply take(CkDataMsg* msg) {
    if (msg->getLength() != sizeof(Reply)) {
      CkAbort("Invalid ScreenWriter reply");
    }
    Reply result{};
    std::memcpy(&result, msg->getData(), sizeof(result));
    delete msg;
    return result;
  }
};
static_assert(std::is_trivially_copyable_v<Reply>);
}  // namespace screen_tiles::writer
