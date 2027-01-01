// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include <algorithm>
#include <atomic>
#include <limits>
#include <stdexcept>
#include <tuple>
#include "SyntheticSky.hpp"
#include "TileKernel.hpp"
#include "TiledMesh.hpp"

namespace stellar::tiles {
enum class Method { HybridBeam, EllipticalBeam, Triangulated };
struct Limits {
  size_t local = 65536, vertices = 500000, cells = 800000, traffic = 320000,
         hits = 100000;
  size_t scratch = 2 * pair_scratch_bytes;
};
inline void ensure(bool ok) {
  if (!ok)
    throw std::runtime_error("Invalid stellar work generation or capacity");
}
inline size_t checked(size_t a, size_t b) {
  ensure(!a || b <= SIZE_MAX / a);
  return a * b;
}
inline size_t sum(size_t a, size_t b) {
  ensure(a <= SIZE_MAX - b);
  return a + b;
}
inline size_t workspace(Limits l) {
  // Conservative live vector capacity including reallocation and sort scratch.
  size_t geometry = checked(l.local, 1024);
  size_t retained = sum(checked(l.cells, 640), checked(l.vertices, 256));
  size_t runs =
      sum(checked(l.traffic, 6 * sizeof(Packet)),
          sum(checked(l.hits, 16), checked(pair_limit, sizeof(Deposit))));
  return sum(retained, std::max(geometry, runs));
}
struct Report {
  Statistics queries{};
  size_t light_cross{}, received{}, retained{};
  size_t cells{}, remote{}, routed{}, cross{}, images{}, generated{}, peak{},
      passes{}, pending{};
  std::array<size_t, 8> rejected{};
};
struct Ticket {
  size_t epoch, phase, lane;
};
struct Gate {
  size_t epoch, phase = 0, lane = 0;
  void accept(Ticket t) {
    ensure(t.epoch == epoch && t.phase == phase && t.lane == lane);
    ++phase;
  }
};
struct Supply {
  std::function<size_t(size_t)> server;
  std::function<Site(size_t)> answer;
  std::function<Id(size_t)> key;
  std::function<Point(size_t)> position;
  std::function<Settings(size_t)> settings;
  Spatial::Handle sky;
  Rotation rotation = camera_a;
  // Provisional callbacks, private to the indicated worker.
  std::function<void(size_t, const Packet&)> record{};
  std::function<void(size_t, Result&&)> collect;
};
inline bool overlap(Box a, Box b) {
  return a.left < b.right && b.left < a.right && a.top < b.bottom &&
         b.top < a.bottom;
}
// One invocation on one SMP node. Launch each phase once per PE with a
// completion barrier before the next phase. No task waits on another PE.
class Work {
  struct Part {
    Mesh mesh;
    std::vector<size_t> ranks;
    std::vector<Site> answers;
    std::vector<Triangle> prepared;
    std::vector<Packet> inbox;
  };
  struct Envelope {
    size_t epoch, sender, ordinal, destination;
    Packet value;
  };
  struct Slot {
    Gate gate{};
    Report report{};
    std::vector<Key> order;
    std::vector<std::pair<size_t, Key>> incidence;
    std::vector<Envelope> sent;
  };
  Layout layout_;
  Box crop_;
  std::vector<Box> boxes_;
  std::vector<Part> parts_;
  std::vector<Slot> slots_;
  Limits limits_;
  Method method_;
  bool reverse_;
  std::atomic<bool> canceled_{false};
  size_t worker(size_t i) const {
    return (i + size_t(reverse_)) % slots_.size();
  }
  Settings configuration(size_t i, const Supply& supply) const {
    auto s = supply.settings(i);
    const Box box = boxes_[i];
    ensure(s.tile.left == box.left && s.tile.right == box.right &&
           s.tile.top == box.top && s.tile.bottom == box.bottom &&
           s.radius >= 0 && s.radius <= 64 && s.edge_radians > 0 &&
           s.edge_radians <= 1 &&
           bool(s.hybrid) == (method_ != Method::Triangulated));
    return s;
  }
  void build(size_t pe) {
    auto& slot = slots_[pe];
    auto& stats = slot.report;
    size_t total = 0;
    for (size_t i = 0; i < parts_.size(); ++i)
      if (worker(i) == pe) {
        auto& p = parts_[i];
        p.mesh = certify(layout_, ownership(layout_.domain, crop_, boxes_[i]),
                         1, limits_.local);
        stats.generated += p.mesh.generated;
        stats.retained += sizeof(Key) * p.mesh.cells.capacity();
        stats.peak = std::max(stats.peak, p.mesh.peak);
        auto& keys = p.mesh.cells;
        stats.cells = sum(stats.cells, keys.size());
        ensure(stats.cells <= limits_.cells);
        slot.order.insert(slot.order.end(), keys.begin(), keys.end());
        for (auto k : keys)
          p.ranks.insert(p.ranks.end(), k.begin(), k.end());
        std::sort(p.ranks.begin(), p.ranks.end());
        p.ranks.erase(std::unique(p.ranks.begin(), p.ranks.end()),
                      p.ranks.end());
        total = sum(total, p.ranks.size());
        ensure(total <= limits_.vertices);
        p.answers.resize(p.ranks.size());
      }
    std::sort(slot.order.begin(), slot.order.end());
  }
  // Each requested slot has one writer. Replies stay live through receive.
  void serve(size_t pe, const Supply& supply) {
    for (size_t i = 0; i < parts_.size(); ++i) {
      auto& p = parts_[i];
      for (size_t j = 0; j < p.ranks.size(); ++j) {
        auto rank = p.ranks[j];
        size_t owner = supply.server(rank);
        ensure(owner < slots_.size());
        if (owner == pe) {
          const auto value = supply.answer(rank);
          const auto point = supply.position(rank);
          ensure(value.id == supply.key(rank) && point.rank == rank &&
                 point.x == value.x && point.y == value.y &&
                 value.x >= layout_.domain.left &&
                 value.x < layout_.domain.right &&
                 value.y >= layout_.domain.top &&
                 value.y < layout_.domain.bottom);
          p.answers[j] = value;
          slots_[pe].report.remote += worker(i) != pe;
        }
      }
    }
  }
  void prepare(size_t pe, const Supply& supply) {
    auto& table = slots_[pe].incidence;
    for (size_t i = 0; i < parts_.size(); ++i)
      if (worker(i) == pe) {
        auto s = configuration(i, supply);
        auto& p = parts_[i];
        p.prepared.reserve(p.mesh.cells.size());
        for (auto k : p.mesh.cells) {
          size_t id = 0, hits = 0;
          for (auto& slot : slots_) {
            auto it = std::lower_bound(slot.order.begin(), slot.order.end(), k);
            hits += it != slot.order.end() && *it == k;
            id += size_t(it - slot.order.begin());
          }
          ensure(hits == 1);
          Cell c{id, k};
          for (auto& rank : c.sites)
            rank =
                size_t(std::lower_bound(p.ranks.begin(), p.ranks.end(), rank) -
                       p.ranks.begin());
          auto t = assess(s, c, p.answers);
          p.prepared.push_back(t);
          if (!t.reason)
            for (auto v : k)
              table.emplace_back(v, k);
        }
      }
    std::sort(table.begin(), table.end());
  }
  bool wins(Key k, size_t n) const {
    size_t v = k[n < 3 ? (n + 1) % 3 : n - 3];
    for (const auto& slot : slots_) {
      auto& a = slot.incidence;
      auto it = std::lower_bound(a.begin(), a.end(), std::make_pair(v, Key{}));
      for (; it != a.end() && it->first == v && it->second < k; ++it) {
        auto& other = it->second;
        if (n >= 3 ||
            std::binary_search(other.begin(), other.end(), k[(n + 2) % 3]))
          return false;
      }
    }
    return true;
  }
  void discover(size_t pe, const Supply& supply) {
    auto lease = supply.sky;
    ensure(bool(lease));
    auto& slot = slots_[pe];
    auto& report = slot.report;
    Scratch scratch(limits_.hits);
    Query query = [&](const Vector& v, double radius, const Sink& sink) {
      ensure(lease->visit(supply.rotation, v, radius, scratch, report.queries,
                          [&](const Source& source) {
                            sink(source);
                            return !canceled_.load();
                          }));
      return true;
    };
    Send send = [&](const Packet& packet) {
      if (packet.reason) {
        for (size_t j = 0; j < 8; ++j)
          report.rejected[j] += bool(packet.reason & (1u << j));
      } else {
        ++report.images;
        if (supply.record)
          supply.record(pe, packet);
      }
      for (size_t dest = 0; dest < boxes_.size(); ++dest)
        if (overlap(packet.bounds, boxes_[dest])) {
          ensure(slot.sent.size() < limits_.traffic);
          slot.sent.push_back(
              {slot.gate.epoch, pe, report.routed, dest, packet});
          report.light_cross += !packet.reason && worker(dest) != pe;
          ++report.routed;
          report.cross += worker(dest) != pe;
        }
    };
    for (size_t i = 0; i < parts_.size(); ++i)
      if (worker(i) == pe) {
        const auto s = configuration(i, supply);
        const auto& p = parts_[i];
        for (size_t j = 0; j < p.prepared.size(); ++j) {
          const auto& t = p.prepared[j];
          search(
              s, t, p.answers,
              [&](size_t n) { return wins(p.mesh.cells[j], n); }, query, send);
        }
      }
    if (reverse_)
      std::reverse(slot.sent.begin(), slot.sent.end());
  }
  void deliver(size_t pe) {
    auto& received = slots_[pe].report.received;
    for (size_t sender = 0; sender < slots_.size(); ++sender) {
      const auto& slot = slots_[sender];
      ensure(slot.sent.size() == slot.report.routed);
      for (size_t i = 0; i < slot.sent.size(); ++i) {
        const auto& e = slot.sent[i];
        const auto ordinal = reverse_ ? slot.sent.size() - 1 - i : i;
        ensure(e.sender == sender && e.epoch == slots_[pe].gate.epoch &&
               e.ordinal == ordinal && e.destination < parts_.size());
        if (worker(e.destination) == pe) {
          ensure(++received <= limits_.traffic);
          parts_[e.destination].inbox.push_back(e.value);
        }
      }
    }
  }
  void receive(size_t pe, const Supply& supply) {
    auto& stats = slots_[pe].report;
    bool empty = true;
    for (auto& slot : slots_)
      empty &= slot.order.empty();
    for (size_t i = 0; i < parts_.size(); ++i)
      if (worker(i) == pe) {
        auto s = configuration(i, supply);
        Result result;
        if (method_ == Method::EllipticalBeam) {
          auto lease = supply.sky;
          ensure(lease && s.hybrid);
          auto beam = *s.hybrid;
          s.hybrid.reset();
          auto frame =
              render_elliptical(*lease, s, beam, limits_.hits, supply.rotation);
          stats.queries.queries += frame.statistics.queries;
          result = std::move(frame.light);
        } else {
          result = reduce(s, crop_, parts_[i].inbox, empty);
        }
        stats.passes += result.pair_passes;
        stats.pending += result.pending_pairs;
        supply.collect(i, std::move(result));
      }
  }

 public:
  Work(size_t epoch, Layout layout, Box crop, std::vector<Box> boxes,
       size_t lanes, Method method, bool reverse = false, Limits limits = {},
       size_t budget = SIZE_MAX)
      : layout_(std::move(layout)),
        crop_(crop),
        boxes_(std::move(boxes)),
        limits_(limits),
        method_(method),
        reverse_(reverse) {
    ensure(!boxes_.empty() && layout_.domain.left >= -4000000 &&
           layout_.domain.top >= -4000000 && layout_.domain.bottom <= 4000000 &&
           layout_.domain.right <= 4000000);
    ensure(epoch && lanes && lanes <= 70 && boxes_.size() <= 10000 &&
           limits.scratch >= 2 * pair_scratch_bytes &&
           budget >= checked(lanes, workspace(limits)));
    size_t area = 0;
    for (size_t i = 0; i < boxes_.size(); ++i) {
      auto b = boxes_[i];
      ownership(layout_.domain, crop, b);
      ensure(b.right - b.left <= 32 && b.bottom - b.top <= 32);
      area = sum(area, size_t(b.right - b.left) * size_t(b.bottom - b.top));
      for (size_t j = 0; j < i; ++j)
        ensure(!overlap(b, boxes_[j]));
    }
    ensure(area ==
           size_t(crop.right - crop.left) * size_t(crop.bottom - crop.top));
    parts_.resize(boxes_.size());
    slots_.resize(lanes);
    for (size_t i = 0; i < lanes; ++i)
      slots_[i].gate = {epoch, 0, i};
  }
  void invalidate() { canceled_ = true; }
  void run(Ticket t, const Supply& supply) {
    try {
      ensure(!canceled_);
      slots_.at(t.lane).gate.accept(t);
      if (t.phase < 5 && method_ == Method::EllipticalBeam)
        return;
      switch (t.phase) {
        case 0:
          build(t.lane);
          break;
        case 1:
          serve(t.lane, supply);
          break;
        case 2:
          prepare(t.lane, supply);
          break;
        case 3:
          discover(t.lane, supply);
          break;
        case 4:
          deliver(t.lane);
          break;
        case 5:
          receive(t.lane, supply);
          break;
        default:
          ensure(false);
      }
    } catch (...) {
      invalidate();
      throw;
    }
  }
  // Call only after the last barrier. Until then all sink data is provisional.
  void finish() const {
    ensure(!canceled_);
    size_t sent = 0, received = 0;
    for (const auto& slot : slots_) {
      ensure(slot.gate.phase == 6);
      sent = sum(sent, slot.report.routed);
      received = sum(received, slot.report.received);
    }
    ensure(sent == received);
  }
  const Report& report(size_t pe) const { return slots_.at(pe).report; }
  const auto& cells(size_t i) const { return parts_.at(i).mesh.cells; }
};
}  // namespace stellar::tiles
