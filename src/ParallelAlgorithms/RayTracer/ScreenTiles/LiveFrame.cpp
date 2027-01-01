// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>

#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"

namespace screen_tiles {
namespace {
namespace d = ray_tracing::screen::diffuse;
constexpr size_t cells = 32768;
constexpr uint64_t basis = 14695981039346656037ULL;
uint64_t update(uint64_t hash, uint64_t word) {
  return (hash ^ word) * 1099511628211ULL;
}
void require(bool ok) {
  if (!ok)
    throw std::invalid_argument("Invalid analytic frame transaction");
}
}  // namespace
Ids cost_placement(const Ids& costs, const Ids& eligible) {
  require(!eligible.empty());
  Ids order(costs.size()), owners(costs.size()), loads(eligible.size());
  std::iota(order.begin(), order.end(), size_t{0});
  std::stable_sort(order.begin(), order.end(),
                   [&](size_t a, size_t b) { return costs[a] > costs[b]; });
  for (auto id : order) {
    auto it = std::min_element(loads.begin(), loads.end());
    require(costs[id] > 0 &&
            costs[id] <= std::numeric_limits<size_t>::max() - *it);
    *it += costs[id];
    owners[id] = eligible[static_cast<size_t>(it - loads.begin())];
  }
  return owners;
}
FramePlan FramePlan::parse(const Config& c, const std::string& text) {
  uint64_t hash = basis;
  for (unsigned char b : text)
    hash = update(hash, b);
  require(hash >> 1 == c.frame);
  FramePlan result{};
  result.snapshot.quiet = c.snapshot.quiet;
  result.budget = c.direct;
  auto& o = result.observer;
  std::istringstream in(text);
  in >> result.spin >> o.epoch;
  for (auto& x : o.position)
    in >> x;
  for (auto leg : {&o.four_velocity, &o.forward, &o.up, &o.right})
    for (auto& x : *leg)
      in >> x;
  size_t generation{};
  in >> generation >> result.pilot >> std::ws;
  const bool prefix = in.peek() == 'P';
  if (prefix) {
    std::string version;
    in >> version;
    require(version == "Prefix1" && c.mode == 5 && !result.pilot &&
            c.direct.kind != DirectBudget::Kind::Legacy);
    result.count = c.direct.limit(8 * cells);
    result.distributed = true;
  } else {
    in >> result.count >> std::ws;
    c.direct.check_request(8 * cells, result.count);
    if (in.peek() == 'R') {
      std::string version;
      in >> version;
      result.distributed = true;
      if (version == "Radix1") {
        auto& veto = result.expected.emplace();
        in >> veto[0] >> veto[1];
      } else {
        require(version == "Radix1Free" && c.mode == 5);
      }
    } else {
      in >> result.order >> result.prefix >> result.mask >> result.scores;
    }
  }
  require(in && generation == c.generation &&
          (result.spin == 0. || result.spin == .999) && result.pilot <= 1 &&
          (prefix || result.count == (result.pilot        ? 8UL
                                      : result.spin == 0. ? 10929UL
                                                          : 6929UL)));
  if (c.mode >= 5) {
    result.side = c.side;
    in >> result.batch;
    require(in &&
            (result.batch == 1 || result.batch == 4 || result.batch == 16 ||
             result.batch == 64) &&
            (!result.pilot || c.side == 64));
    if (c.shuffle == 3) {
      result.costs.resize(d::Partition(256, 128, c.side).count());
      for (auto& w : result.costs)
        require((in >> w) && w);
    }
  }
  in >> std::ws;
  require(in.eof());
  return result;
}
FramePlan FramePlan::read(const Config& c) {
  if (c.snapshot.frame && c.snapshot.operation != Operation::Replay) {
    FramePlan result{};
    result.snapshot = c.snapshot;
    result.observer = c.snapshot.frame->event;
    result.spin = c.snapshot.frame->spin;
    result.budget = c.direct;
    result.side = c.side;
    result.batch = c.snapshot.batch;
    result.distributed = true;
    result.count = c.direct.limit(c.keys());
    require(c.frame == c.snapshot.frame->decision(result.count));
    return result;
  }
  std::ifstream in("ScreenRequests.txt");
  std::string text(4096, ' ');
  in.read(text.data(), 4096);
  require(in.eof());
  text.resize(static_cast<size_t>(in.gcount()));
  if (!c.snapshot.frame)
    return parse(c, text);
  auto archive = c;
  archive.frame = c.snapshot.archive_token;
  archive.snapshot = {};
  auto plan = parse(archive, text);
  PhysicalFrame old{};
  old.event = plan.observer;
  old.spin = plan.spin;
  require(plan.expected && !plan.pilot && plan.batch == c.snapshot.batch &&
          plan.count == c.direct.limit(8 * cells) &&
          old.sampling() == c.snapshot.frame->sampling());
  plan.snapshot = c.snapshot;
  return plan;
}
bool LiveFrame::selected(size_t q) const {
  require(mask.has_value());
  return mask->selected(q);
}
void LiveFrame::authorize(const Message& msg, size_t tile) {
  require(msg.config.direct == plan.budget);
  require(pending.empty() && cursor == 0 && msg.data.empty() &&
          msg.ordinal == 0 && msg.source == 0);
  require(plan.snapshot == msg.config.snapshot);
  const d::Partition layout(
      plan.width(), plan.height(), plan.side,
      plan.snapshot.frame ? plan.snapshot.frame->horizontal : 0.,
      plan.snapshot.frame && plan.snapshot.frame->margin);
  const auto owned = layout.owned(tile);
  if (msg.kind == Kind::Centers) {
    require(msg.ids.empty() && !msg.count && records.empty() &&
            !completed_centers);
    for (auto p : owned) {
      // The pilot substitutes explicit incomplete donors outside each 8x8
      // corner.
      if (plan.pilot && (p % 64 >= 8 || (p / 256) % 64 >= 8)) {
        auto& r = records[p];
        r.begin();
        std::vector<double> fields(21);
        fields[0] = double(ray_tracing::SourceAssessment::Incomplete);
        fields[1] = double(ray_tracing::PhotonStop::TimeLimit);
        fields[20] = double(ray_tracing::DerivativeReason::Missing);
        r.commit(std::move(fields), {});
      } else
        pending.push_back(p);
    }
  } else {
    require(msg.kind == Kind::Rays && completed_centers == owned.size() &&
            records.empty() && mask && msg.ids.empty() &&
            msg.decisions.empty() && !msg.count);
    msg.config.direct.check_request(plan.snapshot.frame
                                        ? plan.snapshot.frame->keys()
                                        : 8 * plan.population(),
                                    plan.count);
    require(mask->count() <= plan.count);
    pending.reserve(mask->count());
    for (auto p : owned)
      for (size_t q = 8 * p; q < 8 * p + 8; ++q)
        if (selected(q))
          pending.push_back(plan.population() + q);
  }
}
const std::vector<double>& LiveFrame::payload(size_t key, Stream stream) const {
  const bool direct = stream == Stream::Direct;
  require(direct ? selected(key) : key < plan.population());
  const bool rebuild = stream == Stream::Rebuild;
  require(!rebuild || (centers && centers->size() == completed_centers));
  const auto& r = rebuild ? centers->at(key)
                          : records.at(direct ? plan.population() + key : key);
  require(r.state == Record::State::Complete &&
          r.fields.size() == (direct ? 5 : 21));
  return r.fields;
}
FrameRanking::FrameRanking(FramePlan input)
    : plan(input),
      scores(8 * cells),
      received(d::Partition(256, 128, plan.side).count()) {
  require(plan.side == 16 || plan.side == 32 || plan.side == 64 ||
          plan.side == 128);
}
Message FrameRanking::collect(const Message& msg) {
  const auto id = msg.source;
  auto& first = received.at(id);
  require(msg.kind == Kind::Scores && msg.ordinal == first &&
          first < 8 * plan.side * plan.side && msg.count == 512 &&
          msg.ids.empty() && msg.data.size() == 5 * msg.count);
  const auto rect = d::Partition(256, 128, plan.side).rectangle(id);
  for (size_t j = 0; j < msg.count; ++j) {
    const size_t i = first + j;
    const auto q = (rect.y + i / (8 * rect.width)) * 2048 + rect.x * 8 +
                   i % (8 * rect.width);
    auto& s = scores.at(q);
    const auto* v = msg.data.data() + 5 * j;
    require((v[0] == 0. || v[0] == 1.) && std::isfinite(v[1]) && v[1] > 0. &&
            std::isfinite(v[2]) && v[2] >= 0.);
    s.boundary = v[0] == 1.;
    s.influence = v[1];
    s.mixing = v[2];
    if (!std::isnan(v[3]))
      s.sigma = v[3];
    if (!std::isnan(v[4]))
      s.severity = v[4];
  }
  first += msg.count;
  return {msg.config, msg.generation, 0, id, first, 0, Kind::More};
}
void FrameRanking::freeze(size_t generation) {
  for (auto n : received)
    require(n == 8 * plan.side * plan.side);
  require(mask.empty());
  const auto stamp = [this]() {
    if (plan.snapshot.quiet)
      return 0.;
    return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
  };
  const auto start = stamp();
  uint64_t fields = basis;
  for (const auto& s : scores)
    for (double x : {double(s.boundary), s.influence, s.mixing,
                     s.sigma.value_or(-1.), s.severity.value_or(-1.)})
      fields = update(fields, std::bit_cast<uint64_t>(x));
  require(plan.count <= scores.size());
  const auto sorting = stamp();
  const auto order = d::rank(scores, d::Policy::AmSigma);
  const auto sorted = stamp();
  const auto end = order.begin() + static_cast<ptrdiff_t>(plan.count);
  const auto prefix = std::accumulate(order.begin(), end, basis, update);
  const auto all = std::accumulate(end, order.end(), prefix, update);
  mask.resize(4096);
  for (auto it = order.begin(); it != end; ++it)
    mask.at(*it / 64) |= 1UL << (*it % 64);
  const auto bits = std::accumulate(mask.begin(), mask.end(), basis, update);
  std::printf("FREEZE,%zu,%zu,%zu,%lu,%lu,%lu,%lu\n", generation, plan.count,
              scores.capacity() * sizeof(d::Score) +
                  (order.capacity() + mask.capacity() + received.capacity()) *
                      sizeof(size_t),
              fields, all, prefix, bits);
  std::fflush(stdout);
  require(fields == plan.scores && all == plan.order && prefix == plan.prefix &&
          bits == plan.mask);
  const auto writing = stamp();
  std::ofstream out;
  out.exceptions(std::ios::badbit | std::ios::failbit);
  out.open("order_" + std::to_string(generation), std::ios::binary);
  out.write(reinterpret_cast<const char*>(order.data()),
            static_cast<std::streamsize>(order.size() * sizeof(size_t)));
  out.close();
  if (!plan.snapshot.quiet)
    std::printf("LEGACY,%zu,%.12f,%.12f,%.12f,%.12f,%.12f\n", generation, start,
                sorting, sorted, writing, stamp());
}
}  // namespace screen_tiles
