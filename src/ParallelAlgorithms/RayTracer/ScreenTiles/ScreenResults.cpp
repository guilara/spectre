// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenResults.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"

#include <algorithm>
#include <bit>
#include <stdexcept>
#include <utility>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"

namespace screen_tiles {
namespace {
namespace d = ray_tracing::screen::diffuse;
void require(bool ok) {
  if (!ok)
    throw std::invalid_argument("Invalid sparse screen transaction");
}
}  // namespace
void Record::begin() {
  require(state == State::Pending);
  state = State::Running;
}
void Record::commit(std::vector<double> payload, d::Work counters) {
  require(state == State::Running);
  fields = std::move(payload);
  work = counters;
  state = State::Complete;
}
std::vector<Message> make_pulls(const Config& c, size_t tile, size_t generation,
                                Groups groups) {
  require(c.chunk > 0);
  std::vector<Message> pulls;
  for (auto& [route, ids] : groups) {
    std::sort(ids.begin(), ids.end());
    for (size_t i = 0; i < ids.size(); i += c.chunk) {
      const size_t n = std::min(c.chunk, ids.size() - i);
      Message m{c, generation, tile,        route.first, pulls.size(),
                n, Kind::Pull, route.second};
      m.ids.assign(ids.data() + i, ids.data() + i + n);
      pulls.push_back(std::move(m));
    }
  }
  if (c.reverse)
    std::reverse(pulls.begin(), pulls.end());
  return pulls;
}
void serve_results(Results& store, Kind stage, bool rendering, int pe, int node,
                   Message& msg) {
  const auto& c = msg.config;
  const auto cells =
      c.snapshot.frame ? c.snapshot.frame->centers() : c.width * c.height;
  require((stage == Kind::Render || stage == Kind::Release) && msg.count &&
          msg.count <= c.chunk && msg.count == msg.ids.size() &&
          msg.data.empty());
  require(std::is_sorted(msg.ids.begin(), msg.ids.end()) &&
          std::adjacent_find(msg.ids.begin(), msg.ids.end()) == msg.ids.end());
  for (auto id : msg.ids) {
    require(store.contains(id) &&
            msg.stream == (id < cells ? Stream::Forward : Stream::Direct));
    auto& r = store.at(id);
    require(r.state == Record::State::Complete &&
            r.remaining.contains(msg.source));
    msg.data.insert(msg.data.end(), r.fields.begin(), r.fields.end());
  }
  for (auto id : msg.ids)
    store.at(id).remaining.erase(msg.source);
  msg.kind = Kind::Reply;
  msg.idle = !rendering;
  msg.pe = pe;
  msg.node = node;
  std::swap(msg.source, msg.destination);
}
size_t validate_reply(const Message& expected, const Message& msg) {
  const size_t stride = msg.stream == Stream::Forward ? 21 : 5;
  require(msg.kind == Kind::Reply && msg.source == expected.destination &&
          msg.stream == expected.stream && msg.ordinal == expected.ordinal &&
          msg.ids == expected.ids && msg.count == expected.count &&
          msg.data.size() == stride * msg.count);
  return stride;
}
std::vector<double> result_fields(
    const ray_tracing::EventSample& sample,
    const ray_tracing::screen::diffuse::Reply<
        ray_tracing::screen::diffuse::Terminal>& terminal,
    bool tangent) {
  const auto& a = terminal.value;
  std::vector<double> fields{double(a.assessment), double(a.stop)};
  fields.reserve(tangent ? 21 : 5);
  auto append = [&](const auto& v) {
    fields.insert(fields.end(), v.begin(), v.end());
  };
  append(a.sky);
  if (tangent) {
    auto c = d::center_reply(terminal.key, sample).value;
    append(c.launch);
    for (auto v : c.axes)
      append(v);
    for (auto v : c.columns)
      append(v);
    fields.push_back(double(c.reason));
  }
  return fields;
}

namespace capture {
namespace {
void put(std::span<uint8_t>& bytes, uint64_t word) {
  require(bytes.size() >= 8);
  for (size_t j = 0; j < 8; ++j)
    bytes[j] = static_cast<uint8_t>(word >> (8 * j));
  bytes = bytes.subspan(8);
}
void number(std::span<uint8_t>& bytes, double x) {
  const auto word = std::bit_cast<uint64_t>(x);
  require(((word >> 52) & 0x7ff) != 0x7ff);
  put(bytes, word);
}
void point(std::span<uint8_t>& bytes,
           const std::optional<ray_tracing::PhotonPoint>& p) {
  number(bytes, p ? p->epoch : 0.);
  for (size_t j = 0; j < 7; ++j)
    number(bytes, p ? p->state[j] : 0.);
}
void copy_launch(const Destination& out, const ray_tracing::EventSample& sample,
                 size_t key, bool center) {
  using namespace ray_tracing;
  out.check(center ? Phase::Centers : Phase::Direct);
  auto bytes = out.storage;
  put(bytes, out.frame);
  put(bytes, key);
  const auto& r = sample.members.front().result;
  // This private version covers one analytic member, no emission window
  // and no restarted tangent. Other policies require a separate contract.
  if (r.stop == PhotonStop::Source)
    require(r.event && r.visibility == SourceVisibility::Reached &&
            r.evidence == SourceEvidence::Crossing);
  else
    require(r.visibility == SourceVisibility::Unknown &&
            r.evidence == SourceEvidence::Incomplete);
  if (center && (out.mask & retention::Beam)) {
    const auto reason = sample.reason;
    const bool valid = reason == DerivativeReason::Valid;
    require(valid || reason == DerivativeReason::Missing ||
            reason == DerivativeReason::Boundary ||
            reason == DerivativeReason::Grazing ||
            reason == DerivativeReason::ReadoutFailure ||
            reason == DerivativeReason::IllConditioned);
    require(valid == sample.sphere_columns.has_value());
    for (size_t i = 0; i < 2; ++i)
      for (size_t j = 0; j < 7; ++j)
        number(bytes, valid ? (*sample.sphere_columns)[i][j] : 0.);
    put(bytes, uint64_t(valid) | (uint64_t(reason) << 8));
  }
  if (out.mask & retention::Endpoints) {
    point(bytes, r.event);
    point(bytes, r.safe);
    put(bytes, uint64_t(r.event.has_value()) |
                   (uint64_t(r.safe.has_value()) << 1) |
                   (uint64_t(r.stop) << 8) | (uint64_t(r.visibility) << 16) |
                   (uint64_t(r.evidence) << 24));
  }
  require(bytes.empty());
}
}  // namespace
void Destination::check(Phase phase) const {
  const auto& h = grant.header;
  require(credits.producing(grant) &&
          h.version_phase == (0x100 | uint64_t(phase)) &&
          h.binding == binding && h.generation == generation &&
          h.attempt == attempt && h.owner == owner && h.count == 1 &&
          mask > 0 && mask <= 7);
  size_t stride = 0;
  if (phase == Phase::Centers &&
      (mask & (retention::Beam | retention::Endpoints)))
    stride = sizeof(Address) + (mask & retention::Beam ? sizeof(Beam) : 0) +
             (mask & retention::Endpoints ? sizeof(Endpoints) : 0);
  else if (phase == Phase::Direct && (mask & retention::Endpoints))
    stride = sizeof(Address) + sizeof(Endpoints);
  else if (phase == Phase::Priorities && (mask & retention::Refinement))
    stride = sizeof(PriorityRow);
  require(stride != 0 && storage.size() == stride);
}
void Destination::copy_priority(size_t key, const Score& score) const {
  check(Phase::Priorities);
  require(score.influence > 0.);
  auto bytes = storage;
  put(bytes, frame);
  put(bytes, key);
  const auto digits = priority(score, key);
  std::fill(std::copy(digits.begin(), digits.end(), bytes.begin()), bytes.end(),
            0);
}
void commit(Record& record, const ray_tracing::EventSample& sample, size_t key,
            bool center, bool fail, const Destination* destination) {
  using ray_tracing::PhotonStop;
  require(record.state == Record::State::Running);
  const auto terminal = d::direct_reply(key, sample);
  const auto stop = terminal.value.stop;
  require(terminal.work.attempts == 1 &&
          (stop == PhotonStop::Source || stop == PhotonStop::EnergyLimit ||
           stop == PhotonStop::TimeLimit || stop == PhotonStop::EscapeRadius));
  auto fields = result_fields(sample, terminal, center);
  if (fail)
    throw std::runtime_error("Injected sparse failure before commit");
  if (destination)
    copy_launch(*destination, sample, key, center);
  record.commit(std::move(fields), terminal.work);
}
}  // namespace capture
}  // namespace screen_tiles
