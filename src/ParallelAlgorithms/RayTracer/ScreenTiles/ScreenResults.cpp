// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenResults.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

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
}  // namespace screen_tiles
