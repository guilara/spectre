// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <unistd.h>
#include <utility>

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/ObserverState.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenResults.hpp"

namespace screen_tiles {
namespace {
using namespace ray_tracing;
namespace d = ray_tracing::screen::diffuse;
constexpr size_t cells = 256 * 128;
void require(bool ok) {
  if (!ok)
    throw std::invalid_argument("Invalid sparse screen transaction");
}
double clock_seconds() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
size_t parent(size_t id) { return id < cells ? id : (id - cells) / 8; }
struct Plan {
  bool quiet = true;
  ObserverState observer{};
  double spin{};
  size_t batch{};
  Ids ids{};
  static std::string read() {
    std::ifstream file("ScreenRequests.txt");
    std::string text;
    require(file.good());
    text.resize(16384);
    file.read(text.data(), 16384);
    require(file.eof());
    text.resize(static_cast<size_t>(file.gcount()));
    return text;
  }
  explicit Plan(size_t token, const std::string& text = read()) {
    uint64_t hash = 14695981039346656037ULL;
    for (unsigned char c : text)
      hash = (hash ^ c) * 1099511628211ULL;
    require((hash >> 1) == token);
    auto& o = observer;
    std::istringstream in(text);
    in >> spin >> o.epoch;
    for (auto& x : o.position)
      in >> x;
    for (auto leg : {&o.four_velocity, &o.forward, &o.up, &o.right})
      for (auto& x : *leg)
        in >> x;
    size_t count = 0;
    in >> batch >> count;
    require(in && (spin == 0. || spin == .999) && batch > 0 && batch <= 8 &&
            count && count <= 256);
    ids.resize(count);
    std::set<size_t> unique;
    for (auto& id : ids)
      require((in >> id) && id < 9 * cells && unique.insert(id).second);
    in >> std::ws;
    require(in.eof());
  }
};
void diagnostics(std::ostream& out, const EventSample& s) {
  const auto& m = s.members.at(0);
  const auto& r = m.result;
  const auto nan = std::numeric_limits<double>::quiet_NaN();
  auto numbers = [&](const auto& v) {
    for (auto x : v)
      out << ',' << x;
  };
  auto missing = [&](size_t n) {
    while (n--)
      out << ",nan";
  };
  numbers(s.screen.direction);
  for (auto v : s.screen.tangents)
    numbers(v);
  for (auto v : s.screen.pixel_jacobian)
    numbers(v);
  out << ',' << int(s.reason);
  if (s.jacobian) {
    for (auto v : *s.jacobian)
      numbers(v);
  } else
    missing(6);
  if (s.sphere_columns) {
    for (auto v : *s.sphere_columns)
      numbers(v);
  } else
    missing(14);
  if (s.time_columns)
    numbers(*s.time_columns);
  else
    missing(2);
  numbers(m.launch);
  for (const auto* p : {&r.event, &r.safe}) {
    if (*p)
      numbers((*p)->state);
    else
      missing(7);
  }
  if (m.sky)
    numbers(*m.sky);
  else
    missing(3);
  numbers(r.searched);
  out << ',' << m.attempts << ',' << r.trials << ',' << r.accepted << ','
      << r.rejected << ',' << r.queries << ',' << r.root_work << ',' << m.probes
      << ',' << r.outward << ',' << r.grazing << ',' << r.ambiguous << ','
      << r.at_source << ',' << r.at_energy << ',' << r.at_escape << ','
      << r.at_support_end << ',' << r.at_time_limit << ',' << m.boundary << ','
      << int(r.stop) << ',' << int(r.visibility) << ',' << int(r.evidence)
      << ',' << int(assess_source(r)) << ',' << m.energy << ','
      << (r.event ? r.event->epoch : nan) << ','
      << (r.safe ? r.safe->epoch : nan) << ','
      << r.diagnostic_epoch.value_or(nan) << ',' << r.elapsed << ','
      << r.time_uncertainty;
}
void solve(const auto& plan, size_t id, size_t generation, size_t tile, int pe,
           Record& record, bool fail) {
  const auto log = [&](auto format) {
    if constexpr (requires { plan.snapshot; })
      plan.snapshot.comparison_log(format);
    else if (!plan.quiet)
      format();
  };
  record.begin();
  log([&] {
    std::printf("REQUEST_SOLVE,%zu,%zu,%zu,%d\n", generation, tile, id, pe);
  });
  const auto population = [&]() {
    if constexpr (requires { plan.population(); })
      return plan.population();
    else
      return cells;
  }();
  const bool tangent = id < population;
  EventDispatch monitor(tangent);
  try {
    double start = 0.;
    log([&] { start = clock_seconds(); });
    const auto kind = tangent ? d::Kind::Center : d::Kind::Direct;
    const size_t key = tangent ? id : id - population;
    const auto [point, sample] = [&]() {
      if constexpr (requires { plan.snapshot; })
        if (plan.snapshot.frame)
          return analytic_launch(*plan.snapshot.frame, kind, key);
      return analytic_launch(plan.observer, plan.spin, kind, key);
    }();
    require(monitor.end > monitor.start);
    capture::commit(record, sample, key, tangent, fail);
    log([&] {
      const double end = clock_seconds();
      std::ostringstream out;
      out << std::setprecision(17) << "COMMIT," << generation << ',' << tile
          << ',' << id << ',' << pe << ',' << getpid() << ','
          << std::this_thread::get_id() << ',' << Kokkos::is_initialized()
          << ',' << Kokkos::is_finalized() << ',' << start << ','
          << monitor.start << ',' << monitor.end << ',' << end << ','
          << point[0] << ',' << point[1];
      diagnostics(out, sample);
      std::printf("%s\n", out.str().c_str());
      std::printf("IO,%zu,%zu,%.12g\n", generation, id, clock_seconds() - end);
    });
  } catch (...) {
    record.state = Record::State::Failed;
    std::fprintf(stderr, "FAILED,%zu,%zu,%zu,%.17g,%.17g\n", generation, tile,
                 id, monitor.start, monitor.end);
    throw;
  }
}
}  // namespace
void solve_member(const FramePlan& plan, size_t id, size_t generation,
                  size_t tile, int pe, Record& record) {
  if (plan.snapshot.frame) {
    if (plan.snapshot.operation == Operation::Synthetic) {
      const auto data = initial_data(*plan.snapshot.frame, id);
      std::vector<double> fields{0., 0., data[2], data[3], data[4]};
      if (id < plan.population()) {
        fields.insert(fields.end(), data.begin() + 2, data.begin() + 11);
        fields.insert(fields.end(), data.begin() + 5, data.begin() + 11);
        fields.push_back(0.);
      }
      if (plan.snapshot.frame->horizontal != 0.) {
        if (id < plan.population()) {
          // Frozen PerspectiveC8-v1 diagnostic. A rank-one derivative
          // has an exactly representable, known singular value.
          const auto x = data[0], y = data[1];
          fields[0] = x < 0.                    ? 3.
                      : y < .25 * plan.height() ? 1.
                      : x == plan.width() - 1   ? 2.
                                                : 0.;
          fields[1] = fields[0] == 0. ? 0. : 3.;
          fields[2] = fields[4] = 0.;
          fields[3] = 1.;
          std::fill(fields.begin() + 14, fields.end(), 0.);
          fields[14] = double(1 + id % 3);
          fields[20] = fields[0] == 0. ? 0. : 3.;
        } else if ((id - plan.population()) % 29 == 0) {
          fields[0] = fields[1] = 3.;
        }
      }
      record.begin();
      record.commit(std::move(fields), {0, 1, 0});
      return;
    }
    require(plan.snapshot.operation == Operation::Render);
  }
  solve(plan, id, generation, tile, pe, record, false);
}
void serial_probe(size_t frame, bool quiet) {
  Plan p(frame);
  p.quiet = quiet;
  for (size_t i = 0; i < p.ids.size(); ++i) {
    Record r{};
    solve(p, p.ids.at(i), 1, 0, -1, r, false);
  }
}

namespace {
// A partial stencil only. Use the parent and its four folded neighbors.
// Multiple taps in the same tile need only one copy of the donor.
struct Use {
  size_t pixel, key;
  double weight;
};
using Uses = std::map<size_t, std::vector<Use>>;
Uses subscriptions(const d::Partition& layout, size_t id) {
  const size_t p = parent(id);
  const screen::SphericalFilter filter(256, 128, false);
  Uses uses;
  const size_t row = p - p % 256;
  for (auto target : {p, row + (p + 255) % 256, row + (p + 1) % 256,
                      p >= 256 ? p - 256 : p ^ 128UL,
                      p < cells - 256 ? p + 256 : p ^ 128UL}) {
    for (auto tap : filter.occurrences(target)) {
      if (id < cells ? tap.key / 8 == id : tap.key == id - cells)
        uses[layout.owner(target)].push_back({target, tap.key, tap.weight});
    }
  }
  require(uses.contains(layout.owner(p)));
  return uses;
}
// Keep the two candidate contributions separate so reversal is harmless.
struct Contribution {
  std::optional<d::Prediction> predicted{}, direct{};
};
using Partial = std::map<std::pair<size_t, size_t>, Contribution>;
void consume(Partial& partial, const d::Partition& layout,
             const std::vector<Use>& uses, size_t id, const double* v) {
  const bool center = id < cells;
  const auto vec = [&](size_t i) {
    return screen::Vector{v[i], v[i + 1], v[i + 2]};
  };
  require((v[0] == 0 && v[1] == 0) || (v[0] == 3 && (v[1] == 1 || v[1] == 3)));
  for (size_t j = 0; j < (center ? 21 : 5); ++j)
    require(std::isfinite(v[j]));
  const d::Terminal t{static_cast<SourceAssessment>(int(v[0])),
                      static_cast<PhotonStop>(int(v[1])), vec(2)};
  for (auto use : uses) {
    d::Prediction contribution{};
    if (center) {
      require(v[20] == 0 || v[20] == 3 || v[20] == 4 || v[20] == 5);
      contribution =
          d::reconstruct(layout, use.key,
                         {t,
                          vec(5),
                          {vec(8), vec(11)},
                          {vec(14), vec(17)},
                          static_cast<DerivativeReason>(int(v[20]))});
    } else {
      require(use.key == id - cells);
      contribution.sky = t.sky;
      contribution.assessment = t.assessment;
    }
    auto& entry = partial[{use.pixel, use.key}];
    auto& slot = center ? entry.predicted : entry.direct;
    require(!slot);
    slot = contribution;
    require(contribution.assessment == t.assessment && use.weight > 0);
    if (t.assessment == SourceAssessment::Crossing && (!center || v[20] == 0)) {
      const auto& a = contribution.sky;
      require(std::abs(std::hypot(a[0], a[1], a[2]) - 1.) < 1.e-10);
    }
  }
}
}  // namespace

struct Probe {
  Plan plan;
  Partial partial{};
  Results store{};
  std::map<size_t, std::vector<Use>> uses{};
  Ids positions{};
  std::vector<Message> pulls{};
  size_t position = 0, received = 0;
  bool started = false, rendering = false;
  Totals totals{};
  Probe(const Config& c, size_t tile, size_t generation,
        const std::string& text)
      : plan(c.frame, text) {
    plan.quiet = c.snapshot.quiet;
    const d::Partition layout(c.width, c.height, c.side);
    Groups groups;
    for (size_t i = 0; i < plan.ids.size(); ++i) {
      const size_t id = plan.ids[i], owner = layout.owner(parent(id));
      auto targets = subscriptions(layout, id);
      if (owner == tile) {
        positions.push_back(i);
        auto& r = store[id];
        for (const auto& target : targets)
          r.remaining.insert(target.first);
        if (!c.snapshot.quiet) {
          std::printf("REQUEST,%zu,%zu,%zu,%zu\n", generation, tile, id,
                      targets.size());
        }
      }
      if (targets.contains(tile)) {
        uses[id] = std::move(targets.at(tile));
        groups[{owner, id < cells ? Stream::Forward : Stream::Direct}]
            .push_back(id);
      }
    }
    pulls = make_pulls(c, tile, generation, std::move(groups));
    if (c.reverse) {
      std::reverse(positions.begin(), positions.end());
    }
  }
};

void prepare_probe(TileState& state, const Config& c, size_t tile, size_t g,
                   const std::string& text) {
  require(state.next == Kind::Prepare && !state.probe &&
          g == (state.generation ? state.generation + 1 : c.generation) &&
          g - c.generation < c.frames);
  state.probe = std::make_shared<Probe>(c, tile, g, text);
  state.generation = g;
  state.next = Kind::Publish;
}

Message advance_probe(TileState& state, const Config& c, size_t tile, int pe,
                      int node, Message msg) {
  const auto g = msg.generation;
  const auto stage = state.next;
  Message done{c,
               g,
               tile,
               0,
               static_cast<size_t>(stage),
               0,
               Kind::Done,
               stage == Kind::Publish ? Stream::Boundary : Stream::Direct,
               pe,
               node};
  if (msg.kind == Kind::Prepare) {
    prepare_probe(state, c, tile, g, Plan::read());
    return done;
  }
  require(state.probe && g == state.generation);
  auto& p = *state.probe;
  if (msg.kind == Kind::Pull) {
    serve_results(p.store, stage, p.rendering, pe, node, msg);
    if (c.fault == 2)
      msg.data.pop_back();
    return msg;
  }
  if (stage == Kind::Publish) {
    require((!p.started && msg.kind == Kind::Publish) ||
            (p.started && msg.kind == Kind::ContinueBatch &&
             msg.source == tile && msg.ordinal == p.position));
    p.started = true;
    const double start = c.snapshot.quiet ? 0. : clock_seconds();
    size_t first = p.position;
    while (p.position < p.positions.size() &&
           p.position - first < p.plan.batch) {
      const auto pos = p.positions[p.position];
      solve(p.plan, p.plan.ids.at(pos), g, tile, pe,
            p.store.at(p.plan.ids.at(pos)), c.fault == 1);
      ++p.position;
    }
    if (!c.snapshot.quiet) {
      std::printf("BATCH,%zu,%zu,%d,%zu,%.12g\n", g, tile, pe,
                  p.position - first, clock_seconds() - start);
    }
    if (p.position < p.positions.size())
      return {c, g, tile, tile, p.position, 0, Kind::ContinueBatch};
    state.next = Kind::Render;
    return done;
  }
  if (stage == Kind::Release) {
    require(msg.kind == Kind::Release);
    for (auto& [id, r] : p.store) {
      require(r.remaining.empty() && r.state == Record::State::Complete);
      if (!c.snapshot.quiet) {
        std::printf("RELEASE,%zu,%zu,%zu,%zu\n", g, tile, id,
                    r.fields.capacity() * sizeof(double));
      }
    }
    state.probe.reset();
    state.next = Kind::Prepare;
    return done;
  }
  require(stage == Kind::Render);
  if (!p.rendering) {
    require(msg.kind == Kind::Render);
    p.rendering = true;
  } else {
    const auto& expected = p.pulls.at(p.received);
    const size_t stride = validate_reply(expected, msg);
    const d::Partition layout(c.width, c.height, c.side);
    const auto bytes = msg.bytes();
    if (!c.snapshot.quiet) {
      std::printf("PACKET,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%.17g\n", g, tile,
                  msg.source, msg.count, stride, expected.bytes(), bytes,
                  clock_seconds() - p.totals.elapsed);
    }
    for (size_t i = 0; i < msg.count; ++i) {
      size_t id = msg.ids[i];
      const auto& uses = p.uses.at(id);
      consume(p.partial, layout, uses, id, msg.data.data() + i * stride);
      if (!c.snapshot.quiet) {
        std::ostringstream out;
        out << std::setprecision(17) << "USE," << g << ',' << msg.source << ','
            << tile << ',' << id << ',' << msg.pe << ',' << pe << ','
            << msg.idle << ',' << uses.size() << ',' << uses.front().pixel
            << ',' << uses.front().key;
        for (size_t j = 0; j < stride; ++j)
          out << ',' << msg.data[i * stride + j];
        std::printf("%s\n", out.str().c_str());
      }
      ++p.totals.pixels;
    }
    ++p.received;
  }
  if (p.received < p.pulls.size()) {
    if (!c.snapshot.quiet)
      p.totals.elapsed = clock_seconds();
    return p.pulls[p.received];
  }
  require(p.totals.pixels == p.uses.size());
  for (const auto& entry : p.partial)
    require(entry.second.direct || entry.second.predicted);
  if (!c.snapshot.quiet) {
    size_t replacements = 0, direct = 0;
    double moment = 0.;
    for (const auto& [key, x] : p.partial) {
      const auto& actual = x.direct ? *x.direct : x.predicted.value();
      replacements += x.direct && x.predicted;
      direct += x.direct.has_value();
      if (actual.assessment == SourceAssessment::Crossing &&
          std::isfinite(actual.sky[0]))
        moment += actual.sky[0];
    }
    std::printf("PARTIAL,%zu,%zu,%zu,%zu,%zu,%.17g\n", g, tile,
                p.partial.size(), direct, replacements, moment);
  }
  done.totals.keys = p.store.size();
  done.totals.pixels = p.uses.size();
  p.rendering = false;
  state.next = Kind::Release;
  return done;
}

void finish_probe(const Config& c, size_t generation,
                  const std::vector<Totals>& results, double elapsed) {
  size_t keys = 0, deliveries = 0;
  for (auto& t : results) {
    keys += t.keys;
    deliveries += t.pixels;
  }
  require(keys == Plan(c.frame).ids.size() && deliveries >= keys);
  std::printf("VALID,%zu,%zu,%zu,%.12g,%zu,%zu,%zu,%zu,%zu,%zu,%zu\n",
              generation, keys, deliveries, elapsed, sizeof(d::Center),
              sizeof(d::Terminal), sizeof(d::Work), sizeof(Record),
              sizeof(Probe), sizeof(EventSample), sizeof(EventMember));
}
}  // namespace screen_tiles
