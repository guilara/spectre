// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <source_location>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unistd.h>
#include <vector>
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"

namespace {
using namespace screen_tiles;
namespace rt = ray_tracing;
namespace fs = std::filesystem;
namespace codec = image::detail;
using capture::Phase;
using Word = uint64_t;
constexpr Word frame = 9007199254741009, decision = 7472744181132831228;
void require(bool ok,
             std::source_location where = std::source_location::current()) {
  if (!ok)
    throw std::runtime_error("Incomplete owner check at line " +
                             std::to_string(where.line()));
}
Config config() {
  PhysicalFrame f{};
  f.width = f.height = 1;
  f.horizontal = 90;
  f.eligible = 8;
  f.event.position = {10., 0., 0.};
  orient(f, {20., 0., 0.}, {0., 0., 1.}, {});
  Config c{1, 1, 1, decision, 9711, 1, 113, 0, 512, 0, 2147483648UL, 6, 1, 0};
  c.policy = StencilPolicy::Regenerate;
  c.direct = {DirectBudget::Kind::Fraction, 1, 8};
  auto& s = c.snapshot;
  s.frame = std::make_shared<PhysicalFrame>(f);
  s.operation = Operation::Render;
  s.compact = s.quiet = true;
  s.image = ImageOptions{"images", "demo", "front", "preview", frame, 1};
  s.image->rendering = screen_tiles::Rendering{15};
  s.retention = RetentionPlan::bind(*s.image, s.operation, decision, 0);
  require(f.trajectory() == 10688111060475544133ULL &&
          f.sampling() == 12197407845374659590ULL &&
          f.decision(c.direct.limit(f.keys())) == decision);
  require(RetentionPlan::bind(*s.image, Operation::Validate, decision, 7)
              .binding() == 305483295683503457ULL);
  c.validate(1, true);
  return c;
}

// Exclusive one-shot journal. Even an interrupted reservation prevents reuse.
struct Journal {
  int fd = -1;
  size_t spent = 0;
  void open_once() {
    fd = open("ledger", O_CREAT | O_EXCL | O_APPEND | O_WRONLY, 0600);
    require(fd >= 0);
    int dir = open(".", O_DIRECTORY | O_RDONLY);
    require(dir >= 0 && fsync(dir) == 0 && close(dir) == 0);
  }
  void append(std::string line) {
    line += "\n";
    require(write(fd, line.data(), line.size()) == ssize_t(line.size()) &&
            fsync(fd) == 0);
  }
  ~Journal() {
    if (fd >= 0)
      close(fd);
  }
} journal;

struct Witness {
  std::array<rt::EventSample, 2> samples{};
  std::array<Record, 2> records{};
  size_t purchase = 8;
} saved;
bool physical = false, replay = false;
size_t calls = 0, selected = 8;
const capture::Destination* slot = nullptr;
std::ofstream evidence;

void values(const auto& a) {
  for (double x : a)
    evidence << " " << std::bit_cast<Word>(x);
  evidence << std::endl;
}
void witness(const rt::EventSample& s, size_t key) {
  const auto& m = s.members.at(0);
  const auto& r = m.result;
  evidence << "sample " << frame << " " << key << " " << int(s.reason) << " "
           << int(r.stop) << " " << int(r.visibility) << " " << int(r.evidence)
           << " " << m.attempts << std::endl;
  for (const auto& p : {r.event, r.safe}) {
    evidence << (p ? "present" : "absent");
    if (p) {
      evidence << " " << std::bit_cast<Word>(p->epoch);
      values(p->state);
    } else
      evidence << std::endl;
  }
  if (s.sphere_columns)
    for (const auto& col : *s.sphere_columns) {
      evidence << "column";
      values(col);
    }
  else
    evidence << "unavailable" << std::endl;
}

rt::EventSample produce(const PhysicalFrame& f, size_t id, size_t key) {
  if (replay)
    return saved.samples.at(calls);
  const bool center = id == 0;
  const auto initial = initial_data(f, id);
  require(journal.spent == calls && calls < 2);
  const auto label = std::to_string(frame) +
                     (center ? " tangent p=" : " ordinary q=") +
                     std::to_string(key);
  journal.append((physical ? "RESERVE " : "SIMULATE ") + label);
  ++journal.spent;
  if (physical) {
    rt::EventDispatch monitor(center);
    using K = rt::screen::diffuse::Kind;
    auto result = analytic_launch(f, center ? K::Center : K::Direct, key);
    require(monitor.start > 0 && monitor.end > monitor.start &&
            result.point[0] == initial[0] && result.point[1] == initial[1]);
    journal.append("RETURN " + label + " interval=1 members=" +
                   std::to_string(result.sample.members.size()));
    return std::move(result.sample);
  }
  rt::EventSample s{};
  std::copy_n(initial.begin() + 2, 3, s.screen.direction.begin());
  for (size_t i = 0; i < 2; ++i)
    std::copy_n(initial.begin() + 5 + 3 * i, 3, s.screen.tangents[i].begin());
  auto& m = s.members.emplace_back();
  m.attempts = 1;
  m.sky = std::array{1., 0., 0.};
  auto& r = m.result;
  r.stop = rt::PhotonStop::Source;
  r.visibility = rt::SourceVisibility::Reached;
  r.evidence = rt::SourceEvidence::Crossing;
  r.event.emplace().epoch = -90. - id;
  r.safe.emplace().epoch = -89. - id;
  r.event->state[0] = 100.;
  r.safe->state[0] = 99.;
  if (center) {
    s.reason = rt::DerivativeReason::Valid;
    s.jacobian.emplace();
    (*s.jacobian)[0][1] = 1.;
    (*s.jacobian)[1][2] = 1.;
    s.sphere_columns.emplace();
    (*s.sphere_columns)[0][1] = 100.;
    (*s.sphere_columns)[1][2] = 100.;
  }
  return s;
}
void solve(const FramePlan& plan, size_t id, size_t generation, size_t tile,
           int, Record& record) {
  const bool center = id == 0;
  require(plan.population() == 1 && plan.count == 1 && generation == 9711 &&
          tile == 0 && calls < 2 && plan.snapshot.image->frame == frame &&
          plan.snapshot.frame->decision(1) == decision);
  require(calls == 0 ? center : (selected < 8 && id == selected + 1));
  require(replay == (slot == nullptr));
  if (slot)
    slot->check(center ? Phase::Centers : Phase::Direct);
  record.begin();
  const size_t key = center ? 0 : id - 1;
  auto s = produce(*plan.snapshot.frame, id, key);
  require(s.members.size() == 1 && s.members[0].attempts == 1);
  if (!replay) {
    saved.samples[calls] = s;
    require(saved.samples[calls].members.capacity() == 1);
    witness(saved.samples[calls], key);
  }
  const auto& r = s.members[0].result;
  require(r.stop == rt::PhotonStop::Source && r.event &&
          r.visibility == rt::SourceVisibility::Reached &&
          r.evidence == rt::SourceEvidence::Crossing &&
          s.sphere_columns.has_value() == center &&
          s.reason == (center ? rt::DerivativeReason::Valid
                              : rt::DerivativeReason::NotRequested));
  capture::commit(record, s, key, center, false, slot);
  s = {};
  require(record.state == Record::State::Complete &&
          record.work.attempts == 1 &&
          record.fields.size() == (center ? 21 : 5));
  auto& prior = saved.records[calls];
  if (replay)
    require(record.work == prior.work &&
            record.fields.size() == prior.fields.size() &&
            !std::memcmp(record.fields.data(), prior.fields.data(),
                         8 * record.fields.size()));
  else {
    prior = record;
    require(prior.fields.capacity() == prior.fields.size());
    journal.append("COMMITTED id=" + std::to_string(id) +
                   " attempts=1 stop=Source");
  }
  evidence << "compact " << id;
  values(record.fields);
  ++calls;
}

// One synchronous, pre-backed credit. Only owned bytes survive handback.
void stage(Phase phase, Word binding, size_t key, auto action) {
  if (replay) {
    action();
    return;
  }
  alignas(64) std::array<uint8_t, 16384> slab{};
  const auto l = capture::layout(phase, 7, 1, 1, 1, 1, 1, 1);
  capture::Credits::Slot state{};
  capture::Credits credits({&state, 1}, l, slab.size(), phase, binding, 9711, 1,
                           1);
  auto grant = credits.acquire(0, 1).value();
  require(!credits.acquire(0, 1));
  capture::Destination dest{
      credits, grant, frame, binding, 9711, 1, 7, 0, {slab.data(), l.stride}};
  dest.check(phase);
  slot = &dest;
  action();
  slot = nullptr;
  credits.submit(grant);
  require(credits.submitted(grant));
  std::ofstream out(
      "row-" + std::to_string(int(phase)) + "-" + std::to_string(key),
      std::ios::binary);
  out.write(reinterpret_cast<const char*>(slab.data()),
            static_cast<std::streamsize>(l.stride));
  out.close();
  require(out.good());
  slab.fill(0xff);
  credits.release(grant);
  require(!credits.outstanding());
}

void run(TileState& tile, const Config& c, const fs::path& root) {
  calls = 0;
  selected = 8;
  const auto binding =
      RetentionPlan::bind(*c.snapshot.image, Operation::Render, decision, 7)
          .binding();
  const auto& e = example_provider;
  const Provider provider{e.selected,      e.center, e.direct, e.check_pixel,
                          e.after_service, e.probe,  e.finish, solve};
  auto advance = [&](Kind kind) {
    Message msg{c, c.generation, 0, 0, 0, 0, kind};
    for (size_t i = 0; i < 64; ++i) {
      require(msg.destination == 0);
      msg = tile.advance(c, 0, 0, 0, std::move(msg), provider);
      if (msg.kind == Kind::Done)
        return msg;
      require(msg.kind == Kind::Pull || msg.kind == Kind::Reply);
    }
    throw std::runtime_error("Unfinished tile");
  };
  advance(Kind::Prepare);
  stage(Phase::Centers, binding, 0, [&] { advance(Kind::Centers); });
  require(calls == 1);
  advance(Kind::Publish);
  advance(Kind::Render);
  Selection selection(decision, c.generation, 8, 1);
  for (size_t r = 0; !selection.complete; ++r) {
    require(r < 26);
    selection.accept(tile.contribute(c, 0, selection.round), 1);
  }
  require(tile.live->records.empty());
  std::array<std::tuple<int, double, double, size_t>, 8> rank{};
  size_t seen = 0;
  capture::final_scores(
      tile, 0, c.generation, [&](size_t q, const Score& score) {
        require(q < 8 && !(seen & (1U << q)) && score.influence > 0);
        seen |= 1U << q;
        const bool chosen = tile.live->selected(q);
        if (chosen) {
          require(selected == 8);
          selected = q;
        }
        const double criterion =
            score.boundary ? score.mixing : score.sigma.value_or(0.);
        rank[q] = {score.boundary ? 0
                   : score.sigma  ? 1
                                  : 2,
                   -criterion, -score.influence, q};
        evidence << "score " << q << " " << chosen << " " << score.boundary
                 << " " << bool(score.sigma);
        values(std::array{score.mixing, score.sigma.value_or(0.),
                          score.influence});
        stage(Phase::Priorities, binding, q, [&] {
          if (slot)
            slot->copy_priority(q, score);
        });
      });
  require(seen == 255 && selected < 8 &&
          selected == size_t(std::min_element(rank.begin(), rank.end()) -
                             rank.begin()));
  if (replay)
    require(selected == saved.purchase);
  else
    saved.purchase = selected;
  std::vector<uint8_t> choices;
  stage(Phase::Direct, binding, selected,
        [&] { collect_mask(c, advance(Kind::Rays), choices); });
  require(calls == 2 && choices.size() == 1 && choices[0] == (1U << selected));
  auto plan = image_plan(c, choices);
  image::begin(root, plan);
  image::PackWriter writer(root, plan, 0);
  advance(Kind::Correct);
  require(!tile.work);
  auto sum = codec::checksum(tile.output);
  writer.submit(c.generation, 1, 0, tile.output);
  tile.output = {};
  advance(Kind::Release);
  require(!tile.live && !tile.work);
  image::publish(root, plan, {writer.finish()});
  codec::Hash hash{};
  size_t read = 0;
  auto actual =
      image::read(root, [&](const auto&, const auto&, const image::Tile& t) {
        require(++read == 1 && codec::checksum(t) == sum);
        hash.append(&sum, 8);
      });
  require(read == 1 && actual.image.choices == choices &&
          codec::identity(actual) == codec::identity(plan));
  actual.generation = 1;
  evidence << "image " << codec::identity(actual) << " " << hash.value << " "
           << selected << std::endl;
}
}  // namespace
int main(int argc, char** argv) {
  try {
    require(argc == 2);
    physical = std::string(argv[1]) == "--reserved-pair";
    require(physical || std::string(argv[1]) == "--inject");
    if (physical) {
      auto root = fs::current_path();
      require(root.filename() == "live" &&
              root.parent_path().filename() == "run1" &&
              root.parent_path().parent_path().filename() == "p7a5g7c5d3d2c");
      require(fs::equivalent("/proc/self/fd/8",
                             "../../../.gaia3e1-screentiles4c3d.lock") &&
              fs::equivalent("/proc/self/fd/9",
                             "/tmp/spectre-7b1b-exclusive.lock"));
      require(fs::exists("../authorized-once"));
    }
    const auto c = config();
    std::optional<rt::EventDispatch> denied;
    auto block = [&] {
      denied.emplace(false);
      denied->start = -1.;
    };
    if (!physical)
      block();
    journal.open_once();
    evidence.exceptions(std::ios::failbit | std::ios::badbit);
    evidence.open("witness");
    evidence << "witness_bytes "
             << sizeof(saved) + 2 * sizeof(rt::EventMember) +
                    26 * sizeof(double)
             << std::endl;
    TileState tile{};
    run(tile, c, "image");
    require(journal.spent == 2);
    if (physical)
      block();
    // Replay is an independent transaction at the same generation.
    tile = TileState{};
    replay = true;
    evidence << "replay" << std::endl;
    run(tile, c, "off");
    require(denied->start == -1. && denied->end == 0. && journal.spent == 2);
    evidence.close();
    journal.append(physical ? "COMPLETE charged=2 replay=0"
                            : "INJECTED charged=0 replay=0");
    return 0;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
}
