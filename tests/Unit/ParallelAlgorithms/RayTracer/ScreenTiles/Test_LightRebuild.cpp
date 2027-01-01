// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"

namespace {
using namespace screen_tiles;
namespace d = ray_tracing::screen::diffuse;

struct Trace {
  size_t centers{}, ordinary{}, absent{}, unknown{}, shaded{}, dirty{};
  std::vector<uint64_t> words{};
  bool operator==(const Trace&) const = default;
  void value(double x) {
    words.push_back(std::isnan(x) ? 0x7ff8000000000000ULL
                                  : std::bit_cast<uint64_t>(x));
  }
};
thread_local Trace trace;

void inject(const FramePlan& plan, size_t id, size_t, size_t, int, Record& r) {
  r.begin();
  const bool center = id < plan.population();
  center ? ++trace.centers : ++trace.ordinary;
  std::vector<double> fields(center ? 21 : 5);
  // Unit launch +y, right-handed axes +x and -z. Include both known
  // absence and incomplete predictions as well as nonzero differentials.
  fields[3] = 1.;
  if (center) {
    fields[6] = fields[8] = 1.;
    fields[13] = -1.;
    fields[14] = .04;
    fields[19] = -.03;
  } else {
    fields[2] = 1.;
    fields[3] = 0.;
  }
  if (id % 17 == 1 || id % 19 == 2) {
    fields[0] = id % 17 == 1 ? 1. : 3.;
    fields[1] = 3.;
    fields[2] = fields[3] = 0.;
    if (center)
      fields[20] = 3.;
  }
  r.commit(std::move(fields), {0, 1, 0});
}

void light(size_t q, unsigned char a, const double* colors) {
  trace.words.insert(trace.words.end(), {q, a, colors != nullptr});
  if (a == 1) {
    ++trace.absent;
    REQUIRE(colors != nullptr);
    for (size_t j = 0; j < 8; ++j)
      REQUIRE(colors[j] == 0.);
  } else if (a == 3) {
    ++trace.unknown;
    REQUIRE(colors == nullptr);
  } else {
    ++trace.shaded;
    REQUIRE(colors != nullptr);
  }
  if (colors)
    for (size_t j = 0; j < 8; ++j)
      trace.value(colors[j]);
}
void scores(const Score* rows, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    const auto& s = rows[i];
    trace.words.push_back(s.boundary);
    for (double v : {s.influence, s.mixing, s.sigma.value_or(-1.),
                     s.severity.value_or(-1.)})
      trace.value(v);
  }
}
void pixel(size_t p, bool dirty, const d::Pixel& x) {
  trace.words.insert(trace.words.end(), {p, dirty, x.unknown == 0.});
  trace.dirty += dirty;
  for (auto row : {x.intensity, x.flux, x.preview_zero})
    for (auto v : row)
      trace.value(v);
}

const Provider injected{
    *+[](size_t, size_t) -> bool { throw std::logic_error("selection"); },
    *+[](const d::Partition&, size_t) -> d::Center {
      throw std::logic_error("center");
    },
    *+[](const Config&, size_t) -> d::Terminal {
      throw std::logic_error("direct");
    },
    *+[](size_t, const d::Partition&, size_t, const d::Pixel&) {},
    *+[](Message&) {},
    *+[](TileState&, const Config&, size_t, int, int, Message) -> Message {
      throw std::logic_error("probe");
    },
    *+[](const Config&, size_t, const std::vector<Totals>&, double) {},
    inject,
    nullptr,
    light,
    scores,
    pixel};

Config config(bool rebuild, size_t generation, size_t numerator,
              size_t width = 34, size_t height = 13) {
  Config c{width, height, 32, 0,         generation, 1, 113,
           0,     512,    0,  536870912, 6,          1, 0};
  c.direct = {DirectBudget::Kind::Fraction, numerator, 10};
  c.policy = StencilPolicy::Regenerate;
  auto& s = c.snapshot;
  s.light_storage = rebuild ? PredictedLightStorage::Regenerate
                            : PredictedLightStorage::Retain;
  s.operation = Operation::Render;
  s.batch = 64;
  s.quiet = s.compact = true;
  s.image.emplace();
  s.image->directory = "images";
  s.image->rendering = historical;
  s.image->frame = generation - 1;
  PhysicalFrame f{};
  f.event = {0.,
             {10., 0., 0.},
             {1.118033988749895, 0., 0., 0.},
             {-.22360679774997896, -.8944271909999159, 0., 0.},
             {0., 0., 0., 1.},
             {0., 0., 1., 0.}};
  f.width = width;
  f.height = height;
  f.horizontal = 90.;
  f.margin = true;
  f.eligible = d::Partition(width, height, 32, 90., true).plane()->eligible();
  s.frame = std::make_shared<const PhysicalFrame>(f);
  c.frame = f.decision(c.direct.limit(f.keys()));
  s.retention = RetentionPlan::bind(*s.image, s.operation, c.frame, 0);
  return c;
}

Message transfer(Message message) {
  std::vector<char> bytes(message.bytes());
  PUP::toMem pack(bytes.data());
  message.pup(pack);
  Message copy{};
  PUP::fromMem unpack(bytes.data());
  copy.pup(unpack);
  REQUIRE(copy.config == message.config);
  REQUIRE(copy.stream == message.stream);
  REQUIRE(copy.checksum == message.checksum);
  return copy;
}

Trace run(bool rebuild, size_t numerator, bool cancel = false,
          uint8_t mask = 31, bool restart = false) {
  trace = {};
  std::array<TileState, 2> tiles{};
  for (size_t g = 1; g <= 2; ++g) {
    auto c = config(rebuild, g, numerator);
    auto& s = c.snapshot;
    s.image->rendering = Rendering{mask};
    s.retention = RetentionPlan::bind(*s.image, s.operation, c.frame, 0);
    const auto k = c.direct.limit(c.keys());
    const auto n = c.snapshot.frame->centers();
    REQUIRE(c.keys() < 8 * n);
    auto advance = [&](Message m) {
      const auto id = m.destination;
      return tiles.at(id).advance(c, id, static_cast<int>(id), 0, std::move(m),
                                  injected);
    };
    bool delayed = false, local = false, faults = false;
    size_t forward = 0, repeated = 0;
    Message old{};
    const auto check_empty = [](const TileState& tile) {
      CHECK_FALSE(tile.live);
      CHECK_FALSE(tile.work);
      CHECK(tile.next == Kind::Prepare);
      for (const auto& bytes : tile.storage())
        CHECK(bytes == std::array<size_t, 2>{0, 0});
      CHECK(tile.output.omega.capacity() == 0);
      CHECK(tile.output.means.capacity() == 0);
      CHECK(tile.output.assessment.capacity() == 0);
      CHECK(tile.output.unknown.capacity() == 0);
      CHECK(tile.output.causes.capacity() == 0);
    };
    auto stage = [&](Kind kind) {
      for (size_t t = 0; t < 2; ++t) {
        CAPTURE(g, t, rebuild, numerator, mask);
        if (kind == Kind::Prepare && tiles[t].generation) {
          CHECK(tiles[t].generation + 1 == g);
          check_empty(tiles[t]);
        }
        bool correcting = false;
        Message m{c, g, 0, t, 0, 0, kind};
        while (m.kind != Kind::Done) {
          if (!correcting && m.kind == Kind::Pull &&
              m.stream == Stream::Direct) {
            correcting = true;
            const auto storage = tiles[t].storage();
            CHECK(storage[6][1] > 0);
            CHECK(storage[10][1] == 0);
            CHECK(storage[11][0] > 0);
            CHECK(storage[11][1] >= storage[11][0]);
          }
          if (m.stream == Stream::Forward && m.kind == Kind::Reply) {
            forward += m.count;
            if (t == 0 && old.ids.empty())
              old = m;
          }
          if (m.stream == Stream::Rebuild && m.kind == Kind::Pull) {
            repeated += m.count;
            local |= t == m.destination;
            delayed |= tiles.at(m.destination).next == Kind::Release;
            if (!faults) {
              auto bad = m;
              ++bad.ids.front();
              CHECK_THROWS_AS(advance(bad), std::invalid_argument);
              auto reply = transfer(advance(transfer(m)));
              CHECK_THROWS_AS(advance(m), std::invalid_argument);
              CHECK_THROWS_AS(advance(old), std::invalid_argument);
              for (int i = 0; i < 10; ++i) {
                bad = reply;
                if (i == 0)
                  ++bad.generation;
                if (i == 1)
                  ++bad.config.snapshot.attempt;
                if (i == 2)
                  ++bad.ordinal;
                if (i == 3)
                  std::swap(bad.ids.front(), bad.ids.back());
                if (i == 4)
                  ++bad.ids.front();
                if (i == 5)
                  bad.data.pop_back();
                if (i == 6)
                  ++bad.data.front();
                if (i == 7)
                  bad.source = 1 - bad.source;
                if (i == 8)
                  bad.destination = 1 - bad.destination;
                if (i == 9)
                  bad.stream = Stream::Forward;
                CHECK_THROWS_AS(advance(bad), std::invalid_argument);
              }
              bad = Message{c, g, 0, t, 0, 0, Kind::Release};
              CHECK_THROWS_AS(advance(bad), std::invalid_argument);
              if (cancel) {
                tiles[t].cancel_correction();
                CHECK_THROWS_AS(advance(reply), std::invalid_argument);
                CHECK_FALSE(tiles[t].work);
                CHECK_FALSE(tiles[t].live);
                return;
              }
              m = advance(reply);
              CHECK_THROWS_AS(advance(reply), std::invalid_argument);
              faults = true;
              continue;
            }
          }
          if (m.stream == Stream::Rebuild)
            m = transfer(std::move(m));
          m = advance(std::move(m));
        }
        if (kind == Kind::Render) {
          const auto parked = tiles[t].storage();
          CHECK(parked[6][1] == 0);
          CHECK(parked[10][1] == 0);
          CHECK((parked[11][1] == 0) == rebuild);
          CHECK(parked[12][0] > 0);
          CHECK(parked[14][0] > 0);
        }
        if (kind == Kind::Correct) {
          auto& tile = tiles[t];
          REQUIRE(correcting);
          CHECK_FALSE(tile.work);
          REQUIRE(tile.live);
          const auto drained = tile.storage();
          CHECK(drained[11][1] == 0);
          CHECK(bool(tile.live->centers) == rebuild);
          CHECK(tile.live->records.size() == tile.live->mask->count());
          for (const auto* row : {&tile.output.omega, &tile.output.unknown,
                                  &tile.output.means, &tile.output.assessment})
            for (double x : *row)
              trace.value(x);
          for (auto x : tile.output.causes)
            trace.words.push_back(x);
          tile.output = {};
        }
      }
    };
    stage(Kind::Prepare);
    stage(Kind::Centers);
    const auto root =
        std::filesystem::path("light-restart-" + std::to_string(g));
    Controller barrier;
    std::optional<checkpoint::Centers> parent;
    if (restart) {
      checkpoint::Centers writer(root, false, c, 2, {}, "exe", "input");
      barrier.stage = Kind::Centers;
      barrier.owners = {0, 1};
      barrier.slots = {2, 2};
      barrier.seen = {1, 1};
      barrier.completed = 2;
      barrier.generation = g;
      for (size_t t = 0; t < 2; ++t)
        writer.save(tiles[t], t, t);
      writer.publish(barrier);
      parent.emplace(root, true, c, 2UL, Ids{}, "exe", "input");
      parent->prepare_child();
      tiles = {};
      stage(Kind::Prepare);
      for (size_t t = 0; t < 2; ++t)
        parent->restore(tiles[t], t, t);
      barrier.choices.resize(n);
    }
    stage(Kind::Publish);
    stage(Kind::Render);
    Selection select(c.frame, g, c.keys(), k);
    while (!select.complete) {
      auto a = tiles[0].contribute(c, 0, select.round);
      auto b = tiles[1].contribute(c, 1, select.round);
      select.accept(Combine{}(a, b), 2);
    }
    std::array<std::vector<Score>, 2> rows;
    for (size_t t = 0; t < 2; ++t) {
      auto& tile = tiles[t];
      REQUIRE(tile.live->records.empty());
      CHECK(bool(tile.live->centers) == rebuild);
      for (auto byte : tile.live->mask->bytes())
        trace.words.push_back(byte);
      const auto& owner = *tile.live->mask;
      const auto ids = c.layout().owned(t);
      if (restart) {
        rows[t].resize(8 * ids.size());
        for (size_t i = 0; i < ids.size(); ++i)
          barrier.choices.at(ids[i]) = owner.bytes()[i];
      }
      capture::final_scores(tile, t, g, [&](size_t q, const Score& s) {
        if (restart) {
          const auto i = std::find(ids.begin(), ids.end(), q / 8) - ids.begin();
          rows[t].at(8 * static_cast<size_t>(i) + q % 8) = s;
        }
        trace.words.insert(trace.words.end(), {q, s.boundary});
        for (double v : {s.influence, s.mixing, s.sigma.value_or(-1.),
                         s.severity.value_or(-1.)})
          trace.value(v);
      });
      if (restart)
        parent->bind_selection(t, select.round, rows[t], owner);
    }
    stage(Kind::Rays);
    if (restart) {
      barrier.stage = Kind::Rays;
      barrier.committed = k;
      barrier.selected_target = k;
      for (size_t t = 0; t < 2; ++t)
        parent->save_rays(tiles[t], t, t);
      parent->finish_rays(barrier);
      checkpoint::Centers child(root, true, c, 2, {}, "exe", "input", true);
      tiles = {};
      stage(Kind::Prepare);
      for (size_t t = 0; t < 2; ++t)
        child.restore(tiles[t], t, t);
      stage(Kind::Publish);
      stage(Kind::Render);
      Selection again(c.frame, g, c.keys(), k);
      while (!again.complete) {
        auto a = tiles[0].contribute(c, 0, again.round);
        auto b = tiles[1].contribute(c, 1, again.round);
        again.accept(Combine{}(a, b), 2);
      }
      for (size_t t = 0; t < 2; ++t) {
        child.bind_selection(t, again.round, rows[t], *tiles[t].live->mask);
        child.restore_rays(tiles[t], t, t);
      }
      child.finish_rays(barrier);
      std::filesystem::remove_all(root);
      forward /= 2;
    }
    for (const auto& tile : tiles) {
      CHECK((tile.storage()[11][1] == 0) == rebuild);
      CHECK(tile.live->records.size() == tile.live->mask->count());
    }
    stage(Kind::Correct);
    if (cancel)
      return trace;
    CHECK(repeated == (rebuild ? forward : 0));
    if (rebuild) {
      REQUIRE(delayed);
      REQUIRE(local);
      REQUIRE(faults);
    }
    CHECK(trace.centers == g * n);
    CHECK(trace.ordinary == g * k);
    stage(Kind::Release);
    for (const auto& tile : tiles)
      check_empty(tile);
  }
  return trace;
}
}  // namespace
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.LightRebuild",
                  "[Unit][Parallel]") {
  for (size_t fraction : {0UL, 1UL, 10UL}) {
    auto reference = run(false, fraction);
    CHECK(reference.absent > 0);
    CHECK(reference.unknown > 0);
    CHECK(reference.shaded > 0);
    if (!fraction)
      CHECK(reference.dirty == 0);
    if (fraction == 10)
      CHECK(reference.dirty == 2 * 34 * 13);
    auto rebuilt = run(true, fraction);
    CHECK(reference == rebuilt);
#ifdef SPECTRE_SCREEN_CHECKPOINT
    if (fraction == 1)
      CHECK(reference == run(true, fraction, false, 31, true));
#endif
  }
  run(true, 1, true);
  for (uint8_t mask = 1; mask <= 31; ++mask)
    CHECK(run(false, 1, false, mask) == run(true, 1, false, mask));
  for (bool rebuild : {false, true}) {
    auto c = config(rebuild, 1, 1, 64, 48);
    auto plan = [&](size_t pending) {
      return plan_storage(64, 48, 32, 2, 0, c.policy, StorageModel::Radix, 512,
                          c.direct, c.snapshot.frame.get(), true, 0,
                          &c.snapshot, pending);
    };
    const auto p = plan(1);
    const size_t need =
        rebuild ? 123652600 + sizeof(Snapshot) : 124329976 + sizeof(Snapshot);
    CHECK(p.admit(need) == need);
    c.snapshot.image->rendering = Rendering{31};
    const size_t rgb = 8 * 36 * 36 * 24;
    CHECK(plan(1).required() == need + (rebuild ? rgb : 4 * rgb) + 40960);
    c.snapshot.image->rendering = historical;
    CHECK_THROWS_AS(p.admit(need - 1), std::invalid_argument);
    CHECK_THROWS_AS(plan(std::numeric_limits<size_t>::max()),
                    std::overflow_error);
    if (rebuild) {
      c.snapshot.image->slots = 2;
      CHECK_THROWS_AS(plan(1), std::invalid_argument);
    }
  }
}
