// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <openssl/evp.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "Options/ParseOptions.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"

namespace {
namespace fs = std::filesystem;
using namespace screen_tiles;
using checkpoint::Centers;

std::string read_bytes(const fs::path& path) {
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), {}};
}

void replace_bytes(const fs::path& path, const std::string& bytes) {
  std::ofstream out(path, std::ios::binary);
  out << bytes;
  out.close();
  REQUIRE(out.good());
}

// Re-sign both levels after an edit to exercise semantic ID checks.
std::string seal(const std::string& bytes) {
  std::array<unsigned char, 32> digest{};
  REQUIRE(EVP_Digest(bytes.data(), bytes.size(), digest.data(), nullptr,
                     EVP_sha256(), nullptr) == 1);
  std::string result;
  for (auto b : digest) {
    const char* digits = "0123456789abcdef";
    result += digits[b >> 4];
    result += digits[b & 15];
  }
  return result;
}

Config fixture(size_t numerator = 1, bool subset = true) {
  Options::Parser<tmpl::list<screen_tiles::OptionTags::ScreenTiles>> parser{
      "Test"};
  std::string input = R"(ScreenTiles:
  Task: Render
  Rendering:
    PredictedLightStorage: Retain
    Backgrounds:
      - UniformWhite
      - CelestialDirection
      - BlackWhiteCheckerboard
      - AnalyticGalacticPlane
  Background: {KerrSchild: {Mass: 1, SpinZ: 0}}
  Camera:
    Projection:
      Perspective: {HorizontalDegrees: 90, Boundary: Margin}
    Resolution: [40, 8]
    Observer:
      Frame: 0
      Epoch: 0
      Position: [10, 0, 0]
      Motion: Static
      LookAt: [0, 0, 0]
      Up: [0, 0, 1]
  Refinement: {SharedSamples: {Fraction: [1, 10]}}
  Integration:
    SourceRadius: 100
    Lookback: 220
    EnergyLimit: 5
    EscapeRadius: None
    Numerics: Standard
  Output: {Logging: Quiet, Directory: images, Run: demo,
           Camera: front, Sequence: still}
)";
  input.replace(input.find("[1, 10]") + 1, 1, std::to_string(numerator));
  if (subset)
    input.replace(
        input.find("    Backgrounds:"),
        input.find("  Background:") - input.find("    Backgrounds:"),
        "    Backgrounds: [BlackWhiteCheckerboard, ColoredCheckerboard]\n");
  parser.parse(input);
  return parser.get<screen_tiles::OptionTags::ScreenTiles>();
}
}  // namespace

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.CentersCheckpoint",
                  "[Unit][Parallel]") {
  CHECK(checkpoint::current() == nullptr);
  const auto c = fixture();
  const fs::path root = "centers-test";
  REQUIRE(fs::create_directory(root));
  const auto path = root / "good";
  const auto manifest = path / "manifest";
  const auto shard = path / "owner-0";
  const auto open = [&]() {
    return Centers(path, true, c, 2, {}, "exe", "input");
  };
  Centers writer(path, false, c, 2, {}, "exe", "input");
  CHECK_THROWS_WITH(Centers(path, false, c, 2, {}, "exe", "input"),
                    "Centers checkpoint: checkpoint directory already exists");
  Controller barrier;
  barrier.stage = Kind::Centers;
  barrier.owners = {0, 1};
  barrier.slots = {2, 2};
  barrier.seen = {1, 0};
  barrier.completed = 1;
  barrier.generation = c.generation;
  const auto fresh = [&]() {
    TileState tile;
    tile.next = Kind::Centers;
    tile.generation = c.generation;
    tile.live = std::make_shared<LiveFrame>(FramePlan::read(c));
    return tile;
  };
  for (size_t i = 0; i < 2; ++i) {
    auto tile = fresh();
    CHECK_THROWS_WITH(writer.save(tile, i, i),
                      "Centers checkpoint: owner not at Centers join");
    tile.next = Kind::Publish;
    for (auto key : c.layout().owned(i)) {
      auto& record = tile.live->records[key];
      record.begin();
      std::vector<double> fields(21);
      fields[0] = 3;
      fields[1] = key % 2 == 0 ? 1 : 3;
      fields[2] = -0.;
      fields[14] = std::bit_cast<double>(0x7ff8000000001234ULL);
      fields[20] = 3;
      record.commit(std::move(fields), {key, 1, 0});
    }
    CHECK_THROWS_WITH(writer.save(tile, i, 1 - i),
                      "Centers checkpoint: owner not at Centers join");
    auto& first = tile.live->records.begin()->second;
    first.state = Record::State::Running;
    Centers invalid(root / ("running" + std::to_string(i)), false, c, 2, {},
                    "exe", "input");
    CHECK_THROWS_WITH(invalid.save(tile, i, i),
                      "Centers checkpoint: unfinished center");
    first.state = Record::State::Complete;
    writer.save(tile, i, i);
    CHECK_THROWS_WITH(writer.save(tile, i, i),
                      "Centers checkpoint: exclusive create failed");
    CHECK_THROWS_WITH(open(), i == 0 ? "Centers checkpoint: missing shard"
                                     : "Centers checkpoint: missing manifest");
    CHECK_THROWS_WITH(writer.publish(barrier),
                      "Centers checkpoint: Centers barrier not drained");
    CHECK_FALSE(fs::exists(manifest));
  }
  barrier.seen[1] = 1;
  barrier.completed = 2;
  barrier.slots[1] = 1;
  CHECK_THROWS_WITH(writer.publish(barrier),
                    "Centers checkpoint: Centers barrier not drained");
  barrier.slots[1] = 2;
  writer.publish(barrier);
  CHECK_THROWS_AS(writer.publish(barrier), fs::filesystem_error);
  auto reader = open();
  const std::string identity_error =
      "Centers checkpoint: wrong identity, stage, layout or checksum";
  CHECK_THROWS_WITH(Centers(path, true, c, 1, {}, "exe", "input"),
                    identity_error);
  CHECK_THROWS_WITH(Centers(path, true, c, 2, {}, "exe", "changed"),
                    identity_error);
  CHECK_THROWS_WITH(Centers(path, true, c, 2, {}, "changed", "input"),
                    identity_error);
  CHECK_THROWS_WITH(
      Centers(path, true, fixture(1, false), 2, {}, "exe", "input"),
      identity_error);
  auto changed = c;
  changed.snapshot.light_storage = PredictedLightStorage::Regenerate;
  CHECK_THROWS_WITH(Centers(path, true, changed, 2, {}, "exe", "input"),
                    identity_error);
  changed = c;
  ++changed.generation;
  CHECK_THROWS_WITH(Centers(path, true, changed, 2, {}, "exe", "input"),
                    identity_error);
  changed = c;
  CHECK_THROWS_WITH(
      Centers(path, true, c, 2, {}, "exe", "input", false, "different"),
      identity_error);
  changed.upcoming.push_back(c.snapshot);
  CHECK_THROWS_WITH(Centers(path, true, changed, 2, {}, "exe", "input"),
                    "Centers checkpoint: requires a single Margin Render, "
                    "Regenerate, side 32, one writer");
  for (size_t i = 0; i < 2; ++i) {
    auto tile = fresh();
    ++tile.generation;
    CHECK_THROWS_WITH(reader.restore(tile, i, i),
                      "Centers checkpoint: stale restore");
    --tile.generation;
    CHECK_THROWS_WITH(reader.restore(tile, i, 1 - i),
                      "Centers checkpoint: stale restore");
    reader.restore(tile, i, i);
    CHECK(tile.next == Kind::Publish);
    CHECK_THROWS_WITH(reader.restore(tile, i, i),
                      "Centers checkpoint: stale restore");
    CHECK_THROWS_WITH(
        tile.live->authorize(
            Message{c, c.generation, 0, i, 0, 0, Kind::Centers}, i),
        "Invalid analytic frame transaction");
    for (auto key : c.layout().owned(i)) {
      const auto& r = tile.live->records.at(key);
      CHECK(r.state == Record::State::Complete);
      CHECK(r.work.queries == key);
      CHECK(std::bit_cast<uint64_t>(r.fields[2]) == 1ULL << 63);
      CHECK(std::bit_cast<uint64_t>(r.fields[14]) == 0x7ff8000000001234ULL);
    }
  }
  Centers interrupted(root / "partial", false, c, 2, {}, "exe", "input");
  CHECK_THROWS_WITH(interrupted.publish(barrier),
                    "Centers checkpoint: missing shard");
  CHECK_FALSE(fs::exists(root / "partial" / "manifest"));
  CHECK_NOTHROW(open());
  const auto original = read_bytes(shard);
  const auto committed = read_bytes(manifest);
  for (size_t owner = 0; owner < 2; ++owner) {
    const auto file = path / ("owner-" + std::to_string(owner));
    const auto saved = read_bytes(file);
    replace_bytes(file,
                  read_bytes(path / ("owner-" + std::to_string(1 - owner))));
    CHECK_THROWS_WITH(open(), identity_error);
    replace_bytes(file, saved);
    CHECK_NOTHROW(open());
  }
  replace_bytes(manifest, committed.substr(0, 16));
  CHECK_THROWS_WITH(open(), identity_error);
  auto bad = committed;
  bad.replace(bad.find("Centers"), 7, "Rays   ");
  replace_bytes(manifest, bad);
  CHECK_THROWS_WITH(open(), identity_error);
  replace_bytes(manifest, committed);
  fs::remove(shard);
  CHECK_THROWS_WITH(open(), "Centers checkpoint: missing shard");
  replace_bytes(shard, original.substr(0, original.size() - 1));
  CHECK_THROWS_WITH(open(), identity_error);
  bad = original;
  bad[bad.size() - 88] ^= 1;
  replace_bytes(shard, bad);
  CHECK_THROWS_WITH(open(), identity_error);
  const auto data = original.size() - 64 - 200 * c.layout().owned(0).size();
  for (bool duplicate : {false, true}) {
    auto bytes = original.substr(0, original.size() - 64);
    if (duplicate)
      bytes.replace(data + 200, 8, bytes.substr(data, 8));
    else
      bytes.erase(data, 200);
    auto hash = seal(bytes);
    replace_bytes(shard, bytes + hash);
    auto updated = committed;
    updated.replace(updated.find(original.substr(original.size() - 64)), 64,
                    hash);
    replace_bytes(manifest, updated);
    CHECK_THROWS_WITH(open(),
                      "Centers checkpoint: wrong center ID or attempt count");
  }
  replace_bytes(shard, original);
  replace_bytes(manifest, committed);
  CHECK_NOTHROW(open());
  fs::remove_all(root);
}

namespace {
void deadline_checks() {
  using D = checkpoint::Deadline;
  using A = D::Action;
  using G = D::Gate;
  using S = D::Source;
  // 10 reserve, 12 centers, 3 parent, 4 selection, 30 ordinary,
  // 5 child, 50 image. Independent elapsed-time injections at each join.
  constexpr D::Seconds spec{120, 10, 12, 3, 4, 30, 5, 50};
  for (const double delta : {-0.01, 0., 0.01}) {
    const auto run = [&](G gate, double elapsed, S source = S::Fresh) {
      D policy(spec, source, 7);
      for (auto step : {G::Start, G::Centers, G::Selected, G::Rays}) {
        if (step == gate)
          return policy.decide(step, 7, elapsed + delta);
        CHECK(policy.decide(step, 7, 0.) == A::Proceed);
      }
      throw std::logic_error("bad test");
    };
    CHECK(run(G::Start, 95) == (delta > 0 ? A::Refuse : A::Proceed));
    CHECK(run(G::Start, 59, S::Centers) ==
          (delta > 0 ? A::Refuse : A::Proceed));
    CHECK(run(G::Start, 14, S::Rays) == (delta > 0 ? A::Refuse : A::Proceed));
    CHECK(run(G::Centers, 71) == (delta > 0 ? A::StopCenters : A::Proceed));
    CHECK(run(G::Selected, 75) == (delta > 0 ? A::StopCenters : A::Proceed));
    CHECK(run(G::Rays, 60) == (delta > 0 ? A::StopRays : A::Proceed));
    CHECK(run(G::Rays, 105) == (delta > 0 ? A::LostRays : A::StopRays));
    CHECK(run(G::Rays, 60, S::Rays) == (delta > 0 ? A::Refuse : A::Proceed));
  }
  D policy(spec, S::Fresh, 7);
  CHECK_THROWS_WITH(policy.decide(G::Start, 6, 0.), "Stale deadline decision");
  CHECK(policy.decide(G::Start, 7, 1.) == A::Proceed);
  CHECK_THROWS_WITH(policy.decide(G::Start, 7, 1.), "Stale deadline decision");
  CHECK_THROWS_WITH(policy.decide(G::Centers, 7, 0.),
                    "Stale deadline decision");
  CHECK(policy.decide(G::Centers, 7, 121.) == A::StopCenters);
  CHECK_THROWS_WITH(policy.decide(G::Selected, 7, 112.),
                    "Stale deadline decision");
  D restart(spec, S::Centers, 7);
  CHECK(restart.decide(G::Start, 7, 1.) == A::Proceed);
  CHECK(restart.decide(G::Centers, 7, 90.) == A::Refuse);
  CHECK_THROWS_WITH(restart.decide(G::Centers, 7, 91.),
                    "Stale deadline decision");
  CHECK_THROWS_WITH(
      D::parse("{WallclockHours: 1}"),
      Catch::Matchers::ContainsSubstring("You did not specify the options"));
  for (const auto value :
       {0., -1., 4294967296., std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::quiet_NaN()}) {
    auto invalid = spec;
    invalid[2] = value;
    CHECK_THROWS_WITH(D(invalid, S::Fresh, 1),
                      "Expected finite positive deadline times");
  }
}
}  // namespace

namespace {
void rays_checkpoint(size_t numerator) {
  const auto c = fixture(numerator);
  const auto target = c.direct.limit(c.keys());
  const auto plan = FramePlan::read(c);
  const auto layout = c.layout();
  const auto cells = layout.cells();
  REQUIRE(c.keys() < 8 * cells);
  const fs::path root = "rays-" + std::to_string(numerator);
  Centers writer(root, false, c, 2, {}, "exe", "input", true);
  const auto open = [&]() {
    return Centers(root, true, c, 2, {}, "exe", "input", true);
  };
  Controller barrier;
  barrier.stage = Kind::Centers;
  barrier.owners = {0, 1};
  barrier.slots = {2, 2};
  barrier.seen = {1, 1};
  barrier.completed = 2;
  barrier.generation = c.generation;
  for (size_t t = 0; t < 2; ++t) {
    TileState tile;
    tile.next = Kind::Publish;
    tile.generation = c.generation;
    tile.live = std::make_shared<LiveFrame>(plan);
    for (auto key : layout.owned(t)) {
      auto& record = tile.live->records[key];
      record.begin();
      std::vector<double> fields(21);
      fields[0] = fields[1] = fields[20] = 3.;
      record.commit(std::move(fields), {1, 1, 0});
    }
    writer.save(tile, t, t);
  }
  writer.publish(barrier);
  const auto parent = [&]() {
    return Centers(root, true, c, 2, {}, "exe", "input");
  };
  CHECK_NOTHROW(parent());
  CHECK_THROWS_WITH(open(), "Centers checkpoint: missing Rays manifest");
  // A timed Centers restart reads its parent and writes a new Rays child.
  auto resumed = parent();
  resumed.prepare_child();
  CHECK(resumed.restarting());
  CHECK_FALSE(resumed.restoring_rays());
  auto& producer = numerator == 1 ? resumed : writer;
  Round round{c.frame, c.generation, c.keys(), target};
  round.digit = round.prefix.size();
  const Score equal{false, 1., 0.};
  // q=1 is a hole. All present scores tie, so the last included q is K.
  if (target && target < c.keys())
    round.prefix = priority(equal, target);
  std::array<std::vector<Score>, 2> scores{};
  auto prepare = [&](size_t t) {
    TileState tile;
    tile.next = Kind::Rays;
    tile.generation = c.generation;
    tile.live = std::make_shared<LiveFrame>(plan);
    const auto owned = layout.owned(t);
    tile.live->completed_centers = owned.size();
    auto& local = scores[t];
    local.clear();
    for (auto key : owned)
      for (size_t q = 8 * key; q < 8 * key + 8; ++q)
        local.push_back(q != 1 && q <= c.keys() ? equal : Score{});
    scan(round, layout, t, local, tile.live->mask);
    return tile;
  };
  barrier.stage = Kind::Rays;
  barrier.selected_target = target;
  barrier.choices.resize(cells);
  for (size_t t = 0; t < 2; ++t) {
    auto tile = prepare(t);
    const auto& mask = *tile.live->mask;
    CHECK_THROWS_WITH(producer.save_rays(tile, t, t),
                      "Centers checkpoint: owner not at Rays join");
    producer.bind_selection(t, round, scores[t], mask);
    CHECK_THROWS_WITH(producer.bind_selection(t, round, scores[t], mask),
                      "Centers checkpoint: stale selection");
    for (size_t i = 0; i < mask.bytes().size(); ++i) {
      const auto key = mask.center_at(i);
      barrier.choices[key] = mask.bytes()[i];
      for (size_t q = 8 * key; q < 8 * key + 8; ++q) {
        if (!mask.selected(q))
          continue;
        auto& r = tile.live->records[cells + q];
        r.begin();
        r.commit({3., 1., -0., 0., 0.}, {q, 1, 0});
        ++barrier.committed;
      }
    }
    tile.next = Kind::Correct;
    producer.save_rays(tile, t, t);
  }
  REQUIRE(barrier.committed == target);
  barrier.slots[0] = 0;
  CHECK_THROWS_WITH(producer.finish_rays(barrier),
                    "Centers checkpoint: Rays barrier not drained");
  CHECK_FALSE(fs::exists(root / "rays-manifest"));
  CHECK_NOTHROW(parent());
  barrier.slots[0] = 2;
  CHECK_THROWS_AS(parent().prepare_child(), std::runtime_error);
  CHECK_NOTHROW(parent());
  producer.finish_rays(barrier);
  CHECK_THROWS_AS(parent().prepare_child(), std::runtime_error);
  CHECK_THROWS_WITH(
      Centers(root, true, fixture(numerator, false), 2, {}, "exe", "input",
              true),
      "Centers checkpoint: wrong identity, stage, layout or checksum");
  auto reader = open();
  CHECK(reader.restoring_rays());
  CHECK_THROWS_WITH(reader.finish_rays(barrier),
                    "Centers checkpoint: missing Rays restore");
  for (size_t t = 0; t < 2; ++t) {
    auto tile = prepare(t);
    const auto& mask = *tile.live->mask;
    CHECK_THROWS_WITH(reader.restore_rays(tile, t, t),
                      "Centers checkpoint: stale Rays restore");
    reader.bind_selection(t, round, scores[t], mask);
    CHECK_THROWS_WITH(reader.restore_rays(tile, t, 1 - t),
                      "Centers checkpoint: stale Rays restore");
    ++tile.generation;
    CHECK_THROWS_WITH(reader.restore_rays(tile, t, t),
                      "Centers checkpoint: stale Rays restore");
    --tile.generation;
    reader.restore_rays(tile, t, t);
    CHECK(tile.next == Kind::Correct);
    auto repeated = prepare(t);
    CHECK_THROWS_WITH(reader.restore_rays(repeated, t, t),
                      "Centers checkpoint: stale Rays restore");
    if (mask.count() > 0) {
      CHECK_THROWS_WITH(
          tile.live->authorize(Message{c, c.generation, 0, t, 0, 0, Kind::Rays},
                               t),
          "Invalid analytic frame transaction");
    }
    CHECK_THROWS_WITH(reader.restore_rays(tile, t, t),
                      "Centers checkpoint: stale Rays restore");
    CHECK(tile.live->records.size() == mask.count());
    for (const auto& [id, r] : tile.live->records) {
      CHECK(r.work.queries == id - cells);
      CHECK(std::bit_cast<uint64_t>(r.fields[2]) == 1ULL << 63);
    }
  }
  reader.finish_rays(barrier);
  barrier.choices[0] ^= 1;
  CHECK_THROWS_WITH(reader.finish_rays(barrier),
                    "Centers checkpoint: changed Choices");

  if (numerator == 1) {
    const auto index = root / "rays-manifest";
    const auto shard = root / "ray-0";
    const auto original = read_bytes(shard);
    const auto committed = read_bytes(index);
    // The final aggregate digest must match the per-owner masks even
    // when all individual receipts and answer checksums are intact.
    auto wrong_choices = committed;
    wrong_choices[wrong_choices.size() - 2] ^= 1;
    replace_bytes(index, wrong_choices);
    CHECK_THROWS_WITH(open(), "Centers checkpoint: changed Choices");
    CHECK_NOTHROW(parent());
    replace_bytes(index, committed);
    CHECK_NOTHROW(open());
    const auto old_hash = original.substr(original.size() - 64);
    REQUIRE(old_hash.size() == 64);
    auto tile = prepare(0);
    const auto& mask = *tile.live->mask;
    const auto data = original.size() - 64 - 72 * mask.count();
    REQUIRE(mask.count() >= 2);
    auto reseal = [&](std::string bytes) {
      bytes.resize(bytes.size() - 64);
      const auto hash = seal(bytes);
      replace_bytes(shard, bytes + hash);
      auto updated = committed;
      updated.replace(updated.find(old_hash), 64, hash);
      replace_bytes(index, updated);
    };
    for (auto id :
         {cells + 1, cells + 2, cells + 8 * size_t{32}, cells + 8 * cells}) {
      auto bytes = original;
      bytes.replace(data, 8, std::bit_cast<std::array<char, 8>>(id).data(), 8);
      reseal(bytes);
      CHECK_THROWS_WITH(open(),
                        "Centers checkpoint: wrong ordinary ID or attempt");
    }
    auto bytes = original;
    bytes.replace(data + 72, 72, original.substr(data, 72));
    reseal(bytes);
    CHECK_THROWS_WITH(open(),
                      "Centers checkpoint: wrong ordinary ID or attempt");
    bytes = original;
    bytes.erase(data, 72);
    reseal(bytes);
    CHECK_THROWS_WITH(open(),
                      "Centers checkpoint: wrong ordinary ID or attempt");
    bytes = original;
    bytes.insert(data, 72, 'x');
    reseal(bytes);
    CHECK_THROWS_WITH(open(),
                      "Centers checkpoint: wrong ordinary ID or attempt");
    bytes = original;
    bytes[data + 39] = 0x7f;
    reseal(bytes);
    CHECK_THROWS_WITH(open(), "Centers checkpoint: invalid ordinary terminal");
    const auto first = data - mask.bytes().size();
    bytes = original;
    bytes[first] ^= 3;
    reseal(bytes);
    CHECK_THROWS_WITH(open(),
                      "Centers checkpoint: wrong ordinary ID or attempt");
    for (auto offset : {first - 64, first - 89}) {
      bytes = original;
      bytes[offset] ^= 1;
      reseal(bytes);
      auto invalid = open();
      CHECK_THROWS_WITH(invalid.bind_selection(0, round, scores[0], mask),
                        "Centers checkpoint: changed ordinary selection");
    }
    replace_bytes(index, committed);
    replace_bytes(shard, original.substr(0, data));
    CHECK_THROWS_WITH(open(), "Centers checkpoint: truncated Rays shard");
    fs::remove(shard);
    CHECK_THROWS_WITH(open(), "Centers checkpoint: missing Rays shard");
    replace_bytes(shard, original);
    bytes = committed;
    bytes[bytes.find("Rays")] = 'X';
    replace_bytes(index, bytes);
    CHECK_THROWS_AS(open(), std::runtime_error);
    bytes = committed;
    bytes[bytes.find('\n') + 1] ^= 1;
    replace_bytes(index, bytes);
    CHECK_THROWS_AS(open(), std::runtime_error);
    CHECK_NOTHROW(parent());
    replace_bytes(index, committed);
    fs::rename(root / "manifest", root / "hidden");
    CHECK_THROWS_WITH(open(), "Centers checkpoint: missing manifest");
    fs::rename(root / "hidden", root / "manifest");
    CHECK_NOTHROW(open());
  }
  fs::remove_all(root);
}
}  // namespace

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.RaysCheckpoint",
                  "[Unit][Parallel]") {
  deadline_checks();
  const auto parsed = checkpoint::Deadline::parse(
      "{WallclockHours: 0.5, ReserveSeconds: 10, CentersSeconds: 12,"
      " ParentSeconds: 3, SelectionSeconds: 4, RaysSeconds: 30,"
      " ChildSeconds: 5, ImageSeconds: 50}");
  CHECK(parsed[0] == 1800.);
  CHECK(parsed[7] == 50.);
  for (size_t numerator : {0ul, 1ul, 10ul})
    rays_checkpoint(numerator);
}
