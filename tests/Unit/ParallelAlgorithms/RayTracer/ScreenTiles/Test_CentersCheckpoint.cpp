// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <openssl/evp.h>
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

Config fixture() {
  Options::Parser<tmpl::list<screen_tiles::OptionTags::ScreenTiles>> parser{
      "Test"};
  parser.parse(R"(ScreenTiles:
  Task: Render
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
  Output: {Directory: images, Run: demo, Camera: front, Sequence: still}
)");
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
  auto changed = c;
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
