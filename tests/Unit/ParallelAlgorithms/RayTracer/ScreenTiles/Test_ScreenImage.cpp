// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <algorithm>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ColoredCheckerboard.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"
#include "WriterFixture.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>

namespace {
using namespace screen_tiles::writer_fixture;
using namespace screen_tiles::image;
namespace fs = std::filesystem;
void expect(bool ok) {
  if (!ok) {
    throw std::runtime_error("Screen image test failed");
  }
}
template <class F>
void fails(F operation) {
  try {
    operation();
  } catch (const std::exception&) {
    return;
  }
  throw std::runtime_error("Expected screen image rejection");
}
void stream(const fs::path& root, Id generation = base + 1) {
  Id n = 0;
  const auto plan =
      read(root, [&](const auto& r, const auto& window, const Tile& t) {
        expect(r.width == window.width);
        for (size_t i = 0; i < t.omega.size(); ++i) {
          const auto u = t.unknown[i];
          const double v = t.means[i * (t.means.size() / t.omega.size())];
          const auto m = strict_mean(v, u);
          const auto f = flux(t.omega[i], v, u);
          if (u == 0.) {
            expect(std::bit_cast<Id>(m) == std::bit_cast<Id>(v));
            expect(std::bit_cast<Id>(f) == std::bit_cast<Id>(v * 0x1p-20));
          } else {
            expect(std::isnan(m) && std::isnan(f));
          }
          ++n;
        }
      });
  expect(n == 65 * 33 && plan.image.frame == base &&
         plan.generation == generation &&
         plan.image.choices == std::vector<uint8_t>{129, 4});
}
void example(const fs::path& root) {
  auto p = fixture(32, 1, base);
  auto q = fixture(7, 3, base + 1);
  const auto left = root / "left";
  const auto right = root / "right";
  begin(left, p);
  begin(right, q);
  fails([&] { begin(left, p); });
  fails([&] { PackWriter empty(left, p, 2); });
  PackWriter a(left, p, 0), b(left, p, 1), c(right, q, 0), d(right, q, 1);
  for (Id i = q.owners.size(); i > 0; --i) {
    const Id id = i - 1;
    if (id < p.owners.size()) {
      (p.owners[id] == 0 ? a : b)
          .submit(p.generation, p.attempt, id, pixels(p, id));
    }
    (q.owners[id] == 0 ? c : d)
        .submit(q.generation, q.attempt, id, pixels(q, id));
  }
  fails([&] { read(left); });
  auto first = a.finish();
  fails([&] { PackWriter conflict(left, p, 0); });
  fails([&] { a.finish(); });
  auto second = b.finish();
  fails([&] { publish(left, p, {first, first}); });
  publish(left, p, {second, first});
  fails([&] { publish(left, p, {second, first}); });
  publish(right, q, {c.finish(), d.finish()});
  stream(left);
  stream(right);
  Id visited = 0;
  read(
      left,
      [&](const auto&, const Rectangle& w, const Tile&) {
        visited += w.width * w.height;
      },
      Rectangle{63, 31, std::numeric_limits<Id>::max(), 100}, Integrity::Quick);
  expect(visited == 4);
  fails([&] { read(left, {}, Rectangle{65, 0, 1, 1}); });
  auto bad = p;
  {
    auto limits = p;
    auto& image = limits.image;
    image.visible_keys = max_visible_keys;
    image.exterior_keys = max_exterior_keys;
    image.choices.resize((max_visible_keys + max_exterior_keys) / 8);
    image.choices.back() = 128;
    validate(limits);
    ++image.visible_keys;
    fails([&] { validate(limits); });
    --image.visible_keys;
    ++image.exterior_keys;
    fails([&] { validate(limits); });
  }
  bad.image.selection = "none";
  bad.image.choices.clear();
  fails([&] { validate(bad); });
  bad.image.visible_keys = bad.image.exterior_keys = 0;
  validate(bad);
  bad = p;
  bad.image.channels[0].name = "";
  fails([&] { validate(bad); });
  bad = p;
  bad.image.proper_time.reset();
  fails([&] { validate(bad); });
  bad = p;
  bad.image.channels[0].unit = "sr";
  fails([&] { validate(bad); });
  bad = p;
  bad.image.choices.back() = 128;
  fails([&] { validate(bad); });
  bad = p;
  bad.image.width = std::numeric_limits<Id>::max();
  fails([&] { validate(bad); });
  auto t = pixels(p, 0);
  t.causes[0] = 16;
  fails([&] { validate(p.image, t, 1024); });
  t = pixels(p, 0);
  t.means[0] = std::numeric_limits<double>::quiet_NaN();
  fails([&] { validate(p.image, t, 1024); });
  auto legacy = p;
  auto& old = legacy.image;
  old.channels.clear();
  old.legacy = "grouped-v2:example";
  old.choices.clear();
  old.visible_keys = old.exterior_keys = 0;
  old.width = old.height = 1;
  old.selection = "unavailable";
  legacy.owners = {0};
  for (const auto* name : {"white", "dirR", "dirG", "dirB", "checker", "bandR",
                           "bandG", "bandB"}) {
    old.channels.push_back({name, "model", "diffuse", "diagnostic"});
  }
  begin(root / "legacy", legacy);
  PackWriter diagnostic(root / "legacy", legacy, 0);
  Tile data{
      {.25}, {0.}, {-0., -2., 0., 0., 0., 0., 0., 0.}, {0., 1., 0., 0.}, {512}};
  diagnostic.submit(legacy.generation, legacy.attempt, 0, data);
  publish(root / "legacy", legacy, {diagnostic.finish()});
  expect(read(root / "legacy").image.choices.empty());
  data.assessment[0] = 1.;
  fails([&] { validate(old, data, 1); });
  for (Id mode = 0; mode < 5; ++mode) {
    p.attempt = mode + 1;
    begin(left, p);
    PackWriter w(left, p, 1);
    if (mode == 0) {
      fails([&] { w.submit(p.generation, base, 0, pixels(p, 0)); });
    }
    if (mode == 1) {
      fails([&] { w.submit(0, p.attempt, 0, pixels(p, 0)); });
    }
    if (mode == 2) {
      w.submit(p.generation, p.attempt, 0, pixels(p, 0));
      fails([&] { w.submit(p.generation, p.attempt, 0, pixels(p, 0)); });
    }
    if (mode == 3) {
      fails([&] { w.submit(p.generation, p.attempt, 1, pixels(p, 1)); });
    }
    if (mode == 4) {
      fails([&] { publish(left, p, {first}); });
    }
    fails([&] { w.finish(); });
  }
  expect(read(left).attempt == base);
}
// Small, equal-tiling regression frames only. Decode both through the full
// reader. Key by position so pack ownership and traversal order do not matter.
void compare(const fs::path& before, const fs::path& after) {
  std::map<std::pair<Id, Id>, Tile> tiles;
  const auto first =
      read(before, [&](const auto& r, const auto&, const Tile& t) {
        expect(tiles.emplace(std::pair{r.x, r.y}, t).second);
      });
  const auto equal = [](const auto& a, const auto& b) {
    return a.size() == b.size() &&
           (a.empty() ||
            std::memcmp(a.data(), b.data(), a.size() * sizeof(a[0])) == 0);
  };
  const auto second = read(after, [&](const auto& r, const auto&,
                                      const Tile& t) {
    const auto it = tiles.find({r.x, r.y});
    expect(it != tiles.end());
    const auto& original = it->second;
    if (!equal(original.omega, t.omega) ||
        !equal(original.unknown, t.unknown) ||
        !equal(original.causes, t.causes) || !equal(original.means, t.means) ||
        !equal(original.assessment, t.assessment)) {
      throw std::runtime_error("Decoded image arrays differ at " +
                               std::to_string(r.x) + "," + std::to_string(r.y));
    }
    tiles.erase(it);
  });
  const auto& a = first.image;
  const auto& b = second.image;
  expect(tiles.empty() && first.side == second.side && a.width == b.width &&
         a.height == b.height && a.choices == b.choices && a.run == b.run &&
         a.sequence == b.sequence && a.camera == b.camera &&
         a.frame == b.frame && a.exposure == b.exposure && a.pass == b.pass);
  expect(a.channels.size() == b.channels.size());
  for (size_t i = 0; i < a.channels.size(); ++i)
    expect(a.channels[i].name == b.channels[i].name);
  std::puts("Image identity, choices and decoded pixel arrays match");
}

void paths(const fs::path& root) {
  auto p = fixture(7, 1, 7);
  auto& a = p.image;
  a.camera = "front";
  a.frame = 0;
  expect(manifest_path("images", a) == "images/front/frame-000000/frame.h5");
  a.frame = 1;
  expect(manifest_path(root, a) == root / "front/frame-000001/frame.h5");
  a.frame = base;
  const auto file = root / "front/frame-9007199254741009/frame.h5";
  expect(manifest_path(root, a) == file);
  a.pass = "raw";
  expect(manifest_path(root, a) ==
         file.parent_path() / "exposure-instant/pass-raw/frame.h5");
  a.exposure = "a/b";
  expect(manifest_path(root, a) ==
         file.parent_path() / "exposure-a%2Fb/pass-raw/frame.h5");
  a.pass = "corrected";
  expect(manifest_path(root, a) ==
         file.parent_path() / "exposure-a%2Fb/pass-corrected/frame.h5");
  a.exposure = "instant";
  a.camera = "/../.%2F\\_A-9\xc3\xa9";
  expect(manifest_path(root, a).parent_path().parent_path() ==
         root / "%2F%2E%2E%2F%2E%252F%5C_A-9%C3%A9");
  fails([&] { validate(p); });  // Image 1.0 text still requires ASCII.
  for (const auto& bad : {std::string{}, std::string("x\0y", 3),
                          std::string(86, '.'), std::string(256, 'x')}) {
    a.camera = bad;
    fails([&] { manifest_path(root, a); });
  }
  a.camera = "front";
  auto long_root = root;
  for (int i = 0; i < 45; ++i)
    long_root /= std::string(100, 'x');
  fails([&] { manifest_path(long_root, a); });

  // Independently encoded layout of the same six identifiers.
  const auto old =
      root /
      "run-74657374/camera-66726f6e74/sequence-70616972/"
      "frame-9007199254741009/exposure-696e7374616e74/pass-636f72726563746564";
  expect(!published_path(root, a));
  fs::create_directories(old / "attempt-2");
  fails([&] { check_destination(root, a, 2); });
  fails([&] { find_manifest(root, a); });
  check_destination(root, a, p.attempt);
  const auto dir = file.parent_path();
  begin(dir, p);
  fails([&] { check_destination(root, a, p.attempt); });
  PackWriter left(dir, p, 0), right(dir, p, 1);
  for (Id i = 0; i < p.owners.size(); ++i) {
    (p.owners[i] == 0 ? left : right)
        .submit(p.generation, p.attempt, i, pixels(p, i));
  }
  const std::vector<Receipt> receipts{left.finish(), right.finish()};
  publish(dir, p, receipts);
  expect(fs::equivalent(file, dir / "attempt-7/pending.h5"));
  expect(published_path(root, a) == file);
  auto actual = read(file);
  expect(same_plan(p, actual));
  ++actual.generation;
  expect(!same_plan(p, actual));
  --actual.generation;
  actual.image.model += "-other";
  expect(!same_plan(p, actual));
  fails([&] { publish(dir, p, receipts); });
  expect(find_manifest(root, a) == file);
  stream(file);
  for (auto field : {&Image::run, &Image::sequence}) {
    auto conflict = a;
    conflict.*field += "-other";
    fails([&] { check_destination(root, conflict, 8); });
    fails([&] { find_manifest(root, conflict); });
  }
  fs::copy(dir, old, fs::copy_options::recursive);
  fails([&] { find_manifest(root, a); });
  fs::rename(dir, root / "saved");
  expect(find_manifest(root, a) == old / "frame.h5");
  fails([&] { check_destination(root, a, 8); });
  stream(old / "frame.h5");
  fs::create_directory_symlink(root / "saved", dir);
  fails([&] { find_manifest(root, a); });
  fails([&] { check_destination(root, a, 8); });
}
void competitor(const fs::path& root, Id attempt) {
  auto p = fixture(7, 1, attempt);
  begin(root, p);
  PackWriter a(root, p, 0), b(root, p, 1);
  for (Id i = 0; i < p.owners.size(); ++i) {
    (p.owners[i] == 0 ? a : b).submit(p.generation, p.attempt, i, pixels(p, i));
  }
  publish(root, p, {a.finish(), b.finish()});
}
}  // namespace
int main(int argc, char** argv) try {
  expect(argc >= 3);
  const std::string mode = argv[1];
  const fs::path root = argv[2];
  if (mode == "compare" && argc == 4) {
    compare(root, argv[3]);
  } else if (mode == "republish" && argc == 4) {
    // Replay small verified test frames without a solver.
    const auto plan = read(root);
    const fs::path dest = argv[3];
    begin(dest, plan);
    std::vector<Receipt> receipts;
    for (Id node = 0; node < plan.nodes; ++node) {
      if (std::find(plan.owners.begin(), plan.owners.end(), node) ==
          plan.owners.end())
        continue;
      PackWriter writer(dest, plan, node);
      read(root, [&](const auto& r, const auto&, const Tile& data) {
        const auto across = (plan.image.width + plan.side - 1) / plan.side;
        const auto tile = r.x / plan.side + across * (r.y / plan.side);
        if (plan.owners.at(tile) == node)
          writer.submit(plan.generation, plan.attempt, tile, data);
      });
      receipts.push_back(writer.finish());
    }
    publish(dest, plan, receipts);
    compare(root, dest);
  } else if (mode == "paths") {
    paths(root);
  } else if (mode == "swatches") {
    std::ifstream in(root);
    size_t count = 0;
    std::array<double, 3> n{};
    while (in >> n[0] >> n[1] >> n[2]) {
      const auto rgb = screen_tiles::colored_checkerboard(n);
      for (auto value : rgb) {
        double expected = 0.;
        expect(bool(in >> expected));
        if (!(std::abs(value - expected) < 1.e-14))
          throw std::runtime_error("Swatch mismatch at row " +
                                   std::to_string(count));
      }
      ++count;
    }
    expect(in.eof() && count > 0);
    std::printf("Verified %zu reference colors\n", count);
  } else if (mode == "channels") {
    const auto plan = read(root);
    for (const auto& ch : plan.image.channels)
      std::puts(ch.name.c_str());
  } else if (mode == "verify") {
    const auto plan = read(root);
    std::printf("Verified frame %llu, attempt %llu, %zu tiles\n",
                static_cast<unsigned long long>(plan.image.frame),
                static_cast<unsigned long long>(plan.attempt),
                plan.owners.size());
  } else if (mode == "write") {
    example(root);
  } else if (mode == "next") {
    stream(root, base + 2);
  } else if (mode == "read") {
    stream(root);
  } else if (mode == "repack" && argc == 4) {
    const auto p = read(root);
    expect(p.nodes == 1 && !p.image.legacy.empty());
    begin(argv[3], p);
    PackWriter pack(argv[3], p, 0);
    Id tiles = 0;
    read(root, [&](const Rectangle& r, const Rectangle&, const Tile& t) {
      auto expected = rectangle(p, tiles);
      expect(expected.x == r.x && expected.y == r.y);
      for (size_t i = 0; i < t.omega.size(); ++i) {
        for (size_t j = 0; j < p.image.channels.size(); ++j) {
          double v = t.means[i * p.image.channels.size() + j];
          double value = flux(t.omega[i], v, t.unknown[i]);
          expect(t.unknown[i] > 0. ? std::isnan(value)
                                   : value == v * t.omega[i]);
        }
      }
      pack.submit(p.generation, p.attempt, tiles++, t);
    });
    expect(tiles == p.owners.size());
    publish(argv[3], p, {pack.finish()});
  } else if (mode == "quick") {
    read(root, {}, Rectangle{0, 0, 1, 1}, Integrity::Quick);
  } else if (mode == "race" && argc == 4) {
    competitor(root, std::stoull(argv[3]));
  } else {
    return 1;
  }
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "%s\n", e.what());
  return 2;
}
