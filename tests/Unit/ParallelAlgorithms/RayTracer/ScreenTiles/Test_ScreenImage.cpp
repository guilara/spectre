// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenImage.hpp"
#include "WriterFixture.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <limits>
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
  if (mode == "write") {
    example(root);
  } else if (mode == "next") {
    stream(root, base + 2);
  } else if (mode == "read") {
    stream(root);
  } else if (mode == "repack" && argc == 4) {
    const auto p = read(root);
    expect(p.nodes == 1 && p.image.channels.size() == 8);
    begin(argv[3], p);
    PackWriter pack(argv[3], p, 0);
    Id tiles = 0;
    read(root, [&](const Rectangle& r, const Rectangle&, const Tile& t) {
      auto expected = rectangle(p, tiles);
      expect(expected.x == r.x && expected.y == r.y);
      for (size_t i = 0; i < t.omega.size(); ++i) {
        for (size_t j = 0; j < 8; ++j) {
          double v = t.means[i * 8 + j];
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
