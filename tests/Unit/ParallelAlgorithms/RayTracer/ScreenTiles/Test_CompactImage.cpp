// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <bit>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CompactImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.CompactImage",
                  "[Unit][Parallel]") {
  namespace ci = screen_tiles::compact_image;
  CHECK(ci::plan(513, 385, 32, 2).tiles == 221);
  using namespace screen_tiles;
  namespace fs = std::filesystem;
  const auto large = ci::plan(513, 385, 32, 2);
  CHECK(large.disk == 512 + 96 * 221 + 112 * 513 * 385);
  CHECK(large.slot == 65536 + 96 + 112 * 1024);
  CHECK(large.memory == 2 * large.slot + 221 * 8 * 36 * 36);
  CHECK_THROWS_AS(ci::plan(std::numeric_limits<size_t>::max(), 2, 32, 2),
                  std::runtime_error);
  CHECK_THROWS_AS(ci::plan(4, 2, 0, 1), std::runtime_error);
  CHECK_THROWS_AS(ci::plan(4, 2, 129, 1), std::runtime_error);
  CHECK_THROWS_AS(ci::plan(4, 2, 1, 0), std::runtime_error);
  PhysicalFrame f{};
  f.width = 4;
  f.height = 2;
  f.event.position = {10., 0., 0.};
  orient(f, {0., 1., 0.}, {0., 0., 1.}, {});
  Config c{4, 2,   2, f.decision(0), 718643, 1, 113,
           0, 512, 0, 536870912,     6,      1, 0};
  c.direct = DirectBudget::parse("CountV1 Absolute 0");
  c.snapshot.frame = std::make_shared<const PhysicalFrame>(f);
  c.snapshot.operation = Operation::Synthetic;
  auto large_frame = f;
  large_frame.width = 514;
  large_frame.height = 385;
  auto above = c;
  above.width = large_frame.width;
  above.height = large_frame.height;
  above.side = 32;
  above.frame = large_frame.decision(0);
  above.capacity = 2147483648;
  above.snapshot.frame = std::make_shared<const PhysicalFrame>(large_frame);
  CHECK_THROWS_WITH(above.validate(2, true), Catch::Matchers::ContainsSubstring(
                                                 "verification or tile limit"));
  above.snapshot.compact = true;
  CHECK(above.validate(2, true) < above.capacity);
  auto legacy = c;
  c.snapshot.compact = true;
  CHECK(serialize_and_deserialize(c) == c);
  CHECK_FALSE(c == legacy);
  const auto cost = c.validate(2, true);
  CHECK(cost == legacy.validate(2, true) + ci::plan(4, 2, 2, 2).memory);
  c.capacity = cost - 1;
  CHECK_THROWS_AS(c.validate(2, true), std::invalid_argument);
  ++c.capacity;
  CHECK(c.validate(2, true) == cost);
  ci::Pixel p{};
  p.omega = .25;
  p.preview_zero[0] = -0.;
  p.preview_zero[1] = -2.;
  p.intensity = p.preview_zero;
  p.flux[0] = -0.;
  p.flux[1] = -.5;
  const ci::Fractions black{0., 1., 0., 0.};
  const ci::Fractions crossing{1., 0., 0., 0.};
  const fs::path dir = "compact_718643";
  REQUIRE_FALSE(fs::exists(dir));
  auto bad = c;
  bad.snapshot.operation = Operation::Replay;
  CHECK_THROWS_AS(bad.validate(2, true), std::invalid_argument);
  CHECK_THROWS_AS(ci::begin(legacy), std::runtime_error);
  ci::begin(c);
  CHECK_THROWS_AS(ci::begin(c), std::runtime_error);
  CHECK_THROWS_AS(ci::Shard(c, 2), std::runtime_error);
  ci::Shard a(c, 0);
  CHECK_THROWS_AS(a.append(1, p, crossing), std::runtime_error);
  CHECK_THROWS_AS(a.append(0, p, {}), std::runtime_error);
  auto wrong = p;
  wrong.flux[0] = +0.;
  CHECK_THROWS_AS(a.append(0, wrong, crossing), std::runtime_error);
  CHECK_THROWS_AS(a.close(), std::runtime_error);
  for (auto j : {0UL, 1UL, 4UL, 5UL})
    a.append(j, p, crossing);
  a.close();
  CHECK_THROWS_AS(a.close(), std::runtime_error);
  CHECK_THROWS_AS(ci::publish(c), std::runtime_error);
  CHECK_FALSE(fs::exists(dir / "manifest"));
  fs::copy_file(dir / "0.sti", dir / "1.sti");
  CHECK_THROWS_AS(ci::publish(c), std::runtime_error);
  ci::Shard b(c, 1);
  for (auto j : {2UL, 3UL, 6UL, 7UL}) {
    ci::Pixel zero{};
    zero.omega = 1.;
    if (j > 3) {
      zero.unknown = 1.;
      zero.intensity.fill(std::numeric_limits<double>::quiet_NaN());
      zero.flux = zero.intensity;
    }
    b.append(j, zero, j > 3 ? ci::Fractions{0., 0., .5, .5} : black);
  }
  CHECK_THROWS_AS(b.close(), std::runtime_error);
  REQUIRE(fs::remove(dir / "1.sti"));
  b.close();
  CHECK_THROWS_AS(ci::read(c), std::runtime_error);
  ci::publish(c);
  CHECK_THROWS_AS(ci::publish(c), std::runtime_error);
  auto other = c;
  other.snapshot.operation = Operation::Render;
  CHECK_THROWS_AS(ci::read(other), std::runtime_error);
  CHECK_THROWS_AS(ci::read(other, {}, "converted"), std::runtime_error);
  size_t seen = 0;
  ci::read(c,
           [&](size_t j, const ci::Pixel& pixel, const ci::Fractions& classes) {
             CHECK((seen & (1UL << j)) == 0);
             seen |= 1UL << j;
             if (j % 4 < 2) {
               CHECK(std::signbit(pixel.flux[0]));
               CHECK(pixel.intensity[1] == -2.);
               CHECK(pixel.flux[1] == -.5);
             } else {
               CHECK(std::isnan(pixel.intensity[0]) == (j > 3));
               CHECK(classes[1] == (j > 3 ? 0. : 1.));
             }
           });
  CHECK(seen == 255);
  const auto path = dir / "0.sti";
  for (auto offset : {0, 8, 24, 40, 56, 72, 80, 88, 100}) {
    std::fstream io(path, std::ios::in | std::ios::out | std::ios::binary);
    io.seekg(offset);
    const int x = io.get();
    io.seekp(offset);
    io.put(static_cast<char>(x ^ 1)).flush();
    CHECK_THROWS_AS(ci::read(c), std::runtime_error);
    io.seekp(offset);
    io.put(static_cast<char>(x)).flush();
  }
  ci::read(c);
  fs::resize_file(path, 100);
  CHECK_THROWS_AS(ci::read(c), std::runtime_error);
  for (const auto& name : {"0.sti", "1.sti", "manifest"})
    CHECK(fs::remove(dir / name));
  CHECK(fs::remove(dir));
}
