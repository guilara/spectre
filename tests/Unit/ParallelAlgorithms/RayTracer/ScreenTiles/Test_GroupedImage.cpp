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
#include "ParallelAlgorithms/RayTracer/ScreenTiles/GroupedImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.GroupedImage",
                  "[Unit][Parallel]") {
  namespace ci = screen_tiles::compact_image;
  using namespace screen_tiles;
  namespace fs = std::filesystem;
  namespace gi = grouped;
  CHECK(gi::plan(513, 385, 32, 256, 2).tiles == 6);
  CHECK_THROWS_AS(gi::plan(513, 385, 32, 513, 2), std::invalid_argument);
  CHECK_THROWS_AS(gi::plan(std::numeric_limits<size_t>::max(), 385, 32, 256, 2),
                  std::runtime_error);
  PhysicalFrame f{};
  f.width = 4;
  f.height = 2;
  f.event.position = {10., 0., 0.};
  orient(f, {0., 1., 0.}, {0., 0., 1.}, {});
  Config c{4, 2,   2, f.decision(0), 718644, 1, 113,
           0, 512, 0, 536870912,     6,      1, 0};
  c.direct = DirectBudget::parse("CountV1 Absolute 0");
  c.snapshot.frame = std::make_shared<const PhysicalFrame>(f);
  c.snapshot.operation = Operation::Synthetic;

  c.snapshot.compact = true;
  c.snapshot.region = 3;
  CHECK(serialize_and_deserialize(c) == c);
  c.capacity = c.validate(2, true);
  CHECK(c.validate(2, true) == c.capacity);
  --c.capacity;
  CHECK_THROWS_AS(c.validate(2, true), std::invalid_argument);
  ++c.capacity;
  ci::Pixel p{};
  p.omega = .25;
  p.preview_zero[0] = -0.;
  p.preview_zero[1] = -2.;
  p.intensity = p.preview_zero;
  p.flux[0] = -0.;
  p.flux[1] = -.5;
  const ci::Fractions black{0., 1., 0., 0.};

  const fs::path root = "grouped_718644";
  REQUIRE_FALSE(fs::exists(root));
  auto prepare = [&]() {
    REQUIRE(gi::begin(c));
    CHECK_THROWS_AS(gi::begin(c), std::runtime_error);
    for (size_t i : {1UL, 0UL}) {
      ci::Shard shard(c, i);
      for (size_t j : {0UL, 1UL, 4UL, 5UL})
        shard.append(2 * i + j, p, black);
      auto bytes = shard.release();
      CHECK_THROWS_AS(gi::stage(c, 1 - i, bytes, {}), std::runtime_error);
      gi::stage(c, i, bytes, [](size_t) { return false; });
    }
    gi::seal(c);
  };
  prepare();
  const auto plane = root / "a1" / "plane";
  {
    std::fstream io(plane, std::ios::in | std::ios::out | std::ios::binary);
    REQUIRE(io.good());
    io.put(1);
  }
  CHECK_THROWS_AS(gi::verify(c, 0, 0), std::runtime_error);
  {
    std::fstream io(plane, std::ios::in | std::ios::out | std::ios::binary);
    io.put(0);
  }
  const auto first = gi::verify(c, 0, 0);
  CHECK_THROWS_AS(gi::accept(c, 1, first), std::runtime_error);
  CHECK_THROWS_AS(gi::read(c), std::runtime_error);
  CHECK_THROWS_AS(gi::publish(c), std::runtime_error);
  c.snapshot.attempt = 2;
  c.snapshot.recover = 1;
  CHECK(serialize_and_deserialize(c) == c);
  auto bad_attempt = c;
  bad_attempt.snapshot.operation = Operation::Render;
  CHECK_THROWS_AS(bad_attempt.validate(2, true), std::invalid_argument);
  CHECK_THROWS_AS(gi::begin(bad_attempt), std::runtime_error);
  prepare();
  for (size_t i : {1UL, 0UL}) {
    auto ack = gi::verify(c, i, 0);
    CHECK_THROWS_AS(gi::accept(c, i, first), std::runtime_error);
    auto bad = ack;
    bad.push_back(0);
    CHECK_THROWS_AS(gi::accept(c, i, bad), std::runtime_error);
    gi::accept(c, i, ack);
    CHECK_THROWS_AS(gi::accept(c, i, ack), std::runtime_error);
  }
  gi::publish(c);
  CHECK_FALSE(gi::begin(c));
  size_t seen = 0;
  gi::read(c,
           [&](size_t id, const auto& pixel, const auto& fractions) {
             CHECK((id == 2 || id == 3));
             CHECK(std::signbit(pixel.flux[0]));
             CHECK(fractions == black);
             ++seen;
           },
           {}, {2, 0, 2, 1});
  CHECK(seen == 2);
  CHECK_THROWS_AS(gi::read(c, {}, {}, {4, 0, 1, 1}), std::runtime_error);
  CHECK_THROWS_AS(gi::publish(c), std::runtime_error);
  fs::resize_file(root / "manifest", 1);
  CHECK_THROWS_AS(gi::begin(c), std::runtime_error);
  fs::remove_all(root);
}
