// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cstdint>
#include <stdexcept>
#include <string>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"

namespace {
void check_probe(bool launch) {
  using namespace screen_tiles;
  Config c{256, 128, 64, 1, 1, 1, 113, 0, 1, 0, 1073741824, 3, 0, 0};
  CHECK(c.validate(1) > 0);
  CHECK(serialize_and_deserialize(c).snapshot.quiet);
  auto comparison = c;
  comparison.snapshot.quiet = false;
  CHECK_FALSE(serialize_and_deserialize(comparison).snapshot.quiet);
  auto bad = c;
  bad.side = 8;
  CHECK_THROWS_AS(bad.validate(1), std::invalid_argument);
  // Exactly one center, one direct member. No external file or session.
  const std::string pose =
      "0 16.59321112642601 1.9999999999993732 0 0 "
      "1.5000000000004705 -1.0000000000008624 0 0 "
      "0.5000000000010973 -1.0000000000007054 -0 -0 0 0 0 1 -0 -0 1 -0 ";
  auto token = [](const std::string& text) {
    uint64_t h = 14695981039346656037ULL;
    for (unsigned char b : text)
      h = (h ^ b) * 1099511628211ULL;
    return h >> 1;
  };
  TileState s{};
  for (auto tail : {"1 2 0 0", "9 1 0", "1 1 294912", "1 1 0 3", "1 0"}) {
    c.frame = token(pose + tail);
    CHECK_THROWS_AS(prepare_probe(s, c, 0, 1, pose + tail),
                    std::invalid_argument);
  }
  const auto input = pose + "1 2 0 32768";
  CHECK_THROWS_AS(prepare_probe(s, c, 0, 1, input), std::invalid_argument);
  c.frame = token(input);
  prepare_probe(s, c, 0, 1, input);
  auto step = [&](Message m) {
    return s.advance(c, 0, 0, 0, serialize_and_deserialize(m),
                     example_provider);
  };
  Message pull{c, 1, 0, 0, 0, 1, Kind::Pull, Stream::Forward};
  pull.ids = {0};
  CHECK_THROWS_AS(step(pull), std::invalid_argument);
  if (!launch)
    return;
  Message publish{c, 1, 0, 0, 0, 0, Kind::Publish};
  auto next = step(publish);
  CHECK(next.kind == Kind::ContinueBatch);
  CHECK_THROWS_AS(step(publish), std::invalid_argument);
  CHECK(step(next).kind == Kind::Done);
  CHECK_THROWS_AS(step(next), std::invalid_argument);
  Message render{c, 1, 0, 0, 0, 0, Kind::Render};
  auto request = step(render);
  for (auto key : {1UL, 64UL, 294912UL}) {
    auto unknown = request;
    unknown.ids = {key};
    CHECK_THROWS_AS(step(unknown), std::invalid_argument);
  }
  auto reply = step(request);
  REQUIRE(reply.data.size() == 21);
  CHECK(reply.data[0] == 0.);
  CHECK_THROWS_AS(step(request), std::invalid_argument);
  auto wrong = reply;
  wrong.generation++;
  CHECK_THROWS_AS(step(wrong), std::invalid_argument);
  wrong = reply;
  wrong.source++;
  CHECK_THROWS_AS(step(wrong), std::invalid_argument);
  auto direct = step(reply);
  reply.data[0] = 3;
  CHECK_THROWS_AS(step(reply), std::invalid_argument);
  auto done = step(step(direct));
  CHECK(done.totals.keys == 2);
  CHECK(done.totals.pixels == 2);
  Message release{c, 1, 0, 0, 0, 0, Kind::Release};
  CHECK_THROWS_AS(step(release), std::invalid_argument);
  for (auto peer : {2UL, 3UL}) {
    request.source = direct.source = peer;
    CHECK(step(request).idle);
    CHECK(step(direct).idle);
  }
  CHECK(step(release).kind == Kind::Done);
  CHECK_FALSE(s.probe);
  CHECK_THROWS_AS(step(release), std::invalid_argument);
  {
    ray_tracing::EventDispatch scoped(true);
    CHECK_THROWS_AS(ray_tracing::EventDispatch(false), std::logic_error);
  }
  ray_tracing::EventDispatch fresh(false);
  CHECK(fresh.start == 0.);
}
}  // namespace
SPECTRE_TEST_CASE("Unit.Executables.ScreenProbeInput", "[Unit][Parallel]") {
  check_probe(false);
}
SPECTRE_TEST_CASE("Unit.Executables.ScreenProbe", "[Unit][Parallel]") {
  check_probe(true);
}
