// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <stdexcept>
#include <vector>

#include "Framework/TestHelpers.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenResults.hpp"

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.ScreenResults",
                  "[Unit][Parallel]") {
  using namespace screen_tiles;
  namespace d = ray_tracing::screen::diffuse;
  Config c{256, 128, 64, 17, 1, 1, 113, 0, 2, 1, 1073741824, 3, 0, 0};
  const Groups groups{{{0, Stream::Forward}, {2, 0, 1}},
                      {{0, Stream::Direct}, {32768}}};
  auto pulls = make_pulls(c, 2, 1, groups);
  REQUIRE(pulls.size() == 3);
  CHECK(pulls[0].ordinal == 2);
  CHECK(pulls[2].ids == Ids{0, 1});
  CHECK(pulls[1].ids == Ids{2});
  c.chunk = 0;
  CHECK_THROWS_AS(make_pulls(c, 2, 1, groups), std::invalid_argument);

  ray_tracing::EventSample s{};
  s.members.emplace_back();
  s.screen.direction = {0., 1., 0.};
  s.reason = ray_tracing::DerivativeReason::Missing;
  auto terminal = d::direct_reply(0, s);
  auto direct = result_fields(s, terminal, false);
  auto center = result_fields(s, terminal, true);
  REQUIRE(direct.size() == 5);
  REQUIRE(center.size() == 21);
  CHECK(center[6] == 1.);
  CHECK(center.back() == static_cast<double>(s.reason));
  CHECK(direct[1] == static_cast<double>(s.members.front().result.stop));

  Record staged{};
  CHECK_THROWS_AS(staged.commit({}, {}), std::invalid_argument);
  staged.begin();
  CHECK_THROWS_AS(staged.begin(), std::invalid_argument);
  staged.commit(center, {7, 1, 0});
  CHECK(staged.fields == center);
  CHECK(staged.work.queries == 7);
  CHECK(staged.state == Record::State::Complete);
  CHECK_THROWS_AS(staged.commit(direct, {}), std::invalid_argument);
  CHECK(staged.fields == center);
  Results store{};
  for (auto key : {0UL, 1UL, 32768UL}) {
    auto& record = store[key];
    record.remaining.insert(2);
    record.fields = key == 32768 ? direct : center;
    record.state = Record::State::Complete;
  }
  auto reply = pulls[2];
  store.at(1).state = Record::State::Running;
  CHECK_THROWS_AS(serve_results(store, Kind::Render, false, 0, 0, reply),
                  std::invalid_argument);
  CHECK(store.at(0).remaining.contains(2));
  store.at(1).state = Record::State::Complete;
  for (auto i : {0UL, 2UL}) {
    auto request = pulls[i];
    reply = serialize_and_deserialize(request);
    serve_results(store, Kind::Render, false, 0, 0, reply);
    CHECK(reply.idle);
    CHECK(reply.destination == 2);
    CHECK(validate_reply(request, serialize_and_deserialize(reply)) ==
          (i == 0 ? 5 : 21));
    reply.data.pop_back();
    CHECK_THROWS_AS(validate_reply(request, reply), std::invalid_argument);
    CHECK_THROWS_AS(serve_results(store, Kind::Release, false, 0, 0, request),
                    std::invalid_argument);
  }
}
