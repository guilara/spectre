// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/DiffuseSession.hpp"

namespace ray_tracing::screen {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Diffuse",
                  "[Unit][ParallelAlgorithms]") {
  CHECK(diffuse_skies({1., 0., 0.})[4] == 1.);
  CHECK(diffuse_skies({1., -1.e-12, 0.})[4] == 0.);
  CHECK(diffuse_skies({1., 1.e-12, 0.})[4] == 1.);
  CHECK(gaussian_weight(0., 2.) == std::exp(-4.));
  CHECK(gaussian_weight(std::nextafter(2., 3.), 0.) == 0.);
  CHECK(display_channel(.25) == 128);
  CHECK(display_channel(1., 0.) == 0);
  const DirectionId id{{1, 1, false, .5}, "mesh", "camera", "", true};
  CHECK(id.signature().starts_with("C8-r0-v1/"));
  auto large = id;
  large.grid = {8192, 6144, false, .5};
  CHECK(large.signature().starts_with("C8-r0-v2/"));
  const DirectionBlock empty{large, 0, {}};
  const auto extended = empty.pack();
  CHECK(DirectionBlock::unpack(large, 0, extended).rows.empty());
  CHECK_THROWS_AS(DirectionBlock::unpack(id, 0, extended),
                  std::invalid_argument);
  DirectionBlock b{id, 0, {}};
  b.rows.resize(
      8, Direction{{1., 0., 0.}, 0, Decision::Sky, Origin::Reconstructed});
  b.rows[0] = {{}, 0, Decision::Capture, Origin::Dark};

  const Vector direction{2. / 7, 3. / 7, 6. / 7};
  for (size_t i = 1; i < 8; ++i) {
    b.rows[i].n = direction;
  }
  auto malformed = b;
  malformed.rows[0].origin = Origin::Reconstructed;
  CHECK_THROWS_AS(malformed.validate(), std::invalid_argument);
  malformed = b;
  malformed.rows[2].n = {0., 0., 0.};
  CHECK_THROWS_AS(malformed.validate(), std::invalid_argument);
  malformed = b;
  malformed.rows.pop_back();
  CHECK_THROWS_AS(malformed.validate(), std::invalid_argument);
  auto data = b.pack();
  const auto light = shade(DirectionBlock::unpack(id, 0, data), diffuse_skies);
  const LightBlock* lines[] = {&light};
  const auto r = gather(id, {0, 0, 1, 1}, lines)[0];
  CHECK(r.members == 8);
  CHECK(r.intensity[0] == approx(1 - r.fractions[0]));
  CHECK(r.flux[0] == approx(4 * r.intensity[0]));
  b.rows[1] = {{}, 0, Decision::Missing, Origin::Unknown};
  const auto unknown = shade(b, diffuse_skies);
  const LightBlock* other[] = {&unknown};
  const auto a = gather(id, {0, 0, 1, 1}, other)[0];
  CHECK(std::isnan(a.intensity[0]));
  CHECK(a.weight == r.weight);
  CHECK(a.fractions[4] > 0.);
  CHECK(pending_c8(b).requests.size() == 1);
  auto stale = id;
  stale.synthetic = false;
  CHECK_THROWS_AS(DirectionBlock::unpack(stale, 0, data),
                  std::invalid_argument);
  CHECK_THROWS_AS(gather(stale, {0, 0, 1, 1}, lines), std::invalid_argument);
  data.back() ^= 1;
  CHECK_THROWS_AS(DirectionBlock::unpack(id, 0, data), std::invalid_argument);
  CHECK_THROWS_AS(DirectionBlock::unpack(id, 0, data.substr(1)),
                  std::invalid_argument);

  double total = 0., dark = 0.;
  for (size_t i = 0; i < 8; ++i) {
    const auto q = id.grid.position(i);
    const double w = std::exp(-std::pow(q[0] - .5, 2) - std::pow(q[1] - .5, 2));
    total += w;
    if (i == 0) {
      dark = w;
    }
  }
  CHECK(r.weight == approx(total));
  CHECK(r.fractions[0] == approx(dark / total));
  for (size_t i = 0; i < 3; ++i) {
    CHECK(r.intensity[i + 1] ==
          approx((1 - dark / total) * (.5 + .4 * direction[i])));
  }
  CHECK_THROWS_AS(display_channel(1., -1.), std::invalid_argument);
}
}  // namespace
}  // namespace ray_tracing::screen
