// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cfenv>
#include <limits>
#include <variant>

#include "PointwiseFunctions/RayTracing/CompactKerrBeamRates.hpp"

SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.CompactKerrBeamRates",
                  "[Unit][PointwiseFunctions]") {
  using X = tnsr::I<double, 3>;
  using P = tnsr::i<double, 3>;
  using Failure = ray_tracing::DirectionalFailure;
  const ray_tracing::KerrSchild hole{1., {}, {}};
  const X x{{1., 0., 0.}};
  const P p{{20., .3, -.1}};
  ray_tracing::SpatialDirections dx{{X(0.), X(0.)}};
  std::array<P, 2> dp{{P(1.), P(1.)}};
  const auto evaluate = [&]() {
    return compact_kerr_beam_rates(hole, x, p, dx, dp).value();
  };
  const auto original = evaluate();
  const auto& columns = std::get<0>(original.derivatives);
  CHECK(columns[0].momentum == columns[1].momentum);
  const auto expected = compact_kerr_geodesic_rates(hole, x, p).value();
  const auto recover = [&](const Failure reason) {
    const int rounding = std::fegetround();
#ifdef __GLIBC__
    const int mask = fegetexcept();
#endif
    const auto result = evaluate();
    CHECK(rounding == std::fegetround());
#ifdef __GLIBC__
    CHECK(mask == fegetexcept());
#endif
    CHECK(std::get<Failure>(result.derivatives) == reason);
    CHECK(expected.position == result.center.position);
    CHECK(expected.momentum == result.center.momentum);
    CHECK(expected.log_energy == result.center.log_energy);
  };
  dp[1].get(0) = std::numeric_limits<double>::max();
  recover(Failure::Unavailable);
  dp[1].get(0) = std::numeric_limits<double>::infinity();
  recover(Failure::InvalidSeed);
  dp[1] = P(0.);
  dx[0].get(2) = std::numeric_limits<double>::quiet_NaN();
  recover(Failure::InvalidSeed);
  dx[0] = X(0.);
  CHECK_FALSE(compact_kerr_beam_rates(hole, X(0.), p, dx, dp));
  CHECK_FALSE(compact_kerr_beam_rates(
      hole, X(std::numeric_limits<double>::infinity()), p, dx, dp));
  const auto again = evaluate();
  CHECK(std::get<0>(again.derivatives)[1].momentum == P(0.));
  CHECK(std::get<0>(again.derivatives)[0].momentum == columns[1].momentum);
}
