// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cfenv>
#include <limits>
#include <variant>

#include "PointwiseFunctions/RayTracing/InternalKerrBeamRates.hpp"

SPECTRE_TEST_CASE("Unit.PointwiseFunctions.RayTracing.InternalKerrBeamRates",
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
    return internal_kerr_beam_rates(hole, x, p, dx, dp).value();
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
  CHECK_FALSE(internal_kerr_beam_rates(hole, X(0.), p, dx, dp));
  CHECK_FALSE(internal_kerr_beam_rates(
      hole, X(std::numeric_limits<double>::infinity()), p, dx, dp));
  const auto again = evaluate();
  CHECK(std::get<0>(again.derivatives)[1].momentum == P(0.));
  CHECK(std::get<0>(again.derivatives)[0].momentum == columns[1].momentum);
  // Separate position and momentum seeds, with independent difference oracles.
  dx[0] = X{{.3, -.1, .4}};
  dp[0] = P(0.);
  dp[1] = P{{-.4, .1, .2}};
  const auto result = evaluate();
  const auto& slopes = std::get<0>(result.derivatives);
  CHECK(result.center.position == expected.position);
  CHECK(result.center.momentum == expected.momentum);
  CHECK(result.center.log_energy == expected.log_energy);
  for (size_t a = 0; a < 2; ++a) {
    const auto sample = [&](double h) {
      X xp = x;
      P pp = p;
      for (size_t i = 0; i < 3; ++i) {
        xp.get(i) += h * dx[a].get(i);
        pp.get(i) += h * dp[a].get(i);
      }
      return compact_kerr_geodesic_rates(hole, xp, pp).value();
    };
    const double h = 1.e-5;
    const auto left = sample(-h);
    const auto right = sample(h);
    const auto tolerance = Approx::custom().epsilon(2.e-7).scale(1.);
    for (size_t i = 0; i < 3; ++i) {
      CHECK(
          slopes[a].position.get(i) ==
          tolerance((right.position.get(i) - left.position.get(i)) / (2 * h)));
      CHECK(
          slopes[a].momentum.get(i) ==
          tolerance((right.momentum.get(i) - left.momentum.get(i)) / (2 * h)));
    }
    CHECK(slopes[a].log_energy ==
          tolerance((right.log_energy - left.log_energy) / (2 * h)));
  }
  std::swap(dx[0], dx[1]);
  std::swap(dp[0], dp[1]);
  const auto swapped = evaluate();
  for (size_t a = 0; a < 2; ++a) {
    CHECK(std::get<0>(swapped.derivatives)[1 - a].momentum ==
          slopes[a].momentum);
    CHECK(std::get<0>(swapped.derivatives)[1 - a].position ==
          slopes[a].position);
    CHECK(std::get<0>(swapped.derivatives)[1 - a].log_energy ==
          slopes[a].log_energy);
  }
  // Combine both partials with nearly parallel and oppositely scaled seeds.
  for (const double factor : {1. + 1.e-11, -2.}) {
    for (size_t i = 0; i < 3; ++i) {
      dx[0].get(i) = dx[1].get(i);
      dp[1].get(i) = factor * dp[0].get(i);
    }
    const auto mixed = evaluate();
    const auto& pair = std::get<0>(mixed.derivatives);
    for (size_t a = 0; a < 2; ++a) {
      const double weight = a == 0 ? 1. : factor;
      CHECK(pair[a].log_energy ==
            approx(slopes[0].log_energy + weight * slopes[1].log_energy));
      for (size_t i = 0; i < 3; ++i) {
        CHECK(pair[a].position.get(i) ==
              approx(slopes[0].position.get(i) +
                     weight * slopes[1].position.get(i)));
        CHECK(pair[a].momentum.get(i) ==
              approx(slopes[0].momentum.get(i) +
                     weight * slopes[1].momentum.get(i)));
      }
    }
  }
  CHECK_FALSE(internal_kerr_beam_rates(
      hole, x, P(std::numeric_limits<double>::quiet_NaN()), dx, dp));
}
