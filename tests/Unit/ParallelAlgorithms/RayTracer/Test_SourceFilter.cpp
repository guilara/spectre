// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "ParallelAlgorithms/RayTracer/SourceFilter.hpp"

namespace ray_tracing::screen {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.SourceFilter",
                  "[Unit][ParallelAlgorithms]") {
  using E = SourceEvidence;
  using S = PhotonStop;
  const SourceNode hit{2., E::Crossing,    S::Source, true,
                       {}, {{1., 0., 0.}}, {}};
  const SourceNode dark{3., E::EmptySupport, S::SupportEnd, false, {}, {}, {}};
  const SourceNode miss{1., E::SearchedSupport, S::SupportEnd, false, {}, {},
                        {}};
  const SourceNode limit{4., E::Incomplete, S::EnergyLimit, false, {}, {}, {}};
  const std::array rows{hit, dark, miss, limit};
  const auto p = filter_sources(.5, rows);
  CHECK(p.assessment == (std::array{.2, .3, .1, .4}));
  CHECK(p.partition == (std::array{.2, .3, .5}));
  CHECK(p.nodes.front().uncertain);
  CHECK(p.nodes.front().usable);
  CHECK(p.nodes.back().missing);
  CHECK(std::isnan(p.flux[0]));
  CHECK(p.known[0] == .1);
  CHECK(p.upper[0] == .35);
  CHECK(filter_sources(.5, rows, true).flux == p.known);
  CHECK(filter_sources(.5, std::array{dark}).flux[0] == 0.);
  CHECK(filter_sources(.5, std::array{limit}).upper[0] == .5);
  CHECK(filter_sources(.5, std::array{hit}).flux[1] == approx(.45));
  auto a = hit;
  a.displacement[0] = 1.;
  auto one = [&a]() { return filter_sources(1., std::array{a}); };
  CHECK(one().nodes.front().missing);
  a.flagged = false;
  CHECK(one().nodes.front().missing);
  a.columns = Basis{{{{0., 1., 0.}}, {{0., 0., 0.}}}};
  CHECK(one().flux[2] == approx(.5 + .4 / std::sqrt(2.)));
  (*a.columns)[0] = {{-1., 0., 0.}};
  CHECK(one().nodes.front().missing);
  a = dark;
  a.displacement[0] = 1.;
  CHECK(one().assessment[3] == 1.);
  a = hit;
  a.sky = {};
  CHECK_THROWS_AS(one(), std::invalid_argument);
  a = limit;
  a.stop = S::Source;
  CHECK_THROWS_AS(one(), std::invalid_argument);
  a.stop = S::SupportEnd;
  CHECK_THROWS_AS(one(), std::invalid_argument);
  a = limit;
  for (double w : {-1., 0., std::numeric_limits<double>::infinity()}) {
    a.weight = w;
    CHECK_THROWS_AS(one(), std::invalid_argument);
  }
  CHECK_THROWS_AS(filter_sources(0., rows), std::invalid_argument);
  CHECK_THROWS_AS(filter_sources(1., {}), std::invalid_argument);
}
}  // namespace ray_tracing::screen
