// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include "../../../../../support/BeamVariation/KerrJet.hpp"

namespace variation {
namespace {
SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.KerrJet",
                  "[Unit][ParallelAlgorithms]") {
  Jet x(4.), y(2.);
  x.g[0] = 1.;
  y.g[1] = 1.;
  const auto f = x * x + x * y;
  CHECK(f.z == 24.);
  CHECK(f.g == Vec{{10., 4., 0.}});
  CHECK(f.part(0).g == Vec{{2., 1., 0.}});
  CHECK(f.part(1).g == Vec{{1., 0., 0.}});
  CHECK(f.delta({2., -3., 1.}) == 8.);
  CHECK(root(x).z == 2.);
  CHECK(root(x).g[0] == .25);
  CHECK(root(x).h[0][0] == -.03125);
  CHECK(inv(y).g[1] == -.25);
  CHECK(inv(y).h[1][1] == .25);
  const Seven state{3., 4., 1., 1., 0., 0., 0.};
  const Fields flat(state, 0., 0.);
  CHECK(flat.constraint(state, {}, false) == 0.);
  CHECK(flat.constraint(state, {0., 0., 0., -3.}, true) == -6.);
  CHECK(flat.constraint(state, {0., 0., 0., 0., 2.}, true) == 0.);
}
}  // namespace
}  // namespace variation
