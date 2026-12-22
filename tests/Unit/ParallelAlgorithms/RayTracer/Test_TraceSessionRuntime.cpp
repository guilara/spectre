// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <stdexcept>
#include <string>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/Kokkos/KokkosCore.hpp"

// The normal test main initializes Kokkos before invoking any Catch cases.
int main() {
  if (Kokkos::is_initialized() or Kokkos::is_finalized()) {
    return 1;
  }
  using Flat = ray_tracing::WrappedGr<gr::Solutions::Minkowski<3>>;
  const Flat background{};
  const ray_tracing::Camera camera{
      {{0., 0., 0.}},
      {{10., 0., 0.}},
      {{0., 0., 1.}},
      ray_tracing::PerspectiveProjection{{{60., 60.}}},
      {{3, 3}},
      true,
      0.,
      0.,
      1,
      100.};
  try {
    const ray_tracing::TraceSession session(
        background, camera, 0, {}, {.target_radius = 20., .length_scale = 1.});
  } catch (const std::logic_error& error) {
    return std::string{error.what()} ==
                       "TraceSession requires an active Kokkos runtime" and
                   not Kokkos::is_initialized()
               ? 0
               : 2;
  }
  return 3;
}
