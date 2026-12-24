// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <optional>

#include "PointwiseFunctions/RayTracing/CompactKerrGeodesicRates.hpp"
#include "PointwiseFunctions/RayTracing/DirectionalKerrSchild.hpp"

namespace ray_tracing {
#ifdef SPECTRE_AUTODIFF
/// Differentiate compact_kerr_geodesic_rates at fixed coordinate time.
/// Pair each position variation with the corresponding variation of k_i/E.
/// Invalid centers give nullopt. A valid center survives nonfinite seeds
/// (InvalidSeed) and failed active evaluations (Unavailable). Both ordered
/// columns are returned together. Available only with SPECTRE_AUTODIFF.
std::optional<DirectionalFields<GeodesicRates<double>>> compact_kerr_beam_rates(
    const KerrSchild& hole, const tnsr::I<double, 3>& x,
    const tnsr::i<double, 3>& momentum, const SpatialDirections& directions,
    const std::array<tnsr::i<double, 3>, 2>& momentum_seeds);
#endif
}  // namespace ray_tracing
