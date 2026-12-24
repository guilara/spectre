// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <optional>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/RayTracing/GhFields.hpp"
#include "PointwiseFunctions/RayTracing/ThreePlusOneGeodesicRates.hpp"

namespace ray_tracing {
#ifdef SPECTRE_AUTODIFF
/// Return ordinary rates and two total variations at fixed inertial time.
/// Supply all 70 finite field variations per column, including the spatial
/// gradients and curvature. Metric and metric-gradient slots are checked
/// for finiteness even though the equations use their inverse counterparts.
/// Sample columns already include their position displacement. Supply the
/// matching unscaled variations of k_i/E in the same order. Neither log
/// energy nor its variation is needed. Available with SPECTRE_AUTODIFF.
/// Invalid centers give nullopt. Missing columns propagate the provider's
/// failure. Nonfinite seeds give InvalidSeed and failed differentiation
/// gives Unavailable, preserving valid ordinary rates in either case.
std::optional<DirectionalFields<GeodesicRates<double>>>
three_plus_one_beam_rates(
    const DirectionalFields<ThreePlusOneFields<double>>& sample,
    const tnsr::i<double, 3>& momentum,
    const std::array<tnsr::i<double, 3>, 2>& momentum_seeds);
#endif
}  // namespace ray_tracing
