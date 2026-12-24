// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <optional>
#include <variant>

#include "DataStructures/Tensor/TypeAliases.hpp"
#include "PointwiseFunctions/RayTracing/GhFields.hpp"
#include "PointwiseFunctions/RayTracing/KerrSchild.hpp"

namespace ray_tracing {
/// Two inertial position variations in physical length units.
using SpatialDirections = std::array<tnsr::I<double, 3>, 2>;

#ifdef SPECTRE_AUTODIFF
/// Evaluate g, Phi and GH momentum P and their two directional variations.
/// Returns nullopt for an invalid center. A nonfinite direction gives
/// InvalidSeed. Nonfinite slopes or inconsistent primals give Unavailable.
/// Only available with SPECTRE_AUTODIFF. The ordinary point API is independent.
std::optional<DirectionalFields<GhFields<double>>> directional_gh_fields(
    const KerrSchild& hole, const tnsr::I<double, 3>& x,
    const SpatialDirections& directions);

/// As directional_gh_fields, for all 3+1 fields including their stored
/// gradients and extrinsic curvature. Background parameters are held fixed.
std::optional<DirectionalFields<ThreePlusOneFields<double>>>
directional_three_plus_one_fields(const KerrSchild& hole,
                                  const tnsr::I<double, 3>& x,
                                  const SpatialDirections& directions);
#endif
}  // namespace ray_tracing
