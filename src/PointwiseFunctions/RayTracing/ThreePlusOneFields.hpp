// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"

namespace ray_tracing {
/// Inertial 3+1 fields and spatial partials (derivative index first).
template <typename T>
struct ThreePlusOneFields {
  T lapse;
  tnsr::I<T, 3> shift;
  tnsr::ii<T, 3> spatial_metric;
  tnsr::II<T, 3> inverse_spatial_metric;
  tnsr::i<T, 3> deriv_lapse;
  tnsr::iJ<T, 3> deriv_shift;
  tnsr::ijj<T, 3> deriv_spatial_metric;
  tnsr::iJJ<T, 3> deriv_inverse_spatial_metric;
  tnsr::ii<T, 3> extrinsic_curvature;
};
}  // namespace ray_tracing
