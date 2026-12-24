// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"

namespace ray_tracing {
/// Inertial coordinate-time derivatives of position, normalized covariant
/// photon momentum and log(E/E_c), in that order.
template <typename T>
struct GeodesicRates {
  tnsr::I<T, 3> position;
  tnsr::i<T, 3> momentum;
  T log_energy;
};
}  // namespace ray_tracing
