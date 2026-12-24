// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <variant>

#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"

namespace ray_tracing {
/// Generalized harmonic data at an inertial event, with signature -+++.
/// Phi is the spatial gradient of g and P = (shift . Phi - dt g) / lapse.
template <typename T>
struct GhFields {
  tnsr::aa<T, 3> spacetime_metric;
  tnsr::iaa<T, 3> phi;
  tnsr::aa<T, 3> pi;
};

/// The center exists but the pair of variations cannot be supplied.
enum class DirectionalFailure { InvalidSeed, Unavailable };

/// Owning point data. Columns hold the two supplied variations in
/// caller order at fixed coordinate time.
template <typename Fields>
struct DirectionalFields {
  Fields center;
  std::variant<std::array<Fields, 2>, DirectionalFailure> derivatives;
};
}  // namespace ray_tracing
