// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/BackgroundSpacetime.hpp"
#include "ParallelAlgorithms/RayTracer/Transport.hpp"

namespace ray_tracing::Transport_detail {
using Fields = tuples::tagged_tuple_from_typelist<BackgroundSpacetime::tags>;
using State = std::array<double, 20>;

/// Encode three contravariant legs after the eight orbit components.
void encode(gsl::not_null<State*> state, const ObserverState& observer,
            const Fields& fields, const tnsr::ii<double, 3>& metric);
/// The unrestricted parallel equations in Eulerian components.
std::array<double, 12> rates(const State& state, const Fields& fields,
                             const tnsr::ii<double, 3>& metric);
/// Decode the three legs at the sampled spacetime point.
ObserverState decode(const State& state, const TimelikeSample& sample,
                     const Fields& fields);
/// Check orientation and all ten contractions. Never changes the raw event.
TransportFrame assess(const ObserverState& observer, const Fields& fields,
                      bool restore);
}  // namespace ray_tracing::Transport_detail
