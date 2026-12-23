// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {

/// Registered concrete types for factory creation and host dispatch.
using all_ray_sources = tmpl::list<Camera>;

}  // namespace ray_tracing
