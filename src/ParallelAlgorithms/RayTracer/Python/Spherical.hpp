// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <pybind11/pybind11.h>

namespace ray_tracing {
/// Register the spherical API on the supplied Python module.
void bind_spherical(pybind11::module_& module);
}  // namespace ray_tracing
