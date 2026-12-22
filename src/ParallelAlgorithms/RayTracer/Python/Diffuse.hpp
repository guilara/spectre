// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <pybind11/pybind11.h>

namespace ray_tracing {
void bind_diffuse(pybind11::module_& module);
}  // namespace ray_tracing
