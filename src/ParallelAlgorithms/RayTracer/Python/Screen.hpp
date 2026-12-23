// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <pybind11/pybind11.h>

namespace ray_tracing {
/// Register the screen API on the supplied Python module.
void bind_screen(pybind11::module_& module);
}  // namespace ray_tracing
