# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY "PyRayTracer")

spectre_python_add_module(
  RayTracer
  LIBRARY_NAME ${LIBRARY}
  SOURCES
  Bindings.cpp
  Diffuse.cpp
  Diffuse.hpp
  Spherical.cpp
  Spherical.hpp
  Events.cpp
  Events.hpp
  Screen.cpp
  Screen.hpp
  PYTHON_FILES
  __init__.py
  ReadBeams.py
  ReadEvents.py
  SourcePatch.py
  SphericalCorrection.py
  SphericalFilter.py
)

spectre_python_link_libraries(
  ${LIBRARY}
  PRIVATE
  DataStructures
  RayTracerCore
  pybind11::module
)

spectre_python_add_dependencies(
  ${LIBRARY}
  PyDataStructures
  )
