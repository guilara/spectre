# Distributed under the MIT License.
# See LICENSE.txt for details.

if (NOT TARGET Kokkos::kokkos)
  return()
endif()

set(LIBRARY RayTracer)

add_spectre_library(${LIBRARY})

spectre_target_sources(
  ${LIBRARY}
  PRIVATE
  BeamRequest.cpp
  IntegrateRay.cpp
  LightBeams.cpp
  RayTracer.cpp
  ReferenceBeams.cpp
  ReferenceRays.cpp
  TraceBeams.cpp
  TraceSession.cpp
  )

spectre_target_headers(
  ${LIBRARY}
  INCLUDE_DIRECTORY ${CMAKE_SOURCE_DIR}/src
  HEADERS
  BeamRequest.hpp
  IntegrateRay.hpp
  LightBeams.hpp
  RayTracer.hpp
  ReferenceBeams.hpp
  ReferenceRays.hpp
  Tags.hpp
  TraceBatch.hpp
  TraceBeams.hpp
  TraceSession.hpp
  )

target_link_libraries(
  ${LIBRARY}
  PUBLIC
  Exporter
  GeneralRelativity
  GeneralRelativitySolutions
  H5
  IO
  Logging
  Options
  Parallel
  SpectreKokkos
  Utilities
  )

add_subdirectory(BackgroundSpacetimes)
add_subdirectory(Python)
add_subdirectory(RaySources)
