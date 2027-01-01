# Distributed under the MIT License.
# See LICENSE.txt for details.

add_subdirectory(Stellar)

if (NOT TARGET Kokkos::kokkos)
  return()
endif()

# Keep the concrete volume provider out of analytic clients.
set(LIBRARY RayTracerCore)

add_spectre_library(${LIBRARY})

spectre_target_sources(
  ${LIBRARY}
  PRIVATE
  BeamReconstruction.cpp
  BeamRequest.cpp
  DiffuseFilter.cpp
  DiffuseRenderer.cpp
  DiffuseTile.cpp
  SourceFilter.cpp
  PerspectiveFilter.cpp
  SphericalFilter.cpp
  DiffuseSession.cpp
  KerrSolver.cpp
  IntegrateRay.cpp
  EventTrace.cpp
  PhotonEvents.cpp
  LightBeams.cpp
  RayTracer.cpp
  ReferenceBeams.cpp
  ReferenceRays.cpp
  ScreenMesh.cpp
  ScreenPolicy.cpp
  ScreenSession.cpp
  SharedSampling.cpp
  TraceBeams.cpp
  Timelike.cpp
  Transport.cpp
  TraceSession.cpp
  )

# Preserve direct division in the frozen screen calculations.
set_property(SOURCE
  BeamReconstruction.cpp
  DiffuseFilter.cpp
  DiffuseRenderer.cpp
  DiffuseTile.cpp
  SourceFilter.cpp
  PerspectiveFilter.cpp
  SphericalFilter.cpp
  DiffuseSession.cpp
  ScreenMesh.cpp
  ScreenPolicy.cpp
  ScreenSession.cpp
  SharedSampling.cpp
  APPEND PROPERTY COMPILE_OPTIONS -fno-reciprocal-math -ffp-contract=off
  )

spectre_target_headers(
  ${LIBRARY}
  INCLUDE_DIRECTORY ${CMAKE_SOURCE_DIR}/src
  HEADERS
  BeamReconstruction.hpp
  BeamRequest.hpp
  DiffuseFilter.hpp
  DiffuseRenderer.hpp
  DiffuseTile.hpp
  SourceFilter.hpp
  PerspectiveFilter.hpp
  SphericalFilter.hpp
  DiffuseSession.hpp
  KerrSolver.hpp
  IntegrateRay.hpp
  EventDispatch.hpp
  EventTrace.hpp
  PhotonEvents.hpp
  LightBeams.hpp
  OdeControl.hpp
  RayTracer.hpp
  ReferenceBeams.hpp
  ReferenceRays.hpp
  ScreenMath.hpp
  ScreenMesh.hpp
  ScreenPolicy.hpp
  ScreenSession.hpp
  SharedSampling.hpp
  Tags.hpp
  TraceBatch.hpp
  TraceBeams.hpp
  Timelike.hpp
  Transport.hpp
  TransportDetail.hpp
  TraceSession.hpp
  )

target_link_libraries(
  ${LIBRARY}
  PUBLIC
  RayTracing
  GeneralRelativity
  GeneralRelativitySolutions
  H5
  IO
  Logging
  Options
  Parallel
  SpectreKokkos
  Utilities
  PRIVATE
  LAPACK::LAPACK
  )

add_subdirectory(BackgroundSpacetimes)
add_spectre_library(RayTracer)
spectre_target_sources(RayTracer PRIVATE BackgroundSpacetimes/NumericData.cpp)
target_link_libraries(RayTracer PUBLIC RayTracerCore Exporter)

add_subdirectory(Python)
add_subdirectory(RaySources)
add_subdirectory(ScreenTiles)
