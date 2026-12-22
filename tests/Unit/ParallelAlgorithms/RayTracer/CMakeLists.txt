# Distributed under the MIT License.
# See LICENSE.txt for details.

if (NOT TARGET Kokkos::kokkos)
  return()
endif()

set(LIBRARY "Test_RayTracer")

set(LIBRARY_SOURCES
  Test_BeamRegression.cpp
  Test_BeamRequest.cpp
  Test_BlockError.cpp
  Test_KerrVariation.cpp
  Test_LightBeams.cpp
  Test_RayTracer.cpp
  Test_ReferenceBeams.cpp
  Test_ReferenceRays.cpp
  Test_Diffuse.cpp
  Test_Screen.cpp
  Test_TraceBeams.cpp
  Test_TraceSession.cpp
  )

add_test_library(${LIBRARY} "${LIBRARY_SOURCES}")

target_link_libraries(
  ${LIBRARY}
  PRIVATE
  RayTracer
  )

add_subdirectory(BackgroundSpacetimes)
add_subdirectory(Python)
add_subdirectory(RaySources)
