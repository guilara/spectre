# Distributed under the MIT License.
# See LICENSE.txt for details.

if (NOT TARGET Kokkos::kokkos)
  return()
endif()

set(LIBRARY "Test_RayTracer")

set(LIBRARY_SOURCES
  Test_BeamReconstruction.cpp
  Test_BeamRegression.cpp
  Test_BeamRequest.cpp
  Test_BeamVariation.cpp
  Test_BlockError.cpp
  Test_DiffuseFilter.cpp
  Test_DiffuseSession.cpp
  Test_IntegrateRay.cpp
  Test_KerrJet.cpp
  Test_KerrVariation.cpp
  Test_LightBeams.cpp
  Test_RayTracer.cpp
  Test_ReferenceBeams.cpp
  Test_ReferenceRays.cpp
  Test_Screen.cpp
  Test_ScreenMath.cpp
  Test_ScreenMesh.cpp
  Test_ScreenPolicy.cpp
  Test_ScreenSession.cpp
  Test_SharedSampling.cpp
  Test_Tags.cpp
  Test_TraceBatch.cpp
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

# This process must start before the normal test main initializes Kokkos.
add_spectre_executable(Test_TraceSessionRuntime EXCLUDE_FROM_ALL
  Test_TraceSessionRuntime.cpp)
target_link_libraries(Test_TraceSessionRuntime PRIVATE RayTracer)
add_dependencies(Test_RayTracer Test_TraceSessionRuntime)
add_test(NAME Unit.ParallelAlgorithms.RayTracer.TraceSessionRuntime
  COMMAND Test_TraceSessionRuntime)
set_tests_properties(Unit.ParallelAlgorithms.RayTracer.TraceSessionRuntime
  PROPERTIES LABELS "unit;parallelalgorithms")

# Repeat the worker exception cases in an isolated multi-threaded process.
add_test(NAME Unit.ParallelAlgorithms.RayTracer.ParallelFailures
  COMMAND Test_RayTracer "Unit.ParallelAlgorithms.RayTracer.WorkerFailures.*"
    --warn NoAssertions)
set_tests_properties(Unit.ParallelAlgorithms.RayTracer.ParallelFailures
  PROPERTIES
  ENVIRONMENT "OMP_NUM_THREADS=2;OMP_MAX_ACTIVE_LEVELS=1;OMP_DYNAMIC=FALSE"
  FAIL_REGULAR_EXPRESSION "No tests ran"
  LABELS "unit;parallelalgorithms"
  PROCESSORS 2)
