# Distributed under the MIT License.
# See LICENSE.txt for details.

add_subdirectory(Stellar)

if (NOT TARGET Kokkos::kokkos)
  return()
endif()

set(LIBRARY "Test_RayTracer")

set(LIBRARY_SOURCES
  Test_BeamReconstruction.cpp
  Test_BeamRegression.cpp
  Test_BeamRequest.cpp
  Test_DiffuseFilter.cpp
  Test_SourceFilter.cpp
  Test_SphericalFilter.cpp
  Test_DiffuseSession.cpp
  Test_KerrSolver.cpp
  Test_IntegrateRay.cpp
  Test_EventTrace.cpp
  Test_PhotonEvents.cpp
  Test_LightBeams.cpp
  Test_OdeControl.cpp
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
  Test_Timelike.cpp
  Test_Transport.cpp
  Test_TraceBatch.cpp
  Test_TraceBeams.cpp
  Test_TraceSession.cpp
  )

add_test_library(${LIBRARY} "${LIBRARY_SOURCES}")

target_link_libraries(
  ${LIBRARY}
  PRIVATE
  RayTracerCore
  )

add_subdirectory(BackgroundSpacetimes)
add_subdirectory(Python)
add_subdirectory(RaySources)
add_subdirectory(Research)

# This process must start before the normal test main initializes Kokkos.
add_spectre_executable(Test_TraceSessionRuntime EXCLUDE_FROM_ALL
  Test_TraceSessionRuntime.cpp)
target_link_libraries(Test_TraceSessionRuntime PRIVATE RayTracerCore)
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

# Inspect the configured targets without depending on a specific generator.
if (ENABLE_PYTHON)
  set(dependency_file
    "${CMAKE_CURRENT_BINARY_DIR}/RayTracerDependencies-$<CONFIG>.txt")
  set(dependencies "")
  foreach(target RayTracer RayTracerCore PyRayTracer Test_RayTracer
      Test_RayTracerBackgroundSpacetimes Test_RayTracerSources
      Test_TraceSessionRuntime)
    if (TARGET ${target})
      string(APPEND dependencies
        "${target}|$<TARGET_PROPERTY:${target},SOURCE_DIR>|"
        "$<TARGET_PROPERTY:${target},SOURCES>|"
        "$<TARGET_PROPERTY:${target},LINK_LIBRARIES>|"
        "$<TARGET_PROPERTY:${target},MANUALLY_ADDED_DEPENDENCIES>\n")
    endif()
  endforeach()
  file(GENERATE OUTPUT "${dependency_file}" CONTENT "${dependencies}")
  spectre_add_python_test(
    "Unit.RayTracer.Python.NativeDependencies"
    Python/Test_NativeDependencies.py
    "unit;parallelalgorithms;python"
    None
    TIMEOUT 30)
  set_property(TEST Unit.RayTracer.Python.NativeDependencies APPEND PROPERTY
    ENVIRONMENT "RAY_TRACER_DEPENDENCIES=${dependency_file}")
endif()

# Verify the serial reference without the normal Kokkos test main.
add_spectre_executable(Test_DiffuseRenderer EXCLUDE_FROM_ALL
  Test_DiffuseRenderer.cpp)
target_link_libraries(Test_DiffuseRenderer PRIVATE RayTracerCore)
add_dependencies(Test_RayTracer Test_DiffuseRenderer)
add_test(NAME Unit.ParallelAlgorithms.RayTracer.DiffuseRenderer
  COMMAND Test_DiffuseRenderer)
set_tests_properties(Unit.ParallelAlgorithms.RayTracer.DiffuseRenderer
  PROPERTIES LABELS "unit;parallelalgorithms")
# Verify the tiled reference without the normal Kokkos test main.
add_spectre_executable(Test_DiffuseTile EXCLUDE_FROM_ALL
  Test_DiffuseTile.cpp)
target_link_libraries(Test_DiffuseTile PRIVATE RayTracerCore)
add_dependencies(Test_RayTracer Test_DiffuseTile)
add_test(NAME Unit.ParallelAlgorithms.RayTracer.DiffuseTile
  COMMAND Test_DiffuseTile)
set_tests_properties(Unit.ParallelAlgorithms.RayTracer.DiffuseTile
  PROPERTIES LABELS "unit;parallelalgorithms")
add_spectre_executable(Test_PerspectiveFilter EXCLUDE_FROM_ALL
  Test_PerspectiveFilter.cpp)
target_link_libraries(Test_PerspectiveFilter PRIVATE RayTracerCore)
add_dependencies(Test_RayTracer Test_PerspectiveFilter)
add_test(NAME Unit.ParallelAlgorithms.RayTracer.PerspectiveFilter
  COMMAND Test_PerspectiveFilter)
set_tests_properties(Unit.ParallelAlgorithms.RayTracer.PerspectiveFilter
  PROPERTIES LABELS "unit;parallelalgorithms")

add_subdirectory(ScreenTiles)
