# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY_SOURCES
  Test_Admission.cpp
  Test_Capture.cpp
  # Private codec and typed owner injection share the same reader.
  Test_Companion.cpp
  Test_CompactImage.cpp
  Test_GroupedImage.cpp
  Test_ImageOutput.cpp
  Test_InputOptions.cpp
  Test_PerspectiveTiles.cpp
  Test_PhysicalFrame.cpp
  Test_PhysicalOptions.cpp
  Test_DirectBudget.cpp
  Test_AnalyticLaunch.cpp
  Test_LightRebuild.cpp
  Test_LiveFrame.cpp
  Test_OwnerMask.cpp
  Test_Radix.cpp
  Test_Replay.cpp
  Test_ScreenProbe.cpp
  Test_ScreenProtocol.cpp
  Test_ScreenResults.cpp
  Test_ScreenTilesTags.cpp
  )
if(TARGET StellarSynthetic)
  list(APPEND LIBRARY_SOURCES Test_StellarPlan.cpp)
endif()
find_package(OpenSSL QUIET COMPONENTS Crypto)
if(TARGET OpenSSL::Crypto)
  list(APPEND LIBRARY_SOURCES Test_CentersCheckpoint.cpp)
  set_property(SOURCE Test_LightRebuild.cpp APPEND PROPERTY
    COMPILE_DEFINITIONS SPECTRE_SCREEN_CHECKPOINT)
endif()
add_test_library(Test_ScreenTiles "${LIBRARY_SOURCES}")
target_link_libraries(Test_ScreenTiles PRIVATE ScreenTileDiagnostics Options Parallel HDF5::HDF5)
if(TARGET OpenSSL::Crypto)
  target_link_libraries(Test_ScreenTiles PRIVATE OpenSSL::Crypto)
endif()
add_dependencies(Test_ScreenTiles ScreenTiles)

add_executable(TestScreenImage Test_ScreenImage.cpp)
target_link_libraries(TestScreenImage PRIVATE ScreenImage)
if (ENABLE_PYTHON)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.ScreenImage
    COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_ScreenImage.py
    $<TARGET_FILE:TestScreenImage>)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.ScreenImage
    PROPERTIES LABELS "unit;parallel" TIMEOUT 60)
endif()

add_test_library(Test_WriterProtocol "Test_WriterProtocol.cpp")
target_link_libraries(Test_WriterProtocol PRIVATE ScreenWriterProtocol Parallel)

add_custom_command(
  OUTPUT Test_ScreenService.decl.h Test_ScreenService.def.h
  COMMAND ${CHARM_COMPILER} -no-charmrun
    ${CMAKE_CURRENT_SOURCE_DIR}/Test_ScreenService.ci
  DEPENDS Test_ScreenService.ci
  VERBATIM)
add_executable(TestScreenService
  Test_ScreenService.cpp
  WriterFixture.hpp
  Test_ScreenService.decl.h Test_ScreenService.def.h)
target_include_directories(TestScreenService PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
target_link_libraries(TestScreenService PRIVATE
  ScreenWriterService Charmxx::main CharmModuleInit)
add_dependencies(TestScreenService TestScreenImage)
if (ENABLE_PYTHON)
  add_test(NAME Unit.ParallelAlgorithms.ScreenWriter.Service
    COMMAND ${Python_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/Test_ScreenService.py
    ${CMAKE_BINARY_DIR}/bin/charmrun
    $<TARGET_FILE:TestScreenService> $<TARGET_FILE:TestScreenImage>)
  set_tests_properties(Unit.ParallelAlgorithms.ScreenWriter.Service
    PROPERTIES LABELS "unit;parallel" TIMEOUT 150 PROCESSORS 4)
endif()

add_spectre_executable(TestScreenObserver EXCLUDE_FROM_ALL
  Test_ScreenObserver.cpp
  )
target_link_libraries(TestScreenObserver PRIVATE Charmxx::main
  ScreenWriterService Observer DataStructures ErrorHandling Informer Options
  Parallel Printf Utilities)
add_dependencies(TestScreenObserver TestScreenImage)
if (ENABLE_PYTHON)
  add_test(NAME Unit.ParallelAlgorithms.ScreenWriter.Observer
    COMMAND ${Python_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/Test_ScreenObserver.py
    ${CMAKE_BINARY_DIR}/bin/charmrun
    $<TARGET_FILE:TestScreenObserver> $<TARGET_FILE:TestScreenImage>)
  set_tests_properties(Unit.ParallelAlgorithms.ScreenWriter.Observer
    PROPERTIES LABELS "unit;parallel" TIMEOUT 90 PROCESSORS 4)
endif()

if (ENABLE_PYTHON)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.ImageTransport
    COMMAND ${Python_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/Test_ImageTransport.py
    ${CMAKE_BINARY_DIR}/bin/charmrun
    $<TARGET_FILE:ScreenTiles> $<TARGET_FILE:TestScreenImage>
    ${CMAKE_SOURCE_DIR}/tests/InputFiles/RayTracing)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.ImageTransport
    PROPERTIES LABELS "unit;parallel" TIMEOUT 180 PROCESSORS 4)
endif()

if (ENABLE_PYTHON)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.InputPublication
    COMMAND ${Python_EXECUTABLE} -B
    ${CMAKE_CURRENT_SOURCE_DIR}/Test_InputOptions.py
    ${CMAKE_BINARY_DIR}/bin/charmrun
    $<TARGET_FILE:ScreenTiles> $<TARGET_FILE:TestScreenImage>
    ${CMAKE_SOURCE_DIR}/tests/InputFiles/RayTracing)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.InputPublication
    PROPERTIES LABELS "unit;parallel" TIMEOUT 180 PROCESSORS 2)
endif()

# Explicit private driver only. Never register a physical check with CTest.
add_spectre_executable(ScreenOwnerCheck EXCLUDE_FROM_ALL ScreenOwnerCheck.cpp)
target_link_libraries(ScreenOwnerCheck PRIVATE
  ScreenTileDiagnostics Options Parallel HDF5::HDF5)

if(TARGET StellarSynthetic)
  add_executable(TestStellarFrame EXCLUDE_FROM_ALL Test_StellarFrame.cpp)
  target_link_libraries(TestStellarFrame PRIVATE StellarFrame
    RayTracerCore yaml-cpp::yaml-cpp)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.StellarFrame
    COMMAND TestStellarFrame
    ${CMAKE_SOURCE_DIR}/tests/InputFiles/RayTracing/ScreenStars.yaml)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.StellarFrame
    PROPERTIES LABELS "unit;parallelalgorithms" TIMEOUT 30)
  add_dependencies(unit-tests TestStellarFrame)
endif()

if(TARGET StellarSynthetic)
  add_executable(TestStellarReplay EXCLUDE_FROM_ALL Test_StellarReplay.cpp)
  target_link_libraries(TestStellarReplay PRIVATE StellarFrame)
endif()

if(TARGET StellarFrame)
  add_executable(TestStellarCatalog EXCLUDE_FROM_ALL Test_StellarCatalog.cpp)
  target_link_libraries(TestStellarCatalog PRIVATE StellarFrame)
endif()

if(TARGET StellarSynthetic)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.TileMesh COMMAND TestTileWork +p1 mesh)
  add_custom_command(
    OUTPUT Test_TileWork.decl.h Test_TileWork.def.h
    COMMAND ${CHARM_COMPILER} -no-charmrun
      ${CMAKE_CURRENT_SOURCE_DIR}/Test_TileWork.ci
    DEPENDS Test_TileWork.ci VERBATIM)
  add_spectre_executable(TestTileWork EXCLUDE_FROM_ALL Test_TileWork.cpp Test_TileMesh.cpp
    Test_TileWork.decl.h Test_TileWork.def.h)
  target_include_directories(TestTileWork PRIVATE ${CMAKE_CURRENT_BINARY_DIR})
  target_link_libraries(TestTileWork PRIVATE ScreenTileProtocol
    Charmxx::main CharmModuleInit)
  add_dependencies(unit-tests TestTileWork)
  foreach(n RANGE 1 2)
    add_test(NAME Unit.ParallelAlgorithms.RayTracer.TileWork${n}
      COMMAND TestTileWork +p${n})
    set_tests_properties(Unit.ParallelAlgorithms.RayTracer.TileWork${n}
      PROPERTIES PROCESSORS ${n} LABELS "unit;parallel" TIMEOUT 120)
  endforeach()
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.TileMesh
    PROPERTIES LABELS "unit;parallel" TIMEOUT 120)
endif()
