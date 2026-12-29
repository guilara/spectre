# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY_SOURCES
  Test_Admission.cpp
  Test_CompactImage.cpp
  Test_GroupedImage.cpp
  Test_PerspectiveTiles.cpp
  Test_PhysicalFrame.cpp
  Test_PhysicalOptions.cpp
  Test_DirectBudget.cpp
  Test_AnalyticLaunch.cpp
  Test_LiveFrame.cpp
  Test_OwnerMask.cpp
  Test_Radix.cpp
  Test_Replay.cpp
  Test_ScreenProbe.cpp
  Test_ScreenProtocol.cpp
  Test_ScreenResults.cpp
  Test_ScreenTilesTags.cpp
  )
add_test_library(Test_ScreenTiles "${LIBRARY_SOURCES}")
target_link_libraries(Test_ScreenTiles PRIVATE ScreenTileDiagnostics Options Parallel)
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
