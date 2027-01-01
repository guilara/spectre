# Distributed under the MIT License.
# See LICENSE.txt for details.

if (ENABLE_PYTHON)
  foreach(module Acquisition Esa Gaia Package PageStream Prepare SyntheticSky)
    spectre_add_python_test(
      "Unit.IO.StarCatalog.${module}"
      "Test_${module}.py"
      "Unit;IO;Python"
      None
      TIMEOUT 20)
  endforeach()
endif()

if (TARGET StarCatalog)
  foreach(module ReadObservations SphericalGeometry ConeIndex Catalog
      KdTree Photometry Lookup Pages Response)
    add_executable(TestStar${module} Test_${module}.cpp)
    target_link_libraries(TestStar${module} PRIVATE StarCatalog)
  endforeach()
  add_test(NAME Unit.IO.StarCatalog.Index COMMAND TestStarConeIndex)
  add_test(NAME Unit.IO.StarCatalog.Photometry COMMAND TestStarPhotometry)
  set_tests_properties(Unit.IO.StarCatalog.Photometry
    PROPERTIES LABELS "unit;io" TIMEOUT 30)
  if (ENABLE_PYTHON)
    add_test(NAME Unit.IO.StarCatalog.Survey
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_Survey.py
        $<TARGET_FILE_DIR:StarImportCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.Survey PROPERTIES
      ENVIRONMENT "PYTHONPATH=${PYTHONPATH}" LABELS "unit;io" TIMEOUT 300)
    add_test(NAME Unit.IO.StarCatalog.Response
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/Test_Response.py
      $<TARGET_FILE:TestStarResponse> $<TARGET_FILE:TestStarCatalog>
      $<TARGET_FILE:TestStarKdTree> $<TARGET_FILE:StarFitCatalog>
      $<TARGET_FILE:StarVerifyCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.Response
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 60)
    add_test(NAME Unit.IO.StarCatalog.Lookup
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_Lookup.py
      $<TARGET_FILE:TestStarLookup> $<TARGET_FILE:TestStarCatalog>
      $<TARGET_FILE:TestStarKdTree> $<TARGET_FILE:StarFitCatalog>
      $<TARGET_FILE:StarVerifyCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.Lookup
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 60)
    add_test(NAME Unit.IO.StarCatalog.Foreground
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/Test_Foreground.py
      $<TARGET_FILE:StarVerifyCatalog> $<TARGET_FILE:TestStarCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.Foreground
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 30)
    add_test(NAME Unit.IO.StarCatalog.FitCatalog
      COMMAND ${Python_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/Test_Photometry.py
      $<TARGET_FILE:StarFitCatalog> $<TARGET_FILE:TestStarCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.FitCatalog
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 30)
    add_test(NAME Unit.IO.StarCatalog.Spatial
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_Spatial.py
      $<TARGET_FILE:StarSpatial> $<TARGET_FILE:TestStarCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.Spatial
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 30)
    add_test(NAME Unit.IO.StarCatalog.KdTree
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_KdTree.py
      $<TARGET_FILE:TestStarKdTree> $<TARGET_FILE:TestStarCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.KdTree
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 60)
    add_test(NAME Unit.IO.StarCatalog.Catalog
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_Catalog.py
      $<TARGET_FILE:TestStarCatalog>)
    set_tests_properties(Unit.IO.StarCatalog.Catalog
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 60)
    add_test(NAME Unit.IO.StarCatalog.Pages
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_Pages.py
      $<TARGET_FILE:TestStarPages>)
    set_tests_properties(Unit.IO.StarCatalog.Pages
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 30)
    add_test(NAME Unit.IO.StarCatalog.Native
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_Native.py
      $<TARGET_FILE:TestStarReadObservations>)
    add_test(NAME Unit.IO.StarCatalog.Geometry
      COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Test_Geometry.py
      $<TARGET_FILE:TestStarSphericalGeometry>)
    set_tests_properties(
      Unit.IO.StarCatalog.Native Unit.IO.StarCatalog.Geometry
      PROPERTIES ENVIRONMENT "PYTHONPATH=${PYTHONPATH}"
      LABELS "unit;io" TIMEOUT 30)
  endif()
  set_tests_properties(Unit.IO.StarCatalog.Index
    PROPERTIES LABELS "unit;io" TIMEOUT 30)
endif()

if(TARGET StarCatalog)
  find_package(Threads REQUIRED)
  add_executable(TestStarResident EXCLUDE_FROM_ALL Test_Resident.cpp)
  target_link_libraries(TestStarResident PRIVATE StarCatalog Threads::Threads)
  add_test(NAME Unit.IO.StarCatalog.Resident COMMAND TestStarResident)
  set_tests_properties(Unit.IO.StarCatalog.Resident PROPERTIES LABELS "unit;io")
  add_dependencies(unit-tests TestStarResident)
endif()
