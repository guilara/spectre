# Distributed under the MIT License.
# See LICENSE.txt for details.

if (ENABLE_PYTHON)
  foreach(module Acquisition Gaia Prepare)
    spectre_add_python_test(
      "Unit.IO.StarCatalog.${module}"
      "Test_${module}.py"
      "Unit;IO;Python"
      None
      TIMEOUT 20)
  endforeach()
endif()

if (TARGET StarCatalog)
  foreach(module ReadObservations SphericalGeometry ConeIndex)
    add_executable(TestStar${module} Test_${module}.cpp)
    target_link_libraries(TestStar${module} PRIVATE StarCatalog)
  endforeach()
  add_test(NAME Unit.IO.StarCatalog.Index COMMAND TestStarConeIndex)
  if (ENABLE_PYTHON)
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
