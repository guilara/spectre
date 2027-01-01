# Distributed under the MIT License.
# See LICENSE.txt for details.

add_executable(Test_StellarKernel EXCLUDE_FROM_ALL Test_Kernel.cpp)
target_link_libraries(Test_StellarKernel PRIVATE StellarKernel)
add_test(NAME Unit.ParallelAlgorithms.RayTracer.StellarKernel
  COMMAND Test_StellarKernel)
set_tests_properties(Unit.ParallelAlgorithms.RayTracer.StellarKernel
  PROPERTIES LABELS "unit;parallelalgorithms")
if(TARGET unit-tests)
  add_dependencies(unit-tests Test_StellarKernel)
endif()

if(TARGET StellarSynthetic)
  add_executable(Test_StellarSynthetic EXCLUDE_FROM_ALL Test_SyntheticSky.cpp)
  target_link_libraries(Test_StellarSynthetic PRIVATE StellarSynthetic)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.StellarSynthetic
    COMMAND Test_StellarSynthetic)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.StellarSynthetic
    PROPERTIES LABELS "unit;parallelalgorithms")
  if(TARGET unit-tests)
    add_dependencies(unit-tests Test_StellarSynthetic)
  endif()
endif()

if(TARGET StellarSynthetic)
  find_package(Threads REQUIRED)
  add_executable(Test_StellarSpatial EXCLUDE_FROM_ALL Test_Spatial.cpp)
  target_link_libraries(Test_StellarSpatial PRIVATE StellarSynthetic Threads::Threads)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.StellarSpatial
    COMMAND Test_StellarSpatial)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.StellarSpatial
    PROPERTIES LABELS "unit;parallelalgorithms")
  if(TARGET unit-tests)
    add_dependencies(unit-tests Test_StellarSpatial)
  endif()
endif()

if(TARGET StellarSynthetic)
  add_executable(TestSyntheticIndex EXCLUDE_FROM_ALL Test_SyntheticIndex.cpp)
  target_link_libraries(TestSyntheticIndex PRIVATE StellarSynthetic)
  target_link_libraries(TestSyntheticIndex PRIVATE Boost::boost Threads::Threads)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.SyntheticIndex
    COMMAND TestSyntheticIndex)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.SyntheticIndex
    PROPERTIES LABELS "unit;parallelalgorithms")
  add_dependencies(unit-tests TestSyntheticIndex)
endif()

if(TARGET StellarSynthetic)
  find_package(Threads REQUIRED)
  add_executable(Test_StellarEllipticalBeam EXCLUDE_FROM_ALL
    Test_EllipticalBeam.cpp)
  target_link_libraries(Test_StellarEllipticalBeam PRIVATE
    StellarSynthetic Threads::Threads)
  add_test(NAME Unit.ParallelAlgorithms.RayTracer.StellarEllipticalBeam
    COMMAND Test_StellarEllipticalBeam)
  set_tests_properties(Unit.ParallelAlgorithms.RayTracer.StellarEllipticalBeam
    PROPERTIES LABELS "unit;parallelalgorithms")
  if(TARGET unit-tests)
    add_dependencies(unit-tests Test_StellarEllipticalBeam)
  endif()
endif()
