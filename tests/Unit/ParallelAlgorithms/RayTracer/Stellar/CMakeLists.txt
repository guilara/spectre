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
