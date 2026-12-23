# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY "Test_RayTracerResearch")

set(LIBRARY_SOURCES
  Test_BeamVariation.cpp
  Test_BlockError.cpp
  Test_KerrJet.cpp
  Test_KerrVariation.cpp
  )

add_test_library(${LIBRARY} "${LIBRARY_SOURCES}")

target_link_libraries(
  ${LIBRARY}
  PRIVATE
  RayTracer
  )
