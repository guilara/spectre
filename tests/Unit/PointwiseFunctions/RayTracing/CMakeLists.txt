# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY "Test_RayTracing")

set(LIBRARY_SOURCES
  Test_GhGeodesicRates.cpp
  Test_KerrSchild.cpp
  )

if (SPECTRE_AUTODIFF)
  list(APPEND LIBRARY_SOURCES Test_DirectionalKerrSchild.cpp
    Test_GhBeamRates.cpp
    )
endif()

add_test_library(${LIBRARY} "${LIBRARY_SOURCES}")

target_link_libraries(
  ${LIBRARY}
  PRIVATE
  GeneralRelativity
  GeneralRelativitySolutions
  RayTracing
)
