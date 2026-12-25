# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY "Test_RayTracing")

set(LIBRARY_SOURCES
  Test_CompactKerrGeodesicRates.cpp
  Test_GhGeodesicRates.cpp
  Test_InternalKerrBeamRates.cpp
  Test_KerrSchild.cpp
  Test_ThreePlusOneGeodesicRates.cpp
  )

if (SPECTRE_AUTODIFF)
  list(APPEND LIBRARY_SOURCES Test_DirectionalKerrSchild.cpp
    Test_CompactKerrBeamRates.cpp
    Test_GhBeamRates.cpp
    Test_ThreePlusOneBeamRates.cpp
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
