# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY RayTracing)

add_spectre_library(${LIBRARY})

spectre_target_sources(
  ${LIBRARY}
  PRIVATE
  InternalKerrBeamRates.cpp
  KerrSchild.cpp
  )

spectre_target_headers(
  ${LIBRARY}
  INCLUDE_DIRECTORY ${CMAKE_SOURCE_DIR}/src
  HEADERS
  CompactKerrBeamRates.hpp
  CompactKerrGeodesicRates.hpp
  DirectionalKerrSchild.hpp
  GeodesicRates.hpp
  GhBeamRates.hpp
  GhFields.hpp
  GhGeodesicRates.hpp
  InternalKerrBeamRates.hpp
  KerrSchild.hpp
  ThreePlusOneBeamRates.hpp
  ThreePlusOneFields.hpp
  ThreePlusOneGeodesicRates.hpp
  )

target_link_libraries(
  ${LIBRARY}
  PUBLIC
  DataStructures
  ErrorHandling
  Utilities
  )

if (SPECTRE_AUTODIFF)
  spectre_target_sources(
    ${LIBRARY}
    PRIVATE
    CompactKerrBeamRates.cpp
    DirectionalKerrSchild.cpp
    GhBeamRates.cpp
    ThreePlusOneBeamRates.cpp
    )
  target_link_libraries(${LIBRARY} PUBLIC Autodiff)
endif()
