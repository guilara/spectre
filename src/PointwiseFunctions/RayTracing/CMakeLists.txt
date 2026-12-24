# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY RayTracing)

add_spectre_library(${LIBRARY})

spectre_target_sources(
  ${LIBRARY}
  PRIVATE
  KerrSchild.cpp
  )

spectre_target_headers(
  ${LIBRARY}
  INCLUDE_DIRECTORY ${CMAKE_SOURCE_DIR}/src
  HEADERS
  DirectionalKerrSchild.hpp
  KerrSchild.hpp
  )

target_link_libraries(
  ${LIBRARY}
  PUBLIC
  DataStructures
  Utilities
  )

if (SPECTRE_AUTODIFF)
  spectre_target_sources(
    ${LIBRARY}
    PRIVATE
    DirectionalKerrSchild.cpp
    )
  target_link_libraries(${LIBRARY} PUBLIC Autodiff PRIVATE ErrorHandling)
endif()
