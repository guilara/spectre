# Distributed under the MIT License.
# See LICENSE.txt for details.

if(NOT TARGET Kokkos::kokkos)
  return()
endif()

add_spectre_executable(ScreenTiles EXCLUDE_FROM_ALL ScreenTiles.cpp)
target_link_libraries(ScreenTiles PRIVATE Charmxx::main ScreenTileDiagnostics
  DataStructures ErrorHandling Informer Options Parallel Printf Utilities)
