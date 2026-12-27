# Distributed under the MIT License.
# See LICENSE.txt for details.

add_spectre_library(ScreenTileDiagnostics)
spectre_target_sources(ScreenTileDiagnostics PRIVATE
  Replay.cpp
  ScreenProbe.cpp
  Synthetic.cpp
  )
spectre_target_headers(ScreenTileDiagnostics
  INCLUDE_DIRECTORY ${CMAKE_SOURCE_DIR}/src
  HEADERS
  Replay.hpp
  ScreenProbe.hpp
  )
target_link_libraries(ScreenTileDiagnostics PUBLIC ScreenTileProtocol)

set_property(SOURCE
  Replay.cpp ScreenProbe.cpp Synthetic.cpp
  APPEND PROPERTY COMPILE_OPTIONS -fno-reciprocal-math -ffp-contract=off)
