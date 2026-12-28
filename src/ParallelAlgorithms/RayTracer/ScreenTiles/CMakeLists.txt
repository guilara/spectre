# Distributed under the MIT License.
# See LICENSE.txt for details.

add_spectre_library(ScreenTileProtocol)
spectre_target_sources(ScreenTileProtocol PRIVATE
  Admission.cpp
  CompactImage.cpp
  GroupedImage.cpp
  PhysicalFrame.cpp
  PhysicalOptions.cpp
  DirectBudget.cpp
  AnalyticLaunch.cpp
  LiveFrame.cpp
  OwnerMask.cpp
  Radix.cpp
  ScreenProtocol.cpp
  ScreenResults.cpp
  )
spectre_target_headers(ScreenTileProtocol
  INCLUDE_DIRECTORY ${CMAKE_SOURCE_DIR}/src
  HEADERS
  Admission.hpp
  CompactImage.hpp
  GroupedImage.hpp
  PhysicalFrame.hpp
  DirectBudget.hpp
  AnalyticLaunch.hpp
  LiveFrame.hpp
  OwnerMask.hpp
  Radix.hpp
  Components.hpp
  OptionTags.hpp
  ScreenProtocol.hpp
  ScreenResults.hpp
  Tags.hpp
  )
target_link_libraries(ScreenTileProtocol PUBLIC RayTracerCore Parallel Options)

set_property(SOURCE GroupedImage.cpp CompactImage.cpp PhysicalFrame.cpp AnalyticLaunch.cpp LiveFrame.cpp Radix.cpp ScreenProtocol.cpp ScreenResults.cpp
  APPEND PROPERTY COMPILE_OPTIONS -fno-reciprocal-math -ffp-contract=off)

add_subdirectory(Actions)
add_subdirectory(Diagnostics)
