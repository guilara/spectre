# Distributed under the MIT License.
# See LICENSE.txt for details.

add_spectre_library(ScreenTileProtocol)
spectre_target_sources(ScreenTileProtocol PRIVATE
  Admission.cpp
  Capture.cpp
  CentersCheckpoint.cpp
  CompactImage.cpp
  GroupedImage.cpp
  ImageOutput.cpp
  ImageTransport.cpp
  InputOptions.cpp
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
  Capture.hpp
  CentersCheckpoint.hpp
  Deadline.hpp
  ColoredCheckerboard.hpp
  CompactImage.hpp
  GroupedImage.hpp
  ImageOutput.hpp
  ImageTransport.hpp
  PhysicalFrame.hpp
  DirectBudget.hpp
  AnalyticLaunch.hpp
  LiveFrame.hpp
  OwnerCapture.hpp
  OwnerMask.hpp
  Radix.hpp
  Rendering.hpp
  Retention.hpp
  Components.hpp
  OptionTags.hpp
  ScreenProtocol.hpp
  ScreenResults.hpp
  Tags.hpp
  )
target_link_libraries(ScreenTileProtocol PUBLIC RayTracerCore Parallel Options)

set_property(SOURCE GroupedImage.cpp CompactImage.cpp PhysicalFrame.cpp
  AnalyticLaunch.cpp LiveFrame.cpp Radix.cpp ScreenProtocol.cpp
  ScreenResults.cpp
  APPEND PROPERTY COMPILE_OPTIONS -fno-reciprocal-math -ffp-contract=off)

# Keep ordinary renders available on systems without libcrypto.
find_package(OpenSSL QUIET COMPONENTS Crypto)
if(TARGET OpenSSL::Crypto)
  target_link_libraries(ScreenTileProtocol PRIVATE OpenSSL::Crypto)
  target_compile_definitions(ScreenTileProtocol PRIVATE
    SPECTRE_SCREEN_CHECKPOINT)
endif()

if(TARGET StellarSynthetic)
  spectre_target_sources(ScreenTileProtocol PRIVATE
    StellarRun.cpp StellarSelection.cpp StellarPlan.cpp)
  spectre_target_headers(ScreenTileProtocol INCLUDE_DIRECTORY ${CMAKE_SOURCE_DIR}/src
    HEADERS StellarFrame.hpp StellarRun.hpp StellarPlan.hpp)
  target_compile_definitions(ScreenTileProtocol PUBLIC SPECTRE_SCREEN_STELLAR)
  target_link_libraries(ScreenTileProtocol PUBLIC StellarFrame)
  set_property(SOURCE StellarRun.cpp StellarSelection.cpp StellarPlan.cpp APPEND PROPERTY COMPILE_OPTIONS
    -fno-reciprocal-math -ffp-contract=off)
endif()

add_subdirectory(Actions)
add_subdirectory(Diagnostics)

add_library(ScreenImage STATIC
  ScreenImage.cpp
  ScreenImage.hpp
  ScreenReader.cpp
  ScreenStorage.cpp
  ScreenStorage.hpp
  ScreenWriter.cpp
  )
target_include_directories(ScreenImage PUBLIC ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(ScreenImage PRIVATE HDF5::HDF5)
if (CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
  target_compile_options(ScreenImage PRIVATE -fno-fast-math -ffp-contract=off)
endif()

add_library(ScreenWriterProtocol STATIC
  WriterProtocol.cpp
  WriterProtocol.hpp
  )
target_link_libraries(ScreenWriterProtocol PUBLIC ScreenImage)

add_custom_command(
  OUTPUT ScreenService.decl.h ScreenService.def.h
  COMMAND ${CHARM_COMPILER} -no-charmrun
    ${CMAKE_CURRENT_SOURCE_DIR}/ScreenService.ci
  DEPENDS ScreenService.ci
  VERBATIM)
add_library(ScreenWriterService STATIC
  ScreenService.cpp
  ScreenMessages.hpp
  ScreenObserver.hpp
  ScreenService.decl.h ScreenService.def.h)
target_include_directories(ScreenWriterService PUBLIC
  ${CMAKE_CURRENT_BINARY_DIR})
target_link_libraries(ScreenWriterService PUBLIC
  ScreenWriterProtocol Charmxx::charmxx)
target_link_libraries(ScreenTileProtocol PUBLIC ScreenWriterService)

if(TARGET StellarSynthetic)
  add_library(StellarFrame STATIC StellarFrame.cpp StellarFrame.hpp)
  target_link_libraries(StellarFrame PUBLIC ScreenImage StellarSynthetic StarCatalog
    yaml-cpp::yaml-cpp)
endif()
