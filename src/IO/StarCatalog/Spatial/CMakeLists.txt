# Distributed under the MIT License.
# See LICENSE.txt for details.
cmake_minimum_required(VERSION 3.20)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(Spatial LANGUAGES CXX)
  enable_testing()
  add_library(StarCatalog STATIC IMPORTED)
  set_target_properties(StarCatalog PROPERTIES
    IMPORTED_LOCATION "${CATALOG_ARCHIVE}"
    INTERFACE_INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/../../..")
endif()
add_executable(StarSpatial StarSpatial.cpp)
target_compile_features(StarSpatial PRIVATE cxx_std_20)
target_link_libraries(StarSpatial PRIVATE StarCatalog)
if(BUILD_TESTING OR PROJECT_NAME STREQUAL "Spatial")
  add_test(NAME StarSpatial.closed COMMAND StarSpatial test)
endif()
