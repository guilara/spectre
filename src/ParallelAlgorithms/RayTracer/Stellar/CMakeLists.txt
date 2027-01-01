# Distributed under the MIT License.
# See LICENSE.txt for details.

add_library(StellarKernel STATIC Kernel.cpp Kernel.hpp OrderedRuns.hpp)
target_include_directories(StellarKernel PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(StellarKernel PUBLIC cxx_std_17)

if(Boost_VERSION VERSION_GREATER_EQUAL 1.90)
  add_library(StellarSynthetic STATIC SyntheticIndex.cpp Spatial.cpp SyntheticSky.cpp SyntheticSky.hpp Window.cpp Window.hpp TiledMesh.cpp TiledMesh.hpp)
  target_compile_features(StellarSynthetic PUBLIC cxx_std_20)
  target_link_libraries(StellarSynthetic PUBLIC StellarKernel PRIVATE Boost::boost)
endif()

if(TARGET StellarSynthetic)
  add_executable(StarSyntheticIndex
    ${CMAKE_SOURCE_DIR}/src/IO/StarCatalog/Spatial/StarSyntheticIndex.cpp)
  target_link_libraries(StarSyntheticIndex PRIVATE StellarSynthetic)
endif()
