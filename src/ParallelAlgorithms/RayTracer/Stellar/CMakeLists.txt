# Distributed under the MIT License.
# See LICENSE.txt for details.

add_library(StellarKernel STATIC Kernel.cpp Kernel.hpp)
target_include_directories(StellarKernel PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(StellarKernel PUBLIC cxx_std_17)
