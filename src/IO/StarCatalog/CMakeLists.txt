# Distributed under the MIT License.
# See LICENSE.txt for details.

spectre_python_add_module(
  StarCatalog
  MODULE_PATH "IO"
  PYTHON_FILES
  Python/__init__.py
  Python/Acquisition.py
  Python/Esa.py
  Python/Gaia.py
  Python/Prepare.py
  )

# Hash2 and precise JSON parsing use recent Boost headers. Keep the
# acquisition package available on older supported Boost installations.
if (Boost_VERSION VERSION_GREATER_EQUAL 1.90)
  add_library(StarCatalog STATIC
    Catalog.cpp
    Catalog.hpp
    ConeIndex.cpp
    ConeIndex.hpp
    KdTree.cpp
    KdTree.hpp
    ReadObservations.cpp
    ReadObservations.hpp
    SphericalGeometry.cpp
    SphericalGeometry.hpp
    )
  target_include_directories(StarCatalog PUBLIC ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(StarCatalog PRIVATE Boost::boost)
endif()
