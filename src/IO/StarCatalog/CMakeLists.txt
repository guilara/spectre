# Distributed under the MIT License.
# See LICENSE.txt for details.

spectre_python_add_module(
  StarCatalog
  MODULE_PATH "IO"
  PYTHON_FILES
  Python/__init__.py
  Python/Acquisition.py
  Python/Esa.py
  Python/Foreground.py
  Python/Gaia.py
  Python/PageStream.py
  Python/Pages.py
  Python/Photometry.py
  Python/Prepare.py
  Python/Survey.py
  Python/SurveySource.py
  Python/SurveyImport.py
  Python/SurveyJobs.py
  Python/SurveyCli.py
  Python/Package.py
  Python/SyntheticCatalog.py
  Python/SyntheticPreview.py
  Python/SyntheticSky.py
  )

# Hash2 and precise JSON parsing use recent Boost headers. Keep the
# acquisition package available on older supported Boost installations.
if (Boost_VERSION VERSION_GREATER_EQUAL 1.90)
  add_library(StarCatalog STATIC
    Catalog.cpp
    Catalog.hpp
    CatalogIo.hpp
    ConeIndex.cpp
    ConeIndex.hpp
    KdTree.cpp
    KdTree.hpp
    Lookup.cpp
    Lookup.hpp
    Pages.cpp
    Pages.hpp
    Photometry.cpp
    Photometry.hpp
    ReadObservations.cpp
    ReadObservations.hpp
    Response.cpp
    Resident.cpp
    Resident.hpp
    Response.hpp
    SphericalGeometry.cpp
    SphericalGeometry.hpp
    )
  target_include_directories(StarCatalog PUBLIC ${CMAKE_SOURCE_DIR}/src)
  target_link_libraries(StarCatalog PRIVATE Boost::boost)
  if (CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    set_source_files_properties(
      Photometry.cpp
      Response.cpp
      PROPERTIES
      COMPILE_OPTIONS "-ffp-contract=off")
  endif()
  add_executable(StarImportCatalog ImportCatalog.cpp)
  target_link_libraries(StarImportCatalog PRIVATE StarCatalog)
  add_executable(StarVerifyCatalog
    VerifyCatalog.cpp
    )
  target_link_libraries(StarVerifyCatalog PRIVATE StarCatalog)
  add_executable(StarCheckD1 CheckD1.cpp)
  target_link_libraries(StarCheckD1 PRIVATE StarCatalog)
  add_executable(StarFitCatalog
    FitCatalog.cpp
    )
  target_link_libraries(StarFitCatalog PRIVATE StarCatalog)
  add_subdirectory(Spatial)
endif()
