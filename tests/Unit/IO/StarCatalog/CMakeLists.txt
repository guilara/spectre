# Distributed under the MIT License.
# See LICENSE.txt for details.

if (ENABLE_PYTHON)
  foreach(module Acquisition Gaia Prepare)
    spectre_add_python_test(
      "Unit.IO.StarCatalog.${module}"
      "Test_${module}.py"
      "Unit;IO;Python"
      None
      TIMEOUT 20)
  endforeach()
endif()
