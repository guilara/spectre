# Distributed under the MIT License.
# See LICENSE.txt for details.

foreach(module BeamDirections BeamHistory BeamOracle)
  spectre_add_python_bindings_test(
    "Unit.Visualization.Python.${module}"
    Test_${module}.py
    "unit;visualization;python"
    PyRayTracer
    TIMEOUT 10)
endforeach()
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamCritical"
  Test_BeamCritical.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamVariation"
  Test_BeamVariation.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamMacro"
  Test_BeamMacro.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamSpatial"
  Test_BeamSpatial.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamJoint"
  Test_BeamJoint.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamPair"
  Test_BeamPair.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamDepth"
  Test_BeamDepth.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamHermite"
  Test_BeamHermite.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamSpin"
  Test_BeamSpin.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamBoundary"
  Test_BeamBoundary.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamCombined"
  Test_BeamCombined.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamMissedSky"
  Test_BeamMissedSky.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamLocalized"
  Test_BeamLocalized.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamTransfer"
  Test_BeamTransfer.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamHoldout"
  Test_BeamHoldout.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamContinuous"
  Test_BeamContinuous.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamPhase"
  Test_BeamPhase.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamReversal"
  Test_BeamReversal.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamRepair"
  Test_BeamRepair.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamCalibration"
  Test_BeamCalibration.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamNeighbors"
  Test_BeamNeighbors.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
spectre_add_python_bindings_test(
  "Unit.Visualization.Python.BeamValidation"
  Test_BeamValidation.py
  "unit;visualization;python"
  PyRayTracer
  TIMEOUT 120)
