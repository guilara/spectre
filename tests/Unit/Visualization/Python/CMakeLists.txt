# Distributed under the MIT License.
# See LICENSE.txt for details.

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.ElementIdToParaview"
  Test_ElementIdToParaview.py
  "unit;visualization;python"
  None)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.GenerateTetrahedralConnectivity"
  Test_GenerateTetrahedralConnectivity.py
  "unit;visualization;python"
  None)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.GenerateXdmf"
  Test_GenerateXdmf.py
  "unit;visualization;python"
  None)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotAlongLine"
  Test_PlotAlongLine.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotCce"
  Test_PlotCce.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotControlSystem"
  Test_PlotControlSystem.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotDatFile"
  Test_PlotDatFile.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotEccentricityControl"
  Test_PlotEccentricityControl.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotEllipticConvergence"
  Test_PlotEllipticConvergence.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotMemoryMonitors"
  Test_PlotMemoryMonitors.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotPowerMonitors"
  Test_PlotPowerMonitors.py
  "unit;visualization;python"
  PyEvolutionSystemsGeneralizedHarmonic
  TIMEOUT 30)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotSizeControl"
  Test_PlotSizeControl.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotSlice"
  Test_PlotSlice.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.PlotTrajectories"
  Test_PlotTrajectories.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.ReadInputFile"
  Test_ReadInputFile.py
  "unit;visualization;python"
  None)

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.Render1D"
  Test_Render1D.py
  "unit;visualization;python"
  None
  TIMEOUT 10)

# The ray tracer is only built with Kokkos
set(RENDER_BEAMS_DEPENDENCY None)
if (TARGET Kokkos::kokkos)
  set(RENDER_BEAMS_DEPENDENCY PyRayTracer)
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
    "Unit.Visualization.Python.BeamRefinement"
    Test_BeamRefinement.py
    "unit;visualization;python"
    PyRayTracer
    TIMEOUT 120)
  spectre_add_python_bindings_test(
    "Unit.Visualization.Python.BeamValidation"
    Test_BeamValidation.py
    "unit;visualization;python"
    PyRayTracer
    TIMEOUT 120)
  spectre_add_python_bindings_test(
    "Unit.Visualization.Python.RenderBlackHole"
    Test_RenderBlackHole.py
    "unit;visualization;python"
    PyRayTracer
    TIMEOUT 60)
endif()

spectre_add_python_bindings_test(
  "Unit.Visualization.Python.RenderBeams"
  Test_RenderBeams.py
  "unit;visualization;python"
  ${RENDER_BEAMS_DEPENDENCY}
  TIMEOUT 60)

if(BUILD_PYTHON_BINDINGS)
  # Test_PlotPowerMonitors imports the ScalarWave bindings for the '--sh' SW
  # and CSW paths, in addition to the GeneralizedHarmonic ones it declares
  # above. spectre_add_python_bindings_test takes only a single
  # PY_MODULE_DEPENDENCY, so declare the second module here
  add_dependencies(unit-tests PyEvolutionSystemsScalarWave)
endif()

add_subdirectory(Render3D)
