# Distributed under the MIT License.
# See LICENSE.txt for details.

set(LIBRARY "PyVisualization")

spectre_python_add_module(
  Visualization
  PYTHON_FILES
  __init__.py
  # Legacy study entry points live alongside the production modules.
  BeamCalibration.py
  BeamRepair.py
  BeamReversal.py
  BeamContinuous.py
  BeamHoldout.py
  BeamTransfer.py
  BeamLocalized.py
  BeamMissedSky.py
  BeamCombined.py
  BeamBoundary.py
  BeamSpin.py
  BeamCritical.py
  BeamDepth.py
  BeamJoint.py
  BeamVariation.py
  BeamSpatial.py
  BeamMacro.py
  BeamPair.py
  BeamHermite.py
  BeamOracle.py
  BeamDirections.py
  BeamPhase.py
  BeamNeighbors.py
  BeamRefinement.py
  BeamValidation.py
  ElementIdToParaview.py
  GenerateTetrahedralConnectivity.py
  GenerateXdmf.py
  Plot.py
  PlotAlongLine.py
  PlotCce.py
  PlotControlSystem.py
  PlotDatFile.py
  PlotEccentricityControl.py
  PlotEllipticConvergence.py
  PlotMemoryMonitors.py
  PlotPowerMonitors.py
  PlotSizeControl.py
  PlotSlice.py
  PlotTrajectories.py
  plots.mplstyle
  ReadInputFile.py
  Render1D.py
  RenderBeams.py
  RenderBlackHole.py
  RenderImage.py
)

add_subdirectory(Render3D)
add_subdirectory(Research)
