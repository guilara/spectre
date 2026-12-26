# Distributed under the MIT License.
# See LICENSE.txt for details.

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python"
  Test_RayTracer.py
  "Unit;Python"
  PyRayTracer)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.ReferenceRays"
  Test_ReferenceRays.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.TraceBeams"
  Test_TraceBeams.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 10)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.TraceSession"
  Test_TraceSession.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 15)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.Screen"
  Test_Screen.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 15)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.Diffuse"
  Test_Diffuse.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 15)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.ReadBeams"
  Test_ReadBeams.py
  "Unit;Python"
  PyRayTracer)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.KerrSolver"
  Test_KerrSolver.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 30)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.CameraSequence"
  Test_CameraSequence.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 30)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.Timelike"
  Test_Timelike.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 30)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.Transport"
  Test_Transport.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 30)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.ReadEvents"
  Test_ReadEvents.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 30)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.SourcePatch"
  Test_SourcePatch.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 30)
spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.SphericalFilter"
  Test_SphericalFilter.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 15)

spectre_add_python_bindings_test(
  "Unit.RayTracer.Python.SphericalCorrection"
  Test_SphericalCorrection.py
  "Unit;Python"
  PyRayTracer
  TIMEOUT 15)
