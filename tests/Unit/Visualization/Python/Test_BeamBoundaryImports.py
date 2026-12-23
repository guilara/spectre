# Distributed under the MIT License.
# See LICENSE.txt for details.

import ast
import importlib
import pickle
import runpy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import click
from click.testing import CliRunner

from spectre import __main__
from spectre.__main__ import cli

STUDIES = """
BeamBoundary BeamCalibration BeamCombined BeamContinuous BeamCritical
BeamDepth BeamDirections BeamHermite BeamHoldout BeamJoint BeamLocalized
BeamMacro BeamMissedSky BeamNeighbors BeamOracle BeamPair BeamPhase
BeamRepair BeamReversal BeamSpatial BeamSpin BeamTransfer BeamValidation
BeamVariation
""".split()


def study_dependencies(source):
    """Find study names even in local imports and literal dynamic imports."""
    forbidden = set(STUDIES) | {"Research"}
    found = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.ImportFrom):
            found.update((node.module or "").split("."))
        if isinstance(node, ast.alias):
            found.update(node.name.split("."))
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            found.update(node.value.split("."))
    return found & forbidden


class TestBeamBoundaryImports(unittest.TestCase):
    def test_dependencies(self):
        for name in [
            "RayTracer",
            "RayTracer.ReadBeams",
            "Visualization",
            "Visualization.RenderBeams",
            "Visualization.RenderBlackHole",
            "Visualization.BeamRefinement",
        ]:
            module = importlib.import_module("spectre." + name)
            self.assertFalse(
                study_dependencies(Path(module.__file__).read_text()), name
            )
        self.assertEqual(
            study_dependencies(
                "def hidden():\n"
                "    from . import BeamRepair\n"
                "    importlib.import_module('spectre.Visualization.Research')"
            ),
            {"BeamRepair", "Research"},
        )

    def test_help(self):
        runner = CliRunner()
        for args in [["--help"], ["render-black-hole", "--help"]]:
            with patch.object(cli, "get_command", wraps=cli.get_command) as get:
                result = runner.invoke(cli, args)
            for call in get.call_args_list:
                self.assertNotIn(call.args[1], __main__._BEAM_STUDIES)
            self.assertEqual(result.exit_code, 0, result.exception)
            self.assertIn("render-black-hole", result.output)
            if len(args) == 1:
                for name in cli.list_commands(None):
                    if name in __main__._BEAM_STUDIES:
                        self.assertIn(name, result.output)

    def test_missing_study(self):
        missing = ModuleNotFoundError(name="spectre.Visualization.Research")
        with patch("importlib.import_module", side_effect=missing):
            with self.assertRaisesRegex(
                click.ClickException, "requires .*BeamRepair"
            ):
                cli.get_command(None, "study-beam-repair")
        broken = ModuleNotFoundError(name="spectre.RayTracer._Pybindings")
        with patch("importlib.import_module", side_effect=broken):
            with self.assertRaises(ModuleNotFoundError) as error:
                cli.get_command(None, "study-beam-repair")
        self.assertIs(error.exception, broken)

    def test_module_identity(self):
        for name in STUDIES:
            legacy = "spectre.Visualization." + name
            old = importlib.import_module(legacy)
            new = importlib.import_module(
                "spectre.Visualization.Research." + name
            )
            self.assertIs(old, new)
            self.assertEqual(Path(new.__file__).parent.name, "Research")
            with patch.object(old, "_probe", 17, create=True):
                self.assertEqual(new._probe, 17)
            self.assertFalse(hasattr(new, "_probe"))
            # Verify the script entry without starting a study.
            path = Path(new.__file__).parents[1] / (name + ".py")
            with patch.object(runpy, "run_module") as run:
                runpy.run_path(str(path), run_name="__main__")
                run.assert_called_once_with(
                    new.__name__, run_name="__main__", alter_sys=True
                )
        from spectre.Visualization import BeamValidation as validation

        self.assertIs(
            pickle.loads(pickle.dumps(validation._with)), validation._with
        )
        self.assertIs(
            pickle.loads(
                b"cspectre.Visualization.BeamValidation\nSelection\n."
            ),
            validation.Selection,
        )

    def test_routes(self):
        runner = CliRunner()
        with tempfile.TemporaryDirectory() as directory:
            data = Path(directory) / "fixture"
            data.touch()
            path = str(data)
            for name, sub, args in [
                (
                    "calibrate-beam-refinement",
                    "frame",
                    ["--quadrature", "2", "3"],
                ),
                ("compare-beam-neighbors", "", [path, "--reference", path]),
                ("study-beam-repair", "plan", ["--request", path]),
                ("validate-beams", "analyze", [path, "--reference", path]),
            ]:
                command = cli.get_command(None, name)
                self.assertEqual(
                    command.get_short_help_str(1000),
                    __main__._BEAM_STUDIES[name][1],
                )
                leaf = command.commands[sub] if sub else command
                self.assertTrue(
                    leaf.callback.__module__.startswith(
                        "spectre.Visualization.Research."
                    )
                )
                prefix = [name, sub] if sub else [name]
                with patch.object(leaf, "callback") as callback:
                    result = runner.invoke(
                        cli,
                        prefix + args + ["--replay-beams", path, "-o", "audit"],
                    )
                    self.assertEqual(result.exit_code, 0, result.output)
                    callback.assert_called_once()
                    self.assertEqual(
                        callback.call_args.kwargs["output_prefix"], "audit"
                    )
                    self.assertIn(
                        path, callback.call_args.kwargs["replay_beams"]
                    )
                    bad = runner.invoke(cli, prefix + ["--missing-option"])
                    self.assertEqual(bad.exit_code, 2)
                    self.assertIn("--missing-option", bad.output)
                    callback.assert_called_once()


if __name__ == "__main__":
    unittest.main()
