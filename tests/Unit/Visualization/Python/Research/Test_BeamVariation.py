# Distributed under the MIT License.
# See LICENSE.txt for details.

import runpy
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamVariation as v

SUPPORT = Path(__file__).resolve().parents[5] / "support/BeamVariation"


class TestVariation(unittest.TestCase):
    def test_transport(self):
        a = np.array([[1.0, 0, 0]])
        b = np.array([[0.0, 1, 0]])
        t = np.array([[[0.0, 0], [1.0, 0], [0, 2.0]]])
        w = v.transport(a, b, t)
        close(w, [[[-1, 0], [0, 0], [0, 2]]])
        eq(v.transport(a, a, t), t)
        eq(v.transport(b, a, w), t)
        self.assertTrue(np.isnan(v.transport(a, -a, t)).all())
        with self.assertRaises(AssertionError):
            v.transport(b, a, t)

        def site(n, t):
            return dict(
                n=n,
                t=t,
                label=np.array([1]),
                usable=np.array([True]),
                identity=np.zeros((1, 4)),
                angular=np.array([2.0]),
            )

        n = site(a, t)
        m = site(b, w)
        for left, right in [(n, n), (n, m), (m, n)]:
            eq(v.mix(left, right)["t"], left["t"])
        self.assertFalse(v.mix(n, m, 0.1)["usable"][0])
        eq(v.mix(n, site(a, 2 * t))["t"], 2 * t)
        eq(v.mix(site(a, 2 * t), n)["t"], t)
        singular = v.mix(n, site(a, 0 * t))
        self.assertTrue(singular["usable"][0])
        self.assertFalse(singular["reliable"][0])
        m["usable"][:] = False
        self.assertEqual(v.mix(n, m)["label"][0], -1)
        m["label"][:] = 0
        self.assertFalse(v.mix(n, m)["usable"][0])
        self.assertTrue(np.isnan(v.mix(n, m)["t"]).all())
        self.assertEqual(v.mix(m, m)["label"][0], 0)

    def test_gains(self):
        g = v.gains([3, 4, 5, 1])
        eq([g["AB"], g["CD"], g["interaction"], g["net"]], [-1, 4, -5, 2])
        eq(g["GT"] + g["Gn"], 2)
        self.assertTrue(np.isnan(v.gains([np.nan] * 4)["net"]))
        # Equal endpoint derivative, zero trapezoid defect, two folds.
        # f(x)=x+sin(2 pi x)/pi - sin(4 pi x)/(2 pi).
        x = np.linspace(0, 1, 1025)
        y = (
            x
            + np.sin(2 * np.pi * x) / np.pi
            - np.sin(4 * np.pi * x) / (2 * np.pi)
        )
        dy = 1 + 2 * np.cos(2 * np.pi * x) - 2 * np.cos(4 * np.pi * x)
        close(y[-1] - y[0], (dy[0] + dy[-1]) / 2)
        eq(np.count_nonzero(np.diff(np.signbit(dy))), 2)

    def test_event(self):
        y = np.array([1.0, 0, 0, 1, 0, 0, 0])
        f = np.array([1.0, 0, 0, 0, 1, 0, 0])
        w = np.eye(7, 2)
        wc, s = v.correct(y, f, w)
        eq(wc[0], 0)
        eq(s[1, 0], 1)
        with self.assertRaises(ValueError):
            v.correct(y, 0 * f, w)
        a = {
            k: np.zeros((1, 31))
            for k in (
                "identity",
                "LaunchAxes",
                "LaunchDirection",
                "PixelJacobian",
                "LaunchEnergy",
                "audit",
            )
        }
        v.check_launch(a, a)
        with self.assertRaises(AssertionError):
            v.check_launch(a, dict(a, LaunchAxes=a["LaunchAxes"] + 1))

    def test_fixed_time_columns(self):
        y = np.array([3.0, 4.0, 0.0, 0.0, 2.0, 0.0, 0.0])
        f = np.array([2.0, 1.0, 0.0, 3.0, 4.0, 5.0, 6.0])
        w = np.array(
            [
                [2.0, 0.0],
                [1.0, -5.0],
                [0.0, 0.0],
                [0.0, 1.0],
                [1.0, 0.0],
                [0.0, 1.0],
                [1.0, 2.0],
            ]
        )
        # x.f is ten. The two root time shifts are -1 and +2.
        wc, s = v.correct(y, f, w)
        eq(wc, w + np.outer(f, [-1.0, 2.0]))
        eq(y[:3] @ wc[:3], [0.0, 0.0])
        eq(s, [[1.5, -3.5], [0.0, 0.0], [2.5, -5.5]])
        f[:3] = [4.0, -3.0 + 1.0e-14, 0.0]
        with self.assertRaises(ValueError):
            v.correct(y, f, w)

    def test_block_settings(self):
        resolve = runpy.run_path(str(SUPPORT / "BlockSettings.py"))["resolve"]
        groups = {
            "U": [6, 0],
            "X": [4, 0],
            "L": [3, 0],
            "Q": [5, 0],
            "x": [1, 0],
            "Pi": [2, 0],
        }
        eq(resolve(groups=groups), [[i, 0] for i in range(1, 7)])
        eq(
            resolve(blocks=dict(geo=[1, 2], beam=[3, 4])),
            [[1, 2]] * 3 + [[3, 4]] * 3,
        )
        eq(resolve(uniform=[1, 0]), [[1, 0]] * 6)
        for bad in ([0, 1], [1, -1], [np.inf, 1], [True, 1]):
            with self.assertRaises(ValueError):
                resolve(uniform=bad)
        with self.assertRaises(ValueError):
            resolve(uniform=[1, 1], groups=groups)

    def test_study_commands(self):
        target = "bin/python/spectre/RayTracer/_Pybindings.so"
        names = [
            "GeodesicEquation",
            "KerrSchild",
            "DerivativeSpatialMetric",
            "RaiseOrLowerIndex",
            "Christoffel",
            "IntegrateRay",
            "LightBeams",
        ]
        commands = [f"/usr/bin/c++ -Iinc -MD -c src/{x}.cpp" for x in names]
        commands.append(f"/usr/bin/c++ -o {target} lib/libRayTracer.a && done")
        with (
            patch.object(Path, "mkdir"),
            patch("subprocess.check_output", return_value="\n".join(commands)),
            patch("subprocess.run") as invoke,
        ):
            runpy.run_path(str(SUPPORT / "opt.py"))
        self.assertEqual(invoke.call_count, 8)
        folder = SUPPORT / "binding"
        link = invoke.call_args
        self.assertEqual(
            link.args[0],
            [
                "/usr/bin/c++",
                "-o",
                str(folder / "_Pybindings.so"),
                *[str(folder / (x + ".o")) for x in names],
                "lib/libRayTracer.a",
            ],
        )
        self.assertEqual(
            link.kwargs, dict(cwd=Path("build-kokkos"), check=True)
        )
        self.assertEqual(
            invoke.call_args_list[5].args[0][-1],
            str(SUPPORT / "IntegrateRay.cpp"),
        )

    def test_local_rates(self):
        # The foreign function boundary returns a linear test field.
        def rates(a, eta, data, out):
            out[:7] = data[:7]
            out[7:14] = data[7:]
            out[6] = out[13] = 0.0
            out[14:21] = eta
            out[21:] = a

        with patch("ctypes.CDLL") as dll:
            dll.return_value.local_rates.side_effect = rates
            study = runpy.run_path(str(SUPPORT / "check.py"))
        y = np.arange(7.0)
        w = y + 8
        y[6] = w[6] = 0.0
        eq(study["local"](y, w, eta=0.25), [y, w, np.full(7, 0.25)])
        with patch("builtins.print") as report:
            study["run"]()
        label, error = report.call_args.args
        self.assertEqual(label, "Richardson max")
        self.assertLess(error, 2.0e-10)

        def inconsistent(a, eta, data, out):
            rates(a, eta, data, out)
            out[-1] += 1

        dll.return_value.local_rates.side_effect = inconsistent
        with self.assertRaises(AssertionError):
            study["local"](y, w)

    def test_kerr_oracle(self):
        # Isolate the stand-alone script from its external rate provider.
        import sys
        from types import ModuleType

        provider = ModuleType("check")
        provider.np = np
        provider.close = close
        provider.run = Mock()
        provider.local = Mock(return_value=(np.zeros(7),) * 3)
        with patch.dict(sys.modules, check=provider):
            study = runpy.run_path(str(SUPPORT / "oracle.py"))
        # On the positive Schwarzschild x axis H=2/r and beta=H/(1+H).
        # With zero momentum the only momentum rate is minus grad(alpha).
        f, g = study["oracle"](
            np.array([2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]), 0.0
        )
        close(g, np.diag([0.5, 1.0, 1.0]))
        close(f, [-0.5, 0.0, 0.0, -1 / (8 * np.sqrt(2)), 0.0, 0.0, 0.0])
        with self.assertRaises(AssertionError):
            study["verify"]()
        provider.run.assert_called_once_with()
        eq(provider.local.call_args.args[1], np.eye(7)[0])

    def test_generated_scratch(self):
        import os
        import tempfile

        script = SUPPORT / "generate.py"
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory) / "generated"
            previous = Path.cwd()
            try:
                os.chdir(SUPPORT.parents[1])
                with patch("sys.argv", [str(script), str(target)]):
                    runpy.run_path(str(script))
            finally:
                os.chdir(previous)
            code = (target / "IntegrateRay.cpp").read_text()
            self.assertEqual(code.count('#include "Pair.inc"'), 1)
            self.assertEqual(code.count("stepper=controller<State>("), 1)
            self.assertNotIn("using Controller = RayController", code)
            self.assertIn("check_progress(step_start_time,", code)
            callback = code.index("LightBeamEquation<Kerr> numeric")
            for name in ("block_order", "side_block_orders"):
                declaration = code.index(
                    f" {name}{{}};",
                    code.index("RayStatus integrate_light_beam("),
                )
                self.assertLess(declaration, callback)
                self.assertIn(
                    f"make_not_null(&{name})",
                    code[callback : code.index(";", callback)],
                )
            self.assertIn(
                "RayTracer_detail::set_beam_index(p);",
                (target / "LightBeams.cpp").read_text(),
            )


if __name__ == "__main__":
    unittest.main()
