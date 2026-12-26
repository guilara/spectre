# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from pathlib import Path

import numpy as np

import spectre.RayTracer as rt
from spectre.RayTracer import ReadEvents as ev
from spectre.RayTracer import SourcePatch as sp


def session(n=1, **options):
    camera = rt.Camera(
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        rt.PerspectiveProjection([60.0, 60.0]),
        [n, n],
        True,
        3.0,
        0.0,
        1,
        4.0,
    )
    return rt.TraceSession(rt.Minkowski(), camera, 1.0, **options)


class TestSourcePatch(unittest.TestCase):
    def test_mixed(self):
        camera = rt.Camera(
            [0.0, 0.1, 0.0],
            [1.0, 0.1, 0.0],
            [0.0, 0.0, 1.0],
            rt.PerspectiveProjection([60.0, 60.0]),
            [1, 1],
            True,
            3.0,
            0.0,
            1,
            4.0,
        )
        s = rt.TraceSession(rt.Minkowski(), camera, 1.0)
        p = rt.EventPolicy()
        p.method = rt.EventMethod.Fan
        p.spacing = 0.01
        p.emission = [2.0049, 3.0]
        patch = sp.plan(s, p, [(0, 0)], reconstruct=True)
        a = ev.execute(s, p, patch.request)
        self.assertEqual(a.arrays["Reason"][0], ev.Reason.Mixed)
        self.assertEqual(a.arrays["Stop"][0, 0], ev.Stop.Source)
        self.assertEqual(
            sp.render(patch, a)[0, 0]["partition"], [0.0, 0.0, 1.0]
        )
        with self.assertRaises(ValueError):
            sp.plan(s, p, [(0, 0)], reconstruct=True, fallback=[8])
        with self.assertRaises(ValueError):
            sp.render(patch, a, preview_zero="False")
        p.emission = [2.0, 2.0]
        s = session()
        patch = sp.plan(s, p, [(0, 0)], reconstruct=True)
        a = ev.execute(s, p, patch.request)
        self.assertTrue(a.arrays["Boundary"][0, 0])
        self.assertEqual(
            sp.render(patch, a)[0, 0]["partition"], [0.0, 0.0, 1.0]
        )

    def test_legacy(self):
        p = rt.EventPolicy()
        s = session(3)
        patch = sp.plan(s, p, [(1, 1), (0, 0)], mask=[True, False])
        a = ev.execute(s, p, patch.request)
        result = sp.render(patch, a)
        self.assertEqual(list(result), [(1, 1)])
        r = result[1, 1]
        self.assertEqual((r["frame"], r["epoch"]), (0, 3))
        self.assertEqual(patch.mask, (True, False))
        self.assertEqual(r["partition"], [1, 0, 0])
        self.assertAlmostEqual(sum(m[0] for m in r["masks"]), 1.0)
        g = rt.C8(3, 3, False, 0.5 / np.tan(np.pi / 6))
        identity = rt.DirectionId(g, "mesh", "primary", "", True)
        n = 72
        sky = np.tile([1.0, 0.0, 0.0], (n, 1))
        sky[a.samples[:, 1].astype(int)] = a.arrays["Sky"][:, 0]
        block = rt.DirectionBlock(
            identity,
            0,
            np.arange(n, dtype=np.uintp),
            np.ones(n, np.int32),
            np.ones(n, np.uint8),
            sky,
        )
        old = identity.gather((1, 1, 1, 1), [block.shade(1)])
        np.testing.assert_allclose(r["flux"], old["flux"][0], rtol=2.0e-15)
        self.assertEqual(len(r["records"]), old["members"][0])
        self.assertEqual(sp.render(patch, a)[1, 1]["known"], r["flux"])

    def test_support(self):
        p = rt.EventPolicy()
        for interval, answer in [
            ([1.9, 2.1], 0),
            ([4.0, 5.0], 1),
            ([0.0, 1.0], 2),
            ([-2.0, 1.0], 3),
        ]:
            p.emission = interval
            s = session()
            patch = sp.plan(s, p, [(0, 0)])
            a = ev.execute(s, p, patch.request)
            r = sp.render(patch, a)[0, 0]
            self.assertEqual(r["assessment"][answer], 1.0, interval)
            self.assertEqual(np.isnan(r["flux"]).all(), answer > 1)
            self.assertEqual(r["upper"][0], 0.0 if answer == 1 else r["omega"])
            self.assertEqual(
                sp.render(patch, a, preview_zero=True)[0, 0]["flux"], r["known"]
            )
            self.assertEqual(r["records"][0][3]["Evidence"][0], answer)
        p = rt.EventPolicy()
        p.method = rt.EventMethod.Tangent
        for s, missing in [
            (session(), False),
            (session(max_redshift=-1.0), True),
            (session(pole_tolerance=2.0), True),
        ]:
            patch = sp.plan(s, p, [(0, 0)], reconstruct=True, fallback=[0])
            a = ev.execute(s, p, patch.request)
            r = sp.render(patch, a)[0, 0]
            self.assertEqual(r["records"][0][2], "fallback")
            self.assertEqual(r["records"][1][2], "prediction")
            self.assertTrue(r["masks"][1][3])
            self.assertEqual(r["masks"][1][4], missing)
        p.method = rt.EventMethod.Fan
        p.emission = [4.0, 5.0]
        s = session()
        patch = sp.plan(s, p, [(0, 0)], reconstruct=True)
        r = sp.render(patch, ev.execute(s, p, patch.request))[0, 0]
        self.assertEqual(r["assessment"], [0.0, 0.0, 0.0, 1.0])
        self.assertEqual(r["records"][0][3]["Assessment"][0], 1)

    def test_replay(self):
        s = session()
        p = rt.EventPolicy()
        patch = sp.plan(s, p, [(0, 0)])
        samples = patch.request.samples
        ref = sp.render(patch, ev.execute(s, p, patch.request))[0, 0]
        with tempfile.TemporaryDirectory() as tmp:
            files = []
            for i, rows in enumerate([samples[1:][::-1], samples[:1]]):
                req = ev.plan(session(), p, rows, i)
                for rank in range(2):
                    table = ev.execute(session(), p, req, rank, 2)
                    files.append(Path(tmp) / str(len(files)))
                    ev.write_events(files[-1], table)
            with self.assertRaises(ValueError):
                sp.render(patch, table)
            for bad in [files[:-1], files + files[:1]]:
                with self.assertRaises(ValueError):
                    ev.read_events(bad)
            merged = ev.read_events(files[::-1])
            self.assertEqual(
                sp.render(patch, merged)[0, 0]["flux"], ref["flux"]
            )
            p.max_trials = 1
            with self.assertRaises(ValueError):
                sp.render(sp.plan(s, p, [(0, 0)]), merged)
        for targets, opts in [
            ([(1, 0)], {}),
            ([(0, 0)] * 2, {}),
            ([(0, 0)], dict(reconstruct=True)),
            ([(0, 0)], dict(fallback=[0])),
        ]:
            with self.assertRaises(ValueError):
                sp.plan(s, p, targets, **opts)
        p.method = rt.EventMethod.Tangent
        with self.assertRaises(ValueError):
            sp.plan(s, p, [(0, 0)], reconstruct=True, fallback=[99])
        with self.assertRaises(ValueError):
            sp._source_nodes(rt.C8(1, 1, True, 0.0), 0, 0)
        with self.assertRaises(ValueError):
            sp._layout(dict(merged.metadata, CenterRays=0), (), (), False, ())


if __name__ == "__main__":
    rt.initialize(num_threads=1)
    unittest.main()
