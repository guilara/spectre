# Distributed under the MIT License.
# See LICENSE.txt for details.

import gc
import tempfile
import unittest
from pathlib import Path

import h5py
import numpy as np

import spectre.RayTracer as rt
from spectre.RayTracer import ReadEvents as ev


def scene(**kwargs):
    cam = rt.Camera(
        position=[0.0, 0.0, 0.0],
        focus=[1.0, 0.0, 0.0],
        up=[0.0, 0.0, 1.0],
        projection=rt.PerspectiveProjection([60.0, 60.0]),
        resolution=[3, 3],
        center_rays=True,
        start_time=3.0,
        interval=0.0,
        num_frames=1,
        integration_time=4.0,
    )
    return rt.TraceSession(rt.Minkowski(), cam, 1.0, **kwargs)


class TestEvents(unittest.TestCase):
    def test_geometry(self):
        cam = rt.Camera(
            position=[0.3, 0.6, 0.2],
            focus=[1.3, 0.6, 0.2],
            up=[0.0, 0.0, 1.0],
            projection=rt.PerspectiveProjection([60.0, 60.0]),
            resolution=[3, 3],
            center_rays=True,
            start_time=3.0,
            interval=0.0,
            num_frames=1,
            integration_time=10.0,
        )
        p = self.p
        p.method = rt.EventMethod.Tangent
        for solver in [
            rt.SolverOptions(),
            rt.SolverOptions(
                rt.RayBackend.CompactKerr,
                rt.PhysicalErrorControl(1.0),
                rt.KerrBeamMethod.Internal,
            ),
        ]:
            s = rt.TraceSession(
                rt.Minkowski(), cam, 4.0, solver=solver, length_scale=13.0
            )
            a = ev.execute(s, p, ev.plan(s, p, [[4, 0, 0.2, 0.3]])).arrays
            x = a["Launch"][0, 0, :3]
            n = a["Sky"][0, 0]
            axes = a["Axes"][0]
            J = np.array([axes[:, 1], -axes[:, 0], axes[:, 2]]).T
            T = np.sqrt((n @ x) ** 2 + 16 - x @ x) - n @ x
            dt = T * (J @ x) / (T + n @ x)
            np.testing.assert_allclose(a["TimeColumns"][0], dt, atol=2.0e-9)
            np.testing.assert_allclose(
                a["SphereColumns"][0, :, :3],
                T * J - dt[:, None] * n,
                atol=2.0e-9,
            )
            np.testing.assert_allclose(a["Jacobian"][0], J, atol=2.0e-9)
            self.assertAlmostEqual(n @ np.cross(*J), 1.0)
        for radius, reason in [
            (1.0, 5),
            (np.nextafter(1.0, 2.0), 11),
            (0.5, 3),
        ]:
            s = scene(escape_radius=radius)
            row = ev.execute(s, p, ev.plan(s, p, self.samples[:1]))
            self.assertEqual(row.arrays["Reason"][0], reason)
        s = scene(pole_tolerance=2.0)
        a = ev.execute(s, p, ev.plan(s, p, self.samples))
        self.assertEqual(a.work()[1]["Attempts"], 0)
        self.assertTrue((a.arrays["Reason"] == 2).all())

    def test_keys(self):
        p = self.p
        s = self.session
        keys = {ev.plan(s, p, []).key}
        for k, v in [
            ("abs_tol", 1.0e-7),
            ("rel_tol", 1.0e-7),
            ("max_redshift", 2.0),
            ("escape_radius", 4.0),
            ("stencil_scale", 0.001),
            ("max_stencil_retries", 1),
            ("length_scale", 2.0),
        ]:
            keys.add(ev.plan(scene(**{k: v}), p, []).key)
        for k, v in [
            ("emission", [-2.0, 3.0]),
            ("limit_energy", False),
            ("max_trials", 9),
            ("max_root_work", 10),
            ("max_queries", 1),
            ("method", rt.EventMethod.Tangent),
            ("method", rt.EventMethod.Fan),
        ]:
            p = rt.EventPolicy()
            setattr(p, k, v)
            keys.add(ev.plan(s, p, []).key)
        p.spacing = 0.001
        keys.add(ev.plan(s, p, []).key)
        self.assertEqual(len(keys), 16)
        req = ev.plan(s, p, [])
        self.assertEqual(ev.execute(s, p, req).arrays["Event"].shape, (0, 5, 7))
        with self.assertRaises(ValueError):
            ev.execute(s, p, req, 1, 1)
        with self.assertRaises(ValueError):
            ev.execute(scene(max_redshift=3.0), p, req)

    def test_horizon(self):
        p = self.p
        p.method = rt.EventMethod.Fan
        p.limit_energy = False
        p.emission = [-220.0, 0.0]
        mu = -23.0 / 31.0 + 1.0e-9
        u = np.array([1.5, -1.0, 0.0, 0.0])
        f = np.array([-0.5, 1.0, 0.0, 0.0])
        h = np.array([0.0, 0.0, 0.0, 1.0])
        a = np.sqrt(1.0 - mu**2)
        state = rt.ObserverState(
            0.0,
            [2.0, 0.0, 0.0],
            u,
            mu * f + a * h,
            -a * f + mu * h,
            [0.0, 0.0, -1.0, 0.0],
        )
        cam = rt.Camera.from_observer(
            state, rt.PerspectiveProjection([40.0, 40.0]), [1, 1], True, 220.0
        )
        bg = rt.KerrSchild(1.0, [0.0, 0.0, 0.0])
        s = rt.TraceSession(bg, cam, 100.0, abs_tol=1.0e-11, rel_tol=1.0e-11)
        d = ev.execute(s, p, ev.plan(s, p, [[0, 0, 0, 0]])).arrays
        self.assertEqual(d["Assessment"][0, 0], ev.Assessment.Crossing)
        self.assertIn(ev.Assessment.NumericalMiss, d["Assessment"][0])
        self.assertEqual(d["Reason"][0], 9)
        self.assertTrue(np.isnan(d["Jacobian"]).all())

    def setUp(self):
        rt.initialize(num_threads=1)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.session = scene()
        self.p = rt.EventPolicy()
        self.samples = [[4, 3, 0.0, 0.0], [1, 4, 0.1, 0.2]]

    def test_partitions(self):
        p = self.p
        p.method = rt.EventMethod.Fan
        s = self.session
        req = ev.plan(s, p, self.samples, 4)
        path = self.root / "plan.h5"
        ev.write_request(path, req)
        self.assertEqual(ev.read_request(path, s, p), req)
        files = []
        for rank in range(3):
            table = ev.execute(s, p, req, rank, 3)
            self.assertEqual(len(table.samples), int(rank < 2))
            f = self.root / str(rank)
            ev.write_events(f, table)
            files.append(f)
        a = ev.read_events(files[::-1], req.key, requests=[req])
        with self.assertRaises(ValueError):
            ev.read_events(
                files, requests=[ev.plan(s, p, self.samples[::-1], 4)]
            )
        with self.assertRaises(ValueError):
            ev.read_events(files, expected_key="wrong")
        self.assertTrue((a.arrays["Stop"] == ev.Stop.Source).all())
        self.assertTrue((a.arrays["Reason"] == ev.Reason.Valid).all())
        self.assertEqual(a.work()[1]["Attempts"], 10)
        self.assertEqual(a.arrays["Sky"].shape, (2, 5, 3))
        self.assertEqual(a.arrays["Reason"].tolist(), [0, 0])
        b = ev.execute(s, p, req)
        for k, v in a.arrays.items():
            np.testing.assert_array_equal(v, b.arrays[k])
        take = a.lookup(self.samples[::-1], req.key)
        take["Event"][:] = 0
        self.assertTrue(a.arrays["Event"].any())
        with self.assertRaises(ValueError):
            a.lookup([[1, 4, 0.1, 0.20000000000000004]], req.key)
        with self.assertRaises(KeyError):
            a.lookup([[1, 7, 0.1, 0.2]], req.key)
        for paths in [files[:-1], files + [files[0]], []]:
            with self.assertRaises(ValueError):
                ev.read_events(paths)
        second = ev.plan(s, p, [[4, 8, 0, 0]], 5)
        more = self.root / "extra"
        ev.write_events(more, ev.execute(s, p, second))
        self.assertEqual(
            ev.read_events([more, *files]).batches, ((4, 2), (5, 1))
        )
        with h5py.File(files[0], "r+") as f:
            f["PhotonEvents/Rows/Visibility"][0, 0] = 1
        with self.assertRaises(ValueError):
            ev.read_events(files)
        with h5py.File(path, "r+") as f:
            f["PhotonRequest/Manifest"][0, 2] = 1.0
        with self.assertRaises(ValueError):
            ev.read_request(path, s, p)
        p.spacing = 0.01
        with self.assertRaises(ValueError):
            ev.execute(s, p, req, 2, 3)

    def test_support(self):
        p = self.p
        p.method = rt.EventMethod.Tangent
        for i, (window, answer) in enumerate(
            [
                (None, 0),
                ([2.0, 2.0], 0),
                ([4.0, 5.0], 1),
                ([0.0, 1.0], 2),
                ([-2.0, 1.0], 3),
            ]
        ):
            p.emission = window
            s = scene()
            table = ev.execute(s, p, ev.plan(s, p, self.samples[:1]))
            del s
            gc.collect()
            path = self.root / str(i)
            ev.write_events(path, table)
            d = ev.read_events([path]).arrays
            self.assertEqual(ev.assessment(d["Evidence"][0, 0]), answer)
            self.assertEqual(d["Assessment"][0, 0], answer)
            self.assertEqual(np.isfinite(d["Sky"]).all(), answer == 0)
            self.assertEqual(np.isfinite(d["Jacobian"]).all(), i == 0)
            self.assertEqual(d["Boundary"][0, 0], i == 1)
        with h5py.File(path, "r+") as f:
            f["PhotonEvents"].attrs["Version"] = 2
        with self.assertRaises(ValueError):
            ev.read_events([path])

    def test_limits(self):
        s = scene(max_redshift=-1.0)
        p = self.p
        req = ev.plan(s, p, self.samples)
        d = ev.execute(s, p, req).arrays
        self.assertTrue((d["Stop"] == 1).all())
        self.assertTrue(np.isfinite(d["Event"]).all())
        self.assertTrue(np.isnan(d["Sky"]).all())
        p.limit_energy = False
        with self.assertRaises(ValueError):
            ev.execute(s, p, req)
        for field, stop in [
            ("max_queries", 6),
            ("max_trials", 5),
            ("max_root_work", 7),
        ]:
            p = rt.EventPolicy()
            setattr(p, field, 0)
            s = self.session
            a = ev.execute(s, p, ev.plan(s, p, self.samples))
            self.assertTrue((a.arrays["Stop"] == stop).all())
            a.arrays["Assessment"][0, 0] = 1
            with self.assertRaises(ValueError):
                ev.validate(a)
        for samples in [
            self.samples * 2,
            [[1, 0.5, 0, 0]],
            [[1, 2, np.nan, 0]],
        ]:
            with self.assertRaises(ValueError):
                ev.plan(s, p, samples)
        p.emission = [3, 1]
        with self.assertRaises(ValueError):
            ev.plan(s, p, [])


if __name__ == "__main__":
    unittest.main()
