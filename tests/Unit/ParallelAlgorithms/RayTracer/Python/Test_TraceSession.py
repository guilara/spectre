# Distributed under the MIT License.
# See LICENSE.txt for details.

import multiprocessing
import unittest
import unittest.mock

import numpy as np
import numpy.testing as npt

import spectre.RayTracer as rt


def check_finalizer():
    # Finalization is irreversible. Capture and run the registered callback
    # in a fresh interpreter without retaining any sessions or views.
    with unittest.mock.patch("atexit.register") as register:
        rt.initialize(num_threads=1)
    register.assert_called_once()
    register.call_args.args[0]()
    with unittest.TestCase().assertRaisesRegex(
        RuntimeError, "already finalized"
    ):
        rt.initialize(num_threads=1)


def camera(speed=0.0):
    return rt.Camera(
        position=[0.0, 0.0, 0.0],
        focus=[1.0, 0.0, 0.0],
        up=[0.0, 0.0, 1.0],
        projection=rt.SphericalProjection(angular_extent=[360.0, 180.0]),
        resolution=[8, 4],
        center_rays=True,
        start_time=0.0,
        interval=0.0,
        num_frames=1,
        integration_time=100.0,
        velocity=[0.0, speed, 0.0],
    )


class TestTraceSession(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        rt.initialize(num_threads=1)

    def test_finalizer(self):
        child = multiprocessing.get_context("spawn").Process(
            target=check_finalizer
        )
        child.start()
        child.join()
        self.assertEqual(child.exitcode, 0)

    def test_options(self):
        background = rt.KerrSchild(mass=0.25, spin=[0.0, 0.0, 0.125])
        scene = rt.Camera(
            position=[10.0, 0.0, 0.0],
            focus=[0.0, 0.0, 0.0],
            up=[0.0, 0.0, 1.0],
            projection=rt.SphericalProjection(angular_extent=[360.0, 180.0]),
            resolution=[8, 4],
            center_rays=True,
            start_time=0.0,
            interval=0.0,
            num_frames=1,
            integration_time=50.0,
        )
        session = rt.TraceSession(
            background, scene, 40.0, abs_tol=2.0e-9, stencil_scale=3.0e-5
        )
        data = session.metadata
        self.assertIn("Mass=0.25,Spin=[0,0,0.125]", data["Background"])
        self.assertEqual(data["AbsTol"], 2.0e-9)
        self.assertEqual(data["StencilScale"], 3.0e-5)
        self.assertEqual(data["LengthScale"], 40.0)
        data["AbsTol"] = 0.0
        self.assertEqual(session.metadata["AbsTol"], 2.0e-9)
        self.assertNotEqual(session.ray_key, session.beam_key)
        self.assertEqual(tuple(session.capacities), (0, 0))

    def test_identity_rejection(self):
        session = rt.TraceSession(rt.Minkowski(), camera(), 20.0)
        identity = rt.DirectionId(
            rt.C8(1, 1, True, 0.0), "scene", "wrong", "roll", False
        )
        block = rt.DirectionBlock(
            identity,
            0,
            np.zeros(8, np.uintp),
            np.ones(8, np.int32),
            np.ones(8, np.uint8),
            np.tile([1.0, 0.0, 0.0], (8, 1)),
        )
        for rolled in [True, False]:
            with self.assertRaises(ValueError):
                rt.resolve_c8(block, session, rolled)
        args = (
            np.array([], np.uintp),
            np.zeros((0, 2)),
            np.array([], np.uintp),
        )
        self.assertEqual(session.trace_rays(*args)["Time"].shape, (0,))

    def test_lifetime(self):
        session = rt.TraceSession(rt.Minkowski(), camera(), 20.0)
        parents = np.array([8, 15, 0, 24], dtype=np.uintp)
        offsets = np.array([[-0.5, 0], [0.5, 0], [0, -0.5], [0, 0.5]])
        ids = np.arange(4, dtype=np.uintp)
        args = (parents, offsets, ids)
        a = session.trace_rays(*args)
        b = session.trace_beams(*args)
        npt.assert_array_equal(a["DegeneratePole"], [0, 0, 1, 1])
        npt.assert_array_equal(b["BeamValid"], [1, 1, 0, 0])
        npt.assert_allclose(
            a["LaunchDirection"][0], a["LaunchDirection"][1], atol=1e-14
        )
        self.assertTrue(np.isnan(b["SkyJacobian"][2:]).all())
        saved = b["SkyJacobian"].copy()
        for call in (session.trace_rays, session.trace_beams):
            self.assertEqual(len(call(*(x[:0] for x in args))["Time"]), 0)
            with self.assertRaises(TypeError):
                call(parents.astype(float), offsets, ids)
            with self.assertRaises(TypeError):
                call(parents, offsets.astype(np.float32), ids)
            with self.assertRaises(ValueError):
                call(parents, offsets[:, :1].copy(), ids)
            with self.assertRaises(ValueError):
                call(parents, offsets, ids[:1])
            order = [3, 1, 2, 0]
            result = call(*(x[order] for x in args))
            npt.assert_array_equal(result["SampleId"], ids[order])
        offsets[:] = 0
        ids[:] = 0
        del session
        npt.assert_array_equal(b["SkyJacobian"], saved)
        npt.assert_array_equal(a["SampleId"], np.arange(4))
        self.assertEqual(a["PixelOffset"][0, 0], -0.5)

    def test_derivative(self):
        for speed in [0.0, 0.2]:
            scene = rt.TraceSession(rt.Minkowski(), camera(speed), 20.0)
            self.assertNotEqual(
                scene.ray_key,
                rt.TraceSession(rt.Minkowski(), camera(speed), 21.0).ray_key,
            )
            parents = np.full(4, 11, dtype=np.uintp)
            ids = np.arange(4, dtype=np.uintp)
            h = 1.0e-5
            offsets = h * np.vstack([np.eye(2), -np.eye(2)])
            n = scene.trace_rays(parents, offsets, ids)["SkyDirection"]
            b = scene.trace_beams(parents[:1], np.zeros((1, 2)), ids[:1])
            npt.assert_allclose(
                b["SkyJacobian"][0] @ b["PixelJacobian"][0],
                (n[:2] - n[2:]).T / (2 * h),
                rtol=0,
                atol=1.0e-7,
            )


if __name__ == "__main__":
    unittest.main()
