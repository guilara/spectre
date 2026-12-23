# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import numpy.testing as npt
from Test_BeamValidation import FakeReferenceTracer

from spectre.Visualization import BeamPhase as p


class TestBeamPhase(unittest.TestCase):
    def test_phase_mass(self):
        weights = p.normalized([np.array([1.0, 3.0]), np.array([90.0, 10.0])])
        npt.assert_allclose(weights, [0.125, 0.375, 0.45, 0.05])
        # Repeated nodes remain in the pooled quadrature.
        pooled = p.pool([np.array([[1.0, 2.0]]), np.array([[1.0, -1.0]])])
        self.assertAlmostEqual((pooled @ weights)[0], 1.275)
        nodes, _ = p.rotate(1, 0.5)
        npt.assert_allclose(
            nodes, [[-np.sqrt(2), 0], [np.sqrt(2), 0]], atol=1.0e-15
        )

    def test_rotation(self):
        with p.d.offline():
            for n in (8, 16):
                x, w = p.rotate(n, 0)
                base = p.r.quadrature_nodes(n, 2 * n, 2.0)
                npt.assert_equal(x, base[0])
                npt.assert_equal(w, base[1])
                for s in (0.25, 0.5, 0.75):
                    y, v = p.rotate(n, s)
                    npt.assert_allclose(
                        np.linalg.norm(y, axis=1), np.linalg.norm(x, axis=1)
                    )
                    npt.assert_equal(w, v)
                    self.assertAlmostEqual(
                        np.arctan2(*y[0, ::-1]), (0.5 + s) * np.pi / n
                    )
                    table = p.launches([3, 7], y)
                    npt.assert_equal(table[len(y) :, 1:], y)
                    npt.assert_equal(table[len(y) :, 0], 7)
                p.interleave(n, [0, 0.5])
                p.interleave(n, [0, 0.25, 0.5, 0.75])
                self.assertAlmostEqual(p.normalized([w, w, w]).sum(), 1.0)
                self.assertEqual(p.sign(1e-12), 0)
                self.assertEqual(p.sign(-2e-12), -1)
                # The first node moves across a sharp edge at 0.3 radians.
                for s, expected in [(0, 1), (0.5, -1)]:
                    first = p.rotate(8, s)[0][0]
                    ref = np.array([int(np.arctan2(*first[::-1]) < 0.3)])
                    result = p.d.visibility(np.zeros(1), np.ones(1), ref)
                    self.assertEqual(
                        int(result["corrected"][0])
                        - int(result["newWrong"][0]),
                        expected,
                    )
                npt.assert_equal(
                    p.r.mirror_weights(
                        np.array([0, 2, 1]), np.ones(3, bool), (2, 2)
                    ),
                    [0.5, 0.5, 1],
                )
                self.assertTrue(
                    p.d.visibility(
                        np.array([1]), np.array([-1]), np.array([0])
                    )["lost"][0]
                )
                with self.assertRaises(ValueError):
                    p.prefix({}, "E-risk", 104)

    def test_prefix_isolation(self):
        keys = [[i, 0] for i in range(27)]
        plan = {
            "LaunchColumns": [
                "I",
                "J",
                "RayIndex",
                "SampleId",
                "OffsetRight",
                "OffsetDown",
                "Level",
                "Group",
            ],
            "Launches": [[i, 0, 0, i, i / 6, 0, 26, 0] for i in range(27)],
            "Arms": {
                "M-risk": {"Launches": keys[:26]},
                "E-risk": {"Launches": keys[1:]},
            },
        }
        with p.d.offline():
            npt.assert_equal(p.prefix(plan, "M-risk", 26), np.arange(26))
            npt.assert_equal(p.prefix(plan, "E-risk", 26), np.arange(1, 27))

    def test_pool(self):
        mass = p.normalized([np.ones(1), np.ones(1)])[None, :]
        x = np.ones((1, 1, 3))
        e, t, l = p.d.flux(p.pool([x, -x]), mass)
        self.assertEqual(l.item(), 0.0)
        self.assertGreater(t.item(), 0.0)
        npt.assert_allclose(p.d.flux(p.pool([x, x]), mass)[0], x[:, 0])

    def test_cache(self):
        with p.d.offline(), tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            key = "fixture"
            fp = p.v._sha256(key)
            m = dict(
                digest="study",
                parents=[1],
                entries=[],
                fingerprint=fp,
                rayKey=key,
            )
            cache = p.v.ReferenceLookup(fp)
            chunks = []
            for i, s in enumerate((0.25, 0.5)):
                x = p.rotate(8, s)[0][:3]
                m["entries"].append(dict(offsets=x))
                chunks.append(
                    dict(
                        id=i,
                        entry=i,
                        start=0,
                        count=3,
                        digest=p.v.launch_digest(p.launches([1], x), fp),
                    )
                )

            def work(c):
                return p.run_chunk(root, m, c, cache, FakeReferenceTracer)

            with ThreadPoolExecutor(2) as pool:
                self.assertEqual(list(pool.map(work, chunks)), [3, 3])
            lookup = p.merged(root, m, chunks[::-1])
            serial = root / "serial"
            serial.mkdir()
            for c in chunks:
                self.assertEqual(work(c), 0)
                p.run_chunk(serial, m, c, cache, FakeReferenceTracer)
                x = p.table(m, c)
                found, actual = lookup.get(x)
                self.assertTrue(found.all())
                expected = p.validate(p.path(serial, c), m, c)
                for k in actual:
                    npt.assert_equal(actual[k], expected[k])
            with self.assertRaises(AssertionError):
                p.validate(p.path(root, chunks[0]), m, chunks[1])
            with self.assertRaises(AssertionError):
                p.merged(root, m, chunks + chunks)
            with self.assertRaises(AssertionError):
                p.run_chunk(
                    root,
                    dict(m, digest="stale"),
                    chunks[0],
                    cache,
                    FakeReferenceTracer,
                )
            with self.assertRaises(FileNotFoundError):
                p.merged(root / "missing", m, chunks)
            interrupted = root / "interrupted"
            interrupted.mkdir()
            p.path(interrupted, chunks[0]).with_suffix(".reserved").write_text(
                "study"
            )
            with self.assertRaises(ValueError):
                p.run_chunk(
                    interrupted, m, chunks[0], cache, FakeReferenceTracer
                )


if __name__ == "__main__":
    unittest.main()
