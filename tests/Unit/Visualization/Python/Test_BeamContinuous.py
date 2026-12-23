# Distributed under the MIT License.
# See LICENSE.txt for details.

import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from Test_BeamValidation import FakeReferenceTracer

from spectre.Visualization import BeamContinuous as c


class TestBeamContinuous(unittest.TestCase):
    def test_paired_pseudovalues(self):
        # The two methods share each realization. Enumerate ordered pairs
        # after deleting the same draw for both methods.
        x = np.array(
            [
                [[1.0, 2.0], [1.0, 0.0]],
                [[0.0, -1.0], [3.0, 1.0]],
                [[2.0, 1.0], [-2.0, 2.0]],
                [[0.0, 3.0], [2.0, -3.0]],
            ]
        )

        def contrast(y):
            return c.cross(y)[0] - c.cross(y)[1]

        def oracle(ids):
            return sum(
                x[i, 0] @ x[j, 0] - x[i, 1] @ x[j, 1]
                for i in ids
                for j in ids
                if i != j
            ) / (len(ids) * (len(ids) - 1))

        expected = oracle(range(4))
        pseudo = [
            4 * expected - 3 * oracle([j for j in range(4) if j != i])
            for i in range(4)
        ]
        self.assertAlmostEqual(contrast(x), expected)
        self.assertAlmostEqual(
            c.jackknife(x, contrast), np.std(pseudo, ddof=1) / 2
        )
        self.assertNotEqual(contrast(x), contrast(x[:3]))
        # Independent banks are asymmetric. Q shares offsets with R.
        a = np.array([5.0, 1.0]).reshape(1, 1, 2, 1, 1)
        direct, control, ref = c.gains(
            a, a + 2, a - 1, np.full((1, 1, 1, 1, 1), 2.0)
        )
        self.assertEqual(ref.item(), 5.0)
        self.assertEqual(direct[0, 0, 1].item(), 24.0)
        self.assertEqual(control[0, 0, 1].item(), 0.0)

    def test_filter(self):
        with c.d.offline():
            u = (np.arange(100000) + 0.5) / 100000
            x = c.transform(u, u)
            r2 = (x * x).sum(1)
            c.close(np.expm1(-r2) / np.expm1(-4), u)
            self.assertAlmostEqual(r2.mean(), 1 - 4 / np.expm1(4))
            xy, w = c.grid(32, 64, 0.5)
            self.assertAlmostEqual(w.sum(), 1)
            x = c.sample("reference", 8, 2, 13)
            c.equal(c.phase.launches([13], x)[:, 1:], x)
            sky = x[:, 0] > 0
            code = np.where(sky, c.v.SKY, c.v.CAPTURED_OUTCOME)
            direction = np.tile([1.0, 0.0, 0.0], (len(x), 1))
            white = c.intensity(code, direction)[:, c.SKIES.index("white")]
            c.close(white.mean(0), 0.5)
            masks = c.d.visibility(
                np.ones(3), np.array([0, 0, -1]), np.array([0, 1, 1])
            )
            self.assertTrue(masks["lost"][2])
            c.equal(masks["corrected"].sum() - masks["newWrong"].sum(), 0)

    def test_streams(self):
        with ThreadPoolExecutor(2) as pool:
            xs = list(pool.map(lambda s: c.sample(s, 8, 0, 7), c.STREAMS))
        self.assertEqual(len(set(x.tobytes() for x in xs)), 3)
        for s, x in zip(c.STREAMS, xs):
            c.equal(x, np.concatenate(np.array_split(c.sample(s, 8, 0, 7), 3)))
        fp = c.v._sha256("fixture")
        m = dict(digest="test", fingerprint=fp, rayKey="fixture")
        chunk = dict(
            id=0,
            entry=0,
            start=0,
            count=128,
            n=8,
            j=0,
            parent=7,
            digest=c.v.launch_digest(c.phase.launches([7], xs[2]), fp),
        )
        for chunks in [[chunk, chunk], [dict(chunk, count=c.CAP + 1)]]:
            with self.assertRaises(ValueError):
                c.enforce(chunks, c.CAP)
        with c.d.offline(), tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            def run(manifest):
                return c.phase.run_chunk(
                    root,
                    c.ticket(manifest, chunk),
                    chunk,
                    c.v.ReferenceLookup(fp),
                    FakeReferenceTracer,
                )

            self.assertEqual(run(m), 128)
            self.assertEqual(run(m), 0)
            with self.assertRaises(AssertionError):
                run(dict(m, digest="stale"))
            c.phase.path(root, chunk).unlink()
            with self.assertRaises(ValueError):
                run(m)

    def test_statistics(self):
        a = np.broadcast_to(
            np.array([2.0, 1.0])[None, None, :, None, None], (8, 1, 2, 1, 1)
        )
        ref = np.arange(-3.5, 4)[:, None, None, None, None]
        for q, useful in [(a + ref, True), (a - ref, False)]:
            direct, cv, y = c.gains(a, a, q, ref)
            self.assertEqual(cv[:, 0, 1].mean(), 3)
            self.assertEqual(cv.var() < direct.var(), useful)
            self.assertEqual(y.var() < ref.var(), useful)
        c.equal(c.cross(a), a[0, ..., 0] ** 2)
        self.assertLess(c.cross(ref).item(), 0)
        x = ref.ravel()
        s = c.interval(x)
        self.assertAlmostEqual(s["hi"], 2.36462425 * s["se"])
        self.assertAlmostEqual(c.jackknife(x, np.mean), s["se"])
        self.assertTrue(np.isnan(c.ratio(2, 0)))
        self.assertEqual(c.decision(x, 1)["status"], "inconclusive")
        self.assertEqual(
            c.decision(x + 10, 10, [-1])["status"], "integration sensitive"
        )
        self.assertEqual(
            c.decision(x - 10, 1)["status"], "integration sensitive"
        )
        self.assertTrue(c.decision(x + 10, 10)["resolved"])
        self.assertFalse(c.decision(x + 10, 6)["resolved"])
        self.assertEqual(
            c.decision(x + 10, 10, complete=False)["status"], "unresolved"
        )

    def test_loss_and_support(self):
        # Weighted distinct pairs, checked against the explicit double sum.
        errors = np.random.default_rng(35).normal(size=(8, 2, 3, 4, 3))
        w = np.array([1.0, 0.5])
        expected = (
            sum(
                (errors[j] * errors[k]).sum(-1)
                for j in range(8)
                for k in range(8)
                if j != k
            )
            / 56
        )
        c.close(c.cross(errors), expected)
        c.close(c.losses(errors, w)[:3], np.einsum("p,pmk->mk", w, expected))
        missing = c.summarize_loss(np.zeros_like(errors), w)
        self.assertTrue(missing["relativeL2Unstable"].all())
        self.assertTrue(np.isnan(missing["benefit"]).all())
        self.assertEqual(c.decision(np.ones(8), 1)["status"], "improvement")
        self.assertEqual(c.decision(-np.ones(8), -1)["status"], "deterioration")
        err = np.array([c.v.SKY, c.v.CAPTURED_OUTCOME])
        base = dict(dist=np.ones(2), code=err, extent=np.zeros(2))
        new = dict(dist=np.zeros(2), code=err[::-1])
        angles = np.full(2, np.nan)
        flags = c.indicators(base, new, np.full(2, c.v.SKY), angles, angles)
        c.equal(flags["gain"], [-1, 1])
        with c.d.offline(), self.assertRaises(AssertionError):
            c.d.rt.initialize()

    def test_method_isolation(self):
        keys = [[i, 0] for i in range(27)]
        plan = dict(
            LaunchColumns=[
                "I",
                "J",
                "RayIndex",
                "SampleId",
                "OffsetRight",
                "OffsetDown",
                "Level",
                "Group",
            ],
            Launches=[[i, 0, 0, i, i / 6, 0, 26, 0] for i in range(27)],
            Arms={
                "M-risk": {"Launches": keys[:26]},
                "E-risk": {"Launches": keys[1:]},
            },
        )
        c.equal(c.phase.prefix(plan, "M-risk", 26), np.arange(26))
        c.equal(c.phase.prefix(plan, "E-risk", 26), np.arange(1, 27))
        with self.assertRaises(ValueError):
            c.phase.prefix(plan, "E-risk", 104)


if __name__ == "__main__":
    unittest.main()
