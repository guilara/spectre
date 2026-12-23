# Distributed under the MIT License.
# See LICENSE.txt for details.
import itertools
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_equal
from Test_BeamValidation import FakeReferenceTracer

from spectre.Visualization import BeamLocalized as l


class TestLocalized(unittest.TestCase):
    def test_draw_accounting(self):
        a = l.aggregate(
            np.array([2, 0, 2, 2]),
            np.array([3, 7, 3, 4]),
            np.array([1, -1, 1, -1]),
        )
        self.assertEqual(a.shape, (12260, 8))
        self.assertEqual(a[2, 3], 2)
        self.assertEqual(a[2, 4], -1)
        self.assertEqual(a[0, 7], -1)
        self.assertEqual(np.count_nonzero(a), 3)

    def test_identity(self):
        for a, b, r in itertools.product((-1, 0, 1), repeat=3):
            possible = [
                abs(x - z) - abs(y - z)
                for x, y, z in itertools.product((0, 1), repeat=3)
                if a in (-1, x) and b in (-1, y) and r in (-1, z)
            ]
            result = l.signed(*[np.array([x]) for x in (a, b, r)])
            assert_equal(
                [result["low"][0], result["high"][0]],
                [min(possible), max(possible)],
            )
            if min(a, b, r) >= 0:
                assert_equal(result["gain"], (b - a) * (2 * r - 1))
        assert_equal(l.BOUNDS[0, 0, -1], [0, 0])
        assert_equal(l.BOUNDS[1, 0, -1], [-1, 1])
        assert_equal(l.BOUNDS[-1, 0, 0], [0, 1])

    def test_filter_and_pruning(self):
        assert_equal(
            l.eligible(np.array([4.0, 4.0 + 1e-12, 4.0 + 1e-8, np.nan])),
            [True, True, False, True],
        )
        self.assertTrue(l.outranks(2.0, 2.0, 1, 2))
        self.assertFalse(l.outranks(2.0, 2.0, 2, 1))
        args = [(8, i, p) for i in range(3) for p in (1, 2)]
        with ThreadPoolExecutor(2) as pool:
            results = list(pool.map(lambda a: l.sample(*a), args))
        self.assertEqual(len({x.tobytes() for x in results}), len(args))
        for arg, x in zip(args, results):
            assert_equal(x, np.concatenate(np.array_split(l.sample(*arg), 7)))
            self.assertEqual((x[:, 0] > 0).mean(), 0.5)
            self.assertLess(np.linalg.norm(x, axis=1).max(), 2.0)
        with l.b.c.d.offline(), self.assertRaises(AssertionError):
            l.b.rt.initialize()

    def test_sparse(self):
        x = l.sample(8, 0, 12)
        ref = (x[:, 0] > 0).astype(np.int8)
        labels = np.tile(ref[:, None], (1, 10))
        labels[0, 1] ^= 1
        labels[1, 7] ^= 1
        labels[2, 8] ^= 1
        labels[3, 7:9] ^= 1
        # A changed E26 reverts by E66. M and E can both flip.
        mask = l.bits(labels)
        assert_equal(mask[0], 1)
        assert_equal(mask[4:], 0)
        self.assertEqual(mask[3] & (1 << 9), 0)
        for i, k in l.PAIRS:
            expected = abs(labels[:, i] - ref) - abs(labels[:, k] - ref)
            reduced = np.where(mask != 0, ref, -1)
            y = l.signed(labels[:, i], labels[:, k], reduced)
            assert_equal(y["gain"], expected)
            assert_equal(y["unknown"], False)
        # Unchanged owner labels do not need observations even for new keys.
        assert_equal(l.bits(np.ones_like(labels)), 0)
        assert_equal(l.bits(labels), mask)
        unique, index = l.dedup(
            [
                [3, 0.0, 1.0],
                [3, -0.0, 1.0],
                [4, 0.0, 1.0],
                [3, 0.0, np.nextafter(1.0, 2.0)],
            ]
        )
        self.assertEqual(len(unique), 3)
        self.assertEqual(index[0], index[1])
        self.assertNotEqual(index[0], index[2])

    def test_intervals(self):
        x = np.arange(1, 9, dtype=float)
        y = l.summary(x, x, x)
        assert_allclose(y["hi"], 4.5 + 2.36462425 * x.std(ddof=1) / np.sqrt(8))
        self.assertEqual(l.decision(y, y)["status"], "improvement")
        z = l.summary(x, -x, x)
        self.assertEqual(l.decision(z, z)["status"], "inconclusive")
        p = dict(E=np.arange(l.N) < 10, M=np.arange(l.N) < 4)
        d = l.domains(p)
        assert_equal(
            sum(
                d[k].astype(int) for k in ("both", "Eonly", "Monly", "neither")
            ),
            1,
        )

    def test_restart(self):
        with tempfile.TemporaryDirectory() as tmp, l.b.c.d.offline():
            f = Path(tmp) / "a.h5"
            fp = l.v._sha256("fake")
            m = dict(digest="sealed", fingerprint=fp, rayKey="fake")
            x = l.b.c.phase.launches([1], l.sample(8, 0, 1)[:4])
            ch = dict(count=4, id=0, digest=l.v.launch_digest(x, fp))
            with self.assertRaises(ValueError):
                l.b.c.enforce([ch], 3)
            self.assertEqual(l.run(f, m, ch, x, FakeReferenceTracer), 4)
            self.assertEqual(l.run(f, m, ch, x, self.fail), 0)
            with self.assertRaises(AssertionError):
                l.run(f, dict(m, digest="other"), ch, x, self.fail)
            with self.assertRaises(AssertionError):
                l.run(f, m, ch, x[::-1], self.fail)
            f.unlink()
            with self.assertRaises(ValueError):
                l.run(f, m, ch, x, self.fail)

    def test_masked_population(self):
        ids = np.delete(np.arange(l.N + 1), 1)
        parents = np.array([0, 1, 2, 2])
        keep = np.isin(parents, ids)
        indices = np.searchsorted(ids, parents[keep])
        gains = np.array([-1, 1, 1, 1])
        counts = l.aggregate(indices, np.zeros(3, dtype=int), gains[keep])
        self.assertEqual(counts.sum(), 1)
        domain = l.domains(dict(E=ids == 2, M=ids == 0))
        self.assertEqual(counts[domain["Eonly"]].sum(), 2)
        self.assertEqual(counts[domain["Monly"]].sum(), -1)
        assert_allclose(counts.mean() / 128, 1 / (l.N * 8 * 128))


if __name__ == "__main__":
    unittest.main()
