# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Synthetic diagnostics, including offline calibration regressions."""

import unittest
from contextlib import ExitStack
from unittest.mock import patch

import numpy as np
import Test_BeamCalibration as calibration
from numpy.testing import assert_allclose, assert_equal

from spectre.Visualization import BeamMissedSky as m


class TestMissedSky(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(m.c.d.offline())

    def test_archive_boundaries(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory

        root = Path(self.stack.enter_context(TemporaryDirectory()))
        for module in (m.b, m.c, m.loc):
            self.stack.enter_context(patch.object(module, "ROOT", root))
        (root / "SHA256SUMS").write_text("fixture")
        with (
            patch.object(
                m.c.phase,
                "load",
                return_value=(
                    {"Cohort": {"MaskedRequestParents": []}},
                    None,
                    None,
                    None,
                ),
            ),
            patch.object(m.c, "checked", return_value={}),
        ):
            with self.assertRaises(AssertionError):
                m.freeze(root / "geometry")
        assert_equal(
            m.b.read(root / "geometry/protocol.json")["primary"],
            "60_16 E66 residual Z0",
        )
        m.b.seal(
            root / "protocol.json",
            dict(parents=list(range(27)), fingerprint="new"),
        )
        with self.assertRaises(AssertionError):
            m.references("90_8", dict(fingerprint=np.array("old")))
        (root / "results").mkdir()
        truth = np.array([m.v.SKY, m.v.CAPTURED_OUTCOME])
        np.save(root / "results/outcomes.npy", truth)
        for file in ("sample", "manifest"):
            m.b.seal(root / (file + ".json"), dict(fingerprint="a"))
        codes = np.tile(truth[::-1, None], (1, 8))
        codes[:, 7] = truth
        np.savez(root / "stage1.npz", codes=codes)
        with (
            patch.object(m.loc, "reference", return_value=(truth, [])),
            patch.object(m.loc, "STAGES", [1]),
        ):
            assert_equal(m.localized()[0]["net"], 2)

    def test_study_tables(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory

        import pandas as pd

        ids = np.array([0, 1, 2])
        a, b, r = np.indices((2, 2, 2)).reshape(3, 8)
        labels = np.tile(
            np.stack([a, b, b, b, b])[:, None, None, :], (1, 3, 8, 1)
        )
        truth = np.broadcast_to(r, (3, 8, 8))
        g = dict(
            ids=ids,
            pop=ids,
            weight=np.ones((3, 8)),
            labels=labels,
            owners=labels[..., None],
            scores=np.zeros((3, 3, 8, 8)),
            cuts=np.ones((3, 20, 3, 5)),
            sets=np.broadcast_to(r == 1, (9, 3, 8, 8)),
            stratum=ids,
            region=ids + 1,
            domain=ids + 1,
        )
        with (
            TemporaryDirectory() as tmp,
            patch.multiple(m, ROOT=Path(tmp), STAGES=("90_8",)),
            patch.object(m, "references", return_value=(truth, [])),
            patch.object(m, "localized", return_value=[]),
        ):
            root = Path(tmp)
            folder = root / "geometry"
            folder.mkdir()
            protocol = m.b.seal(folder / "protocol.json", dict(archives={}))
            m.b.seal(
                folder / "lock.json",
                dict(protocol=protocol["digest"], seals={"90_8": m.digest(g)}),
            )
            np.savez(folder / "90_8.npz", **g)
            out = root / "results"
            m.analyze(out)
            stats = pd.read_csv(out / "statistics.csv")
            q = stats.query("region=='all' and method=='E66'").set_index(
                "metric"
            )
            assert_allclose(
                q.loc[["gain", "Z0", "original", "final"], "mean"],
                [0, 1 / 8, 0.5, 0.5],
            )
            assert_equal(np.load(out / "90_8.npy"), truth)
            import matplotlib.pyplot as plt
            from matplotlib.figure import Figure

            with patch.object(
                Figure,
                "savefig",
                autospec=True,
                side_effect=OSError("disk full"),
            ) as save:
                with self.assertRaisesRegex(OSError, "disk full"):
                    m.figures(out)
                fig = save.call_args.args[0]
                plt.close(fig)
                self.assertEqual(fig.axes[0].get_title(), "90°   8 × 16")
                assert_allclose(fig.axes[0].lines[-1].get_ydata(), [0, 10])
            m.b.seal(root / "sample.json", dict(parents=[]))
            old = root / "old/results"
            old.mkdir(parents=True)
            m.b.seal(root / "old/sample.json", dict(parents=[]))
            (old / "ledger.csv").write_text(
                "id,parent,j,sha,count\n9,3,0,x,2\n"
            )
            (out / "ledger.csv").write_text(
                "stage,chunk,parent,draw,sha,count\n60_16,8,3,0,x,2\n"
            )
            result = m.b.read(out / "results.json")
            result.pop("digest")
            result["files"]["ledger.csv"] = m.b.sha(out / "ledger.csv")
            (out / "results.json").unlink()
            m.b.seal(out / "results.json", result)
            with (
                patch.object(m.b, "ROOT", root / "old"),
                self.assertRaises(AssertionError),
            ):
                m.audit(out)
            (out / "ranking.csv").write_text("stale")
            with self.assertRaises(AssertionError):
                m.audit(out)

    def test_class_support(self):
        from types import SimpleNamespace

        index = SimpleNamespace(
            resolution=(128, 96),
            wrap=False,
            column=np.array([0, 1]),
            line=np.zeros(2, int),
            rows=dict(
                RayIndex=np.array([0, 1]),
                SampleId=np.zeros(2, int),
                PixelOffset=np.zeros((2, 2)),
            ),
        )
        xy = np.array([[0.0, 0.0], [0.5, 0.0], [1.0, 0.0]])
        assert_allclose(m.distances(index, 0, xy, [True, False]), [0, 0.5, 1])
        assert_allclose(m.distances(index, 0, xy, [True, True]), [0, 0.5, 0])
        index.first = np.arange(128 * 96)
        index.count = np.zeros(128 * 96, int)
        index.count[:2] = 1
        index.max_offset = 0.0
        index.rows.update(
            RayStatus=np.array([m.v.CAPTURED, m.v.ESCAPED]),
            SkyDirection=np.tile([0.0, 0.0, 1.0], (2, 1)),
        )
        index.classes = np.array([m.v.CAPTURED_OUTCOME, m.v.SKY])
        frame = SimpleNamespace(index=index)
        trust = SimpleNamespace(captured=[True, False], escaped=[False, True])
        data = dict(ids=np.array([0]), weight=np.ones((1, 8)))
        with patch.object(m.c, "sample", return_value=xy[[0, 2]]):
            g = m.geometry(90, 1, (dict(chunks=[]), [frame] * 5, trust, data))
        assert_equal(g["owners"][0, 0, 0, :, 0], [0, 1])
        assert_equal(g["dist"][:, 0, 0], [[0, 1], [1, 0]])

    def test_sealed_geometry(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory

        with TemporaryDirectory() as tmp, patch.object(m, "ROOT", Path(tmp)):
            folder = Path(tmp) / "geometry"
            folder.mkdir()
            stage = m.STAGES[0]
            protocol = m.b.seal(folder / "protocol.json", dict(archives={}))
            data = dict(ids=np.array([1, 5]))
            m.b.seal(
                folder / "lock.json",
                dict(
                    protocol=protocol["digest"], seals={stage: m.digest(data)}
                ),
            )
            path = folder / (stage + ".npz")
            np.savez(path, **data)
            assert_equal(m.load_geometry(stage)["ids"], [1, 5])
            np.savez(path, ids=[5, 1])
            with self.assertRaises(AssertionError):
                m.load_geometry(stage)

    def test_conditional_rates(self):
        d = {
            k + i: m.Estimate(x, 0.0)
            for i in "01"
            for k, x in zip(
                ("A", "p", "J", "C", "G"), (4.0, 10.0, 1.0, 2.0, 1.0)
            )
        }
        d.update(
            Z0=m.Estimate(2.0, 0.0),
            finalCapture=m.Estimate(4.0, 0.0),
            finalSky=m.Estimate(1.0, 0.0),
        )
        result = m.metrics(d)
        assert_allclose(
            [
                result[k].value
                for k in ("error0", "rate0", "regression1", "help1")
            ],
            [0.4, 0.5, 1 / 6, 2 / 3],
        )

    def test_deleted_draw(self):
        g = dict(
            ids=np.array([0, 1, 2]),
            weight=np.ones((3, 8)),
            labels=np.zeros((1, 3, 8, 2)),
            scores=np.zeros((1, 3, 8, 2)),
            cuts=np.ones((1, 20, len(m.BUDGETS), 3)),
            stratum=np.array([0, 1, 0]),
        )
        g["cuts"][..., 2] = 2
        with patch.object(
            m.b,
            "read",
            return_value=dict(strata=[dict(Nh=6, nh=2), dict(Nh=10, nh=2)]),
        ):
            assert_equal(m.design_weight(g).ravel(), [3, 5, 3])
        z = np.zeros((3, 8, 2))
        z[0, 0, 0] = 1
        d = {
            name: z
            for name in ("A0", "A1", "Z0", "J1", "gain", "inc14", "inc26")
        }
        tables = dict(delete=[], sensitivity=[])
        m.sensitivity(g, d, "90_8", tables)
        assert_allclose(
            [r["gain"] for r in tables["delete"][:3]], [1 / 48, 0, 1 / 42]
        )
        assert_equal(tables["sensitivity"][0]["excess"], 0.5)

    def test_cells(self):
        a, b, r = np.indices((2, 2, 2)).reshape(3, 8)
        code = m.cells(a, b, r)
        assert_equal(code, np.arange(8))
        assert_equal(m.cells(-1, b, r), -1)
        assert_equal(m.bounds(0, 1, -1), [-1, 1])
        d = m.indicators(
            {f"{i:03b}": code == i for i in range(8)}, np.ones(8, bool)
        )
        assert_equal(d["J1"], code == 5)
        assert_equal(d["Z0"], code == 1)
        assert_equal(d["finalCapture"], (b == 0) & (r == 1))
        assert_equal(d["gain"], abs(a - r) - abs(b - r))
        vals = {
            k: m.Estimate(v, np.zeros(8))
            for k, v in zip(
                "A0 A1 C0 C1 J0 J1 G0 G1".split(), [20, 40, 2, 20, 1, 3, 1, 17]
            )
        }
        dec = m.decompose(vals)
        assert_allclose([dec[k].value for k in dec], [6, 12, -2, 16])
        self.assertTrue(np.isnan((vals["A0"] / m.Estimate(0, 0)).value))

    def test_prefix(self):
        score = np.array([2.0, 1.0, 1.0, np.nan])
        weight = np.array([5, 1, 1, 93])

        def run(order):
            return m.prefixes(score[order], np.ones(4, bool), weight[order])

        result = run(np.arange(4))
        assert_equal(result[:, 0], [-1, 1, 2])
        assert_equal(result[:, 1], [0, 2, 7])
        assert_equal(result[:, 2], 100)
        assert_equal(run([3, 2, 0, 1]), result)
        d = m.features(np.array([0.0, np.nan, 3]), np.array([0.0, 1.0, 3.0]))
        self.assertTrue(np.isnan(d[2, 0]))
        assert_equal(d[:, 1], [1, np.nan, np.nan])
        assert_equal(
            d,
            np.hstack(
                [
                    m.features(np.array([x]), np.array([y]))
                    for x, y in [(0.0, 0.0), (np.nan, 1.0), (3.0, 3.0)]
                ]
            ),
        )
        assert_equal(m.regions(np.array([0, 4, 5]), np.array([0])), [1, 2, 3])

    def test_design(self):
        g = dict(
            pop=np.arange(9),
            ids=np.array([0, 2, 4]),
            weight=np.array([[4], [4], [1]]),
        )
        sample = dict(
            strata=[
                dict(Nh=8, nh=2, chosen=[0, 1]),
                dict(Nh=1, nh=1, chosen=[2]),
            ]
        )
        design = m.Design(g, sample)
        x = np.zeros((3, 8))
        x[0] = 1
        x[2] = np.arange(8)
        a = design.measure(x, 9)
        self.assertEqual(a.value, 7.5 / 9)
        assert_allclose(design.stats(a)["se"] ** 2, (12 + 6 / 8) / 81)
        self.assertEqual(design.stats(a / a)["se"], 0)
        self.assertEqual(design.stats(a - a)["se"], 0)
        # Removing the sole high block and doubling the other removes 4/9.
        remaining = x.copy()
        remaining[0] = remaining[1]
        assert_allclose(a.value - design.measure(remaining, 9).value, 4 / 9)

    def test_frozen_sets(self):
        ids = np.arange(3)
        lab = np.zeros((5, 3, 8, 20), np.int8)
        g = dict(
            ids=ids,
            weight=np.ones((3, 8), int),
            labels=lab,
            scores=np.arange(1440, dtype=float).reshape(3, 3, 8, 20),
        )
        before = m.digest(dict(**g, cuts=m.cutoffs(g)))
        for val in (0, 1, -1):
            ref = np.full((3, 8, 20), val)
            flags = m.masks(g, ref)["E66"]
            assert_equal(flags["unknown"], val < 0)
            self.assertEqual(before, m.digest(dict(**g, cuts=m.cutoffs(g))))
        design = m.Design(dict(ids=ids, pop=ids))
        x = np.arange(24).reshape(3, 8)
        total = sum(
            design.measure(x * (ids == k)[:, None], 1).value / 3 for k in ids
        )
        assert_allclose(total, design.measure(x, 3).value)

    def test_identity(self):
        g = dict(
            ids=np.arange(126),
            xy=np.zeros((126, 8, 512, 2)),
            fingerprint=np.array("60"),
        )
        s = dict(fingerprint="60", parents=list(range(126)))
        m.support("60_16", g, s)
        before = m.digest(g)
        for z in (-1, 0, 1):
            m.cells(0, 1, z)
            self.assertEqual(m.digest(g), before)
        with self.assertRaises(AssertionError):
            m.support("60_16", g, dict(s, fingerprint="90"))
        with self.assertRaises(ValueError):
            m.support("3c", g, s)
        g["xy"][0, 0, 0, 0] = 1
        self.assertNotEqual(before, m.digest(g))
        for f in (
            m.b.rt.initialize,
            m.b.rt.trace_beams,
            m.b.rt.trace_reference_rays,
            m.b.rt.KerrSchild,
        ):
            with self.assertRaises(AssertionError):
                f()

    def test_offline_calibration(self):
        # Skip the suite's live class initialization and integration fixtures.
        cls = calibration.TestBeamCalibration
        names = [
            "nearest_class_brute_force",
            "class_ties",
            "trusted_crossings_and_jacobians",
            "coincident_conflict",
            "missing_classes",
            "captured_owner_features",
            "mirror_weights",
            "no_tracing_guard",
        ]
        with patch.object(cls, "setUpClass", lambda: None):
            result = unittest.TestResult()
            unittest.TestSuite(cls("test_" + name) for name in names).run(
                result
            )
            self.assertEqual(result.errors + result.failures, [])
            self.assertEqual(result.testsRun, len(names))

    def test_cutoff_mass(self):
        g = dict(
            ids=np.arange(3),
            weight=np.ones((3, 8)),
            labels=np.zeros((5, 3, 8, 20)),
            scores=np.arange(1440),
        )
        cuts = m.cutoffs(g)
        assert_equal(cuts[:, 0, :, 2], 480)
        assert_equal(cuts[:, 1:9, :, 2], 420)

    def test_replay_order(self):
        from unittest.mock import call

        with (
            patch.object(m, "manifest", return_value={}),
            patch.object(
                m, "geometry", return_value=dict(ids=np.arange(3))
            ) as geometry,
            patch.object(
                m,
                "load_geometry",
                side_effect=[dict(ids=np.arange(3))] * 3
                + [dict(ids=np.arange(2))],
            ),
            self.assertRaises(AssertionError),
        ):
            m.main("replay")
        self.assertEqual(
            geometry.call_args_list,
            [
                call(90, 8, {}),
                call(90, 16, {}),
                call(90, 32, {}),
                call(60, 16, {}),
            ],
        )


if __name__ == "__main__":
    unittest.main()
