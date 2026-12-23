# Distributed under the MIT License.
# See LICENSE.txt for details.
import unittest
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamDepth as v


class TestDepth(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.stack.enter_context(v.z.c.d.offline())
        self.out = Path(self.stack.enter_context(TemporaryDirectory()))
        self.x = np.array([[92, 47], [92, 48], [93, 47], [93, 48]])
        n, t = v.h.analytic("flat", (self.x - [92.3, 47.5]) * 0.1)
        key = self.x * v.S
        self.a = dict(
            key=key,
            xy=self.x,
            tri=v.topology(key),
            n=n,
            t=t,
            label=np.array([0, 1, 1, 1]),
            usable=np.array([False, True, True, True]),
            gen=np.zeros(4, int),
        )

    def test_summary_plot(self):
        import matplotlib.pyplot as plt
        from matplotlib.figure import Figure

        folder = self.out / "summary"
        folder.mkdir()
        levels = pd.DataFrame(
            dict(
                reg=0,
                pol="G",
                method="Q",
                K=[4, 4],
                seconds=[1.0, 2.0],
                width=[0.5, 1.5],
                strict=[1, 2],
                smoothExtra=[1, 1],
                total=4,
            )
        )
        levels.to_csv(folder / "levels.csv", index=False)
        levels.to_csv(folder / "transitions.csv", index=False)
        with (
            plt.rc_context(),
            patch.object(v, "ROOT", self.out),
            patch.object(
                Figure, "savefig", autospec=True, side_effect=OSError("plot")
            ) as plot,
        ):
            with self.assertRaisesRegex(OSError, "plot"):
                v.plots(self.out)
            fig = plot.call_args.args[0]
            plt.close(fig)
            eq(fig.axes[1].lines[0].get_xdata(), [3.0])
            eq(fig.axes[2].lines[0].get_xdata(), [1.0])
            eq(fig.axes[3].lines[0].get_ydata(), [2])

    def test_recount(self):
        row = dict(case="A", k=0, method="Q", core=True)
        with (
            patch.object(v, "ROOT", self.out),
            patch.object(v.h, "ROOT", self.out),
            patch.object(v, "schedules", return_value=[("A", 0)]),
        ):
            folder = self.out / "score/A"
            folder.mkdir(parents=True)
            v.h.write(self.out / "score", "cuts", [row])
            v.h.write(folder, "cuts", [dict(row, total=2)])
            for name in ("roots", "events"):
                v.h.write(folder, name, [row, dict(row, core=False)])
            v.seal(folder / "seal", v.h.digest(folder))
            with self.assertRaises(AssertionError):
                v.audit(self.out)

    def test_plan_reuse(self):
        import json
        from unittest.mock import Mock

        root = self.out
        a = dict(
            self.a,
            ids=np.c_[self.x[:, 0] + 128 * self.x[:, 1], np.zeros(4, int)],
            offset=np.zeros((4, 2)),
        )
        with (
            patch.multiple(v, ROOT=root, BANK=root / "bank"),
            patch.object(v, "base", return_value=a),
        ):
            (root / "lock").write_text("")
            (root / "control.exit").write_text("0")
            v.plan()
            plan = json.loads((root / "plan").read_text())
            for orders, stats in plan["orders"]:
                eq([stats["edges"], stats["shared"]], [3, 1])
                eq(orders["A"][0], list(v.midpoint(*a["key"][[0, 3]])))
            cache = Mock(calls=0, charged={})
            with patch.object(v, "Cache", return_value=cache):
                v.replay("A", False, True)
            eq(cache.batch.call_count, 3)
            (root / "lock").write_text("old " + str(root / "plan"))
            for action, args in [
                (v.freeze, ("A",)),
                (v.surface, (root,)),
                (v.sideload, (root,)),
                (v.sensitivity, (root,)),
            ]:
                with self.assertRaises((AssertionError, ValueError)):
                    action(*args)

            for call in cache.batch.call_args_list:
                eq(
                    call.args[2],
                    sorted(v.midpoint(a["key"][0], k) for k in a["key"][1:]),
                )
            # Unknown vertices exhaust the usable queue before a launch.
            a["label"][0] = -1
            cache.reset_mock()
            v.B(cache)
            v.restore(cache)
            eq(v.histories(0, "G")["history"], [])
            eq(v.arm(cache, 0, "G", 0)["label"], [-1, 1, 1, 1])
            v.C(cache, 1)
            eq(json.loads((root / "C0").read_text())["n"], 0)
            cache.batch.assert_not_called()
            cache.get.return_value = dict(a, label=np.ones(4, int))
            eq(v.tighten(a, cache, 0)["label"], [1] * 4)
            eq(a["label"], [-1, 1, 1, 1])

    def test_validation_flags(self):
        data = dict(
            SkyDirection=np.tile([0.0, 0.0, 1.0], (3, 1)),
            SkyJacobian=np.tile(np.eye(3, 2), (3, 1, 1)),
            PixelJacobian=np.tile(np.diag([2.0, 3.0]), (3, 1, 1)),
            BeamValid=np.array([1, 0, 1]),
            CentralValid=np.ones(3),
            BeamReason=np.array([0, 0, 3]),
            RayStatus=np.full(3, v.z.v.ESCAPED),
        )
        out = v.new_values(data)
        eq(out["usable"], [True, False, False])
        eq(out["label"], [1, 1, -1])
        eq(out["t"][0], [[2, 0], [0, 3], [0, 0]])

    def test_frozen_case(self):
        root = self.out
        with patch.object(v, "ROOT", root), patch.object(v.h, "ROOT", root):
            (root / "lock").write_text("")
            (root / "control.exit").write_text("0")
            np.savez(root / "meta0.npz", mask=np.zeros(128 * 96))
            a = dict(
                self.a,
                ids=np.c_[self.x[:, 0] + 128 * self.x[:, 1], np.zeros(4, int)],
                offset=np.zeros((4, 2)),
            )
            (root / "ingest").mkdir()
            np.savez(root / "ingest/0E66.npz", **v.data(a))
            v.seal(
                root / "ingest/seal", dict(files=v.h.digest(root / "ingest"))
            )
            eq(v.base(0)["key"], a["key"])
            v.store_case("fixture", a, 0, [0], reg=0)
            saved, model, field = v.feed("fixture", 0)
            eq(saved["ids"][:, 0], [6108, 6236, 6109, 6237])
            eq(model["ok"], False)
            eq(field.lab, [0, 1, 1, 1])
            eq(field.m.tri, a["tri"])
            cut = pd.DataFrame(
                dict(
                    radius=[28.75, 29.0, 29.25],
                    resolved=True,
                    uncertainty=1.0e-8,
                )
            )
            q = v.cross_info(saved, model, field, None, cut, 0)
            eq(q.edge.values, [False, True, False])
            eq(q.native.values, False)
            eq(q.chord.values, 0.5)

            with patch.object(
                v.z.c, "grid", return_value=(np.zeros((1, 2)), np.ones(1))
            ):
                rows = v.screen("fixture", saved, model, field)
                eq(rows.hull.sum(), 12284)
                eq(rows.native.sum(), 0)
            (root / "hzero").mkdir()
            (root / "hzero/fixture").mkdir()
            v.seal(root / "hzero/fixture/seal", {})
            with patch.object(
                v, "schedules", return_value=[("fixture", 0, 0, "a", 4, [0])]
            ):
                v.verify_lock()
                import json

                eq(
                    json.loads((root / "predictions").read_text())["fixture"],
                    [
                        v.b.sha(root / part / "seal")
                        for part in ("fixture", "hzero/fixture")
                    ],
                )
                (root / "hzero/fixture/bad").write_text("stale")
                with self.assertRaises(AssertionError):
                    v.hzero("A")

                with self.assertRaises(AssertionError):
                    v.score(root)

            v.store_case("fixture", a, 0, [0], reg=0)
            (root / "fixture/model").write_text("{}")
            with patch.object(
                v, "schedules", return_value=[("fixture", 0, 0, "a", 4, [0])]
            ):
                with self.assertRaises(AssertionError):
                    v.precision(root)
                with self.assertRaises(AssertionError):
                    v.score_case("fixture", 0, 0, "a", 4, [0])

            with self.assertRaises(AssertionError):
                v.frozen("fixture")
            (root / "ingest/0E66.npz").write_bytes(b"stale")
            with self.assertRaises(AssertionError):
                v.metadata()

    def test_ordered_history(self):
        old = pd.DataFrame(dict(left=[1, 1, -1], radius=[1.0, 1.02, 1.04]))
        ev = pd.DataFrame(dict(left=[1, 1, -1], radius=[1.018, 1.021, 1.05]))
        eq(v.trajectories(old, ev), {0: 1, 2: 2})
        with patch.object(v, "ROOT", self.out):
            v.seal(self.out / "plan", dict(orders=[[dict(U=[], D=[]), 0]]))
            names = []
            for case, i, reg, pol, n, ks in v.schedules("A"):
                names.append(case)
                dest = self.out / "score" / case
                dest.mkdir(parents=True)
                v.table(dest / "errors.csv", [dict(cost=n)])
                v.seal(dest / "seal", v.h.digest(dest))
            eq(names[:2], ["A0D_32", "A0D_64"])
            eq(
                v.read_scores("A", "errors").cost.values,
                [32, 64, 128, 256, 0, 32, 64, 128, 256],
            )

    def test_ray_partition(self):
        a = dict(self.a)
        a.update(
            label=np.ones(4, int),
            usable=np.ones(4, bool),
            ids=np.c_[self.x[:, 0] + 128 * self.x[:, 1], np.zeros(4, int)],
            offset=np.zeros((4, 2)),
            n=np.tile([0.0, 0.0, 1.0], (4, 1)),
            t=np.tile(np.eye(3, 2), (4, 1, 1)),
        )
        with patch.object(v, "ROOT", self.out):
            np.savez(self.out / "meta0.npz", mask=np.zeros(128 * 96))
            field = v.field(a, 0)
            pred = v.evaluate(field, np.array([[93.0, 48.0], [92.0, 47.0]]))
            eq(pred.owner.values, [3, 0])
            eq(pred.det.values, [1, 1])
            field.lab[0] = 0
            field.usable[0] = False
            with patch.object(
                field.m,
                "classify",
                return_value=(np.ones(1, int), np.zeros(1, int)),
            ):
                repaired = v.evaluate(field, np.array([[92.125, 47.25]]))
            self.assertNotEqual(repaired.owner.item(), 0)
            part = v.partition(field, dict(ok=np.zeros(2, bool)), 0, 28.6, 29.4)
            # Half-integer y is assigned to the higher parent row.
            eq(part.site.values, [1, 3])
            eq(part.lo.values, [28.6, 29.0])
            eq(part.hi.values, [29.0, 29.4])
            eq(v.fallback(field, part, 0), [])
            eq(v.poly_events({}, part, 0), [])

    def test_screen_parity(self):
        raw = np.array([0.0, 0.0, 2.0])
        j = np.array([[4.0, 1.0], [0.0, -6.0], [3.0, 1.0]])
        n, t, d = v.normalize(raw, j)
        eq(n, [0, 0, 1])
        eq(t, [[2, 0.5], [0, -3], [0, 0]])
        eq(d, -6.0)
        for a in (np.eye(2), np.array([[0.0, 0.5], [2.0, 0.0]])):
            eq(v.normalize(raw, j @ a)[2], -6 * np.linalg.det(a))
        with np.errstate(invalid="raise"):
            with self.assertRaises(FloatingPointError):
                v.normalize(np.zeros(3), j)

    def test_shared_checkpoint(self):
        sizes = {"G": 21, "D": 19}
        with (
            patch.object(
                v,
                "histories",
                side_effect=lambda reg, pol: dict(history=range(sizes[pol])),
            ),
            patch.object(v, "CHECK", [0, 16, 32]),
        ):
            eq(v.checkpoints(0), [0, 16, 19])
            sizes["G"] = 0
            eq(v.compact(None, 0), dict(n=0, trials={}, keys=[]))

    def test_coordinates(self):
        a = self.a
        key = a["key"]
        eq(v.midpoint(*key[[0, 3]]), v.midpoint(*key[[1, 2]]))
        self.assertIsNone(v.midpoint(key[0], key[1] + 1))
        eq(a["tri"], [[0, 2, 3], [0, 3, 1]])
        large = np.array(
            [[1, 1], [1, 95 * v.S], [127 * v.S, 1], [127 * v.S, 95 * v.S]]
        )
        eq(v.topology(large), a["tri"])
        p = np.vstack((large, large.mean(0).astype(int)))
        eq(len(v.insert(p, a["tri"], 4)), 4)
        xy = np.array([[-0.3, 95.37], [65.5, 23.5], [127.49, 9.25]])
        ids = v.z.encode(xy)
        eq(ids[:, 0], [12160, 3138, 1279])
        eq(v.b.h.positions(ids[:, 0].astype(int)) + ids[:, 1:], xy)

    def test_selection(self):
        a = self.a
        f = v.features(a, a["tri"])
        assert f["mixed"].all() and np.isfinite(f["res"]).all()
        with (
            patch.object(v.z, "table", side_effect=AssertionError),
            patch.object(v.z, "BC", self.out),
        ):
            picks, stats = v.choose(a, 0, "D", 3, 16)
            (self.out / "scan0.csv").write_text("poison")
            eq(v.choose(a, 0, "D", 3, 16), (picks, stats))
        eq(len(picks), 1)
        eq(picks[0]["rule"], "G")
        eq(picks[0]["key"], v.midpoint(a["key"][0], a["key"][3]))
        eq(v.needed(a, 0), set(map(tuple, a["key"])))
        a["usable"][:] = False
        f = v.features(a, a["tri"])
        assert np.isnan(f["ext"]).all() and np.isnan(f["res"]).all()
        eq(v.priority(np.ones(2), np.zeros(2), f)[1], [2.0, 2.0])
        a["label"][0] = -1
        eq(v.choose(a, 0, "G", 0, 16)[0], [])

    def test_gates(self):
        n = np.array([[[0.0, 0, 1]] * 3])
        controls = [n.copy() for _ in range(3)]
        controls[2][0, 1] *= -1
        ok, chart, *_ = v.h.eligible(n, controls, [True])
        assert not ok[0] and chart[0]
        n[0, 1] *= -1
        assert not v.h.eligible(n, controls, [True])[1][0]
        x = self.x[self.a["tri"]]
        lam, g = v.h.basis(x, np.array([[92.5, 47.5]] * 2))
        eq((lam / v.norm(g, axis=2)).min(1), [0, 0])

    def test_cache(self):
        with (
            patch.object(v, "BANK", self.out),
            patch.object(v, "lock", return_value="ok"),
        ):
            c = v.Cache(False, True)
            c.bound[(0, False)] = ({}, None)
            key = (1, 2)
            c.seen[(0, False), key] = (0, 0)
            c.data.append(dict(n=np.array([[1, 2, 3]])))
            c.batch("A0", 0, [key])
            eq(c.calls, 0)
            eq(c.get(0, [key])["n"], [[1, 2, 3]])
            with self.assertRaises(KeyError):
                c.get(0, [key], True)
            with self.assertRaises(KeyError):
                c.get(1, [key])
            eq(len(v.extend(self.a, c, 0, [], [])["xy"]), 4)
            with self.assertRaises(AssertionError):
                v.atomic(self.out / "A0.json", b"bad")
            p = self.out / "B1.npz"
            p.with_suffix(".reserved").write_text("[1]")
            with self.assertRaises(ValueError):
                v.z.d.x.pending(p, True)
            p.touch()
            with self.assertRaises(AssertionError):
                v.b.receipt(p, 1, "wrong")
            for stage, cap in v.CAP.items():
                v.quota(stage, cap - 1, 1)
                with self.assertRaises(ValueError):
                    v.quota(stage, cap, 1)

    def test_scoring(self):
        q = pd.DataFrame(
            dict(
                radius=[0.01, 0.0103],
                resolved=True,
                sign=[1, -1],
                uncertainty=0.00001,
                spacing=0.0003,
            )
        )
        p = pd.DataFrame(
            dict(
                radius=[0.01, 0.01031, 0.0103],
                left=[1, -1, 1],
                right=[-1, 1, -1],
                isolated=True,
                seam=[True, False, False],
                smooth=True,
            )
        )
        r, _ = v.z.matching(q, p)
        r["strict"] = r.match
        v.audit_roots(r, p)
        eq(r.match.notna().values, [False, True])

    def test_convergence(self):
        with (
            patch.object(v, "ROOT", self.out),
            patch.object(v.sys, "argv", ["study", "synthetic"]),
        ):
            v.run()
        df = v.h.csv(self.out / "synthetic" / "cells.csv")
        for name, target in [("flat", 0), ("double", 2), ("fold", 1)]:
            for method in "QH":
                y = df[(df.name == name) & (df.method == method)]
                eq(y[y.level == 6]["count"].sum(), target)
                if target:
                    assert (
                        y[y.level == 6].error.max()
                        < y[y.level == 0].error.max()
                    )
        # All coarse cubic vertex parities are positive.
        assert 3 * (0.19 * 0.5) ** 2 > 0.08**2

    def test_signed_cuts(self):
        (self.out / "lock").write_text("")
        (self.out / "control.exit").write_text("0")
        root = self.out
        self.stack.enter_context(patch.object(v, "ROOT", root))
        self.stack.enter_context(patch.object(v.z, "BC", root))
        self.stack.enter_context(patch.object(v.h, "ROOT", root))
        np.savez(root / "meta0.npz", mask=np.zeros(128 * 96))
        a = dict(
            self.a,
            ids=np.c_[self.x[:, 0] + 128 * self.x[:, 1], np.zeros(4, int)],
            offset=np.zeros((4, 2)),
        )
        v.h.write(root, "capture0_1e-10_2000", [dict(radius=28.0, lo=28.0)])
        v.h.write(
            root,
            "scan0",
            dict(radius=[28.75, 29.0], k=0, x=0.0, y=0.0, z=1.0, visibility=1),
        )
        v.h.write(
            root,
            "reference0",
            dict(
                radius=[28.75, 29.0],
                k=0,
                resolved=True,
                uncertainty=1.0e-9,
                sign=[1, -1],
            ),
        )
        (root / "score").mkdir()
        (root / "cost").mkdir()
        v.h.write(root / "cost", "logical", dict(case=list("ABC"), seconds=1.0))
        for case in "ABC":
            v.store_case(case, a, 0, [0], reg=0)
            zero = root / "hzero" / case
            zero.mkdir(parents=True)
            v.h.write(
                zero,
                "events",
                [
                    dict(
                        k=0,
                        radius=28.75,
                        left=1,
                        right=-1,
                        method="H0",
                        isolated=True,
                        seam=False,
                        generic=False,
                    )
                ],
            )
            v.h.write(
                zero,
                "switches",
                [
                    dict(
                        k=0,
                        radius=28.8,
                        left=1,
                        right=-1,
                        method="H0",
                        kind="jump",
                        jump=0.2,
                    )
                ],
            )
            result = v.score_case(case, 0, 0, "G", 0, [0])
            eq(result["cuts"].reference.tolist(), ["+-"] * 4)
            folder = root / "score" / case
            folder.mkdir()
            for name, frame in result.items():
                v.h.write(folder, name, frame)
            v.seal(folder / "seal", v.h.digest(folder))
        v.h.write(
            root / "score", "crossings", result["roots"].assign(arm="E66")
        )
        with patch.object(
            v, "schedules", side_effect=lambda group: [(group, 0)]
        ):
            v.summarize(root)
        pairs = v.h.csv(root / "pairs.csv")
        eq(pairs.clean.values, np.zeros(6, bool))
        np.testing.assert_allclose(pairs.spacing.values, 0.25)

    def test_photometry_mask(self):
        root = self.out
        for module in [v, v.e, v.b]:
            self.stack.enter_context(patch.object(module, "ROOT", root))
        (root / "bank").mkdir()
        v.b.seal(
            root / "sample.json", dict(strata=[dict(Nh=2, nh=2, chosen=[0, 1])])
        )
        g = dict(
            ids=np.array([0, 2]),
            pop=np.array([0, 2]),
            weight=np.ones((2, 8)),
            xy=np.zeros((2, 8, 1, 2)),
        )
        np.savez(
            root / "bank/60_16.npz",
            ref=np.ones((2, 8, 1)),
            sky=np.tile([0.0, 0.0, 1.0], (2, 8, 1, 1)),
        )
        np.savez(root / "bank/60_16_E66.npz", area=np.ones(2))
        (root / "A0U_0").mkdir()
        v.seal(root / "A0U_0/seal", dict(stale="hash"))
        with (
            patch.object(v.e.a, "load_geometry", return_value=g),
            self.assertRaises(AssertionError),
        ):
            v.photometry(root)

    def test_solver_pairing(self):
        root = self.out
        self.stack.enter_context(
            patch.multiple(v, ROOT=root, BANK=root / "bank", REG=v.REG[:1])
        )
        self.stack.enter_context(patch.object(v.z, "BC", root))
        self.stack.enter_context(patch.object(v.h, "ROOT", root))
        (root / "lock").write_text("")
        (root / "control.exit").write_text("0")
        v.seal(root / "plan", dict(protocol=v.lock(), orders=[]))
        a = dict(
            self.a,
            ids=np.c_[self.x[:, 0] + 128 * self.x[:, 1], np.zeros(4, int)],
            offset=np.zeros((4, 2)),
            usable=np.ones(4, bool),
            label=np.ones(4, int),
            n=np.tile([0.0, 0.0, 1.0], (4, 1)),
            t=np.tile(np.eye(3, 2), (4, 1, 1)),
        )
        key = (np.array([92.5, 47.5]) * v.S).astype(int)
        for i in range(4):
            for pol in "GD":
                v.seal(
                    root / f"B{i}{pol}",
                    dict(history=[dict(key=key, gen=1)], batches=[]),
                )
        np.savez(
            root / "meta0.npz", Time=np.zeros(4), RayStatus=np.zeros(4, int)
        )
        for i in range(3):
            np.savez(
                root / f"T{i}_test.npz",
                identity=np.array([[6108, 0, 0.0, 0.0]]),
            )
        cache = v.Cache(False, True)
        values = dict(
            n=a["n"][:1],
            t=a["t"][:1],
            label=np.ones(1, int),
            usable=np.ones(1, bool),
            ids=a["ids"][:1],
            offset=a["offset"][:1],
            time=np.zeros(1),
            status=np.zeros(1, int),
        )
        cache.names = ["loose", "tight"]
        cache.data = [
            values,
            dict(
                values,
                t=np.array([[[2.0, 0.0], [0.0, -3.0], [0.0, 0.0]]]),
                time=np.ones(1),
            ),
        ]
        cache.seen[(0, False), tuple(key)] = (0, 0)
        for k in [key, *a["key"]]:
            cache.seen[(0, True), tuple(k)] = (1, 0)
        with (
            patch.object(v, "Cache", return_value=cache),
            patch.object(cache, "batch"),
            patch.object(v, "schedules", return_value=[]),
            patch.object(v, "base", return_value=a),
        ):
            v.sensitivity(root)
        rows = v.h.csv(root / "solver.csv")
        eq(rows.det.values, np.ones(5))
        eq(rows.tight_det.values, -6)
        eq(rows.flip.values, True)
        eq(rows.original.sum(), 4)

    def test_local_extent(self):
        from types import SimpleNamespace

        xy = v.z.CENTER + np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]])
        mesh = v.w.Mesh((6 * xy).astype(int), [1, 1, 0])
        field = SimpleNamespace(
            m=mesh,
            z=xy,
            trees=[(np.arange(3), v.cKDTree(xy))],
            usable=np.ones(3, bool),
            mat=np.array([2 * np.eye(2), np.eye(2), np.eye(2)]),
        )
        cuts = v.cuts(field, 0, 0.0, 1.0)
        self.assertLess(np.min(abs(cuts - 1 / 3)), 1.0e-12)
        core, selected, _ = v.local(self.a, 0)
        eq(core, [0, 1])
        eq(selected, [0, 1])
        q = pd.DataFrame(
            dict(
                radius=[0.1],
                sign=[1],
                spacing=[0.1],
                uncertainty=[0.0],
                match=[0.1],
                strict=[0.1],
            )
        )
        pool = pd.DataFrame(
            dict(
                radius=[0.1],
                left=[1],
                right=[-1],
                isolated=True,
                seam=False,
                smooth=False,
            )
        )
        with self.assertRaises(AssertionError):
            v.audit_roots(q, pool)

    def test_history_replay(self):
        from unittest.mock import Mock

        root = self.out
        with patch.multiple(v, ROOT=root, BANK=root):
            v.seal(
                root / "B0G", dict(history=[dict(key=[2, 4])], batches=["B0_0"])
            )
            v.seal(root / "B0D", dict(history=[], batches=[]))
            v.seal(
                root / "B0_0.json", dict(context=dict(picks=[dict(key=[2, 4])]))
            )
            cache = Mock()
            v.restore(cache, 1)
            eq(cache.batch.call_args.args, ("B0_0", 0, [[2, 4]]))


if __name__ == "__main__":
    unittest.main()
