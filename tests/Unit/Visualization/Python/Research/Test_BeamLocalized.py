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
    def test_survey_counts(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        import pandas as pd

        # The archived gate fixes the logical count at 1008 blocks of 512.
        # Reuse a zero block except for the first 349 E26 changes.
        parents = list(range(126))
        chunks = [dict(parent=i // 8, j=i % 8, id=i) for i in range(1008)]
        request = dict(parents=parents, chunks=chunks, fingerprint="fixture")
        block = np.zeros((512, 10), np.int8)
        first = block.copy()
        first[:349, 1] = 1

        def predict(parent, points):
            return first if parent == 0 and points[0, 0] == 0 else block

        def points(purpose, j, parent):
            return np.full((512, 2), j / 10)

        search = SimpleNamespace(
            predict=predict,
            oracle=lambda *args: None,
            visible=np.array([0, 1], np.int8),
        )
        data = dict(
            DegeneratePole=np.zeros(512, bool),
            RayStatus=np.full(512, 2),
            Crossed=np.zeros(512, bool),
            Ambiguous=np.zeros(512, bool),
            Grazing=np.zeros(512, bool),
            SkyDirection=np.zeros((512, 3)),
        )
        local = pd.DataFrame(chunks)
        saved = local.assign(method="B", changed=0.0, H=0.0)
        repair = local.assign(method="E26", changed=0.0, H=0.0)
        repair.loc[0, "changed"] = 348 / 512
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(l, "RESULT", Path(tmp)),
            patch.object(l, "archive", return_value=({}, {}, request)),
            patch.object(l, "Search", return_value=search),
            patch.object(l.b, "points", points),
            patch.object(l.b, "valid_reference", lambda s, ch: data),
        ):
            local.to_csv(Path(tmp) / "localization.csv", index=False)
            pd.concat([saved, repair]).to_csv(
                Path(tmp) / "nodes.csv", index=False
            )
            for name in ("visibility", "savings"):
                local.to_csv(Path(tmp) / (name + ".csv"), index=False)
            with self.assertRaisesRegex(
                AssertionError, "Max absolute difference.*1"
            ):
                l.survey()

    def test_screen_domains(self):
        from unittest.mock import Mock, patch

        from scipy.spatial import cKDTree

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(l, "ROOT", Path(tmp)),
        ):
            root = Path(tmp)
            l.b.seal(root / "replay.json", {})
            ids = np.arange(6)
            pop = dict(parent=ids, E=ids == 0, M=ids == 1, near=ids == 2)
            search = Mock(all_known=True, near=cKDTree([[0.0, 0.0]]))
            search.nearby.side_effect = lambda p: {7} if p <= 4 else set()
            with (
                patch.object(l, "archive", return_value=(pop, {}, {})),
                patch.object(l, "protocol", return_value=dict(version=1)),
                patch.object(l, "Search", return_value=search),
                patch.object(
                    l, "stage", side_effect=[dict(n=n) for n in (8, 16, 32)]
                ) as stage,
            ):
                l.screen()
                self.assertEqual(
                    [call.args[2] for call in stage.call_args_list], [8, 16, 32]
                )
                assert_equal(stage.call_args.args[3], ids < 5)
                record = l.b.read(root / "geometry.json")
                self.assertEqual(record["pruned"], 1)
                self.assertEqual(record["oracle"], list(range(6)))

    def test_archive_and_search(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        scene = dict(
            cacheKey="camera", recipe=dict(inclination=60), metadata={}
        )
        ray = l.v.ray_key("camera")
        sample = dict(plan="sealed", rayKey=ray, fingerprint=l.v._sha256(ray))
        plan = dict(digest="sealed", costs=[26, 52, 66], keys=list(range(194)))
        pop = dict(parent=np.arange(12260), mask=np.arange(12288) >= 12260)
        with (
            patch.object(l.b, "scene", return_value=scene),
            patch.object(l.b, "planned", return_value=plan),
            patch.object(l.b, "read", return_value=sample),
            patch.object(l.b, "orientation"),
            patch.object(l.b, "pop", return_value=pop),
        ):
            self.assertIs(l.archive()[0], pop)
            sample["plan"] = "foreign"
            with self.assertRaises(AssertionError):
                l.archive()

        def frame(beams, extra, ids, mask):
            rows = dict(
                RayIndex=np.array([0, 1, 0]),
                SampleId=np.array([0, 0, 1]),
                PixelOffset=np.array([[0.0, 0], [0.0, 0], [0.25, 0]]),
            )
            size = 2 + len(ids)
            index = SimpleNamespace(
                rows={key: v[:size] for key, v in rows.items()},
                classes=np.array([1, 1, 0])[:size],
            )
            return SimpleNamespace(
                index=index, central_flagged=np.zeros(size, bool)
            )

        sets = {name: [0] if name.startswith("E") else [] for name in l.METHODS}
        plan["identities"] = [[0, 1, 0.25, 0]]
        with (
            patch.object(
                l.b, "load_base", return_value=SimpleNamespace(num_rows=16704)
            ),
            patch.object(l.b, "study"),
            patch.object(l.b, "prefixes", return_value=sets),
            patch.object(l.b.r, "union_frame", side_effect=frame),
            patch.object(l.b.h, "IDS", np.array([0, 1])),
        ):
            search = l.Search(pop, plan, sample)
        assert_equal(search.code, [1, 1, 0])
        self.assertEqual(search.additions, [(2, 1)])
        x = np.array([[0.25, 0]])
        owners = search.predict(0, x)
        assert_equal(owners, [[0, 2, 0, 0, 2, 0, 0, 2, 0, 0]])

        def nearest(index, *args):
            return dict(
                Row=np.array([[len(index.classes) - 1]]),
                CoincidentVisibilityConflict=np.array([False]),
            )

        with (
            patch.object(l.neighbors, "nearest_owners", side_effect=nearest),
            self.assertRaises(AssertionError),
        ):
            search.oracle(0, x, owners)
        with (
            patch.object(
                l,
                "archive",
                return_value=(
                    pop,
                    plan,
                    dict(chunks=[dict(id=0, parent=0, j=0)], fingerprint="fp"),
                ),
            ),
            patch.object(l, "Search", return_value=search),
            patch.object(search, "oracle"),
            self.assertRaisesRegex(AssertionError, "516096"),
        ):
            l.survey()

    def test_stage_reports(self):
        from unittest.mock import patch

        import pandas as pd
        from matplotlib.figure import Figure

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(l, "ROOT", Path(tmp)),
        ):
            root = Path(tmp)
            l.b.seal(root / "manifest.json", dict(version=1))
            ids = np.arange(12260)
            p = dict(parent=ids, E=ids % 2 == 0, M=ids % 4 < 2)
            plan = dict(identities=[[0, 1, 0.25, 0]])
            codes = np.ones((8, 10), int)
            codes[:, 7] = 0
            owners = np.zeros((8, 10, 2), int)
            owners[:, 7, 1] = 1
            mask = np.full(8, 64 + 512 + 1024)
            for n in (8, 16, 32):
                np.savez(
                    root / f"stage{n}.npz",
                    codes=codes,
                    launch=np.zeros((8, 3)),
                    draw=np.arange(8),
                    owners=owners,
                    mask=mask,
                    active=ids == 0,
                )
            with (
                patch.object(l, "archive", return_value=(p, plan, None)),
                patch.object(
                    l, "reference", return_value=(np.zeros(24, int), [])
                ),
            ):
                l.analyze()
            out = root / "results"
            lock = l.b.read(out / "lock.json")
            self.assertEqual(lock["decision"]["contrast"], "B-E66")
            self.assertTrue(lock["decision"]["conflict"])
            frame = pd.read_csv(out / "draws.csv")
            assert_allclose(
                frame.query("contrast=='B-E66' and n==32").perMillion,
                1.0e6 / (12260 * 2048),
            )
            with patch.object(Figure, "savefig", autospec=True) as save:
                l.figures()
                self.assertEqual(
                    [x.args[1].name for x in save.call_args_list],
                    ["maps.png", "curves.png"],
                )
                self.assertAlmostEqual(
                    save.call_args_list[0]
                    .args[0]
                    .axes[0]
                    .images[0]
                    .get_array()[0, 0],
                    1 / 2048,
                )

    def test_sparse_stage(self):
        from types import SimpleNamespace
        from unittest.mock import patch

        import pandas as pd
        from scipy.spatial import cKDTree

        search = l.Search.__new__(l.Search)
        search.keys = np.array([[0, 0], [1, 0], [0, 1]])
        search.first = 2
        search.centers = np.array([[0, 0], [1, 0], [0, 0]])
        search.off = np.array([[0.0, 0], [0.0, 0], [0.25, 0]])
        search.tree = cKDTree(search.centers[:2])
        search.near = cKDTree([[0.25, 0]])
        search.priority = np.array([0, 2, 1])
        search.span = 3
        search.additions = [(2, 1)]
        search.code = np.array([1, 1, 0])
        search.visible = np.array([0, 0, 1])
        self.assertEqual(search.nearby(0), {2})
        self.assertEqual(search.nearby(9), set())
        x = np.array([[0.25, 0], [0.125, 0], [0.5, 0]])
        winners = search.predict(0, x)
        assert_equal(winners[:, 0], [0, 0, 0])
        assert_equal(winners[:, [1, 4, 7]], [[2, 2, 2], [0, 0, 0], [2, 2, 2]])
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(l, "ROOT", Path(tmp)),
            patch.object(
                l, "sample", return_value=np.tile([0.25, 0], (128, 1))
            ),
        ):
            ids = np.arange(12260)
            pop = dict(parent=ids, E=ids % 2 == 0, M=ids % 4 < 2)
            result = l.stage(search, pop, 8, ids == 0, set())
            self.assertEqual(result["union"], 1024)
            self.assertEqual(result["pruned"], 12259 * 1024)
            rows, stats, domains, launches = l.summarize_stage(
                Path(tmp),
                8,
                np.zeros(1024, int),
                pop,
                dict(identities=[[0, 1, 0.25, 0]]),
            )
            self.assertEqual(rows[0]["denominator"], 12260 * 128)
            self.assertEqual(stats[0]["gain"], 1024)
            self.assertAlmostEqual(stats[0]["mean"], 1 / 12260)
            self.assertAlmostEqual(stats[0]["perMillion"], 1.0e6 / 12260)
            self.assertEqual(launches[0]["right"], 0)
            self.assertEqual(domains[0]["benefiting"], 1)
            frame = pd.read_csv(Path(tmp) / "parents8.csv")
            self.assertEqual(frame["B-E26"].iloc[0], 1024)

    def test_local_requests(self):
        from unittest.mock import patch

        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.object(l, "ROOT", Path(tmp)),
            patch.object(l, "OLD", Path(tmp)),
            patch.object(l, "STAGES", (8,)),
        ):
            root = Path(tmp)
            ray = l.v.ray_key("camera")
            meta = dict(
                rayKey=ray,
                fingerprint=l.v._sha256(ray),
                chunks=[],
                digest="sample",
            )
            with (
                patch.object(
                    l,
                    "archive",
                    return_value=(
                        {},
                        dict(digest="plan", population="population"),
                        meta,
                    ),
                ),
                patch.object(
                    l.b,
                    "scene",
                    return_value=dict(
                        digest="scene", metadata={}, cacheKey="camera"
                    ),
                ),
            ):
                for name in (
                    "scene.json",
                    "round.json",
                    "population.json",
                    "plan.json",
                    "SHA256SUMS",
                ):
                    (root / name).write_bytes(b"fixture")
                sample_file = root / "sample.json"
                l.b.seal(sample_file, dict(chunks=[dict(id=31), dict(id=2)]))
                self.assertEqual(
                    l.cache_files(),
                    [
                        str(root / "ordinary_031.h5"),
                        str(root / "ordinary_002.h5"),
                    ],
                )
                sample_file.unlink()
                l.b.seal(sample_file, dict(chunks=[]))
                replay = l.b.seal(root / "replay.json", {})
                config = l.b.seal(
                    root / "protocol.json",
                    dict(l.protocol(), replay=replay["digest"]),
                )
                self.assertEqual(config["primary"], "B-E66")
                self.assertEqual(config["draws"], 8)
                file = root / "stage8.npz"
                np.savez(
                    file, launch=[[1.0, 0, 0], [1.0, 0.25, 0], [1.0, 0, 0]]
                )
                l.b.seal(
                    root / "geometry.json",
                    dict(
                        protocol=config["digest"],
                        stages=[dict(n=8, sha=l.sha(file), logical=3)],
                    ),
                )
                l.main("plan")
                m, request, missing = l.check_request()
                self.assertEqual(
                    (m["duplicates"], m["missing"], m["cap"]), (1, 2, 2)
                )
                assert_equal(request["occurrence"], [0, 1, 0])
                assert_equal(missing, [[1.0, 0, 0], [1.0, 0.25, 0]])
                path = root / "localized_0000.h5"
                self.assertEqual(l.path_for(m["chunks"][0]), path)
                fake = FakeReferenceTracer(overrides={1: (1, True)})
                with (
                    patch.object(l.b, "rt") as rt,
                    patch.object(l.b, "camera"),
                    patch.object(l.b, "orientation"),
                    patch.object(l.b, "key", return_value="camera"),
                    patch.object(
                        l.v, "ReferenceRayTracer", return_value=fake
                    ) as tracer,
                ):
                    rt.num_threads.return_value = 6
                    l.main("trace")
                    l.main("resume")
                    tracer.assert_called_once()
                    self.assertEqual(fake.num_rays, 2)
                    outcomes, ledger = l.reference()
                    assert_equal(outcomes, [0, 0, 0])
                    self.assertEqual(ledger[0]["sky"], 2)
                    with self.assertRaisesRegex(ValueError, "resume"):
                        l.main("trace")
                file.write_bytes(b"stale")
                with self.assertRaises(AssertionError):
                    l.geometry()
                out = root / "results"
                out.mkdir()
                (out / "table").write_text("modified")
                l.b.seal(out / "lock.json", dict(files=dict(table="wrong")))
                with self.assertRaises(AssertionError):
                    l.audit()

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
