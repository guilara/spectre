# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

from spectre.Visualization import BeamDirections as directions


class TestBeamDirections(unittest.TestCase):
    def test_reference_identity(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        e = directions
        with TemporaryDirectory() as tmp, patch.object(e.c, "ROOT", Path(tmp)):
            e.b.seal(
                Path(tmp) / "protocol.json",
                dict(parents=list(range(27)), fingerprint="new"),
            )
            with self.assertRaises(AssertionError):
                e.references("90_8", dict(fingerprint=np.array("old")))

    def test_archive_measurement(self):
        from contextlib import ExitStack
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        import matplotlib.pyplot as plt
        import pandas as pd
        from matplotlib.figure import Figure

        e = directions
        with ExitStack() as stack:
            root = Path(stack.enter_context(TemporaryDirectory()))
            for module in (e, e.b):
                stack.enter_context(patch.object(module, "ROOT", root))
            (root / "protocol.lock").write_text("")
            bank = root / "bank"
            bank.mkdir()
            ids = np.array([0, 2])
            shape = (2, 8, 1)
            g = dict(
                ids=ids,
                pop=ids,
                weight=np.ones((2, 8)),
                xy=np.zeros((*shape, 2)),
            )
            stack.enter_context(
                patch.object(e.a, "load_geometry", return_value=g)
            )
            e.b.seal(
                root / "sample.json",
                dict(strata=[dict(Nh=2, nh=2, chosen=[0, 1])]),
            )
            sky = np.broadcast_to([1.0, 0.0, 0.0], (*shape, 3))
            ref = np.ones(shape, int)
            truth = dict(ref=ref, sky=sky, Lref=ref)
            vector = np.broadcast_to([0.0, 1.0, 0.0], (*shape, 4, 3))
            z = np.zeros((*shape, 4))
            data = dict(
                lab=np.stack([ref * 0, ref], -1),
                eligible=ref,
                area=np.array([0.25, 0.5]),
                owner=z.astype(int),
                direction=vector,
                identity=np.array([[0, 1, 0.0, 0.0]]),
                distance=z,
                extent=z,
                L=z + 3,
                why=ref * 0,
                outside=ref == 0,
            )
            files = {}
            for stage in ("60_16", "90_8", "90_16", "90_32"):
                for name, block in (("", truth), ("_B", data), ("_E66", data)):
                    file = stage + name + ".npz"
                    np.savez(bank / file, **block)
                    files[file] = e.a.digest(block)
            e.b.seal(bank / "lock.json", dict(protocol=e.lock(), files=files))
            out = root / "results"
            e.analyze(bank, out)
            angles = pd.read_csv(out / "angles.csv")
            selected = angles.query("method=='D3' and subset=='new'")
            npt.assert_allclose(selected.RMS.values, [np.pi / 2] * 8)
            npt.assert_allclose(selected.energyRMS.values, [2] * 8)
            with np.load(out / "90_32_E66.npz") as saved:
                npt.assert_allclose(saved["flux"][:, 0, 3, 0, 0], [0.25, 0.5])
            before = plt.get_fignums()
            with patch.object(Figure, "savefig", autospec=True) as save:
                e.figures(out)
                self.assertEqual(save.call_count, 2)
                axes = save.call_args.args[0].axes
                npt.assert_allclose(
                    axes[0].collections[0].get_offsets()[8], [2.0, 0.0]
                )
                self.assertEqual(axes[2].get_title(), "Minimum extent")
            self.assertEqual(plt.get_fignums(), before)

    def test_energy_keys(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from types import SimpleNamespace
        from unittest.mock import patch

        e = directions

        def rows(offset, value):
            return dict(
                RayIndex=[0], PixelOffset=[[offset, 0.0]], State=[[0.0, value]]
            )

        with (
            TemporaryDirectory() as tmp,
            patch.object(e, "ROOT", Path(tmp)),
            patch.multiple(
                e.x,
                read=lambda angle: ({}, None),
                baseline=lambda angle: SimpleNamespace(arrays=rows(0.0, 2)),
                archived=lambda angle: SimpleNamespace(arrays=rows(0.25, 3)),
                read_tangent=lambda m: rows(-0.25, 4),
            ),
        ):
            path = Path(tmp) / "protocol.lock"
            path.write_text("")
            self.assertEqual(e.lock(), e.b.sha(path))
            self.assertEqual(
                e.energies(60),
                {(0, 0.0, 0.0): 2, (0, 0.25, 0.0): 3, (0, -0.25, 0.0): 4},
            )

    def test_shared_owner(self):
        from types import SimpleNamespace

        e = directions
        mesh = e.w.Mesh([[0, 0], [6, 0], [0, 6]], [1, 1, 1])
        rows = dict(
            RayIndex=np.array([0, 1, 128]),
            SampleId=np.zeros(3, int),
            PixelOffset=np.zeros((3, 2)),
            BeamValid=np.ones(3),
            SkyDirection=np.tile([0.0, 0.0, 1.0], (3, 1)),
        )
        index = SimpleNamespace(
            rows=rows,
            classes=np.zeros(3, int),
            footprints=dict(
                SkyMap=np.tile(np.eye(2), (3, 1, 1)),
                Basis=np.tile(np.eye(2, 3), (3, 1, 1)),
            ),
        )
        arm = e.x.NAMES[0]
        scene = SimpleNamespace(
            mesh={arm: mesh},
            search=SimpleNamespace(fs=[SimpleNamespace(index=index)]),
        )
        field = e.Field(scene, arm, {(p, 0.0, 0.0): p + 2 for p in (0, 1, 128)})
        x = np.array([0.0, 0.25, 0.5])
        result = field.evaluate(0, np.c_[x, x * 0])
        npt.assert_equal(result["owner"], 0)
        npt.assert_equal(result["L"], 2)
        npt.assert_allclose(
            result["direction"][:, 3], np.c_[np.sin(x), x * 0, np.cos(x)]
        )
        npt.assert_allclose(result["distance"][:, 0], x)

        from contextlib import ExitStack
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        with ExitStack() as stack:
            root = Path(stack.enter_context(TemporaryDirectory()))
            scene.p = dict(ids=np.array([0]), area=np.array([0.25]))
            scene.mesh.update(E66=mesh, B=mesh)
            scene.search.fs *= len(e.x.NAMES)
            stack.enter_context(patch.multiple(e, ROOT=root))
            stack.enter_context(patch.object(e.w, "ROOT", root))
            stack.enter_context(patch.object(e.w, "frozen", return_value=scene))
            stack.enter_context(
                patch.object(
                    e,
                    "energies",
                    return_value={(p, 0.0, 0.0): p + 2 for p in (0, 1, 128)},
                )
            )
            g = dict(ids=np.array([0]), xy=np.c_[x, x * 0][None, None])
            stack.enter_context(
                patch.object(e.a, "load_geometry", return_value=g)
            )
            stack.enter_context(
                patch.object(
                    e, "references", return_value=dict(ref=np.ones((1, 1, 3)))
                )
            )
            (root / "protocol.lock").write_text("")
            (root / "complete").mkdir()
            for tag in ["60_16", "90_8", "90_16", "90_32"]:
                np.savez(
                    root / f"complete/{tag}.npz", labels=np.ones((1, 1, 3, 4))
                )
            with patch.object(e.c, "Search") as old:
                old.return_value.evaluate.return_value = dict(
                    direction=result["direction"][:, 0],
                    ray=np.zeros(3),
                    sid=np.zeros(3),
                )
                e.generate(root / "bank")
                data = np.load(root / "bank/90_32_B.npz")
                npt.assert_equal(data["area"], [0.25])
                npt.assert_allclose(data["direction"][0, 0, :, 3, 0], np.sin(x))
                np.savez(
                    root / "complete/90_8.npz", labels=np.zeros((1, 1, 3, 4))
                )
                with self.assertRaises(AssertionError):
                    e.audit(root)
            for data in (rows, index.footprints):
                for key, val in data.items():
                    data[key] = np.concatenate([val, val[:1]])
            rows["RayIndex"][-1] = 129
            index.classes = np.zeros(4, int)
            stack.enter_context(
                patch.object(
                    e,
                    "energies",
                    return_value={
                        (p, 0.0, 0.0): p + 2 for p in (0, 1, 128, 129)
                    },
                )
            )
            square = e.w.Mesh([[0, 0], [6, 0], [0, 6], [6, 6]], [1, 1, 1, 0])
            scene.mesh.update(B=square, E66=square)
            g["ids"] = np.array([129, 0])
            e.continuity(root)
            edges = e.pd.read_csv(root / "edges.csv")
            npt.assert_equal(edges.parent.values, np.tile([0, 0, 129], 8))
            npt.assert_equal(
                edges.fraction.values, np.tile([0.25, 0.5, 0.75], 8)
            )

    def test_ratio(self):
        design = directions.a.Design(dict(pop=[0], ids=np.array([0])))
        q = directions.statistics(
            design, np.arange(8.0)[None, :], np.ones((1, 8))
        )
        npt.assert_allclose([q["mean"], q["se"]], [3.5, np.sqrt(0.75)])

    def test_ties(self):
        order = np.array([[4, 7, 9]])
        dist = np.ones_like(order)
        ray = np.array([[3, 8, 8]])
        sample = np.array([[0, 5, 2]])
        # At equal distance prefer the parent and then the lower sample ID.
        self.assertEqual(directions.nearest(order, dist, ray, sample, 8)[0], 9)
        extent = np.array([[1.0, 2.0, 3.0]])
        self.assertEqual(
            directions.nearest(order, dist, ray, sample, 8, extent)[0], 4
        )
        u = np.eye(3)
        npt.assert_allclose(directions.angle(u, -u), np.pi)
        npt.assert_equal(
            directions.hybrid(np.array([0, 1]), np.array([1, 1])), [True, False]
        )

    def test_cross(self):
        u = np.arange(8.0).reshape(1, 8, 1)
        z = np.ones_like(u)
        # With a constant second field each draw appears equally often.
        npt.assert_equal(directions.paired_cross(u, z), [3.5])
        npt.assert_allclose(directions.pseudo(u, z), [np.arange(8.0)])
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            directions.light(np.array([True]), np.full((1, 3), np.nan))

    def test_support(self):
        mask = np.array([[[True, False]], [[True, True]], [[False, False]]])
        result = directions.support_fields(
            mask, np.full(mask.shape, 0.25), np.array([4, 5, 6])
        )
        self.assertEqual(result, dict(count=3, mass=0.75, parents=2, blocks=1))

    def test_refuse_continuity_overwrite(self):
        import sys
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "results").mkdir()
            edge = root / "results/edges.csv"
            edge.write_text("previous")
            with (
                patch.object(sys, "argv", ["study", "continuity"]),
                patch.object(directions, "ROOT", root),
                patch.object(directions, "lock"),
                self.assertRaises(FileExistsError),
            ):
                directions.main()
            self.assertEqual(edge.read_text(), "previous")


if __name__ == "__main__":
    unittest.main()
