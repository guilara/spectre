# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

from spectre.Visualization import BeamOracle as oracle


class TestBeamOracle(unittest.TestCase):
    def test_flux_archive(self):
        from contextlib import ExitStack
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        import pandas as pd

        e, b = oracle.e, oracle.b
        with ExitStack() as stack:
            root = Path(stack.enter_context(TemporaryDirectory()))
            for module in (oracle, e, b):
                stack.enter_context(patch.object(module, "ROOT", root))
            (root / "lock").write_text("")
            bank = root / "bank"
            results = root / "results"
            bank.mkdir()
            results.mkdir()
            ids = np.array([0, 2])
            g = dict(ids=ids, pop=ids, weight=np.ones((2, 8)))
            stack.enter_context(
                patch.object(e.a, "load_geometry", return_value=g)
            )
            b.seal(
                root / "sample.json",
                dict(strata=[dict(Nh=2, nh=2, chosen=[0, 1])]),
            )
            ref = np.ones((2, 8, 1), int)
            sky = np.broadcast_to([1.0, 0.0, 0.0], (*ref.shape, 3))
            truth = dict(ref=ref, sky=sky)
            data = dict(
                lab=np.stack([0 * ref, ref], -1),
                direction=np.repeat(sky[..., None, :], 4, axis=-2),
                area=np.full(2, 0.5),
            )
            target = 0.5 * e.light(ref == 1, sky).mean(2)
            flux = np.repeat(target[:, :, None], 4, axis=2)
            flux[:, :, 0] = 0
            files, prior, angles, gains = {}, {}, [], []
            for stage in ("60_16", "90_8", "90_16", "90_32"):
                name = stage + "_E66.npz"
                for file, rows in ((name, data), (stage + ".npz", truth)):
                    np.savez(bank / file, **rows)
                    files[file] = e.a.digest(rows)
                np.savez(results / name, reference=target, flux=flux)
                prior[name] = b.sha(results / name)
                angles.append(
                    dict(
                        stage=stage,
                        method="D3",
                        arm="E66",
                        subset="new",
                        count=16,
                        RMS=0.0,
                    )
                )
                for k, sky_name in enumerate(e.c.SKIES):
                    gains.append(
                        dict(
                            stage=stage,
                            sky=sky_name,
                            arm="E66",
                            pair="R0-D3",
                            mean=e.pseudo(target, target)[..., k].mean(),
                        )
                    )
            pd.DataFrame(angles).to_csv(results / "angles.csv", index=False)
            pd.DataFrame(gains).to_csv(results / "gains.csv", index=False)
            lock = b.seal(bank / "lock.json", dict(files=files))
            b.seal(root / "result.json", dict(bank=lock["digest"], files=prior))
            out = root / "study"
            oracle.run(out)
            effects = pd.read_csv(out / "effects.csv")
            white = effects[effects.sky == "white"]
            npt.assert_allclose(white[white.effect == "R0"]["mean"], [0.75] * 4)
            npt.assert_equal(
                white[white.effect == "interaction12"]["mean"].values, [0] * 4
            )
            with np.load(out / "90_32.npz") as saved:
                npt.assert_equal(saved["error"], 0)
                npt.assert_equal(saved["parents"], ids)

    def test_changes(self):
        states = np.arange(8)
        changes = oracle.masks(states >> 2, (states >> 1) & 1, states & 1)
        npt.assert_equal(np.flatnonzero(changes[0]), [3])
        npt.assert_equal(np.flatnonzero(changes[1]), [2])
        npt.assert_equal(np.flatnonzero(changes[2]), [5])

    def test_interaction(self):
        # A joint improvement of six goes equally to the two necessary
        # factors. The third factor contributes a separate loss of three.
        loss = np.array([0.0, 0.0, 0.0, -6.0, 3.0, 3.0, 3.0, -3.0])
        npt.assert_allclose(oracle.shapley(loss), [3.0, 3.0, -3.0])


if __name__ == "__main__":
    unittest.main()
