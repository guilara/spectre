# Distributed under the MIT License.
# See LICENSE.txt for details.
"""P7A.5a counterfactual flux attribution on complete archived samples."""

import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamDirections as e

ROOT = Path("out/critical7a5/run1/a")
b = e.b


def masks(base, vis, truth):
    for v in (base, vis, truth):
        eq(np.isin(v, [0, 1]).all(), True)
    return [
        (base == 0) & (vis == 1) & (truth == 1),
        (base == 0) & (vis == 1) & (truth == 0),
        (base == 1) & (vis == 0) & (truth == 1),
    ]


def shapley(loss):
    result = np.zeros_like(loss[:3])
    for order in itertools.permutations(range(3)):
        state = 0
        for bit in order:
            other = state | (1 << bit)
            result[bit] += (loss[state] - loss[other]) / 6
            state = other
    close(result.sum(0), loss[0] - loss[7], atol=1e-24)
    return result


def run(out):
    out.mkdir()
    for line in (ROOT / "lock").read_text().splitlines():
        digest, path = line.split()
        eq(b.sha(path), digest)
    manifest = b.read(e.ROOT / "bank/lock.json")
    prev = b.read(e.ROOT / "result.json")
    eq(prev["bank"], manifest["digest"])
    results = e.ROOT / "results"

    def load(name):
        data = dict(np.load(e.ROOT / "bank" / name))
        eq(e.a.digest(data), manifest["files"][name])
        return data

    table = []
    draws = []
    for stage in ["60_16", "90_8", "90_16", "90_32"]:
        g = e.a.load_geometry(stage)
        design = e.a.Design(
            g,
            b.read(b.ROOT / "sample.json") if stage.startswith("60") else None,
        )
        truth = load(stage + ".npz")
        data = load(stage + "_E66.npz")
        base, vis = np.moveaxis(data["lab"], -1, 0)
        ref = truth["ref"]
        switches = masks(base, vis, ref)
        target = e.light(ref == 1, truth["sky"])
        area = data["area"][:, None, None, None]

        def flux(val):
            return val.mean(2) * area

        file = stage + "_E66.npz"
        eq(b.sha(results / file), prev["files"][file])
        old = np.load(results / file)
        goal = flux(target)
        eq(goal, old["reference"])
        for k in (0, 1, 3):
            light = e.light(
                (vis if k else base) == 1, data["direction"][..., k, :]
            )
            eq(flux(light), old["flux"][:, :, k])
        new = switches[0]
        err = e.angle(data["direction"][..., 3, :][new], truth["sky"][new])
        weight = np.broadcast_to(design.w[:, :, None], new.shape)[new]
        angles = pd.read_csv(
            results / "angles.csv", float_precision="round_trip"
        )
        st = angles[
            (angles.stage == stage)
            & (angles.method == "D3")
            & (angles.arm == "E66")
            & (angles.subset == "new")
        ].iloc[0]
        eq(new.sum(), st["count"])
        close(
            np.sqrt(np.average(err**2, weights=weight)),
            st.RMS,
            atol=2e-15,
            rtol=0,
        )
        print(stage, new.sum(), st.RMS, flush=True)
        residual = []
        for code in range(8):
            val = light.copy()
            for j, mask in enumerate(switches):
                if code & (1 << j):
                    val[mask] = target[mask]
            eq(val[base == vis], light[base == vis])
            if code == 7:
                eq(val[base != vis], target[base != vis])
            residual.append(flux(val) - goal)
        res = np.stack(residual)
        loss = np.stack([e.pseudo(z, z) for z in res])
        raw = (res**2).sum(-1)
        eq(loss[::2, :, :, 0], loss[1::2, :, :, 0])
        origin = old["flux"][:, :, 0] - goal
        base_loss = e.pseudo(origin, origin)
        direct = (origin**2).sum(-1)
        denom = e.pseudo(goal, goal)
        saved = pd.read_csv(results / "gains.csv", float_precision="round_trip")
        for k, sky in enumerate(e.c.SKIES):
            oldrow = saved[
                (saved.stage == stage)
                & (saved.sky == sky)
                & (saved.arm == "E66")
                & (saved.pair == "R0-D3")
            ].iloc[0]
            eq(
                e.statistics(design, base_loss[..., k] - loss[0, ..., k])[
                    "mean"
                ],
                oldrow["mean"],
            )

        def record(name, y, z, normalize=False):
            for k, sky in enumerate(e.c.SKIES):
                val = y[..., k]
                stats = e.statistics(design, val)
                finite = e.statistics(design, z[..., k])
                ratio = np.nan
                if normalize and e.statistics(design, denom[..., k])["lo"] > 0:
                    q = e.statistics(design, val, denom[..., k])
                    if q["lo"] > 0:
                        ratio = np.sqrt(q["mean"])
                contributions = design.w[:, 0] * val.mean(1) / design.n
                j = np.argmax(abs(contributions))
                table.append(
                    dict(
                        stage=stage,
                        sky=sky,
                        effect=name,
                        **stats,
                        relativeL2=ratio,
                        finite=finite["mean"],
                        finiteSE=finite["se"],
                        largest=g["ids"][j],
                        signed=contributions[j],
                        absShare=(
                            abs(contributions[j]) / abs(contributions).sum()
                            if abs(contributions).sum()
                            else np.nan
                        ),
                    )
                )
                for draw in range(8):
                    draws.append(
                        dict(
                            stage=stage,
                            sky=sky,
                            effect=name,
                            draw=draw,
                            pseudo=design.measure(
                                val[:, draw : draw + 1], design.n
                            ).value,
                            finite=design.measure(
                                z[:, draw : draw + 1, k], design.n
                            ).value,
                        )
                    )

        record("R0", base_loss, direct, True)
        for code in range(8):
            record(f"loss{code}", loss[code], raw[code], True)
            record(f"gain{code}", loss[0] - loss[code], raw[0] - raw[code])
            record(f"R0to{code}", base_loss - loss[code], direct - raw[code])
        for i, (val, z) in enumerate(zip(shapley(loss), shapley(raw))):
            record(f"share{1<<i}", val, z)
        for i, j in [(1, 2), (1, 4), (2, 4)]:

            def interaction(y):
                return y[i] + y[j] - y[i + j] - y[0]

            record(f"interaction{i}{j}", interaction(loss), interaction(raw))
        close(
            loss[7]
            - loss[3]
            - loss[5]
            - loss[6]
            + loss[1]
            + loss[2]
            + loss[4]
            - loss[0],
            0,
            atol=1e-24,
        )
        unchanged = base == vis
        components = []
        for name, mask in [
            ("sharedSky", unchanged & (vis == 1) & (ref == 1)),
            ("sharedFalseSky", unchanged & (vis == 1) & (ref == 0)),
            ("sharedFalseCapture", unchanged & (vis == 0) & (ref == 1)),
        ]:
            part = flux((light - target) * mask[..., None, None])
            components.append(part)
            record(name, e.pseudo(res[7], part), (res[7] * part).sum(-1))
        close(sum(components), res[7], atol=5e-19)
        np.savez(
            out / (stage + ".npz"),
            parents=g["ids"],
            error=res,
            pseudo=loss,
            unchanged=components,
        )
        print(e.v._peak_memory(), flush=True)
    pd.DataFrame(table).to_csv(out / "effects.csv", index=False)
    pd.DataFrame(draws).to_csv(out / "draws.csv", index=False)
    b.seal(
        out / "result.json",
        dict(
            protocol=b.sha(ROOT / "lock"),
            inputs=manifest["digest"],
            files={f.name: b.sha(f) for f in out.iterdir()},
        ),
    )


if __name__ == "__main__":
    with e.c.d.offline():
        run(ROOT / sys.argv[1])
