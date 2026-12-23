# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Continuous C filter experiment, fixed P7A.2d protocol."""

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as equal
from scipy.spatial import cKDTree
from scipy.stats import t

from spectre.Visualization import BeamPhase as phase
from spectre.Visualization import BeamRepair as r
from spectre.Visualization import BeamReversal as d
from spectre.Visualization import BeamValidation as v

ROOT = Path("out/repair7a2d/run1")
PHASE = "3313548e264a3b86b542b61001b2de1996fb16723f02fc00d5fd423af367a4b7"
SEED = 20261219
J = 8
CAP = 580608
SKIES = list(r.SKIES)
METHODS = [None] + phase.METHODS
STAGES = (8, 16, 32)
LEVELS = [(16, 64), (32, 64), (64, 128), (128, 256), (256, 512)]
STREAMS = ["A", "D", "reference"]


def name(m):
    return "B" if m is None else m[0] + "/" + str(m[1])


def transform(u, vv):
    radius = np.sqrt(-np.log1p(u * np.expm1(-4.0)))
    phi = 2 * np.pi * vv
    return np.stack((radius * np.cos(phi), radius * np.sin(phi)), axis=-1)


def sample(purpose, n, j, parent):
    rng = np.random.Generator(
        np.random.PCG64DXSM([SEED, STREAMS.index(purpose), n, j, int(parent)])
    )
    x = rng.random((n, 2 * n, 2))
    return transform(
        (np.arange(n)[:, None] + x[..., 0]) / n,
        (np.arange(2 * n)[None, :] + x[..., 1]) / (2 * n),
    ).reshape(-1, 2)


def grid(n, h, shift):
    xy, w = r.quadrature_nodes(n, h, 2.0)
    a = shift * 2 * np.pi / h
    if shift:
        xy = xy @ np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
    return xy, w / w.sum()


def verify(inputs):
    plan, req, beams, study = inputs
    phase.phase_zero(*inputs)
    m = phase.manifest(*inputs)
    equal(m["digest"], PHASE)
    equal(m, json.loads((phase.ROOT / "manifest.json").read_text()))
    equal(
        json.loads(Path("out/repair7a2b/run1/results/checks.json").read_text())[
            "plan"
        ],
        d.DIGEST,
    )
    states, parents, area, complete = phase.reconstruct(inputs, m)
    equal(complete.all(), True)
    rows = []
    for n in phase.POOLS:
        singles = sorted(s for size, s in states if size == n)
        groups = {str(float(s)): [s] for s in singles}
        for method in phase.METHODS:
            for label, phases in (groups | phase.POOLS[n]).items():
                result, _, _, _ = phase.measure(
                    plan,
                    n,
                    label,
                    phases,
                    method,
                    states,
                    parents,
                    area,
                    complete,
                )
                for row in result:
                    row["pool"] = label not in groups
                rows.extend(result)
    pd.testing.assert_frame_equal(
        pd.read_csv(phase.ROOT / "final/scores.csv"),
        pd.DataFrame(rows),
        check_dtype=False,
        rtol=1.0e-11,
        atol=1.0e-14,
    )
    image = r.render_production(beams, v.white_sky, (16, 32))
    centers = v.center_rows(image.rows)[1]
    invalid = ~np.isfinite(image.footprints["AngularJacobian"][centers]).all(
        (1, 2)
    )
    bad = centers[invalid]
    equal(len(bad), 1842)
    equal((image.rows["RayStatus"][bad] == 2).all(), True)
    equal(image.rows["BeamValid"][bad].any(), False)
    print(
        "Verified all phase scores, pools and 1842 invalid captured centers",
        flush=True,
    )


def intensity(code, direction):
    sky = code == v.SKY
    result = np.zeros((len(code), len(SKIES), 3))
    if sky.any():
        for i, fn in enumerate(r.SKIES.values()):
            result[sky, i] = fn(direction[sky])
    return result


class Search:
    """Resolve all close competitions with the original displacement arithmetic."""

    def __init__(self, frame):
        self.frame = frame
        index = frame.index
        self.centers = np.c_[index.column, index.line].astype(float)
        positions = self.centers + index.rows["PixelOffset"]
        equal(len(np.unique(positions, axis=0)), len(positions))
        self.tree = cKDTree(positions)
        self.rows = index.rows
        self.checked = False

    def evaluate(self, parent, x, base=None):
        center = np.array([parent % 128, parent // 128])
        distances, candidates = self.tree.query(x + center, k=2)
        owner = candidates[:, 0].copy()
        # At coordinates below 130 this guard exceeds 1000 ulps.
        near = distances[:, 1] - distances[:, 0] < 1.0e-10
        if near.any():
            for i, ids in zip(
                np.flatnonzero(near),
                self.tree.query_ball_point(
                    x[near] + center, distances[near, 0] + 2.0e-10
                ),
            ):
                delta = (x[i] - self.rows["PixelOffset"][ids]) + (
                    center - self.centers[ids]
                )
                ray = self.rows["RayIndex"][ids]
                best = np.lexsort(
                    (
                        self.rows["SampleId"][ids],
                        ray,
                        ray != parent,
                        np.sum(delta**2, axis=1),
                    )
                )[0]
                owner[i] = ids[best]
        delta = (x - self.rows["PixelOffset"][owner]) + (
            center - self.centers[owner]
        )
        dist = np.sum(delta**2, axis=1)
        ray = self.rows["RayIndex"][owner]
        sid = self.rows["SampleId"][owner]
        if base is None:
            changed = np.ones(len(x), bool)
            direction = np.full((len(x), 3), np.nan)
            extent = np.full(len(x), np.nan)
            code = np.full(len(x), -1, int)
            values = np.zeros((len(x), len(SKIES), 3))
        else:
            changed = (ray != base["ray"]) | (sid != base["sid"])
            equal(np.any(dist > base["dist"]), False)
            direction, extent, code, values = [
                base[k].copy()
                for k in ("direction", "extent", "code", "values")
            ]
        classes, _, D, n = r.predict_nodes(
            self.frame.index, owner[changed], delta[changed]
        )
        extent[changed] = D
        direction[changed] = n
        code[changed] = r.beam_outcomes(classes)
        if np.any(~np.isin(code, [v.SKY, v.CAPTURED_OUTCOME])):
            raise ValueError(
                "Incomplete reconstruction, no continuous flux estimate"
            )
        values[changed] = intensity(code[changed], n)
        if not self.checked:
            sub = x[:64]
            direct, _ = r.union_nearest(
                self.frame, np.array([parent]), sub, np.full((1, len(sub)), 4.0)
            )
            for a, b in (
                (owner, direct.owner_row),
                (dist, direct.distance2),
                (direction, direct.direction),
                (code, direct.outcome),
            ):
                equal(a[: len(sub)], b[0])
            self.checked = True
        return dict(
            direction=direction,
            extent=extent,
            code=code,
            values=values,
            dist=dist,
            ray=ray,
            sid=sid,
        )


def setup(inputs):
    plan, req, beams, study = inputs
    parents = np.array(plan["Cohort"]["Parents"])
    image = r.render_production(beams, v.white_sky, (16, 32))
    mask = r.frame_index(image).mask_code
    equal(mask[parents], np.zeros(len(parents)))
    area = image.pixel_solid_angle.ravel()[parents]
    frames = [
        Search(
            r.union_frame(
                beams, study, [] if not m else phase.prefix(plan, *m), mask
            )
        )
        for m in METHODS
    ]
    return parents, area, frames


def evaluate(parent, x, weights, frames):
    if len(x) > 8192:
        return sum(
            evaluate(parent, x[h : h + 8192], weights[h : h + 8192], frames)
            for h in range(0, len(x), 8192)
        )
    base = None
    integrals = []
    for search in frames:
        y = search.evaluate(parent, x, base)
        if base is None:
            base = y
        integrals.append(np.einsum("q,qsc->sc", weights, y["values"]))
    return np.stack(integrals)


def definition(plan, req):
    parents = plan["Cohort"]["Parents"]
    chunks = []
    for n in STAGES:
        for j in range(J):
            for parent in parents:
                x = sample("reference", n, j, parent)
                chunks.append(
                    dict(
                        id=len(chunks),
                        n=n,
                        j=j,
                        parent=parent,
                        count=len(x),
                        start=0,
                        entry=0,
                        digest=v.launch_digest(
                            phase.launches([parent], x), req.ray_fingerprint
                        ),
                    )
                )
    equal(sum(c["count"] for c in chunks), CAP)
    return dict(
        version=1,
        plan=d.DIGEST,
        phase=PHASE,
        parents=parents,
        methods=[name(m) for m in METHODS],
        skies=SKIES,
        orders={arm: plan["Arms"][arm]["Launches"] for arm in d.ARMS},
        settings=plan["Inputs"]["BeamSettings"],
        cacheKey=req.cache_key,
        rayKey=req.ray_key,
        fingerprint=req.ray_fingerprint,
        request=req.request_digest,
        seed=SEED,
        streams=STREAMS,
        numpy=np.__version__,
        rng=(
            "PCG64DXSM([seed,streamIndex,n,j,parent]), (n,2*n,2) C-order"
            " Gaussian inverse CDF"
        ),
        banks=[2, J, 64, 128],
        chunks=chunks,
        cap=CAP,
        primary=(
            "Fine K66 raw paired H gain and texture"
            " (BA-MA).(BD+MD-2*(BD+R-BQ)), coefficient 1"
        ),
        decision=(
            "t7 95%, Bonferroni 98.75%, intermediate sign, deterministic"
            " 128/256 rings both origins sign veto; 25% halfwidth and stage"
            " shift; incomplete unresolved"
        ),
    )


def prepare(inputs):
    verify(inputs)
    parents, area, frames = setup(inputs)
    m = definition(*inputs[:2])
    det = []
    for n, h in LEVELS:
        for s in [0, 0.5]:
            start = time.monotonic()
            x, w = grid(n, h, s)
            det.append(
                np.stack(
                    [
                        a * evaluate(p, x, w, frames)
                        for p, a in zip(parents, area)
                    ]
                )
            )
            print(
                "ladder",
                n,
                h,
                s,
                time.monotonic() - start,
                v._peak_memory(),
                flush=True,
            )
    banks = []
    for stream in STREAMS[:2]:
        for j in range(J):
            banks.append(
                np.stack(
                    [
                        a
                        * evaluate(
                            p,
                            sample(stream, 64, j, p),
                            np.full(8192, 1 / 8192),
                            frames,
                        )
                        for p, a in zip(parents, area)
                    ]
                )
            )
            print("bank", stream, j, v._peak_memory(), flush=True)
    bank = np.stack(banks).reshape(2, J, *banks[0].shape)
    file = ROOT / "offline.npz"
    with file.open("xb") as handle:
        np.savez(
            handle, area=area, parents=parents, det=np.stack(det), banks=bank
        )
    m["offlineSHA"] = v._file_sha256(file)
    m["digest"] = r._sha256_json(m)
    with (ROOT / "protocol.json").open("x") as handle:
        json.dump(m, handle, indent=1)
    print("Protocol", m["digest"], flush=True)


def checked(inputs):
    m = definition(*inputs[:2])
    m["offlineSHA"] = v._file_sha256(ROOT / "offline.npz")
    m["digest"] = r._sha256_json(m)
    equal(m, json.loads((ROOT / "protocol.json").read_text()))
    return m


def ticket(m, c):
    return dict(
        parents=[c["parent"]],
        entries=[
            dict(offsets=sample("reference", c["n"], c["j"], c["parent"]))
        ],
        digest=m["digest"],
        fingerprint=m["fingerprint"],
        rayKey=m["rayKey"],
    )


def enforce(chunks, cap):
    if (
        len(set(x["id"] for x in chunks)) != len(chunks)
        or sum(x["count"] for x in chunks) > cap
    ):
        raise ValueError("Invalid allocation")


def execute(inputs, resume):
    m = checked(inputs)
    enforce(m["chunks"], CAP)
    if not resume and any(ROOT.glob("ordinary_*")):
        raise ValueError("Explicit resume required")
    cache = v.ReferenceLookup(m["fingerprint"])
    live = []

    def factory():
        if not live:
            live.append(phase.acquire(inputs[1]))
        return live[0]

    for c in m["chunks"]:
        f = phase.path(ROOT, c)
        if f.exists():
            equal(f.with_suffix(".reserved").read_text(), m["digest"])
            phase.validate(f, ticket(m, c), c)
        elif f.with_suffix(".reserved").exists():
            raise ValueError("Uncertain attempt, stop")
    total = 0
    for n in STAGES:
        start = time.monotonic()
        count = attempted = 0
        statuses = np.zeros(5, int)
        for c in m["chunks"]:
            if c["n"] != n:
                continue
            meta = ticket(m, c)
            t0 = time.monotonic()
            work = phase.run_chunk(ROOT, meta, c, cache, factory)
            data = phase.validate(phase.path(ROOT, c), meta, c)
            statuses += np.bincount(data["RayStatus"], minlength=5)
            attempted += work
            count += c["count"]
            print(
                "worker0",
                c["id"],
                "attempted",
                work,
                "seconds",
                time.monotonic() - t0,
                "cumulative",
                total + attempted,
                flush=True,
            )
        total += attempted
        elapsed = time.monotonic() - start
        equal(statuses.sum(), count)
        print(
            json.dumps(
                dict(
                    n=n,
                    requested=count,
                    reused=count - attempted,
                    attempted=attempted,
                    failed=int(statuses[4]),
                    statuses=statuses.tolist(),
                    remaining=0,
                    seconds=elapsed,
                    rate=attempted / elapsed,
                    peak=v._peak_memory(),
                )
            ),
            flush=True,
        )
    equal(total, sum(tracer.num_rays for tracer in live))
    print("attempts", total, "tangent 0")


def main(command):
    with d.offline():
        inputs = phase.load()
        if command == "prepare":
            return prepare(inputs)
        if command == "analyze":
            return analyze(inputs)
    if command not in ("trace", "resume"):
        raise ValueError(command)
    execute(inputs, command == "resume")


def gains(a, b, q, ref):
    # Axes are realization, parent, method, sky and channel.
    cv = b[:, :, :1] + (ref - q[:, :, :1])

    def dot(y):
        return ((a[:, :, :1] - a) * (b[:, :, :1] + b - 2 * y)).sum(-1)

    return dot(ref), dot(cv), cv


def cross(x):
    j = len(x)
    return (x.sum(0) ** 2 - (x * x).sum(0)).sum(-1) / (j * (j - 1))


def jackknife(x, stat):
    estimates = np.array([stat(np.delete(x, i, axis=0)) for i in range(len(x))])
    return estimates.std(axis=0) * np.sqrt(len(x) - 1)


def interval(x):
    mean = np.mean(x)
    sd = np.std(x, ddof=1)
    se = sd / np.sqrt(len(x))
    h, f = t.ppf([0.975, 0.99375], len(x) - 1) * se
    return dict(
        mean=mean,
        sd=sd,
        se=se,
        lo=mean - h,
        hi=mean + h,
        familyLo=mean - f,
        familyHi=mean + f,
    )


def decision(x, previous, det=(), complete=True):
    s = interval(x)
    y = s["mean"]
    h = s["hi"] - y
    change = abs(y - previous)
    veto = any(v * y <= 0 for v in det)
    status = "improvement" if y > 0 else "deterioration"
    if not complete or not np.isfinite(y):
        status = "unresolved"
    elif h >= abs(y):
        status = "inconclusive"
    elif previous * y <= 0 or veto:
        status = "integration sensitive"
    return dict(
        **s,
        halfWidth=h,
        change=change,
        detConflict=veto,
        status=status,
        resolved=complete and abs(y) > 0 and max(h, change) <= 0.25 * abs(y),
    )


def ratio(x, y):
    return x / y if y > 0 else np.nan


def groups(plan, parents, method, individual=False):
    selected = (
        np.isin(parents, plan["Arms"][method[0]]["Targets"]) if method else None
    )
    all_targets = np.ones(len(parents), bool)
    mirror = r.mirror_weights(parents, all_targets, (128, 96))
    if individual:
        for i, p in enumerate(parents):
            yield dict(
                group=str(p),
                weight="raw",
                selected=selected[i] if method else None,
            ), (parents == p).astype(float)
    for label, w in [("raw", all_targets.astype(float)), ("mirror", mirror)]:
        yield dict(group="all", weight=label), w
        if method:
            yield dict(group="selected", weight=label), w * selected
            yield dict(group="unselected", weight=label), w * (~selected)


def convergence(out, archive):
    parents, det, banks = (archive[k] for k in ("parents", "det", "banks"))
    rows = []
    for i, method in enumerate(METHODS):
        for k, sky in enumerate(SKIES):
            for quantity in ("flux", "B-minus-method"):

                def extract(x):
                    y = x[..., i, k, :]
                    return y if quantity == "flux" else x[..., 0, k, :] - y

                grid_flux = extract(det)
                random = extract(banks)
                for p in [None, *parents]:

                    def select(x):
                        return x if p is None else x[..., parents == p, :]

                    def magnitude(x):
                        return np.linalg.norm(select(x))

                    def entry(estimate, **kwargs):
                        rgb = select(estimate).sum(-2)
                        rows.append(
                            dict(
                                method=name(method),
                                sky=sky,
                                quantity=quantity,
                                parent=p if p is not None else "all",
                                norm=magnitude(estimate),
                                red=rgb[0],
                                green=rgb[1],
                                blue=rgb[2],
                                **kwargs,
                            )
                        )

                    for h, y in enumerate(grid_flux):
                        n, a = LEVELS[h // 2]
                        entry(
                            y,
                            rule="midpoint",
                            rings=n,
                            azimuths=a,
                            shift=(h % 2) / 2,
                            phaseChange=magnitude(y - grid_flux[h ^ 1]),
                            levelChange=(
                                magnitude(y - grid_flux[h - 2])
                                if h >= 2
                                else np.nan
                            ),
                            bankDifference=magnitude(y - random.mean((0, 1))),
                        )
                    for tag, z in zip(
                        ["A", "D", "both"],
                        [*random, random.reshape(-1, len(parents), 3)],
                    ):
                        se = z.std(axis=0, ddof=1) / np.sqrt(len(z))
                        entry(
                            z.mean(0),
                            rule=tag,
                            rings=64,
                            azimuths=128,
                            standardErrorNorm=magnitude(se),
                            finestDifference=magnitude(
                                z.mean(0) - grid_flux[-2]
                            ),
                        )
    pd.DataFrame(rows).to_csv(out / "convergence.csv", index=False)


def angle(y, ref, direction):
    trust = (y["code"] == v.SKY) & (ref == v.SKY)
    alpha = np.full(len(ref), np.nan)
    alpha[trust] = v.angle_between(y["direction"][trust], direction[trust])
    return alpha


def indicators(base, y, reference, old, new):
    b, a, ref = map(d.visible, [base["code"], y["code"], reference])
    masks = d.visibility(b, a, ref)
    known = masks["known"]
    h = (a != ref) & known
    h0 = (b != ref) & known
    gain = h0.astype(int) - h
    equal(gain, masks["corrected"].astype(int) - masks["newWrong"])
    _, strict = d.distance_change(np.sqrt(base["dist"]), np.sqrt(y["dist"]))
    angular = d.angular(old, new, strict)
    high = angular["closer"] & (base["extent"] > 2 * np.pi)
    return dict(
        **masks,
        **angular,
        H=h,
        H0=h0,
        gain=gain,
        falseSky=h & (a == 1),
        falseCapture=h & (a == 0),
        high=high,
        highBetter=high & (new < old),
        highWorse=high & (new > old),
        highOldSq=angular["oldSq"] * high,
        highNewSq=angular["newSq"] * high,
    )


def stage_nodes(m, n, parents, area, frames, inclusive=False):
    size = 2 * n * n
    shape = (J, len(parents), len(frames), len(SKIES))
    q = np.full((*shape, 3), np.nan)
    ref = np.full((*shape[:2], 1, len(SKIES), 3), np.nan)
    node = np.full(shape, np.nan)
    measures = {}
    angles = np.full((*shape[:3], size), np.nan)
    flagged = []
    for c in m["chunks"]:
        if c["n"] != n:
            continue
        p, j = c["parent"], c["j"]
        h = m["parents"].index(p)
        f = phase.path(ROOT, c)
        equal(f.with_suffix(".reserved").read_text(), m["digest"])
        data = phase.validate(f, ticket(m, c), c)
        x = data["Launches"][:, 1:]
        code = v.reference_outcomes(data, conservative=not inclusive)
        direction = data["SkyDirection"]
        complete = np.isin(code, [v.SKY, v.CAPTURED_OUTCOME]).all()
        if complete:
            light = intensity(code, direction)
            ref[j, h, 0] = area[h] * light.mean(0)
        else:
            for outcome, count in zip(*np.unique(code, return_counts=True)):
                flagged.append(
                    dict(
                        n=n,
                        j=j,
                        parent=p,
                        outcome=v.OUTCOMES[outcome],
                        count=count,
                    )
                )
        base = frames[0].evaluate(p, x)
        old = angle(base, code, direction)
        for i, search in enumerate(frames):
            y = base if i == 0 else search.evaluate(p, x, base)
            q[j, h, i] = area[h] * y["values"].mean(0)
            if complete:
                node[j, h, i] = area[h] * np.linalg.norm(
                    y["values"] - light, axis=-1
                ).mean(0)
            new = angle(y, code, direction)
            angles[j, h, i] = np.where(np.isfinite(old), new, np.nan)
            for key, mask in indicators(base, y, code, old, new).items():
                if key not in measures:
                    measures[key] = np.empty(shape[:3])
                measures[key][j, h, i] = mask.mean()
    equal(np.isfinite(q).all(), True)
    return q, ref, node, measures, angles, flagged


def geometry_rows(plan, n, parents, measures, angles):
    rows = []
    for i, method in enumerate(METHODS):
        for label, w in groups(plan, parents, method, True):
            use = w > 0
            for j in [*range(J), "pooled"]:
                sl = slice(None) if j == "pooled" else slice(j, j + 1)
                m = {
                    k: np.mean(value[sl, :, i] @ w)
                    for k, value in measures.items()
                }
                count = 2 * n * n * (J if j == "pooled" else 1)
                alpha = angles[sl, :, i][:, use]
                valid = np.isfinite(alpha)
                weight = np.broadcast_to(w[use, None], alpha.shape)
                for key in ("high", "highBetter", "highWorse"):
                    m[key + "Count"] = round(
                        measures[key][sl, :, i][:, use].sum() * 2 * n * n
                    )
                m.update(
                    highParents=int(
                        (measures["high"][sl, :, i][:, use] > 0)
                        .any(axis=0)
                        .sum()
                    ),
                    parentWeight=w.sum(),
                    gainLow=m["gain"] - m["unknown"],
                    gainHigh=m["gain"] + m["unknown"],
                    Hupper=m["H"] + m["unknown"],
                    perLaunch=ratio(m["gain"], method[1] if method else 0),
                    rms=np.sqrt(ratio(m["newSq"], m["joint"])),
                    baselineRms=np.sqrt(ratio(m["oldSq"], m["joint"])),
                    p95=v.weighted_quantile(alpha[valid], weight[valid], 0.95),
                    worseFraction=ratio(m["worse"], m["closer"]),
                    highBetterFraction=ratio(m["highBetter"], m["high"]),
                    nodesPerParent=count,
                )
                close(m["known"] + m["unknown"], w.sum(), atol=1.0e-13)
                close(m["H0"] - m["H"], m["gain"], atol=1.0e-13)
                close(m["H"], m["falseSky"] + m["falseCapture"], atol=1.0e-13)
                rows.append(dict(n=n, j=j, method=name(method), **label, **m))
    return rows


def losses(errors, w):
    # Unbiased squared losses. Negative entries stay negative.
    u = cross(errors)
    ub, um, ur = np.einsum("p,pmk->mk", w, u)

    def root(y):
        return np.sqrt(np.where(y >= 0, y, np.nan))

    def relative(x, y):
        return root(x / np.where(y > 0, y, np.nan))

    return np.stack(
        [
            ub,
            um,
            ur,
            ub - um,
            relative(um, ur),
            1 - relative(um, ub),
            w @ root(u[:, 1]),
            w @ np.linalg.norm(errors[:, :, 1].mean(0), axis=-1),
        ]
    )


LOSS_NAMES = [
    "UB",
    "Um",
    "Uref",
    "UGain",
    "relativeL2",
    "benefit",
    "L",
    "Lpooled",
]


def summarize_loss(errors, w):
    def stat(x):
        return losses(x, w)

    vals = stat(errors)
    uncertainty = jackknife(errors, stat)
    result = {}
    for key, y, se in zip(LOSS_NAMES, vals, uncertainty):
        result[key] = y
        result[key + "SE"] = se
    for denominator, target in [("UB", "benefit"), ("Uref", "relativeL2")]:
        unstable = (
            result[denominator]
            <= t.ppf(0.975, J - 1) * result[denominator + "SE"]
        ) | ~np.isfinite(result[target + "SE"])
        result[target + "Unstable"] = unstable
        for key in (target, target + "SE"):
            result[key] = np.where(unstable, np.nan, result[key])
    return result


def photo_rows(plan, parents, n, archive, q, ref, node):
    a, b = archive["banks"]
    direct, cv, control = gains(a, b, q, ref)
    det = {}
    for h, x in enumerate(archive["det"][-4:]):
        tag = str(LEVELS[-2 + h // 2][0]) + ("rot" if h % 2 else "mid")
        gd, gc, _ = gains(x[None], x[None], q, ref)
        det["direct" + tag] = gd
        det["cv" + tag] = gc
    finite = np.linalg.norm(q - ref, axis=-1)
    if np.any(finite > node + 1.0e-16):
        raise ValueError("Negative finite cancellation")
    rows = []
    estimates = []
    for i, method in enumerate(METHODS):
        k = method[1] if method else 0
        errors = np.concatenate(
            [q[:, :, :1] - ref, q[:, :, i : i + 1] - ref, ref], axis=2
        )
        for label, w in groups(plan, parents, method, True):
            use = w > 0
            meta = dict(n=n, method=name(method), **label)

            def combine(y):
                return np.einsum("p,jps->js", w[use], y[:, use, i])

            values = {
                tag: combine(x)
                for tag, x in dict(
                    Gdirect=direct, Gcv=cv, T=node, Lfinite=finite, **det
                ).items()
            }
            values["finiteCancellation"] = values["T"] - values["Lfinite"]
            u = summarize_loss(errors[:, use], w[use])

            def variance(y):
                return np.einsum(
                    "p,ps->s", w[use], y[:, use, 0].var(axis=0, ddof=1).sum(-1)
                )

            rv = variance(ref)
            cvv = variance(control)
            for s, sky in enumerate(SKIES):
                data = {key: x[:, s] for key, x in values.items()}
                for j in range(J):
                    rows.append(
                        dict(
                            **meta,
                            sky=sky,
                            j=j,
                            **{key: x[j] for key, x in data.items()},
                        )
                    )
                continuous = {key: x[s] for key, x in u.items()}
                stats = {key: x.mean() for key, x in data.items()}
                stats.update(continuous)
                estimates.append(
                    dict(
                        **meta,
                        sky=sky,
                        **stats,
                        **interval(data["Gcv"]),
                        GdirectSE=data["Gdirect"].std(ddof=1) / np.sqrt(J),
                        GcvPerLaunch=ratio(stats["Gcv"], k),
                        UGPerLaunch=ratio(stats["UGain"], k),
                        reductionPerLaunch=ratio(stats["benefit"], k),
                        continuousCancellation=stats["T"] - stats["L"],
                        pooledCancellation=stats["T"] - stats["Lpooled"],
                        fluxVarDirect=rv[s],
                        fluxVarCV=cvv[s],
                        fluxVarianceRatio=ratio(cvv[s], rv[s]),
                        gainVarianceRatio=ratio(
                            data["Gcv"].var(), data["Gdirect"].var()
                        ),
                    )
                )
    return rows, estimates, control


def primary(geom, photo):
    records = []
    for arm in d.ARMS:
        method = name((arm, 66))
        for endpoint, table, column in [
            ("texture", photo, "Gcv"),
            ("visibility", geom, "gain"),
        ]:
            z = table[
                (table.method == method)
                & (table.group == "all")
                & (table.weight == "raw")
                & (table.j != "pooled")
            ]
            if endpoint == "texture":
                z = z[z.sky == "texture"]
            intermediate = z.loc[z.n == 16, column].mean(skipna=False)
            fine = z[z.n == 32]
            x = fine[column].to_numpy()
            equal(len(x), J)
            det = fine.filter(regex="^cv[12]").mean(skipna=False).to_dict()
            complete = np.isfinite(x).all() and np.isfinite(intermediate)
            if endpoint == "visibility":
                complete = complete and not z.unknown.any()
            records.append(
                dict(
                    arm=arm,
                    endpoint=endpoint,
                    intermediate=intermediate,
                    **{f"r{j}": y for j, y in enumerate(x)},
                    **det,
                    **decision(x, intermediate, det.values(), complete),
                )
            )
    return pd.DataFrame(records)


def plots(out, geom, photo):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = []
    for title, table, col in [
        ("Texture", photo, "Gcv"),
        ("Visibility", geom, "gain"),
    ]:
        data = table[(table.group == "all") & (table.j != "pooled")]
        if title == "Texture":
            data = data[data.sky == "texture"]
        for (method, n, weight), group in data.groupby(
            ["method", "n", "weight"]
        ):
            rows.append(
                dict(
                    method=method,
                    n=n,
                    weight=weight,
                    endpoint=title,
                    **interval(group[col].to_numpy()),
                )
            )
    frame = pd.DataFrame(rows)
    frame.to_csv(out / "intervals.csv", index=False)
    for mode in ["resolution", "cost"]:
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), layout="constrained")
        for ax, title in zip(axes, ["Texture", "Visibility"]):
            part = frame[(frame.endpoint == title) & (frame.weight == "raw")]
            ax.axhline(0, color=".4", ls="--", lw=1)
            ax.grid(axis="y", alpha=0.18)
            scale = 1.0e12 if title == "Texture" else 1
            for i, (arm, color) in enumerate(
                zip(d.ARMS, ["#125a8a", "#b34418"])
            ):
                if mode == "cost":
                    x = [0, 26, 52, 66] + ([] if i else [104])
                    methods = ["B"] + [name((arm, k)) for k in x[1:]]
                    y = part[part.n == 32].set_index("method").loc[methods]
                    ax.set_xticks([0, 26, 52, 66, 104])
                    ax.set_xlabel("Additional tangent launches")
                else:
                    y = part[part.method == name((arm, 66))].sort_values("n")
                    x = np.arange(3) + 0.04 * (2 * i - 1)
                    ax.set_xticks([0, 1, 2], ["8 × 16", "16 × 32", "32 × 64"])
                    ax.set_xlabel("Strata per parent")
                ax.errorbar(
                    x,
                    y["mean"] * scale,
                    yerr=(y.hi - y["mean"]) * scale,
                    color=color,
                    marker="os"[i],
                    capsize=4,
                    label=arm,
                    lw=1.6,
                )
            ax.set_title(
                title
                + (
                    " gain at K = 66"
                    if mode == "resolution"
                    else " gain on fine grid"
                ),
                loc="left",
            )
            ax.set_ylabel(
                "Squared flux gain × 10¹²"
                if title == "Texture"
                else "Mismatch mass removed"
            )
            ax.spines[["right", "top"]].set_visible(False)
        axes[0].legend(frameon=False)
        fig.savefig(out / (mode + ".png"), dpi=180)
        plt.close(fig)


def analyze(inputs, stages=STAGES, folder="results", inclusive=False):
    m = checked(inputs)
    parents, area, frames = setup(inputs)
    archive = np.load(ROOT / "offline.npz")
    equal(archive["parents"], parents)
    equal(archive["area"], area)
    out = ROOT / folder
    out.mkdir()
    convergence(out, archive)
    geom = []
    photo = []
    summary = []
    flags = []
    for n in stages:
        q, ref, node, measures, angles, flagged = stage_nodes(
            m, n, parents, area, frames, inclusive
        )
        flags.extend(flagged)
        geom.extend(geometry_rows(inputs[0], n, parents, measures, angles))
        a, b, cv = photo_rows(inputs[0], parents, n, archive, q, ref, node)
        photo.extend(a)
        summary.extend(b)
        np.savez(
            out / f"paired{n}.npz",
            parents=parents,
            area=area,
            Q=q,
            R=ref,
            Rcv=cv,
            QminusR=q - ref,
            T=node,
            **measures,
        )
        print(n, len(geom), len(photo), v._peak_memory(), flush=True)
    geo = pd.DataFrame(geom)
    phot = pd.DataFrame(photo)
    geo.to_csv(out / "geometry.csv", index=False)
    phot.to_csv(out / "photometry.csv", index=False)
    pd.DataFrame(summary).to_csv(out / "estimates.csv", index=False)
    d.dump(out / "incomplete.json", flags)
    if stages == STAGES:
        decisions = primary(geo, phot)
        decisions.to_csv(out / "decisions.csv", index=False)
        print(decisions.to_string(index=False))
        plots(out, geo, phot)
    if flags and not inclusive:
        analyze(inputs, stages, folder + "-inclusive", True)
    print("Peak", v._peak_memory())


if __name__ == "__main__":
    main(sys.argv[1])
