# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Offline P7A.4a. Run geometry before analysis from the checkout root."""

import hashlib
import itertools
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq
from scipy.stats import t

from spectre.Visualization import BeamCalibration as cal
from spectre.Visualization import BeamLocalized as loc
from spectre.Visualization import BeamTransfer as b

c = b.c
v = b.v
r = b.r
ROOT = Path("out/diagnosis7a4a/run1")
STAGES = ("90_8", "90_16", "90_32", "60_16")
METHODS = ("B", "E26", "E52", "E66", "M66")
SCORES = ("distance", "gap", "normalized")
REGIONS = ("all", "selected", "neighbor", "other")
BUDGETS = (1, 5, 10)


def digest(data):
    h = hashlib.sha256()
    for key in sorted(data):
        x = np.ascontiguousarray(data[key])
        h.update(str((key, x.shape, x.dtype.str)).encode())
        h.update(x.tobytes())
    return h.hexdigest()


def regions(ids, selected):
    if not len(selected):
        return np.full(len(ids), 3)
    dist = c.cKDTree(b.h.positions(selected)).query(b.h.positions(ids))[0]
    return np.where(dist == 0, 1, np.where(dist <= 4, 2, 3))


def features(d0, d1):
    a, z = [np.where(np.isfinite(x) & (x >= 0), x, np.nan) for x in (d0, d1)]
    gap = abs(a - z)
    return np.array(
        [
            z,
            gap,
            np.divide(
                gap, a + z, out=np.full_like(gap, np.nan), where=a + z > 0
            ),
        ]
    )


def prefixes(score, capture, weight, order=None):
    """Exact integer survey weights, keeping only entire float64 ties."""
    if order is None:
        ids = np.flatnonzero(capture & np.isfinite(score))
        order = ids[np.argsort(score[ids], kind="stable")]
    i = order[weight[order] > 0]
    x = score[i]
    total = weight[capture].sum()
    end = (
        np.flatnonzero(np.r_[x[1:] != x[:-1], True])
        if len(i)
        else np.array([], int)
    )
    mass = np.r_[0, np.cumsum(weight[i])[end]]
    ans = []
    for pct in BUDGETS:
        k = np.searchsorted(mass, total * pct // 100, side="right") - 1
        ans.append(
            [
                x[end[k - 1]] if k else -1,
                mass[k],
                total,
                mass[k] - mass[max(k - 1, 0)],
                mass[min(k + 1, len(end))] - mass[k],
            ]
        )
    return np.array(ans)


def perturb(g):
    ids = g["ids"]
    w = g["weight"]
    yield "full", w
    for j in range(8):
        yield f"draw{j}", w * (np.arange(8) != j)
    if len(ids) == 126:
        for block in np.unique(ids // 2):
            drop = ids // 2 == block
            h = g["stratum"] == g["stratum"][drop][0]
            n = len(np.unique(ids[h] // 2))
            yield f"block{block}", np.where(
                drop[:, None], 0, w * (n - 1 + h[:, None])
            )
    else:
        mirror = np.minimum(ids // 128, 95 - ids // 128) * 128 + ids % 128
        for name, index in [("parent", ids), ("mirror", mirror)]:
            for k in np.unique(index):
                yield name + str(k), w * (index != k)[:, None]


def cutoffs(g):
    cap = (g["labels"][0] == 0).ravel()
    result = []
    for score in g["scores"].reshape(3, -1):
        ids = np.flatnonzero(cap & np.isfinite(score))
        order = ids[np.argsort(score[ids], kind="stable")]
        result.append(
            [
                prefixes(
                    score,
                    cap,
                    np.repeat(w.ravel(), g["labels"].shape[-1]),
                    order,
                )
                for _, w in perturb(g)
            ]
        )
    return np.array(result)


def manifest(angle):
    if angle == 90:
        inputs = c.phase.load()
        plan, req, beams, extra = inputs
        s = c.checked(inputs)
        eq(plan["Cohort"]["MaskedRequestParents"], [3381])
        ids = np.array(s["parents"])
        eq(len(ids), 27)
        pop = ids
        selected = np.array(plan["Arms"]["E-risk"]["Targets"])
        image = r.render_production(beams, v.white_sky, (16, 32))
        mask = r.frame_index(image).mask_code
        sets = [[]] + [
            c.phase.prefix(plan, k[0] + "-risk", int(k[1:]))
            for k in METHODS[1:]
        ]
        strata = np.arange(27)
        wt = np.ones(27, int)
    else:
        eq(angle, 60)
        p, m, s = loc.archive()
        ids = np.array(s["parents"])
        eq(len(ids), 126)
        pop = p["parent"]
        selected = pop[p["E"]]
        eq(len(selected), 195)
        mask = p["mask"]
        beams = b.load_base()
        extra = b.study(m, s)
        sets = [b.prefixes(m)[k] for k in METHODS]
        rows, draw = b.design(p, m)
        eq(draw, ids)
        eq(r._jsonable(rows), s["strata"])
        strata = np.array(
            [
                next(i for i, row in enumerate(rows) if k // 2 in row["chosen"])
                for k in ids
            ]
        )
        scale = math.lcm(*(x["nh"] for x in rows))
        wt = np.array([x["Nh"] * scale // x["nh"] for x in rows])[strata]
    eq(mask[pop], 0)
    eq(v._sha256(s["rayKey"]), s["fingerprint"])
    eq(v.ray_key(b.key(beams.metadata)), s["rayKey"])
    close(
        float(beams.metadata["CameraPositionZ"]),
        25 if angle == 60 else 0,
        atol=1.0e-12,
    )
    domain = regions(pop, selected)
    frames = [r.union_frame(beams, extra, k, mask) for k in sets]
    for frame in frames:
        eq(frame.central_flagged.any(), False)
    trusted = cal.trusted_classes(frames[0].index, beams.arrays)
    print(
        angle,
        "trusted",
        trusted.captured.sum(),
        trusted.escaped.sum(),
        "conflicts",
        trusted.contradictory.sum(),
        flush=True,
    )
    return (
        s,
        frames,
        trusted,
        dict(
            ids=ids,
            pop=pop,
            domain=domain,
            region=regions(ids, selected),
            stratum=strata,
            weight=np.repeat(wt[:, None], 8, axis=1),
            fingerprint=s["fingerprint"],
            mask=mask,
        ),
    )


def distances(index, p, x, members):
    row, d = cal.nearest_class(index, [p], x, members, num_candidates=3)
    ids = np.flatnonzero(members)
    if len(ids):
        for j in (0, len(x) // 2, -1):
            delta = cal._row_displacements(
                index,
                np.broadcast_to(x[j], (len(ids), 2)),
                p % 128,
                p // 128,
                ids,
            )
            ds = np.sum(delta**2, axis=1)
            rows = index.rows
            ray = rows["RayIndex"][ids]
            k = np.lexsort((rows["SampleId"][ids], ray, ray != p, ds))[0]
            eq(row[0, j], ids[k])
            eq(d[0, j], np.sqrt(ds[k]))
    return d[0]


def geometry(angle, n, inputs):
    s, frames, trusted, initial = inputs
    g = initial.copy()
    shape = (len(g["ids"]), 8, 2 * n * n)
    xy = np.empty((*shape, 2))
    keys = np.empty((5, *shape, 2), np.int32)
    labels = np.empty((5, *shape), np.int8)
    dist = np.empty((2, *shape))
    for i, p in enumerate(g["ids"]):
        for j in range(8):
            xy[i, j] = (
                c.sample("reference", n, j, p)
                if angle == 90
                else b.points(0, j, p)
            )
        x = xy[i].reshape(-1, 2)
        for k, frame in enumerate(frames):
            index = frame.index
            for start in range(0, len(x), 1024):
                z = x[start : start + 1024]
                near = loc.neighbors.nearest_owners(
                    index, [p], z, np.full((1, len(z)), 4.0)
                )
                eq(near["CoincidentVisibilityConflict"].any(), False)
                row = near["Row"][0]
                owner = np.column_stack(
                    [index.rows[name][row] for name in ("RayIndex", "SampleId")]
                )
                keys[k, i].reshape(-1, 2)[start : start + len(z)] = owner
                labels[k, i].reshape(-1)[start : start + len(z)] = c.d.visible(
                    v.beam_outcomes(index.classes[row])
                )
        for k, members in enumerate([trusted.captured, trusted.escaped]):
            dist[k, i] = distances(frames[0].index, p, x, members).reshape(
                shape[1:]
            )
    for ch in s["chunks"]:
        if ch.get("n", 16) == n:
            p = ch["parent"]
            launch = c.phase.launches([p], xy[list(g["ids"]).index(p), ch["j"]])
            eq(v.launch_digest(launch, s["fingerprint"]), ch["digest"])
    g.update(
        xy=xy, owners=keys, labels=labels, dist=dist, scores=features(*dist)
    )
    g["cuts"] = cutoffs(g)
    g["sets"] = np.array(
        [
            (labels[0] == 0) & (score <= threshold)
            for score, cs in zip(g["scores"], g["cuts"])
            for threshold in cs[0, :, 0]
        ]
    )
    print(
        angle,
        n,
        shape,
        "unknown",
        (labels < 0).sum(),
        "invalid",
        np.isnan(dist).sum(),
        "zero",
        (dist.sum(0) == 0).sum(),
        digest(g),
        v._peak_memory(),
        flush=True,
    )
    return g


def freeze(out):
    out.mkdir()
    protocol = b.seal(
        out / "protocol.json",
        dict(
            version=1,
            geometrySource=b.sha(Path(__file__)),
            stages=STAGES,
            methods=METHODS,
            scores=SCORES,
            budgets=BUDGETS,
            regions=REGIONS,
            primary="60_16 E66 residual Z0",
            archives={
                str(d): b.sha(d / "SHA256SUMS")
                for d in (b.ROOT, c.ROOT, loc.ROOT)
            },
        ),
    )
    seals = {}
    for angle in (90, 60):
        inputs = manifest(angle)
        for n in ((8, 16, 32) if angle == 90 else (16,)):
            g = geometry(angle, n, inputs)
            name = f"{angle}_{n}"
            np.savez(out / (name + ".npz"), **g)
            seals[name] = digest(g)
    b.seal(out / "lock.json", dict(protocol=protocol["digest"], seals=seals))


def load_geometry(stage):
    path = ROOT / "geometry"
    lock = b.read(path / "lock.json")
    protocol = b.read(path / "protocol.json")
    eq(protocol["digest"], lock["protocol"])
    for key, value in protocol["archives"].items():
        eq(b.sha(Path(key) / "SHA256SUMS"), value)
    if stage not in STAGES:
        raise ValueError("Complete studies only")
    g = dict(np.load(path / (stage + ".npz")))
    eq(digest(g), lock["seals"][stage])
    return g


def support(stage, g, s):
    if stage not in STAGES:
        raise ValueError("Sparse or unknown archive")
    eq(len(s["parents"]), 126 if stage.startswith("60") else 27)
    eq(g["fingerprint"].item(), s["fingerprint"])
    eq(g["ids"], s["parents"])
    n = int(stage.split("_")[1])
    eq(g["xy"].shape, (len(s["parents"]), 8, 2 * n * n, 2))


def references(stage, g):
    survey = stage.startswith("60")
    s = b.read((b.ROOT / "sample.json") if survey else c.ROOT / "protocol.json")
    support(stage, g, s)
    n = int(stage.split("_")[1])
    truth = np.full(g["labels"].shape[1:], -2, np.int8)
    ledger = []
    for ch in s["chunks"]:
        if ch.get("n", 16) != n:
            continue
        p, j = ch["parent"], ch["j"]
        i = s["parents"].index(p)
        root = b.ROOT if survey else c.ROOT
        file = c.phase.path(root, ch)
        eq(file.with_suffix(".reserved").read_text(), s["digest"])
        ticket = b.ticket(s, ch) if survey else c.ticket(s, ch)
        data = c.phase.validate(file, ticket, ch)
        eq(data["Launches"], c.phase.launches([p], g["xy"][i, j]))
        eq(truth[i, j], -2)
        truth[i, j] = c.d.visible(v.reference_outcomes(data, conservative=True))
        ledger.append(
            dict(
                stage=stage,
                chunk=ch["id"],
                parent=p,
                draw=j,
                sha=b.sha(file),
                digest=ch["digest"],
                count=ch["count"],
            )
        )
    eq((truth == -2).any(), False)
    eq((truth < 0).sum(), 0)
    eq((g["labels"] < 0).sum(), 0)
    mismatch = (g["labels"] != truth).mean(-1)
    if survey:
        old = pd.read_csv(
            b.ROOT / "results/nodes.csv", float_precision="round_trip"
        )
        totals = pd.read_csv(
            b.ROOT / "results/visibility.csv", float_precision="round_trip"
        )
        for k, method in enumerate(METHODS):
            rows = old[old.method == method]
            eq(rows.parent.to_numpy(), np.repeat(g["ids"], 8))
            eq(rows.j.to_numpy(), np.tile(np.arange(8), len(g["ids"])))
            eq(rows.H.to_numpy(), mismatch[k].ravel())
            eq(
                rows.changed.to_numpy(),
                np.any(g["owners"][k] != g["owners"][0], axis=-1)
                .mean(-1)
                .ravel(),
            )
            mu = b.estimate(s, mismatch[k], 12260)["mean"]
            if k:
                gain = b.estimate(s, mismatch[0] - mismatch[k], 12260)["mean"]
                close(
                    gain,
                    totals[
                        (totals.method == method) & (totals.domain == "all")
                    ]["mean"].item(),
                    rtol=0,
                    atol=1.0e-18,
                )
            print(method, mu * 1e6)
        gain = (g["labels"][0] != truth).astype(int) - (g["labels"][3] != truth)
        eq([(gain == 1).sum(), (gain == -1).sum()], [236, 35])
    else:
        saved = np.load(c.ROOT / f"results/paired{n}.npz")
        eq(saved["parents"], g["ids"])
        eq(mismatch, saved["H"][:, :, [0, 4, 5, 6, 3]].transpose(2, 1, 0))
        print(stage, mismatch.mean(2).sum(1))
    return truth, ledger


def localized():
    ref, ledger = loc.reference()
    eq(ref, np.load(loc.ROOT / "results/outcomes.npy"))
    eq(
        b.read(loc.ROOT / "manifest.json")["fingerprint"],
        b.read(b.ROOT / "sample.json")["fingerprint"],
    )
    rows = []
    offset = 0
    for n in loc.STAGES:
        stage = np.load(loc.ROOT / f"stage{n}.npz")
        labels = c.d.visible(stage["codes"])
        truth = c.d.visible(ref[offset : offset + len(labels)])
        offset += len(labels)
        x, y = labels[:, 0], labels[:, 7]
        eq((np.minimum(np.minimum(x, y), truth) < 0).any(), False)
        change = x != y
        counts = [
            int((change & (x == i) & (truth == j)).sum())
            for i in (1, 0)
            for j in (1 - i, i)
        ]
        net = counts[0] - counts[1] + counts[2] - counts[3]
        if n == 32:
            eq(counts, [11065, 1225, 315, 232])
            eq(net, 9923)
        rows.append(
            dict(
                n=n,
                logical=12260 * 8 * 2 * n * n,
                C1=counts[0],
                J1=counts[1],
                C0=counts[2],
                J0=counts[3],
                net=net,
            )
        )
    eq(offset, len(ref))
    return rows


def cells(x, y, z):
    known = np.minimum(np.minimum(x, y), z) >= 0
    return np.where(known, 4 * x + 2 * y + z, -1)


def bounds(x, y, z):
    return loc.BOUNDS[x, y, z]


class Estimate:
    """Point estimate and paired linearized parent by draw contributions."""

    def __init__(self, value, linear):
        self.value = value
        self.linear = linear

    def __add__(self, y):
        return Estimate(self.value + y.value, self.linear + y.linear)

    def __sub__(self, y):
        return Estimate(self.value - y.value, self.linear - y.linear)

    def __mul__(self, y):
        return Estimate(
            self.value * y.value, self.value * y.linear + y.value * self.linear
        )

    def __truediv__(self, y):
        if not y.value:
            return Estimate(np.nan, self.linear * np.nan)
        q = self.value / y.value
        return Estimate(q, (self.linear - q * y.linear) / y.value)


def decompose(d):
    c0, c1 = [d["C" + i] / d["A" + i] for i in "01"]
    half = Estimate(0.5, 0)
    return dict(
        prevalence=(d["A1"] - d["A0"]) * (c1 + c0) * half,
        correctionRate=(c1 - c0) * (d["A1"] + d["A0"]) * half,
        newErrorPenalty=d["J0"] - d["J1"],
        imbalance=d["G1"] - d["G0"],
    )


class Design:
    def __init__(self, g, sample=None):
        self.n = len(g["pop"])
        self.survey = sample is not None
        self.w = np.ones((len(g["ids"]), 1))
        self.df = 7
        self.parts = []
        if self.survey:
            blocks = b.blocks(g["ids"])
            for row in sample["strata"]:
                N, n = row["Nh"], row["nh"]
                if n < N:
                    self.df = min(self.df, n - 1)
                groups = [blocks[i] for i in row["chosen"]]
                for group in groups:
                    self.w[group] = N / n
                self.parts.append((N, groups))
            close(
                self.w[:, 0] / self.w[0, 0],
                g["weight"][:, 0] / g["weight"][0, 0],
            )
        self.crit = t.ppf(0.975, self.df)

    def measure(self, a, den):
        if not den:
            return Estimate(np.nan, a * np.nan)
        return Estimate((self.w * a).sum(0).mean() / den, a / den)

    def stats(self, x):
        y = x.linear
        if self.survey:
            groups = [
                (N, np.stack([y[i].sum(0) for i in ids]))
                for N, ids in self.parts
            ]
            se = np.sqrt(b.h.variance(groups, 1)[1])
        else:
            se = y.sum(0).std(ddof=1) / np.sqrt(8)
        m = x.value
        return dict(
            mean=m,
            se=se,
            normalLo=m - 1.959963985 * se,
            normalHi=m + 1.959963985 * se,
            lo=m - self.crit * se,
            hi=m + self.crit * se,
            df=self.df,
        )


def masks(g, truth):
    x = g["labels"][0]
    result = {}
    for k, name in enumerate(METHODS[1:], 1):
        y = g["labels"][k]
        code = cells(x, y, truth)
        result[name] = dict(
            unknown=code < 0, **{f"{i:03b}": code == i for i in range(8)}
        )
    return result


def indicators(code, changed):
    d = dict(code)
    for i in (0, 1):
        a, z = str(i), str(1 - i)
        d["p" + a] = sum(
            code[a + u + w].astype(int) for u in "01" for w in "01"
        )
        d["Z" + a] = code[a + a + z]
        d["C" + a] = code[a + z + z]
        d["A" + a] = d["Z" + a] | d["C" + a]
        d["J" + a] = code[a + z + a]
        d["G" + a] = d["C" + a].astype(int) - d["J" + a]
    d.update(
        original=d["A0"] | d["A1"],
        finalCapture=d["Z0"] | d["J1"],
        finalSky=d["Z1"] | d["J0"],
        gain=d["G0"] + d["G1"],
        same=d["Z0"] & ~changed,
        moved=d["Z0"] & changed,
        ownerChange=changed,
    )
    return d


def metrics(d):
    result = d.copy()
    for i in "01":
        a, p, j, h = [d[k + i] for k in ("A", "p", "J", "C")]
        result.update(
            {
                "error" + i: a / p,
                "rate" + i: h / a,
                "regression" + i: j / (p - a),
                "help" + i: h / (h + j),
            }
        )
    result.update(decompose(d))
    result["share"] = d["Z0"] / d["finalCapture"]
    result["final"] = d["finalCapture"] + d["finalSky"]
    if np.isfinite(result["prevalence"].value):
        close(
            sum(
                result[k].value
                for k in ("prevalence", "correctionRate", "newErrorPenalty")
            ),
            result["imbalance"].value,
            atol=1e-15,
        )
    return result


def sensitivity(g, d, stage, tables):
    z = d["Z0"]
    ids = g["ids"]
    cap = g["labels"][0] == 0
    cond = np.flatnonzero(z)
    cases = list(perturb(g))
    q = z.shape[-1]
    for h, (case, w) in enumerate(cases):
        w = w.ravel()
        # Recalibrated expansion weights for each retained parent-draw.
        if stage.startswith("60"):
            scale = g["weight"][0, 0] / design_weight(g)[0, 0]
            if case.startswith("block"):
                i = np.flatnonzero(ids // 2 == int(case[5:]))[0]
                scale *= (
                    len(np.unique(ids[g["stratum"] == g["stratum"][i]] // 2))
                    - 1
                )
            den = scale * 12260 * (7 if case.startswith("draw") else 8) * q
        else:
            den = w.sum() * q

        def total(arr):
            return arr.sum(-1).ravel() @ w / den

        base = dict(
            stage=stage,
            omit=case,
            **{
                k: total(d[k])
                for k in ["A0", "A1", "Z0", "J1", "gain", "inc14", "inc26"]
            },
        )
        tables["delete"].append(base)
        weight = w[cond // q]
        for i, score in enumerate(g["scores"]):
            values = score.ravel()[cond]
            for j, pct in enumerate(BUDGETS):
                cut, mass, full, *_ = g["cuts"][i, h, j]
                detected = weight[values <= cut].sum()
                recall = detected / weight.sum() if weight.sum() else np.nan
                f = mass / full if full else np.nan
                tables["sensitivity"].append(
                    dict(
                        stage=stage,
                        omit=case,
                        score=SCORES[i],
                        pct=pct,
                        cutoff=cut,
                        f=f,
                        recall=recall,
                        excess=recall - f,
                        detected=detected / den,
                    )
                )


def design_weight(g):
    strata = b.read(b.ROOT / "sample.json")["strata"]
    return np.array([x["Nh"] / x["nh"] for x in strata])[g["stratum"], None]


def study(stage, g, truth, tables):
    survey = stage.startswith("60")
    sample = b.read(b.ROOT / "sample.json") if survey else None
    design = Design(g, sample)
    pop = design.n
    ids = g["ids"]
    units = ids // 2 if survey else ids
    data = {}
    for k, (method, code) in enumerate(masks(g, truth).items(), 1):
        d = indicators(code, np.any(g["owners"][k] != g["owners"][0], axis=-1))
        y = g["labels"][k]
        eq(d["original"], g["labels"][0] != truth)
        eq(d["finalCapture"], (y == 0) & (truth == 1))
        eq(d["finalSky"], (y == 1) & (truth == 0))
        eq(d["gain"], d["original"].astype(int) - (y != truth))
        data[method] = d
    e = data["E66"]
    e["inc14"] = e["gain"] - data["E52"]["gain"]
    e["inc26"] = data["E52"]["gain"] - data["E26"]["gain"]
    sensitivity(g, e, stage, tables)
    for i, p in enumerate(ids):
        tables["parents"].append(
            dict(
                stage=stage,
                parent=p,
                region=REGIONS[g["region"][i]],
                block=units[i],
                stratum=g["stratum"][i],
                expansion=design.w[i, 0],
                **{k: x[i].mean() for k, x in e.items()},
            )
        )
    for u in np.unique(units):
        members = units == u
        h = g["stratum"][members][0]
        row = sample["strata"][h] if survey else None
        tables["blocks"].append(
            dict(
                stage=stage,
                unit=u,
                stratum=h,
                Nh=row["Nh"] if survey else 1,
                nh=row["nh"] if survey else 1,
                **{
                    k: (x[members].mean(-1) * design.w[members]).sum() / 8 / pop
                    for k, x in e.items()
                },
            )
        )
    for ri, region in enumerate(REGIONS):
        domain = (g["region"] == ri) if ri else np.ones(len(ids), bool)
        den = int((g["domain"] == ri).sum()) if ri else pop
        info = dict(stage=stage, region=region, N=den, sample=domain.sum())

        def measure(x):
            return design.measure(x.mean(-1) * domain[:, None], den)

        def record(table, header, values):
            for metric, obj in values.items():
                tables[table].append(
                    dict(**header, metric=metric, **design.stats(obj))
                )

        for method, d in data.items():
            header = dict(**info, method=method)
            measured = {k: measure(x) for k, x in d.items()}
            record("statistics", header, metrics(measured))
            for key, x in d.items():
                y = x.sum(-1) * domain[:, None]
                contributing = y.any(1)
                obj = measured[key]
                draws = (design.w * y).sum(0) / x.shape[-1]
                tables["additive"].append(
                    dict(
                        **header,
                        metric=key,
                        count=y.sum(),
                        parents=contributing.sum(),
                        units=len(np.unique(units[contributing])),
                        mass=draws.mean() / pop,
                        total=draws.mean(),
                        **design.stats(obj),
                        **{
                            f"draw{j}": val / den if den else np.nan
                            for j, val in enumerate(draws)
                        },
                    )
                )
        z = measure(e["Z0"])
        cap = measure(e["p0"])
        pairs = {}
        for i, name in enumerate(SCORES):
            invalid = ~np.isfinite(g["scores"][i]) & (g["labels"][0] == 0)
            for j, pct in enumerate(BUDGETS):
                selected = g["sets"][3 * i + j]
                hit = measure(e["Z0"] & selected)
                selected_mass = measure(selected)
                f = selected_mass / cap
                recall = hit / z
                pairs[name, pct] = (recall, f)
                cutoff, count, total, last, nxt = g["cuts"][i, 0, j]
                if ri == 0:
                    close(count / total, f.value, atol=1.0e-14)
                header = dict(
                    **info,
                    score=name,
                    pct=pct,
                    cutoff=cutoff,
                    tieFraction=last / total,
                    nextFraction=nxt / total,
                    populationDetected=design.measure(
                        (e["Z0"] & selected).mean(-1) * domain[:, None], pop
                    ).value,
                )
                vals = dict(
                    f=f,
                    recall=recall,
                    precision=hit / selected_mass,
                    detected=hit,
                    excess=recall - f,
                    lift=recall / f,
                    unranked=measure(invalid),
                    unrankedZ=measure(invalid & e["Z0"]),
                    minusIncrement=hit - measure(e["inc14"]),
                )
                record("ranking", header, vals)
                xx = (e["Z0"] & selected).mean(-1) * domain[:, None]
                yy = selected.mean(-1) * domain[:, None]
                if not ri:
                    for u in np.unique(units):
                        use = units == u
                        tables["influence"].append(
                            dict(
                                stage=stage,
                                score=name,
                                pct=pct,
                                unit=u,
                                detected=(design.w[use] * xx[use]).sum()
                                / 8
                                / pop,
                                selected=(design.w[use] * yy[use]).sum()
                                / 8
                                / pop,
                            )
                        )
                for a, x in (("detected", xx), ("selected", yy)):
                    tables["rankDraws"].append(
                        dict(
                            **header,
                            metric=a,
                            **{
                                f"draw{j}": val / den if den else np.nan
                                for j, val in enumerate((design.w * x).sum(0))
                            },
                        )
                    )
        for pct in BUDGETS:
            for a, k in itertools.combinations(SCORES, 2):
                x, f = pairs[a, pct]
                y, h = pairs[k, pct]
                record(
                    "pairs",
                    dict(
                        **info,
                        pct=pct,
                        left=a,
                        right=k,
                        mismatch=f.value != h.value,
                    ),
                    dict(recall=x - y, f=f - h, excess=(x - f) - (y - h)),
                )


def analyze(out):
    out.mkdir()
    tables = {
        k: []
        for k in (
            "ledger",
            "additive",
            "statistics",
            "parents",
            "blocks",
            "ranking",
            "pairs",
            "delete",
            "sensitivity",
            "rankDraws",
            "influence",
        )
    }
    for stage in STAGES:
        g = load_geometry(stage)
        truth, log = references(stage, g)
        tables["ledger"].extend(log)
        np.save(out / (stage + ".npy"), truth)
        study(stage, g, truth, tables)
        print(stage, "done", v._peak_memory(), flush=True)
    tables["localized"] = localized()
    for key, rows in tables.items():
        pd.DataFrame(rows).to_csv(out / (key + ".csv"), index=False)
    b.seal(
        out / "results.json",
        dict(
            version=1,
            geometry=b.read(ROOT / "geometry/lock.json")["digest"],
            files={f.name: b.sha(f) for f in sorted(out.iterdir())},
        ),
    )


def audit(out):
    """Recount flattened nodes with the original estimators."""
    result = b.read(out / "results.json")
    eq(result["geometry"], b.read(ROOT / "geometry/lock.json")["digest"])
    for key, value in result["files"].items():
        eq(b.sha(out / key), value)

    def read(name):
        return pd.read_csv(out / (name + ".csv"), float_precision="round_trip")

    additive = read("additive")
    ranks = read("ranking")
    ledger = read("ledger")
    sample = b.read(b.ROOT / "sample.json")
    old = pd.read_csv(b.ROOT / "results/ledger.csv")
    new = ledger[ledger.stage == "60_16"]
    for left, right in zip(
        ["chunk", "parent", "draw", "sha", "count"],
        ["id", "parent", "j", "sha", "count"],
    ):
        eq(new[left].to_numpy(), old[right].to_numpy())
    strata = pd.read_csv(b.ROOT / "results/strata.csv")
    strata = strata[(strata.method == "E66") & (strata.domain == "all")]
    eq(ledger.groupby("stage")["count"].sum().sum(), 1096704)
    keys = []
    for stage in STAGES:
        g = load_geometry(stage)
        survey = stage.startswith("60")
        keys.append(g["fingerprint"].item())
        x = g["labels"][0]
        ref = np.load(out / (stage + ".npy"))
        shape = x.shape
        den = len(g["pop"])
        weights = np.ones(len(x))
        if survey:
            for row, (_, oldrow) in zip(
                sample["strata"], strata.iterrows(), strict=True
            ):
                eq([row["Nh"], row["nh"]], [oldrow.N, oldrow.n])
                idx = np.isin(g["ids"] // 2, row["chosen"])
                weights[idx] = 1 / row["pi"]
                gain = (x[idx] != ref[idx]).astype(int) - (
                    g["labels"][3, idx] != ref[idx]
                )
                close(
                    gain.mean((1, 2)).sum() / row["pi"] / den,
                    oldrow.contribution,
                    atol=1e-16,
                )
        w = (
            np.broadcast_to(weights[:, None, None], shape).ravel()
            / den
            / 8
            / shape[-1]
        )
        for k, name in enumerate(METHODS[1:], 1):
            y = g["labels"][k]
            a = additive[(additive.stage == stage) & (additive.method == name)]
            for val in range(8):
                flag = (x == val // 4) & (y == val // 2 % 2) & (ref == val % 2)
                rows = a[a.metric == format(val, "03b")]
                for _, row in rows.iterrows():
                    ri = REGIONS.index(row.region)
                    keep = (
                        flag
                        if not ri
                        else flag & (g["region"][:, None, None] == ri)
                    )
                    eq(keep.sum(), row["count"])
                    close(w[keep.ravel()].sum(), row.mass, atol=1e-15)
                close(rows.mass.iloc[0], rows.mass.iloc[1:].sum(), atol=1e-15)
            if k == 3:
                for key, flag in [
                    ("Z0", (x == 0) & (y == 0) & (ref == 1)),
                    ("J1", (x == 1) & (y == 0) & (ref == 1)),
                ]:
                    row = a[(a.metric == key) & (a.region == "all")].iloc[0]
                    values = flag.mean(-1)
                    if survey:
                        stats = b.estimate(sample, values, den)
                        close(stats["mean"], row["mean"])
                        close(stats["se"], row.se)
                    else:
                        close(values.mean(0).std(ddof=1) / np.sqrt(8), row.se)
        cap = x.ravel() == 0
        miss = cap & (g["labels"][3].ravel() == 0) & (ref.ravel() == 1)
        for i, name in enumerate(SCORES):
            for j, pct in enumerate(BUDGETS):
                table = ranks[
                    (ranks.stage == stage)
                    & (ranks.region == "all")
                    & (ranks.score == name)
                    & (ranks.pct == pct)
                ]
                score = g["scores"][i].ravel()
                cut = table.cutoff.iloc[0]
                sel = cap & (score <= cut)
                eq(sel, g["sets"][3 * i + j].ravel())
                f = w[sel].sum() / w[cap].sum()
                assert f <= pct / 100 + 1.0e-14
                rest = cap & (score > cut)
                if rest.any():
                    nxt = np.min(score[rest])
                    assert (
                        w[cap & (score <= nxt)].sum() / w[cap].sum() > pct / 100
                    )
                recall = w[sel & miss].sum() / w[miss].sum()
                for key, value in [
                    ("recall", recall),
                    ("f", f),
                    ("excess", recall - f),
                    ("detected", w[sel & miss].sum()),
                ]:
                    close(
                        value,
                        table[table.metric == key]["mean"].item(),
                        atol=1e-15,
                    )
        print(
            stage,
            ref.size,
            "independent cell counts, variance and cutoffs passed",
        )
    eq(len(set(keys)), 2)


def figures(out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.patches import Patch

    path = ROOT / "figures"
    path.mkdir()
    colors = ["#007363", "#bc521d", "#544696"]
    ranks = pd.read_csv(out / "ranking.csv")
    fig, axes = plt.subplots(2, 2, figsize=(9, 7), layout="constrained")
    for ax, stage in zip(axes.flat, STAGES):
        sub = ranks[(ranks.stage == stage) & (ranks.region == "all")]
        for color, name in zip(colors, SCORES):
            data = sub[sub.score == name]
            ax.plot(
                100 * data[data.metric == "f"]["mean"],
                100 * data[data.metric == "recall"]["mean"],
                "o-",
                label=name,
                color=color,
            )
        ax.plot([0, 10], [0, 10], "--", color="gray", label="random")
        a, n = map(int, stage.split("_"))
        ax.set(
            title=f"{a}°   {n} × {2*n}",
            ylabel="Missed sky recalled (%)",
            xlabel="Captured mass selected (%)",
            ylim=(-2, 104),
        )
        ax.grid(alpha=0.16)
    axes[0, 0].legend(frameon=False, fontsize=8)
    fig.savefig(path / "recall.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(2, 1, figsize=(10, 8), layout="constrained")
    parents = pd.read_csv(out / "parents.csv")
    for ax, stage in zip(axes, ["60_16", "90_32"]):
        g = load_geometry(stage)
        data = parents[parents.stage == stage]
        xx = np.full(12288, np.nan)
        xx[data.parent] = data.Z0
        bg = np.full((12288, 3), 0.9)
        bg[g["mask"] != 0] = 0
        bg[data.parent] = [0.2, 0.3, 0.42]
        ax.imshow(bg.reshape(96, 128, 3), interpolation="nearest")
        y = ax.imshow(
            np.ma.masked_invalid(np.where(xx > 0, xx, np.nan)).reshape(96, 128),
            norm=LogNorm(1 / 16384, 0.2),
            cmap="inferno",
            interpolation="nearest",
        )
        fig.colorbar(y, ax=ax, label="Parent Z₀", shrink=0.77)
        ax.set(
            title=stage[:2] + "°   Persistent missed sky",
            xlabel="Pixel x",
            ylabel="Pixel y",
        )
        ax.legend(
            handles=[
                Patch(color=color, label=label)
                for color, label in [
                    (".9", "Outside sample"),
                    ("black", "Masked"),
                    ("#334d6b", "Observed zero"),
                ]
            ],
            loc="upper left",
            bbox_to_anchor=(1, 1),
            frameon=False,
        )
    fig.savefig(path / "maps.png", dpi=190)
    plt.close(fig)
    blocks = pd.read_csv(out / "blocks.csv")
    data = blocks[(blocks.stage == "60_16") & (blocks.Z0 > 0)].sort_values("Z0")
    fig, ax = plt.subplots(figsize=(9, 4), layout="constrained")
    ax.bar(np.arange(len(data)), data.Z0 * 1.0e6, color=colors[0])
    ax.set_xticks(np.arange(len(data)), data.unit, rotation=60)
    ax.set(
        xlabel="Survey block ID",
        ylabel="Contribution per million",
        title="60°   The 26 blocks carrying observed persistent missed sky",
    )
    fig.savefig(path / "blocks.png", dpi=170)
    plt.close(fig)


def main(command):
    start = time.monotonic()
    with c.d.offline():
        out = ROOT / "results"
        if command == "geometry":
            freeze(ROOT / "geometry")
        elif command == "analyze":
            analyze(out)
        elif command == "audit":
            audit(out)
        elif command == "figures":
            figures(out)
        elif command == "replay":
            for angle in (90, 60):
                inputs = manifest(angle)
                for n in ((8, 16, 32) if angle == 90 else (16,)):
                    g = geometry(angle, n, inputs)
                    eq(digest(g), digest(load_geometry(f"{angle}_{n}")))
            analyze(ROOT / "replay")
            eq(
                b.read(out / "results.json"),
                b.read(ROOT / "replay/results.json"),
            )
        else:
            raise ValueError(command)
    print(command, time.monotonic() - start, v._peak_memory(), "integrations 0")


if __name__ == "__main__":
    main(sys.argv[1])
