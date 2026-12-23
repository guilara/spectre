# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Opt-in P7A.5d.2b Kerr pair and seam experiment."""

import json
import math
import os
import sys
import time
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamDepth as d

h, z, b, e = d.h, d.z, d.b, d.e
norm = np.linalg.norm
R = Path("out/critical7a5d2b/run1")
U = d.ROOT
csv = h.csv
seal = d.seal
table = d.table


def old(case):
    return h.load(d.frozen(case) / "donors.npz")


def controls():
    eq((R / "verify.exit").read_text().strip(), "0")
    out = R / "control"
    out.mkdir(exist_ok=True)
    for g in "BC":
        for args in d.schedules(g):
            case, i, reg, pol, n, ks = args
            if reg not in (0, 2) or reg == 2 and n < 512:
                continue
            a, m, f = d.feed(case, i)
            eq(d.topology(a["key"]), a["tri"])
            with patch.object(d, "ROOT", out):
                d.store_case(case, a, i, ks, reg, g == "C")
            for fn in ["events.csv", "switches.csv", "pieces.csv", "model"]:
                eq(b.sha(out / case / fn), b.sha(U / case / fn))
            for key, x in d.score_case(*args).items():
                p = U / "score" / case / (key + ".csv")
                eq(p.read_bytes() == x.to_csv(index=False).encode(), True)
    checks = csv(U / "cost/solver.csv")
    eq(checks[checks.reg == 2].flip.sum(), 2)
    eq((csv(U / "audit/solver_events.csv").classification == "extra").sum(), 31)
    for reg in (0, 2):
        q = csv(U / f"score/B{reg}D_1536/roots.csv")
        x = q[q.core & (q.method == "H")]
        print(
            x[
                [
                    "radius",
                    "uncertainty",
                    "native",
                    "strict",
                    "width",
                    "chord",
                    "nearest",
                ]
            ]
        )
        table(
            R / f"anchor{reg}.csv",
            x[["radius", "uncertainty", "sign", "spacing"]],
        )
    print("controls complete", z.v._peak_memory())


def constants():
    q = csv(R / "anchor2.csv")
    a, b = q.radius.iloc[:2]
    return a, b, b - a, csv(R / "anchor0.csv").radius.iloc[0]


def directions(reg):
    k = d.REG[reg][1]
    return np.stack([z.axis(k), z.axis((k + 2) % 8)])


def screen(reg, rt):
    return z.CENTER + np.array(rt) @ directions(reg)


def lattice(j, rot, phase):
    # Exact integer separating axes. Unit delta/16000.
    E = np.array([[4, 3], [-3, 4]] if rot else [[5, 0], [0, 5]])
    m = np.arange(-32, 33)
    base = np.stack(np.meshgrid(m, m), -1).reshape(-1, 2)
    scale = 32 >> j

    def points(index):
        return (100 * index + np.array([37, 23]) * phase) @ E * scale

    vertices = points(
        base[:, None] + np.array([[0, 0], [1, 0], [1, 1], [0, 1]])
    )
    keep = np.ones(len(base), bool)
    for normal in np.vstack([np.eye(2, dtype=int), E]):
        proj = vertices @ normal
        bound = abs(normal) @ [12000, 250]
        keep &= (proj.min(1) <= bound) & (proj.max(1) >= -bound)
    halo = np.unique(
        (
            base[keep, None]
            + np.array([(i, k) for i in (-1, 0, 1) for k in (-1, 0, 1)])
        ).reshape(-1, 2),
        axis=0,
    )
    ids, inv = np.unique(
        (halo[:, None] + np.array([[0, 0], [1, 0], [1, 1], [0, 1]])).reshape(
            -1, 2
        ),
        axis=0,
        return_inverse=True,
    )
    tri = inv.reshape(-1, 4)[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    return points(ids), tri


def support(case):
    reg = int(case[1])
    a = old(case)
    if reg == 2:
        keys = d.needed(a, reg)
        idx = np.array(
            [j for j, key in enumerate(a["key"]) if tuple(key) in keys]
        )
    else:
        r = constants()[3]
        regs = d.REG.copy()
        regs[0] = (0, 0, r - 0.01, r + 0.01)
        # Rescale transverse only for the rectangle intersection test.
        stretched = a["xy"].copy()
        stretched[:, 1] = z.CENTER[1] + 20 * (stretched[:, 1] - z.CENTER[1])
        with patch.object(d, "REG", regs):
            ix = d.local(dict(a, xy=stretched), 0, True)[1]
        idx = set(a["tri"][ix].ravel())
        mid = z.radial(0, r + np.linspace(-0.01, 0.01, 129))
        for good in [np.ones(len(a["xy"]), bool), a["usable"]]:
            ids = np.flatnonzero(good)
            tree = d.cKDTree(a["xy"][ids])
            for pool in tree.query_ball_point(mid, tree.query(mid)[0] + 0.0022):
                idx.update(ids[pool])
        idx = np.array(sorted(idx))
    return idx, np.c_[a["ids"][idx, 0], a["offset"][idx]]


def grid():
    x, y, delta, r = constants()
    for rot in range(2):
        for phase in range(2):
            for j in range(6):
                nodes, tri = lattice(j, rot, phase)
                rt = nodes * (delta / 16000) + [(x + y) / 2, 0]
                yield f"M{rot}{phase}{j}", rt, tri


def profile():
    x, y, delta, r = constants()
    return np.array(
        [
            [x + j * delta / 512, s * delta / 64]
            for s in [0, -1, 1]
            for j in range(-128, 641, 4 if s else 1)
        ]
    )


def mirrored():
    x, y, delta, r = constants()
    return np.array(
        [
            [v, t]
            for t in [0] + [
                s * 10.0 ** (-k) for k in range(4, 9) for s in [-1, 1]
            ]
            for v in np.linspace(r - 0.002, r + 0.002, 17)
        ]
    )


def unique(rows):
    return list(dict.fromkeys(map(tuple, rows)))


def prior(reg):
    return sorted((U / "bank").glob(f"C{reg}_*.npz"))


def plan():
    eq((R / "cold.exit").read_text().strip(), "0")
    result = {}
    for role, reg, cases in [
        ("A", 2, ["B2D_1536", "B2D_1024", "B2D_512", "B2G_1536"]),
        ("D", 0, ["B0G_1536", "B0D_1536"]),
    ]:
        launches = []
        for case in cases:
            idx, keys = support(case)
            result[case] = dict(ids=idx, key=keys)
            launches.extend(keys)
        result[role] = unique(launches)
        hits = set()
        for path in prior(reg):
            ids = h.load(path)["identity"]
            hits.update(map(tuple, ids[:, [0, 2, 3]]))
        print(
            role,
            len(launches),
            len(result[role]),
            len(set(result[role]) - hits),
        )
    launches = []
    for name, rt, tri in grid():
        enc = z.encode(screen(2, rt))
        result[name] = dict(rt=rt, tri=tri, key=enc)
        launches.extend(enc)
    result["C"] = unique(launches)
    print("C", len(launches), len(result["C"]))
    assert len(result["C"]) <= 10240
    seal(R / "plan", result)
    print("anchors", constants(), z.v._peak_memory())


CAP = {"A": 4096, "B": 2048, "C": 10240, "D": 1536, "E": 768}


def limit(role, attempts, n):
    if n <= 0 or attempts + n > CAP[role]:
        raise ValueError("attempt limit")
    return CAP[role] - attempts


def digest():
    for line in (R / "lock").read_text().splitlines():
        sha, file = line.split()
        eq(b.sha(file), sha)
    return b.sha(R / "lock")


def metrics(data):
    a = d.new_values(data)
    n, t = a["n"], a["t"]
    valid = a["usable"]
    j = h.dot(n, np.cross(t[:, :, 0], t[:, :, 1]))
    sv = np.full((len(n), 2), np.nan)
    sv[valid] = np.linalg.svd(t[valid], compute_uv=False)
    scale = np.maximum(1, sv[valid, 0])
    pi = data["State"][valid, 3:6]
    close(n[valid], -pi / norm(pi, axis=1)[:, None], atol=1e-10)
    close((n[valid, None] @ t[valid])[:, 0] / scale[:, None], 0, atol=1e-9)
    close((abs(j[valid]) - sv[valid].prod(1)) / scale**2, 0, atol=1e-10)
    A = data["PixelJacobian"]
    ang = data["AngularDeterminant"]
    close(
        (j[valid] - ang[valid] * np.linalg.det(A[valid])) / scale**2,
        0,
        atol=1e-10,
    )
    reliable = valid & (
        abs(j) > 128 * np.finfo(float).eps * norm(t, axis=(1, 2)) ** 2
    )
    return dict(
        **a,
        J=np.where(valid, j, np.nan),
        angular=ang,
        sv=sv,
        reliable=reliable,
        time=data["Time"],
        status=data["RayStatus"],
        identity=data["identity"],
    )


def arrays(rows):
    return {k: np.array([r[k] for r in rows]) for k in rows[0]}


class Bank:
    def __init__(self, role, live=False, resume=False):
        self.role = role
        self.reg = 0 if role in "DE" else 2
        self.root = R / ("truth" if role in "BE" else "donors") / role
        self.root.mkdir(parents=True, exist_ok=True)
        self.live, self.resume = live, resume
        self.lock = digest()
        self.used = self.calls = 0
        self.bound = {}
        self.rows = {}
        self.log = []
        if role in "AD":
            for path in prior(self.reg):
                manifest = path.with_suffix(".json")
                info = json.loads(manifest.read_text())
                b.receipt(path, len(info["missing"]), b.sha(manifest))
                self.bound[10] = (info["solver"], None)
                self.add(10, h.load(path))

    def add(self, tol, data):
        m = metrics(data)
        for j, (ray, _, x, y) in enumerate(data["identity"]):
            self.rows[tol, (ray, x, y)] = {k: t[j] for k, t in m.items()}

    def query(self, tag, keys, tol=10):
        keys = list(map(tuple, np.asarray(keys, float)))
        missing = [key for key in unique(keys) if (tol, key) not in self.rows]
        if missing:
            limit(self.role, self.used, len(missing))
        for j in range(0, len(missing), 96):
            todo = missing[j : j + 96]
            path = self.root / f"{tag}_{j:04}.npz"
            if self.live and self.bound.get(tol, (None, None))[1] is None:
                pair = z.binding(z.SPINS[self.reg], 10.0 ** (-tol), 2000)[:2]
                if tol in self.bound:
                    eq(pair[0], self.bound[tol][0])
                self.bound[tol] = pair
            if tol not in self.bound:
                self.bound[tol] = (
                    json.loads(path.with_suffix(".json").read_text())["solver"],
                    None,
                )
            solver, beam = self.bound[tol]
            n = len(todo)
            enc = np.array(todo)
            ids = np.c_[
                enc[:, 0],
                6000000
                + 100000 * "ABCDE".index(self.role)
                + self.used
                + np.arange(n),
                enc[:, 1:],
            ]
            rec = dict(
                role=self.role,
                lock=self.lock,
                solver=solver,
                reg=self.reg,
                tol=tol,
                ids=ids,
                remaining=CAP[self.role] - self.used,
            )
            proof = seal(path.with_suffix(".json"), rec)
            # Lost first C batch. Keep every vertex and exclude incident cells.
            if (
                self.role == "C"
                and tag == "sites"
                and j == 0
                and (R / "interruption").exists()
            ):
                eq(
                    proof,
                    "0ad563a7ddd4f2ed627c848ae57c5558"
                    "55dbf7aebabc69c5cf98cd363b66d3f7",
                )
                eq(
                    json.loads(path.with_suffix(".reserved").read_text()),
                    [n, proof],
                )
                if (
                    not self.resume
                    or path.exists()
                    or path.with_suffix(".receipt").exists()
                ):
                    raise ValueError("unexpected interrupted batch state")
                for key, identity in zip(todo, ids):
                    self.rows[tol, key] = dict(
                        n=np.full(3, np.nan),
                        t=np.full((3, 2), np.nan),
                        J=np.nan,
                        angular=np.nan,
                        sv=np.full(2, np.nan),
                        label=-1,
                        usable=False,
                        reliable=False,
                        time=np.nan,
                        status=-1,
                        identity=identity,
                    )
                self.used += n
                print("withheld", n, proof, flush=True)
                continue
            if z.d.x.pending(path, self.resume):
                if not self.live:
                    raise ValueError("missing bank")
                spent = sum(
                    json.loads(p.read_text())[0]
                    for p in self.root.glob("*.reserved")
                )
                eq(spent, self.used)
                b.reserve(path, n, limit(self.role, spent, n), proof)
                now = time.monotonic()
                data, meta = beam.trace(
                    batch=z.r.STUDY_BATCH,
                    ray_indices=ids[:, 0].astype(np.uint64),
                    sample_ids=ids[:, 1].astype(np.uint64),
                    pixel_offsets=np.ascontiguousarray(ids[:, 2:]),
                )
                z.r.check_rows(data, meta, ids, solver)
                z.write(path, identity=ids, **data)
                b.publish(path, n, now)
                self.calls += n
                seconds = time.monotonic() - now
                print(
                    tag,
                    self.used + n,
                    n / seconds,
                    "per second, remaining tag estimate",
                    seconds * (len(missing) - j - n) / n,
                    z.v._peak_memory(),
                    flush=True,
                )
            b.receipt(path, n, proof)
            data = h.load(path)
            eq(data["identity"], ids)
            self.used += n
            self.add(tol, data)
        self.log.append(
            dict(
                tag=tag,
                tol=tol,
                logical=len(keys),
                new=len(missing),
                cumulative=self.used,
            )
        )
        return arrays([self.rows[tol, k] for k in keys])

    def sample(self, tag, rt, tol=10):
        return self.query(tag, z.encode(screen(self.reg, rt)), tol)


def brackets(rt, data):
    pairs = []
    for j in range(len(rt) - 1):
        if rt[j, 1] != rt[j + 1, 1] or not data["reliable"][j : j + 2].all():
            continue
        if data["J"][j] * data["J"][j + 1] < 0:
            pairs.append([*rt[j], rt[j + 1, 0], np.sign(data["J"][j])])
    return np.array(pairs).reshape(-1, 4)


def refine(bank, tag, rt, data, tol, steps, goal, allow):
    q = brackets(rt, data)
    if bank.role == "B":
        anchors = csv(R / "anchor2.csv").iloc[:2]
        q = np.array(
            sorted(
                q,
                key=lambda v: (
                    not any(
                        (anchors.radius - anchors.uncertainty <= v[2])
                        & (anchors.radius + anchors.uncertainty >= v[0])
                    ),
                    v[0],
                ),
            )
        ).reshape(-1, 4)
    for step in range(steps):
        ids = np.flatnonzero((q[:, 2] - q[:, 0] > goal) & np.isfinite(q[:, 3]))[
            : allow - bank.used
        ]
        if not len(ids):
            break
        mid = (q[ids, 2] + q[ids, 0]) / 2
        y = bank.sample(tag + str(step), np.c_[mid, q[ids, 1]], tol)
        for k, l in enumerate(ids):
            if not y["reliable"][k]:
                q[l, 3] = np.nan
            else:
                q[l, 0 if np.sign(y["J"][k]) == q[l, 3] else 2] = mid[k]
    return q


def campaign(role, live, resume):
    bank = Bank(role, live, resume)
    if role in "ACD":
        obj = json.loads((R / "plan").read_text())
        bank.query("sites", obj[role])
    elif role == "B":
        rt = profile()
        val = bank.sample("fine", rt)
        bank.sample("coarse", rt[:769:4], 8)
        delta = constants()[2]
        q = refine(bank, "bis", rt[:769], val, 10, 12, delta / 65536, 2016)
        seal(bank.root / "brackets", q)
        for j, (l, t, r, s) in enumerate(q[:4]):
            if np.isfinite(s) and r - l <= delta / 65536:
                bank.sample(
                    "ultra" + str(j),
                    np.c_[
                        (l + r) / 2
                        + delta * np.array([-4, -2, -1, 1, 2, 4]) / 65536,
                        np.zeros(6),
                    ],
                    11,
                )
    else:
        rt = mirrored()
        val = bank.sample("fine", rt)
        q = refine(bank, "bis", rt, val, 10, 26, 1e-9, 652)
        seal(bank.root / "brackets", q)
        sub = rt[abs(rt[:, 1]) <= 1e-8]
        val = bank.sample("coarse", sub, 8)
        seal(
            bank.root / "coarse", refine(bank, "lo", sub, val, 8, 26, 1e-9, 768)
        )
    table(bank.root / "requests.csv", bank.log)
    print(role, bank.used, bank.calls, z.v._peak_memory(), flush=True)
    return bank


def read_plan():
    return json.loads((R / "plan").read_text())


def model_rows(bank, keys):
    if bank.role not in "ACD":
        raise ValueError("reference bank")
    return arrays([bank.rows[10, tuple(key)] for key in keys])


def compact(bank, case, rec):
    a = old(case)
    idx = np.array(rec["ids"])
    val = model_rows(bank, rec["key"])
    eq(a["offset"][idx], val["identity"][:, 2:])
    eq(a["ids"][idx, 0], val["identity"][:, 0])
    for key, missing in dict(
        n=np.nan, t=np.nan, usable=False, label=-1
    ).items():
        a[key] = np.full_like(a[key], missing)
        a[key][idx] = val[key]
    return a


def jac(n, t):
    good = np.isfinite(t).all((1, 2)) & np.isfinite(n).all(1)
    sv = np.full((len(n), 2), np.nan)
    sv[good] = np.linalg.svd(t[good], compute_uv=False)
    area = h.dot(n, np.cross(t[..., 0], t[..., 1]))
    reliable = good & (
        abs(area) > 128 * np.finfo(float).eps * norm(t, axis=(1, 2)) ** 2
    )
    return area, sv, reliable


def vectors(n, t, reg=2):
    u, w = directions(reg)
    eq(round(np.linalg.det([u, w])), 1)
    J, sv, ok = jac(n, t)
    y = dict(
        J=J,
        s1=sv[:, 0],
        s2=sv[:, 1],
        ratio=sv[:, 1] / sv[:, 0],
        parity=np.where(ok, np.sign(J), np.nan),
    )
    for i in range(3):
        y[f"n{i}"] = n[:, i]
        for key, col in zip("xyrt", [t[..., 0], t[..., 1], t @ u, t @ w]):
            y[f"T{key}{i}"] = col[:, i]
    return pd.DataFrame(y)


def compare_donors(bank, obj, out):
    cache = d.Cache(False, True)
    d.A(cache)
    d.restore(cache)
    rows = []
    for case, rec in obj.items():
        if not case.startswith("B2"):
            continue
        a = old(case)
        b1 = d.base(2)
        ix = {tuple(k): j for j, k in enumerate(b1["key"])}
        meta = h.load(U / "meta2.npz")
        idx = np.array(rec["ids"])
        tt = model_rows(bank, rec["key"])
        n, t = a["n"][idx], a["t"][idx]
        valid = a["usable"][idx] & tt["usable"]
        v = vectors(n, t)
        v.loc[~a["usable"][idx], :] = np.nan
        y = vectors(tt["n"], tt["t"])
        y.loc[~tt["usable"], :] = np.nan
        loc = (a["xy"][idx] - z.CENTER) @ directions(2).T
        time0 = []
        status = []
        for k in map(tuple, a["key"][idx]):
            if k in ix:
                time0.append(meta["Time"][ix[k]])
                status.append(meta["RayStatus"][ix[k]])
            else:
                q = cache.get(2, [k])
                time0.append(q["time"][0])
                status.append(q["status"][0])
        df = pd.concat([v, y.add_prefix("tight")], axis=1)
        df = df.assign(
            case=case,
            id=idx,
            r=loc[:, 0],
            t=loc[:, 1],
            status=status,
            tightStatus=tt["status"],
            label=a["label"][idx],
            tightLabel=tt["label"],
            time=time0,
            tightTime=tt["time"],
            flip=v.parity * y.parity < 0,
            angle=np.where(valid, e.angle(n, tt["n"]), np.nan),
            dJ=abs(v.J - y.J),
            ds2=abs(v.s2 - y.s2),
        )
        diff = tt["t"] - t
        for key, val in zip(
            ["dT", "dx", "dy", "dr", "dt"],
            [
                diff.reshape(len(n), 6),
                diff[..., 0],
                diff[..., 1],
                diff @ directions(2)[0],
                diff @ directions(2)[1],
            ],
        ):
            df[key] = np.where(valid, norm(val, axis=1), np.nan)
        rows.append(df)
    table(out / "donors.csv", pd.concat(rows))


def line(m, l, r, t, side=0):
    # Half-plane intersection with the horizontal local segment.
    x = m["x"]
    idx = np.flatnonzero(
        (
            (x.max(1) >= [l - 1e-13, t - 1e-13])
            & (x.min(1) <= [r + 1e-13, t + 1e-13])
        ).all(1)
    )
    lam, g = h.basis(x[idx], np.array([0.0, t]))
    dx = g[:, :, 0]
    with np.errstate(divide="ignore", invalid="ignore"):
        cross = -lam / dx
    lo = np.maximum(l, np.max(np.where(dx > 1e-9, cross, -np.inf), axis=1))
    hi = np.minimum(r, np.min(np.where(dx < -1e-9, cross, np.inf), axis=1))
    parallel = abs(dx) <= 1e-9
    reject = parallel & (
        (lam < -1e-9) | ((abs(lam) < 1e-9) & (side * g[:, :, 1] < 0))
    )
    hit = (hi - lo > 1e-14) & ~reject.any(1)
    pieces = (
        pd.DataFrame(dict(face=idx[hit], lo=lo[hit], hi=hi[hit]))
        .sort_values(["lo", "face"])
        .drop_duplicates(["lo", "hi"])
        .reset_index(drop=True)
    )
    if len(pieces):
        close(np.r_[pieces.lo, r], np.r_[l, pieces.hi], atol=3e-13, rtol=0)
        pieces["native"] = m["ok"][pieces.face]
        pieces["reason"] = m["why"][pieces.face]
    return pieces


def at(m, ir, f, p):
    return h.evaluate(m, ir, f, p)


def events(m, pieces, t, ir):
    rows = []
    use = pieces[pieces.native]
    if not len(use):
        return rows
    start = np.c_[use.lo, np.full(len(use), t)]
    end = np.c_[use.hi, np.full(len(use), t)]
    aa, bb, sc = h.coefficients(m, ir, use.face.values, start, end)
    for bit, a, b1, s in zip(use.itertuples(), aa, bb, sc):
        for lo, hi, status, res, slope in h.isolate(a, b1, s):
            r = bit.lo + (lo + hi) / 2 * (bit.hi - bit.lo)
            p = np.array([r, t])
            f = bit.face
            lam, g = h.basis(m["x"][f], p)
            clearance = (lam / norm(g, axis=1)).min()
            step = max(
                1e-10,
                min(1e-6, clearance / 4, (r - bit.lo) / 4, (bit.hi - r) / 4),
            )
            signs = np.sign(
                at(
                    m,
                    ir,
                    f,
                    p
                    + np.outer([-step, step, -step / 100, step / 100], [1, 0]),
                )[2]
            )
            seam = clearance <= 1e-8 or status == "endpoint"
            isolated = (
                status == "simple"
                and signs[0] * signs[1] < 0
                and np.array_equal(signs[:2], signs[2:])
                and step >= 1e-8
            )
            info = h.fold(m, ir, f, p, step)
            rows.append(
                dict(
                    method=h.ARMS[ir - 1],
                    face=f,
                    radius=r,
                    t=t,
                    left=signs[0],
                    right=signs[1],
                    isolated=isolated,
                    seam=seam,
                    status=status,
                    clearance=clearance,
                    step=step,
                    residual=res,
                    mp=h.independent(m, ir, f, p),
                    **info,
                )
            )
    return rows


def joins(m, pieces, t, ir):
    rows = []
    for j in range(len(pieces) - 1):
        f = pieces.face.values[j : j + 2]
        if not m["ok"][f].all():
            continue
        r = pieces.hi.iloc[j]
        n, T, J = at(m, ir, f, np.array([r, t]))
        rows.append(
            dict(
                method=h.ARMS[ir - 1],
                r=r,
                t=t,
                angle=e.angle(n[0], n[1]),
                crease=norm(T[0] - T[1]),
                left=J[0],
                right=J[1],
                flip=J[0] * J[1] < 0,
            )
        )
    return rows


def sample_map(m, xy, ids, ir, reg):
    ok = (ids >= 0) & m["ok"][ids]
    n = np.full((len(ids), 3), np.nan)
    t = np.full((len(ids), 3, 2), np.nan)
    if ok.any():
        n[ok], t[ok], _ = at(m, ir, ids[ok], xy[ok])
    lam, g = h.basis(m["x"][ids], xy)
    edge = (lam / norm(g, axis=2)).min(1)
    donor = norm(m["x"][ids] - xy[:, None], axis=2).min(1)
    return n, t, edge, donor


def predict_profile(case, m, a, local=False):
    rt = profile()
    r1, r2, delta, _ = constants()
    if local:
        xy = rt - [(r1 + r2) / 2, 0]
        ids = np.full(len(xy), -1, int)
        for off in np.unique(rt[:, 1]):
            sub = rt[:, 1] == off
            bits = line(m, -0.75 * delta, 0.75 * delta, off, 1)
            ids[sub] = bits.face.values[
                np.minimum(
                    len(bits) - 1, np.searchsorted(bits.hi.values, xy[sub, 0])
                )
            ]
    else:
        xy = screen(2, rt)
        f = d.field(a, 2)
        ids = f.m.find(xy)
    rows = []
    for ir in [1, 2, 3]:
        n, t, edge, donor = sample_map(m, xy, ids, ir, 2)
        if local:
            t = t @ directions(2)
        df = vectors(n, t)
        df = df.assign(
            case=case,
            method=h.ARMS[ir - 1],
            r=rt[:, 0],
            t=rt[:, 1],
            face=ids,
            reason=m["why"][ids],
            edge=edge,
            donor=donor,
        )
        rows.append(df)
    return pd.concat(rows)


def A_models(out, bank):
    obj = read_plan()
    compare_donors(bank, obj, out)
    for name in ("meta2.npz", "lock", "control.exit"):
        d.atomic(out / name, (U / name).read_bytes())
    for case in [key for key in obj if key.startswith("B2")]:
        a = old(case)
        tight = compact(bank, case, obj[case])
        n = int(case.split("_")[1])
        pol = case[2]
        name = "C" + case[1:]
        mt, _ = d.geometry(tight)
        ml, _ = d.geometry(a)
        ids = np.flatnonzero((tight["label"][a["tri"]] >= 0).all(1))
        table(
            out / (case + "gates.csv"),
            dict(face=ids, loose=ml["why"][ids], tight=mt["why"][ids]),
        )
        with (
            patch.object(d, "ROOT", out),
            patch.object(
                d, "schedules", return_value=[(name, 2, 2, pol, n, [3])]
            ),
        ):
            d.store_case(name, tight, 2, [3], 2, True)
            d.hzero("C")
        for k, model, mesh in [(name, mt, tight), (case, ml, a)]:
            table(out / (k + "profile.csv"), predict_profile(k, model, mesh))


def derivative_check(m, ir):
    ix = np.flatnonzero(m["ok"])
    if not len(ix):
        return np.nan
    x = m["x"][ix]
    p = x.mean(1)
    step = norm(x[:, 1] - x[:, 0], axis=1) * 1e-5
    _, T, _ = at(m, ir, ix, p)
    fd = np.stack(
        [
            (
                at(m, ir, ix, p + step[:, None] * v)[0]
                - at(m, ir, ix, p - step[:, None] * v)[0]
            )
            / (2 * step[:, None])
            for v in np.eye(2)
        ],
        2,
    )
    return (
        norm(T - fd, axis=(1, 2)) / np.maximum(1, norm(T, axis=(1, 2)))
    ).max()


def regular(bank, rec):
    r1, r2, delta, _ = constants()
    enc = np.array(rec["key"])
    val = model_rows(bank, enc)
    rt = np.array(rec["rt"])
    xy = rt - [(r1 + r2) / 2, 0]
    realized = b.h.positions(enc[:, 0].astype(int)) + enc[:, 1:]
    err = norm((realized - z.CENTER) @ directions(2).T - rt, axis=1)
    assert err.max() < 1e-12
    tri = np.array(rec["tri"])
    mat = xy[tri[:, 1:]] - xy[tri[:, 0], None]
    assert (np.linalg.det(mat) > 0).all()
    a = dict(
        xy=xy,
        tri=tri,
        n=val["n"],
        t=val["t"] @ directions(2).T,
        usable=val["usable"],
        label=val["label"],
        ids=val["identity"][:, :2],
        offset=enc[:, 1:],
    )
    m, diag = d.geometry(a)
    return a, m, diag, val, err


def C_models(out, bank):
    obj = read_plan()
    x, y, delta, _ = constants()
    donors = []
    bits = []
    roots = []
    sw = []
    meshes = []
    for case in sorted(k for k in obj if k.startswith("M")):
        rec = obj[case]
        a, m, diag, val, err = regular(bank, rec)
        rt = np.array(rec["rt"])
        step = delta / (2 ** int(case[-1]))
        tri = a["tri"]
        lengths = norm(a["xy"][tri[:, 1:]] - a["xy"][tri[:, 0], None], axis=2)
        close(lengths.min(1), step, rtol=1e-8)
        dist = np.max(np.abs(a["xy"]), axis=0)
        donors.append(
            vectors(val["n"], val["t"]).assign(
                case=case,
                r=rt[:, 0],
                t=rt[:, 1],
                error=err,
                label=val["label"],
                usable=val["usable"],
                status=val["status"],
                time=val["time"],
                angular=val["angular"],
                reliable=val["reliable"],
            )
        )
        diag["case"] = case
        diag["change"] = np.where(
            (a["label"][tri] == 1).all(1),
            np.arccos(
                np.clip(
                    np.min(
                        np.stack(
                            [
                                h.dot(a["n"][tri[:, j]], a["n"][tri[:, q]])
                                for j, q in h.edges
                            ]
                        ),
                        axis=0,
                    ),
                    -1,
                    1,
                )
            ),
            np.nan,
        )
        for j in range(3):
            diag[f"v{j}"] = tri[:, j]
        table(out / (case + "faces.csv"), diag)
        table(out / (case + "profile.csv"), predict_profile(case, m, a, True))
        meshes.append(
            dict(
                case=case,
                h=step,
                count=len(rt),
                unique=len(unique(rec["key"])),
                sky=(val["label"] == 1).sum(),
                capture=(val["label"] == 0).sum(),
                invalid=(val["label"] < 0).sum(),
                valid=val["usable"].sum(),
                reliable=val["reliable"].sum(),
                maxTime=pd.Series(abs(val["time"])).max(),
                timeLimit=(abs(val["time"]) >= 2000).sum(),
                realization=err.max(),
                cond=diag.cond.max(),
                extent=diag.extent[m["ok"]].max(),
                angular=diag.change.max(),
                fdQ=derivative_check(m, 2),
                fdH=derivative_check(m, 3),
                model=e.a.digest(m),
            )
        )
        pieces = line(m, -0.75 * delta, 0.75 * delta, 0, 1)
        bits.append(pieces.assign(case=case))
        for ir in (1, 2, 3):
            roots.extend(
                dict(row, case=case) for row in events(m, pieces, 0, ir)
            )
            sw.extend(dict(row, case=case) for row in joins(m, pieces, 0, ir))
    for key, rows in dict(
        meshes=meshes,
        vertices=pd.concat(donors),
        pieces=pd.concat(bits),
        events=roots,
        switches=sw,
    ).items():
        table(out / (key + ".csv"), rows)


def D_cases():
    for pol in "GD":
        for k in d.CHECK:
            yield f"B0{pol}_{k}", f"B0{pol}_{k}" if k else "B0G_0"
        yield f"C0{pol}_1024", f"C0{pol}_1024"
        yield f"C0{pol}_1536", f"B0{pol}_1536"


def D_models(out, bank):
    r = constants()[3]
    obj = read_plan()
    rows = []
    roots = []
    switch = []
    fields = []
    for case, source in D_cases():
        a = (
            compact(bank, source, obj[source])
            if case.startswith("C") and case.endswith("1536")
            else old(source)
        )
        a["xy"] = a["xy"] - screen(0, [[r, 0]])[0]
        span = 0.05 if int(case.split("_")[1]) <= 128 else 0.01
        ix = np.flatnonzero(
            (a["xy"][a["tri"]].max(1) >= [-span - 1e-12, -0.00011]).all(1)
            & (a["xy"][a["tri"]].min(1) <= [span + 1e-12, 0.00011]).all(1)
        )
        a["tri"] = a["tri"][ix]
        m, _ = d.geometry(a)
        for t in np.unique(mirrored()[:, 1]):
            for side in ([-1, 1] if t == 0 else [int(np.sign(t))]):
                p = line(m, -span, span, t, side)
                for ir in [2, 3]:
                    ev = events(m, p, t, ir)
                    sw = joins(m, p, t, ir)
                    roots.extend(
                        dict(
                            row, case=case, side=side, trueFace=ix[row["face"]]
                        )
                        for row in ev
                    )
                    switch.extend(dict(row, case=case, side=side) for row in sw)
                    choices = [
                        row
                        for row in ev
                        if row["left"] == 1
                        and row["right"] == -1
                        and row["status"] == "simple"
                    ]
                    ok = (
                        len(choices) == 1
                        and len(ev) == 1
                        and p.native.all()
                        and not any(v["flip"] or v["angle"] > 1e-7 for v in sw)
                    )
                    row = dict(
                        case=case,
                        method=h.ARMS[ir - 1],
                        side=side,
                        t=t,
                        valid=ok,
                        events=len(ev),
                        pieces=len(p),
                        gaps=(~p.native).sum(),
                    )
                    if len(choices) == 1:
                        q = choices[0]
                        f = q["face"]
                        pt = np.array([q["radius"], t])
                        n, T, J = at(m, ir, f, pt)
                        X = m["x"][f]
                        follow = np.count_nonzero(abs(X[:, 1]) < 1e-13) == 2
                        info = h.fold(
                            m, ir, f, pt, min(1e-6, np.ptp(X[:, 0]) * 1e-3)
                        )
                        row.update(
                            radius=r + pt[0],
                            face=ix[f],
                            seam=q["seam"],
                            vertex=norm(X - pt, axis=1).min() < 1e-10,
                            edge=q["clearance"],
                            width=np.ptp(X[:, 0]),
                            follow=follow,
                            J=J,
                            **info,
                        )
                        for j, value in enumerate(T.ravel()):
                            row[f"M{j}"] = value
                    rows.append(row)
                    if t == 0:
                        fields.append((case, ir, side, m, p))
        # Evaluate both limits at each common radial coordinate.
        for ir in (2, 3):
            sides = [
                p
                for name, order, side, _, p in fields
                if name == case and order == ir
            ]
            for row in [
                v
                for v in rows
                if v["case"] == case
                and v["method"] == h.ARMS[ir - 1]
                and v["t"] == 0
                and "radius" in v
            ]:
                x = row["radius"] - r
                pair = np.array(
                    [seg.face.iloc[np.searchsorted(seg.hi, x)] for seg in sides]
                )
                ni, ti, area = at(m, ir, pair, np.array([x, 0]))
                change = norm(ti[1] - ti[0])
                row.update(
                    sameFace=pair[0] == pair[1],
                    jump=e.angle(*ni),
                    dT=change,
                    relative=change / max(norm(ti[0]), norm(ti[1]), 1e-14),
                    Jminus=area[0],
                    Jplus=area[1],
                )
    table(out / "branches.csv", rows)
    table(out / "events.csv", roots)
    table(out / "joins.csv", switch)


@contextmanager
def guard():
    with (
        patch.object(z, "BC", R / "forbidden"),
        patch.object(z, "table", side_effect=AssertionError),
        patch.object(Bank, "sample", side_effect=AssertionError),
    ):
        yield


def models(role, cold=False):
    out = R / (role + ("cold" if cold else "model"))
    out.mkdir(exist_ok=True)
    with guard():
        bank = campaign(role, False, True)
        dict(A=A_models, C=C_models, D=D_models)[role](out, bank)
    files = {
        str(p.relative_to(out)): b.sha(p)
        for p in sorted(out.rglob("*"))
        if p.is_file() and p != out / "index"
    }
    seal(out / "index", files)
    if cold:
        eq(b.sha(out / "index"), b.sha(R / (role + "model") / "index"))
    print(
        role, len(files), b.sha(out / "index"), z.v._peak_memory(), flush=True
    )


def checked(role):
    out = R / (role + "model")
    eq(b.sha(out / "index"), b.sha(R / (role + "cold") / "index"))
    for p, sha in json.loads((out / "index").read_text()).items():
        eq(b.sha(out / p), sha)
    return out


def match_events(left, right, tol):
    # Ordered nearest compatible matches. Mark both kinds of competition.
    left = left.sort_values("radius")
    right = right.sort_values("radius")
    dist = abs(
        left.radius.to_numpy(float)[:, None] - right.radius.to_numpy(float)
    )
    valid = (dist <= tol) & (left.left.values[:, None] == right.left.values)
    prev = -1
    for j, a in enumerate(left.itertuples()):
        ix = np.flatnonzero(valid[j] & (np.arange(len(right)) > prev))
        if not len(ix):
            yield a, None, valid[j].any()
            continue
        k = ix[dist[j, ix].argmin()]
        prev = k
        yield a, right.iloc[k], bool(
            valid[j].sum() > 1 or valid[:, k].sum() > 1
        )


def auditA():
    path = checked("A")
    ledger = []
    roots = []
    matches = []
    all_events = []
    com = []
    checks = []
    x, y, delta, r = constants()
    for key in sorted(k for k in read_plan() if k.startswith("B2")):
        name = "C" + key[1:]
        n = int(name.split("_")[1])
        gates = csv(path / (key + "gates.csv"))
        common = set(
            gates.face[(gates.loose == "native") & (gates.tight == "native")]
        )
        with patch.object(d, "ROOT", path):
            values = d.score_case(name, 2, 2, name[2], n, [3])
            a, m, f = d.feed(name, 2)
        for typ in ["cuts", "roots", "events", "samples"]:
            table(R / (name + typ + ".csv"), values[typ])
        if n == 512:
            prior_counts = csv(U / "score" / name / "cuts.csv")
            for col in ["native", "strict", "smoothExtra", "geometric", "sky"]:
                eq(values["cuts"][col].values, prior_counts[col].values)
        evs = []
        for case, df in [
            (
                key,
                {
                    k: csv(U / "score" / key / (k + ".csv"))
                    for k in ("cuts", "events", "roots")
                },
            ),
            (name, values),
        ]:
            ledger.append(
                df["cuts"].assign(
                    changed=(gates.loose != gates.tight).sum(),
                    commonFaces=len(common),
                )
            )
            q = df["roots"]
            roots.append(q[q.core])
            v = df["events"]
            v = v[v.core].copy()
            v["common"] = v.face.isin(common)
            v["pair"] = v.radius.between(x - delta / 4, y + delta / 4)
            v["clearance"] = np.nan
            for j, row in v[v.type.isin(["H", "Q"])].iterrows():
                p = z.radial(3, [row.radius])[0]
                lam, grad = h.basis(m["x"][int(row.face)], p)
                v.loc[j, "clearance"] = np.min(lam / norm(grad, axis=1))
                if case == name:
                    ir = h.ARMS.index(row.type) + 1
                    checks.append(
                        dict(
                            case=case,
                            method=row.type,
                            radius=row.radius,
                            residual=h.independent(m, ir, int(row.face), p),
                        )
                    )
            all_events.append(v)
            evs.append(v)
            for method in "QH":
                s = v[(v.method == method) & v.smooth & v.common]
                ref = q[(q.method == method) & q.core & q.face.isin(common)]
                com.append(
                    dict(
                        case=case,
                        method=method,
                        commonEvents=len(s),
                        matched=s.match.notna().sum(),
                        extras=(s.classification == "extra").sum(),
                        commonReferences=len(ref),
                        supported=ref.native.sum(),
                    )
                )
        for method in "QH":
            for pair in [True, False]:
                sel = [
                    ev[
                        (ev.method == method)
                        & ev.smooth
                        & (ev.classification == "extra")
                        & (ev.pair == pair)
                    ]
                    for ev in evs
                ]
                # Conservative common scale even outside the narrow pair.
                for row, tight, amb in match_events(*sel, delta / 4):
                    matches.append(
                        dict(
                            case=name,
                            method=method,
                            pair=pair,
                            loose=row.radius,
                            tight=tight.radius if tight is not None else np.nan,
                            ambiguous=amb,
                            common=row.common
                            and tight is not None
                            and tight["common"],
                        )
                    )
    for key, frames in dict(
        Acounts=ledger, Aroots=roots, Aevents=all_events
    ).items():
        table(R / (key + ".csv"), pd.concat(frames))
    table(R / "Aextra.csv", matches)
    table(R / "Acommon.csv", com)
    table(R / "Aprecision.csv", checks)
    print(
        pd.concat(ledger)
        .query("method in ['Q','H']")[
            [
                "case",
                "method",
                "sky",
                "native",
                "strict",
                "limited",
                "smoothExtra",
                "changed",
            ]
        ]
        .to_string(index=False)
    )


def truth_frame(rt, values, reg):
    n = values["n"].copy()
    t = values["t"].copy()
    n[~values["usable"]] = np.nan
    t[~values["usable"]] = np.nan
    frame = vectors(n, t, reg)
    return frame.assign(
        r=rt[:, 0],
        t=rt[:, 1],
        label=values["label"],
        usable=values["usable"],
        time=values["time"],
        angular=values["angular"],
        status=values["status"],
    )


def truth(bank, rt, tol=10):
    if bank.role not in "BE":
        raise ValueError("wrong role")
    keys = z.encode(screen(bank.reg, rt))
    return truth_frame(
        rt, arrays([bank.rows[tol, tuple(k)] for k in keys]), bank.reg
    )


def slices(bank, q, tol=10):
    rows = []
    for l, t, r, sign in q:
        data = truth(bank, np.array([[l, t], [r, t]]), tol)
        value = (l + r) / 2
        reliable = (
            np.isfinite(sign) and (data.parity.values == [sign, -sign]).all()
        )
        rows.append(
            dict(
                l=l,
                t=t,
                r=r,
                sign=sign,
                center=value,
                half=(r - l) / 2,
                ok=reliable,
                Jl=data.J.iloc[0],
                Jr=data.J.iloc[1],
                slope=(data.J.iloc[1] - data.J.iloc[0]) / (r - l),
            )
        )
    return pd.DataFrame(rows)


def getT(a):
    return a[[f"T{axis}{i}" for i in range(3) for axis in "xy"]].values.reshape(
        -1, 3, 2
    )


def getN(a):
    return a[["n0", "n1", "n2"]].values


def accuracy(a, b1, reg=2):
    # b1 is the independent reference
    diff = getT(a) - getT(b1)
    errJ = a.J.values - b1.J.values
    scale = np.maximum(b1.s1.values, 1e-14)
    data = dict(
        angle=e.angle(getN(a), getN(b1)),
        T=norm(diff, axis=(1, 2)),
        J=abs(errJ),
        signedJ=errJ,
        scaledJ=abs(errJ) / scale**2,
        ds2=abs(a.s2.values - b1.s2.values),
    )
    for name, vec in zip("xyrt", np.vstack([np.eye(2), directions(reg)])):
        data[name] = norm(diff @ vec, axis=1)
        data["rel" + name] = data[name] / scale
    return pd.DataFrame(data)


def seam_test(
    residuals, limit, direction, relative, history, reference, ok, factor=1
):
    if not ok or not np.isfinite(residuals).all():
        return "unresolved"
    if np.max(np.abs(residuals)) > min(0.05, limit * factor) or np.max(
        abs(np.diff(residuals, axis=1))
    ) > min(0.05, limit * factor):
        return "location"
    if not np.isfinite(reference):
        return "reference"
    if (
        direction > 1e-7 * factor
        or relative > 1e-3 * factor
        or reference > 0.01 * factor
    ):
        return "derivative"
    if len(history) == 3 and not (
        history[2] <= history[0] / 2 or max(history) <= 1e-3 * factor
    ):
        return "derivative"
    return "compatible"


def auditD():
    out = checked("D")
    bank = campaign("E", False, True)
    rt = mirrored()
    truth0 = truth(bank, rt)
    table(R / "Dreference.csv", truth0)
    q = slices(bank, json.loads((bank.root / "brackets").read_text()))
    coarse = slices(bank, json.loads((bank.root / "coarse").read_text()), 8)
    q = q.merge(
        coarse[["t", "center", "half"]], on="t", how="left", suffixes=("", "8")
    )
    q["drift"] = q.center8 - q.center
    table(R / "Dbrackets.csv", q)
    valid = q[q.ok & ~q.t.duplicated(keep=False)].set_index("t")
    uncertainty = max(q.half.max(), q.drift.abs().max())
    limit = max(
        2 * csv(R / "anchor0.csv").uncertainty.iloc[0], 5 * uncertainty, 1e-7
    )
    ref = valid.loc[0]
    T = getT(truth(bank, np.array([[ref.l, 0], [ref.r, 0]]), 10))
    T8 = getT(
        truth(
            bank,
            np.array(
                [
                    [coarse.loc[coarse.t == 0, "l"].iloc[0], 0],
                    [coarse.loc[coarse.t == 0, "r"].iloc[0], 0],
                ]
            ),
            8,
        )
    )
    reliable = norm(T.mean(0) - T8.mean(0)) / norm(T.mean(0)) < 0.005
    data = csv(out / "branches.csv")
    data["residual"] = data.radius - data.t.map(valid.center)
    data["referenceError"] = np.nan
    for j, row in data[data.radius.notna()].iterrows():
        if row.t not in valid.index:
            continue
        v = valid.loc[row.t]
        target = getT(
            truth(
                bank,
                np.array([[v.l, v.t if "t" in v else row.t], [v.r, row.t]]),
            )
        ).mean(0)
        actual = (
            row[[f"M{k}" for k in range(6)]].values.astype(float).reshape(3, 2)
        )
        data.loc[j, "referenceError"] = norm(actual - target) / norm(target)
    table(R / "Doffsets.csv", data)
    ledger = []
    for case, source in D_cases():
        strict = csv(U / "score" / source / "cuts.csv")
        for method in "QH":
            g = data[(data.case == case) & (data.method == method)]
            lim = g[g.t == 0]
            subset = g[g.t.abs() <= 1e-7]
            res = np.stack(
                [
                    subset[subset.side == s]
                    .sort_values("t", key=abs)
                    .residual.values
                    for s in [-1, 1]
                ],
                axis=1,
            )
            oldscore = strict[strict.method == method].iloc[0]
            interior = bool(oldscore.strict and oldscore.native)
            ok = (
                subset.valid.all()
                and subset.generic.fillna(False).all()
                and lim.seam.fillna(False).all()
                and lim.follow.fillna(False).all()
                and not lim.sameFace.fillna(True).any()
                and not lim.vertex.fillna(True).any()
            )
            history = []
            if case.startswith("B") and case.endswith("1536"):
                previous = [
                    v
                    for v in ledger
                    if v["case"].startswith(case[:3]) and v["method"] == method
                ][-2:]
                history = [v["relative"] for v in previous] + [
                    lim.relative.max()
                ]
                ok = ok and all(v["branch"] for v in previous)

            def classify(factor):
                if interior:
                    return "interior"
                return seam_test(
                    res,
                    limit,
                    lim.jump.max(),
                    lim.relative.max(),
                    history,
                    lim.referenceError.max() if reliable else np.nan,
                    ok,
                    factor,
                )

            ledger.append(
                dict(
                    case=case,
                    method=method,
                    strict=oldscore.strict,
                    full=interior,
                    branch=subset.valid.all(),
                    relative=lim.relative.max(),
                    referenceError=lim.referenceError.max(),
                    jump=lim.jump.max(),
                    uncertainty=uncertainty,
                    limit=limit,
                    resMinus=res[0, 0],
                    resPlus=res[0, 1],
                    split=abs(res[0, 0] - res[0, 1]),
                    width=lim.width.max(),
                    primary=classify(1),
                    half=classify(0.5),
                    double=classify(2),
                )
            )
    table(R / "Dscore.csv", ledger)
    print(pd.DataFrame(ledger).tail(8).to_string(index=False))


def stencil(values, step, spacing):
    z1 = np.full_like(values, np.nan)
    z1[step:-step] = (values[2 * step :] - values[: -2 * step]) / (
        2 * spacing * step
    )
    return z1


def B_truth():
    bank = campaign("B", False, True)
    rt = profile()
    ref = truth(bank, rt)
    central = ref.iloc[:769].copy()
    coarse = truth(bank, rt[:769:4], 8)
    table(R / "Bcoarse.csv", coarse)
    change = accuracy(central.iloc[::4].reset_index(drop=True), coarse)
    table(R / "Bsensitivity.csv", change.assign(r=coarse.r))
    q = slices(bank, json.loads((bank.root / "brackets").read_text()))
    table(R / "Bbrackets.csv", q)
    rows = []
    for (tol, key), value in bank.rows.items():
        if tol not in (11, 10):
            continue
        if tol == 10 and (11, key) not in bank.rows:
            continue
        pos = b.h.positions(np.array([int(key[0])]))[0] + key[1:]
        rows.append(
            dict(
                tol=tol,
                r=(pos - z.CENTER) @ z.axis(3),
                x=pos[0],
                y=pos[1],
                J=value["J"],
                sigma=value["sv"][1],
            )
        )
    table(R / "Bultra.csv", rows)
    x, y, delta, _ = constants()
    for step in [1, 2, 4, 8, 16]:
        rate = stencil(getN(central), step, delta / 512)
        central[f"err{step}"] = norm(rate - getT(central) @ z.axis(3), axis=1)
        central[f"slope{step}"] = stencil(central.J.values, step, delta / 512)
    off = (getN(ref.iloc[962:]) - getN(ref.iloc[769:962])) / (delta / 32)
    central.loc[::4, "transverse"] = norm(
        off - getT(central)[::4] @ z.axis(5), axis=1
    )
    central["minimum"] = (central.s2 < central.s2.shift()) & (
        central.s2 < central.s2.shift(-1)
    )
    table(R / "Bcentral.csv", central)
    table(R / "Btruth.csv", ref)
    travel = []
    for step in (128, 64, 32, 16, 8, 4, 2, 1):
        n = getN(central)[::step]
        angle = e.angle(n[1:], n[:-1])
        travel.append(
            dict(
                step=step,
                valid=np.isfinite(angle).sum(),
                total=len(angle),
                path=np.nansum(angle),
                maximum=np.nanmax(angle),
            )
        )
    table(R / "Btravel.csv", travel)
    rows = []
    for i in (0, 1):
        f = z.table(f"flanks2_{i}")
        f = f[(f.k == 3) & f.radius.between(rt[0, 0], rt[768, 0])].copy()
        f["setting"] = i
        f["overlap"] = f.radius.isin(central.r)
        rows.append(f)
    table(R / "Bordinary.csv", pd.concat(rows))
    print(
        q.to_string(index=False),
        central.usable.sum(),
        central.minimum.sum(),
        travel[-1],
    )


def history_match(reference, pool):
    # Independent parity and distance recount.
    hit, _ = z.matching(reference, pool)
    diff = np.abs(
        reference.radius.values[:, None] - pool.radius.to_numpy(float)
    )
    ok = (
        (
            diff + reference.uncertainty.values[:, None] + 1e-10
            <= np.minimum(0.05, reference.spacing.values[:, None] / 4)
        )
        & (reference.sign.values[:, None] == pool.left.values)
        & (reference.sign.values[:, None] == -pool.right.values)
        & pool.isolated.values
        & ~pool.seam.values
    )
    eq(hit.match.notna().values, ok.any(1))
    assert (ok.sum(0) <= 1).all()
    return hit


def pair_score():
    out = checked("C")
    roots = csv(out / "events.csv")
    bits = csv(out / "pieces.csv")
    switches = csv(out / "switches.csv")
    x, y, delta, _ = constants()
    mid = (x + y) / 2
    truth = csv(R / "Bbrackets.csv")
    q = z.table("reference2")
    q = q[(q.k == 3) & q.resolved].sort_values("radius").copy()
    q["spacing"] = z.separation(q)
    edge = max(
        z.geometry(0.999).radius.iloc[3] + 0.0001,
        (
            z.table("reference2")
            .query("k==3 and not resolved")
            .eval("radius+uncertainty")
        ).max(),
    )
    data = []
    events_out = []
    support = []
    obj = read_plan()
    for case in sorted(bits.case.unique()):
        p = bits[bits.case == case].copy()
        p["lo"] += mid
        p["hi"] += mid
        rec = obj[case]
        faces = csv(out / (case + "faces.csv"))
        tr = np.array(rec["tri"])
        xyz = np.array(rec["rt"])[tr] - [mid, 0]
        length = p.hi - p.lo
        fractions = {
            s: length[p.reason == s].sum() / (1.5 * delta)
            for s in [
                "native",
                "chart",
                "control",
                "mixed",
                "capture",
                "conflict",
                "invalid",
            ]
        }
        close(sum(fractions.values()), 1, atol=1e-9)
        for center in [x, y]:
            row = q[q.radius == center].iloc[0]
            point = np.array([center - mid, 0.0])
            lam, g = h.basis(xyz, point)
            distance = (lam / norm(g, axis=2)).min(1)
            face = int(p.iloc[np.searchsorted(p.hi, center)].face)
            near = distance >= -1e-13
            a, _ = h.basis(xyz, point - [row.uncertainty, 0])
            b2, _ = h.basis(xyz, point + [row.uncertainty, 0])
            hit = (
                (np.maximum(a, b2) >= -1e-9).all(1)
                & (xyz[:, :, 0].min(1) <= point[0] + row.uncertainty)
                & (xyz[:, :, 0].max(1) >= point[0] - row.uncertainty)
            )
            flanks = p.iloc[
                np.searchsorted(p.hi, [center - delta / 8, center + delta / 8])
            ]
            support.append(
                dict(
                    case=case,
                    r=center,
                    point=faces.reason[face] == "native",
                    allNative=(faces.reason[hit] == "native").all(),
                    clearance=distance[face],
                    full=faces.reason[face] == "native"
                    and distance[face] > row.uncertainty + 1e-8,
                    flanks=flanks.native.all(),
                    seam=distance[face] <= 1e-8,
                    vertex=norm(xyz[face] - point, axis=1).min() < 1e-12,
                    owners=near.sum(),
                )
            )
        for method in "LQH":
            v = (
                roots[(roots.case == case) & (roots.method == method)]
                .copy()
                .sort_values("radius")
            )
            v["radius"] += mid
            v["edgeCensored"] = (
                np.minimum(v.radius - (x - delta / 4), y + delta / 4 - v.radius)
                < 1e-10
            )
            sw = switches[(switches.case == case) & (switches.method == method)]
            smooth = v[v.isolated & ~v.seam & v.generic]
            historical = history_match(q, v)
            strict = history_match(q, smooth)
            v["strict"] = v.radius.isin(strict.match)
            v["ambiguous"] = (v.radius <= edge) | v.seam | ~v.isolated
            v["extra"] = v.index.isin(smooth.index) & ~v.strict & ~v.ambiguous
            events_out.append(v)
            a, c = strict.match.iloc[:2].values
            inside = v.radius.between(a, c, inclusive="neither")
            flip = sw.flip & ((sw.r + mid).between(a, c))
            gap = (~p.native) & (p.hi > a) & (p.lo < c)
            both = a < c
            success = bool(
                both and not inside.any() and not flip.any() and not gap.any()
            )
            if success:
                ix = int(p[p.hi >= (a + c) / 2].iloc[0].face)
                # The post-inner sign must also hold between crossings.
                success = not sw[(sw.r + mid).between(a, c)].left.lt(0).any()
            val = dict(
                case=case,
                method=method,
                j=int(case[-1]),
                orientation=int(case[1]),
                phase=int(case[2]),
                geometric=historical.match.count(),
                strict=strict.match.count(),
                extra=v.extra.sum(),
                unknown=v.ambiguous.sum(),
                seams=v.seam.sum(),
                flips=sw.flip.sum(),
                gaps=(~p.native).sum(),
                pair=success,
                supported=all(row["full"] for row in support[-2:]),
                separation=c - a,
                errorSep=c - a - delta,
                parity="".join("+" if s > 0 else "-" for s in smooth.left),
                **fractions,
            )
            for f, true, pred in [("inner", x, a), ("outer", y, c)]:
                fine = truth[(truth.center - true).abs() < delta / 4]
                val.update(
                    {
                        f: pred,
                        f + "Err": pred - true,
                        f + "Norm": (pred - true) / delta,
                        f
                        + "Fine": (
                            pred - fine.center.iloc[0]
                            if len(fine) == 1
                            else np.nan
                        ),
                    }
                )
            data.append(val)
    df = pd.DataFrame(data)
    df["stable"] = False
    for _, g in df.groupby(["method", "orientation", "phase"]):
        last = g.sort_values("j").tail(3)
        drift = last[["inner", "outer"]].diff().abs()
        df.loc[last.index[-1], "stable"] = (
            last.pair.all() and (drift.iloc[1:] <= 0.1 * delta).all().all()
        )
        df.loc[last.index, "drift"] = drift.max(axis=1)
        df.loc[last.index, "sepDrift"] = last.separation.diff()
    table(R / "Cpairs.csv", df)
    table(R / "Cevents.csv", pd.concat(events_out))
    table(R / "Csupport.csv", support)
    print(
        df[df.j >= 3][
            ["case", "method", "strict", "extra", "pair", "stable", "native"]
        ].to_string(index=False)
    )


def weighted(err, w):
    if len(err) == 0:
        return [np.nan] * 4
    order = np.argsort(err)
    y = err[order]
    accum = np.cumsum(w[order])
    return [
        np.sqrt(np.average(err**2, weights=w)),
        y[np.searchsorted(accum, 0.5 * accum[-1])],
        y[np.searchsorted(accum, 0.95 * accum[-1])],
        y[-1],
    ]


def shift(err, slope):
    return -err / slope


def compare_profiles(role):
    out = checked(role)
    ref = csv(R / "Btruth.csv")
    med = csv(R / "Bsensitivity.csv")
    center = csv(R / "Bcentral.csv")
    br = csv(R / "Bbrackets.csv")
    anchor = csv(R / "anchor2.csv")
    x, y, delta, _ = constants()
    per = []
    stats = []
    moves = []
    paths = []
    bins = []
    for file in sorted(out.glob("*profile.csv")):
        for method, df in csv(file).groupby("method"):
            name = df.case.iloc[0]
            df = df.reset_index(drop=True)
            eq(df.r.values, ref.r.values)
            err = accuracy(df, ref)
            df["slope1"] = np.nan
            for step in (1, 2, 4):
                s = stencil(df.J.iloc[:769].values, step, delta / 512)
                face = df.face.iloc[:769]
                s[(face.shift(step) != face) | (face.shift(-step) != face)] = (
                    np.nan
                )
                df.loc[:768, f"slope{step}"] = s
            for step in [8, 4, 2, 1]:
                vec = getN(df)[:769:step]
                angles = e.angle(vec[:-1], vec[1:])
                paths.append(
                    dict(
                        case=name,
                        method=method,
                        step=step,
                        valid=np.isfinite(angles).sum(),
                        total=len(angles),
                        length=np.nansum(angles),
                    )
                )
            for col in err:
                df["error" + col] = err[col]
            df["distance"] = df.r - z.geometry(0.999).radius.iloc[3]
            per.append(df)
            if role == "C":
                pool = csv(R / "Cevents.csv")
                pool = pool[
                    (pool.case == name) & (pool.method == method) & pool.strict
                ]
            else:
                pool = csv(R / "Aroots.csv")
                pool = pool[
                    (pool.case == name)
                    & (pool.method == method)
                    & pool.strict.notna()
                ].copy()
                pool["radius"] = pool.strict
            for idx, j in enumerate([128, 640]):
                radius = ref.r[j]
                subset = pool[(pool.radius - radius).abs() < delta / 4]
                true = br[(br.center - radius).abs() < delta / 4]
                slope = center.slope1[j]
                pred = shift(err.signedJ[j], slope)
                move = (
                    subset.radius.iloc[0] - radius
                    if len(subset) == 1
                    else np.nan
                )
                stable = (
                    np.isfinite(slope)
                    and abs(slope) > 1e-8
                    and abs(center.slope2[j] / slope - 1) < 0.1
                )
                applicable = (
                    stable
                    and len(true) == 1
                    and abs(pred) < 0.1 * delta
                    and abs(move) < 0.1 * delta
                    and df.edge[j] > max(1e-8, abs(pred), abs(move))
                )
                moves.append(
                    dict(
                        case=name,
                        method=method,
                        r=radius,
                        slope=slope,
                        slope2=center.slope2[j],
                        stable=stable,
                        applicable=applicable,
                        proxy=pred if applicable else np.nan,
                        measured=move,
                        normalized=move / delta,
                        proxyNorm=pred / delta if applicable else np.nan,
                    )
                )
    combined = pd.concat(per, ignore_index=True)
    table(R / (role + "profiles.csv"), combined)
    table(R / (role + "moves.csv"), moves)
    table(R / (role + "paths.csv"), paths)
    for (method, t), g in combined.groupby(["method", "t"]):
        valid = g.groupby("r").errorJ.count() == g.case.nunique()
        refmask = ref[ref.t == t].usable.values
        for case, df in g.groupby("case"):
            w = np.ones(len(df))
            w[[0, -1]] = 0.5
            w /= w.sum()
            good = df.errorJ.notna().values
            masks = {"individual": good, "common": valid.values}
            if role == "C" and int(case[-1]) > 0:
                prev = g[g.case == case[:-1] + str(int(case[-1]) - 1)]
                masks["adjacent"] = good & prev.errorJ.notna().values
            for support, mask in masks.items():
                for key in [
                    "angle",
                    "T",
                    "J",
                    "x",
                    "y",
                    "r",
                    "t",
                    "scaledJ",
                    "ds2",
                ]:
                    vals = df["error" + key].values
                    rms, median, p95, peak = weighted(vals[mask], w[mask])
                    order = np.nan
                    if (
                        support == "adjacent"
                        and np.array_equal(good, prev.errorJ.notna().values)
                        and key in ["angle", "T", "J"]
                        and t == 0
                    ):
                        before = weighted(
                            prev["error" + key].values[mask], w[mask]
                        )[0]
                        floor = weighted(med[key].values, np.ones(len(med)))[0]
                        if min(rms, before) > floor:
                            order = np.log2(before / rms)
                    stats.append(
                        dict(
                            case=case,
                            method=method,
                            t=t,
                            field=key,
                            support=support,
                            rms=rms,
                            median=median,
                            p95=p95,
                            peak=peak,
                            order=order,
                            truth=w[refmask].sum(),
                            mass=w[mask].sum(),
                            lost=w[refmask].sum() - w[mask].sum(),
                            integralSq=np.sum(w[mask] * vals[mask] ** 2)
                            * 1.5
                            * delta,
                        )
                    )
            for axis, bounds in [
                ("distance", [-np.inf, 0, 0.25, 1, np.inf]),
                ("edge", [-np.inf, 1e-5, 0.01, 0.1, np.inf]),
                ("donor", [-np.inf, 1e-9, 0.01, 0.1, np.inf]),
            ]:
                for lo, hi in zip(bounds, bounds[1:]):
                    take = (df[axis].values / delta >= lo) & (
                        df[axis].values / delta < hi
                    )
                    mask = take & good
                    bins.append(
                        dict(
                            case=case,
                            method=method,
                            t=t,
                            axis=axis,
                            lo=lo,
                            hi=hi,
                            total=w[take].sum(),
                            mass=w[mask].sum(),
                            **{
                                k: weighted(
                                    df["error" + k].values[mask], w[mask]
                                )[0]
                                for k in ["angle", "T", "J"]
                            },
                        )
                    )
    table(R / (role + "metrics.csv"), stats)
    table(R / (role + "bins.csv"), bins)
    print(role, len(combined), z.v._peak_memory())


def main():
    task = sys.argv[1]
    with z.c.d.offline(), patch.object(h, "normalize", d.normalize):
        if task == "models":
            role = sys.argv[2]
            models(role)
            models(role, True)
        elif task == "auditA":
            auditA()
        elif task == "auditD":
            auditD()
        elif task == "auditB":
            B_truth()
            compare_profiles("A")
        elif task == "auditC":
            pair_score()
            compare_profiles("C")
        elif task == "plan":
            plan()
        elif task == "figures":
            figures()
        elif task == "seams":
            seam_audit()
        elif task == "diagnostics":
            diagnostics()
            conservation()
        elif task == "departures":
            departures(sys.argv[2])
        elif task == "profiles":
            plot_profiles(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
        elif task == "intervals":
            intervals()
        elif task == "references":
            references()
        elif task == "account":
            account()
        else:
            raise ValueError(task)
        print(task, z.v._peak_memory(), flush=True)


def account():
    rows = []
    positions = []
    hits = []
    for role in "ADEBC":
        bank = campaign(role, False, True)
        eq(bank.calls, 0)
        eq(
            len(list(bank.root.glob("*.reserved"))),
            len(list(bank.root.glob("*.receipt"))) + int(role == "C"),
        )
        if role == "C":
            lost = bank.root / "sites_0000.json"
            ids = np.asarray(json.loads(lost.read_text())["ids"])
            rows.append(
                dict(
                    role=role,
                    path=lost.name,
                    count=len(ids),
                    seconds=np.nan,
                    rate=np.nan,
                    tol=10,
                )
            )
            for row, p in zip(
                ids, b.h.positions(ids[:, 0].astype(int)) + ids[:, 2:]
            ):
                positions.append([role, bank.reg, 10, *row, *p])
        for file in sorted(bank.root.glob("*.npz")):
            manifest = json.loads(file.with_suffix(".json").read_text())
            rec = b.read(file.with_suffix(".receipt"))
            rows.append(
                dict(
                    role=role,
                    path=file.name,
                    count=rec["count"],
                    seconds=rec["seconds"],
                    rate=rec["count"] / rec["seconds"],
                    tol=manifest["tol"],
                )
            )
            ids = np.array(manifest["ids"])
            xy = b.h.positions(ids[:, 0].astype(int)) + ids[:, 2:]
            for row, p in zip(ids, xy):
                positions.append([role, bank.reg, manifest["tol"], *row, *p])
        assert (
            sum(r["count"] for r in rows if r["role"] == role)
            == bank.used
            <= CAP[role]
        )
        print(role, bank.used, CAP[role] - bank.used)
    df = pd.DataFrame(
        positions, columns="role region tol parent sid dx dy x y".split()
    )
    assert not df.duplicated(["role", "tol", "parent", "dx", "dy"]).any()
    for reg in [0, 2]:
        historic = set()
        for path in z.BC.glob(f"[TR]{reg}_*.npz"):
            with np.load(path) as fp:
                ids = fp["identity"]
            historic.update(
                map(tuple, b.h.positions(ids[:, 0].astype(int)) + ids[:, 2:])
            )
        for i, row in df[df.region == reg].iterrows():
            df.loc[i, "oldReference"] = int((row.x, row.y) in historic)
    df["uncertain"] = (df.role == "C") & (df.sid < 6200096)
    df["truth"] = df.role.isin(["B", "E"])
    cross = df.groupby(["region", "x", "y"]).truth.transform("nunique") > 1
    df["crossRole"] = cross
    table(R / "positions.csv", df)
    table(R / "ledger.csv", rows)
    tab = pd.DataFrame(rows).groupby("role")[["seconds", "count"]].sum()
    print(tab)
    print(df.groupby("role")[["oldReference", "crossRole"]].sum())
    for case in ("A", "D", "C"):
        checked(case)
        print(case, b.sha(R / (case + "cold") / "index"))


def diagnostics():
    ref = csv(R / "Btruth.csv")
    anchor = csv(R / "anchor2.csv")
    x, y, delta, r = constants()
    rows = []
    pairs = []
    for role in "AC":
        p = csv(R / (role + "profiles.csv"))
        for (case, method), g in p[p.t == 0].groupby(["case", "method"]):
            g = g.reset_index(drop=True)
            for j in range(2):
                k = [128, 640][j]
                tol = anchor.uncertainty.iloc[j]
                for i in [k - 64, k, k + 64]:
                    a = g.iloc[i]
                    rows.append(
                        dict(
                            case=case,
                            method=method,
                            site=j,
                            sample=i,
                            offset=(i - k) / 512,
                            r=a.r,
                            uncertainty=tol,
                            reference=ref.J[i],
                            predicted=a.J,
                            expectedSign=ref.parity[i],
                            sign=a.parity,
                            angle=a.errorangle,
                            T=a.errorT,
                            dr=a.errorr,
                            dt=a.errort,
                            s2=a.errords2,
                            edge=a.edge,
                            reason=a.reason,
                        )
                    )
            other = []
            if role == "C":
                if case[-1] != "0":
                    other.append(case[:-1] + str(int(case[-1]) - 1))
                other.extend(
                    k for k in p.case.unique() if k > case and k[-1] == case[-1]
                )
            elif case.startswith("C"):
                other.append("B" + case[1:])
            for name in other:
                u = p[
                    (p.t == 0) & (p.method == method) & (p.case == name)
                ].reset_index(drop=True)
                mask = (
                    u.J.notna() & g.J.notna() & ref.J.iloc[:769].notna()
                ).values
                w = np.ones(769)
                w[[0, -1]] = 0.5
                w /= 768
                for field in ["angle", "T", "J"]:
                    key = "error" + field
                    a = weighted(g[key].values[mask], w[mask])
                    b1 = weighted(u[key].values[mask], w[mask])
                    pairs.append(
                        dict(
                            case=case,
                            method=method,
                            other=name,
                            field=field,
                            mass=w[mask].sum(),
                            rms=a[0],
                            p95=a[2],
                            peak=a[3],
                            otherRMS=b1[0],
                            otherP95=b1[2],
                            otherPeak=b1[3],
                        )
                    )
    table(R / "flanks.csv", rows)
    table(R / "pairwise.csv", pairs)


def profile_plot(folder, name, df, ref, ev, pieces, donors):
    import matplotlib.pyplot as plt

    x, y, delta, _ = constants()
    s = (ref.r.values - x) / delta
    fig, ax = plt.subplots(
        12, 2, figsize=(15, 25), layout="constrained", sharex=True
    )
    cols = [
        ("n0", "nₓ"),
        ("n1", "nᵧ"),
        ("n2", "n_z"),
        ("errorangle", "angle (rad)"),
        ("J", "signed J"),
        ("s1", "σ₁"),
        ("s2", "σ₂"),
        ("ratio", "σ₂ / σ₁"),
        ("parity", "parity"),
        ("slope1", "dJ/dr"),
        ("errorT", "‖ΔT‖"),
        ("scaled", "scaled |ΔJ|"),
    ]
    for col, method in enumerate("QH"):
        g = df[df.method == method].reset_index(drop=True)
        g["scaled"] = g.errorscaledJ
        for j, (key, label) in enumerate(cols):
            a = ax[j, col]
            if key in ref:
                a.plot(s, ref[key], color="#162b43", lw=1.1, label="reference")
            if key == "slope1":
                a.plot(s, ref.slope4, color="#b07935", ls=":", lw=0.8)
            vals = g[key].to_numpy(dtype=float, copy=True)
            vals[np.r_[False, np.diff(g.face.values) != 0]] = np.nan
            a.plot(
                s,
                vals,
                color="#c5482b" if col else "#067b79",
                lw=1.15,
                label=method,
            )
            a.set_ylabel(label)
            if key in ["J", "slope1"]:
                a.set_yscale("symlog", linthresh=1)
            if key in ["errorangle", "s1", "s2", "ratio", "errorT", "scaled"]:
                a.set_yscale("log")
            for idx, row in csv(R / "anchor2.csv").iloc[:2].iterrows():
                u = row.uncertainty / delta
                a.axvspan(idx - u, idx + u, color="#9c88bc", alpha=0.18)
                a.axvline(idx, color="#756391", ls=":", lw=0.9)
            for bit in pieces.itertuples():
                l, r = (bit.lo - x) / delta, (bit.hi - x) / delta
                if not bit.native:
                    a.axvspan(l, r, color="#c5cbd1", alpha=0.45)
                a.axvline(l, lw=0.3, alpha=0.4, color="#516473")
            a.set_xlim(-0.25, 1.25)
            if j == 0:
                a.set_title(name + "    /    " + method)
                a.legend(ncol=2, fontsize=8)
                sec = a.secondary_xaxis(
                    "top",
                    functions=(
                        lambda u: u * delta + x,
                        lambda r: (r - x) / delta,
                    ),
                )
                sec.ticklabel_format(useOffset=False)
                sec.set_xlabel("r (px)")
            if j == 4:
                for flag, marker in [(True, "x"), (False, "o")]:
                    v = ev[(ev.method == method) & (ev.seam == flag)]
                    a.scatter(
                        (v.radius - x) / delta,
                        np.zeros(len(v)),
                        marker=marker,
                        s=16,
                        c="#a0254a",
                    )
            if j == 11:
                a.set_xlabel("(r − r₁) / Δ")
        ax[0, col].scatter(
            (donors.r - x) / delta,
            np.full(len(donors), 0.02),
            transform=ax[0, col].get_xaxis_transform(),
            marker="|",
            s=10,
            c="#585480",
        )
    fig.savefig(folder / (name + ".png"), dpi=120)
    plt.close(fig)
    fig, ax = plt.subplots(
        4, 3, figsize=(15, 10), layout="constrained", sharex=True
    )
    for j, axis in enumerate("xyrt"):
        for comp, color in zip(range(3), ["#273853", "#00816e", "#ad422b"]):
            key = f"T{axis}{comp}"
            ax[j, 0].plot(s, ref[key], c=color, lw=1)
            for method, ls in zip("QH", ["--", ":"]):
                g = df[df.method == method]
                vals = g[key].to_numpy(dtype=float, copy=True)
                vals[np.r_[False, np.diff(g.face.values) != 0]] = np.nan
                ax[j, 0].plot(s, vals, c=color, lw=0.9, ls=ls)
        ax[j, 0].set_ylabel("T" + axis + "   (rad/px)")
        ax[j, 0].set_yscale("symlog", linthresh=1)
        for k, key in enumerate(["error" + axis, "errorrel" + axis], 1):
            for method, color in zip("QH", ["#067b79", "#c5482b"]):
                g = df[df.method == method]
                vals = g[key].to_numpy(dtype=float, copy=True)
                vals[np.r_[False, np.diff(g.face.values) != 0]] = np.nan
                ax[j, k].plot(s, vals, c=color, lw=1, label=method)
            ax[j, k].set_yscale("log")
            ax[j, k].set_ylabel("absolute" if k == 1 else "relative to σ₁")
    for a in ax[-1]:
        a.set_xlabel("(r − r₁) / Δ")
    ax[0, 1].legend()
    fig.suptitle(
        name
        + "    ·    Cartesian components in navy, green and rust    ·    solid"
        " reference, dashed Q, dotted H"
    )
    fig.savefig(folder / (name + "T.png"), dpi=120)
    plt.close(fig)


def figures():
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    folder = R / "figures"
    folder.mkdir(exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.formatter.useoffset": False,
        }
    )
    x, y, delta, r = constants()
    v = csv(R / "Doffsets.csv")
    ds = csv(R / "Dscore.csv")
    fig, axes = plt.subplots(2, 3, figsize=(15, 8), layout="constrained")
    for row, method in enumerate("QH"):
        for pol, col in zip("GD", ["#00726c", "#c24b24"]):
            t = ds[(ds.method == method) & ds.case.str.startswith("B0" + pol)]
            for k, key in enumerate(["split", "relative"]):
                axes[row, k].loglog(t.width, t[key], "o-", color=col, label=pol)
                axes[row, k].set_xlabel("projected width (px)")
                axes[row, k].set_ylabel(
                    method
                    + "   /   "
                    + (
                        "root split (px)"
                        if not k
                        else "relative derivative jump"
                    )
                )
            axes[row, 1].axhline(1e-3, color="0.5", ls=":")
            for side, ls in [(-1, "--"), (1, "-")]:
                sub = v[
                    (v.case == "B0" + pol + "_1536")
                    & (v.side == side)
                    & (v.method == method)
                    & (v.t != 0)
                ].sort_values("t", key=abs)
                axes[row, 2].semilogx(
                    abs(sub.t),
                    sub.residual * 1e6,
                    "o",
                    ls=ls,
                    c=col,
                    label=pol + (" +" if side == 1 else " −"),
                )
        axes[row, 2].set_xlabel("|t| (px)")
        axes[row, 2].set_ylabel("residual (millionths of px)")
        for a in axes[row]:
            a.legend()
            a.grid(alpha=0.17)
    fig.suptitle(
        "Region I    /    Refining the mesh and approaching the seam at fixed K"
        " = 1,536"
    )
    fig.savefig(folder / "seam.png", dpi=160)
    plt.close(fig)
    ref = csv(R / "Bcentral.csv")
    context = z.read_grid(2).query("k==3 and radius>=15.08 and radius<=15.1")
    fig, axes = plt.subplots(
        3, 1, figsize=(13, 7), sharex=True, layout="constrained"
    )
    for panel, key in zip(axes, ["x", "screen", "s2"]):
        panel.scatter(context.radius, context[key], s=5, c="#203953")
        panel.axvspan(x - delta / 4, y + delta / 4, alpha=0.15, color="#14766b")
        for radius in csv(R / "anchor2.csv").radius:
            panel.axvline(radius, lw=0.8, c="#bc4c30")
        if key != "x":
            panel.set_yscale("symlog", linthresh=1)
        panel.set_ylabel(dict(x="nₓ", screen="screen J", s2="angular σ₂")[key])
    axes[-1].set_xlabel("Region III radius (px)")
    fig.savefig(folder / "context.png", dpi=155)
    plt.close(fig)
    vertices = csv(R / "Cmodel/vertices.csv")
    for seq in ["00", "01", "10", "11"]:
        fig, axes = plt.subplots(3, 2, figsize=(14, 9), layout="constrained")
        for level, panel in enumerate(axes.ravel()):
            name = "M" + seq + str(level)
            a = vertices[vertices.case == name]
            diag = csv(R / f"Cmodel/{name}faces.csv")
            pos = np.c_[(a.r - x) / delta, a.t / delta]
            tri = diag[["v0", "v1", "v2"]].values
            pc = PolyCollection(
                pos[tri],
                array=np.ma.masked_where(
                    diag.reason != "native",
                    np.log10(np.maximum(diag.extent, 1e-5)),
                ),
                cmap="viridis",
                edgecolors="#535966",
                linewidths=0.35,
                clim=(-1, 2),
            )
            panel.add_collection(pc)
            for reason, col in [
                ("conflict", "#252743"),
                ("chart", "#dc774f"),
                ("control", "#ac487e"),
                ("mixed", "#c7c9d0"),
                ("capture", "#878e9a"),
            ]:
                panel.add_collection(
                    PolyCollection(
                        pos[tri[diag.reason == reason]],
                        color=col,
                        linewidths=0.3,
                        edgecolors="white",
                    )
                )
            panel.scatter(
                *pos.T, s=3, c=np.where(a.usable, "#0b1e29", "#9d3440")
            )
            panel.plot(
                [-0.25, 1.25, 1.25, -0.25, -0.25],
                np.array([-1, -1, 1, 1, -1]) / 64,
                c="cyan",
                lw=0.9,
            )
            panel.axvline(0, c="white", ls=":")
            panel.axvline(1, c="white", ls=":")
            panel.set_title(f"Δ / {2**level}     ·     {len(a)} donors")
            panel.set_xlabel("(r − r₁) / Δ")
            panel.set_ylabel("t / Δ")
        fig.colorbar(
            pc, ax=axes.ravel().tolist(), label="log₁₀ tangent travel (rad)"
        )
        fig.suptitle(
            f"Mesh {seq}    ·    Orange chart exclusion, purple control"
            " exclusion, gray mixed or captured, navy unavailable"
        )
        fig.savefig(folder / f"mesh{seq}.png", dpi=150)
        plt.close(fig)
    pairs = csv(R / "Cpairs.csv")
    metric = csv(R / "Cmetrics.csv")
    for method in "QH":
        fig, axes = plt.subplots(2, 3, figsize=(14, 7), layout="constrained")
        for seq in ["00", "01", "10", "11"]:
            t = pairs[
                (pairs.method == method) & pairs.case.str.startswith("M" + seq)
            ].sort_values("j")
            for a, key in zip(axes[0], ["strict", "extra", "native"]):
                a.plot(t.j, t[key], "o-", label=seq)
                a.set_ylabel(key)
            for a, key in zip(axes[1], ["angle", "T", "J"]):
                data = metric[
                    (metric.method == method)
                    & (metric.t == 0)
                    & (metric.field == key)
                    & (metric.support == "individual")
                ].set_index("case")
                a.semilogy(t.j, data.loc[t.case, "rms"], "o-", label=seq)
                a.set_ylabel("RMS " + key)
        for a in axes.ravel():
            a.set_xlabel("j   (h = Δ / 2ʲ)")
            a.grid(alpha=0.15)
        axes[0, 0].legend(ncol=2)
        fig.suptitle(
            method
            + "    /    Resolution by orientation and phase on available"
            " support"
        )
        fig.savefig(folder / (method + "levels.png"), dpi=155)
        plt.close(fig)


def plot_profiles(role, part, parts):
    import matplotlib.pyplot as plt

    folder = R / "figures"
    folder.mkdir(exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.formatter.useoffset": False,
        }
    )
    x, y, delta, _ = constants()
    ref = csv(R / "Bcentral.csv")
    vertices = csv(R / "Cmodel/vertices.csv") if role == "C" else None
    if role in "AC":
        models = csv(R / (role + "profiles.csv"))
        ev = csv(R / (role + "events.csv"))
        for index, (case, data) in enumerate(
            models[models.t == 0].groupby("case")
        ):
            if index % parts != part:
                continue
            if role == "C":
                bits = csv(R / "Cmodel/pieces.csv")
                pieces = bits[bits.case == case].copy()
                pieces[["lo", "hi"]] += (x + y) / 2
                donors = vertices[vertices.case == case]
            else:
                folder0 = U if case.startswith("B") else R / "Amodel"
                pieces = csv(folder0 / case / "pieces.csv")
                pieces = pieces[
                    (pieces.hi > x - delta / 4) & (pieces.lo < y + delta / 4)
                ]
                donors = csv(R / "Amodel/donors.csv")
                donors = donors[
                    (donors.case == "B" + case[1:])
                    & (donors.t.abs() <= delta / 8)
                ]
            profile_plot(
                folder, case, data, ref, ev[ev.case == case], pieces, donors
            )
            print(case, z.v._peak_memory(), flush=True)


def precise_null(m, ir, face, p, step):
    # Extend the polynomial at edges and use symmetric stencils inside.
    mp = h.mp
    with mp.workdps(48):
        x = m["x"][face]
        mat = mp.matrix([[float(a), float(b), 1.0] for a, b in x]).T ** -1
        _, J, _ = h.evaluate(m, ir, face, p)
        u = np.linalg.svd(J)[2][-1]

        def area(t):
            lam = mat * mp.matrix(
                [mp.mpf(p[j]) + t * mp.mpf(u[j]) for j in range(2)] + [1]
            )
            F = mp.matrix(3, 3)
            for l, ids in enumerate(h.powers(ir)):
                k = len(set(h.permutations(ids)))
                val = k * mp.fprod(lam[i] for i in ids)
                dx = [
                    k
                    * sum(
                        mat[i, col]
                        * mp.fprod(lam[q] for j, q in enumerate(ids) if j != a)
                        for a, i in enumerate(ids)
                    )
                    for col in range(2)
                ]
                for j, c in enumerate(m[h.ARMS[ir - 1]][face, l]):
                    for col, v in enumerate([val, *dx]):
                        F[j, col] += float(c) * v
            return mp.det(F) / mp.norm(F[:, 0]) ** 3

        def diff(dt):
            return abs((area(dt) - area(-dt)) / (2 * dt))

        a = diff(mp.mpf(step))
        b = diff(mp.mpf(step) / 4)
        return float(b), float(abs(a - b))


def seam_audit():
    bank = campaign("D", False, True)
    obj = read_plan()
    r = constants()[3]
    data = csv(R / "Doffsets.csv")
    ds = csv(R / "Dscore.csv")
    out = []
    for case, source in D_cases():
        a = (
            compact(bank, source, obj[source])
            if case.startswith("C") and case.endswith("1536")
            else old(source)
        )
        sub = data[
            (data.case == case) & (data.t.abs() <= 1e-7) & data.face.notna()
        ]
        a["tri"] = a["tri"][sub.face.values.astype(int)]
        a["xy"] = a["xy"] - screen(0, [[r, 0]])[0]
        m, _ = d.geometry(a)
        for i, row in enumerate(sub.itertuples()):
            pt = np.array([row.radius - r, row.t])
            step = min(1e-6, row.edge / 4) if row.edge > 1e-13 else 1e-6
            rate, error = precise_null(
                m, h.ARMS.index(row.method) + 1, i, pt, step
            )
            out.append(
                dict(
                    case=case,
                    method=row.method,
                    t=row.t,
                    side=row.side,
                    double=row.generic,
                    step=step,
                    rate=rate,
                    error=error,
                    passed=row.s1 > 1e-10
                    and row.s2 < 1e-6 * row.s1
                    and rate > max(1e-8, 10 * error),
                )
            )
    table(R / "Dnull.csv", out)
    limits = pd.DataFrame(out)
    for i, row in ds.iterrows():
        subset = data[
            (data.case == row.case)
            & (data.method == row.method)
            & (data.t.abs() <= 1e-7)
        ]
        ranks = limits[
            (limits.case == row.case) & (limits.method == row.method)
        ]
        center = subset[subset.t == 0]
        residuals = np.stack(
            [
                subset[subset.side == side]
                .sort_values("t", key=abs)
                .residual.values
                for side in [-1, 1]
            ],
            axis=1,
        )
        history = []
        ok = (
            subset.valid.all()
            and center.follow.fillna(False).all()
            and center.seam.fillna(False).all()
            and not center.vertex.fillna(True).any()
            and not center.sameFace.fillna(True).any()
        )
        if row.case.endswith("1536"):
            prefix = row.case[:3]
            seq = [
                (
                    "B" + prefix[1:]
                    if row.case.startswith("C") and k == 512
                    else prefix
                )
                + "_"
                + str(k)
                for k in [512, 1024, 1536]
            ]
            tr = (
                ds[(ds.method == row.method) & ds.case.isin(seq)]
                .set_index("case")
                .loc[seq]
            )
            history = tr.relative.tolist()
            ok = ok and tr.branch.all()
        ds.loc[i, "mpPass"] = len(ranks) == 6 and ranks.passed.all()
        for label, factor in [
            ("locationDerivative", 1.0),
            ("halfLimit", 0.5),
            ("doubleLimit", 2.0),
        ]:
            ds.loc[i, label] = (
                "interior"
                if row.full
                else seam_test(
                    residuals,
                    row.limit,
                    row.jump,
                    row.relative,
                    history,
                    row.referenceError,
                    ok,
                    factor,
                )
            )
    table(R / "Dsecondary.csv", ds)
    print(
        ds[ds.case.str.endswith("1536")][
            ["case", "method", "primary", "mpPass", "locationDerivative"]
        ]
    )


def departures(role):
    """Compare incident donor jets and interior samples with fine profiles."""
    points = csv(R / (role + "profiles.csv"))
    central = csv(R / "Bcentral.csv")
    truth = csv(R / "Bbrackets.csv")
    sites = csv(R / "anchor2.csv").iloc[:2]
    x, y, delta, _ = constants()
    rows = []
    moves = []
    if role == "A":
        donors = csv(R / "Amodel/donors.csv")
    else:
        donors = csv(R / "Cmodel/vertices.csv")
    for (case, method), g in points[points.t == 0].groupby(["case", "method"]):
        q = g.reset_index(drop=True)
        if role == "A":
            key = "B" + case[1:]
            tri = old(key)["tri"]
            data = donors[donors.case == key].set_index("id")
        else:
            key = case
            tri = np.asarray(read_plan()[case]["tri"])
            data = donors[donors.case == key].reset_index(drop=True)
        for j, k in enumerate([128, 640]):
            a = q.iloc[k]
            v = data.loc[tri[int(a.face)]]
            where = q.face == a.face
            valid = where & q.J.notna() & central.J.notna()
            native = valid.sum()
            travel = e.angle(
                getN(central)[where][1:], getN(central)[where][:-1]
            ).sum()
            item = dict(
                case=case,
                method=method,
                site=j,
                face=a.face,
                ids=list(v.index),
                count=where.sum(),
                native=native,
                reason=a.reason,
                edge=a.edge,
                donor=a.donor,
                travel=travel,
                trueJ=central.J[k],
                predJ=a.J,
                trueS1=central.s1[k],
                trueS2=central.s2[k],
                predS2=a.s2,
                angle=a.errorangle,
                T=a.errorT,
                dr=a.errorr,
                dt=a.errort,
                scaledJ=a.errorscaledJ,
                wrong=((q.parity * central.parity < 0) & valid).sum(),
                badOutsideEnvelope=(
                    (q.parity * central.parity < 0)
                    & valid
                    & ((q.r - a.r).abs() > sites.uncertainty[j])
                ).sum(),
            )
            if role == "A":
                for field in ["dJ", "dT", "angle", "ds2"]:
                    item["maxDonor" + field] = v[field].max()
            rows.append(item)
    for v in csv(R / (role + "moves.csv")).itertuples():
        fine = truth[truth.ok & ((truth.center - v.r).abs() < delta / 4)]
        g = points[
            (points.case == v.case)
            & (points.method == v.method)
            & (points.t == 0)
        ]
        a = g.iloc[np.argmin(abs(g.r.values - v.r))]
        offset = fine.center.iloc[0] - v.r if len(fine) == 1 else np.nan
        applicable = (
            v.applicable
            and abs(offset) < a.edge
            and abs(v.measured - offset) < 0.1 * delta
        )
        moves.append(
            dict(
                case=v.case,
                method=v.method,
                r=v.r,
                refOffset=offset,
                applicable=applicable,
                predicted=v.proxy if applicable else np.nan,
                predictedNorm=v.proxyNorm if applicable else np.nan,
                measured=v.measured - offset,
                measuredNorm=(v.measured - offset) / delta,
            )
        )
    table(R / (role + "cells.csv"), rows)
    table(R / (role + "fineMoves.csv"), moves)


def conservation():
    a = csv(R / "Aevents.csv")
    for r in csv(R / "Acounts.csv").itertuples():
        if r.method not in "QH":
            continue
        s = a[(a.case == r.case) & (a.method == r.method) & a.smooth]
        eq(s.match.count(), r.strict)
        eq((s.classification == "extra").sum(), r.smoothExtra)
        eq(r.strict + r.miss, 4)
    c = csv(R / "Cevents.csv")
    for r in csv(R / "Cpairs.csv").itertuples():
        s = c[(c.case == r.case) & (c.method == r.method)]
        eq(s.strict.sum(), r.strict)
        eq(s.extra.sum(), r.extra)
        eq(s.seam.sum(), r.seams)
        close(
            sum(
                getattr(r, f)
                for f in (
                    "native chart control mixed capture conflict invalid"
                ).split()
            ),
            1,
            atol=1.0e-9,
        )
    print("event recount passed")


def references():
    bank = campaign("B", False, True)
    grid = profile()
    truth0 = csv(R / "Bcentral.csv")
    x, y, delta, _ = constants()
    bounds = csv(R / "Bbrackets.csv")
    fine = []
    for row in bounds.itertuples():
        if not row.ok:
            continue
        rt = np.c_[
            row.center + delta * np.array([-4, -2, -1, 1, 2, 4]) / 65536,
            np.zeros(6),
        ]
        if (11, tuple(z.encode(screen(2, rt))[0])) not in bank.rows:
            continue
        val = truth(bank, rt, 11)
        pairs = brackets(
            rt, dict(reliable=val.parity.notna().values, J=val.J.values)
        )
        for l, t, r, s in pairs:
            fine.append(
                dict(
                    tight=row.center,
                    l=l,
                    r=r,
                    left=s,
                    ultraMinimum=val.s2.min(),
                    shiftLo=l - row.center,
                    shiftHi=r - row.center,
                )
            )
        table(R / f"Bcheck{row.Index}.csv", val)
    table(R / "Bcheck.csv", fine)
    ordinary = csv(R / "Bordinary.csv")
    rows = []
    for v in ordinary.itertuples():
        q = (v.radius - x) / delta * 512 + 128
        j = int(np.floor(q))
        if j < 0 or j >= 768:
            continue
        jt = truth0.J[j] + (q - j) * (truth0.J[j + 1] - truth0.J[j])
        rows.append(
            dict(
                r=v.radius,
                setting=v.setting,
                near=abs(q - round(q)) * delta / 512,
                fd=v.fd,
                archive=v.screen,
                ordinary=v.det3,
                interpolated=jt,
                relative=(jt - v.screen) / abs(v.screen),
                same=v.det3 * jt > 0,
            )
        )
    table(R / "Bcompare.csv", rows)
    for t in np.unique(grid[:, 1]):
        f = csv(R / "Btruth.csv")
        f = f[f.t == t]
        print(
            t,
            len(f),
            f.usable.sum(),
            f.parity.count(),
            (f.parity * f.parity.shift() < 0).sum(),
        )
    print(fine)


def intervals():
    pairs = csv(R / "Cpairs.csv")
    vertices = csv(R / "Cmodel/vertices.csv")
    pieces = csv(R / "Cmodel/pieces.csv")
    events0 = csv(R / "Cevents.csv")
    truth0 = csv(R / "Bcentral.csv")
    p = csv(R / "Cprofiles.csv")
    rows = []
    x, y, delta, _ = constants()
    for r in pairs.itertuples():
        f = csv(R / "Cmodel" / (r.case + "faces.csv"))
        ids = pieces[pieces.case == r.case].face
        f = f.loc[ids]
        accept = f[f.reason == "native"]
        v = vertices[vertices.case == r.case]
        g = p[
            (p.case == r.case) & (p.method == r.method) & (p.t == 0)
        ].reset_index(drop=True)
        s = events0[(events0.case == r.case) & (events0.method == r.method)]
        adj = e.angle(getN(truth0)[1:], getN(truth0)[:-1])
        path = np.r_[0.0, np.cumsum(adj)]
        peak = max(np.ptp(path[q.index]) for _, q in g.groupby("face"))
        flags = 0
        for position, sign in [(x, -1), (y, 1)]:
            flags += int(
                (
                    (s.radius - position).abs().lt(delta / 4)
                    & (s.left == sign)
                    & s.seam
                ).any()
            )
        for label, mask in [
            ("all", g.r.notna()),
            ("vertex", g.donor < 1e-12),
            ("interior", g.edge > 1e-8),
            ("nonvertex", g.donor >= 1e-12),
        ]:
            valid = mask & g.J.notna() & truth0.J.notna()
            w = np.ones(len(g))
            w[[0, -1]] = 0.5
            w /= 768
            rows.append(
                dict(
                    case=r.case,
                    method=r.method,
                    support=label,
                    nominal=2.0 ** (-r.j),
                    extent=accept.extent.max(),
                    angle=accept.change.max(),
                    peakPath=peak,
                    count=mask.sum(),
                    mass=w[valid].sum(),
                    lost=w[mask & ~valid].sum(),
                    wrong=w[valid & (truth0.parity * g.parity < 0)].sum(),
                    seamCandidates=flags,
                    supportedPair=r.pair and r.supported,
                    both=r.strict == 2,
                    **{
                        k: weighted(g["error" + k].values[valid], w[valid])[0]
                        for k in ["T", "J", "scaledJ"]
                    },
                    angularRMS=weighted(g.errorangle.values[valid], w[valid])[
                        0
                    ],
                )
            )
    table(R / "Cintervals.csv", rows)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Specify a BeamPair stage. See VALIDATION_7A5D2B.md.")
    if sys.argv[1] == "controls":
        with z.c.d.offline(), patch.object(h, "normalize", d.normalize):
            controls()
    elif sys.argv[1] == "trace":
        if "--live" in sys.argv:
            raise SystemExit(
                "Use the locked driver and binding for live integrations."
            )
        with z.c.d.offline():
            for role in sys.argv[2]:
                campaign(role, False, "--resume" in sys.argv)
    else:
        main()
