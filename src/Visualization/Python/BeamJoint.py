# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Fixed-geometry paired beam convergence study."""

import json
import os
import sys
import time
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamPair as p

R = p.R
N = Path("out/critical7a5d2c/run1")
h, z, b, d, e = p.h, p.z, p.b, p.d, p.e
table, seal, csv, norm = p.table, p.seal, p.csv, p.norm
TOLS = (6, 8, 10, 11, 12)
CASES = tuple(f"M{o}1{j}" for o in range(2) for j in range(6))


def key(row):
    return tuple(row[[0, 2, 3]])


def coords(ids):
    return b.h.positions(ids[:, 0].astype(int)) + ids[:, 2:]


def archive(role):
    root = R / ("donors/C" if role == "D" else "truth/B")
    result = {}
    for f in sorted(root.glob("*.npz")):
        info = json.loads(f.with_suffix(".json").read_text())
        eq(info["role"], "C" if role == "D" else "B")
        a = h.load(f)
        eq(a["identity"], info["ids"])
        b.receipt(f, len(a["identity"]), b.sha(f.with_suffix(".json")))
        for j, row in enumerate(a["identity"]):
            result[info["tol"], key(row)] = (row, info["solver"], a, j)
    return result


def record(out):
    files = {
        str(f.relative_to(out)): b.sha(f)
        for f in sorted(out.rglob("*"))
        if f.is_file() and f.name != "index"
    }
    seal(out / "index", files)
    return b.sha(out / "index")


def control():
    eq((N / "verify.exit").read_text().strip(), "0")
    out = N / "control"
    out.mkdir(exist_ok=True)
    with p.guard():
        bank = p.campaign("C", False, True)
        folder = out / "Cmodel"
        folder.mkdir(exist_ok=True)
        p.C_models(folder, bank)
        eq(record(folder), b.sha(R / "Cmodel/index"))
    for name in ("plan", "anchor0.csv", "anchor2.csv", "Bbrackets.csv"):
        d.atomic(out / name, (R / name).read_bytes())
    (out / "Ccold").mkdir(exist_ok=True)
    d.atomic(out / "Ccold/index", (folder / "index").read_bytes())
    with patch.object(p, "R", out):
        p.pair_score()
    for name in ("Cpairs.csv", "Cevents.csv", "Csupport.csv"):
        eq(b.sha(out / name), b.sha(R / name))
    ev = csv(out / "Cevents.csv")
    counts = []
    for v in csv(out / "Cpairs.csv").itertuples():
        if v.method == "H" and v.case in ("M113", "M114", "M115", "M015"):
            counts.append(
                len(
                    ev[
                        (ev.case == v.case)
                        & (ev.method == "H")
                        & ev.extra
                        & ev.radius.between(v.inner, v.outer)
                    ]
                )
            )
    eq(sorted(counts), [14, 27, 39, 54])
    print(counts)
    obj = p.read_plan()
    hist = archive("D")
    lost = np.array(
        json.loads((R / "donors/C/sites_0000.json").read_text())["ids"]
    )
    launches = []
    sent = []
    for case in CASES:
        rec = obj[case]
        ids = np.array([hist[10, tuple(k)][0] for k in rec["key"]])
        eq(coords(ids), p.screen(2, rec["rt"]))
        assert not set(map(tuple, coords(ids))) & set(map(tuple, coords(lost)))
        launches.extend(ids)
        rt = np.array(rec["rt"])
        x, y, delta, _ = p.constants()
        for t in [-0.2, 0.5, 1.2]:
            sent.append(ids[norm(rt - [x + t * delta, 0], axis=1).argmin()])
    refs = archive("R")
    grid = p.profile()
    base = np.array(
        [refs[10, tuple(k)][0] for k in z.encode(p.screen(2, grid))]
    )
    eq(coords(base), p.screen(2, grid))
    mid = grid[:768].copy()
    mid[:, 0] = (grid[:768, 0] + grid[1:769, 0]) / 2
    matrix = dict(
        D=p.unique(launches),
        R=base,
        mid=mid,
        SD=p.unique(sent),
        SR=base[[0, 128, 384, 640, 768, 854, 1087]],
        cases=CASES,
        tols=TOLS,
    )
    print(len(launches), len(matrix["D"]), len(matrix["SD"]))
    assert len(matrix["D"]) * 5 <= 10240
    seal(N / "schedule", matrix)
    print(z.v._peak_memory())


CAP = {"D": 10240, "R": 8448}


def limits(role, spent, n):
    if n <= 0 or spent + n > CAP[role]:
        raise ValueError("budget")
    return CAP[role] - spent


def verify_lock():
    for line in (N / "lock").read_text().splitlines():
        sha, file = line.split(maxsplit=1)
        eq(b.sha(file), sha)
    return b.sha(N / "lock")


def take(a, j):
    return {k: v[j] for k, v in a.items()}


class Store:
    def __init__(self, role, live=False):
        self.role = role
        self.hist = archive(role)
        self.root = N / role
        self.root.mkdir(exist_ok=True)
        self.lock = verify_lock()
        self.live = live
        self.used = self.new = 0
        self.rows = {}
        self.solver = {}
        self.log = []
        self.reuse = False

    def request(self, tag, t, ids):
        ids = np.asarray(ids, float)
        if t not in self.solver:
            if self.live:
                solver, beam = z.binding(0.999, 10.0**-t, 2000)[:2]
                seal(self.root / f"solver{t}", solver)
            else:
                solver = json.loads((self.root / f"solver{t}").read_text())
                beam = None
            self.solver[t] = (solver, beam)
        solver, beam = self.solver[t]
        todo = {}
        hits = 0
        for row in ids:
            k = t, key(row)
            if k in self.rows or k in todo:
                continue
            if self.reuse and k in self.hist and solver == self.hist[k][1]:
                old, _, a, j = self.hist[k]
                if self.role == "D":
                    eq(row, old)
                self.rows[k] = take(a, j)
                hits += 1
            else:
                todo[k] = row
        start = time.monotonic()
        pending = list(todo.values())
        for j in range(0, len(todo), 96):
            f = self.root / f"{t}_{tag}_{j:04}.npz"
            enc = np.asarray(pending[j : j + 96])
            n = len(enc)
            cap = limits(self.role, self.used, n)
            proof = seal(
                f.with_suffix(".json"),
                dict(
                    lock=self.lock,
                    role=self.role,
                    ids=enc,
                    solver=solver,
                    t=t,
                    before=self.used,
                ),
            )
            if z.d.x.pending(f, "--resume" in sys.argv):
                if not self.live:
                    raise ValueError("missing results")
                eq(
                    self.used,
                    sum(
                        json.loads(s.read_text())[0]
                        for s in self.root.glob("*.reserved")
                    ),
                )
                b.reserve(f, n, cap, proof)
                now = time.monotonic()
                data, meta = beam.trace(
                    batch=z.r.STUDY_BATCH,
                    ray_indices=enc[:, 0].astype(np.uint64),
                    sample_ids=enc[:, 1].astype(np.uint64),
                    pixel_offsets=np.ascontiguousarray(enc[:, 2:]),
                )
                z.r.check_rows(data, meta, enc, solver)
                z.write(f, identity=enc, **data)
                b.publish(f, n, now)
                self.new += n
                print(
                    self.role,
                    t,
                    tag,
                    j + n,
                    len(todo),
                    "estimate remaining seconds",
                    round((time.monotonic() - now) * (len(todo) - j - n) / n),
                    z.v._peak_memory(),
                    flush=True,
                )
            b.receipt(f, n, proof)
            a = h.load(f)
            eq(a["identity"], enc)
            self.used += n
            for i, row in enumerate(enc):
                self.rows[t, key(row)] = take(a, i)
        self.log.append(
            dict(
                tag=tag,
                t=t,
                logical=len(ids),
                hit=hits,
                new=len(todo),
                cache=len(ids) - hits - len(todo),
                spent=self.used,
            )
        )
        data = p.arrays([self.rows[t, key(r)] for r in ids])
        a = p.metrics(data)
        return a

    def sample(self, tag, t, rt, offset):
        keys = z.encode(p.screen(2, rt))
        return self.request(
            tag,
            t,
            np.c_[
                keys[:, 0], 8000000 + offset + np.arange(len(keys)), keys[:, 1:]
            ],
        )

    def sentinel(self, ids):
        self.request("check", 10, ids)
        rows = []
        for row in np.array(ids):
            k = 10, key(row)
            old, solver, a, j = self.hist[k]
            eq(old, row)
            eq(solver, self.solver[10][0])
            prior = take(a, j)
            new = self.rows[k]
            diff = {
                name: np.array_equal(prior[name], new[name], equal_nan=True)
                for name in prior
            }
            rows.append(dict(sid=row[1], same=all(diff.values()), **diff))
        table(self.root / "sentinel.csv", rows)
        self.reuse = all(r["same"] for r in rows)
        print(self.role, "reuse", self.reuse, flush=True)


def reference(s, t, schedule):
    rt = p.profile()
    vals = s.request("base", t, schedule["R"])
    fine = p.truth_frame(rt, vals, 2)
    table(s.root / f"profile{t}.csv", fine)
    if t in (11, 12):
        mid = np.array(schedule["mid"])[:: 4 if t == 11 else 1]
        table(
            s.root / f"mid{t}.csv",
            p.truth_frame(mid, s.sample("mid", t, mid, 0), 2),
        )
    s.before = s.used
    q = p.brackets(rt[:769], vals)
    x, y, delta, _ = p.constants()
    q = np.array(
        sorted(
            q,
            key=lambda r: (min(abs(r[0] - x), abs(r[0] - y)) > delta / 4, r[0]),
        )
    ).reshape(-1, 4)
    for step in range(16):
        ix = np.flatnonzero(
            (q[:, 2] - q[:, 0] > delta / 65536) & np.isfinite(q[:, 3])
        )[: 342 - (s.used - s.before)]
        if not len(ix):
            break
        middle = (q[ix, 2] + q[ix, 0]) / 2
        data = s.sample(
            f"bis{step}",
            t,
            np.c_[middle, np.zeros(len(ix))],
            10000 + step * 1000,
        )
        for j, k in enumerate(ix):
            if not data["reliable"][j]:
                q[k, 3] = np.nan
            else:
                q[k, 0 if np.sign(data["J"][j]) == q[k, 3] else 2] = middle[j]
    table(
        s.root / f"roots{t}.csv",
        pd.DataFrame(q, columns=["lo", "t", "hi", "left"]).assign(
            center=(q[:, 0] + q[:, 2]) / 2, half=(q[:, 2] - q[:, 0]) / 2
        ),
    )


def run(live):
    cfg = json.loads((N / "schedule").read_text())
    for role in "DR":
        s = Store(role, live)
        s.sentinel(cfg["S" + role])
        for t in [10, 6, 8, 11, 12]:
            now = time.monotonic()
            if role == "D":
                a = s.request("base", t, cfg["D"])
                eq(a["identity"], cfg["D"])
                target = s.root / f"rows{t}.npz"
                if not target.exists():
                    z.write(target, **a)
                for k, v in h.load(target).items():
                    eq(v, a[k])
                seal(s.root / f"rows{t}.seal", b.sha(target))
            else:
                reference(s, t, cfg)
            table(s.root / f"log{t}.csv", s.log)
            print(
                role,
                t,
                "charged",
                s.used,
                "live",
                s.new,
                "elapsed",
                time.monotonic() - now,
                z.v._peak_memory(),
                flush=True,
            )
        eq(len(set(a for a, _ in s.solver.values())), 5)
        eq(
            len(list(s.root.glob("*.reserved"))),
            len(list(s.root.glob("*.receipt"))),
        )
        if not live:
            eq(s.new, 0)


def folder(t):
    return N / f"tol{t}"


def grid():
    plan = p.read_plan()
    return {case: plan[case] for case in CASES}


def load_bank(t):
    f = N / f"D/rows{t}.npz"
    eq(b.sha(f), json.loads(f.with_suffix(".seal").read_text()))
    a = h.load(f)
    cfg = json.loads((N / "schedule").read_text())
    eq(a["identity"], cfg["D"])
    # BeamPair indexes its single in-memory donor column by 10.
    return SimpleNamespace(
        role="C",
        rows={
            (10, key(row)): take(a, j) for j, row in enumerate(a["identity"])
        },
    )


def models(t):
    out = folder(t)
    out.mkdir(exist_ok=True)
    original = grid()
    seal(out / "plan", original)
    for k in ("anchor2.csv", "anchor0.csv"):
        d.atomic(out / k, (R / k).read_bytes())
    with (
        p.guard(),
        patch.object(p, "truth", side_effect=AssertionError),
        patch.object(p, "truth_frame", side_effect=AssertionError),
        patch.object(p, "read_plan", return_value=original),
    ):
        hashes = []
        for tag in ("Cmodel", "Ccold"):
            dest = out / tag
            dest.mkdir(exist_ok=True)
            p.C_models(dest, load_bank(t))
            hashes.append(record(dest))
        eq(*hashes)
    if t == 10:
        for case in CASES:
            for suffix in ("faces", "profile"):
                file = case + suffix + ".csv"
                eq(b.sha(out / "Cmodel" / file), b.sha(R / "Cmodel" / file))
    print(t, hashes[0], z.v._peak_memory(), flush=True)


def score(t):
    out = folder(t)
    d.atomic(out / "Bbrackets.csv", (R / "Bbrackets.csv").read_bytes())
    with patch.object(p, "R", out):
        p.pair_score()
    if t == 10:
        for name in ("Cpairs.csv", "Cevents.csv", "Csupport.csv"):
            old = csv(R / name)
            eq(
                csv(out / name).to_csv(index=False),
                old[old.case.isin(CASES)].to_csv(index=False),
            )


def residual(n, T, edge):
    return n[:, 1] - n[:, 0] - 0.5 * np.einsum("ijk,ik->ij", T.sum(1), edge)


def edges(t):
    bank = load_bank(t)
    items = []
    rows = []
    nodes = []
    for case, rec in grid().items():
        a, m, diag, v, err = p.regular(bank, rec)
        tri = a["tri"]
        xy = a["xy"]
        points = coords(v["identity"])
        center = np.array(rec["rt"])
        x, y, delta, _ = p.constants()
        step = delta / 2 ** int(case[-1])
        # Incident faces on the central cut, including vertices on it.
        cut = set(p.line(m, -0.75 * delta, 0.75 * delta, 0, 1).face)
        incidence = {}
        for j, f in enumerate(tri):
            for i in range(3):
                edge = tuple(sorted([f[i], f[(i + 1) % 3]]))
                incidence.setdefault(edge, []).append(j)
        ids = np.asarray(list(incidence))
        i, j = ids.T
        vec = points[j] - points[i]
        length = norm(vec, axis=1)
        ok = v["usable"][ids].all(1)
        A = v["n"][ids].copy()
        B = v["t"][ids].copy()
        A[~ok] = np.nan
        B[~ok] = np.nan
        change = residual(A, B, vec)
        size = norm(change, axis=1)
        extent = norm(np.einsum("eijk,ek->eij", B, vec), axis=2).max(1)
        c = center[ids].mean(1)
        radial = abs(vec @ p.directions(2)[0]) / length
        hit = np.array(
            [len(cut.intersection(fs)) > 0 for fs in incidence.values()]
        )
        accepted = np.array([sum(m["ok"][fs]) for fs in incidence.values()])
        sign = v["J"][i] * v["J"][j]
        sign[~v["reliable"][ids].all(1)] = np.nan
        result = pd.DataFrame(
            dict(
                case=case,
                tol=t,
                i=i,
                j=j,
                sid1=v["identity"][i, 1],
                sid2=v["identity"][j, 1],
                incidence=list(map(len, incidence.values())),
                accepted=accepted,
                cut=hit,
                diagonal=length > step * 1.2,
                length=length,
                dx=vec[:, 0],
                dy=vec[:, 1],
                angle=np.arccos(np.clip(radial, 0, 1)),
                r=c[:, 0],
                t=c[:, 1],
                u=(c[:, 0] - x) / delta,
                v=c[:, 1] / delta,
                usable=ok,
                signProduct=np.sign(sign),
                extent=extent,
                angular=e.angle(A[:, 0], A[:, 1]),
                variation=norm(B[:, 0] - B[:, 1], axis=(1, 2)),
                R=size,
                rate=size / length,
                cubic=size / length**3,
            )
        )
        for q in range(3):
            result["b" + str(q)] = change[:, q]
        items.append(result)
        data = p.vectors(v["n"], v["t"])
        data.loc[~v["usable"], :] = np.nan
        nodes.append(
            data.assign(
                case=case,
                tol=t,
                id=np.arange(len(xy)),
                parent=v["identity"][:, 0],
                sid=v["identity"][:, 1],
                x=points[:, 0],
                y=points[:, 1],
                r=center[:, 0],
                t=center[:, 1],
                usable=v["usable"],
                status=v["status"],
                label=v["label"],
                reliable=v["reliable"],
                time=v["time"],
            )
        )
        ix = np.flatnonzero(m["ok"])
        for ir in [1, 2, 3]:
            if not len(ix):
                continue
            for k in range(3):
                pt = xy[tri[ix, k]]
                n, T, J = h.evaluate(m, ir, ix, pt)
                index = tri[ix, k]
                area = np.einsum(
                    "ij,ij->i", n, np.cross(T[:, :, 0], T[:, :, 1])
                )
                close(
                    (area - J) / np.maximum(1, norm(T, axis=(1, 2)) ** 2),
                    0,
                    atol=1.0e-11,
                )
                rows.append(
                    pd.DataFrame(
                        dict(
                            case=case,
                            tol=t,
                            method=h.ARMS[ir - 1],
                            face=ix,
                            vertex=index,
                            angle=e.angle(n, v["n"][index]),
                            matrix=norm(T - a["t"][index], axis=(1, 2)),
                            area=abs(J - v["J"][index]),
                        )
                    )
                )
    for name, data in [("edges", items), ("donors", nodes), ("nodal", rows)]:
        table(folder(t) / (name + ".csv"), pd.concat(data))


def build(t):
    models(t)
    with p.guard():
        edges(t)
    score(t)


def bounds():
    x, y, delta, _ = p.constants()
    return x, y, delta, (x + y) / 2


def cut_parts(lo, hi, events):
    knots = np.unique(np.r_[lo, events[(events > lo) & (events < hi)], hi])
    return list(zip(knots[:-1], knots[1:]))


def sign_parts(t):
    root = folder(t)
    bank = load_bank(t)
    x, y, delta, mid = bounds()
    bits = csv(root / "Cmodel/pieces.csv")
    ev = csv(root / "Cevents.csv")
    segments = []
    audit = []
    for case, rec in grid().items():
        _, m, _, _, _ = p.regular(bank, rec)
        bb = bits[bits.case == case]
        for ir, method in enumerate("LQH", 1):
            g = ev[(ev.case == case) & (ev.method == method)]
            for v in bb.itertuples():
                group = g[g.face == v.face]
                z0 = v.lo + mid
                z1 = v.hi + mid
                for l, r in cut_parts(z0, z1, group.radius.values):
                    segments.append(
                        dict(
                            case=case,
                            tol=t,
                            method=method,
                            face=v.face,
                            lo=l,
                            hi=r,
                            reason=v.reason,
                            native=v.native,
                            valid=v.native
                            and not (group.status == "flat").any(),
                        )
                    )
            for v in g.itertuples():
                pt = np.array([v.radius - mid, 0.0])
                step = v.step
                offsets = np.vstack([np.eye(2), -np.eye(2)])
                n, T, J = h.evaluate(m, ir, v.face, pt + step * offsets)
                rate, err = p.precise_null(m, ir, v.face, pt, step)
                audit.append(
                    dict(
                        case=case,
                        tol=t,
                        method=method,
                        face=v.face,
                        r=v.radius,
                        step=step,
                        right=J[0],
                        left=J[2],
                        above=J[1],
                        below=J[3],
                        mpRate=rate,
                        mpDelta=err,
                        mpResidual=v.mp,
                        interior=not v.seam,
                        strict=v.strict,
                    )
                )
            rows = [
                s
                for s in segments
                if s["case"] == case and s["method"] == method and s["valid"]
            ]
            if not rows:
                continue
            ii = np.array([s["face"] for s in rows])
            points = np.array(
                [
                    s["lo"]
                    + (s["hi"] - s["lo"]) * np.array([0.15, 0.5, 0.85])
                    - mid
                    for s in rows
                ]
            )
            _, T, J = h.evaluate(
                m,
                ir,
                np.repeat(ii, 3),
                np.c_[points.ravel(), np.zeros(points.size)],
            )
            signs = np.where(
                abs(J) > 128 * np.finfo(float).eps * norm(T, axis=(1, 2)) ** 2,
                np.sign(J),
                np.nan,
            ).reshape(-1, 3)
            for row, a in zip(rows, signs):
                row["sign"] = a[1] if np.all(a == a[1]) else np.nan
    table(root / "segments.csv", segments)
    table(root / "probes.csv", audit)


def area_stats(m, ir, face, l, r):
    # For J=P/Q^(3/2) use stationary numerator 2P'Q-3PQ'.
    from numpy.polynomial import Chebyshev as Cheb

    q = np.cos(np.pi * np.arange(8) / 7)
    pts = np.c_[l + (q + 1) * (r - l) / 2, np.zeros(8)]
    f, j = h.raw(ir, m["LQH"[ir - 1]][face], *h.basis(m["x"][face], pts))
    P = Cheb.fit(q, h.dot(f, np.cross(j[..., 0], j[..., 1])), 7, domain=[-1, 1])
    Q = Cheb.fit(q, h.dot(f, f), 6, domain=[-1, 1])
    roots = (2 * P.deriv() * Q - 3 * P * Q.deriv()).roots()
    candidates = roots.real[(abs(roots.imag) < 1e-6) & (abs(roots.real) < 1)]

    def values(t):
        _, T, J = h.evaluate(
            m, ir, face, np.c_[l + (t + 1) * (r - l) / 2, np.zeros(len(t))]
        )
        sv = np.linalg.svd(T, compute_uv=False)
        return np.stack(
            [
                abs(J),
                abs(J) / np.maximum(1e-14, sv[:, 0]) ** 2,
                norm(T[:, :, 0], axis=1),
            ]
        )

    vals = values(np.r_[-1, 1, candidates, q])
    previous = None
    for degree in (16, 32, 64, 128):
        nodes, weights = gauss(degree)
        v = values(nodes)
        integral = (r - l) / 2 * (v @ weights)
        if previous is not None:
            diff = abs(previous - integral)
            if np.all(diff < 1e-14 + 1.0e-8 * integral):
                break
        previous = integral
    return dict(
        peak=max(vals[0].max(), v[0].max()),
        integral=integral[0],
        scaledIntegral=integral[1],
        travel=integral[2],
        nodes=degree,
        deltaIntegral=diff[0],
    )


gauss = lru_cache(None)(np.polynomial.legendre.leggauss)


def reference_parts(t):
    g = csv(N / f"R/profile{t}.csv").iloc[:769]
    br = csv(N / f"R/roots{t}.csv")
    parts = []
    for i in range(768):
        l, r = g.r[i : i + 2].values
        a, c = g.parity[i : i + 2].values
        if a == c:
            parts.append((l, r, a))
        elif not np.isfinite(a * c):
            parts.append((l, r, np.nan))
        else:
            k = br[br.center.between(l, r)]
            if len(k) != 1 or not np.isfinite(k.left.iloc[0]):
                parts.append((l, r, np.nan))
            else:
                v = k.iloc[0]
                parts.extend([(l, v.lo, a), (v.lo, v.hi, np.nan), (v.hi, r, c)])
    result = []
    for l, r, a in parts:
        if result and a == result[-1][2]:
            result[-1] = (result[-1][0], r, a)
        elif r > l:
            result.append((l, r, a))
    return result


def merge_wrong(parts):
    runs = []
    for l, r in parts:
        if runs and runs[-1][1] == l:
            runs[-1] = (runs[-1][0], r)
        else:
            runs.append((l, r))
    return runs


def domains(t):
    root = folder(t)
    bank = load_bank(t)
    x, y, delta, mid = bounds()
    seg = csv(root / "segments.csv")
    switches = csv(root / "Cmodel/switches.csv")
    ev = csv(root / "Cevents.csv")
    scores = csv(root / "Cpairs.csv")
    bits = csv(root / "Cmodel/pieces.csv")
    rows = []
    runs = []
    atoms = []
    for case, rec in grid().items():
        _, m, _, _, _ = p.regular(bank, rec)
        bb = bits[bits.case == case].copy()
        bb[["lo", "hi"]] += mid
        for ir, method in enumerate("LQH", 1):
            u = seg[(seg.case == case) & (seg.method == method)]
            v = scores[(scores.case == case) & (scores.method == method)].iloc[
                0
            ]
            g = ev[(ev.case == case) & (ev.method == method)]
            sw = switches[(switches.case == case) & (switches.method == method)]
            cache = {}
            for ref in (12, 11):
                target = reference_parts(ref)
                for name, L, H in [
                    ("I", x - delta / 4, y + delta / 4),
                    ("fixed", x, y),
                    ("between", v.inner, v.outer),
                ]:
                    if not L < H:
                        continue
                    meta = dict(
                        case=case, method=method, tol=t, ref=ref, domain=name
                    )
                    good = 0
                    wrong = []
                    width = H - L
                    for bit in u.itertuples():
                        if not np.isfinite(bit.sign):
                            continue
                        for lo, hi, s in target:
                            l = max(lo, L, bit.lo)
                            r = min(hi, H, bit.hi)
                            if r <= l or not np.isfinite(s):
                                continue
                            good += r - l
                            if s == bit.sign:
                                continue
                            k = bit.face, l, r
                            if k not in cache:
                                cache[k] = area_stats(
                                    m, ir, bit.face, l - mid, r - mid
                                )
                            stats = cache[k]
                            atoms.append(
                                dict(
                                    **meta,
                                    lo=l,
                                    hi=r,
                                    face=bit.face,
                                    sign=bit.sign,
                                    **stats,
                                )
                            )
                            wrong.append((l, r, stats))
                    groups = merge_wrong([(l, r) for l, r, _ in wrong])
                    for start, end in groups:
                        vals = [
                            a for l, r, a in wrong if l >= start and r <= end
                        ]
                        runs.append(
                            dict(
                                **meta,
                                lo=start,
                                hi=end,
                                width=end - start,
                                peak=max(a["peak"] for a in vals),
                                **{
                                    k: sum(a[k] for a in vals)
                                    for k in (
                                        "integral",
                                        "scaledIntegral",
                                        "travel",
                                    )
                                },
                            )
                        )
                    length = sum(r - l for l, r, _ in wrong)
                    assert length <= good + 1e-13 and good <= width + 1.0e-13
                    active = bb[(bb.lo < H) & (bb.hi > L)]
                    sub = g[g.radius.between(L, H, inclusive="neither")]
                    count = (
                        sw.flip
                        & (sw.r + mid).between(L, H, inclusive="neither")
                    ).sum()
                    native = np.minimum(active.hi, H) - np.maximum(active.lo, L)
                    rows.append(
                        dict(
                            **meta,
                            lo=L,
                            hi=H,
                            native=native[active.native].sum() / width,
                            cells=active.native.sum(),
                            gaps=(~active.native).sum(),
                            extras=sub.extra.sum(),
                            unknownEvents=sub.ambiguous.sum(),
                            seams=sub.seam.sum(),
                            flips=count,
                            support=good / width,
                            unknown=max(0, 1 - good / width),
                            length=length,
                            lower=length / width,
                            upper=min(1, 1 + (length - good) / width),
                            conditional=length / good if good else np.nan,
                            excursions=len(groups),
                            perCell=(
                                len(groups) / active.native.sum()
                                if active.native.any()
                                else np.nan
                            ),
                            longest=max(
                                (r - l for l, r in groups),
                                default=0 if good else np.nan,
                            ),
                            peak=max(
                                (a["peak"] for l, r, a in wrong),
                                default=0 if good else np.nan,
                            ),
                            **{
                                k: (
                                    sum(a[k] for l, r, a in wrong)
                                    if good
                                    else np.nan
                                )
                                for k in (
                                    "integral",
                                    "scaledIntegral",
                                    "travel",
                                )
                            },
                        )
                    )
                    if name == "between":
                        assert not v.pair and (
                            count or len(sub) or not active.native.all()
                        )
    table(root / "domains.csv", rows)
    table(root / "excursions.csv", runs)
    table(root / "atoms.csv", atoms)
    print(t, len(rows), len(atoms), z.v._peak_memory(), flush=True)


def fields(g):
    t = p.getT(g)
    return dict(
        n=p.getN(g),
        T=t,
        Tx=t[:, :, 0],
        Ty=t[:, :, 1],
        Tr=t @ p.directions(2)[0],
        Tt=t @ p.directions(2)[1],
        J=g.J.values[:, None],
        s2=g.s2.values[:, None],
    )


def mag(x):
    return norm(x.reshape(len(x), -1), axis=1)


def products(a, b):
    return (a * b).reshape(len(a), -1).sum(1)


def squares(a, b):
    return np.stack(
        [
            products(a, a),
            products(b, b),
            2 * products(a, b),
            products(a + b, a + b),
        ],
        axis=1,
    )


def decompose(a, b, c):
    v = squares(a - b, b - c)
    total = products(a - c, a - c)
    scale = np.maximum(1, v[:, 0] + v[:, 1] + total)
    check = (v[:, :3].sum(1) - total) / scale
    close(
        check[np.isfinite(total) & np.isfinite(b.reshape(len(b), -1)).all(1)],
        0,
        atol=5e-14,
    )
    v[:, 3] = total
    return v


def weak(T):
    good = np.isfinite(T).all((1, 2))
    W = np.full_like(T, np.nan)
    u, s, v = np.linalg.svd(T[good], full_matrices=False)
    use = (s[:, 1] > 1e-12 * s[:, 0]) & ((s[:, 0] - s[:, 1]) > 1e-10 * s[:, 0])
    # The dyad is invariant under a simultaneous SVD sign reversal.
    W[np.flatnonzero(good)[use]] = u[use, :, 1, None] * v[use, None, 1, :]
    return W


def errors(g, ref):
    m, r = fields(g), fields(ref)
    diff = m["T"] - r["T"]
    vals = {k: mag(m[k] - r[k]) for k in r}
    vals.update(
        angle=e.angle(m["n"], r["n"]),
        scaledJ=vals["J"] / np.maximum(1.0e-14, ref.s1.values) ** 2,
        weakSigned=products(diff, weak(r["T"])),
        wrong=np.where(
            (g.parity * ref.parity).isna(),
            np.nan,
            (g.parity * ref.parity < 0).astype(float),
        ),
    )
    vals["weak"] = abs(vals["weakSigned"])
    return vals


def weights(count):
    w = np.ones(count) / (count - 1)
    w[[0, -1]] *= 0.5
    return w


def intersect(*masks):
    return np.logical_and.reduce(masks)


def stats(v, w, mask):
    m = mask & np.isfinite(v)
    return p.weighted(v[m], w[m])


def refdata(t):
    return csv(N / f"R/profile{t}.csv")


def modeldata(t, case, method):
    data = csv(folder(t) / f"Cmodel/{case}profile.csv")
    return data[data.method == method].reset_index(drop=True)


def points(case, method):
    ref = {t: refdata(t) for t in TOLS}
    mdl = {t: modeldata(t, case, method) for t in TOLS}
    x, y, delta, mid = bounds()
    saved = []
    contrib = []
    loss = []
    contrast = []
    for star in (12, 11):
        for t in TOLS:
            g = mdl[t]
            for t0 in (ref[t], ref[star], mdl[star]):
                eq(g.r.values, t0.r.values)
                eq(g.t.values, t0.t.values)
            meta = dict(case=case, method=method, tol=t, ref=star)
            A, B, C, D = map(fields, [g, ref[t], mdl[star], ref[star]])
            df = g.assign(
                tol=t,
                ref=star,
                truth=ref[star].parity,
                sameTol=ref[t].parity,
                referenceSky=ref[star].usable,
            )
            ev = errors(g, ref[star])
            dat = {**{"err" + k: v for k, v in ev.items()}}
            for mode, E in [("direct", B), ("donor", C)]:
                for k in A:
                    cols = decompose(A[k], E[k], D[k])
                    for i, tag in enumerate(
                        ("first", "second", "cross", "total")
                    ):
                        dat[mode + k + tag] = cols[:, i]
            df = pd.concat([df, pd.DataFrame(dat)], axis=1)
            saved.append(df)
            for sl in (slice(0, 769), slice(769, 962), slice(962, None)):
                gg = df.iloc[sl]
                w = weights(len(gg))
                native = gg.J.notna().values
                valid = gg.referenceSky.values
                ok = native & valid
                allmask = intersect(
                    *[
                        (mdl[j].J.notna() & ref[j].usable).values[sl]
                        for j in TOLS
                    ]
                )
                paired = (
                    ok
                    & mdl[star].J.notna().values[sl]
                    & ref[t].usable.values[sl]
                )
                for label, mask in [
                    ("available", ok),
                    ("paired", paired),
                    ("five", allmask),
                    ("offVertex", ok & (gg.donor.values > 1e-12)),
                ]:
                    m = dict(
                        **meta,
                        slice=gg.t.iloc[0],
                        support=label,
                        native=w[native].sum(),
                        valid=w[valid].sum(),
                        mass=w[mask].sum(),
                        lost=1 - w[mask].sum(),
                        count=mask.sum(),
                    )
                    reliable = mask & np.isfinite(gg.errwrong.values)
                    wrong = w[reliable & (gg.errwrong.values == 1)].sum()
                    rp = w[reliable].sum()
                    m.update(
                        reliable=rp,
                        uncertain=w[mask & ~reliable].sum(),
                        wrongLower=wrong,
                        wrongUpper=1 - rp + wrong,
                        wrongConditional=wrong / rp if rp else np.nan,
                    )
                    for k, v in ev.items():
                        vals = v[sl]
                        rms, median, p95, peak = stats(vals, w, mask)
                        loss.append(
                            dict(
                                **m,
                                field=k,
                                measured=w[mask & np.isfinite(vals)].sum(),
                                rms=rms,
                                median=median,
                                p95=p95,
                                peak=peak,
                            )
                        )
                    if label != "paired":
                        continue
                    for mode in ("direct", "donor"):
                        for k in A:
                            sums = {
                                tag: (
                                    np.average(
                                        gg[mode + k + tag].values[mask],
                                        weights=w[mask],
                                    )
                                    if mask.any()
                                    else np.nan
                                )
                                for tag in ("first", "second", "cross", "total")
                            }
                            contrib.append(
                                dict(**m, mode=mode, field=k, **sums)
                            )
    dest = N / "points"
    dest.mkdir(exist_ok=True)
    table(dest / (case + method + ".csv"), pd.concat(saved))
    return loss, contrib


def compare(case, method, star):
    # Compare tolerance pairs, adjacent levels and four-way changes.
    rows = []

    def entry(c, t):
        a = modeldata(t, c, method).iloc[:769]
        return a, errors(a, refdata(star).iloc[:769])

    data = {
        (c, t): entry(c, t)
        for c in (case, case[:-1] + str(int(case[-1]) - 1))[
            : 1 + int(case[-1] != "0")
        ]
        for t in TOLS
    }
    w = weights(769)
    floor = errors(refdata(11).iloc[:769], refdata(12).iloc[:769])
    for i, t in enumerate(TOLS):
        fine = (case, t)
        groups = [("tol", [fine, (case, u)]) for u in TOLS[i + 1 :]]
        if case[-1] != "0":
            coarse = (case[:-1] + str(int(case[-1]) - 1), t)
            groups.append(("mesh", [coarse, fine]))
            if i < 4:
                u = TOLS[i + 1]
                groups.append(
                    ("interaction", [coarse, fine, (coarse[0], u), (case, u)])
                )
        for mode, keys in groups:
            for k in (
                "angle",
                "T",
                "J",
                "weak",
                "scaledJ",
                "wrong",
                "Tx",
                "Ty",
                "Tr",
                "Tt",
                "s2",
            ):
                values = [data[key][1][k] for key in keys]
                masks = [np.isfinite(a) for a in values]
                common = intersect(*masks)

                def value(a):
                    return (
                        (
                            np.average(a[common], weights=w[common])
                            if k == "wrong"
                            else np.sqrt(
                                np.average(a[common] ** 2, weights=w[common])
                            )
                        )
                        if common.any()
                        else np.nan
                    )

                losses = list(map(value, values))
                base = value(floor[k])
                same = all(np.array_equal(mask, common) for mask in masks)
                order = np.nan
                if (
                    mode == "mesh"
                    and same
                    and min(losses) > base
                    and k != "wrong"
                ):
                    order = np.log2(losses[0] / losses[1])
                record0 = dict(
                    case=case,
                    method=method,
                    tol=t,
                    other=keys[-1][1],
                    ratio=10 ** (keys[-1][1] - t),
                    mode=mode,
                    ref=star,
                    field=k,
                    mass=w[common].sum(),
                    count=common.sum(),
                    same=same,
                    floor=base,
                    order=order,
                    change=losses[1] - losses[0],
                    gained=w[masks[1] & ~masks[0]].sum(),
                    lost=w[masks[0] & ~masks[1]].sum(),
                )
                for j, (a, key0) in enumerate(zip(losses, keys)):
                    record0[f"E{j}"] = a
                    record0[f"native{j}"] = w[data[key0][0].J.notna()].sum()
                    record0[f"valid{j}"] = w[masks[j]].sum()
                    record0[f"p95_{j}"], record0[f"peak{j}"] = stats(
                        values[j], w, common
                    )[2:]
                if mode == "interaction":
                    record0["interaction"] = (
                        losses[1] - losses[0] - losses[3] + losses[2]
                    )
                    record0["coverage"] = (
                        record0["native1"]
                        - record0["native0"]
                        - record0["native3"]
                        + record0["native2"]
                    )
                rows.append(record0)
    return rows


def contrasts():
    loss = []
    splits = []
    comparisons = []
    for case in CASES:
        for method in "LQH":
            a, b1 = points(case, method)
            loss.extend(a)
            splits.extend(b1)
            for star in (11, 12):
                comparisons.extend(compare(case, method, star))
        print(case, z.v._peak_memory(), flush=True)
    table(N / "metrics.csv", loss)
    table(N / "closure.csv", splits)
    table(N / "paired.csv", comparisons)


def edge_change(n, T, vec):
    dn = n[:, 1] - n[:, 0]
    dt = 0.5 * np.einsum("ijk,ik->ij", T.sum(1), vec)
    total = dn - dt
    denom = mag(dn) * mag(dt)
    scales = mag(dn) + mag(dt)
    return total, dict(
        direction=mag(dn),
        slope=mag(dt),
        change=mag(total),
        alignment=products(dn, dt) / np.where(denom > 0, denom, np.nan),
        fraction=mag(total) / np.where(scales > 0, scales, np.nan),
    )


def edge_analysis():
    changes = []
    donors = []
    summary = []
    binned = []
    boundary = z.geometry(0.999).radius.iloc[3]
    delta = p.constants()[2]
    E = {t: csv(folder(t) / "edges.csv") for t in TOLS}
    D = {t: csv(folder(t) / "donors.csv") for t in TOLS}
    for i, t in enumerate(TOLS):
        for u in TOLS[i + 1 :]:
            f, g = D[t], D[u]
            eq(f.sid.values, g.sid.values)
            eq(f[["x", "y"]].values, g[["x", "y"]].values)
            err = errors(f, g)
            donors.append(
                pd.DataFrame(err).assign(
                    case=f.case,
                    tol=t,
                    other=u,
                    sid=f.sid,
                    common=f.usable & g.usable,
                    outcome=f.status != g.status,
                    usableChange=f.usable != g.usable,
                )
            )
            data = E[t].copy()
            other = E[u]
            eq(data[["sid1", "sid2"]].values, other[["sid1", "sid2"]].values)
            ix = (
                pd.Index(f.sid)
                .get_indexer(data[["sid1", "sid2"]].values.ravel())
                .reshape(-1, 2)
            )
            assert ix.min() >= 0
            n = (p.getN(f) - p.getN(g))[ix]
            T = (p.getT(f) - p.getT(g))[ix]
            diff, stats0 = edge_change(n, T, data[["dx", "dy"]].values)
            actual = (
                data[["b0", "b1", "b2"]] - other[["b0", "b1", "b2"]]
            ).values
            error = mag(diff - actual)
            denom = 1 + data.R + other.R + data.extent + other.extent
            good = data.usable & other.usable
            close(error[good] / denom[good], 0, atol=1e-12)
            changes.append(
                data.assign(
                    other=u,
                    otherR=other.R,
                    otherAccepted=other.accepted,
                    **stats0,
                    closure=error,
                    differential=stats0["direction"] / data.length,
                    meanT=mag(T) / np.sqrt(2),
                    common=good,
                )
            )
        for name, df in E[t].groupby("case"):
            for key, sel in dict(
                all=df.usable,
                cut=df.cut,
                halo=~df.cut,
                eligible=df.accepted > 0,
                excluded=df.accepted == 0,
                opposite=df.signProduct < 0,
                side=~df.diagonal,
                diagonal=df.diagonal,
            ).items():
                if key == "all":
                    sel = np.ones(len(df), bool)
                for col in (
                    "R",
                    "rate",
                    "cubic",
                    "variation",
                    "angular",
                    "extent",
                ):
                    a = df.loc[sel & df.usable, col].values
                    summary.append(
                        dict(
                            case=name,
                            tol=t,
                            scope=key,
                            field=col,
                            total=sel.sum(),
                            valid=len(a),
                            rms=np.sqrt(np.mean(a * a)) if len(a) else np.nan,
                            median=np.median(a) if len(a) else np.nan,
                            p95=np.quantile(a, 0.95) if len(a) else np.nan,
                            peak=max(a, default=np.nan),
                        )
                    )
    table(N / "changes.csv", pd.concat(donors))
    table(N / "edgeStats.csv", summary)
    g = pd.concat(changes, ignore_index=True)
    g["distance"] = (g.r - boundary) / delta
    table(N / "edgeChanges.csv", g)
    g = g[g.other == 12].copy()
    g["zone"] = np.floor(g.distance * 4)
    g["directionBin"] = np.round(np.degrees(g.angle), 3)
    g["deformation"] = np.digitize(g.extent, [0.1, 0.5, 1.0, np.pi])
    keys = ["case", "tol", "zone", "directionBin", "diagonal", "deformation"]
    sub = g[g.common & g.cut & (g.accepted > 0) & (g.otherAccepted > 0)]
    frame = (
        sub.groupby(keys)[
            [
                "length",
                "R",
                "rate",
                "cubic",
                "otherR",
                "differential",
                "meanT",
                "variation",
                "angular",
                "fraction",
            ]
        ]
        .median()
        .reset_index()
    )
    frame["count"] = sub.groupby(keys).size().values
    frame["order"] = np.nan
    for _, a in frame.groupby([frame.case.str[:3], *keys[1:]]):
        if len(a) < 2:
            continue
        a = a.sort_values("case")
        smooth = (
            (a.deformation <= 1)
            & (a["count"] >= 2)
            & (a.R > abs(a.R - a.otherR))
        )
        ok = (
            smooth
            & smooth.shift(fill_value=False)
            & (a.case.str[-1].astype(int).diff() == 1)
        )
        slope = -np.log(a.R / a.R.shift()) / np.log(a.length.shift() / a.length)
        frame.loc[a[ok].index, "order"] = slope[ok]
    table(N / "edgeBins.csv", frame)


def reference_checks():
    delta = p.constants()[2]
    diffs = []
    travel = []
    roots = []
    stencils = []
    signs = []
    old = csv(R / "Bbrackets.csv")
    for i, t in enumerate(TOLS):
        g = refdata(t)
        for u in TOLS[i + 1 :]:
            ref = refdata(u)
            diffs.append(
                pd.DataFrame(errors(g, ref)).assign(
                    r=g.r, t=g.t, tol=t, other=u, valid=g.usable & ref.usable
                )
            )
        root = csv(N / f"R/roots{t}.csv")
        for a in root.itertuples():
            j = int(np.argmin(abs(old.center.values - a.center)))
            anchors = csv(R / "anchor2.csv")
            roots.append(
                dict(
                    tol=t,
                    site=j,
                    center=a.center,
                    half=a.half,
                    left=a.left,
                    old=a.center - old.center[j],
                    shift=a.center - anchors.radius[j],
                    envelope=anchors.uncertainty[j],
                )
            )
        center = g.iloc[:769].copy()
        for factor in ([1, 2] if t == 12 else [1]):
            q = center
            if factor == 2:
                q = (
                    pd.concat([center, csv(N / "R/mid12.csv")])
                    .sort_values("r")
                    .reset_index(drop=True)
                )
            for step in (1, 2, 4, 8, 16, 32, 64):
                n = p.getN(q)
                angle = e.angle(n[:-step:step], n[step::step])
                tr = p.getT(q) @ p.directions(2)[0]
                fd = p.stencil(n, step, delta / (512 * factor))
                err = mag(fd - tr)
                for j in range(0, len(q), factor):
                    stencils.append(
                        dict(
                            tol=t,
                            factor=factor,
                            step=step,
                            r=q.r[j],
                            absolute=err[j],
                            scaled=err[j] / max(q.s1[j], 1.0e-14),
                        )
                    )
                travel.append(
                    dict(
                        tol=t,
                        factor=factor,
                        step=step,
                        count=len(angle),
                        valid=np.isfinite(angle).sum(),
                        path=np.nansum(angle),
                        maxStep=np.nanmax(angle),
                        medianFD=np.nanmedian(err / q.s1),
                        p95FD=np.nanquantile(err / q.s1, 0.95),
                        flips=(q.parity * q.parity.shift() < 0).sum(),
                    )
                )
        off = (p.getN(g.iloc[962:]) - p.getN(g.iloc[769:962])) / (delta / 32)
        tt = p.getT(center)[::4] @ p.directions(2)[1]
        signs.append(
            pd.DataFrame(
                dict(
                    tol=t,
                    r=center.r.values[::4],
                    error=mag(off - tt),
                    scaled=mag(off - tt) / center.s1.values[::4],
                )
            )
        )
    a = csv(N / "R/mid11.csv")
    c = csv(N / "R/mid12.csv").iloc[::4].reset_index(drop=True)
    eq(a.r.values, c.r.values)
    table(N / "midpoint.csv", pd.DataFrame(errors(a, c)).assign(r=a.r))
    for name, rows in dict(
        sensitivity=pd.concat(diffs),
        travel=travel,
        brackets=roots,
        radial=stencils,
        transverse=pd.concat(signs),
    ).items():
        table(N / (name + ".csv"), rows)


def precision():
    """Rebuild control points from the same binary64 input jets."""
    mp = h.mp
    rows = []
    with mp.workdps(48):
        for t in TOLS:
            bank = load_bank(t)
            for case, rec in grid().items():
                a, m, diag, v, _ = p.regular(bank, rec)
                ix = np.flatnonzero(m["ok"])
                if not len(ix):
                    continue
                pos = m["x"][ix].mean(axis=1)
                for ir in (2, 3):
                    n, T, J = h.evaluate(m, ir, ix, pos)
                    sv = np.linalg.svd(T, compute_uv=False)
                    for k in np.unique(
                        [
                            np.argmin(sv[:, 1] / sv[:, 0]),
                            np.argmax(diag.extent.values[ix]),
                        ]
                    ):
                        face = ix[k]
                        ids = a["tri"][face]
                        V = mp.matrix(
                            [[float(r), float(s), 1] for r, s in a["xy"][ids]]
                        ).T
                        inv = V**-1
                        dirs = [mp.matrix(row.tolist()) for row in v["n"][ids]]
                        W = [
                            mp.matrix(row.tolist())
                            * mp.matrix(p.directions(2).T.tolist())
                            for row in v["t"][ids]
                        ]

                        def control(i, j):
                            return (dirs[i] + dirs[j]) / 2 + (W[i] - W[j]) * (
                                V[:2, j] - V[:2, i]
                            ) / 4

                        def func(x, y):
                            lam = inv * mp.matrix([x, y, 1])
                            f = sum(
                                (dirs[i] * lam[i] ** ir for i in range(3)),
                                mp.matrix(3, 1),
                            )
                            for i, j in ((0, 1), (1, 2), (2, 0)):
                                if ir == 2:
                                    f += control(i, j) * (2 * lam[i] * lam[j])
                                else:
                                    for q, r in [(i, j), (j, i)]:
                                        f += (
                                            dirs[q]
                                            + W[q] * (V[:2, r] - V[:2, q]) / 3
                                        ) * (3 * lam[q] ** 2 * lam[r])
                                    f += control(i, j) * (
                                        2 * lam[0] * lam[1] * lam[2]
                                    )
                            return f / mp.norm(f)

                        r, s = map(mp.mpf, pos[k])
                        val = func(r, s)
                        mat = mp.matrix(3, 3)
                        for j in range(3):
                            mat[j, 0] = val[j]
                            mat[j, 1] = mp.diff(lambda x: func(x, s)[j], r)
                            mat[j, 2] = mp.diff(lambda y: func(r, y)[j], s)
                        dt = norm(np.array(mat[:, 1:].tolist(), float) - T[k])
                        rows.append(
                            dict(
                                tol=t,
                                case=case,
                                face=face,
                                method=h.ARMS[ir - 1],
                                s1=sv[k, 0],
                                s2=sv[k, 1],
                                angle=e.angle(n[k], np.array(list(val), float)),
                                T=dt,
                                J=abs(J[k] - float(mp.det(mat))),
                                scaled=abs(J[k] - float(mp.det(mat)))
                                / sv[k, 0] ** 2,
                            )
                        )
    table(N / "precision.csv", rows)


def synthetic(out):
    out.mkdir(exist_ok=True)
    d.synthetic(out)
    rows = []
    for k in range(1, 12):
        length = 2.0 ** (-k)
        x = np.array([0, length])
        n = np.c_[x, x**3, np.ones(2)]
        T = np.zeros((2, 3, 2))
        T[:, 0, 0] = 1
        T[:, 1, 0] = 3 * x * x
        edge = np.array([[length, 0]])
        base = residual(n[None], T[None], edge)[0]
        close(base, [0, -0.5 * length**3, 0], atol=1.0e-18)
        noise = np.random.default_rng(321).standard_normal((2, 3)) * 1.0e-7
        for label, dn, dt in [
            ("independent", noise, np.zeros_like(T)),
            ("common", noise[:1] + np.zeros_like(noise), np.zeros_like(T)),
            ("slope", np.zeros_like(noise), np.ones_like(T) * 1.0e-7),
        ]:
            change, _ = edge_change(dn[None], dt[None], edge)
            rows.append(
                dict(
                    level=k,
                    h=length,
                    mode=label,
                    cubic=norm(base) / length**3,
                    rate=norm(change) / length,
                    count=2**k,
                    totalWrong=2 ** (-k),
                )
            )
    table(out / "noise.csv", rows)
    # Quadratic Bernstein controls for an unnormalized exact polynomial.
    tri = np.array([[0.0, 0], [1, 0], [0, 1]])
    f = np.c_[tri, 1 + tri[:, 0] ** 2 + tri[:, 1] ** 2]
    T = np.tile(np.eye(3, 2), (3, 1, 1))
    T[:, 2, :] = 2 * tri
    Q = h.controls(tri[None], f[None], T[None])[1]
    pt = np.array([0.21, 0.19])
    F, G = h.raw(2, Q[0], *h.basis(tri, pt))
    close(F, np.r_[pt, 1 + pt @ pt])
    close(G[2], 2 * pt)
    lifted = d.normalize(F, G)[0]
    close(lifted, F / norm(F))
    assert norm(lifted - F) > 1.0e-2
    # A narrow negative interval missed by a 101-site grid.
    pair = np.array([0.5041, 0.5042])
    grid0 = np.linspace(0, 1, 101)
    assert np.all(np.prod(grid0[:, None] - pair, axis=1) > 0)
    pieces = cut_parts(0, 1, pair)
    close(pieces[1][1] - pieces[1][0], 1.0e-4)
    dense = (np.arange(100000) + 0.5) / 1.0e5
    close((np.prod(dense[:, None] - pair, axis=1) < 0).mean(), 1.0e-4)
    print("polynomial, sphere and narrow excursion passed")


def ledger():
    history = []
    positions = []
    costs = []
    solver = []
    cfg = json.loads((N / "schedule").read_text())
    for role in "DR":
        total = 0
        path = N / role
        for file in sorted(path.glob("*.npz")):
            if file.name.startswith("rows"):
                continue
            info = json.loads(file.with_suffix(".json").read_text())
            rec = json.loads(file.with_suffix(".receipt").read_text())
            ids = np.array(info["ids"])
            tag = file.stem.split("_")[1]
            b.receipt(file, len(ids), b.sha(file.with_suffix(".json")))
            eq(rec["count"], len(ids))
            eq(
                info["solver"],
                json.loads((path / f"solver{info['t']}").read_text()),
            )
            history.append(
                dict(
                    role=role,
                    tol=info["t"],
                    tag=tag,
                    path=file.name,
                    count=len(ids),
                    seconds=rec["seconds"],
                    rate=len(ids) / rec["seconds"],
                )
            )
            total += len(ids)
            xy = coords(ids)
            for row, pos in zip(ids, xy):
                positions.append(
                    dict(
                        role=role,
                        tol=info["t"],
                        tag=tag,
                        path=file.name,
                        sid=int(row[1]),
                        parent=int(row[0]),
                        dx=row[2],
                        dy=row[3],
                        x=pos[0],
                        y=pos[1],
                        seconds=rec["seconds"] / len(ids),
                    )
                )
        eq(total, csv(path / "log12.csv").new.sum())
        print(role, total, CAP[role] - total)
    frame = pd.DataFrame(positions)
    assert not frame.duplicated(["role", "tol", "x", "y"]).any()
    frame["coincident"] = (
        frame.groupby(["tol", "x", "y"]).role.transform("nunique") > 1
    )
    table(N / "positions.csv", frame)
    table(N / "ledger.csv", history)
    rates = []
    for f in (R / "donors/C").glob("*.npz"):
        info = json.loads(f.with_suffix(".receipt").read_text())
        ids = h.load(f)["identity"][:, 1]
        rates.extend([(i, info["seconds"] / len(ids)) for i in ids])
    cache = dict(rates)
    for t in TOLS:
        paid = (
            frame[(frame.role == "D") & (frame.tol == t)]
            .set_index("sid")
            .seconds
        )
        data = csv(folder(t) / "donors.csv")
        data["actual"] = data.sid.map(paid)
        data["allocated"] = data.actual.fillna(data.sid.map(cache))
        assert data.allocated.notna().all()
        for name, g in data.groupby("case"):
            costs.append(
                dict(
                    case=name,
                    tol=t,
                    attempts=len(g),
                    hits=g.actual.isna().sum(),
                    seconds=g.allocated.sum(),
                    chargedSeconds=g.actual.sum(),
                )
            )
    table(N / "cost.csv", costs)
    print(
        pd.DataFrame(history)
        .groupby(["role", "tol"])[["count", "seconds"]]
        .sum()
    )


def stable(g):
    if len(g) != 3 or not g.pair.all():
        return False
    delta = bounds()[2]
    return bool(
        (
            np.abs(np.diff(g[["inner", "outer"]].values, axis=0)) <= 0.1 * delta
        ).all()
    )


def summary():
    x, y, delta, mid = bounds()
    metric = csv(N / "metrics.csv")
    cost = csv(N / "cost.csv")
    rows = []
    audit = []
    clean = []
    cases = []
    for t in TOLS:
        path = folder(t)
        v = csv(path / "Cpairs.csv")
        ev = csv(path / "Cevents.csv")
        support = csv(path / "Csupport.csv")
        pieces = csv(path / "Cmodel/pieces.csv")
        switches = csv(path / "Cmodel/switches.csv")
        changes = csv(N / "changes.csv")
        mesh = csv(path / "Cmodel/meshes.csv")
        for ref in (12, 11):
            refs = csv(N / f"R/roots{ref}.csv")
            dom = csv(path / "domains.csv")
            for r in v.itertuples():
                meta = dict(case=r.case, method=r.method, tol=t, ref=ref)
                u = dom[
                    (dom.case == r.case)
                    & (dom.method == r.method)
                    & (dom.ref == ref)
                ]
                g = ev[(ev.case == r.case) & (ev.method == r.method)]
                a = switches[
                    (switches.case == r.case) & (switches.method == r.method)
                ]
                b0 = pieces[pieces.case == r.case]
                sc = support[support.case == r.case]
                eq(g.strict.sum(), r.strict)
                eq(g.extra.sum(), r.extra)
                eq(a.flip.sum(), r.flips)
                close((b0.hi - b0.lo).sum(), 1.5 * delta, atol=3.0e-13)
                if r.strict == 2:
                    between = u[u.domain == "between"].iloc[0]
                    selected = g[(g.radius > r.inner) & (g.radius < r.outer)]
                    eq(between.extras, selected.extra.sum())
                    if (
                        r.method == "H"
                        and t == 10
                        and r.case in ("M113", "M114", "M115", "M015")
                    ):
                        eq(
                            between.extras,
                            dict(M113=14, M114=27, M115=54, M015=39)[r.case],
                        )
                row = dict(
                    **meta,
                    strict=r.strict,
                    fullMatches=int(sc.full.iloc[0] and np.isfinite(r.inner))
                    + int(sc.full.iloc[1] and np.isfinite(r.outer)),
                    native=r.native,
                    pair=r.pair,
                    fullPair=r.pair and r.supported,
                    separation=r.separation,
                    inner=r.inner,
                    outer=r.outer,
                )
                for j, (which, anchor) in enumerate(
                    [("inner", x), ("outer", y)]
                ):
                    sub = refs[
                        refs.left.notna()
                        & ((refs.center - anchor).abs() < delta / 4)
                    ]
                    err = (
                        getattr(r, which) - sub.center.iloc[0]
                        if len(sub) == 1
                        else np.nan
                    )
                    row[which + "Error"] = err
                    row[which + "Delta"] = err / delta
                for name in ("fixed", "I", "between"):
                    sub = u[u.domain == name]
                    for k in (
                        "extras",
                        "flips",
                        "seams",
                        "gaps",
                        "lower",
                        "upper",
                        "peak",
                        "length",
                        "conditional",
                        "longest",
                        "integral",
                        "travel",
                        "support",
                    ):
                        row[name + k] = sub[k].iloc[0] if len(sub) else np.nan
                eq(row["Iextras"], r.extra)
                eq(row["Iflips"], r.flips)
                if ref == 12:
                    clean.append(
                        dict(
                            **meta,
                            parity=r.parity,
                            strict=g.strict.sum(),
                            extra=g.extra.sum(),
                            jumps=a.flip.sum(),
                            gap=(~b0.native).sum(),
                        )
                    )
                rows.append(row)
        for r in mesh.itertuples():
            assert r.count == r.sky + r.capture + r.invalid
            for u in TOLS:
                if u <= t:
                    continue
                a = csv(path / f"Cmodel/{r.case}faces.csv")
                c = csv(folder(u) / f"Cmodel/{r.case}faces.csv")
                eq(a[["v0", "v1", "v2"]].values, c[["v0", "v1", "v2"]].values)
                q = changes[
                    (changes.case == r.case)
                    & (changes.tol == t)
                    & (changes.other == u)
                ]
                audit.append(
                    dict(
                        case=r.case,
                        tol=t,
                        other=u,
                        count=r.count,
                        common=q.common.sum(),
                        flips=q.wrong.sum(),
                        status=q.outcome.sum(),
                        lost=(
                            (a.reason == "native") & (c.reason != "native")
                        ).sum(),
                        gained=(
                            (a.reason != "native") & (c.reason == "native")
                        ).sum(),
                        changed=(a.reason != c.reason).sum(),
                    )
                )
        cases.append(mesh.assign(tol=t, failedJet=mesh.sky - mesh.valid))
    cases = pd.concat(cases).merge(cost, on=["case", "tol"])
    table(N / "mesh.csv", cases)
    table(N / "transition.csv", audit)
    table(N / "recount.csv", clean)
    df = pd.DataFrame(rows).merge(cost, on=["case", "tol"])
    available = metric[(metric.support == "available") & (metric.slice == 0)]
    keys = ["case", "tol", "method", "ref"]
    for field in ("angle", "J", "T", "scaledJ", "weak", "s2", "wrong"):
        g = available[available.field == field]
        if field == "wrong":
            df = df.merge(
                g[keys + ["wrongLower", "wrongUpper", "mass", "reliable"]],
                on=keys,
            )
        else:
            df = df.merge(
                g[keys + ["rms"]].rename(columns={"rms": field}), on=keys
            )
    df["seq"] = df.case.str[1:3]
    df["level"] = df.case.str[-1].astype(int)
    df["front"] = False
    stability = []
    for k, a in df.groupby(["seq", "method", "ref"]):
        for j in range(6):
            v = a[(a.level == j) & (a.tol >= 10)].sort_values("tol")
            stability.append(
                dict(
                    seq=k[0],
                    method=k[1],
                    ref=k[2],
                    axis="tolerance",
                    fixed=j,
                    stable=stable(v),
                )
            )
        for t in TOLS:
            v = a[(a.tol == t) & (a.level >= 3)].sort_values("level")
            stability.append(
                dict(
                    seq=k[0],
                    method=k[1],
                    ref=k[2],
                    axis="level",
                    fixed=t,
                    stable=stable(v),
                )
            )
        q = a[a["T"].notna()].copy()
        losses = np.c_[q.seconds, q["T"], q.Iupper, -q.native]
        df.loc[q.index, "front"] = [
            not np.any((losses <= r).all(1) & (losses < r).any(1))
            for r in losses
        ]
    table(N / "stability.csv", stability)
    table(N / "summary.csv", df)
    table(N / "front.csv", df[df.front])
    print(
        df[(df.case == "M115") & (df.method == "H") & (df.ref == 12)][
            [
                "tol",
                "native",
                "strict",
                "betweenextras",
                "fixedlower",
                "fixedpeak",
                "T",
                "J",
                "wrongLower",
            ]
        ]
    )
    print(
        "clean", df.pair.sum(), "stable", pd.DataFrame(stability).stable.sum()
    )


def tracking():
    events = {t: csv(folder(t) / "Cevents.csv") for t in TOLS}
    rows = []
    for case in CASES:
        for method in "QH":
            for t in TOLS[:-1]:

                def extra(t):
                    g = events[t]
                    return g[
                        (g.case == case) & (g.method == method) & g.extra
                    ].sort_values("radius")

                a, c = extra(t), extra(12)
                for row in a.itertuples():
                    ac = a[(a.face == row.face) & (a.left == row.left)]
                    cc = c[(c.face == row.face) & (c.left == row.left)]
                    unambiguous = len(ac) == len(cc) == 1
                    j = ac.index.get_loc(row.Index)
                    pos = cc.radius.iloc[j] if len(ac) == len(cc) else np.nan
                    rows.append(
                        dict(
                            case=case,
                            method=method,
                            tol=t,
                            face=row.face,
                            left=row.left,
                            old=row.radius,
                            tight=pos,
                            shift=pos - row.radius,
                            unique=unambiguous,
                        )
                    )
    table(N / "tracking.csv", rows)


def dense_check():
    rows = []
    x, y, delta, mid = bounds()
    n = 65536
    u = (np.arange(n) + 0.5) / n
    rt = x + u * delta
    target = np.full(n, np.nan)
    for lo, hi, s in reference_parts(12):
        target[(rt > lo) & (rt < hi)] = s
    for t in TOLS:
        bank = load_bank(t)
        dom = csv(folder(t) / "domains.csv")
        for case in ["M015", "M115"]:
            rec = grid()[case]
            a, m, _, _, _ = p.regular(bank, rec)
            b0 = p.line(m, -0.75 * delta, 0.75 * delta, 0, 1)
            owners = b0.face.values[np.searchsorted(b0.hi.values, rt - mid)]
            valid = m["ok"][owners] & np.isfinite(target)
            for ir, method in [(2, "Q"), (3, "H")]:
                _, _, J = h.evaluate(
                    m,
                    ir,
                    owners[valid],
                    np.c_[rt[valid] - mid, np.zeros(valid.sum())],
                )
                wrong = (J * target[valid] < 0).sum() / n
                val = dom[
                    (dom.method == method)
                    & (dom.ref == 12)
                    & (dom.domain == "fixed")
                    & (dom.case == case)
                ].iloc[0]
                close(wrong, val.lower, atol=(val.excursions + 4) / n)
                rows.append(
                    dict(
                        case=case,
                        method=method,
                        tol=t,
                        wrong=wrong,
                        integrated=val.lower,
                        diff=wrong - val.lower,
                    )
                )
    table(N / "dense.csv", rows)


def locality():
    """Compare model error with the owning face's worst consistency residual."""
    data = []
    edgeCells = []
    ref = refdata(12).iloc[:769].reset_index(drop=True)
    x, y, delta, mid = bounds()
    for t in TOLS:
        edges0 = csv(folder(t) / "edges.csv")
        for case, rec in grid().items():
            edges1 = edges0[edges0.case == case].set_index(["i", "j"])
            tri = np.asarray(rec["tri"])
            selects = [
                edges1.loc[
                    list(map(tuple, np.sort(tri[:, [i, (i + 1) % 3]], axis=1)))
                ].reset_index(drop=True)
                for i in range(3)
            ]
            for method in "QH":
                g = modeldata(t, case, method).iloc[:769].reset_index(drop=True)
                err = errors(g, ref)
                mask = np.isfinite(err["wrong"])
                fr = pd.DataFrame(
                    {
                        k: np.max([s[k].values for s in selects], axis=0)[
                            g.face
                        ]
                        for k in ["R", "rate", "cubic", "extent", "angular"]
                    }
                )
                fr = fr.assign(
                    case=case,
                    tol=t,
                    method=method,
                    face=g.face,
                    weight=weights(len(g)),
                    r=g.r,
                    wrong=err["wrong"],
                    T=err["T"],
                    J=err["J"],
                    weak=err["weak"],
                    scaled=err["scaledJ"],
                    angle=err["angle"],
                    native=g.J.notna(),
                )
                edgeCells.append(fr)
                for label, lo, hi in [
                    ("I", -0.25, 1.25),
                    ("pair", 0, 1),
                    ("near", -0.25, 0.25),
                    ("middle", 0.25, 0.75),
                    ("far", 0.75, 1.25),
                ]:
                    u = (g.r - x) / delta
                    active = mask & (u >= lo - 1e-10) & (u <= hi + 1e-10)
                    for bin0 in ("all", "low", "high"):
                        sel = active.copy()
                        if bin0 != "all":
                            median = fr.rate[active].median()
                            sel &= (
                                fr.rate <= median
                                if bin0 == "low"
                                else fr.rate > median
                            )
                        if not sel.any():
                            continue
                        a = fr[sel]
                        w = a.weight.values
                        order = a[
                            ["rate", "extent", "T", "J", "scaled", "wrong"]
                        ].rank()
                        data.append(
                            dict(
                                case=case,
                                tol=t,
                                method=method,
                                region=label,
                                group=bin0,
                                n=len(a),
                                mass=w.sum(),
                                wrong=np.average(a.wrong, weights=w),
                                **{
                                    k: np.sqrt(np.average(a[k] ** 2, weights=w))
                                    for k in [
                                        "T",
                                        "J",
                                        "weak",
                                        "scaled",
                                        "angle",
                                        "rate",
                                    ]
                                },
                                **{
                                    "rho" + k: order.corr().loc["rate", k]
                                    for k in [
                                        "extent",
                                        "T",
                                        "J",
                                        "scaled",
                                        "wrong",
                                    ]
                                },
                            )
                        )
    table(N / "locality.csv", data)
    table(N / "faceError.csv", pd.concat(edgeCells))


def probes():
    root = csv(N / "brackets.csv")
    archived = csv(R / "Bordinary.csv")
    out = []
    for row in archived.itertuples():
        ref = refdata([8, 10][row.setting]).iloc[:769]
        j = np.searchsorted(ref.r, row.radius)
        v = np.interp(row.radius, ref.r, ref.J)
        out.append(
            dict(
                tol=[8, 10][row.setting],
                radius=row.radius,
                offset=abs(ref.r - row.radius).min(),
                exact=row.radius in ref.r.values,
                ordinary=row.det3,
                original=row.screen,
                newInterpolated=v,
                passed=row.fd,
            )
        )
    table(N / "ordinary.csv", out)


def plots():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    folder0 = N / "plots"
    folder0.mkdir(exist_ok=True)
    plt.rcParams.update(
        {"font.size": 9, "axes.spines.top": False, "axes.spines.right": False}
    )
    S = csv(N / "summary.csv")
    S["seq"] = S.case.str[1:3]
    S = S[(S.ref == 12) & (S.method != "L")]
    x, y, delta, mid = bounds()
    heat = [
        ("native", "Native coverage"),
        ("betweenextras", "Smooth extras between matches"),
        ("Iextras", "Smooth extras across I"),
        ("fixedlower", "Wrong parity / Δ"),
        ("fixedpeak", "Peak |J| on wrong intervals"),
        ("T", "RMS derivative error"),
        ("J", "RMS area error"),
        ("angle", "RMS angle (rad)"),
        ("weak", "RMS weak-direction error"),
    ]
    for (seq, method), g in S.groupby(["seq", "method"]):
        fig, axes = plt.subplots(3, 3, figsize=(14, 12), layout="constrained")
        for ax, (field, title) in zip(axes.ravel(), heat):
            arr = g.pivot(index="level", columns="tol", values=field).to_numpy(
                dtype=float, copy=True
            )
            if field in ("fixedlower", "Iextras", "fixedpeak"):
                arr[
                    (
                        g.pivot(
                            index="level", columns="tol", values="mass"
                        ).values
                        == 0
                        if field != "native"
                        else np.zeros(arr.shape, bool)
                    )
                ] = np.nan
            im = ax.imshow(
                arr,
                cmap="viridis",
                aspect="auto",
                norm=(
                    LogNorm()
                    if np.isfinite(arr).any()
                    and np.nanmin(arr) > 0
                    and np.nanmax(arr) > 100 * np.nanmin(arr)
                    else None
                ),
            )
            ax.set_facecolor("#e6e8ed")
            for i, j in np.ndindex(arr.shape):
                v = arr[i, j]
                ax.text(
                    j,
                    i,
                    (
                        "—"
                        if np.isnan(v)
                        else (
                            f"{v:.2g}"
                            if field not in ("betweenextras", "Iextras")
                            else f"{v:.0f}"
                        )
                    ),
                    ha="center",
                    va="center",
                    color=(
                        "white"
                        if np.isfinite(v) and im.norm(v) < 0.52
                        else "#111729"
                    ),
                )
            ax.set_xticks(range(5), [f"1e−{k}" for k in TOLS])
            ax.set_yticks(
                range(6), ["Δ" if not j else f"Δ/{2**j}" for j in range(6)]
            )
            ax.set_title(title)
        fig.suptitle(
            f"{seq}  ·  {method}   /   Rows give spacing, columns give both"
            " tolerances. Gray dashes indicate unavailable comparisons.",
            fontsize=13,
        )
        fig.savefig(folder0 / f"matrix{seq}{method}.png", dpi=145)
        plt.close(fig)
        fig, axes = plt.subplots(2, 4, figsize=(15, 7), layout="constrained")
        for j, (field, label) in enumerate(
            [
                ("T", "RMS derivative error"),
                ("J", "RMS area error"),
                ("fixedlower", "Wrong fraction on Δ"),
                ("betweenextras", "Intervening extras"),
            ]
        ):
            for t, v in g.groupby("tol"):
                v = v.sort_values("level")
                axes[0, j].plot(
                    v.level, v[field].where(v.mass > 0), ".-", label=f"1e−{t}"
                )
            for level, v in g.groupby("level"):
                v = v.sort_values("tol")
                axes[1, j].plot(
                    v.tol,
                    v[field].where(v.mass > 0),
                    ".-",
                    label=f"Δ/{2**level}",
                )
            for r in (0, 1):
                ax = axes[r, j]
                if j < 2:
                    ax.set_yscale("log")
                ax.set_title(label)
                ax.set_xlabel("j    (h = Δ / 2ʲ)" if not r else "−log₁₀ τ")
                if r:
                    ax.set_xticks(TOLS)
                ax.grid(alpha=0.18)
        for ax in axes[:, 0]:
            ax.legend(fontsize=7, ncol=2)
        fig.suptitle(f"{seq}  /  {method}  ·  Available support, τ* = 10⁻¹²")
        fig.savefig(folder0 / f"curves{seq}{method}.png", dpi=140)
        plt.close(fig)
    fig, ax = plt.subplots(2, 2, figsize=(14, 8), layout="constrained")
    sensitivity = csv(N / "sensitivity.csv")
    edge = csv(N / "edgeStats.csv")
    for t in TOLS:
        if t != 12:
            s = sensitivity[
                (sensitivity.tol == t)
                & (sensitivity.other == 12)
                & (sensitivity.t == 0)
            ]
            for panel, k in zip(ax[0], ["angle", "T"]):
                panel.semilogy((s.r - x) / delta, s[k], label=f"1e−{t}", lw=1.2)
                panel.set_xlabel("(r − r₁) / Δ")
        for panel, seq in zip(ax[1], ["01", "11"]):
            sub = edge[
                (edge.tol == t)
                & (edge.scope == "cut")
                & edge.case.str.startswith("M" + seq)
                & (edge.field == "R")
            ].sort_values("case")
            panel.semilogy(range(6), sub["median"], ".-", label=f"1e−{t}")
            panel.set_xlabel("j    (h = Δ / 2ʲ)")
            panel.set_title(seq + "   /   Median cut edge residual")
    for a, label in zip(ax[0], ["Angle (rad)", "Derivative norm (rad/px)"]):
        a.set_title(label + " versus direct 10⁻¹²")
    for a in ax.ravel():
        a.legend(fontsize=7)
        a.grid(alpha=0.2)
    fig.savefig(folder0 / "sensitivity.png", dpi=160)
    plt.close(fig)
    profiles_plot(plt, folder0)


def profiles_plot(plt, dest):
    x, y, delta, mid = bounds()
    r = refdata(12).iloc[:769]
    track = csv(N / "tracking.csv")
    keep = track[
        (track.case == "M115")
        & (track.method == "H")
        & (track.tol >= 10)
        & track.tight.between(x + 0.3 * delta, x + 0.7 * delta)
    ]
    candidate = keep.groupby("tight").size()
    candidate = candidate[candidate >= 2].index.values
    focus = candidate[np.argmin(abs(candidate - mid))]
    for seq in ["01", "11"]:
        case = f"M{seq}5"
        fig, axes = plt.subplots(3, 1, figsize=(14, 9), layout="constrained")
        for ax, method in zip(axes, "QHH"):
            zoom = ax is axes[-1]
            lo, hi = (
                (focus - 0.02 * delta, focus + 0.02 * delta)
                if zoom
                else (x - delta / 4, y + delta / 4)
            )
            ax.plot(
                (r.r - x) / delta, r.J, c="black", label="Direct 1e−12", lw=2
            )
            for t, color in zip(
                TOLS, ["#b05027", "#bf9133", "#426bb7", "#78559b", "#008473"]
            ):
                m = p.regular(load_bank(t), grid()[case])[1]
                g = csv(folder(t) / "Cmodel/pieces.csv")
                g = g[(g.case == case) & g.native]
                xx = []
                yy = []
                for v in g.itertuples():
                    l = max(lo - mid, v.lo)
                    u = min(hi - mid, v.hi)
                    if l >= u:
                        continue
                    pts = np.linspace(l, u, 101)
                    J = h.evaluate(
                        m,
                        2 if method == "Q" else 3,
                        v.face,
                        np.c_[pts, np.zeros(101)],
                    )[2]
                    xx.extend([*(pts / delta + 0.5), np.nan])
                    yy.extend([*J, np.nan])
                ax.plot(xx, yy, c=color, label=f"1e−{t}", lw=1)
            ax.set_xlim((lo - x) / delta, (hi - x) / delta)
            ax.set_yscale("symlog", linthresh=100)
            ax.set_ylabel(method + "   /   J (sr/px²)")
            if zoom:
                ax.axvline((focus - x) / delta, ls=":", c="#aa4236")
            else:
                for j in [0, 1]:
                    ax.axvline(j, ls=":", c="#777")
            ax.grid(alpha=0.15)
        axes[0].legend(ncol=6)
        axes[2].set_xlabel("(r − r₁) / Δ")
        fig.suptitle(
            f"Finest {seq}   /   signed area by tolerance. Zoom centered on a"
            f" persistent rotated H extra at {focus:.10f} px"
        )
        fig.savefig(dest / f"profile{seq}.png", dpi=160)
        plt.close(fig)
    print("zoom", focus)


def main(args):
    with z.c.d.offline(), patch.object(h, "normalize", d.normalize):
        for task in args:
            before = time.monotonic()
            if task == "models":
                for t in TOLS:
                    build(t)
                    sign_parts(t)
            elif task == "domains":
                for t in TOLS:
                    domains(t)
            elif task == "resume":
                run(False)
            elif task == "synthetic":
                synthetic(N / "synthetic")
            else:
                actions = (
                    control,
                    plots,
                    summary,
                    ledger,
                    locality,
                    reference_checks,
                    contrasts,
                    tracking,
                    dense_check,
                    probes,
                    edge_analysis,
                    precision,
                )
                {f.__name__: f for f in actions}[task]()
            print(
                "stage",
                task,
                "seconds",
                time.monotonic() - before,
                z.v._peak_memory(),
                flush=True,
            )


if __name__ == "__main__":
    main([task for task in sys.argv[1:] if task != "--resume"])
