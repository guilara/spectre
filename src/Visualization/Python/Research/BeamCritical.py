# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Independent radial critical-curve diagnostics."""

import itertools
import os
import sys
import time
from collections import defaultdict
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as equal

from spectre.Visualization import BeamDirections as e
from spectre.Visualization import BeamSpin as d

b, c, r, v, w, rt, f = d.b, d.c, d.r, d.v, d.w, d.rt, d.f
scene_camera, COUNT = d.scene_camera, d.COUNT
ROOT = Path("out/critical7a5/run1")
BC = ROOT / "bc"
DONOR = ROOT / "donor"
SPINS = (0.5, 0.9, 0.999)
CENTER = np.array([63.5, 47.5])


def lock():
    for line in (BC / "lock").read_text().splitlines():
        digest, path = line.split()
        equal(b.sha(path), digest)
    equal(int((ROOT / "controls.exit").read_text()), 0)
    return b.sha(BC / "lock")


def camera(angle, spin=0.999):
    return replace(
        scene_camera(**dict(b.recipe, spin=spin, inclination=angle)),
        mass=1.0,
        spin=spin,
    )


def live(angle, metadata, spin=0.999, horizon=500):
    bg = rt.KerrSchild(mass=1.0, spin=[0.0, 0.0, spin])
    cam = camera(angle, spin).make_camera(integration_time=horizon)
    ref = v.ReferenceRayTracer(bg, cam, metadata)
    return (
        ref.metadata(),
        f.AnalyticBeamTracer(bg, cam, **ref.options, **ref.stencil),
        ref,
    )


def orientation(meta, angle, spin=0.999):
    def vector(name, axes):
        return np.array([meta["Camera" + name + k] for k in axes])

    x, y, z = pos = vector("Position", "XYZ")
    close(pos, camera(angle, spin).geometry()[0], atol=1.0e-13)
    # Kerr-Schild g = eta + 2 H l tensor l, at Boyer-Lindquist r=50.
    a = spin
    R = 50.0
    l = np.array(
        [
            1,
            (R * x + a * y) / (R**2 + a * a),
            (R * y - a * x) / (R**2 + a * a),
            z / R,
        ]
    )
    eta = np.diag([-1.0, 1.0, 1.0, 1.0])
    g = eta + 2 * R**3 / (R**4 + a * a * z * z) * np.outer(l, l)
    tetrad = np.array(
        [vector(n, "TXYZ") for n in ("FourVelocity", "Forward", "Up", "Right")]
    )
    close(tetrad @ g @ tetrad.T, eta, atol=2.0e-13, rtol=0)
    axes = tetrad[1:, 1:]
    equal(np.linalg.det(axes) > 0, True)
    close(
        axes[0] / np.linalg.norm(axes[0]),
        -pos / np.linalg.norm(pos),
        atol=1.0e-13,
    )
    equal(axes[1, 2] > 0 and axes[2, 1] > 0, True)
    equal(meta["OnlyUpperHalf"], 0)
    equal(meta["NumRays"], COUNT)
    return tetrad


def donor(name, resume):
    with patch.multiple(
        d,
        ROOT=DONOR,
        lock=lock,
        camera=camera,
        live=live,
        orientation=orientation,
    ):
        if name == "scene":
            if not (DONOR / "controls.json").exists():
                b.seal(DONOR / "controls.json", dict(protocol=lock()))
        d.stage(name, resume)


def main():
    name = sys.argv[1]
    resume = "--resume" in sys.argv
    lock()
    if name in [
        "scene",
        "center",
        "round",
        "E",
        "survey",
        "scan",
        "refine",
        "verify",
    ]:
        if "--live" not in sys.argv:
            raise ValueError("Explicit --live required")
        if name in ["scene", "center", "round", "E"]:
            donor(name, resume)
        else:
            rt.initialize(num_threads=6)
            equal(rt.num_threads(), 6)
            globals()[name](resume)
    else:
        with c.d.offline():
            if name in ("plan", "replay"):
                donor(name, resume)
            elif name == "audit":
                audit()
            elif name == "compare":
                compare()
            elif name == "reconstruct":
                reconstruct()
            elif name == "lateral":
                lateral_tests()
            elif name == "resume_all":
                resume_all()
            elif name == "diagnostics":
                diagnostics()
            elif name == "figures":
                figures()
            elif name == "segmentation":
                segmentation()
            else:
                raise ValueError(name)
    print(v._peak_memory())


def axis(k):
    a = np.array(
        [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]
    )[k].astype(float)
    return a / np.linalg.norm(a)


def end(k):
    return min(r / abs(u) for u, r in zip(axis(k), (64, 48)) if u)


def uniform(k, density=4):
    return np.linspace(0, end(k), int(np.ceil(end(k) * 4)) * density // 4 + 1)


def encode(xy):
    xy = np.asarray(xy)
    p = np.clip(np.floor(xy + 0.5), [0, 0], [127, 95])
    return np.column_stack([p[:, 0] + 128 * p[:, 1], xy - p])


def radial(k, radii):
    return CENTER + np.asarray(radii)[:, None] * axis(k)


def write(path, **data):
    tmp = path.with_suffix(".partial")
    with tmp.open("xb") as stream:
        np.savez(stream, **data)
        stream.flush()
        os.fsync(stream.fileno())
    os.link(tmp, path)
    tmp.unlink()


def gate(path, record):
    if path.exists():
        obj = b.read(path)
        equal(
            {k: v for k, v in obj.items() if k != "digest"}, r._jsonable(record)
        )
        return obj
    return b.seal(path, record)


def binding(spin, tol, horizon):
    old = dict(
        b.scene()["metadata"], EscapeRadius=np.nan, AbsTol=tol, RelTol=tol
    )
    meta, beam, ref = live(60, old, spin, horizon)
    orientation(meta, 60, spin)
    close(
        camera(60, spin).geometry()[0],
        [np.hypot(50, spin) * np.sin(np.pi / 3), 0, 25],
        atol=1e-13,
    )
    equal(
        [meta["AbsTol"], meta["RelTol"], meta["IntegrationTime"]],
        [tol, tol, horizon],
    )
    key = b.key(meta)
    if tol == 1e-6 and horizon == 500:
        equal(
            key,
            [
                b.scene(),
                b.read(d.ROOT / "scene.json"),
                b.read(DONOR / "scene.json"),
            ][SPINS.index(spin)]["cacheKey"],
        )
    return key, beam, ref


def budget(kind, extra, initial):
    cap = 100000 if kind == "T" else 524288
    used = sum(
        int(path.read_text().split(",")[0][1:])
        for path in BC.glob(kind + "*.reserved")
    )
    if used + extra > cap * (0.75 if initial else 1.0):
        raise ValueError("Attempt ceiling")
    return used


class Bank:
    def __init__(
        self, spin, tol=1e-6, horizon=500, kind="R", resume=False, initial=True
    ):
        self.spin = spin
        self.kind = kind
        self.resume = resume
        self.initial = initial
        self.prefix = f"{kind}{SPINS.index(spin)}_{tol:g}_{horizon}_"
        self.key, self.beam, self.ref = binding(spin, tol, horizon)
        self.seen = {}
        self.blocks = []
        self.calls = 0

    def __call__(self, tag, xy):
        keys = encode(xy)
        missing = sorted(set(map(tuple, keys)) - self.seen.keys())
        for start in range(0, len(missing), 512):
            part = np.array(missing[start : start + 512])
            n = len(part)
            path = BC / (self.prefix + tag + f"_{start//512:03d}.npz")
            count = len(self.seen)
            ids = np.column_stack(
                [part[:, 0], np.arange(count, count + n) + 2000000, part[:, 1:]]
            )
            digest = gate(
                path.with_suffix(".json"),
                dict(
                    protocol=lock(),
                    version=1,
                    key=self.key,
                    kind=self.kind,
                    launch=ids,
                ),
            )["digest"]
            if d.x.pending(path, self.resume):
                budget(self.kind, n, self.initial)
                b.reserve(path, n, n, digest)
                t0 = time.monotonic()
                ray = part[:, 0].astype(np.uint64)
                off = np.ascontiguousarray(part[:, 1:])
                if self.kind == "R":
                    data = self.ref.trace(ray, off)
                    data["visibility"] = c.d.visible(
                        v.reference_outcomes(data, conservative=True)
                    )
                else:
                    data, meta = self.beam.trace(
                        batch=r.STUDY_BATCH,
                        ray_indices=ray,
                        sample_ids=ids[:, 1].astype(np.uint64),
                        pixel_offsets=off,
                    )
                    r.check_rows(data, meta, ids, self.key)
                    code, flags = v.beam_central_outcomes(data, np.arange(n))
                    data["visibility"] = np.where(
                        flags["Union"], -1, c.d.visible(code)
                    )
                write(path, identity=ids, **data)
                b.publish(path, n, t0)
                self.calls += n
            b.receipt(path, n, digest)
            data = dict(np.load(path))
            equal(data["identity"], ids)
            for j, p in enumerate(part):
                self.seen[tuple(p)] = (len(self.blocks), j)
            self.blocks.append(data)
        loc = [self.seen[tuple(p)] for p in keys]
        return {
            k: np.array([self.blocks[i][k][j] for i, j in loc])
            for k in self.blocks[0]
        }


def bracket(spin, tol, horizon, resume, full=True):
    bank = Bank(spin, tol, horizon, resume=resume)
    grids = [uniform(k) for k in range(8)]
    if not full:
        old = pd.read_csv(BC / f"capture{SPINS.index(spin)}.csv")
        grids = [
            np.unique(
                np.concatenate(
                    [
                        np.linspace(row.start, row.stop, 5)
                        for row in old[old.k == k].itertuples()
                    ]
                )
            )
            for k in range(8)
        ]
    data = bank(
        "survey", np.vstack([radial(k, t) for k, t in enumerate(grids)])
    )
    parts = np.split(data["visibility"], np.cumsum(list(map(len, grids)))[:-1])
    rows = []
    for k, (t, y) in enumerate(zip(grids, parts)):
        if full:
            equal(y[[0, -1]], [0, 1])
        for i in np.flatnonzero((np.diff(y) != 0) | (y[:-1] < 0)):
            rows.append(
                dict(
                    k=k,
                    start=t[i],
                    stop=t[i + 1],
                    lo=t[i],
                    hi=t[i + 1],
                    left=y[i],
                    right=y[i + 1],
                    valid=min(y[i : i + 2]) >= 0,
                )
            )
    for it in range(24):
        active = [q for q in rows if q["valid"] and q["hi"] - q["lo"] > 1e-7]
        if not active:
            break
        mid = np.array([(q["lo"] + q["hi"]) / 2 for q in active])
        pts = np.array([CENTER + m * axis(q["k"]) for m, q in zip(mid, active)])
        labels = bank(f"bisect{it}", pts)["visibility"]
        for q, m, y in zip(active, mid, labels):
            if y < 0:
                q["valid"] = False
            else:
                q["lo" if y == q["left"] else "hi"] = m
    name = f"capture{SPINS.index(spin)}" + (
        "" if full else f"_{tol:g}_{horizon}"
    )
    df = pd.DataFrame(rows)
    df["radius"] = (df.lo + df.hi) / 2
    df["width"] = df.hi - df.lo
    csv(BC / (name + ".csv"), df)
    print(name, bank.calls, df.to_string(index=False), flush=True)


def csv(path, df):
    content = df.to_csv(index=False)
    if path.exists():
        equal(content, path.read_text())
    else:
        with path.open("x") as fobj:
            fobj.write(content)


def survey(resume):
    for spin in SPINS:
        bracket(spin, 1e-6, 500, resume)


def log_offsets(floor):
    outer = 2.0
    n = int(np.ceil(np.log10(outer / floor) * 16))
    return np.geomspace(outer, floor, n * 8 + 1)


def geometry(spin):
    idx = SPINS.index(spin)
    return pd.read_csv(
        BC / f"capture{idx}_1e-10_2000.csv", float_precision="round_trip"
    )


def layout(spin):
    rows = []
    br = geometry(spin)
    for k in range(8):
        samples = {}
        for i, t in enumerate(uniform(k, 8)):
            samples[t] = 16 if i % 2 == 0 else 128
        for q in br[(br.k == k) & br.valid].itertuples():
            for i, off in enumerate(log_offsets(max(1e-6, 10 * q.width))):
                t = q.radius + (1 if q.right == 1 else -1) * off
                if 0 <= t <= end(k):
                    level = next(
                        level
                        for level in [16, 32, 64, 128]
                        if i % (128 // level) == 0
                    )
                    samples[t] = min(level, samples.get(t, 128))
        rows.extend((k, t, level) for t, level in sorted(samples.items()))
    return pd.DataFrame(rows, columns=["k", "radius", "level"])


def coords(df):
    return CENTER + df.radius.to_numpy()[:, None] * np.array(
        [axis(k) for k in df.k]
    )


def measures(df, data):
    valid = (data["visibility"] == 1) & data["BeamValid"].astype(bool)
    S = data["SkyJacobian"][valid]
    A = data["PixelJacobian"][valid]
    n = data["SkyDirection"][valid]
    pi = data["State"][valid, 3:6]
    close(-pi / np.linalg.norm(pi, axis=1)[:, None], n, atol=1e-10)
    det = np.einsum("ij,ij->i", n, np.cross(S[:, :, 0], S[:, :, 1]))
    sv = np.linalg.svd(S, compute_uv=False)
    scale = np.maximum(1, sv[:, 0] ** 2)
    close((abs(det) - sv.prod(1)) / scale, 0, atol=2e-12)
    close((det - data["AngularDeterminant"][valid]) / scale, 0, atol=2e-12)
    J = S @ A
    jac = np.linalg.det(A)
    equal((jac > 0).all(), True)
    df = df.copy().reset_index(drop=True)
    for name in ("visibility", "Time", "BeamReason", "RayStatus", "BeamValid"):
        df[name] = data[name]
    for col, name in enumerate("xyz"):
        df[name] = data["SkyDirection"][:, col]
    for name, val in dict(
        D=det,
        screen=det * jac,
        projection=jac,
        s1=sv[:, 0],
        s2=sv[:, 1],
        ratio=sv[:, 1] / sv[:, 0],
        J00=J[:, 0, 0],
        J01=J[:, 0, 1],
        J10=J[:, 1, 0],
        J11=J[:, 1, 1],
        J20=J[:, 2, 0],
        J21=J[:, 2, 1],
    ).items():
        df[name] = np.nan
        df.loc[valid, name] = val
    return df


def scan(resume):
    grids = [layout(spin) for spin in SPINS]
    print("initial tangent plan", list(map(len, grids)), flush=True)
    assert sum(map(len, grids)) < 75000
    for idx, (spin, df) in enumerate(zip(SPINS, grids)):
        bank = Bank(spin, horizon=2000, kind="T", resume=resume)
        out = measures(df, bank("grid", coords(df)))
        csv(BC / f"scan{idx}.csv", out)
        print(idx, out.groupby("k").D.count(), bank.calls, flush=True)


def read_grid(i):
    return pd.read_csv(BC / f"scan{i}.csv", float_precision="round_trip")


def changes(y):
    return np.flatnonzero(
        np.isfinite(y[:-1])
        & np.isfinite(y[1:])
        & (np.sign(y[:-1]) != np.sign(y[1:]))
    )


def brackets(grid):
    rows = []
    for k, g in grid.groupby("k"):
        t = g.radius.to_numpy()
        y = g.screen.to_numpy()
        for j in changes(y):
            rows.append(
                dict(k=k, lo=t[j], hi=t[j + 1], sign=int(np.sign(y[j])))
            )
    return pd.DataFrame(rows, columns=["k", "lo", "hi", "sign"])


def suspicious(grid):
    # Include adjacent same-sign intervals around local minima.
    rows = []
    for k, g in grid.groupby("k"):
        z = g.s2.to_numpy()
        n = g[["x", "y", "z"]].to_numpy()
        t = g.radius.to_numpy()
        minima = np.flatnonzero((z[1:-1] <= z[2:]) & (z[1:-1] < z[:-2])) + 1
        rapid = np.flatnonzero(e.angle(n[1:], n[:-1]) > 0.3)
        for i in sorted(set(np.r_[minima - 1, minima, rapid])):
            rows.append((k, 0.5 * (t[i] + t[i + 1])))
    return pd.DataFrame(rows, columns=["k", "radius"])


def append_cache(bank, tag):
    for path in sorted(BC.glob(bank.prefix + tag + "*.npz")):
        m = b.read(path.with_suffix(".json"))
        equal(m["key"], bank.key)
        b.receipt(path, len(m["launch"]), m["digest"])
        data = dict(np.load(path))
        equal(data["identity"], m["launch"])
        for j, row in enumerate(data["identity"]):
            key = tuple(row[[0, 2, 3]])
            if key in bank.seen:
                raise ValueError("duplicate key")
            bank.seen[key] = (len(bank.blocks), j)
        bank.blocks.append(data)


def observe(bank, tag, df):
    if not len(df):
        return df
    return measures(df, bank(tag, coords(df)))


def bisect(bank, df, name, iterations):
    work = df.copy().reset_index(drop=True)
    work["valid"] = True
    history = []
    for it in range(iterations):
        active = work[work.valid & ((work.hi - work.lo) > 2e-8)]
        if active.empty:
            break
        mid = active[["k"]].copy()
        mid["radius"] = (active.lo + active.hi) * 0.5
        vals = observe(bank, f"{name}{it:02d}", mid)
        history.append(vals)
        for idx, rec in zip(active.index, vals.itertuples()):
            if not np.isfinite(rec.screen):
                work.loc[idx, "valid"] = False
            else:
                key = (
                    "lo"
                    if np.sign(rec.screen) == work.loc[idx, "sign"]
                    else "hi"
                )
                work.loc[idx, key] = rec.radius
    work["radius"] = (work.lo + work.hi) * 0.5
    return work, (
        pd.concat(history, ignore_index=True) if history else pd.DataFrame()
    )


def refine(resume):
    for i, spin in enumerate(SPINS):
        bank = Bank(spin, horizon=2000, kind="T", resume=resume, initial=False)
        append_cache(bank, "grid")
        grid = read_grid(i)
        extra = observe(bank, "extra", suspicious(grid))
        comb = pd.concat([grid, extra]).sort_values(["k", "radius"])
        csv(BC / f"extra{i}.csv", extra)
        found = brackets(comb)
        print("brackets", i, len(found), "extra", len(extra), flush=True)
        work, history = bisect(bank, found, "root", 16)
        csv(BC / f"history{i}.csv", history)
        for level in (16, 32, 64, 128):
            prev = brackets(grid[grid.level <= level])
            work[f"stable{level}"] = [
                int(
                    (
                        (prev.k == row.k)
                        & (prev.lo <= row.radius)
                        & (prev.hi >= row.radius)
                        & (prev.sign == row.sign)
                    ).sum()
                    == 1
                )
                for row in work.itertuples()
            ]
        csv(BC / f"roots{i}.csv", work)
        print("refinement", i, bank.calls, flush=True)


def differential(bank, tag, points, step):
    delta = step[:, None, None] * np.array(
        [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
    )
    data = bank(tag, (points[:, None, :] + delta).reshape(-1, 2))
    n = data["SkyDirection"].reshape(-1, 4, 3)
    ok = (data["visibility"].reshape(-1, 4) == 1).all(1)
    columns = np.stack([n[:, 0] - n[:, 1], n[:, 2] - n[:, 3]], 2) / (
        2 * step[:, None, None]
    )
    columns[~ok] = np.nan
    return columns


def flank_checks(tangent, ordinary, probes, tag):
    pos = coords(probes)
    data = tangent(tag, pos)
    rows = measures(probes, data)
    J = data["SkyJacobian"] @ data["PixelJacobian"]
    valid = np.isfinite(rows.D.to_numpy())
    good = valid.copy()
    prev = np.zeros(len(pos))
    for i in range(4):
        step = np.minimum(1e-3, probes.delta.to_numpy() * 0.1) * 4.0 ** (-i)
        cols = differential(ordinary, tag + str(i), pos, step)
        det = np.einsum(
            "ij,ij->i",
            data["SkyDirection"],
            np.cross(cols[:, :, 0], cols[:, :, 1]),
        )
        sv = np.full(len(pos), np.nan)
        ok = np.isfinite(cols).all((1, 2)) & valid
        sv[ok] = np.linalg.svd(cols[ok], compute_uv=False)[:, 1]
        rows[f"h{i}"] = step
        rows[f"det{i}"] = det
        rows[f"small{i}"] = sv
        for j in (0, 1):
            rows[f"err{i}{j}"] = np.linalg.norm(
                cols[:, :, j] - J[:, :, j], axis=1
            ) / np.maximum(np.linalg.norm(J[:, :, j], axis=1), 1e-20)
        stable = (
            (det * rows.screen > 0)
            & (abs(det - rows.screen) < 0.25 * abs(rows.screen))
            & (rows[f"err{i}0"] < 0.02)
            & (rows[f"err{i}1"] < 0.02)
        )
        if i == 0:
            good[:] = False
        good |= np.asarray(stable) & (prev > 0)
        prev = np.asarray(stable)
    rows["fd"] = good
    return rows


def fields(i):
    energy = defaultdict(float)
    if i == 0:
        sc = w.frozen(60)
    else:
        with patch.multiple(d, ROOT=DONOR if i == 2 else d.ROOT), d.active():
            p = b.pop()
            plan = b.planned()
            beams = b.load_base()
            study = b.study(plan, plan)
            sets = [[], list(range(plan["K"]))]
            fs = [r.union_frame(beams, study, s, p["mask"]) for s in sets]
            search = d.x.Search(fs, np.array(plan["identities"]), sets)
            grid = np.rint((search.xy + search.off) * 6).astype(int)
            meshes = {
                arm: w.Mesh(grid[ix], search.label[ix])
                for arm, ix in zip(["B", "E66"], search.index)
            }
            search.fs = [fs[0]] * d.x.NAMES.index("E66") + [fs[1]]
            sc = SimpleNamespace(search=search, mesh=meshes)
    for arm in ("B", "E66"):
        field = e.Field(sc, arm, energy)
        field.mat = field.index.footprints["SkyMap"]
        field.basis = field.index.footprints["Basis"]
        yield arm, field


def mapped(field, owner, points):
    disp = points - field.z[owner]
    n = field.rows["SkyDirection"][owner]
    mat = field.mat[owner]
    t = field.basis[owner].transpose(0, 2, 1) @ mat
    return exponential(n, t, disp)


def exponential(n, t, disp):
    d = np.einsum("nij,nj->ni", t, disp)
    length = np.linalg.norm(d, axis=1)[:, None]
    u = d / np.where(length > 0, length, 1.0)
    ratio = np.sinc(length / np.pi)
    co, si = np.cos(length), np.sin(length)
    out = n * co + u * si
    rad = (co - ratio) * u - si * n
    jac = ratio[:, :, None] * t + rad[:, :, None] * (u[:, None, :] @ t)
    det = np.einsum("ni,ni->n", out, np.cross(jac[:, :, 0], jac[:, :, 1]))
    return out, jac, det


def predict(field, points):
    keys = encode(points)
    ids = keys[:, 0].astype(int)
    parts = []
    for p in np.unique(ids):
        index = np.flatnonzero(ids == p)
        parts.append((index, field.evaluate(p, keys[index, 1:])))
    order = np.argsort(np.concatenate([idx for idx, _ in parts]))

    def cat(name):
        return np.concatenate([data[name] for _, data in parts])[order]

    lab = cat("lab")
    for j, name in [(0, "R0"), (1, "D1"), (3, "D3")]:
        row = cat("owner")[:, j]
        vis = lab[:, int(j > 0)]
        ok = (vis == 1) & field.usable[row]
        n = cat("direction")[:, j]
        det = np.full(len(points), np.nan)
        sv = det.copy()
        if ok.any():
            out, jac, det[ok] = mapped(field, row[ok], points[ok])
            close(out, n[ok], atol=1e-9)
            sv[ok] = np.linalg.svd(jac, compute_uv=False)[:, 1]
        yield name, pd.DataFrame(
            dict(
                owner=row,
                ray=field.p[row],
                sid=field.sid[row],
                visible=vis,
                ok=ok,
                base=lab[:, 0],
                face=cat("face"),
                parent=ids,
                mask=field.index.mask_code[ids],
                det=det,
                small=sv,
                x=n[:, 0],
                y=n[:, 1],
                z=n[:, 2],
                extent=cat("extent")[:, j],
            )
        )


def zeros(a, b, c):
    if a == 0:
        return [] if b == 0 else [-c / b]
    discriminant = b * b - 4 * a * c
    if discriminant < 0:
        return []
    h = -0.5 * (b + np.copysign(np.sqrt(discriminant), b))
    return [h / a, c / h] if h else [0.0]


def breaks(field, k):
    # A nearest site at any point in a cell is within one cell
    # length of the nearest distance at the midpoint.
    u = axis(k)
    grid = uniform(k)
    cuts = list(grid)
    for a in u:
        if a:
            cuts.extend(np.arange(1, 65) / abs(a))
    mid = (grid[1:] + grid[:-1]) / 2
    xy = radial(k, mid)
    for selector, (ids, tree) in enumerate(field.trees):
        dist = tree.query(xy)[0]
        for j, pool in enumerate(tree.query_ball_point(xy, dist + 0.250000001)):
            if selector and dist[j] > 2.0:
                continue
            for m, l in itertools.combinations(ids[pool], 2):
                left = field.z[m] - xy[j]
                right = field.z[l] - xy[j]
                slope = 2 * ((left - right) @ u)
                if abs(slope) > 1e-12:
                    x = (left @ left - right @ right) / slope
                    if abs(x) < 0.126:
                        cuts.append(mid[j] + x)
    mesh = field.m
    # Intersect line with simplices and with the R1 contour.
    mat = mesh.affine[:, 2:].reshape(-1, 2, 2)
    intercept = np.einsum("nij,nj->ni", mat, CENTER - mesh.affine[:, :2])
    slope = mat @ u
    c0 = np.c_[1 - intercept.sum(1), intercept]
    c1 = np.c_[-slope.sum(1), slope]
    with np.errstate(divide="ignore", invalid="ignore"):
        t = -c0 / c1
    lo = np.maximum(0, np.max(np.where(c1 > 1e-12, t, -np.inf), 1))
    hi = np.minimum(end(k), np.min(np.where(c1 < -1e-12, t, np.inf), 1))
    hit = (hi > lo) & ~((abs(c1) < 1e-12) & (c0 < -1e-10)).any(1)
    cuts.extend(lo[hit])
    cuts.extend(hi[hit])
    for face in np.flatnonzero(hit):
        if mesh.mixed[face]:
            slope = c1[face] @ mesh.scores[face]
            if abs(slope) > 1e-12:
                cuts.append((1e-11 - c0[face] @ mesh.scores[face]) / slope)
        tri = field.grid[mesh.tri[face]]

        def poly(row):
            a = field.mat[row] @ u
            b = field.mat[row] @ (radial(k, [lo[face]])[0] - field.z[row])
            return np.array([a @ a, 2 * a @ b, b @ b])

        for m, l in itertools.combinations(tri[field.usable[tri]], 2):
            for root in zeros(*(poly(m) - poly(l))):
                if 0 < root < hi[face] - lo[face]:
                    cuts.append(root + lo[face])
    x = np.unique(np.clip(cuts, 0, end(k)))
    return x[np.r_[np.diff(x) > 1e-10, True]]


def rings(field, k, owner, left, right):
    a = field.mat[owner] @ axis(k)
    b = field.mat[owner] @ (CENTER + left * axis(k) - field.z[owner])
    upper = max(np.linalg.norm(b), np.linalg.norm(b + (right - left) * a))
    for j in range(1, int(upper / np.pi) + 1):
        for x in zeros(a @ a, 2 * a @ b, b @ b - (j * np.pi) ** 2):
            if 0 < x < right - left:
                yield left + x, j


def jump_kind(ok, vis, angle):
    if vis[0] != vis[1]:
        return "visibility"
    if not all(ok):
        return "unavailable" if vis[0] else "capture"
    return "jump" if angle > 1e-7 else "continuous"


def pieces(field, k, cuts):
    mid = (cuts[:-1] + cuts[1:]) * 0.5
    for method, df in predict(field, radial(k, mid)):
        # Ignore face boundaries if they don't change the actual rule.
        group = df[["owner", "visible", "base", "ok"]].to_numpy(int)
        ends = np.r_[
            0, np.flatnonzero(np.diff(group, axis=0).any(1)) + 1, len(mid)
        ]
        seg = df.iloc[ends[:-1]].copy().reset_index(drop=True)
        seg["lo"] = cuts[ends[:-1]]
        seg["hi"] = cuts[ends[1:]]
        seams = []
        roots = []
        for j, q in enumerate(seg.itertuples()):
            if q.ok:
                for radius, m in rings(field, k, q.owner, q.lo, q.hi):
                    step = min(
                        1e-7,
                        (radius - q.lo) / 2,
                        (q.hi - radius) / 2,
                        0.1 / max(np.linalg.norm(field.mat[q.owner]), 1),
                    )
                    _, _, det = mapped(
                        field,
                        np.repeat(q.owner, 2),
                        radial(k, [radius - step, radius + step]),
                    )
                    roots.append(
                        dict(
                            radius=radius,
                            order=m,
                            owner=q.owner,
                            left=np.sign(det[0]),
                            right=np.sign(det[1]),
                            isolated=step > 1e-10,
                        )
                    )
            if not j:
                continue
            pair = seg.iloc[j - 1 : j + 1]
            angle = np.nan
            signs = [np.nan, np.nan]
            jumps = []
            if pair.ok.all():
                for delta in (1e-4, 1e-6, 0.0):
                    h = min(delta, (pair.hi - pair.lo).min() / 3)
                    n, _, det = mapped(
                        field,
                        pair.owner.to_numpy(),
                        radial(k, [q.lo - h, q.lo + h]),
                    )
                    jumps.append(e.angle(n[:1], n[1:])[0])
                angle = jumps[-1]
                signs = np.sign(det)
            else:
                jumps = [np.nan] * 3
            seams.append(
                dict(
                    radius=q.lo,
                    before=pair.owner.iloc[0],
                    after=q.owner,
                    baseBefore=pair.base.iloc[0],
                    baseAfter=q.base,
                    fromVis=pair.visible.iloc[0],
                    toVis=q.visible,
                    kind=jump_kind(pair.ok, pair.visible.to_numpy(), angle),
                    jump=angle,
                    coarse=jumps[0],
                    fine=jumps[1],
                    left=signs[0],
                    right=signs[1],
                )
            )
        yield method, seg, seams, roots


def reconstruct():
    tables = defaultdict(list)
    for i in range(3):
        for arm, field in fields(i):
            for k in range(8):
                cuts = breaks(field, k)
                for method, seg, seams, roots in pieces(field, k, cuts):
                    for name, rows in [
                        ("pieces", seg),
                        ("switches", seams),
                        ("rings", roots),
                    ]:
                        if len(rows):
                            tables[name].append(
                                pd.DataFrame(rows).assign(
                                    i=i, arm=arm, k=k, method=method
                                )
                            )
                print(i, arm, k, len(cuts), flush=True)
    for name, parts in tables.items():
        csv(BC / (name + ".csv"), pd.concat(parts, ignore_index=True))


def table(name):
    return pd.read_csv(BC / (name + ".csv"), float_precision="round_trip")


def separation(q):
    return np.minimum(
        (q.radius - q.radius.shift()).fillna(np.inf),
        (q.radius.shift(-1) - q.radius).fillna(np.inf),
    )


def candidates(i):
    q = table(f"roots{i}")
    q["distance"] = q.radius - geometry(SPINS[i]).radius.to_numpy()[q.k]
    q["separation"] = q.groupby("k").radius.transform(
        lambda x: np.minimum(
            x.diff().fillna(np.inf), -x.diff(-1).fillna(-np.inf)
        )
    )
    q["limit"] = np.minimum(0.001, 0.1 * q.separation)
    # Bound a flank by local angular speed as well as root spacing.
    history = table(f"history{i}")
    speeds = []
    for row in q.itertuples():
        history_k = history[history.k == row.k]
        tip = history_k.loc[(history_k.radius - row.radius).abs().idxmin()]
        J = (
            tip[["J00", "J01", "J10", "J11", "J20", "J21"]]
            .to_numpy(float)
            .reshape(3, 2)
        )
        speeds.append(np.linalg.norm(J @ axis(row.k)))
    q["delta"] = np.minimum(
        0.8 * q.limit,
        np.minimum(
            0.065 * np.maximum(1e-6, q.distance),
            0.12 / np.maximum(1.0, np.nan_to_num(speeds, nan=1.0e10)),
        ),
    )
    q["id"] = np.arange(len(q))
    return q


def verify(resume):
    for i, spin in enumerate(SPINS):
        q = candidates(i)
        print("candidates", i, len(q), flush=True)
        budget("T", 6 * len(q), False)
        budget("R", 64 * len(q), False)
        q["uncertainty"] = q.delta + (q.hi - q.lo) / 2
        q["resolved"] = (
            q.valid
            & (q.uncertainty <= q.limit)
            & (q.distance > q.uncertainty)
            & (q.stable32 * q.stable64 * q.stable128 == 1)
        )
        for rank, tol in enumerate((1e-8, 1e-10)):
            t = Bank(spin, tol, 2000, "T", resume, False)
            o = Bank(spin, tol, 2000, "R", resume, False)
            for tag in ("survey", "bisect"):
                append_cache(o, tag)
            probes = pd.concat(
                [
                    q[["id", "k", "delta"]].assign(
                        side=j, radius=q.radius + j * q.delta
                    )
                    for j in [-1, 1]
                ],
                ignore_index=True,
            )
            # Tighten even if the coarser flanks fail.
            result = flank_checks(t, o, probes, "flank")
            center = observe(t, "middle", q[["id", "k", "radius"]])
            csv(BC / f"mid{i}_{rank}.csv", center)
            csv(BC / f"flanks{i}_{rank}.csv", result)
            a, b1 = np.split(result.screen.to_numpy(), 2)
            left, right = np.split(result[["x", "y", "z"]].to_numpy(), 2)
            n = center[["x", "y", "z"]].to_numpy()
            q[f"variation{rank}"] = np.maximum(
                e.angle(left, n), e.angle(n, right)
            )
            q[f"parity{rank}"] = (a * q.sign > 0) & (b1 * q.sign < 0)
            q[f"fd{rank}"] = result.fd.to_numpy().reshape(2, -1).all(0)
            q[f"drift{rank}"] = q.delta * (a + b1) / (a - b1)
            q["resolved"] &= (
                q[f"parity{rank}"]
                & (q[f"variation{rank}"] < 0.3)
                & np.isfinite(center.D)
            )
            if rank:
                q["resolved"] &= q[f"fd{rank}"]
            print(
                "checks", rank, t.calls, o.calls, q.resolved.sum(), flush=True
            )
        csv(BC / f"reference{i}.csv", q)


def subset(df, i, k, arm, method):
    return df[
        (df.i == i) & (df.k == k) & (df.arm == arm) & (df.method == method)
    ].sort_values("radius")


def matching(q, ring):
    root = q[q.resolved].sort_values("radius").copy()
    root["tolerance"] = np.minimum(0.05, separation(root) / 4)
    root["match"] = np.nan
    ring = ring.copy()
    ring["match"] = np.nan
    for ix, row in root.iterrows():
        cost = abs(ring.radius - row.radius)
        valid = (
            (~ring.seam)
            & (ring.left == row.sign)
            & (ring.right == -row.sign)
            & ring.isolated
            & (cost + row.uncertainty + 1e-10 <= row.tolerance)
        )
        if valid.any():
            best = cost[valid].idxmin()
            root.loc[ix, "match"] = ring.loc[best, "radius"]
            ring.loc[best, "match"] = row.radius
    root["shift"] = root.match - root.radius
    return root, ring


def point_audit(field, k, pts, segments):
    xy = radial(k, pts)
    out = segments.iloc[np.searchsorted(segments.hi.to_numpy(), pts)]
    row = out.owner.to_numpy()
    d0, jac, det = mapped(field, row, xy)
    h = 1e-7
    for col, step in enumerate(np.eye(2) * h):
        delta = (
            mapped(field, row, xy + step)[0] - mapped(field, row, xy - step)[0]
        )
        close(delta / (2 * h), jac[:, :, col], rtol=2e-5, atol=2e-6)
    return d0, det


def compare():
    rings = table("lateral")
    pieces = table("pieces")
    switches = table("switches")
    summary = []
    matched = []
    extra = []
    points = []
    strata = []
    for i, spin in enumerate(SPINS):
        grid = read_grid(i)
        ref = table(f"reference{i}")
        br = geometry(spin)
        for arm, field in fields(i):
            for k, g in grid.groupby("k"):
                q = ref[ref.k == k]
                anchor = br.radius.iloc[k]
                g = g.reset_index(drop=True)
                t = g.radius.to_numpy()
                truth = g.visibility.to_numpy()
                outer = np.isin(t, uniform(k, 8))
                for method, data in predict(field, coords(g)):
                    info = dict(i=i, k=k, arm=arm, method=method)
                    sw = subset(switches, i, k, arm, method)
                    seg = pieces[
                        (pieces.i == i)
                        & (pieces.k == k)
                        & (pieces.arm == arm)
                        & (pieces.method == method)
                    ].sort_values("lo")
                    roots, other = matching(q, subset(rings, i, k, arm, method))
                    checks = transverse(field, k, roots.radius, method)
                    for key in checks:
                        roots[key] = checks[key].to_numpy()
                    # Check segments against independent assignments.
                    interval = seg.iloc[
                        np.searchsorted(seg.hi.to_numpy(), t)
                    ].reset_index(drop=True)
                    inside = np.minimum(t - interval.lo, interval.hi - t) > 1e-9
                    disagree = inside & (
                        (interval.owner != data.owner)
                        | (interval.visible != data.visible)
                    )
                    data["disagree"] = disagree
                    data["pieceOwner"] = interval.owner
                    data["pieceVisible"] = interval.visible
                    data["distanceDiff"] = np.linalg.norm(
                        coords(g) - field.z[interval.owner], axis=1
                    ) - np.linalg.norm(coords(g) - field.z[data.owner], axis=1)
                    valid = (truth == 1) & data.ok
                    angle = e.angle(
                        g[["x", "y", "z"]].to_numpy(),
                        data[["x", "y", "z"]].to_numpy(),
                    )
                    data["angle"] = np.where(valid, angle, np.nan)
                    data["radius"] = t
                    data["uniform"] = outer
                    data["truth"] = truth
                    data["fc"] = (truth == 1) & (data.visible == 0)
                    data["fs"] = (truth == 0) & (data.visible == 1)
                    data["unavailable"] = (data.visible == 1) & ~data.ok
                    data["parityError"] = valid & (g.screen * data.det < 0)
                    points.append(data.assign(**info))
                    for (uni, mask), s in data.groupby(["uniform", "mask"]):
                        strata.append(
                            dict(
                                **info,
                                uniform=uni,
                                mask=mask,
                                n=len(s),
                                fc=s.fc.sum(),
                                fs=s.fs.sum(),
                                unknown=(s.truth < 0).sum(),
                                unavailable=s.unavailable.sum(),
                                sky=s.angle.count(),
                                rms=np.sqrt((s.angle**2).mean()),
                                parity=s.parityError.sum(),
                            )
                        )
                    jumps = sw[sw.kind == "jump"]
                    transition = sw[sw.kind == "visibility"]
                    equal(len(transition), 1)
                    # Treat the inner poorly conditioned band as unresolved.
                    dubious = q[~q.resolved]
                    edge = max(
                        [anchor + 0.0001]
                        + (dubious.radius + dubious.uncertainty).tolist()
                    )
                    other["distance"] = other.radius - anchor
                    other["classification"] = np.select(
                        [
                            other.match.notna(),
                            other.radius < br.lo.iloc[k],
                            (other.radius <= edge)
                            | other.seam
                            | ~other.isolated
                            | (other.left * other.right >= 0),
                        ],
                        ["matched", "falseSky", "unresolved"],
                        default="extra",
                    )
                    for ix, row in roots.iterrows():
                        segrow = seg.iloc[
                            np.searchsorted(seg.hi.to_numpy(), row.radius)
                        ]
                        roots.loc[ix, "prediction"] = segrow.visible
                        roots.loc[ix, "owner"] = segrow.owner
                    matched.append(roots.assign(**info))
                    extra.append(other.assign(**info))
                    u = data[outer]
                    signs = lambda seq: "".join(
                        "+" if v > 0 else "-" for v in seq
                    )
                    summary.append(
                        dict(
                            **info,
                            capture=anchor,
                            shift=transition.radius.iloc[0] - anchor,
                            reference=len(roots),
                            uncertain=len(dubious),
                            nearest=separation(roots).min(),
                            first=roots.distance.min(),
                            leftSigns=signs(roots.sign),
                            reconSigns=signs(other.left),
                            matched=roots.match.count(),
                            miss=roots.match.isna().sum(),
                            rings=len(other),
                            extra=(other.classification == "extra").sum(),
                            falseRings=(
                                other.classification == "falseSky"
                            ).sum(),
                            ambiguous=(
                                other.classification == "unresolved"
                            ).sum(),
                            jumps=len(jumps),
                            maxJump=jumps.jump.max(),
                            jumpFlips=(jumps.left * jumps.right < 0).sum(),
                            fc=data.fc.sum(),
                            fs=data.fs.sum(),
                            rms=np.sqrt((data.angle**2).mean()),
                            uniformRMS=np.sqrt((u.angle**2).mean()),
                            disagree=disagree.sum(),
                            unavailable=data.unavailable.sum(),
                        )
                    )
                    ok = seg[seg.ok & ((seg.hi - seg.lo) > 1e-5)]
                    point_audit(field, k, ((ok.hi + ok.lo) / 2).to_numpy(), seg)
    for name, rows in dict(summary=summary, strata=strata).items():
        csv(BC / (name + ".csv"), pd.DataFrame(rows))
    for name, parts in dict(
        matched=matched, extraRings=extra, points=points
    ).items():
        csv(BC / (name + ".csv"), pd.concat(parts, ignore_index=True))


def segmentation():
    pieces = table("pieces")
    results = []
    for i in range(3):
        grids = layout(SPINS[i])
        for arm, field in fields(i):
            for k, g in grids.groupby("k"):
                t = g.radius.to_numpy()
                for method, data in predict(field, coords(g)):
                    seg = pieces[
                        (pieces.i == i)
                        & (pieces.k == k)
                        & (pieces.arm == arm)
                        & (pieces.method == method)
                    ].sort_values("lo")
                    interval = seg.iloc[
                        np.searchsorted(seg.hi.to_numpy(), t)
                    ].reset_index(drop=True)
                    inside = np.minimum(t - interval.lo, interval.hi - t) > 1e-9
                    disagree = inside & (
                        (interval.owner != data.owner)
                        | (interval.visible != data.visible)
                    )
                    ok = seg[seg.ok & ((seg.hi - seg.lo) > 1e-5)]
                    point_audit(field, k, ((ok.hi + ok.lo) / 2).to_numpy(), seg)
                    if disagree.any() and method == "R0":
                        for j in np.flatnonzero(disagree):
                            a, b2 = field.z[[interval.owner[j], data.owner[j]]]
                            print(
                                i,
                                k,
                                t[j],
                                a,
                                b2,
                                axis(k) @ (a - b2),
                                (a - b2) @ ((a + b2) / 2 - CENTER),
                                interval.visible[j],
                                data.visible[j],
                                flush=True,
                            )
                    results.append(
                        dict(
                            i=i,
                            arm=arm,
                            k=k,
                            method=method,
                            mismatch=disagree.sum(),
                            sky=(disagree & data.ok).sum(),
                            fd=len(ok),
                        )
                    )
    out = pd.DataFrame(results)
    print(out.sum(numeric_only=True))
    csv(BC / "segmentation.csv", out)


def transverse(field, k, positions, method):
    if not len(positions):
        return pd.DataFrame(columns=["minus", "plus", "across", "seam"])
    center = radial(k, positions)
    normal = axis((k + 2) % 8)
    points = np.vstack(
        [center + h * normal for h in (-1e-7, 1e-7, -1e-9, 1e-9, 0)]
    )
    data = next(out for label, out in predict(field, points) if label == method)
    rows = data.owner.to_numpy().reshape(5, -1)
    valid = data.ok.to_numpy().reshape(5, -1)
    angle = np.full(len(positions), np.nan)
    both = valid[2] & valid[3]
    if both.any():
        a, b1 = [mapped(field, row[both], center[both])[0] for row in rows[2:4]]
        angle[both] = e.angle(a, b1)
    return pd.DataFrame(
        dict(
            minus=rows[2],
            plus=rows[3],
            across=angle,
            seam=(rows != rows[-1]).any(0) | (valid != valid[-1]).any(0),
            selected=rows[-1],
        )
    )


def lateral_tests():
    rings = table("rings")
    parts = []
    for i in range(3):
        for arm, field in fields(i):
            for k in range(8):
                for method in ("R0", "D1", "D3"):
                    group = subset(rings, i, k, arm, method)
                    if len(group):
                        checks = transverse(field, k, group.radius, method)
                        for key in checks:
                            group[key] = checks[key].to_numpy()
                        parts.append(group)
    csv(BC / "lateral.csv", pd.concat(parts, ignore_index=True))


def audit():
    log = []
    seen = set()
    lz = []
    for path in sorted(BC.glob("*.reserved")):
        group, tol, horizon, tag, chunk = path.stem.split("_")
        i = int(group[1])
        m = b.read(path.with_suffix(".json"))
        equal(m["protocol"], lock())
        equal(m["kind"], group[0])
        n = len(m["launch"])
        file = path.with_suffix(".npz")
        b.receipt(file, n, m["digest"])
        rec = b.read(path.with_suffix(".receipt"))
        equal(rec["count"], n)
        equal(d.x.pending(file, True), False)
        data = dict(np.load(file))
        equal(data["identity"], m["launch"])
        a = data["identity"]
        xy = b.h.positions(a[:, 0].astype(int)) + a[:, 2:]
        equal(encode(xy), a[:, [0, 2, 3]])
        for row in a:
            key = (group[0], m["key"], row[0], *row[2:])
            if key in seen:
                raise ValueError("duplicate physical identity")
            seen.add(key)
        if group[0] == "T":
            axes = data["LaunchAxes"]
            close(
                np.cross(axes[:, 0], axes[:, 1]),
                data["LaunchDirection"],
                atol=2e-12,
            )
            equal(data["SampleId"], a[:, 1])
            equal(data["PixelOffset"], a[:, 2:])
        elif tag == "survey" and tol == "1e-06" and horizon == "500":
            select = (xy[:, 1] == CENTER[1]) & (data["visibility"] == 1)
            state = data["State"][select]
            for x, z in zip(xy[select, 0], state):
                lz.append(dict(i=i, x=x, angular=z[0] * z[4] - z[1] * z[3]))
        log.append(
            dict(
                i=i,
                kind=group[0],
                tol=tol,
                horizon=horizon,
                stage=tag,
                chunk=chunk,
                n=n,
                seconds=rec["seconds"],
                unknown=(data["visibility"] < 0).sum(),
                path=str(file),
                sha=rec["sha"],
            )
        )
    df = pd.DataFrame(log)
    for kind in ("R", "T"):
        equal(budget(kind, 0, False), df[df.kind == kind].n.sum())
    csv(BC / "ledger.csv", df)
    csv(BC / "momentum.csv", pd.DataFrame(lz))
    print(df.groupby(["i", "kind"])[["n", "unknown", "seconds"]].sum())
    for stage in ("center", "round", "E"):
        donor(stage, True)
    print("Validated resume, zero new calls")


def figures():
    import matplotlib.pyplot as plt

    points = table("points")
    sw = table("switches")
    ring = table("extraRings")
    colors = ["#17354f", "#007f81", "#be4a18"]
    for i, spin in enumerate(SPINS):
        fig, axs = plt.subplots(
            4,
            2,
            figsize=(14, 9),
            sharex="col",
            layout="constrained",
            height_ratios=[3, 2, 1.5, 1.6],
        )
        grid = read_grid(i)
        ref = table(f"reference{i}")
        for col, k in enumerate([4, 0]):
            ax = axs[:, col]
            g = grid[grid.k == k]
            center = geometry(spin).radius.iloc[k]
            a = ref[ref.k == k]
            x = g.radius - center
            ax[0].set_title(
                ("Prograde" if k else "Retrograde")
                + f"    ·    capture at {center:.6f} px",
                loc="left",
            )
            ax[0].scatter(x, g.D, s=6, color=colors[0])
            ax[0].set_yscale("symlog", linthresh=10)
            ax[0].axhline(0, color="#86939b", lw=0.6)
            ax[1].scatter(x, g.s2, s=6, color=colors[0])
            ax[1].set_yscale("log")
            for panel in ax:
                panel.axvspan(-0.16, 0, color="#dce3eb", alpha=0.6)
                panel.set_xscale("symlog", linthresh=0.0003)
                panel.set_xlim(-0.16, 3.5)
                panel.set_xticks([-0.1, -0.01, -0.001, 0, 0.001, 0.01, 0.1, 1])
                panel.spines[["top", "right"]].set_visible(False)
                for row in a.itertuples():
                    color = colors[1] if row.resolved else "#999999"
                    panel.axvspan(
                        row.distance - row.uncertainty,
                        row.distance + row.uncertainty,
                        color=color,
                        alpha=0.28,
                    )
                    panel.axvline(
                        row.distance,
                        color=color,
                        ls="-" if row.resolved else ":",
                        lw=1.0,
                    )
            for j, method in enumerate(["R0", "D1", "D3"]):
                p = subset(points, i, k, "E66", method)
                s = subset(sw, i, k, "E66", method)
                h = subset(ring, i, k, "E66", method)
                sky = p[p.visible == 1]
                edge = s[s.kind == "visibility"].radius.item() - center
                ax[2].hlines(j, edge, 3.5, color=colors[1], lw=2)
                ax[2].scatter(
                    sky.radius - center,
                    np.full(len(sky), j),
                    s=4,
                    color=colors[1],
                )
                ax[2].scatter(
                    s.radius - center,
                    np.full(len(s), j),
                    marker="|",
                    s=85,
                    color=colors[0],
                )
                for seam, marker, color in [
                    (True, "|", "#ababab"),
                    (False, "x", colors[2]),
                ]:
                    xx = h[h.seam == seam].radius - center
                    ax[3].scatter(
                        xx,
                        np.full(len(xx), j),
                        marker=marker,
                        color=color,
                        s=24,
                    )
            for panel in ax[2:]:
                panel.set_yticks([0, 1, 2], ["R0", "D1", "D3"])
                panel.set_ylim(-0.5, 2.5)
            ax[3].set_xlabel(
                "Radius from capture (pixels, symmetric log scale)"
            )
        for panel, label in zip(
            axs[:, 0],
            ["Reference D", "Reference σ₂", "Sky / switches", "E66 reversals"],
        ):
            panel.set_ylabel(label)
        fig.suptitle(
            f"Kerr +{spin}   ·   60°   |   teal lines verified, dotted"
            " unresolved   |   × interior, gray ticks on seams"
        )
        fig.savefig(BC / f"cuts{i}.png", dpi=170)
        plt.close(fig)
    effects = pd.read_csv(ROOT / "a/results/effects.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for ax, stage in zip(axes, ["60_16", "90_32"]):
        for j, bit in enumerate([0, 1, 2, 4, 7]):
            row = effects[
                (effects.effect == f"R0to{bit}")
                & (effects.stage == stage)
                & (effects.sky == "checker")
            ].iloc[0]
            ax.plot(np.array([row.lo, row.hi]) * 1e15, [j, j], color=colors[0])
            ax.scatter(
                row["mean"] * 1e15,
                j,
                color=colors[2 if row["mean"] < 0 else 1],
                s=45,
                zorder=3,
            )
        ax.axvline(0, ls="--", color="gray", lw=1.0)
        ax.set_yticks(
            range(5), ["Hybrid", "Direction", "False sky", "Restore", "All"]
        )
        ax.set_title(
            "60° survey" if stage == "60_16" else "90° selected cohort"
        )
        ax.invert_yaxis()
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel("Reduction vs R0 (10⁻¹⁵), 95% intervals")
    fig.suptitle(
        "Plain checks   ·   E66   ·   positive favors the intervention"
    )
    fig.savefig(ROOT / "a/oracle.png", dpi=170)
    plt.close(fig)


def resume_all():
    # Rebuild the entire adaptive sequence. No tracer is constructed.
    def fake(spin, tol, horizon):
        prefix = f"R{SPINS.index(spin)}_{tol:g}_{horizon}_"
        key = b.read(BC / (prefix + "survey_000.json"))["key"]
        return key, None, None

    def reject(*args):
        raise ValueError("Resume attempted new work")

    with (
        patch.object(sys.modules[__name__], "binding", fake),
        patch.object(b, "reserve", reject),
    ):
        survey(True)
        for tol, horizon in [
            (1e-6, 2000),
            (1e-8, 500),
            (1e-8, 2000),
            (1e-10, 2000),
        ]:
            for spin in SPINS:
                bracket(spin, tol, horizon, True, False)
        scan(True)
        refine(True)
        verify(True)
    print("No integrations on regenerated requests")


def diagnostics():
    scans = []
    for i, spin in enumerate(SPINS):
        g = read_grid(i)
        extra = table(f"extra{i}")
        ref = table(f"reference{i}")
        tight = geometry(spin)
        for k, part in g.groupby("k"):
            anchor = tight.radius.iloc[k]
            merged = pd.concat([part, extra[extra.k == k]]).sort_values(
                "radius"
            )
            n = merged[["x", "y", "z"]].to_numpy()
            steps = e.angle(n[:-1], n[1:])
            q = ref[(ref.k == k) & ref.resolved]
            within = merged.s2.to_numpy()
            same = []
            for j in (
                np.flatnonzero(
                    (within[1:-1] < within[2:]) & (within[1:-1] <= within[:-2])
                )
                + 1
            ):
                values = merged.D.iloc[j - 1 : j + 2].to_numpy()
                if np.sign(values).min() == np.sign(values).max():
                    same.append(within[j])
            row = dict(
                i=i,
                k=k,
                capture=anchor,
                width=tight.width.iloc[k],
                firstValid=part[part.D.notna()].radius.min() - anchor,
                rapid=(steps > 0.3).sum(),
                minSame=min(same, default=np.nan),
                same=len(same),
                valid=part.D.count(),
                n=len(part),
                extra=len(merged) - len(part),
                roots=len(q),
                first=q.distance.min(),
                spacing=separation(q).min(),
                unknown=(part.visibility < 0).sum(),
                gap=part[part.D.notna()].radius.diff().max(),
                maxTime=abs(part.Time).max(),
            )
            for level in [16, 32, 64, 128]:
                row[f"level{level}"] = len(brackets(part[part.level <= level]))
            for suffix in ("", "_1e-06_2000", "_1e-08_500", "_1e-08_2000"):
                item = table(f"capture{i}" + suffix).iloc[k]
                row["drift" + suffix] = (
                    item.radius - anchor if item.valid else np.nan
                )
            scans.append(row)
    csv(BC / "cuts.csv", pd.DataFrame(scans))


if __name__ == "__main__":
    main()
