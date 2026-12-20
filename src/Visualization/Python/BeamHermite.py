# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Offline normalized triangular reconstructions on frozen Kerr cuts."""

import json
import math
import sys
import time
from functools import lru_cache
from itertools import permutations
from pathlib import Path
from unittest.mock import patch

import mpmath as mp
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamCritical as z
from spectre.Visualization import BeamDirections as e

ROOT = Path("out/critical7a5d1/run1")
ARMS = "LQH"
norm = np.linalg.norm
edges = [(0, 1), (1, 2), (2, 0)]


def dot(a, b):
    return (a * b).sum(-1)


def unit(x):
    return x / norm(x, axis=-1, keepdims=True)


def controls(x, n, t):
    q = []
    h = []
    for i, j in edges:
        a, b = [
            np.einsum(
                "...ij,...j->...i", t[..., u, :, :], x[..., v, :] - x[..., u, :]
            )
            for u, v in [(i, j), (j, i)]
        ]
        q.append((n[..., i, :] + n[..., j, :]) / 2 + (a + b) / 4)
        h.extend([n[..., i, :] + a / 3, n[..., j, :] + b / 3])
    return [
        n,
        np.concatenate([n, np.stack(q, -2)], -2),
        np.concatenate([n, np.stack(h + [sum(q) / 3], -2)], -2),
    ]


def powers(r):
    ids = [(i,) * r for i in range(3)]
    if r == 2:
        ids += edges
    if r == 3:
        ids += [(a, a, b) for i, j in edges for a, b in [(i, j), (j, i)]] + [
            (0, 1, 2)
        ]
    return ids


def basis(x, p):
    a = np.linalg.inv((x[..., 1:, :] - x[..., :1, :]).swapaxes(-1, -2))
    grad = np.concatenate([-a.sum(-2, keepdims=True), a], -2)
    return (
        np.einsum("...ij,...j->...i", grad, p - x[..., 0, :]) + [1, 0, 0],
        grad,
    )


def raw(r, C, b, g):
    f = j = 0
    for index, ids in enumerate(powers(r)):
        value = C[..., index, :]
        for perm in set(permutations(ids)):
            # Symmetric tensor. Each factor can be differentiated first.
            w = 1
            for i in perm[1:]:
                w = w * b[..., i]
            f = f + value * (w * b[..., perm[0]])[..., None]
            j = (
                j
                + value[..., None]
                * (r * w * g[..., perm[0], 0])[..., None, None]
                * np.array([1.0, 0.0])
                + value[..., None]
                * (r * w * g[..., perm[0], 1])[..., None, None]
                * np.array([0.0, 1.0])
            )
    return f, j


def normalize(f, j):
    a = norm(f, axis=-1)
    n = f / a[..., None]
    J = (j - n[..., None] * (n[..., None, :] @ j)) / a[..., None, None]
    d = dot(f, np.cross(j[..., 0], j[..., 1])) / a**3
    close(d, dot(n, np.cross(J[..., 0], J[..., 1])), rtol=2e-9, atol=1e-10)
    return n, J, d


def evaluate(m, r, idx, p):
    return normalize(*raw(r, m[ARMS[r - 1]][idx], *basis(m["x"][idx], p)))


def eligible(n, ctrl, valid):
    ok = np.array(valid, dtype=bool)
    axis = n.sum(-2)
    axis = axis / np.maximum(norm(axis, axis=-1, keepdims=True), 1e-100)
    margin = np.stack(
        [np.min(dot(x, axis[..., None, :]), axis=-1) for x in ctrl], -1
    )
    angle = np.stack([dot(n[..., i, :], n[..., j, :]) for i, j in edges], -1)
    chart = angle.min(-1) > 0
    return ok & chart & (margin > 1e-8).all(-1), chart, margin, angle


def build(a):
    if set(a) != set("xy tri label n t usable ids offset".split()):
        raise ValueError("donor schema")
    tri = a["tri"]
    x, n, t = [a[k][tri] for k in ["xy", "n", "t"]]
    labels = a["label"][tri]
    geom = x[:, 1:] - x[:, :1]
    valid = (
        (labels == 1).all(1)
        & a["usable"][tri].all(1)
        & (np.linalg.det(geom) != 0)
    )
    c = controls(x, n, t)
    ok, chart, margin, angle = eligible(n, c, valid)
    why = np.select(
        [
            (labels < 0).any(1),
            (labels == 0).all(1),
            (labels == 0).any(1),
            ~valid,
            ~chart,
            ~ok,
        ],
        ["conflict", "capture", "mixed", "invalid", "chart", "control"],
        default="native",
    )
    m = dict(x=x, ok=ok, why=why, **dict(zip(ARMS, c)))
    diag = dict(
        face=np.arange(len(x)),
        reason=why,
        cond=np.linalg.cond(geom),
        chart=chart,
        span=np.arccos(np.clip(angle.min(1), -1, 1)),
    )
    for r, name in enumerate(ARMS):
        diag[name + "Margin"] = margin[:, r]
        diag[name + "Pass"] = valid & chart & (margin[:, r] > 1e-8)
    parity = np.sign(dot(n, np.cross(t[..., 0], t[..., 1])))
    lengths = []
    for i in range(3):
        diag[f"parity{i}"] = parity[:, i]
    for i, j in permutations(range(3), 2):
        d = np.einsum("ijk,ik->ij", t[:, i], x[:, j] - x[:, i])
        length = norm(d, axis=1)
        pred = n[:, i] * np.cos(length[:, None]) + d * np.sinc(
            length[:, None] / np.pi
        )
        diag[f"error{i}{j}"] = e.angle(pred, n[:, j])
        lengths.append(length)
    diag["extent"] = np.max(lengths, 0)
    ix = np.flatnonzero(ok)
    for j in range(3):
        for r in (2, 3):
            y, J, _ = evaluate(m, r, ix, x[ix, j])
            close(y, n[ix, j], atol=1e-10)
            err = norm(J - t[ix, j], axis=(1, 2))
            diag[f"{ARMS[r-1]}slope{j}"] = np.full(len(x), np.nan)
            diag[f"{ARMS[r-1]}slope{j}"][ix] = err
            if r == 3:
                close(
                    err / np.maximum(1, norm(t[ix, j], axis=(1, 2))),
                    0,
                    atol=2e-10,
                )
    return m, pd.DataFrame(diag)


def load(file):
    return dict(np.load(file, allow_pickle=False))


def csv(file):
    return pd.read_csv(file, float_precision="round_trip")


def save(folder, key, a):
    np.savez(folder / (key + ".npz"), **a)


def write(folder, key, rows):
    pd.DataFrame(rows).to_csv(folder / (key + ".csv"), index=False)


def ingest(out):
    for i in range(4):
        if i == 3:
            field = e.Field(z.w.frozen(90), "E66", e.energies(90))
            fields = [("E66", field)]
        else:
            fields = z.fields(i)
        for arm, f in fields:
            key = str(i) + arm
            rows = f.rows
            idx = f.grid
            n = rows["SkyDirection"]
            t = rows["SkyJacobian"] @ rows["PixelJacobian"]
            good = f.usable
            close(
                t[good],
                (
                    f.index.footprints["Basis"][good].transpose(0, 2, 1)
                    @ f.index.footprints["SkyMap"][good]
                ),
                atol=1e-9,
            )
            close(norm(n[good], axis=1), 1, atol=1e-12)
            close(
                np.einsum("ni,nij->nj", n[good], t[good])
                / np.maximum(1, norm(t[good], axis=1)),
                0,
                atol=1e-10,
            )
            close(
                np.cross(
                    f.index.footprints["Basis"][good, 0],
                    f.index.footprints["Basis"][good, 1],
                ),
                n[good],
                atol=1e-10,
            )
            det = dot(n, np.cross(t[..., 0], t[..., 1]))
            close(
                det[good],
                dot(
                    n[good],
                    np.cross(
                        rows["SkyJacobian"][good, :, 0],
                        rows["SkyJacobian"][good, :, 1],
                    ),
                )
                * np.linalg.det(rows["PixelJacobian"][good]),
                rtol=1e-7,
                atol=1e-10,
            )
            eq((np.linalg.det(rows["PixelJacobian"][good]) > 0).all(), True)
            close(f.z[idx], f.m.xy, atol=2e-14, rtol=0)
            save(
                out,
                key,
                dict(
                    xy=f.m.xy,
                    tri=f.m.tri,
                    label=f.lab[idx],
                    n=n[idx],
                    t=t[idx],
                    usable=good[idx],
                    ids=np.c_[f.p, f.sid][idx],
                    offset=f.off[idx],
                ),
            )
            if i == 3:
                continue
            for k in range(8):
                cuts = z.breaks(f, k)
                xy = z.radial(k, (cuts[:-1] + cuts[1:]) / 2)
                base = dict(z.predict(f, xy))["D3"]
                base["lo"] = cuts[:-1]
                base["hi"] = cuts[1:]
                base["site"] = np.argsort(idx)[base.owner]
                eq(base.face.values, f.m.find(xy))
                roots = []
                for name, seg, seams, ring in z.pieces(f, k, cuts):
                    if name != "D3":
                        continue
                    if ring:
                        df = pd.DataFrame(ring)
                        check = z.transverse(f, k, df.radius, name)
                        df["seam"] = check.seam
                        roots = df.to_dict("records")
                write(out, key + str(k), base)
                (out / (key + str(k) + ".json")).write_text(
                    json.dumps(z.r._jsonable(roots))
                )
            print(key, len(idx), flush=True)


def digest(folder):
    return {
        p.name: z.b.sha(p) for p in sorted(folder.iterdir()) if p.name != "seal"
    }


def stage(name, fn, resume=False):
    final = ROOT / name
    deps = {
        key: z.b.sha(ROOT / key / "seal")
        for key in {
            "model": ["ingest"],
            "predict": ["ingest", "model"],
            "score": ["ingest", "model", "predict", "baseline", "synthetic"],
            "photo": ["model", "ingest", "baseline", "synthetic"],
        }.get(name, [])
    }
    for key in deps:
        eq(
            digest(ROOT / key),
            json.loads((ROOT / key / "seal").read_text())["files"],
        )
    deps["protocol"] = z.b.sha(ROOT / "lock")
    if final.exists() and resume:
        eq(
            json.loads((final / "seal").read_text()),
            dict(deps=deps, files=digest(final)),
        )
        print(name, "validated zero work")
        return
    tmp = ROOT / (name + "-" + str(time.time_ns()))
    tmp.mkdir()
    with z.c.d.offline():
        if name in ("model", "predict"):
            with (
                patch.object(z, "BC", ROOT / "absent"),
                patch.object(z, "table", side_effect=AssertionError),
                patch.object(z, "read_grid", side_effect=AssertionError),
            ):
                fn(tmp)
        else:
            fn(tmp)
    obj = dict(deps=deps, files=digest(tmp))
    (tmp / "seal").write_text(json.dumps(obj, sort_keys=True))
    if final.exists():
        eq(json.loads((final / "seal").read_text()), obj)
        eq(digest(final), obj["files"])
        print("cold match", name)
    else:
        tmp.rename(final)
    print(z.v._peak_memory(), flush=True)


def runner():
    for line in (ROOT / "lock").read_text().splitlines():
        sha, file = line.split()
        eq(z.b.sha(file), sha)
    for name in sys.argv[1:]:
        if name == "--resume":
            continue
        if (
            name
            not in "ingest model predict synthetic baseline score photo"
            " event_check recount summary figures".split()
        ):
            raise ValueError(name)
        stage(name, globals()[name], "--resume" in sys.argv)


def model(out):
    for file in sorted((ROOT / "ingest").glob("*.npz")):
        a = load(file)
        m, diag = build(a)
        save(out, file.stem, m)
        write(out, file.stem, diag)
        print(file.stem, diag.reason.value_counts().to_dict(), flush=True)
        ids = np.flatnonzero(m["ok"])[::131]
        p = m["x"][ids].mean(1)
        for r in (1, 2, 3):
            n, J, D = evaluate(m, r, ids, p)
            for h in [1e-5, 1e-6]:
                for j, step in enumerate(np.eye(2) * h):
                    fd = (
                        evaluate(m, r, ids, p + step)[0]
                        - evaluate(m, r, ids, p - step)[0]
                    ) / (2 * h)
                    close(fd, J[:, :, j], rtol=3e-6, atol=1e-7)


LD = np.longdouble


@lru_cache(None)
def interpolation(d):
    with mp.workdps(60):
        x = [mp.mpf(i) / d for i in range(d + 1)]
        B = mp.matrix(
            [
                [
                    math.comb(d, j) * v**j * (1 - v) ** (d - j)
                    for j in range(d + 1)
                ]
                for v in x
            ]
        )
        A = mp.matrix([[v**j for j in range(d + 1)] for v in x])
        return [
            np.array(
                [[str(v) for v in row] for row in (M**-1).tolist()], dtype=LD
            )
            for M in (A, B)
        ]


def coefficients(m, r, idx, p0, p1):
    d = 3 * r - 2
    x = m["x"][idx]
    b, g = basis(x, p0)
    end, _ = basis(x, p1)
    u = np.arange(d + 1, dtype=LD) / d
    lam = b[:, None, :] * (1 - u[:, None]) + end[:, None, :] * u[:, None]
    f, j = raw(
        r, m[ARMS[r - 1]][idx, None].astype(LD), lam, g[:, None].astype(LD)
    )
    v = dot(f, np.cross(j[..., 0], j[..., 1]))
    scale = np.max(
        norm(f, axis=-1) * norm(j[..., 0], axis=-1) * norm(j[..., 1], axis=-1),
        1,
    )
    A, B = interpolation(d)
    return v @ A.T, v @ B.T, scale


def isolate(a, b, scale):
    # Bernstein convex hull exclusion and dyadic subdivision.
    mag = np.max(abs(b))
    if mag <= max(1e-29, 1e-14 * scale):
        return [(0.0, 1.0, "flat", float(mag), 0.0)]
    b = b / mag
    a = a / mag
    reduced = np.polynomial.polynomial.polytrim(a, tol=1e-14)
    roots = np.polynomial.polynomial.polyroots(np.array(reduced, float))
    for j, x in enumerate(roots):
        if abs(x.imag) < 1e-6 and -0.01 < x.real < 1.01:
            y = LD(x.real)
            for _ in range(4):
                slope = np.polynomial.polynomial.polyval(
                    y, np.polynomial.polynomial.polyder(a)
                )
                if abs(slope) < 1e-10:
                    break
                y -= np.polynomial.polynomial.polyval(y, a) / slope
            roots[j] = y
    boxes = []

    def rec(c, l, h):
        if c.min() > 0 or c.max() < 0:
            return
        if h - l < 2e-12:
            boxes.append((l, h))
            return
        left, right = [], []
        while len(c):
            left.append(c[0])
            right.append(c[-1])
            c = (c[1:] + c[:-1]) / 2
        mid = (l + h) / 2
        rec(np.array(left), l, mid)
        rec(np.array(right[::-1]), mid, h)

    rec(b, 0.0, 1.0)
    for x in (0.0, 1.0):
        if abs(np.polynomial.polynomial.polyval(x, a)) < 1e-13:
            boxes.append((x, x))
    for x in roots:
        if (
            abs(x.imag) < 1e-6
            and 0 <= x.real <= 1
            and not any(l - 1e-7 < x.real < h + 1e-7 for l, h in boxes)
        ):
            boxes.append((x.real, x.real))
    groups = []
    for l, h in sorted(boxes):
        if groups and l <= groups[-1][1] + 3e-12:
            groups[-1][1] = h
        else:
            groups.append([l, h])
    ans = []
    for l, h in groups:
        x = (l + h) / 2
        slope = abs(
            np.polynomial.polynomial.polyval(
                x, np.polynomial.polynomial.polyder(a)
            )
        )
        res = abs(np.polynomial.polynomial.polyval(x, a))
        status = "simple"
        if min(x, 1 - x) < 1e-9:
            status = "endpoint"
        elif (
            h == l
            or slope < 1e-7
            or min(abs(roots - x), default=1) > 1e-7
            or res > 1e-9
        ):
            status = "multiple-or-uncertain"
        ans.append((l, h, status, float(res), float(slope)))
    return ans


def null_test(J, derivative):
    _, s, v = np.linalg.svd(J)
    a = abs(derivative(v[1]))
    return s[0], s[1], a


def fold(m, r, face, p, h):
    val, J, d = evaluate(m, r, face, p)

    def diff(u, step):
        return (
            evaluate(m, r, face, p + step * u)[2]
            - evaluate(m, r, face, p - step * u)[2]
        ) / (2 * step)

    s1, s2, a = null_test(J, lambda u: diff(u, h))
    b = null_test(J, lambda u: diff(u, h / 4))[2]
    return dict(
        s1=s1,
        s2=s2,
        nullDerivative=b,
        nullError=abs(a - b),
        generic=(
            s1 > 1e-10 and s2 < 1e-6 * s1 and b > max(1e-8, 10 * abs(a - b))
        ),
    )


def predict(out):
    pieces = []
    roots = []
    seams = []
    for file in sorted((ROOT / "ingest").glob("[012]*.npz")):
        key = file.stem
        m = load(ROOT / "model" / file.name)
        a = load(file)
        for k in range(8):
            seg = csv(file.with_name(key + str(k) + ".csv"))
            face = seg.face.values
            use = (face >= 0) & m["ok"][face] & (seg.visible.values == 1)
            lo = seg.lo.values
            hi = seg.hi.values
            meta = dict(i=int(key[0]), arm=key[1:], k=k)
            # Coalesce only identical patches or unchanged fallback owners.
            code = np.where(use, face, -1 - seg.site.values)
            ends = np.r_[
                0,
                np.flatnonzero(
                    (np.diff(code) != 0)
                    | (np.diff(seg.visible) != 0)
                    | (np.diff(face) != 0)
                    | (np.diff(seg.base) != 0)
                )
                + 1,
                len(seg),
            ]
            starts = ends[:-1]
            x = seg.iloc[starts].copy()
            x["hi"] = hi[ends[1:] - 1]
            x["native"] = use[starts]
            pieces.append(x.assign(**meta))
            x = x.reset_index(drop=True)
            for item in json.loads(
                file.with_name(key + str(k) + ".json").read_text()
            ):
                j = np.searchsorted(x.hi, item["radius"])
                if not x.native[j]:
                    roots.append(
                        dict(
                            **meta,
                            **item,
                            method="fallback",
                            face=x.face[j],
                            status="ring",
                            generic=False,
                        )
                    )
            ids = np.flatnonzero(x.native)
            for r, name in enumerate(ARMS, 1):
                p = x.iloc[ids]
                aa, bb, scale = coefficients(
                    m, r, p.face.values, z.radial(k, p.lo), z.radial(k, p.hi)
                )
                for j, ap, bp, s in zip(ids, aa, bb, scale):
                    for u, v, status, res, slope in isolate(ap, bp, s):
                        length = x.hi[j] - x.lo[j]
                        l = x.lo[j] + u * length
                        h = x.lo[j] + v * length
                        radius = (l + h) / 2
                        idx = x.face[j]
                        pos = z.radial(k, [radius])[0]
                        lam, g = basis(m["x"][idx], pos)
                        distance = np.min(lam / norm(g, axis=1))
                        step = max(
                            1e-10,
                            min(
                                1e-6,
                                distance / 4,
                                (radius - x.lo[j]) / 4,
                                (x.hi[j] - radius) / 4,
                            ),
                        )
                        signs = []
                        for delta in [step, step / 100]:
                            offsets = np.array(
                                [
                                    -z.axis(k),
                                    z.axis(k),
                                    -z.axis(k + 2 if k < 6 else k - 6),
                                    z.axis((k + 2) % 8),
                                ]
                            )
                            signs.extend(
                                np.sign(
                                    evaluate(m, r, idx, pos + delta * offsets)[
                                        2
                                    ]
                                )
                            )
                        info = fold(m, r, idx, pos, step)
                        seam = distance <= 1e-8 or status == "endpoint"
                        isolated = (
                            status == "simple"
                            and signs[0] * signs[1] < 0
                            and signs[:2] == signs[4:6]
                            and step >= 1e-8
                        )
                        roots.append(
                            dict(
                                **meta,
                                method=name,
                                face=idx,
                                radius=radius,
                                lo=l,
                                hi=h,
                                residual=res,
                                slope=slope,
                                status=status,
                                seam=seam,
                                isolated=isolated,
                                left=signs[0],
                                right=signs[1],
                                limits=str(signs),
                                step=step,
                                **info,
                            )
                        )
                seams.extend(boundaries(a, m, x, k, r, meta))
            print(key, k, len(x), len(roots), flush=True)
    write(out, "pieces", pd.concat(pieces))
    write(out, "events", roots)
    write(out, "switches", seams)


def boundaries(a, m, x, k, r, meta):
    # Evaluate the two actual adjacent patches at their shared limit.
    ids = np.arange(len(x) - 1)
    radius = x.hi.values[:-1]
    pos = z.radial(k, radius)
    h = np.minimum(
        1e-6, np.minimum(np.diff(x.lo.values), np.diff(x.hi.values)) / 4
    )

    def side(j, delta):
        ii = ids + j
        p = pos + (2 * j - 1) * delta[:, None] * z.axis(k)
        n = np.full((len(p), 3), np.nan)
        J = np.full((len(p), 3, 2), np.nan)
        d = np.full(len(p), np.nan)
        native = x.native.values[ii]
        sel = x.face.values[ii[native]]
        n[native], J[native], d[native] = evaluate(m, r, sel, p[native])
        fb = ~native & x.ok.values[ii]
        sel = x.site.values[ii[fb]]
        n[fb], J[fb], d[fb] = z.exponential(
            a["n"][sel], a["t"][sel], p[fb] - a["xy"][sel]
        )
        return n, J, d

    v, w = [side(j, h * 0) for j in (0, 1)]
    jump = e.angle(v[0], w[0])
    slope = norm(v[1] - w[1], axis=(1, 2))
    kinds = np.select(
        [
            np.diff(x.visible) != 0,
            ~np.isfinite(jump),
            jump > 1e-7,
            slope > 1e-7,
        ],
        ["visibility", "no-sky", "jump", "crease"],
        default="continuous",
    )
    data = dict(
        **meta,
        method=ARMS[r - 1],
        radius=radius,
        kind=kinds,
        jump=jump,
        slope=slope,
        left=np.sign(v[2]),
        right=np.sign(w[2]),
        before=x.face.values[:-1],
        after=x.face.values[1:],
    )
    for l, delta in enumerate((h, h / 100)):
        data[f"jump{l}"] = e.angle(*[side(j, delta)[0] for j in (0, 1)])
    return pd.DataFrame(data).to_dict("records")


def analytic(name, p):
    x, y = p.T
    o = np.ones_like(x)
    zero = o * 0
    if name == "wind":
        k = 2 * np.pi
        c, s = np.cos(k * x), np.sin(k * x)
        a, b = np.cos(y), np.sin(y)
        return np.c_[a * c, a * s, b], np.stack(
            [np.c_[-k * a * s, k * a * c, zero], np.c_[-b * c, -b * s, a]], 2
        )
    u, v, ux, uy, vx, vy = {
        "flat": (x, y, o, zero, zero, o),
        "reverse": (-x, y, -o, zero, zero, o),
        "strong": (30 * x, y / 30, o * 30, zero, zero, o / 30),
        "fold": (x, y * y, o, zero, zero, 2 * y),
        "double": (x**3 - 0.08**2 * x, y, 3 * x * x - 0.08**2, zero, zero, o),
        "cusp": (x, x * y + y**3, o, zero, y, x + 3 * y * y),
    }[name]
    return normalize(
        np.c_[u, v, o], np.stack([np.c_[ux, vx, zero], np.c_[uy, vy, zero]], 2)
    )[:2]


def single(x, n, t):
    return dict(
        x=x[None], **dict(zip(ARMS, controls(x[None], n[None], t[None])))
    )


def synthetic(out):
    from scipy.optimize import root

    trials = []
    for name in ["flat", "reverse", "strong", "fold", "double", "cusp", "wind"]:
        for size in [1, 0.5, 0.25, 0.125, 0.0625]:
            for shift in [0, 0.037]:
                x = size * (
                    np.array([[-0.5, -0.4], [0.5, -0.4], [0, 0.6]]) + shift
                )
                n, t = analytic(name, x)
                m = single(x, n, t)
                ok = eligible(n, controls(x, n, t), True)[0]
                p = np.array([[-0.24, 0], [0.24, 0]]) * size
                if name in ("fold", "cusp"):
                    p = p[:, ::-1]
                for r in (1, 2, 3):
                    a, b, s = coefficients(m, r, np.array([0]), p[:1], p[1:])
                    roots = isolate(a[0], b[0], s[0])
                    positions = []
                    generic = []
                    for l, h, status, _, _ in roots:
                        pt = p[0] + (p[1] - p[0]) * (l + h) / 2
                        positions.append(float(pt.sum()))
                        generic.append(
                            bool(
                                status == "simple"
                                and fold(m, r, 0, pt, 1e-6)["generic"]
                            )
                        )
                    expected = (
                        (2 if 0.24 * size > 0.08 / np.sqrt(3) else 0)
                        if name == "double"
                        else int(name in ("fold", "cusp"))
                    )
                    trials.append(
                        dict(
                            name=name,
                            size=size,
                            shift=shift,
                            method=ARMS[r - 1],
                            accepted=ok,
                            expected=expected,
                            count=len(roots),
                            folds=sum(generic),
                            positions=str(positions),
                            statuses=str([item[2] for item in roots]),
                        )
                    )
    write(out, "trials", trials)
    # Independent two-dimensional inversion with two disjoint seeds.
    solutions = []
    for target in [0.04, 0.01, 0.0025]:
        for sign in [-1, 1]:
            f = lambda p: np.array([p[0] - 0.03, p[1] ** 2 - target])
            result = root(f, [0.1, sign * 0.33])
            assert result.success and max(abs(result.x)) < 0.4
            close(result.x, [0.03, sign * np.sqrt(target)], atol=1e-11)
            close(f(result.x), 0, atol=1e-12)
            solutions.append([target, *result.x, norm(f(result.x))])
    write(out, "inverse", solutions)
    # Perturb the second coordinate inside the open disk r<.1.
    x = np.array([[-0.5, -0.4], [0.5, -0.4], [0, 0.6]])

    def bump(p):
        X, Y = p.T
        arg = 1 - 100 * (X * X + Y * Y)
        q = np.maximum(arg, 1e-10)
        amp = np.where(arg > 0, 0.25 * np.exp(1 - 1 / q), 0)
        f = np.c_[X, Y + amp, np.ones(len(X))]
        j = np.tile(np.eye(3, 2), (len(p), 1, 1))
        j[:, 1, :] -= 200 * (amp / q**2)[:, None] * p
        return normalize(f, j)

    v, t = analytic("flat", x)
    w, u, _ = bump(x)
    eq(v, w)
    eq(t, u)
    for a, b in zip(controls(x, v, t), controls(x, w, u)):
        eq(a, b)
    y = np.linspace(-0.1, 0.1, 2001)
    d = bump(np.c_[y * 0, y])[2]
    eq(len(z.changes(d)), 2)
    write(out, "bump", dict(y=y, D=d))
    print("hidden pair", y[z.changes(d)])
    print(
        pd.DataFrame(trials)
        .query("method=='H' and shift==0 and name in ('double','fold','wind')")
        .to_string(index=False)
    )


def baseline(out):
    z.audit()
    z.resume_all()
    z.reconstruct()
    z.lateral_tests()
    z.compare()
    g = z.table("summary")
    eq(g.groupby(["arm", "method"]).matched.sum().values, [2, 2, 2, 4, 4, 4])
    for i, expected in enumerate([31, 34, 41]):
        eq(z.table(f"reference{i}").resolved.sum(), expected)
        s = g[(g.i == i) & (g.arm == "E66")]
        eq(s.groupby("method").extra.sum().values, np.repeat([0, 7, 13][i], 3))
        for arm in ["B", "E66"]:
            for k in range(8):
                q = csv(ROOT / "ingest" / f"{i}{arm}{k}.csv")
                old = z.subset(z.table("switches"), i, k, arm, "D3")
                changes = np.diff(
                    q[["owner", "visible", "base", "ok"]].to_numpy(int), axis=0
                ).any(1)
                eq(q.lo.values[1:][changes], old.radius.values)
    write(out, "summary", g)


def photo(out):
    stats = []
    parents = []
    archive = e.ROOT / "bank"
    seal = z.b.read(archive / "lock.json")
    for tag in ["60_16", "90_8", "90_16", "90_32"]:
        g = e.a.load_geometry(tag)
        design = e.a.Design(
            g, z.b.read(z.b.ROOT / "sample.json") if tag == "60_16" else None
        )
        truth = load(archive / f"{tag}.npz")
        data = load(archive / f"{tag}_E66.npz")
        for suffix, d in [("", truth), ("_E66", data)]:
            eq(e.a.digest(d), seal["files"][tag + suffix + ".npz"])
        idx = "0" if tag == "60_16" else "3"
        model = load(ROOT / f"model/{idx}E66.npz")
        a = load(ROOT / f"ingest/{idx}E66.npz")
        mesh = z.w.Mesh(np.rint(a["xy"] * 6).astype(int), a["label"])
        eq(mesh.tri, a["tri"])
        ids = data["face"].reshape(-1)
        sky = data["lab"][..., 1].reshape(-1) == 1
        good = (ids >= 0) & model["ok"][ids] & sky
        pos = (z.b.h.positions(g["ids"])[:, None, None, :] + g["xy"]).reshape(
            -1, 2
        )
        eq(mesh.find(pos), ids)
        eq(np.isin(truth["ref"], [0, 1]).all(), True)
        old = load(e.ROOT / f"results/{tag}_E66.npz")
        area = data["area"][:, None, None, None]
        ref = e.light(truth["ref"] == 1, truth["sky"]).mean(2) * area
        eq(ref, old["reference"])
        flux = {"R0": old["flux"][:, :, 0], "H0": old["flux"][:, :, 3]}
        mass = good.reshape(truth["ref"].shape).mean(2)
        vis = sky.reshape(truth["ref"].shape).mean(2)
        for r, name in enumerate("0LQH"):
            direction = data["direction"][..., 3, :].copy()
            if r:
                indices = np.flatnonzero(good)
                for start in range(0, len(indices), 32768):
                    ix = indices[start : start + 32768]
                    direction.reshape(-1, 3)[ix] = evaluate(
                        model, r, ids[ix], pos[ix]
                    )[0]
            eq(
                direction.reshape(-1, 3)[~good],
                data["direction"][..., 3, :].reshape(-1, 3)[~good],
            )
            f = (
                e.light(sky.reshape(truth["ref"].shape), direction).mean(2)
                * area
            )
            if r:
                flux[name] = f
            else:
                eq(f, flux["H0"])
            eq(f[:, :, 0], flux["H0"][:, :, 0])
        loss = {
            name: e.pseudo(val - ref, val - ref) for name, val in flux.items()
        }
        for name, y in loss.items():
            for j, source in enumerate(e.c.SKIES):
                for origin in ["R0", "H0"]:
                    gain = loss[origin][..., j] - y[..., j]
                    stats.append(
                        dict(
                            stage=tag,
                            sky=source,
                            origin=origin,
                            method=name,
                            **e.statistics(design, gain),
                            native=design.measure(mass, design.n).value,
                            fallback=design.measure(vis - mass, design.n).value,
                            missing=0,
                        )
                    )
                for l, p in enumerate(g["ids"]):
                    parents.append(
                        dict(
                            stage=tag,
                            parent=p,
                            method=name,
                            sky=source,
                            loss=y[l, :, j].mean(),
                            weight=design.w[l, 0] / design.n,
                            native=mass[l].mean(),
                            fallback=(vis - mass)[l].mean(),
                        )
                    )
        save(out, tag, dict(ids=g["ids"], reference=ref, **flux))
        print(tag, z.v._peak_memory(), flush=True)
    write(out, "gains", stats)
    write(out, "parents", parents)


def models(i, arm):
    def read(folder):
        return load(ROOT / folder / f"{i}{arm}.npz")

    return read("ingest"), read("model")


def score(out):
    pieces = csv(ROOT / "predict/pieces.csv")
    events = csv(ROOT / "predict/events.csv")
    boundaries = csv(ROOT / "predict/switches.csv")
    old = z.table("matched")
    oldrings = z.table("extraRings")
    oldpoints = z.table("points")
    oldswitches = z.table("switches")
    refrows = []
    allrings = []
    counts = []
    samples = []
    for i in range(3):
        grid = z.read_grid(i)
        ref = z.table(f"reference{i}")
        br = z.geometry(z.SPINS[i])
        for arm in ("B", "E66"):
            a, m = models(i, arm)
            mesh = z.w.Mesh(np.rint(a["xy"] * 6).astype(int), a["label"])
            eq(a["tri"], mesh.tri)
            tree = e.c.cKDTree(a["xy"])
            for k in range(8):

                def sub(df):
                    return df[(df.i == i) & (df.arm == arm) & (df.k == k)]

                cut = ref[ref.k == k]
                historical = (
                    sub(old).query("method=='D3'").sort_values("radius")
                )
                pts = sub(oldpoints).query("method=='D3'").sort_values("radius")
                g = grid[grid.k == k]
                eq(g.radius.values, pts.radius.values)
                xy = z.coords(g)
                ids = mesh.find(xy)
                eq(ids, pts.face.values)
                active = (ids >= 0) & m["ok"][ids] & (pts.visible.values == 1)
                seg = sub(pieces)
                ring = sub(events)
                sites = z.radial(k, historical.radius)
                face = mesh.find(sites)
                vertices = m["x"][face]
                lam, grad = basis(vertices, sites)
                clearance = (lam / norm(grad, axis=2)).min(1)
                distance = tree.query(sites)[0]
                width = np.ptp(vertices @ z.axis(k), axis=1)
                support = (
                    (face >= 0)
                    & m["ok"][face]
                    & (clearance > historical.uncertainty.values + 1e-8)
                )
                spacing = z.separation(historical).values
                anchor = br.radius.iloc[k]
                unresolved = cut[~cut.resolved]
                edge = max(
                    [anchor + 0.0001]
                    + (unresolved.radius + unresolved.uncertainty).tolist()
                )
                for r, name in enumerate(["H0", "L", "Q", "H"]):
                    meta = dict(i=i, arm=arm, k=k, method=name)
                    if r:
                        pool = (
                            ring[ring.method.isin([name, "fallback"])]
                            .sort_values("radius")
                            .copy()
                        )
                        sw = sub(boundaries).query("method==@name")
                    else:
                        pool = sub(oldrings).query("method=='D3'").copy()
                        pool["generic"] = False
                        pool["status"] = "ring"
                        pool["method"] = "historical"
                        sw = sub(oldswitches).query("method=='D3'")
                    pool["type"] = pool.method
                    q, other = z.matching(cut, pool)
                    eq(q.radius.values, historical.radius.values)
                    if not r:
                        eq(q.match.values, historical.match.values)
                    nativepool = (
                        pool[(pool.type == name) & pool.generic]
                        if r
                        else pool.iloc[:0]
                    )
                    strict, _ = z.matching(cut, nativepool)
                    q["strict"] = strict.match
                    q["native"] = support
                    q["face"] = face
                    q["sky"] = historical.prediction.values
                    q["reason"] = np.where(face < 0, "hull", m["why"][face])
                    q["fallback"] = (q.sky == 1) & (q.reason != "native")
                    q["seam"] = clearance <= q.uncertainty + 1e-8
                    q["width"] = width
                    q["nearestDonor"] = distance
                    q["spacing"] = spacing
                    q["relativeWidth"] = width / spacing
                    q["relativeDistance"] = distance / spacing
                    q["baseline"] = historical.match.values
                    q["gain"] = q.match.notna() & q.baseline.isna()
                    q["loss"] = q.match.isna() & q.baseline.notna()
                    q["multiplicity"] = q.groupby("face").radius.transform(
                        "size"
                    )
                    refrows.append(q.assign(**meta))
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
                    allrings.append(other.assign(**meta))
                    jumps = sw[sw.kind == "jump"]
                    signs = lambda a: "".join("+" if y > 0 else "-" for y in a)
                    count = dict(
                        **meta,
                        total=len(q),
                        sky=int(q.sky.sum()),
                        native=support.sum(),
                        match=q.match.count(),
                        miss=q.match.isna().sum(),
                        strict=q.strict.count(),
                        onSupport=q.strict[support].count(),
                        gain=q.gain.sum(),
                        loss=q.loss.sum(),
                        extra=(other.classification == "extra").sum(),
                        smoothExtra=(
                            (other.classification == "extra") & other.generic
                        ).sum(),
                        falseSky=(other.classification == "falseSky").sum(),
                        ambiguous=(other.classification == "unresolved").sum(),
                        jumps=len(jumps),
                        creases=(sw.kind == "crease").sum(),
                        jumpMedian=jumps.jump.median(),
                        jump95=jumps.jump.quantile(0.95),
                        jumpMax=jumps.jump.max(),
                        reference=signs(q.sign),
                        predicted=signs(other.left),
                        smooth=signs(
                            nativepool[
                                ~nativepool.seam & nativepool.isolated
                            ].left
                        ),
                    )
                    counts.append(count)
                    n = pts[["x", "y", "z"]].values.copy()
                    det = pts.det.to_numpy(copy=True)
                    small = pts.small.to_numpy(copy=True)
                    if r and active.any():
                        n[active], jac, det[active] = evaluate(
                            m, r, ids[active], xy[active]
                        )
                        small[active] = np.linalg.svd(jac, compute_uv=False)[
                            :, 1
                        ]
                    valid = pts.ok.values & (g.visibility.values == 1)
                    err = e.angle(n, g[["x", "y", "z"]].values)
                    samples.append(
                        pd.DataFrame(
                            dict(
                                **meta,
                                radius=g.radius.values,
                                visible=pts.visible.values,
                                uniform=pts.uniform.values,
                                angle=np.where(valid, err, np.nan),
                                native=active,
                                det=det,
                                small=small,
                                face=ids,
                            )
                        )
                    )
    for key, parts in dict(
        crossings=refrows, events=allrings, samples=samples
    ).items():
        write(out, key, pd.concat(parts, ignore_index=True))
    write(out, "cuts", counts)
    df = pd.DataFrame(counts)
    print(
        df.groupby(["arm", "method"])[
            [
                "total",
                "native",
                "match",
                "strict",
                "extra",
                "smoothExtra",
                "gain",
                "loss",
            ]
        ].sum()
    )
    eq(df.groupby(["arm", "method"]).total.sum().values, np.repeat(106, 8))


def event_check(out):
    events = csv(ROOT / "predict/events.csv")
    seams = csv(ROOT / "predict/switches.csv")
    results = []
    for i in range(3):
        for arm, f in z.fields(i):
            a, m = models(i, arm)
            eq(
                f.z[f.grid],
                z.b.h.positions(a["ids"][:, 0].astype(int)) + a["offset"],
            )
            eq(f.p[f.grid], a["ids"][:, 0])
            eq(f.sid[f.grid], a["ids"][:, 1])
            for k in range(8):
                rr = z.axis(k)
                normal = z.axis((k + 2) % 8)
                base = events[
                    (events.i == i) & (events.arm == arm) & (events.k == k)
                ]
                for r, name in enumerate(ARMS, 1):
                    sw = seams[
                        (seams.i == i)
                        & (seams.arm == arm)
                        & (seams.k == k)
                        & (seams.left * seams.right < 0)
                    ]
                    if len(sw):
                        sw = sw[sw.method == name]
                    items = (
                        pd.concat(
                            [
                                base[base.method.isin([name, "fallback"])],
                                sw.assign(status="switch"),
                            ]
                        )
                        .sort_values("radius")
                        .reset_index(drop=True)
                    )
                    if not len(items):
                        continue
                    xy = z.radial(k, items.radius)
                    steps = np.minimum(
                        1e-6, np.maximum(1e-10, z.separation(items).values / 8)
                    )
                    records = []
                    for h in [steps, steps / 100]:
                        pts = np.vstack(
                            [
                                xy + h[:, None] * u
                                for u in [-rr, rr, -normal, normal]
                            ]
                        )
                        data = dict(z.predict(f, pts))["D3"]
                        face = data.face.values
                        native = (face >= 0) & m["ok"][face] & data.ok.values
                        n = data[["x", "y", "z"]].values.copy()
                        d = data.det.to_numpy(copy=True)
                        if native.any():
                            n[native], _, d[native] = evaluate(
                                m, r, face[native], pts[native]
                            )
                        n = n.reshape(4, -1, 3)
                        records.append(
                            dict(
                                radial=e.angle(n[0], n[1]),
                                transverse=e.angle(n[2], n[3]),
                                signs=np.sign(d.reshape(4, -1)).T,
                                patch=np.where(
                                    native, face, -data.owner.values - 1
                                )
                                .reshape(4, -1)
                                .T,
                            )
                        )
                    for row in items.itertuples():
                        j = row.Index
                        rec = dict(
                            i=i,
                            arm=arm,
                            k=k,
                            method=name,
                            status=row.status,
                            radius=row.radius,
                            h=steps[j],
                        )
                        for l, record in enumerate(records):
                            for key in record:
                                val = record[key][j]
                                rec[key + str(l)] = (
                                    str(val.tolist())
                                    if isinstance(val, np.ndarray)
                                    else val
                                )
                        rec["same"] = (
                            len(
                                set(
                                    np.concatenate(
                                        [v["patch"][j] for v in records]
                                    )
                                )
                            )
                            == 1
                        )
                        rec["flip"] = all(
                            v["signs"][j, 0] * v["signs"][j, 1] < 0
                            for v in records
                        )
                        if row.status == "simple":
                            rec["mpResidual"] = independent(
                                m, r, int(row.face), xy[j]
                            )
                            rec["flag"] = bool(row.seam or not row.isolated)
                        results.append(rec)
    df = pd.DataFrame(results)
    write(out, "limits", df)
    print(df.groupby(["status", "same", "flip"]).size())
    print(df.mpResidual.abs().max())


def independent(m, r, idx, p):
    # Direct Cartesian homogeneous evaluation with high precision derivatives.
    with mp.workdps(48):
        vertices = m["x"][idx]
        A = mp.matrix([[float(x), float(y), 1.0] for x, y in vertices]).T ** -1
        x, y = map(mp.mpf, p)

        def fun(x, y, j):
            w = A * mp.matrix([x, y, 1])
            return sum(
                float(m[ARMS[r - 1]][idx, l, j])
                * len(set(permutations(ids)))
                * mp.fprod([w[u] for u in ids])
                for l, ids in enumerate(powers(r))
            )

        v = mp.matrix(
            [
                [
                    fun(x, y, j),
                    mp.diff(lambda t: fun(t, y, j), x),
                    mp.diff(lambda t: fun(x, t, j), y),
                ]
                for j in range(3)
            ]
        )
        return float(
            abs(mp.det(v))
            / max(
                mp.mpf("1.e-40"), mp.fprod([mp.norm(v[:, j]) for j in range(3)])
            )
        )


def recount(out):
    roots = csv(ROOT / "score/crossings.csv")
    events = csv(ROOT / "score/events.csv")
    counts = csv(ROOT / "score/cuts.csv")
    samples = csv(ROOT / "score/samples.csv")
    check = csv(ROOT / "event_check/limits.csv")
    rows = []
    for row in counts.itertuples():

        def select(frame):
            return frame[
                (frame.i == row.i)
                & (frame.arm == row.arm)
                & (frame.method == row.method)
                & (frame.k == row.k)
            ]

        q = select(roots)
        pool = select(events)
        eq(row.total, len(q))
        eq(row.match + row.miss, len(q))
        eq(row.match + row.ambiguous + row.extra + row.falseSky, len(pool))
        eq(row.native, q.native.sum())
        for strict in [0, 1]:
            cand = pool[pool.isolated & ~pool.seam]
            if strict:
                cand = cand[cand.generic]
            matrix = abs(cand.radius.values[:, None] - q.radius.values)
            ok = (
                (
                    matrix + q.uncertainty.values + 1e-10
                    <= np.minimum(0.05, q.spacing.values / 4)
                )
                & (cand.left.values[:, None] == q.sign.values)
                & (cand.right.values[:, None] == -q.sign.values)
            )
            assert (ok.sum(1) <= 1).all()
            eq(ok.any(0), q["strict" if strict else "match"].notna().values)
        if row.method != "H0":
            for x in pool[
                pool.generic & pool.isolated & ~pool.seam
            ].itertuples():
                hit = select(check)
                hit = hit[hit.radius == x.radius]
                eq(len(hit), 1)
                eq(hit.same.item() and hit.flip.item(), True)
        for uniform, group in select(samples).groupby("uniform"):
            valid = group.dropna(subset=["angle"])
            for region, sub in [
                ("common", valid),
                ("native", valid[valid.native]),
                ("fallback", valid[~valid.native]),
            ]:
                rows.append(
                    dict(
                        i=row.i,
                        arm=row.arm,
                        k=row.k,
                        method=row.method,
                        uniform=uniform,
                        region=region,
                        n=len(sub),
                        sse=(sub.angle**2).sum(),
                        rms=np.sqrt((sub.angle**2).mean()),
                        p95=sub.angle.quantile(0.95),
                        maximum=sub.angle.max(),
                    )
                )
    eq(counts.groupby(["arm", "method"]).total.sum().values, [106] * 8)
    write(out, "angular", rows)
    write(
        out,
        "totals",
        counts.groupby(["arm", "method"])[
            [
                "total",
                "sky",
                "native",
                "match",
                "miss",
                "strict",
                "onSupport",
                "gain",
                "loss",
                "extra",
                "smoothExtra",
                "jumps",
                "creases",
            ]
        ]
        .sum()
        .reset_index(),
    )
    print("Independent matrix recount and denominator checks passed")


def figures(out):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    samples = csv(ROOT / "score/samples.csv")
    pieces = csv(ROOT / "predict/pieces.csv")
    switches = csv(ROOT / "predict/switches.csv")
    events = csv(ROOT / "score/events.csv")
    for pair, cases in enumerate(
        [[(2, 3), (1, 6)], [(0, 4), (0, 0)], [(1, 4), (1, 0)], [(2, 4), (2, 0)]]
    ):
        fig, axes = plt.subplots(
            5,
            2,
            figsize=(14, 10),
            layout="constrained",
            sharex=False,
            height_ratios=[2.8, 2.1, 0.8, 1, 2],
        )
        for col, (i, k) in enumerate(cases):

            def sub(df):
                return df[(df.i == i) & (df.k == k) & (df.arm == "E66")]

            a, m = models(i, "E66")
            center = z.geometry(z.SPINS[i]).radius.iloc[k]
            ax = axes[:, col]
            ref = z.table(f"reference{i}")
            cut = ref[ref.k == k]
            g = z.read_grid(i)
            g = g[g.k == k]
            seg = sub(pieces)
            sw = sub(switches).query("method=='H'")
            hits = sub(events).query("method=='H'")
            sample = sub(samples)
            for panel in ax[:4]:
                panel.set_xscale("symlog", linthresh=0.0002)
                panel.set_xlim(-0.12, 3.5)
                panel.set_xticks([-0.1, -0.01, -0.001, 0, 0.001, 0.01, 0.1, 1])
                if panel is not ax[3]:
                    panel.tick_params(labelbottom=False)
                uncertain = cut[~cut.resolved]
                panel.axvspan(
                    0,
                    max(
                        [0.0001]
                        + (uncertain.distance + uncertain.uncertainty).tolist()
                    ),
                    color="#e6c77c",
                    alpha=0.16,
                )
                panel.axvspan(-0.12, 0, color="#d6dbe0", alpha=0.45)
                panel.spines[["top", "right"]].set_visible(False)
                for row in cut.itertuples():
                    color = "#02725f" if row.resolved else "#999999"
                    panel.axvline(
                        row.distance,
                        color=color,
                        ls="-" if row.resolved else ":",
                        lw=1,
                    )
                    panel.axvspan(
                        row.distance - row.uncertainty,
                        row.distance + row.uncertainty,
                        color=color,
                        alpha=0.35,
                    )
            ax[0].set_title(
                f"Spin +{z.SPINS[i]}   ·   k = {k}   ·   capture at"
                f" {center:.6f} px",
                loc="left",
            )
            ax[0].axhline(0, lw=0.7, color="black")
            ax[0].set_yscale("symlog", linthresh=0.005)
            ax[0].yaxis.set_major_locator(
                plt.matplotlib.ticker.SymmetricalLogLocator(
                    base=10, linthresh=0.1, subs=[1]
                )
            )
            ax[0].yaxis.get_major_locator().set_params(numticks=12)
            ax[1].set_yscale("log")
            cols = ["#162e47", "#ae8dba", "#ed5928"]
            for j, key in enumerate(["reference", "H0", "H"]):
                if j:
                    data = sample[sample.method == key]
                    det = data.det
                    small = data.small
                else:
                    data = g
                    det = g.screen
                    J = g[
                        ["J00", "J01", "J10", "J11", "J20", "J21"]
                    ].values.reshape(-1, 3, 2)
                    small = np.full(len(J), np.nan)
                    small[det.notna()] = np.linalg.svd(
                        J[det.notna()], compute_uv=False
                    )[:, 1]
                for panel, y in zip(ax[:2], [det, small]):
                    panel.scatter(
                        data.radius - center,
                        y,
                        s=[8, 9, 4][j],
                        color=cols[j],
                        alpha=0.86,
                    )
            for row in seg.itertuples():
                if row.visible == 1:
                    ax[2].hlines(
                        0,
                        row.lo - center,
                        row.hi - center,
                        color="#008978" if row.native else "#ae8dba",
                        lw=6,
                    )
            ax[2].scatter(
                sw.radius - center,
                np.ones(len(sw)),
                marker="|",
                s=75,
                c=np.where(sw.kind == "jump", "#bb3021", "#506583"),
            )
            ax[2].set_ylim(-0.6, 1.6)
            ax[2].set_yticks([0, 1], ["R1 sky", "seams"])
            for j, key in enumerate(
                ["matched", "extra", "unresolved", "falseSky"]
            ):
                sel = hits[hits.classification == key]
                ax[3].scatter(
                    sel.radius - center,
                    np.full(len(sel), j),
                    marker="x",
                    s=26,
                    c=["#008978", "#d54329", "#999999", "#a18dc1"][j],
                )
            ax[3].set_yticks(
                range(4), ["match", "extra", "unsure", "false sky"]
            )
            ax[3].set_ylim(-0.6, 3.6)
            ax[3].set_xlabel("Pixels beyond capture, symmetric log scale")
            u = z.axis(k)
            v = z.axis((k + 2) % 8)
            pos = (a["xy"] - z.CENTER) @ np.stack([u, v], 1) - [center, 0]
            sel = (
                (abs(pos[:, 1]) < 1.35) & (pos[:, 0] > -1.5) & (pos[:, 0] < 4.5)
            )
            inside = sel[a["tri"]].any(1)
            ax[4].triplot(*pos.T, a["tri"][inside], color="#b0b8c0", lw=0.55)
            ax[4].scatter(
                *pos[sel].T,
                s=13,
                c=np.where(a["label"][sel] == 1, "#008978", "#243853"),
            )
            ax[4].axhline(0, color="#243853", lw=0.6)
            ax[4].scatter(
                cut.distance,
                np.zeros(len(cut)),
                c=np.where(cut.resolved, "#ed5928", "#999999"),
                marker="|",
                s=110,
            )
            ax[4].set(
                xlim=(-0.35, 3.3),
                ylim=(-0.55, 0.55),
                xlabel="Donors and triangles in local pixels, linear scale",
            )
            ax[0].set_ylabel("Signed screen area")
            ax[1].set_ylabel("Small screen stretch")
        fig.legend(
            handles=[
                Line2D([0], [0], color=c, label=n)
                for c, n in zip(
                    cols + ["#02725f", "#999999"],
                    [
                        "Reference",
                        "H0 / fallback",
                        "H",
                        "Verified / native",
                        "Unresolved",
                    ],
                )
            ],
            loc="outside upper center",
            ncols=5,
        )
        fig.savefig(out / f"pair{pair}.png", dpi=140)
        plt.close(fig)


def summary(out):
    runs = csv(ROOT / "score/cuts.csv")
    cols = [
        "total",
        "sky",
        "native",
        "match",
        "strict",
        "onSupport",
        "miss",
        "gain",
        "loss",
        "extra",
        "smoothExtra",
        "falseSky",
        "ambiguous",
        "jumps",
        "creases",
    ]
    write(
        out,
        "spins",
        runs.groupby(["i", "arm", "method"])[cols].sum().reset_index(),
    )
    frame = csv(ROOT / "score/crossings.csv")
    write(
        out,
        "repeated",
        frame[frame.multiplicity > 1]
        .groupby(["arm", "method", "i", "k", "face", "reason"])
        .agg(
            n=("radius", "size"),
            expected=(
                "sign",
                lambda s: "".join("+" if x > 0 else "-" for x in s),
            ),
            found=("match", "count"),
            smooth=("strict", "count"),
        )
        .reset_index(),
    )
    sw = csv(ROOT / "predict/switches.csv")
    h0 = z.table("switches").query("method=='D3'").assign(method="H0")
    sw = pd.concat([sw, h0])
    jumps = (
        sw[sw.kind == "jump"]
        .groupby(["arm", "method"])
        .jump.agg(["size", "median", lambda a: a.quantile(0.95), "max"])
    )
    jumps.columns = ["n", "median", "p95", "max"]
    write(out, "jumps", jumps.reset_index())
    print(jumps)
    print(
        frame.query("arm=='E66' and method=='H'")
        .groupby(["reason", "seam"])
        .size()
    )
    for i, spin in enumerate(z.SPINS):
        scene = [
            z.b.scene(),
            z.b.read(z.d.ROOT / "scene.json"),
            z.b.read(z.DONOR / "scene.json"),
        ][i]
        meta = scene["metadata"]
        z.orientation(meta, 60, spin)
        eq(
            [
                meta["AbsTol"],
                meta["RelTol"],
                meta["IntegrationTime"],
                meta["TargetRadius"],
            ],
            [1e-6, 1e-6, 500, 100],
        )
        print(i, meta["CameraPositionX"])
    print("Camera checks passed")


if __name__ == "__main__":
    runner()
