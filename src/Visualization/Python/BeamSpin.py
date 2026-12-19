# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Frozen high spin experiment. Explicit live stages only."""

import itertools
import json
import os
import sys
import time
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as equal
from scipy.stats import t

from spectre.Visualization import BeamBoundary as w

b, c, v, l, r, x = w.b, w.c, w.v, w.l, w.r, w.x
rt, f, h, scene_camera = b.rt, b.f, b.h, b.scene_camera
ROOT = Path("out/transfer7a4de/run1/d")
BANK = ROOT / "v2"
COUNT, SIZE = b.COUNT, b.SIZE
recipe = dict(b.recipe, spin=0.9)
key, seal, read, sha = b.key, b.seal, b.read, b.sha


def lock():
    for line in (ROOT / "protocol.lock").read_text().splitlines():
        digest, name = line.split()
        equal(sha(name), digest)
    return sha(ROOT / "protocol.lock")


def camera(angle):
    cam = replace(
        scene_camera(**dict(recipe, inclination=angle)), mass=1.0, spin=0.9
    )
    pos, forward, up, right = cam.geometry()
    theta = np.radians(angle)
    close(
        pos,
        [np.hypot(50, 0.9) * np.sin(theta), 0, 50 * np.cos(theta)],
        atol=1.0e-13,
    )
    close(forward, -pos / np.linalg.norm(pos), atol=1.0e-14)
    close(np.cross(forward, up), right)
    equal(up[2] > 0 and right[1] > 0, True)
    return cam


def live(angle, metadata):
    bg = rt.KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.9])
    cam = camera(angle).make_camera(integration_time=500.0)
    ref = v.ReferenceRayTracer(bg, cam, metadata)
    probe = ref.metadata()
    beam = f.AnalyticBeamTracer(bg, cam, **ref.options, **ref.stencil)
    return probe, beam, ref


def orientation(meta, angle):
    def vector(name, axes):
        return np.array([meta["Camera" + name + k] for k in axes])

    x, y, z = pos = vector("Position", "XYZ")
    close(pos, camera(angle).geometry()[0], atol=1.0e-13)
    # Kerr-Schild g = eta + 2 H l tensor l, at Boyer-Lindquist r=50.
    a = 0.9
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


def controls():
    equal(int((ROOT.parent / "control.exit").read_text()), 0)
    for angle, n in [(60, 16), (90, 32)]:
        sc = w.frozen(angle)
        stage = f"{angle}_{n}"
        g = w.a.load_geometry(stage)
        old = np.load(w.ROOT / "complete" / (stage + ".npz"))["labels"]
        for i, p in enumerate(g["ids"]):
            labels = sc.predict(p, g["xy"][i].reshape(-1, 2), True)[0]
            equal(labels, old[i].reshape(-1, 20))
        ref = np.load(w.a.ROOT / f"results/{stage}.npy")
        design = w.a.Design(
            g, read(b.ROOT / "sample.json") if angle == 60 else None
        )
        df = pd.read_csv(
            w.ROOT / "complete/scores.csv", float_precision="round_trip"
        )
        for k in (2, 3):
            loss = design.measure((old[..., k] != ref).mean(-1), design.n).value
            equal(
                loss,
                df[
                    (df.stage == stage)
                    & (df.method == w.NAMES[k])
                    & (df.metric == "loss")
                ]["mean"].item(),
            )
            print(stage, k, loss)
    inventory = {}
    for file in Path("out").rglob("*.h5"):
        if ROOT.parent in file.parents:
            continue
        with h5py.File(file) as handle:
            for obj in [handle] + [
                handle[k]
                for k in ("Beams/Frame0.dat", "ReferenceRays.dat")
                if k in handle
            ]:
                for k in obj.attrs:
                    if k in ("CacheKey", "Background", "RayKey"):
                        val = str(obj.attrs[k])
                        if "Spin=[0,0,0.9" in val:
                            raise ValueError(file)
                        inventory[str(file)] = k
    seal(
        ROOT / "controls.json",
        dict(
            protocol=lock(),
            inventory=inventory,
            previous=sha(w.ROOT / "SHA256SUMS"),
        ),
    )


def scene():
    equal(read(ROOT / "controls.json")["protocol"], lock())
    rt.initialize(num_threads=6)
    equal(rt.num_threads(), 6)
    old = dict(b.scene()["metadata"], EscapeRadius=np.nan)
    meta = live(60, old)[0]
    tet = orientation(meta, 60)
    fields = lambda key: dict(line.split("=", 1) for line in key.splitlines())
    changed = {
        k: z
        for k, z in fields(key(meta)).items()
        if fields(b.scene()["cacheKey"])[k] != z
    }
    print(changed)
    assert "Background" in changed and all(
        k.startswith("Camera") or k == "Background" for k in changed
    )
    seal(
        ROOT / "scene.json",
        dict(
            cacheKey=key(meta),
            metadata=meta,
            tetrad=tet,
            changes=changed,
            protocol=lock(),
        ),
    )


def active():
    from contextlib import ExitStack

    stack = ExitStack()
    stack.enter_context(
        patch.multiple(
            b,
            ROOT=ROOT,
            CENTERS=ROOT / "centers.h5",
            ROUND=ROOT / "round.h5",
            REQUEST=ROOT / "request.h5",
            TANGENT=ROOT / "tangents.h5",
            live=live,
        )
    )
    return stack


def stage(name, resume):
    if name == "controls":
        return controls()
    if name == "scene":
        return scene()
    with active():
        equal(b.scene()["protocol"], lock())
        if name in ("center", "round"):
            first = name == "center"
            if x.pending(b.CENTERS if first else b.ROUND, resume):
                b.trace_baseline(first)
            else:
                b.load_base(not first)
        elif name == "plan":
            b.population()
            plan()
        elif name == "E":
            m = b.planned()
            if x.pending(b.TANGENT, resume):
                tangents()
            else:
                b.study(m, m)
        elif name == "screen":
            screen()
        elif name == "rays":
            ordinary(resume)
        elif name == "score":
            score()
        elif name == "audit":
            audit()
        elif name == "replay":
            replay_plan()
        elif name in ("seal", "verify"):
            m = checked()[0]
            record = dict(
                protocol=lock(),
                manifest=m["digest"],
                files={p.name: sha(p) for p in (ROOT / "results").iterdir()},
            )
            if name == "seal":
                seal(ROOT / "result.json", record)
            else:
                old = read(ROOT / "result.json")
                old.pop("digest")
                equal(old, record)
        elif name == "figure":
            diagram()
        else:
            raise ValueError(name)


def main():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("name")
    p.add_argument("--live", action="store_true")
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    if args.name in ("scene", "center", "round", "E", "rays"):
        if not args.live:
            p.error("Explicit live flag required")
        stage(args.name, args.resume)
    else:
        with c.d.offline():
            stage(args.name, args.resume)
    print(v._peak_memory())


def plan():
    p = b.pop()
    beams = b.load_base()
    nodes, w = c.grid(16, 32, 0)
    # For translated grids it suffices to test distance to any sixth,
    # accounting for the largest absolute screen coordinate.
    for size in r.SCORING_QUADRATURES:
        x = c.grid(*size, 0)[0]
        separation = np.max(abs(x - np.rint(x * 6) / 6), axis=1).min()
        if separation < 1.0e-11:
            raise ValueError("Check lattice coincidences")
    saved, off = r.existing_lattice_keys(beams.arrays, SIZE)
    equal(off, 0)
    entries = {}
    for arm in ("E",):
        eligible = p[arm]
        ids = p["parent"][eligible]
        if not len(ids):
            raise ValueError("No eligible " + arm)
        pool = r.candidate_pool(ids, SIZE)
        used = c.cKDTree(saved).query(pool)[0] == 0
        keys = pool[~used]
        z = r.node_positions(ids, nodes, SIZE).reshape(-1, 2)
        distance = p["distance"][eligible].ravel()
        a = (w * p[arm + "Flag"][eligible]).ravel()
        ordered, gains = b.greedy(keys, z, a, distance)
        entries[arm] = dict(
            selected=len(ids),
            pool=len(pool),
            existing=int(used.sum()),
            screen=0,
            available=len(keys),
            poolDigest=r._keys_digest(arm, keys),
            order=ordered,
            gains=gains,
        )
        print(
            arm, len(ids), len(keys), len(ordered), v._peak_memory(), flush=True
        )
        del pool, keys, z, a, distance
    k = min(len(x["order"]) for x in entries.values())
    if not k:
        raise ValueError("No matched prefix")
    union = r.canonical_keys(
        [key for x in entries.values() for key in x["order"][:k]]
    )
    enc = r.launch_encoding(union, SIZE)
    sid = 1 + int(beams.arrays["SampleId"].max()) + enc["Local"]
    identities = np.column_stack((enc["RayIndex"], sid, enc["PixelOffset"]))
    equal(len(np.unique(identities[:, :2], axis=0)), len(union))
    if len(union) > 66:
        raise ValueError("Union exceeds cap")
    print("K", k, "union", len(union))
    seal(
        ROOT / "plan.json",
        dict(
            population=read(ROOT / "population.json")["digest"],
            arms=entries,
            keys=union,
            identities=identities,
            K=k,
            costs=sorted({j for j in (26, 52, k) if j <= k}),
            candidateExclusions=saved,
            source=sha(__file__),
        ),
    )


def tangents():
    m = b.planned()
    s = m
    b.load_base()
    ids = np.asarray(m["identities"])
    equal(len(ids), len(m["keys"]))
    equal(len(np.unique(ids[:, :2], axis=0)), len(ids))
    beam, _ = b.acquire()
    b.reserve(b.TANGENT, len(ids), 66, s["digest"])
    start = time.monotonic()
    data, meta = beam.trace(
        batch=r.STUDY_BATCH,
        ray_indices=ids[:, 0].astype(np.uint64),
        sample_ids=ids[:, 1].astype(np.uint64),
        pixel_offsets=np.ascontiguousarray(ids[:, 2:]),
    )
    r.check_rows(data, meta, ids, b.scene()["cacheKey"])
    r.write_chunk(str(b.TANGENT), data, meta, dict(Seal=s["digest"], Version=1))
    b.publish(b.TANGENT, len(ids), start)
    b.study(m, s)


CANON = w.topology
cross, Delaunay = w.cross, w.Delaunay


def opposite(points):
    """Exact local integer circle test. Flip disjoint violating edges."""
    if len(points) < 3 or not np.any(
        cross(points[1] - points[0], points - points[0])
    ):
        return np.empty((0, 3), int)
    tri = Delaunay(points).simplices.astype(int)
    for _ in range(100):
        xyz = points[tri]
        equal(
            (cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]) > 0).all(),
            True,
        )
        edges = np.sort(
            np.vstack([tri[:, [1, 2]], tri[:, [2, 0]], tri[:, [0, 1]]]), axis=1
        )
        key = edges[:, 0] * len(points) + edges[:, 1]
        order = np.argsort(key)
        ii = np.flatnonzero(np.diff(key[order]) == 0)
        i, j = order[ii], order[ii + 1]
        u, w = edges[i].T
        s, z = tri.T.ravel()[i], tri.T.ravel()[j]
        delta = points[np.column_stack((u, w, s))] - points[z, None]
        if abs(delta).max(initial=0) > 20000:
            delta = delta.astype(object)
        d, e, f = delta.transpose(1, 0, 2)
        test = (
            (d * d).sum(1) * cross(e, f)
            - (e * e).sum(1) * cross(d, f)
            + (f * f).sum(1) * cross(d, e)
        )
        sign = np.sign(cross(e - d, f - d))
        bad = np.flatnonzero(
            (np.sign(test) == sign) | ((test == 0) & (np.minimum(s, z) > u))
        )
        if not len(bad):
            equal(np.unique(tri), np.arange(len(points)))
            tri = tri[
                np.arange(len(tri))[:, None],
                (tri.argmin(1)[:, None] + np.arange(3)) % 3,
            ]
            return tri[np.lexsort(tri.T[::-1])]
        taken = set()
        for k in bad:
            h, q = int(i[k] % len(tri)), int(j[k] % len(tri))
            if h in taken or q in taken:
                continue
            taken.update((h, q))
            for idx, last in ((h, u[k]), (q, w[k])):
                first, second = s[k], z[k]
                if (
                    cross(
                        points[second] - points[first],
                        points[last] - points[first],
                    )
                    < 0
                ):
                    first, second = second, first
                tri[idx] = [first, second, last]
    raise ValueError("Flip limit")


def meshes():
    p = b.pop()
    m = b.planned()
    beams = b.load_base()
    study = b.study(m, m)
    sets = [[], list(range(m["K"]))]
    fs = [r.union_frame(beams, study, s, p["mask"]) for s in sets]
    search = x.Search(fs, np.array(m["identities"]), sets)
    pos = search.xy + search.off
    grid = np.rint(pos * 6).astype(int)
    close(grid / 6, pos, atol=2e-14, rtol=0)
    models = []
    stats = []
    for ix in search.index:
        base = w.Mesh(grid[ix], search.label[ix])
        with patch.object(w, "topology", opposite):
            other = w.Mesh(grid[ix], search.label[ix])

        def edges(mesh):
            return {
                tuple(sorted(edge))
                for tri in mesh.tri
                for edge in itertools.combinations(tri, 2)
            }

        changed = edges(base) - edges(other)
        both = set(map(tuple, other.tri))
        mixed = sum(tuple(t) not in both for t in base.tri[base.mixed])
        stats.append(
            dict(
                canonical=base.digest,
                alternate=other.digest,
                changed=len(changed),
                mixed=int(base.mixed.sum()),
                affected=mixed,
                invalid=int((~base.valid).sum()),
            )
        )
        models.extend([base, other])
    ids = p["parent"]
    centers = h.positions(ids)
    radius = (
        max(
            4.0,
            2
            + max(
                np.linalg.norm(m.xyz - np.roll(m.xyz, 1, axis=1), axis=2).max()
                for m in models
            ),
        )
        + 1e-9
    )
    keep = np.ones(len(ids), bool)
    if np.all(search.label >= 0):
        keep = (
            np.maximum(
                *[
                    c.cKDTree(pos[search.label == k]).query(centers)[0]
                    for k in (0, 1)
                ]
            )
            <= radius
        )
        keep |= np.min(np.c_[centers, [127, 95] - centers], axis=1) < 2
    print(stats, radius, len(ids), keep.sum(), flush=True)
    return ids, keep, models, search, stats


def sample(n, j, p):
    rng = np.random.Generator(
        np.random.PCG64DXSM([740401, n, 2 * n, j, int(p)])
    )
    z = rng.random((n, 2 * n, 2))
    return c.transform(
        (np.arange(n)[:, None] + z[..., 0]) / n,
        (np.arange(2 * n) + z[..., 1]) / (2 * n),
    ).reshape(-1, 2)


def predict(models, s, p, offset, check=False):
    xy = offset + [p % 128, p // 128]
    owners = s.owners(p, offset)
    if check:
        s.oracle(p, offset, owners)
    labels = []
    reasons = []
    for k, m in enumerate(models):
        lab = s.label[owners[:, k // 2]]
        if k % 2 == 0:
            labels.append(lab)
            reasons.append(np.zeros(len(lab), np.int8))
        y, why = m.classify(xy, lab)
        if check:
            equal(y, w.brute(m, xy, lab))
        labels.append(y)
        reasons.append(why)
    return np.stack(labels, 1), np.stack(reasons, 1)


def select(N, n=524288):
    if N <= n:
        return np.arange(N)
    return np.sort(
        np.random.Generator(np.random.PCG64DXSM(740402)).choice(
            N, n, replace=False
        )
    )


def screen():
    ids, keep, models, s, stats = meshes()
    files = []
    for n in l.STAGES:
        t0 = time.monotonic()
        parts = []
        q = 2 * n * n
        counts = np.zeros((6, 4), int)
        counts[:, 0] = 8 * q * (~keep).sum()
        for i, p in enumerate(ids[keep]):
            off = np.vstack([sample(n, j, p) for j in range(8)])
            y, why = predict(models, s, p, off)
            for k in range(6):
                counts[k] += np.bincount(why[:, k], minlength=4)
            take = np.flatnonzero(x.needed(y))
            if len(take):
                parts.append(
                    (c.phase.launches([p], off[take]), take, y[take], why[take])
                )
        equal(counts.sum(1), 8 * q * len(ids))
        launch, index, y, why = map(np.concatenate, zip(*parts))
        path = BANK / f"grid{n}.npz"
        with path.open("xb") as fobj:
            np.savez(
                fobj, launch=launch, index=index, y=y, why=why, counts=counts
            )
        files.append(
            dict(
                n=n,
                size=len(y),
                counts=counts,
                sha=sha(path),
                seconds=time.monotonic() - t0,
            )
        )
        print(n, len(y), counts, v._peak_memory(), flush=True)
    key = v.ray_key(b.scene()["cacheKey"])
    fp = v._sha256(key)
    assert fp != read(w.ROOT / "manifest.json")["fingerprint"]
    unique, occ = l.dedup(
        np.vstack([np.load(BANK / f"grid{n}.npz")["launch"] for n in l.STAGES])
    )
    selected = select(len(unique))
    with (BANK / "request.npz").open("xb") as stream:
        np.savez(stream, keys=unique, occ=occ, selected=selected)
    seal(
        BANK / "manifest.json",
        dict(
            fix=sha(BANK / "lock"),
            protocol=lock(),
            plan=b.planned()["digest"],
            files=files,
            meshes=stats,
            parents=len(ids),
            active=int(keep.sum()),
            unique=len(unique),
            cap=len(selected),
            request=sha(BANK / "request.npz"),
            rayKey=key,
            fingerprint=fp,
            chunks=x.chunks(unique[selected], fp),
        ),
    )
    print("union", len(unique), "live", len(selected))


def checked():
    m = read(BANK / "manifest.json")
    equal(m["fix"], sha(BANK / "lock"))
    for line in (BANK / "lock").read_text().splitlines():
        digest, file = line.split()
        equal(sha(file), digest)
    equal(m["protocol"], lock())
    equal(m["plan"], b.planned()["digest"])
    b.pop()
    b.load_base()
    b.study(b.planned(), b.planned())
    equal(m["rayKey"], v.ray_key(b.scene()["cacheKey"]))
    equal(m["fingerprint"], v._sha256(m["rayKey"]))
    equal(m["request"], sha(BANK / "request.npz"))
    req = dict(np.load(BANK / "request.npz"))
    keys = req["keys"]
    equal(keys, v.unique_launches(keys))
    equal(req["selected"], select(len(keys)))
    grids = []
    for row in m["files"]:
        path = BANK / ("grid%d.npz" % row["n"])
        equal(row["sha"], sha(path))
        grids.append(dict(np.load(path)))
    equal(keys[req["occ"]], np.vstack([g["launch"] for g in grids]))
    missing = keys[req["selected"]]
    equal(m["cap"], len(missing))
    equal(m["chunks"], x.chunks(missing, m["fingerprint"]))
    return m, req, missing, grids


def rayfile(ch):
    return ROOT / ("ref%04d.h5" % ch["id"])


def ordinary(resume):
    m, req, missing, data = checked()
    live = []

    def factory():
        if not live:
            live.append(b.acquire()[1])
        return live[0]

    for ch in m["chunks"]:
        path = rayfile(ch)
        if not x.pending(path, resume):
            b.receipt(path, ch["count"], m["digest"])
            l.validate(
                path, m, ch, missing[ch["start"] : ch["start"] + ch["count"]]
            )
    count = 0
    t0 = time.monotonic()
    for ch in m["chunks"]:
        path = rayfile(ch)
        start = time.monotonic()
        added = l.run(
            path,
            m,
            ch,
            missing[ch["start"] : ch["start"] + ch["count"]],
            factory,
        )
        if added:
            b.publish(path, added, start)
        count += added
        if ch["id"] % 10 == 0:
            print(
                ch["id"],
                count,
                time.monotonic() - t0,
                v._peak_memory(),
                flush=True,
            )
    equal(count, sum(ref.num_rays for ref in live))
    print(
        "ordinary attempts",
        count,
        "reused",
        len(missing) - count,
        "seconds",
        time.monotonic() - t0,
        v._peak_memory(),
    )


def expand(values, keys, draw, N, n):
    """Joint key-by-draw totals. Certainty hits have index -1."""
    measured = keys >= 0
    total = np.bincount(
        draw,
        weights=values * np.where(measured, N / n if n else 1.0, 1.0),
        minlength=24,
    )
    if N == n:
        return total, np.zeros((24, 24))
    mat = np.zeros((n, 24))
    np.add.at(mat, (keys[measured], draw[measured]), values[measured])
    return total, w.covariance(mat, N)


def score():
    m, req, missing, grids = checked()
    out = ROOT / "results"
    out.mkdir()
    ledger = []
    codes = []
    for ch in m["chunks"]:
        path = rayfile(ch)
        b.receipt(path, ch["count"], m["digest"])
        data = l.validate(
            path, m, ch, missing[ch["start"] : ch["start"] + ch["count"]]
        )
        code = v.reference_outcomes(data, conservative=True)
        codes.extend(code)
        ledger.append(
            dict(
                **ch,
                sha=sha(path),
                seconds=read(path.with_suffix(".receipt"))["seconds"],
                unknown=(c.d.visible(code) < 0).sum(),
                failed=(data["RayStatus"] == v.FAILED).sum(),
                ambiguous=data["Ambiguous"].sum(),
                grazing=data["Grazing"].sum(),
            )
        )
    pd.DataFrame(ledger).to_csv(out / "ledger.csv", index=False)
    np.save(out / "codes.npy", codes)
    N, n = m["unique"], m["cap"]
    ix = np.full(N, -1)
    ix[req["selected"]] = np.arange(n)
    rows = ix[req["occ"]]
    ok = rows >= 0
    keys = rows[ok]
    ref = c.d.visible(np.array(codes))[keys]
    pred = np.vstack([g["y"] for g in grids]).astype(int)
    interior = np.vstack([g["why"] for g in grids]).max(1) == 0
    draw = np.concatenate(
        [
            8 * k + g["index"] // (2 * j * j)
            for k, (j, g) in enumerate(zip(l.STAGES, grids))
        ]
    )
    weights = 1e6 / (m["parents"] * np.repeat([2 * j * j for j in l.STAGES], 8))
    print("observations", len(ref), "unknown", (ref < 0).sum())
    stats = []
    draws = []
    decisions = []
    methods = ["B0", "B1", "Balt", "E0", "E1", "Ealt"]
    for i, j in [*itertools.combinations(range(6), 2), (6, 7)]:
        if i == 6:
            name = "interaction"
            a = x.transitions(pred[ok, 1], pred[ok, 4], ref, pred[ok, 0])
            z = x.transitions(pred[ok, 0], pred[ok, 3], ref, pred[ok, 0])
            parts = dict(
                gain=a["gain"] - z["gain"],
                low=a["low"] - z["high"],
                high=a["high"] - z["low"],
            )
        else:
            name = methods[i] + "-" + methods[j]
            parts = x.transitions(pred[ok, i], pred[ok, j], ref, pred[ok, 0])
        C = {}
        results = {}
        for field, values in parts.items():
            total, cov = expand(
                values * weights[draw[ok]], keys, draw[ok], N, n
            )
            C[field] = cov
            results[field] = total
        records = []
        for k, nr in enumerate(l.STAGES):
            sel = slice(8 * k, 8 * k + 8)
            domain = draw // 8 == k
            row = dict(
                pair=name,
                n=nr,
                disagree=(
                    int(np.sum(pred[domain, i] != pred[domain, j]))
                    if i < 6
                    else None
                ),
            )
            for field, values in parts.items():
                row[field + "Raw"] = values[domain[ok]].sum()
                row[field + "PPM"] = results[field][sel].mean()
            for field in ("gain", "low", "high"):
                est = w.uncertainty(results[field][sel], C[field][sel, sel])
                for key, value in est.items():
                    row[field + key] = value
                half = t.ppf(0.975, 7) * est["se"]
                row[field + "Lo"] = est["mean"] - half
                row[field + "Hi"] = est["mean"] + half
            for d in range(8):
                draws.append(
                    dict(
                        pair=name,
                        n=nr,
                        draw=d,
                        **{
                            field: val[8 * k + d]
                            for field, val in results.items()
                        },
                    )
                )
            count = grids[k]["counts"][1, 0]
            row["interiorPPM"] = (
                parts["gain"][domain[ok] & interior[ok]].sum()
                * N
                / n
                * 1e6
                / count
            )
            stats.append(row)
            records.append(row)
        mid, fine = records[1:]
        shift = abs(fine["gainPPM"] - mid["gainPPM"])
        stable = True
        item = dict(pair=name, shift=shift)
        for field in ("gain", "low", "high"):
            cov = C[field][8:16, 16:].sum() / 64
            err = np.sqrt(
                max(
                    0,
                    mid[field + "se"] ** 2 + fine[field + "se"] ** 2 - 2 * cov,
                )
            )
            stable &= abs(mid[field + "PPM"] - fine[field + "PPM"]) <= 2 * err
            item[field + "ShiftSE"] = err
            item[field + "Cov"] = cov
        status = "inconclusive"
        if stable and fine["lowLo"] > 0 and mid["lowPPM"] > 0:
            status = "improvement"
        if stable and fine["highHi"] < 0 and mid["highPPM"] < 0:
            status = "deterioration"
        decisions.append(
            dict(
                **item,
                status=status,
                stable=stable,
                resolved=abs(fine["gainPPM"]) > 0
                and max(shift, fine["gainHi"] - fine["gainPPM"])
                <= abs(fine["gainPPM"]) * 0.25,
            )
        )
    for name, rows in [
        ("scores", stats),
        ("draws", draws),
        ("decisions", decisions),
    ]:
        pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False)
    print(pd.DataFrame(decisions).to_string(index=False))


def replay_plan():
    import tempfile

    beams = b.load_base()
    scene_data = b.scene()
    prod = f.plan_refinement(b.load_base(False))
    equal(prod.request_digest, f.read_plan(str(b.REQUEST)).request_digest)
    equal(b.check_round(prod), read(ROOT / "round.json")["parents"])
    original = b.pop()
    with tempfile.TemporaryDirectory() as tmp:
        with patch.multiple(
            b, ROOT=Path(tmp), load_base=lambda: beams, scene=lambda: scene_data
        ):
            b.population()
        regenerated = dict(np.load(Path(tmp) / "population.npz"))
        equal(w.a.digest(original), w.a.digest(regenerated))

    def compare(path, obj):
        old = read(path)
        old.pop("digest")
        old.pop("source")
        obj.pop("source")
        equal(old, r._jsonable(obj))

    with patch.dict(globals(), seal=compare):
        plan()
    print("Planning replay complete", flush=True)


def audit():
    m, req, miss, grids = checked()
    ids, keep, models, s, stats = meshes()
    equal(stats, m["meshes"])
    for i in range(2):
        xy = models[2 * i].xy
        for mesh in models[2 * i : 2 * i + 2]:
            equal(mesh.classify(xy, mesh.label)[0], mesh.label)
    for n, g in zip(l.STAGES, grids):
        for p in ids[~keep][::900]:
            y, _ = predict(models, s, p, sample(n, 0, p)[:3], True)
            equal(y, y[0, 0])
        for i in np.linspace(0, len(g["launch"]) - 1, 24, dtype=int):
            p = int(g["launch"][i, 0])
            j, k = divmod(g["index"][i], 2 * n * n)
            off = sample(n, j, p)[k : k + 1]
            equal(off, g["launch"][i : i + 1, 1:])
            equal(predict(models, s, p, off, True)[0], g["y"][i : i + 1])
        for p in np.unique(g["launch"][:, 0]).astype(int):
            ix = g["launch"][:, 0] == p
            off = np.vstack([sample(n, j, p) for j in range(8)])
            y, why = predict(models, s, p, off)
            equal(np.flatnonzero(x.needed(y)), g["index"][ix])
            equal(y[g["index"][ix]], g["y"][ix])
        print("screen replay", n, flush=True)
    ordinary(True)
    codes = np.load(ROOT / "results/codes.npy")
    equal(len(codes), m["cap"])
    equal(len(list(ROOT.glob("ref*.reserved"))), len(m["chunks"]))
    truth = c.d.visible(codes)
    mapped = np.full(m["unique"], -1)
    mapped[req["selected"]] = np.arange(len(truth))
    df = pd.read_csv(ROOT / "results/draws.csv")
    start = 0
    for n, g in zip(l.STAGES, grids):
        y = g["y"]
        loc = mapped[req["occ"][start : start + len(y)]]
        known = loc >= 0
        ref = truth[loc[known]]
        start += len(y)
        one, two = y[known, 3], y[known, 4]
        diff = np.where(
            (one >= 0) & (two >= 0) & (ref >= 0),
            abs(one - ref) - abs(two - ref),
            0,
        )
        raw = (
            np.bincount(
                g["index"][known] // (2 * n * n), weights=diff, minlength=8
            )
            * m["unique"]
            / m["cap"]
        )
        close(
            raw * 1e6 / (len(ids) * 2 * n * n),
            df[(df.n == n) & (df.pair == "E0-E1")].gain,
        )
        print("absolute recount", n, raw, raw.sum())
    equal(start, len(req["occ"]))
    print("Validated", v._peak_memory())


def diagram():
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    _, _, ms, _, _ = meshes()
    left, right = ms[2:]
    both = set(map(tuple, right.tri))
    f = next(
        i for i in np.flatnonzero(left.mixed) if tuple(left.tri[i]) not in both
    )
    center = left.xyz[f].mean(0)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.5), layout="constrained")
    for ax, mesh, title in zip(
        axes, [left, right], ["Canonical", "Opposite diagonal"]
    ):
        ax.add_collection(
            LineCollection(
                mesh.xyz[:, [0, 1, 2, 0]], colors="#a6b2bf", linewidths=1
            )
        )
        ax.add_collection(
            LineCollection(w.segments(mesh, 1), colors="#b53656", linewidths=2)
        )
        for k, color in enumerate(["#19293e", "#1296c0"]):
            ax.scatter(*mesh.xy[mesh.label == k].T, s=22, c=color, zorder=4)
        ax.set_title(title)
        ax.set_xlim(center[0] - 1, center[0] + 1)
        ax.set_ylim(center[1] + 1, center[1] - 1)
        ax.set_aspect("equal")
    if (ROOT / "mesh.png").exists():
        raise FileExistsError()
    fig.savefig(ROOT / "mesh.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
