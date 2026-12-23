# Distributed under the MIT License.
# See LICENSE.txt for details.
"""P7A.5d.2 sealed tangent-only longest-edge experiments."""

import hashlib
import json
import math
import os
import sys
import time
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq
from scipy.spatial import cKDTree

from spectre.Visualization import BeamHermite as h
from spectre.Visualization import BeamNeighbors as nb
from spectre.Visualization import RenderBeams as rb

z, e = h.z, h.e
w, b = z.w, z.b
ROOT = Path("out/critical7a5d2/run1")
BANK = ROOT / "bank"
S = 6 * 2**20
REG = [
    (0, 0, 28.55, 29.05),
    (0, 4, 20.03, 20.06),
    (2, 3, 15.08, 15.10),
    (1, 6, 22.75, 24.50),
]
CHECK = [0, 16, 32, 64, 128, 256, 512, 1024, 1536]
CAP = dict(A=2304, B=12288, C=4096)
norm = np.linalg.norm


def lock():
    for line in (ROOT / "lock").read_text().splitlines():
        sha, file = line.split()
        eq(b.sha(file), sha)
    eq((ROOT / "control.exit").read_text().strip(), "0")
    return b.sha(ROOT / "lock")


def atomic(file, data):
    if file.exists():
        eq(file.read_bytes() == data, True)
        return
    tmp = file.with_suffix(".part" + str(time.time_ns()))
    with tmp.open("xb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    os.link(tmp, file)
    tmp.unlink()


def seal(path, obj):
    atomic(
        path,
        json.dumps(
            z.r._jsonable(obj), sort_keys=True, allow_nan=False
        ).encode(),
    )
    return b.sha(path)


def table(file, rows):
    atomic(file, pd.DataFrame(rows).to_csv(index=False).encode())


def base(i):
    p = h.ROOT / "ingest" / f"{i}E66.npz"
    eq(b.sha(p), json.loads((p.parent / "seal").read_text())["files"][p.name])
    a = h.load(p)
    a["key"] = np.rint(a["xy"] * S).astype(np.int64)
    eq(a["key"] / S, a["xy"])
    a["gen"] = np.zeros(len(a["xy"]), int)
    return a


def midpoint(a, b1):
    v = a + b1
    if np.any(v % 2):
        return None
    return tuple(map(int, v // 2))


def topology(key):
    # Normalize away global powers of two before exact integer predicates.
    factor = int(np.gcd.reduce(key.ravel()))
    assert key.max() <= 128 * S and key.min() >= -S
    points = key // factor
    for divisor in [1, 16, 256, 4096, 65536, 2**20]:
        ids = np.flatnonzero((key % divisor == 0).all(1))
        if len(ids) < 3:
            continue
        seed = ids[w.Delaunay(points[ids]).simplices.astype(int)]
        x = points[seed]
        if not (w.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]) > 0).all():
            continue
        for idx in np.setdiff1d(np.arange(len(points)), seed.ravel()):
            seed = insert(points, seed, idx)
        with patch.object(
            w, "Delaunay", lambda p: SimpleNamespace(simplices=seed)
        ):
            try:
                return w.topology(points)
            except AssertionError:
                if divisor == 2**20:
                    raise
    raise ValueError("degenerate mesh")


def insert(points, tri, idx):
    # Restore an omitted interior vertex before exact circle flips.
    x = points[tri] - points[idx]
    cross = np.stack([w.cross(x[:, i], x[:, (i + 1) % 3]) for i in range(3)], 1)
    inside = (cross >= 0).all(1)
    assert inside.sum() in [1, 2]
    j, k = np.where(inside[:, None] & (cross > 0))
    new = np.column_stack(
        [tri[j, k], tri[j, (k + 1) % 3], np.full(len(j), idx)]
    )
    assert len(new) == inside.sum() + 2
    return np.vstack([tri[~inside], new])


def features(a, tri):
    x = a["xy"][tri]
    t = a["t"][tri]
    v = a["n"][tri]
    good = a["usable"][tri]
    label = a["label"][tri]
    det = h.dot(v, np.cross(t[..., 0], t[..., 1]))
    size = norm(t, axis=(2, 3))
    reliable = good & (abs(det) > 128 * np.finfo(float).eps * size**2)
    both = (reliable & (det > 0)).any(1) & (reliable & (det < 0)).any(1)
    ext = res = var = np.full(len(tri), np.nan)
    for i, j in h.permutations(range(3), 2):
        d = np.einsum("nij,nj->ni", t[:, i], x[:, j] - x[:, i])
        rho = norm(d, axis=1)
        ext = np.fmax(ext, np.where(good[:, i], rho, np.nan))
        pred = v[:, i] * np.cos(rho[:, None]) + d * np.sinc(
            rho[:, None] / np.pi
        )
        pair = good[:, i] & good[:, j]
        res = np.fmax(res, np.where(pair, e.angle(pred, v[:, j]), np.nan))
        ratio = norm(t[:, i] - t[:, j], axis=(1, 2)) / np.maximum(
            1e-14, np.maximum(size[:, i], size[:, j])
        )
        var = np.fmax(var, np.where(pair, ratio, np.nan))
    return dict(
        ext=ext,
        res=res,
        var=var,
        both=both,
        uncertain=(good & ~reliable).any(1),
        mixed=(label == 0).any(1) & (label == 1).any(1),
        invalid=(label < 0).any(1),
    )


def shallow(i):
    a = base(i)
    tri = a["tri"]
    ids = np.flatnonzero(np.ptp(a["label"][tri], axis=1) > 0)
    f = features(a, tri[ids])
    pairs = defaultdict(list)
    for j, row in enumerate(tri[ids]):
        for u, v in h.edges:
            p, q = sorted([row[u], row[v]])
            if set(a["label"][[p, q]]) == {0, 1}:
                pairs[p, q].append(j)
    occupied = set(map(tuple, a["key"]))
    rows = []
    for (p, q), ix in sorted(pairs.items()):
        key = midpoint(a["key"][p], a["key"][q])
        if key is None or key in occupied:
            continue
        occupied.add(key)
        length = norm(a["xy"][p] - a["xy"][q])
        ext, res = [np.fmax.reduce(f[name][ix]) for name in ["ext", "res"]]
        score = length * (1 + np.log1p(np.nan_to_num(ext)))
        rows.append(
            dict(
                p=p,
                q=q,
                x=key[0],
                y=key[1],
                length=length,
                extent=ext,
                residual=res,
                A=score,
                AR=score * (1 + np.nan_to_num(res) / np.pi),
            )
        )
    df = pd.DataFrame(rows)
    orders = {
        "U": (
            np.random.Generator(np.random.PCG64DXSM([750502, i])).permutation(
                len(df)
            )
        )
    }
    orders.update(
        {
            name: np.argsort(-df[name].values, kind="stable")
            for name in ("A", "AR")
        }
    )
    for k, idx in orders.items():
        df["rank" + k] = np.argsort(idx) + 1
    table(ROOT / f"orders{i}.csv", df)
    return {
        k: df[["x", "y"]].values[ix[:256]].tolist() for k, ix in orders.items()
    }, dict(
        edges=len(pairs),
        excluded=len(pairs) - len(df),
        invalid=int(f["invalid"].sum()),
        shared=sum(map(len, pairs.values())) - len(pairs),
    )


def plan():
    orders = [shallow(i) for i in range(3)]
    print([s[1] for s in orders])
    seal(
        ROOT / "plan",
        dict(
            protocol=lock(),
            orders=orders,
            files=[b.sha(ROOT / f"orders{i}.csv") for i in range(3)],
        ),
    )


def quota(stage, used, n):
    if n <= 0 or n > 256 or used + n > CAP[stage]:
        raise ValueError("attempt budget")


def new_values(data):
    n = data["SkyDirection"]
    T = data["SkyJacobian"] @ data["PixelJacobian"]
    code, flags = z.v.beam_central_outcomes(data, np.arange(len(n)))
    label = np.where(flags["Union"], -1, z.c.d.visible(code))
    valid = (
        (label == 1)
        & data["BeamValid"].astype(bool)
        & np.isfinite(T).all((1, 2))
        & np.isfinite(n).all(1)
    )
    return dict(n=n, t=T, label=label, usable=valid)


class Cache:
    def __init__(self, live=False, resume=False):
        self.live = live
        self.resume = resume
        self.bound = {}
        self.seen = {}
        self.data = []
        self.names = []
        self.charged = defaultdict(int)
        self.calls = 0
        self.protocol = lock()
        BANK.mkdir(exist_ok=True)
        self.existing = {
            p.stem: int(json.loads(p.read_text())[0])
            for p in BANK.glob("*.reserved")
        }

    def batch(self, name, i, keys, origin=None, context=None):
        stage = name[0]
        tight = stage == "C"
        solver = (i, tight)
        keylist = [tuple(map(int, k)) for k in keys]
        assert len(set(keylist)) == len(keys)
        path = BANK / (name + ".npz")
        todo = [k for k in keylist if (solver, k) not in self.seen]
        if solver not in self.bound:
            if self.live:
                self.bound[solver] = z.binding(
                    z.SPINS[i], 1e-10 if tight else 1e-6, 2000 if tight else 500
                )[:2]
            else:
                self.bound[solver] = (
                    json.loads(path.with_suffix(".json").read_text())["solver"],
                    None,
                )
        settings, beam = self.bound[solver]
        if todo:
            xy = np.array(todo) / S
            enc = z.encode(xy)
            if origin:
                for j, k in enumerate(todo):
                    if k in origin:
                        enc[j] = origin[k]
            close(
                z.b.h.positions(enc[:, 0].astype(int)) + enc[:, 1:],
                xy,
                atol=2e-14,
                rtol=0,
            )
            ids = np.c_[
                enc[:, 0],
                3000000 + sum(self.charged.values()) + np.arange(len(enc)),
                enc[:, 1:],
            ]
        else:
            ids = np.empty((0, 4))
        rec = dict(
            protocol=self.protocol,
            version=1,
            solver=settings,
            spin=i,
            requests=keylist,
            missing=todo,
            ids=ids,
            before=CAP[stage] - self.charged[stage],
            context=context,
        )
        proof = seal(path.with_suffix(".json"), rec)
        if not todo:
            return
        n = len(todo)
        quota(stage, self.charged[stage], n)
        if z.d.x.pending(path, self.resume):
            if not self.live:
                raise ValueError("offline miss")
            quota(
                stage,
                sum(v for k, v in self.existing.items() if k[0] == stage),
                n,
            )
            b.reserve(path, n, n, proof)
            self.existing[name] = n
            start = time.monotonic()
            data, meta = beam.trace(
                batch=z.r.STUDY_BATCH,
                ray_indices=ids[:, 0].astype(np.uint64),
                sample_ids=ids[:, 1].astype(np.uint64),
                pixel_offsets=np.ascontiguousarray(ids[:, 2:]),
            )
            z.r.check_rows(data, meta, ids, settings)
            z.write(path, identity=ids, **data)
            b.publish(path, n, start)
            self.calls += n
        b.receipt(path, n, proof)
        data = h.load(path)
        eq(data["identity"], ids)
        self.charged[stage] += n
        self.names.append(name)
        self.data.append(
            dict(
                **new_values(data),
                ids=ids[:, :2].astype(int),
                offset=ids[:, 2:],
                time=data["Time"],
                status=data["RayStatus"],
            )
        )
        for j, k in enumerate(todo):
            self.seen[solver, k] = len(self.data) - 1, j

    def get(self, i, keys, tight=False):
        loc = [self.seen[(i, tight), tuple(k)] for k in keys]
        return {
            key: np.array([self.data[m][key][j] for m, j in loc])
            for key in self.data[0]
        }


def A(cache):
    plan = json.loads((ROOT / "plan").read_text())
    eq(plan["protocol"], lock())
    for i, (orders, _) in enumerate(plan["orders"]):
        keys = sorted(set(tuple(k) for sites in orders.values() for k in sites))
        for j in range(0, len(keys), 256):
            cache.batch(
                f"A{i}_{j//256}",
                i,
                keys[j : j + 256],
                context=b.sha(ROOT / "plan"),
            )


def run():
    task = sys.argv[1]
    if task == "hzero":
        with (
            z.c.d.offline(),
            patch.object(z, "table", side_effect=AssertionError),
            patch.object(z, "BC", ROOT / "absent"),
        ):
            hzero(sys.argv[2])
        return
    if task in [
        "audit",
        "plots",
        "screen",
        "score",
        "photo",
        "cost",
        "limits",
        "summary",
        "synthetic",
    ]:
        return offline(task)
    if task == "freeze":
        with (
            z.c.d.offline(),
            patch.object(h, "normalize", normalize),
            patch.object(z, "table", side_effect=AssertionError),
            patch.object(z, "BC", ROOT / "missing"),
        ):
            freeze(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else None)
        return
    if task == "plan":
        with z.c.d.offline():
            plan()
        return
    if task not in ("A", "B", "C"):
        raise ValueError("Unknown stage")
    live = "--live" in sys.argv
    if live:
        z.rt.initialize(num_threads=6)
        eq(z.rt.num_threads(), 6)
    from contextlib import nullcontext

    with nullcontext() if live else z.c.d.offline():
        replay(task, live, "--resume" in sys.argv)


def replay(task, live, resume):
    cache = Cache(live, resume)
    A(cache)
    if task == "B":
        B(cache)
    if task == "C":
        restore(cache)
        C(cache)
    print("cost", dict(cache.charged), "new", cache.calls, z.v._peak_memory())


def extend(a, cache, i, keys, gens):
    if not len(keys):
        return a
    rec = cache.get(i, keys)
    rec.update(key=np.array(keys), xy=np.array(keys) / S, gen=np.array(gens))
    x = np.concatenate([a["key"], rec["key"]])
    order = np.lexsort(x.T[::-1])
    data = {
        k: np.concatenate([v, rec[k]])[order]
        for k, v in a.items()
        if k != "tri"
    }
    assert np.all(np.diff(data["key"], axis=0).any(1))
    data["tri"] = topology(data["key"])
    return data


def local(a, reg, full=False):
    _, k, l, r = REG[reg]
    u = z.axis(k)
    pos = (a["xy"] - z.CENTER) @ np.stack([u, z.axis((k + 2) % 8)], 1)
    tri = a["tri"]
    # Broad phase followed by the exact rectangle separating axes.
    v = pos[tri]
    mask = (
        (v.max(1) >= [l - 0.250000000001, -0.270000000001])
        & (v.min(1) <= [r + 0.250000000001, 0.270000000001])
    ).all(1)
    candidate = np.flatnonzero(mask)

    def sat(x, pad):
        y = x - [(l + r) / 2, 0]
        half = np.array([(r - l) / 2 + pad, 0.02 + pad])
        hit = (y.max(1) >= -half - 1e-12).all(1) & (
            y.min(1) <= half + 1e-12
        ).all(1)
        for j, q in h.edges:
            n = (x[:, j] - x[:, q])[:, ::-1] * [-1, 1]
            proj = np.einsum("ijk,ik->ij", y, n)
            bnd = abs(n) @ half
            hit &= (proj.max(1) >= -bnd - 1e-14) & (proj.min(1) <= bnd + 1e-14)
        return hit

    core = candidate[sat(v[candidate], 0.0)]

    def codes(t):
        return np.stack(
            [
                np.minimum(t[:, j], t[:, q]) * len(pos)
                + np.maximum(t[:, j], t[:, q])
                for j, q in h.edges
            ],
            1,
        )

    around = np.arange(len(v)) if full else candidate[sat(v[candidate], 0.25)]
    sel = around[np.isin(codes(tri[around]), codes(tri[core])).any(1)]
    x = v[sel]
    # Segment distance from vertex projections and endpoint projections.
    dist = np.hypot(x[:, :, 0] - np.clip(x[:, :, 0], l, r), x[:, :, 1]).min(1)
    for j, q in h.edges:
        d = x[:, q] - x[:, j]
        for point in ([l, 0], [r, 0]):
            delta = point - x[:, j]
            along = np.clip(h.dot(delta, d) / h.dot(d, d), 0, 1)
            dist = np.minimum(dist, norm(delta - along[:, None] * d, axis=1))
    # Segment intersects triangle iff the segment and triangle overlap
    # on their edge normals, including the transverse axis.
    hit = (x[:, :, 1].min(1) <= 1e-13) & (x[:, :, 1].max(1) >= -1e-13)
    for j, q in h.edges:
        n = (x[:, j] - x[:, q])[:, ::-1] * [-1, 1]
        y = np.einsum("ijk,ik->ij", x - [(l + r) / 2, 0], n)
        half = abs(n[:, 0]) * (r - l) / 2
        hit &= (y.min(1) <= half + 1e-14) & (y.max(1) >= -half - 1e-14)
    dist[hit] = 0
    return core, sel, dist


def priority(length, d, f):
    g = length / (1 + (d / length) ** 2)
    score = (
        g
        * (1.0 + f["mixed"] + f["both"])
        * (1 + np.log1p(np.nan_to_num(f["ext"])))
        * (1 + np.nan_to_num(f["res"]) / np.pi)
        * (1 + np.nan_to_num(f["var"]))
    )
    return g, score


def choose(a, reg, policy, count, n):
    core, sel, dist = local(a, reg)
    tri = a["tri"][sel]
    f = features(a, tri)
    grid = a["key"]
    edge = np.sort(np.stack([tri[:, [j, q]] for j, q in h.edges], 1), 2)
    length = ((grid[edge[:, :, 0]] - grid[edge[:, :, 1]]) ** 2).sum(2)
    g, score = priority(np.sqrt(length.max(1)) / S, dist, f)
    occupied = set(map(tuple, grid))
    queues = [{}, {}]
    retired = 0
    for j, row in enumerate(edge):
        if f["invalid"][j]:
            continue
        for l in sorted(range(3), key=lambda l: (-length[j, l], *row[l])):
            u, v = row[l]
            key = midpoint(grid[u], grid[v])
            if key is not None and key not in occupied:
                break
        else:
            retired += 1
            continue
        for dest, s in zip(queues, (g, score)):
            rank = (-s[j], int(u), int(v), j)
            if key not in dest or rank < dest[key]:
                dest[key] = rank
    lists = [sorted(q, key=q.get, reverse=True) for q in queues]
    chosen = {}
    for offset in range(min(n, len(queues[0]))):
        which = int(policy == "D" and (count + offset + 1) % 4 != 0)
        pool = lists[which]
        while pool[-1] in chosen:
            pool.pop()
        key = pool.pop()
        _, u, v, j = queues[which][key]
        chosen[key] = dict(
            key=key,
            gen=int(1 + max(a["gen"][u], a["gen"][v])),
            u=grid[u].tolist(),
            v=grid[v].tolist(),
            face=int(sel[j]),
            rule="GD"[which],
            G=g[j],
            D=score[j],
            distance=dist[j],
            **{
                k: val[j].item() if np.isfinite(val[j]) else None
                for k, val in f.items()
            },
        )
    return list(chosen.values()), dict(
        core=len(core),
        faces=len(sel),
        invalid=int(f["invalid"].sum()),
        retired=retired,
        available=len(queues[0]),
    )


def trajectory(cache, reg, pol):
    i = REG[reg][0]
    a = base(i)
    history = []
    costs = []
    while len(history) < 1536:
        j = len(history)
        n = min(16, next(v for v in CHECK if v > j) - j)
        picks, stats = choose(a, reg, pol, j, n)
        name = f"B{reg}{pol}_{j:04d}"
        if not picks:
            break
        keys = [x["key"] for x in picks]
        ctx = dict(
            history=hashlib.sha256(
                a["key"].tobytes()
                + a["tri"].tobytes()
                + a["label"].tobytes()
                + a["t"].tobytes()
            ).hexdigest(),
            stats=stats,
            picks=picks,
        )
        cache.batch(name, i, keys, context=ctx)
        a = extend(a, cache, i, keys, [x["gen"] for x in picks])
        history.extend(picks)
        costs.append(name)
        if len(history) in CHECK:
            print(
                "checkpoint",
                reg,
                pol,
                len(history),
                a["gen"].max(),
                z.v._peak_memory(),
                flush=True,
            )
    seal(ROOT / f"B{reg}{pol}", dict(history=history, batches=costs))
    return history


def B(cache):
    for reg in range(4):
        for pol in "GD":
            trajectory(cache, reg, pol)


def histories(reg, pol):
    return json.loads((ROOT / f"B{reg}{pol}").read_text())


def restore(cache, nreg=4, skip=None):
    for reg in range(nreg):
        for policy in "GD":
            if (reg, policy) == skip:
                continue
            rec = histories(reg, policy)
            history = rec["history"]
            for name in rec["batches"]:
                obj = json.loads((BANK / (name + ".json")).read_text())
                j = int(name.split("_")[1])
                batch = obj["context"]["picks"]
                eq(batch, history[j : j + len(batch)])
                cache.batch(
                    name,
                    REG[reg][0],
                    [v["key"] for v in batch],
                    context=obj["context"],
                )


def arm(cache, reg, pol, n):
    history = histories(reg, pol)["history"][:n]
    assert len(history) == n
    i = REG[reg][0]
    return extend(
        base(i),
        cache,
        i,
        [r["key"] for r in history],
        [r["gen"] for r in history],
    )


def needed(a, reg):
    core, sel, _ = local(a, reg, True)
    vertices = set(a["tri"][sel].ravel())
    _, k, l, r = REG[reg]
    # Every nearest site must lie within d(mid)+cell width.
    count = math.ceil((r - l) * 4096)
    mid = z.radial(k, l + (np.arange(count) + 0.5) * (r - l) / count)
    for available in (np.ones(len(a["key"]), bool), a["usable"]):
        ids = np.flatnonzero(available)
        tree = cKDTree(a["xy"][ids])
        for group in tree.query_ball_point(
            mid, tree.query(mid)[0] + (r - l) / count + 1e-10
        ):
            vertices.update(ids[group])
    return set(map(tuple, a["key"][list(vertices)]))


def checkpoints(reg):
    limit = min(len(histories(reg, p)["history"]) for p in "GD")
    return sorted(set([n for n in CHECK if n <= limit] + [limit]))


def compact(cache, reg):
    trials = {}
    for n in checkpoints(reg)[:0:-1]:
        sites = [needed(arm(cache, reg, pol, n), reg) for pol in "GD"]
        union = sorted(sites[0] | sites[1])
        trials[str(n)] = [len(sites[0]), len(sites[1]), len(union)]
        if len(union) <= 1024:
            return dict(n=n, trials=trials, keys=union)
    return dict(n=0, trials=trials, keys=[])


def C(cache, limit=4):
    for reg, (i, k, l, r) in enumerate(REG[:limit]):
        p = ROOT / f"C{reg}"
        if p.exists():
            rec = json.loads(p.read_text())
            eq(rec["inputs"], [b.sha(ROOT / f"B{reg}{pol}") for pol in "GD"])
        else:
            rec = dict(
                **compact(cache, reg),
                inputs=[b.sha(ROOT / f"B{reg}{pol}") for pol in "GD"],
            )
            seal(p, rec)
        print("tight plan", reg, rec["trials"], flush=True)
        keys = rec["keys"]
        assert len(keys) <= 1024
        a = base(i)
        orig = {
            tuple(key): [ray, *off]
            for key, ray, off in zip(a["key"], a["ids"][:, 0], a["offset"])
        }
        for j in range(0, len(keys), 256):
            cache.batch(
                f"C{reg}_{j//256}",
                i,
                keys[j : j + 256],
                origin=orig,
                context=b.sha(p),
            )


def tighten(a, cache, reg):
    # Keep geometry. Unreplayed sites have unknown status.
    i = REG[reg][0]
    x = needed(a, reg)
    idx = np.array([j for j, k in enumerate(a["key"]) if tuple(k) in x])
    tight = cache.get(i, a["key"][idx], True)
    eq(tight["offset"], a["offset"][idx])
    eq(tight["ids"][:, 0], a["ids"][idx, 0])
    out = a.copy()
    for key, missing in dict(
        t=np.nan, n=np.nan, usable=False, label=-1
    ).items():
        out[key] = np.full_like(a[key], missing)
        out[key][idx] = tight[key]
    return out


def metadata():
    for i in range(3):
        a = base(i)
        if i == 0:
            m = e.x.read(60)[0]
            banks = [
                e.x.baseline(60).arrays,
                e.x.archived(60).arrays,
                e.x.read_tangent(m),
            ]
            mask = e.x.read(60)[1]["mask"]
        else:
            with (
                patch.object(z.d, "ROOT", z.DONOR if i == 2 else z.d.ROOT),
                z.d.active(),
            ):
                p = b.planned()
                banks = [b.load_base().arrays, b.study(p, p).arrays]
                mask = b.pop()["mask"]
        lookup = {
            (int(ray), *off): (d, j)
            for d in banks
            for j, (ray, off) in enumerate(zip(d["RayIndex"], d["PixelOffset"]))
        }
        src = [
            lookup[(int(ray), *off)]
            for ray, off in zip(a["ids"][:, 0], a["offset"])
        ]
        raw = {
            key: np.array([d[key][j] for d, j in src])
            for key in (
                "State",
                "Time",
                "SkyJacobian",
                "PixelJacobian",
                "RayStatus",
                "SkyDirection",
                "SampleId",
            )
        }
        eq(raw["SkyDirection"], a["n"])
        eq(raw["SkyJacobian"] @ raw["PixelJacobian"], a["t"])
        eq(raw["SampleId"], a["ids"][:, 1])
        z.write(ROOT / f"meta{i}.npz", mask=mask, **raw)


def field(a, i):
    with patch.object(w, "topology", lambda points: a["tri"]):
        mesh = w.Mesh(a["key"], a["label"], S)
    eq(mesh.xy, a["xy"])
    f = e.Field.__new__(e.Field)
    f.m = mesh
    f.grid = np.arange(len(a["key"]))
    f.p, f.sid = a["ids"].T
    f.xy = z.b.h.positions(f.p.astype(int))
    f.off = a["offset"]
    f.z = f.xy + f.off
    f.lab = a["label"]
    f.usable = a["usable"]
    f.basis = np.stack(rb.oriented_source_basis(a["n"]), axis=1)
    f.mat = f.basis @ a["t"]
    f.rows = dict(SkyDirection=a["n"])
    f.index = SimpleNamespace(
        classes=np.where(f.usable, nb._ESCAPED_CLASS, -1),
        footprints=dict(SkyMap=f.mat, Basis=f.basis),
        rows=f.rows,
        mask_code=h.load(ROOT / f"meta{i}.npz")["mask"],
    )
    f.L = np.zeros(len(f.p))
    f.trees = [
        (ids, cKDTree(f.z[ids])) for ids in (f.grid, np.flatnonzero(f.usable))
    ]
    return f


def evaluate(f, points):
    with patch.object(e, "hybrid", lambda base, vis: (base == 0) & (vis == 1)):
        pred = dict(z.predict(f, points))["D3"]
    face = pred.face.values
    unknown = (pred.base.values < 0) | ((face >= 0) & ~f.m.valid[face])
    pred.loc[unknown, "visible"] = -1
    # D1 cannot be certified if an unknown site might be closer.
    d1 = (
        (pred.base.values == 0)
        & (pred.visible.values == 1)
        & (face >= 0)
        & ~f.usable[f.m.tri[face]].any(1)
    )
    if d1.any() and (f.lab < 0).any():
        x = points[d1]
        missing = cKDTree(f.z[f.lab < 0]).query(x)[0]
        unknown[d1] |= missing <= f.trees[1][1].query(x)[0] + 2e-10
    pred.loc[unknown, "ok"] = False
    pred.loc[unknown, ["x", "y", "z", "det", "small"]] = np.nan
    return pred


def cuts(f, k, l, r):
    u = z.axis(k)
    values = [l, r]
    for a in u:
        if a:
            values.extend(np.arange(1, 65) / abs(a))
    # Voronoi transitions are on Delaunay bisectors. Extra ties at
    # cocircular centers are already endpoints of adjacent bisectors.
    mesh = f.m
    for j, q in h.edges:
        x, y = mesh.xyz[:, j] - z.CENTER, mesh.xyz[:, q] - z.CENTER
        mid = (x + y) * 0.5
        delta = x - y
        den = delta @ u
        t = h.dot(mid, delta) / np.where(abs(den) > 1e-13, den, np.nan)
        sel = (t > l) & (t < r)
        ix = np.flatnonzero(sel)
        ix = ix[norm(x[ix] - t[ix, None] * u, axis=1) < 0.71]
        if len(ix):
            d = f.trees[0][1].query(z.radial(k, t[ix]))[0]
            values.extend(
                t[ix][norm(x[ix] - t[ix, None] * u, axis=1) <= d + 1e-9]
            )
    mat = mesh.affine[:, 2:].reshape(-1, 2, 2)
    off = np.einsum("nij,nj->ni", mat, z.CENTER - mesh.affine[:, :2])
    slope = mat @ u
    c0 = np.c_[1 - off.sum(1), off]
    c1 = np.c_[-slope.sum(1), slope]
    with np.errstate(invalid="ignore", divide="ignore"):
        t = -c0 / c1
    lo = np.maximum(l, np.max(np.where(c1 > 1e-10, t, -np.inf), 1))
    hi = np.minimum(r, np.min(np.where(c1 < -1e-10, t, np.inf), 1))
    hit = (hi > lo) & ~((abs(c1) < 1e-10) & (c0 < -1e-9)).any(1)
    values.extend(lo[hit])
    values.extend(hi[hit])
    for j in np.flatnonzero(hit & mesh.mixed):
        denom = c1[j] @ mesh.scores[j]
        if abs(denom) > 1e-12:
            values.append((1e-11 - c0[j] @ mesh.scores[j]) / denom)
        vertices = mesh.tri[j]
        choices = vertices[f.usable[vertices]]
        if not len(choices):
            # Include global usable-nearest bisectors for a D1 fallback.
            tree = f.trees[1][1]
            mid = z.CENTER + u * (lo[j] + hi[j]) / 2
            pool = f.trees[1][0][
                tree.query_ball_point(
                    mid, tree.query(mid)[0] + hi[j] - lo[j] + 1e-9
                )
            ]
            for a, b1 in combinations(pool, 2):
                x, y = f.z[[a, b1]] - z.CENTER
                den = (x - y) @ u
                if abs(den) > 1e-13:
                    values.append((x - y) @ (x + y) / 2 / den)
        for a, b1 in combinations(choices, 2):

            def poly(row):
                v = f.mat[row] @ u
                w1 = f.mat[row] @ (z.CENTER + lo[j] * u - f.z[row])
                return np.array([v @ v, 2 * v @ w1, w1 @ w1])

            for root in z.zeros(*(poly(a) - poly(b1))):
                if 0 < root < hi[j] - lo[j]:
                    values.append(root + lo[j])
    grid = np.unique(np.clip(values, l, r))
    return grid[np.r_[np.diff(grid) > 1e-10, True]]


def partition(f, m, k, l, r):
    t = cuts(f, k, l, r)
    p = z.radial(k, (t[1:] + t[:-1]) / 2)
    x = evaluate(f, p)
    x["lo"] = t[:-1]
    x["hi"] = t[1:]
    x["site"] = x.owner
    x["native"] = (x.face >= 0) & m["ok"][x.face] & (x.visible == 1)
    # Retain the same native piece across irrelevant nearest-site ties.
    code = np.where(x.native, x.face, -1 - x.site)
    boundary = np.r_[
        True,
        (np.diff(code) != 0)
        | (np.diff(x.visible) != 0)
        | (np.diff(x.face) != 0)
        | ((np.diff(x.base) != 0) & ~x.native.values[1:]),
    ]
    x = x[boundary].reset_index(drop=True)
    x["hi"] = np.r_[x.lo.values[1:], r]
    return x


def fallback(f, x, k):
    events = []
    for row in x[x.ok & ~x.native].itertuples():
        for rad, order in z.rings(f, k, row.site, row.lo, row.hi):
            step = min(
                1e-7,
                (rad - row.lo) / 2,
                (row.hi - rad) / 2,
                0.1 / max(1, norm(f.mat[row.site])),
            )
            _, _, d = z.mapped(
                f, np.repeat(row.site, 2), z.radial(k, [rad - step, rad + step])
            )
            events.append(
                dict(
                    radius=rad,
                    order=order,
                    face=row.face,
                    owner=row.site,
                    isolated=step > 1e-10,
                    left=np.sign(d[0]),
                    right=np.sign(d[1]),
                    status="ring",
                    generic=False,
                    method="fallback",
                )
            )
    if events:
        radii = np.array([v["radius"] for v in events])
        xy = z.radial(k, radii)
        s = np.vstack(
            [
                xy + u * z.axis((k + 2) % 8)
                for u in (-1e-7, 1e-7, -1e-9, 1e-9, 0)
            ]
        )
        q = evaluate(f, s)
        same = (
            np.ptp(q.owner.values.reshape(5, -1), axis=0) == 0
        ) & q.ok.values.reshape(5, -1).all(0)
        for row, v in zip(events, same):
            row["seam"] = not v
    return events


def poly_events(m, x, k):
    ids = np.flatnonzero(x.native)
    if not len(ids):
        return []
    roots = []
    meta = {}
    ARMS = h.ARMS
    coefficients, isolate, basis, fold, evaluate = (
        h.coefficients,
        h.isolate,
        h.basis,
        h.fold,
        h.evaluate,
    )

    for r, name in enumerate(ARMS, 1):
        p = x.iloc[ids]
        aa, bb, scale = coefficients(
            m, r, p.face.values, z.radial(k, p.lo), z.radial(k, p.hi)
        )
        for j, ap, bp, s in zip(ids, aa, bb, scale):
            for u, v, status, res, slope in isolate(ap, bp, s):
                length = x.hi[j] - x.lo[j]
                l = x.lo[j] + u * length
                hi_ = x.lo[j] + v * length
                radius = (l + hi_) / 2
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
                        np.sign(evaluate(m, r, idx, pos + delta * offsets)[2])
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
                        hi=hi_,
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
    return roots


def data(a):
    return {k: a[k] for k in "xy tri label n t usable ids offset".split()}


def geometry(a):
    return h.build(data(a))


def frozen(case):
    p = ROOT / case
    files = json.loads((p / "seal").read_text())
    eq(h.digest(p), files)
    return p


def store_case(case, a, i, ks, reg=None, tight=False):
    dest = ROOT / case
    if dest.exists():
        out = frozen(case)
        eq(h.e.a.digest(h.load(out / "donors.npz")), h.e.a.digest(a))
        return
    out = ROOT / (case + "_" + str(time.time_ns()))
    out.mkdir()
    start = time.monotonic()
    f = field(a, i)
    m, diag = geometry(a)
    np.savez_compressed(out / "donors.npz", **a)
    diag.to_csv(
        out / "faces.csv.gz",
        index=False,
        compression={"method": "gzip", "compresslevel": 1, "mtime": 0},
    )
    seal(
        out / "model",
        dict(
            digest=e.a.digest(m),
            solver="tight" if tight else "loose",
            protocol=lock(),
        ),
    )
    pieces = []
    events = []
    sw = []
    for k in ks:
        l, r = [0, z.end(k)] if reg is None else REG[reg][2:]
        if reg is not None and not tight:
            l, r = l - 0.25, r + 0.25
        x = partition(f, m, k, l, r)
        pieces.append(x.assign(k=k))
        roots = poly_events(m, x, k) + fallback(f, x, k)
        for row in roots:
            row.update(k=k)
        events.extend(roots)
        for ir, name in enumerate(h.ARMS, 1):
            sw.extend(h.boundaries(a, m, x, k, ir, dict(k=k)))
    table(out / "pieces.csv", pd.concat(pieces))
    table(
        out / "events.csv",
        (
            events
            if events
            else pd.DataFrame(
                columns=(
                    "k method radius order face isolated generic status seam"
                    " left right".split()
                )
            )
        ),
    )
    table(
        out / "switches.csv",
        (
            sw
            if sw
            else pd.DataFrame(
                columns="k method radius kind left right jump slope".split()
            )
        ),
    )
    seal(out / "seal", h.digest(out))
    out.rename(dest)
    print(
        case,
        len(events),
        len(sw),
        time.monotonic() - start,
        z.v._peak_memory(),
        flush=True,
    )


def schedules(group, only=None):
    if group == "A":
        for i, (orders, _) in enumerate(
            json.loads((ROOT / "plan").read_text())["orders"]
        ):
            for pol, sites in orders.items():
                for n in [0, 32, 64, 128, 256]:
                    if n == 0 and pol != "U":
                        continue
                    yield f"A{i}{pol}_{n}", i, None, pol, n, range(8)
    else:
        for reg, (i, k, l, r) in enumerate(REG):
            if only is not None and reg != only:
                continue
            levels = (
                checkpoints(reg)
                if group == "B"
                else [json.loads((ROOT / f"C{reg}").read_text())["n"]]
            )
            for pol in "GD":
                for n in levels:
                    if not n and (pol == "D" or group == "C"):
                        continue
                    yield f"{group}{reg}{pol}_{n}", i, reg, pol, n, [k]


def freeze(group, regfilter=None):
    cache = Cache(False, True)
    A(cache)
    if group != "A":
        restore(
            cache,
            regfilter + 1 if group == "B" and regfilter is not None else 4,
        )
    if group == "C":
        C(cache, 4 if regfilter is None else regfilter + 1)
    for case, i, reg, pol, n, ks in schedules(group, regfilter):
        if regfilter is not None and reg != regfilter:
            continue
        if group == "A":
            keys = json.loads((ROOT / "plan").read_text())["orders"][i][0][pol][
                :n
            ]
            a = extend(base(i), cache, i, keys, [1] * n)
        else:
            a = arm(cache, reg, pol, n)
            if group == "C":
                a = tighten(a, cache, reg)
        store_case(case, a, i, ks, reg, group == "C")


def feed(case, i):
    path = frozen(case)
    a = h.load(path / "donors.npz")
    m, diag = geometry(a)
    eq(e.a.digest(m), json.loads((path / "model").read_text())["digest"])
    return a, m, field(a, i)


def screen(case, a, m, f):
    off, weights = z.c.grid(16, 32, 0)
    totals = []
    for start in range(0, 12288, 256):
        ids = np.arange(start, start + 256)
        xy = (b.h.positions(ids)[:, None] + off).reshape(-1, 2)
        face = f.m.find(xy)
        # Native faces have all three trusted sky vertices.
        ok = (face >= 0) & m["ok"][face]
        mixed = (face >= 0) & f.m.mixed[face]
        valid = (face >= 0) & f.m.valid[face]
        sky = f.m.classify(xy, np.ones(len(face), int), face)[0]
        ext = face < 0
        sky[ext] = f.lab[f.trees[0][1].query(xy[ext])[1]]
        sums = [
            val.reshape(len(ids), -1) @ weights
            for val in [ok, mixed, sky == 1, ~valid & ~ext, ext]
        ]
        totals.append(
            pd.DataFrame(
                dict(
                    case=case,
                    parent=ids,
                    mask=f.index.mask_code[ids],
                    native=sums[0],
                    mixed=sums[1],
                    sky=sums[2],
                    invalid=sums[3],
                    hull=sums[4],
                )
            )
        )
    return pd.concat(totals)


def surface(out):
    rows = []
    orders = []
    cache = Cache(False, True)
    A(cache)
    for case, i, reg, pol, n, ks in schedules("A"):
        a, m, f = feed(case, i)
        t = screen(case, a, m, f)
        rows.append(t)
        df = h.csv(ROOT / f"orders{i}.csv")
        sel = df[df["rank" + pol] <= n]
        candidates = sel[["x", "y"]].values
        fresh = np.isin(a["gen"], [1])
        eq(fresh.sum(), n)
        touch = fresh[a["tri"]].any(1)
        regions = candidates // (16 * S)
        panels = np.unique(regions, axis=0, return_counts=True)[1]
        orders.append(
            dict(
                case=case,
                i=i,
                policy=pol,
                n=n,
                escaped=np.sum(fresh & (a["label"] == 1)),
                usable=np.sum(fresh & a["usable"]),
                invalid=np.sum(fresh & (a["label"] < 0)),
                newNative=(touch & m["ok"]).sum(),
                nativeFaces=m["ok"].sum(),
                panels=len(panels),
                maxPanel=panels.max(initial=0),
                overlapU=(sel.rankU <= n).sum(),
                overlapA=(sel.rankA <= n).sum(),
                overlapAR=(sel.rankAR <= n).sum(),
                length=sel.length.mean(),
                missingExtent=sel.extent.isna().sum(),
                missingResidual=sel.residual.isna().sum(),
                support=t.native.mean(),
                eligible=t[t["mask"] == 0].native.mean(),
                masked=t[t["mask"] != 0].native.mean(),
            )
        )
        print(case, orders[-1]["support"], flush=True)
    table(out / "frame.csv", orders)
    table(out / "parents.csv", pd.concat(rows))


def sideload(out):
    cache = Cache(False, True)
    A(cache)
    restore(cache)
    C(cache)
    ledger = []
    logical = []
    for path in sorted(BANK.glob("*.json")):
        m = json.loads(path.read_text())
        name = path.stem
        n = len(m["missing"])
        rec = b.read(path.with_suffix(".receipt")) if n else dict(seconds=0)
        ledger.append(
            dict(
                stage=name[0],
                batch=name,
                spin=m["spin"],
                requests=len(m["requests"]),
                attempts=n,
                seconds=rec["seconds"],
                sha=b.sha(path),
            )
        )
    table(out / "ledger.csv", ledger)
    rates = {
        r["batch"]: r["seconds"] / r["attempts"]
        for r in ledger
        if r["attempts"]
    }
    eq(
        cache.existing,
        {r["batch"]: r["attempts"] for r in ledger if r["attempts"]},
    )
    for stage, count in cache.charged.items():
        assert count <= CAP[stage]
    for group in "ABC":
        for case, i, reg, pol, n, ks in schedules(group):
            a = h.load(frozen(case) / "donors.npz")
            if group == "C":
                keys = sorted(needed(arm(cache, reg, pol, n), reg))
            else:
                keys = a["key"][a["gen"] > 0]
            units = defaultdict(int)
            for key in keys:
                units[cache.seen[(i, group == "C"), tuple(key)][0]] += 1
            logical.append(
                dict(
                    case=case,
                    group=group,
                    pol=pol,
                    K=n,
                    logical=len(keys),
                    seconds=sum(
                        rates[cache.names[j]] * v for j, v in units.items()
                    ),
                )
            )
    table(out / "logical.csv", logical)


def cross_info(a, m, f, pieces, cut, k):
    q = cut[cut.resolved].sort_values("radius").copy()
    q["spacing"] = z.separation(q).values
    xy = z.radial(k, q.radius)
    idx = f.m.find(xy)
    q["face"] = idx
    q["reason"] = m["why"][idx]
    q["point"] = m["ok"][idx]
    q["visible"] = evaluate(f, xy).visible.values
    x = m["x"][idx]
    lam, grad = h.basis(x, xy)
    q["clearance"] = (lam / norm(grad, axis=2)).min(1)
    q["edge"] = q.clearance <= q.uncertainty + 1e-8
    q["native"] = q.point & ~q.edge
    q["width"] = np.ptp(x @ z.axis(k), axis=1)
    q["thickness"] = np.ptp(x @ z.axis((k + 2) % 8), axis=1)
    q["nearest"] = f.trees[1][1].query(xy)[0]
    q["condition"] = np.linalg.cond(x[:, 1:] - x[:, :1])
    lengths = np.stack([norm(x[:, i] - x[:, j], axis=1) for i, j in h.edges], 1)
    q["longest"] = lengths.max(1)
    q["shortest"] = lengths.min(1)
    q["generation"] = a["gen"][a["tri"][idx]].max(1)
    direction = np.einsum("nij,j->ni", grad, z.axis(k))
    with np.errstate(divide="ignore", invalid="ignore"):
        q["chord"] = np.min(
            np.where(direction < -1e-10, -lam / direction, np.inf), 1
        ) - np.max(np.where(direction > 1e-10, -lam / direction, -np.inf), 1)
    # All triangles touching the envelope, including the other side of ties.
    allok = []
    for row in q.itertuples():
        start, end = z.radial(
            k, [row.radius - row.uncertainty, row.radius + row.uncertainty]
        )
        hit = (
            (m["x"].max(1) >= np.minimum(start, end) - 1e-10)
            & (m["x"].min(1) <= np.maximum(start, end) + 1e-10)
        ).all(1)
        vertices = m["x"][hit]
        for i, j in h.edges:
            normal = (vertices[:, j] - vertices[:, i])[:, ::-1] * [1, -1]
            good = np.minimum(
                h.dot(start - vertices[:, i], normal),
                h.dot(end - vertices[:, i], normal),
            ) <= 1e-12 * norm(normal, axis=1)
            hit[np.flatnonzero(hit)[~good]] = False
            vertices = vertices[good]
        allok.append(bool(hit.any() and m["ok"][hit].all()))
    q["allNative"] = allok
    for key in (
        "width",
        "thickness",
        "nearest",
        "longest",
        "shortest",
        "chord",
    ):
        q[key + "Ratio"] = q[key] / q.spacing
    return q


def score_case(case, i, reg, pol, n, ks):
    a, m, f = feed(case, i)
    root = ROOT / case
    rows = defaultdict(list)
    pieces = h.csv(root / "pieces.csv")
    zero = ROOT / "hzero" / case
    rings = pd.concat(
        [h.csv(p / "events.csv") for p in (root, zero)], ignore_index=True
    )
    switches = pd.concat(
        [h.csv(p / "switches.csv") for p in (root, zero)], ignore_index=True
    )
    grid = z.read_grid(i)
    for k in ks:
        meta = dict(
            case=case, i=i, reg=-1 if reg is None else reg, pol=pol, K=n, k=k
        )
        l, r = (0, z.end(k)) if reg is None else REG[reg][2:]
        pad = 0 if case[0] == "C" else 0.25
        br = z.geometry(z.SPINS[i]).iloc[k]
        cut = z.table(f"reference{i}").query("k==@k")
        p = pieces[pieces.k == k]
        q = cross_info(a, m, f, p, cut, k)
        q["core"] = q.radius.between(l, r)
        uncertain = cut[~cut.resolved]
        edge = max(
            [br.radius + 1e-4]
            + (uncertain.radius + uncertain.uncertainty).tolist()
        )
        g = grid[(grid.k == k) & grid.radius.between(l - pad, r + pad)]
        xy = z.coords(g)
        pred = evaluate(f, xy)
        eq(pred.face.values, f.m.find(xy))
        active = (
            (pred.face.values >= 0)
            & m["ok"][pred.face]
            & (pred.visible.values == 1)
        )
        for ir, method in enumerate(["H0", "L", "Q", "H"]):
            nvec = pred[["x", "y", "z"]].values.copy()
            det = pred.det.to_numpy(copy=True)
            if ir and active.any():
                nvec[active], _, det[active] = h.evaluate(
                    m, ir, pred.face.values[active], xy[active]
                )
            angle = e.angle(nvec, g[["x", "y", "z"]].values)
            valid = pred.ok.values & (g.visibility.values == 1)
            rows["samples"].append(
                pd.DataFrame(
                    dict(
                        **meta,
                        method=method,
                        radius=g.radius.values,
                        uniform=np.isin(g.radius.values, z.uniform(k, 8)),
                        core=g.radius.between(l, r).values,
                        sky=pred.visible.values,
                        native=active,
                        err=np.where(valid, angle, np.nan),
                        D=det,
                    )
                )
            )
            pool = (
                rings[
                    (rings.k == k)
                    & rings.method.isin(
                        [method, "fallback"] if ir else [method]
                    )
                ]
                .copy()
                .sort_values("radius")
            )
            for key in ["generic", "isolated", "seam"]:
                pool[key] = pool[key].astype(bool)
            for key in ["radius", "left", "right"]:
                pool[key] = pool[key].astype(float)
            pool["type"] = pool.method
            match, other = z.matching(q, pool)
            smooth = pool[
                (pool.method == method)
                & pool.generic
                & pool.isolated
                & ~pool.seam
            ]
            strict, strictpool = z.matching(q, smooth)
            match["strict"] = strict.match
            match["delta"] = strict.match - match.radius
            match["normalized"] = match.delta / match.spacing
            match["limited"] = match.strict.notna() & ~match.native
            match["near"] = [
                min(
                    abs(smooth.radius[smooth.left == row.sign] - row.radius),
                    default=np.nan,
                )
                for row in match.itertuples()
            ]
            match["capMiss"] = (
                match.strict.isna()
                & (match.near <= 0.1)
                & (match.tolerance == 0.05)
            )
            rows["roots"].append(match.assign(**meta, method=method))
            other["classification"] = np.select(
                [
                    other.match.notna(),
                    other.radius < br.lo,
                    (other.radius <= edge)
                    | other.seam
                    | ~other.isolated
                    | (other.left * other.right >= 0),
                ],
                ["matched", "falseSky", "ambiguous"],
                default="extra",
            )
            other["core"] = other.radius.between(l, r)
            other["smooth"] = other.index.isin(smooth.index)
            audit_roots(match, other)
            rows["events"].append(other.assign(**meta, method=method))
            sel = match[match.core]
            ev = other[other.core]
            sw = switches[
                (switches.k == k)
                & (switches.method == method)
                & switches.radius.between(l, r)
            ]
            jumps = sw[sw.kind == "jump"]
            signs = lambda col: "".join("+" if x > 0 else "-" for x in col)
            counts = dict(
                **meta,
                method=method,
                total=len(sel),
                sky=(sel.visible == 1).sum(),
                mixed=(sel.reason == "mixed").sum(),
                invalid=sel.reason.isin(["invalid", "conflict"]).sum(),
                chart=(sel.reason == "chart").sum(),
                control=(sel.reason == "control").sum(),
                capture=(sel.reason == "capture").sum(),
                point=sel.point.sum(),
                edgeExcluded=(sel.point & sel.edge).sum(),
                native=sel.native.sum(),
                allNative=sel.allNative.sum(),
                geometric=sel.match.count(),
                strict=sel.strict.count(),
                miss=sel.strict.isna().sum(),
                limited=sel.limited.sum(),
                inherited=(
                    other.type.isin(["fallback", "H0"])
                    & other.match.between(l, r)
                ).sum(),
                extra=(ev.classification == "extra").sum(),
                smoothExtra=((ev.classification == "extra") & ev.smooth).sum(),
                ambiguous=(ev.classification == "ambiguous").sum(),
                falseSky=(ev.classification == "falseSky").sum(),
                rings=ev.type.isin(["fallback", "H0"]).sum(),
                nearMiss=sel.capMiss.sum(),
                jumps=len(jumps),
                peakJump=jumps.jump.max(),
                creases=(sw.kind == "crease").sum(),
                flip=(sw.left * sw.right < 0).sum(),
                boundary=str(p.lo[p.visible.diff().abs() == 1].tolist()),
                reference=signs(sel.sign),
                predicted=signs(ev.left),
                smoothSigns=signs(ev[ev.smooth].left),
            )
            rows["cuts"].append(pd.DataFrame([counts]))
    return {
        key: pd.concat(vals, ignore_index=True) for key, vals in rows.items()
    }


def photometry(out):
    tag = "60_16"
    bank = e.ROOT / "bank"
    g = e.a.load_geometry(tag)
    design = e.a.Design(g, b.read(b.ROOT / "sample.json"))
    truth = h.load(bank / f"{tag}.npz")
    ref = truth["ref"]
    data0 = h.load(bank / f"{tag}_E66.npz")
    area = data0["area"][:, None, None, None]
    target = e.light(ref == 1, truth["sky"]).mean(2) * area
    pos = (b.h.positions(g["ids"])[:, None, None, :] + g["xy"]).reshape(-1, 2)
    gains = []
    parents = []
    losses = {}
    for case in ["A0U_0", "A0U_256", "A0A_256", "A0AR_256"]:
        a, m, f = feed(case, 0)
        pred = pd.concat(
            [evaluate(f, pos[j : j + 32768]) for j in range(0, len(pos), 32768)]
        )
        assert np.isin(pred.visible, [0, 1]).all()
        sky = pred.visible.values.reshape(ref.shape) == 1
        assert pred.ok.values[sky.ravel()].all()
        face = pred.face.values
        good = (face >= 0) & m["ok"][face] & sky.ravel()
        if case == "A0U_0":
            eq(sky, data0["lab"][..., 1] == 1)
            eq(face, data0["face"].ravel())
        masks = dict(
            falseSky=sky & (ref == 0),
            falseCapture=~sky & (ref == 1),
            native=good.reshape(ref.shape),
            visible=sky,
        )
        stats = {
            k: design.measure(val.mean(2), design.n).value
            for k, val in masks.items()
        }
        for ir, name in enumerate(["H0", "L", "Q", "H"]):
            direction = pred[["x", "y", "z"]].values.copy()
            if ir:
                idx = np.flatnonzero(good)
                for j in range(0, len(idx), 32768):
                    ix = idx[j : j + 32768]
                    direction[ix] = h.evaluate(m, ir, face[ix], pos[ix])[0]
            flux = e.light(sky, direction.reshape(*sky.shape, 3)).mean(2) * area
            if not ir:
                white = flux[:, :, 0]
                if case == "A0U_0":
                    close(
                        flux,
                        h.load(e.ROOT / "results/60_16_E66.npz")["flux"][
                            :, :, 3
                        ],
                        atol=1e-19,
                        rtol=1e-10,
                    )
            eq(white, flux[:, :, 0])
            loss = e.pseudo(flux - target, flux - target)
            losses[case, name] = loss
            for j, source in enumerate(e.c.SKIES):
                for origin in dict.fromkeys(["A0U_0", "A0U_256", case]):
                    if (origin, name) in losses:
                        delta = losses[origin, name][..., j] - loss[..., j]
                        gains.append(
                            dict(
                                case=case,
                                origin=origin,
                                method=name,
                                sky=source,
                                **stats,
                                **e.statistics(design, delta),
                            )
                        )
                for l, parent in enumerate(g["ids"]):
                    parents.append(
                        dict(
                            case=case,
                            parent=parent,
                            weight=design.w[l, 0] / design.n,
                            method=name,
                            sky=source,
                            loss=loss[l, :, j].mean(),
                            **{k: v[l].mean() for k, v in masks.items()},
                        )
                    )
        print(case, stats, z.v._peak_memory(), flush=True)
    table(out / "gains.csv", gains)
    table(out / "parents.csv", parents)
    replay = out / "archive"
    replay.mkdir(exist_ok=True)
    h.photo(replay)
    for p in replay.iterdir():
        eq(b.sha(p), b.sha(h.ROOT / "photo" / p.name))


def verify_lock():
    locks = {}
    for group in "ABC":
        for case, *_ in schedules(group):
            locks[case] = [
                b.sha(frozen(p) / "seal") for p in (case, "hzero/" + case)
            ]
    seal(ROOT / "predictions", locks)


def audit_roots(q, p):
    for mode in ["match", "strict"]:
        cand = p[p.isolated & ~p.seam]
        if mode == "strict":
            cand = cand[cand.smooth]
        dist = abs(cand.radius.to_numpy(float)[:, None] - q.radius.values)
        ok = (
            (
                dist + q.uncertainty.values + 1e-10
                <= np.minimum(0.05, q.spacing.values / 4)
            )
            & (cand.left.values[:, None] == q.sign.values)
            & (cand.right.values[:, None] == -q.sign.values)
        )
        assert (ok.sum(1) <= 1).all()
        eq(ok.any(0), q[mode].notna().values)
        if len(cand):
            best = np.where(ok, dist, np.inf).argmin(0)
            eq(
                np.where(ok.any(0), cand.radius.to_numpy(float)[best], np.nan),
                q[mode].values,
            )


def score(out):
    part = os.environ.get("DEPTH_PART", "ABC")
    verify_lock()
    for group in part:
        for args in schedules(group):
            if group == "A" and os.environ.get(
                "DEPTH_SPIN", str(args[1])
            ) != str(args[1]):
                continue
            case = args[0]
            dest = out / case
            if dest.exists():
                frozen(dest.resolve())
                continue
            rows = score_case(*args)
            tmp = out / (case + str(time.time_ns()))
            tmp.mkdir()
            for name, df in rows.items():
                table(tmp / (name + ".csv"), df)
            seal(tmp / "seal", h.digest(tmp))
            tmp.rename(dest)
            print(case, z.v._peak_memory(), flush=True)


def sensitivity(out):
    sideload(out)
    cache = Cache(False, True)
    A(cache)
    restore(cache)
    C(cache)
    assert not cache.calls
    print(cache.charged, z.v._peak_memory())
    rows = []
    for reg, (i, k, l, r) in enumerate(REG):
        rec = json.loads((ROOT / f"C{reg}").read_text())
        eq(
            z.r._jsonable(compact(cache, reg)),
            {k: v for k, v in rec.items() if k != "inputs"},
        )
        keys = rec["keys"]
        a = base(i)
        orig = {tuple(key): j for j, key in enumerate(a["key"])}
        meta = h.load(ROOT / f"meta{i}.npz")
        a.update(time=meta["Time"], status=meta["RayStatus"])
        for key in keys:
            tight = cache.get(i, [key], True)
            if tuple(key) in orig:
                loose, j = a, orig[tuple(key)]
            else:
                loose, j = cache.get(i, [key]), 0

            def values(src, j):
                n, t = src["n"][j], src["t"][j]
                det = (
                    n @ np.cross(t[:, 0], t[:, 1])
                    if src["usable"][j]
                    else np.nan
                )
                return dict(
                    label=src["label"][j],
                    usable=src["usable"][j],
                    status=src["status"][j],
                    time=src["time"][j],
                    det=det,
                )

            x = values(loose, j)
            y = values(tight, 0)
            both = x["usable"] and y["usable"]
            rows.append(
                dict(
                    reg=reg,
                    K=rec["n"],
                    x=key[0],
                    y=key[1],
                    original=tuple(key) in orig,
                    **x,
                    **{"tight_" + name: v for name, v in y.items()},
                    dt=y["time"] - x["time"],
                    flip=x["det"] * y["det"] < 0,
                    angle=(
                        e.angle(loose["n"][[j]], tight["n"])[0]
                        if both
                        else np.nan
                    ),
                    dT=norm(loose["t"][j] - tight["t"][0]) if both else np.nan,
                )
            )
    table(out / "solver.csv", rows)
    hits = []
    for i in range(3):
        coords = {}
        for path in sorted(z.BC.glob(f"[RT]{i}_*.npz")):
            with np.load(path) as f:
                ids = f["identity"]
            for j, xy in enumerate(
                b.h.positions(ids[:, 0].astype(int)) + ids[:, 2:]
            ):
                coords[tuple(xy)] = (path.name, j)
        assert coords
        count = 0
        for ((spin, tight), key), (index, j) in cache.seen.items():
            if spin != i:
                continue
            count += 1
            xy = tuple(np.array(key) / S)
            if xy in coords:
                hits.append(
                    [spin, tight, *xy, *coords[xy], cache.names[index], j]
                )
        print("coincidence check", i, count, len(coords), len(hits))
    table(
        out / "hits.csv",
        pd.DataFrame(
            hits, columns="spin tight x y reference row batch index".split()
        ),
    )


def precision(out, groups="ABC"):
    result = []
    for group in groups:
        for case, i, *_ in schedules(group):
            a, m, f = feed(case, i)
            events = h.csv(ROOT / case / "events.csv")
            for row in events[events.method.isin(list(h.ARMS))].itertuples():
                p = z.radial(row.k, [row.radius])[0]
                ir = h.ARMS.index(row.method) + 1
                scale = min(
                    row.step / 4, np.ptp(m["x"][row.face], axis=0).min() * 1e-4
                )
                dirs = np.stack([z.axis(row.k), z.axis((row.k + 2) % 8)])
                probes = p + scale * np.vstack([-dirs, dirs])
                ids = f.m.find(probes)
                vals = h.evaluate(m, ir, ids, probes)[2]
                check = h.fold(m, ir, row.face, p, scale)
                result.append(
                    dict(
                        case=case,
                        k=row.k,
                        radius=row.radius,
                        method=row.method,
                        residual48=h.independent(m, ir, row.face, p),
                        step=scale,
                        interior=(ids == row.face).all(),
                        flanks=vals[0] * vals[2] < 0,
                        transverse=vals[1] * vals[3] < 0,
                        seam=row.seam,
                        generic=row.generic,
                        isolated=row.isolated,
                        scaled=check["generic"],
                        nullDerivative=check["nullDerivative"],
                        nullError=check["nullError"],
                    )
                )
        print(group, len(result), z.v._peak_memory(), flush=True)
    table(out / "limits.csv", result)


def synthetic(out):
    rows = []
    for name in ("fold", "double", "flat"):
        for level in range(7):
            # Translate each grid slightly so no critical point is a vertex.
            step = 0.5 / 2**level
            for j in range(-(2**level), 2**level):
                # Use the canonical diagonal of each square.
                x = step * (
                    np.array([[j, 0], [j + 1, 0], [j + 1, 1], [j, 1]])
                    + [0.19, -0.37]
                )
                if name == "fold":
                    x = x[:, ::-1]
                n, t = h.analytic(name, x)
                for ir in [2, 3]:
                    roots = []
                    for idx in ([0, 1, 2], [0, 2, 3]):
                        mesh = h.single(x[idx], n[idx], t[idx])
                        ends = np.array([j + 0.19, j + 0.56, j + 1.19]) * step
                        ends = ends[1:] if idx[1] == 1 else ends[:2]
                        points = np.outer(
                            ends, [0, 1] if name == "fold" else [1, 0]
                        )
                        aa, bb, s = h.coefficients(
                            mesh, ir, np.array([0]), points[:1], points[1:]
                        )
                        roots.extend(
                            ends[0] + (v + u) / 2 * np.diff(ends)[0]
                            for u, v, *_ in h.isolate(aa[0], bb[0], s[0])
                        )
                    rows.append(
                        dict(
                            name=name,
                            level=level,
                            cell=j,
                            method=h.ARMS[ir - 1],
                            count=len(roots),
                            locations=str(list(map(float, roots))),
                            error=max(
                                (
                                    abs(
                                        abs(r)
                                        - (
                                            0.08 / np.sqrt(3)
                                            if name == "double"
                                            else 0
                                        )
                                    )
                                    for r in roots
                                ),
                                default=np.nan,
                            ),
                        )
                    )
    table(out / "cells.csv", rows)
    h.synthetic(out)


def read_scores(group, name):
    return pd.concat(
        [
            h.csv(frozen((ROOT / "score" / case).resolve()) / (name + ".csv"))
            for case, *_ in schedules(group)
        ],
        ignore_index=True,
    )


def trajectories(old, ev):
    # Match in radial order, retiring passed events, for each parity.
    mapping = {}
    if old is not None:
        for sign in [-1, 1]:
            pool = old[old.left == sign]
            for index, row in ev[ev.left == sign].iterrows():
                distance = abs(pool.radius - row.radius)
                if len(pool) and distance.min() <= 0.05:
                    j = distance.idxmin()
                    mapping[index] = j
                    pool = pool[pool.radius > pool.radius[j]]
    return mapping


def summarize(out):
    costs = h.csv(ROOT / "cost/logical.csv").set_index("case")
    old = h.csv(h.ROOT / "score/crossings.csv")
    old = old[old.arm == "E66"]
    counts = []
    tracks = []
    transitions = []
    pairs = []
    angular = []
    groups = []
    uid = 0
    for stage in "ABC":
        cuts, roots, events, samples = [
            read_scores(stage, name)
            for name in ("cuts", "roots", "events", "samples")
        ]
        if stage == "A":
            for col in ["strict", "match", "native"]:
                keys = ["i", "method", "k", "radius"]
                curr = (
                    roots[(roots.K == 0) & (roots.method != "H0")]
                    .set_index(keys)
                    .sort_index()
                )
                prev = old[old.method != "H0"].set_index(keys).sort_index()
                eq(curr.index.tolist(), prev.index.tolist())
                if col == "native":
                    eq(curr[col].values, prev[col].values)
                else:
                    close(
                        curr[col], prev[col], atol=1e-8, rtol=0, equal_nan=True
                    )
        table(out / f"{stage}cuts.csv", cuts)
        table(out / f"{stage}events.csv", events)
        for (i, reg, method), block in samples[samples.core].groupby(
            ["i", "reg", "method"]
        ):
            mat = block.pivot(
                index=["k", "radius", "uniform"], columns="case", values="err"
            )
            for uniform, sub in mat.groupby(level="uniform"):
                common = sub.dropna()
                for case in sub.columns:
                    v = common[case]
                    angular.append(
                        dict(
                            case=case,
                            method=method,
                            uniform=uniform,
                            total=len(sub),
                            available=sub[case].count(),
                            common=len(v),
                            rms=np.sqrt((v * v).mean()),
                            median=v.median(),
                            p95=v.quantile(0.95),
                            peak=v.max(),
                        )
                    )
        for (i, reg, method, k), block in cuts.groupby(
            ["i", "reg", "method", "k"]
        ):
            if method in ("L", "H0"):
                continue
            original = (
                old[(old.i == i) & (old.method == method) & (old.k == k)]
                .sort_values("radius")
                .set_index("radius")
            )
            for pol in block.pol.unique():
                path = block[(block.pol == pol) | (block.K == 0)].sort_values(
                    "K"
                )
                last = None
                prev = None
                for row in path.itertuples():
                    case = row.case
                    q = (
                        roots[
                            (roots.case == case)
                            & (roots.method == method)
                            & (roots.k == k)
                            & roots.core
                        ]
                        .copy()
                        .sort_values("radius")
                        .set_index("radius")
                    )
                    ref = original.loc[q.index]
                    filt = events[
                        (events.case == case)
                        & (events.method == method)
                        & (events.k == k)
                    ]
                    ev = (
                        filt[filt.core & filt.smooth]
                        .copy()
                        .sort_values("radius")
                    )
                    meta = dict(
                        case=case,
                        stage=stage,
                        i=i,
                        reg=reg,
                        method=method,
                        k=k,
                        pol=pol,
                        K=row.K,
                    )
                    if stage == "C":
                        loose = h.csv(
                            ROOT / "score" / ("B" + case[1:]) / "roots.csv"
                        )
                        prev = (
                            loose[(loose.method == method) & loose.core]
                            .sort_values("radius")
                            .set_index("radius")
                        )
                    if prev is None:
                        prev = q
                    q["halves"] = np.log2(ref.width / q.width)
                    q["initialFace"] = ref.face
                    q["change"] = q.strict - prev.strict
                    q["former"] = prev.reason
                    q["formerNative"] = prev.native
                    q["formerStrict"] = prev.strict
                    q["previousSky"] = prev.visible
                    q["pol"] = pol
                    transitions.append(q.reset_index())
                    gains = q.strict.notna()
                    links = trajectories(last, ev)
                    for j, v in ev.iterrows():
                        uid += 1
                        prior = links.get(j)
                        track = (
                            int(last.loc[prior, "track"])
                            if prior is not None
                            else uid
                        )
                        ev.loc[j, "track"] = track
                        tracks.append(
                            dict(
                                **meta,
                                track=track,
                                radius=v.radius,
                                left=v.left,
                                classification=v.classification,
                                movement=(
                                    v.radius - last.loc[prior, "radius"]
                                    if prior is not None
                                    else np.nan
                                ),
                            )
                        )
                    stat = dict(
                        **meta,
                        seconds=costs.seconds[case],
                        new=len(ev) - len(links),
                        kept=len(links),
                        gone=0 if last is None else len(last) - len(links),
                        gained=(gains & prev.strict.isna()).sum(),
                        lost=(~gains & prev.strict.notna()).sum(),
                        vs0gain=(gains & ref.strict.isna()).sum(),
                        vs0loss=(~gains & ref.strict.notna()).sum(),
                        supportGain=(q.native & ~prev.native).sum(),
                        supportLoss=(~q.native & prev.native).sum(),
                        onSupport=(gains & q.native).sum(),
                        width=q.width.median(),
                        halves=q.halves.median(),
                        peakHalves=q.halves.max(),
                        absMedian=q.delta.abs().median(),
                        absMax=q.delta.abs().max(),
                        **{
                            f"h{j}": (q.halves >= j - 1e-9).sum()
                            for j in [1, 2, 4, 8, 10, 12]
                        },
                    )
                    counts.append({**row._asdict(), **stat})
                    last = ev
                    prev = q
                    if len(q) < 2:
                        continue
                    sw = h.csv(ROOT / case / "switches.csv")
                    unresolved = sw[
                        (sw.k == k)
                        & (sw.method == method)
                        & (
                            (sw.kind == "jump")
                            | (sw.kind == "visibility")
                            | (sw.left * sw.right < 0)
                        )
                    ]

                    def assess(sub):
                        match = sub.strict
                        both = (
                            match.notna().all()
                            and match.is_monotonic_increasing
                        )
                        l, r = (
                            (match.iloc[0], match.iloc[-1])
                            if both
                            else (sub.index[0], sub.index[-1])
                        )
                        extra = (
                            (filt.smooth | filt.seam)
                            & filt.radius.between(l, r)
                            & ~filt.radius.isin(match)
                        ).sum()
                        seam = unresolved.radius.between(l, r).sum()
                        return dict(
                            **meta,
                            left=sub.index[0],
                            right=sub.index[-1],
                            members=len(sub),
                            matched=both,
                            clean=both and not (extra or seam),
                            extras=extra,
                            seams=seam,
                            spacing=np.ptp(sub.index.values),
                            recovered=r - l if both else np.nan,
                            move=sub.change.abs().max(),
                            bounded=bool(
                                (
                                    sub.change.abs()
                                    <= np.maximum(
                                        sub.uncertainty, 0.1 * sub.spacing
                                    )
                                ).all()
                            ),
                        )

                    pairs.extend(
                        assess(q.iloc[j : j + 2]) for j in range(len(q) - 1)
                    )
                    for face, sub in q.groupby("initialFace"):
                        if len(sub) > 1:
                            groups.append(assess(sub))
                    if reg >= 0:
                        groups.append(dict(**assess(q), window=True))
    for key, rows in [
        ("tracks", tracks),
        ("levels", counts),
        ("angular", angular),
    ]:
        table(out / (key + ".csv"), rows)
    table(out / "transitions.csv", pd.concat(transitions))
    for name, rows in [("pairs", pairs), ("groups", groups)]:
        df = pd.DataFrame(rows)
        df["stable"] = False
        if "window" not in df:
            df["window"] = False
        for _, sub in df[df.stage == "B"].groupby(
            ["reg", "method", "pol", "left", "right", "window"], dropna=False
        ):
            ix = sub.sort_values("K").tail(3)
            df.loc[ix.index[-1], "stable"] = (
                len(ix) == 3 and ix.clean.all() and ix.bounded.iloc[1:].all()
            )
        table(out / (name + ".csv"), df)
    df = pd.DataFrame(counts)
    cols = (
        "total sky mixed invalid chart control capture point edgeExcluded"
        " native allNative geometric strict miss limited inherited extra"
        " smoothExtra ambiguous falseSky rings nearMiss jumps creases flip"
        " gained lost vs0gain vs0loss supportGain supportLoss onSupport".split()
    )
    table(
        out / "totals.csv",
        df.groupby(["case", "pol", "method", "seconds"], as_index=False)[
            cols
        ].sum(),
    )


def normalize(f, j):
    # Same operations and signed area as BeamHermite. Include the
    # roundoff scale of the unprojected products in the audit.
    a = norm(f, axis=-1)
    n = f / a[..., None]
    J = (j - n[..., None] * (n[..., None, :] @ j)) / a[..., None, None]
    d = h.dot(f, np.cross(j[..., 0], j[..., 1])) / a**3
    scale = norm(j, axis=(-2, -1)) ** 2 / a**2
    err = abs(d - h.dot(n, np.cross(J[..., 0], J[..., 1])))
    assert np.all(
        err <= 1e-10 + 2e-9 * abs(d) + 128 * np.finfo(float).eps * scale
    )
    return n, J, d


def offline(task):
    with z.c.d.offline(), patch.object(h, "normalize", normalize):
        if task in ("photo", "summary", "plots", "audit", "cost"):
            verify_lock()
        out = ROOT / ("figures" if task == "plots" else task)
        out.mkdir(exist_ok=True)
        dict(
            audit=audit,
            plots=plots,
            screen=surface,
            score=score,
            photo=photometry,
            cost=sensitivity,
            limits=precision,
            summary=summarize,
            synthetic=synthetic,
        )[task](out)
        print(z.v._peak_memory())


def hzero(group):
    out = ROOT / "hzero"
    out.mkdir(exist_ok=True)
    for case, i, reg, pol, n, ks in schedules(group):
        path = out / case
        if path.exists():
            frozen(path.resolve())
            continue
        tmp = out / (case + str(time.time_ns()))
        tmp.mkdir()
        a, m, f = feed(case, i)
        pieces = []
        events = []
        sw = []
        for k in ks:
            l, r = (0, z.end(k)) if reg is None else REG[reg][2:]
            if group == "B":
                l, r = l - 0.25, r + 0.25
            t = cuts(f, k, l, r)
            x = evaluate(f, z.radial(k, (t[:-1] + t[1:]) / 2))
            code = x[["owner", "visible", "base", "ok"]].values.astype(int)
            j = np.r_[
                0, 1 + np.flatnonzero(np.diff(code, axis=0).any(1)), len(x)
            ]
            x = x.iloc[j[:-1]].reset_index(drop=True)
            x["site"] = x.owner
            x["native"] = False
            x["lo"] = t[j[:-1]]
            x["hi"] = t[j[1:]]
            pieces.append(x.assign(k=k))
            events.extend(
                dict(row, k=k, method="H0") for row in fallback(f, x, k)
            )
            sw.extend(
                dict(row, method="H0")
                for row in h.boundaries(a, m, x, k, 1, dict(k=k))
            )
        table(tmp / "pieces.csv", pd.concat(pieces))
        table(
            tmp / "events.csv",
            (
                events
                if events
                else pd.DataFrame(
                    columns=(
                        "k method radius order face isolated generic status"
                        " seam left right".split()
                    )
                )
            ),
        )
        table(
            tmp / "switches.csv",
            (
                sw
                if sw
                else pd.DataFrame(
                    columns="k method radius kind left right jump slope".split()
                )
            ),
        )
        seal(tmp / "seal", h.digest(tmp))
        tmp.rename(path)
        print(case, len(events), z.v._peak_memory(), flush=True)


def plots(out):
    from matplotlib import pyplot as plt
    from matplotlib.collections import LineCollection

    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.formatter.useoffset": False,
        }
    )
    colors = dict(H="#bc4823", Q="#15548c")
    df = h.csv(ROOT / "summary/levels.csv")
    measured = h.csv(ROOT / "summary/transitions.csv")
    for j, title in enumerate(["I", "II", "III", "IV", "Shallow"]):
        sub = df[df.reg == (-1 if j == 4 else j)]
        fig, ax = plt.subplots(2, 3, figsize=(13, 6), layout="constrained")
        for (pol, method), s in sub.groupby(["pol", "method"]):
            levels = s.groupby("K").agg(
                dict(
                    seconds="sum",
                    width="median",
                    strict="sum",
                    smoothExtra="sum",
                    total="sum",
                )
            )
            if j == 4:
                # Eight cuts share the same physical batch in each scene.
                levels["seconds"] = (
                    s.drop_duplicates("case").groupby("K").seconds.sum()
                )
                arm = measured[
                    (measured.reg == -1)
                    & (measured.pol == pol)
                    & (measured.method == method)
                ]
                levels["width"] = arm.groupby("K").width.median()
            for col, (x, label) in enumerate(
                [
                    ("K", "Logical launches per scene"),
                    ("seconds", "Allocated batch seconds"),
                    ("width", "Median projected width (px)"),
                ]
            ):
                for r, y in enumerate(["strict", "smoothExtra"]):
                    a = ax[r, col]
                    a.plot(
                        levels.index if not col else levels[x],
                        levels[y],
                        color=colors[method],
                        ls=dict(G="--", D="-", A=":", AR="-", U="--")[pol],
                        marker=dict(G="o", D="x", A="+", AR="x", U="o")[pol],
                        mfc="none",
                        label=pol + " / " + method,
                        alpha=0.9,
                    )
                    a.grid(alpha=0.18)
                    a.set_xlabel(label)
                    if col == 0:
                        a.set_ylabel(
                            "Strict matches" if not r else "Unmatched smooth"
                        )
        for a in ax[:, 2]:
            a.invert_xaxis()
            if j < 4:
                a.set_xscale("log")
        fig.suptitle(
            f"{title}   /   {levels.total.iloc[0]} verified crossings",
            ha="center",
            weight="bold",
        )
        ax[0, 0].legend(ncol=2, fontsize=7)
        fig.savefig(out / f"cost{j}.png", dpi=160)
        plt.close(fig)
    for j, (i, k, l, r) in enumerate(REG):
        ref = z.table(f"reference{i}").query("k==@k")
        ref = ref[ref.radius.between(l, r)]
        for policy in "GD":
            tight = json.loads((ROOT / f"C{j}").read_text())["n"]
            cases = [
                f"B{j}G_0",
                f"B{j}{policy}_128",
                f"B{j}{policy}_1536",
                f"B{j}{policy}_{tight}",
                f"C{j}{policy}_{tight}",
            ]
            fig, axes = plt.subplots(
                4,
                len(cases),
                figsize=(19, 9),
                sharex=True,
                layout="constrained",
                gridspec_kw=dict(height_ratios=[2, 2, 2, 0.6]),
            )
            u = z.axis(k)
            trans = z.axis((k + 2) % 8)
            for col, case in enumerate(cases):
                a, m, f = feed(case, i)
                panels = axes[:, col]
                mesh = panels[0]
                X = (a["xy"] - z.CENTER) @ np.stack([u, trans], 1)
                tri = a["tri"][local(a, j)[0]]
                mesh.add_collection(
                    LineCollection(
                        X[tri[:, [0, 1, 2, 0]]],
                        colors="#8394a1",
                        linewidths=0.38,
                    )
                )
                labels = a["label"]
                edges = []
                for p, q in h.edges:
                    ij = tri[:, [p, q]]
                    edges.append(
                        np.where(
                            (np.ptp(labels[ij], axis=1) == 1)[:, None],
                            X[ij].mean(1),
                            np.nan,
                        )
                    )
                mixed = np.stack(edges, 1)[
                    (np.ptp(labels[tri], axis=1) == 1)
                    & (labels[tri] >= 0).all(1)
                ]
                mesh.add_collection(
                    LineCollection(
                        mixed[np.isfinite(mixed)].reshape(-1, 2, 2),
                        colors="#cf5b22",
                        linewidths=1.5,
                    )
                )
                for flag, color in [
                    (-1, "#b52767"),
                    (0, "#233658"),
                    (1, "#10856f"),
                ]:
                    mesh.scatter(
                        *X[labels == flag].T, s=5, color=color, zorder=3
                    )
                mesh.set_ylim(-0.02, 0.02)
                mesh.axhline(0, color="#191919", ls="--", lw=0.9)
                mesh.set_title(
                    ("Tight" if case.startswith("C") else "Loose")
                    + f"   K = {case.split('_')[1]}"
                )
                tv = np.linspace(l, r, 6001)
                xy = z.radial(k, tv)
                pred = evaluate(f, xy)
                ids = pred.face.values
                active = (ids >= 0) & m["ok"][ids]
                ev = h.csv(ROOT / "score" / case / "events.csv")
                sw = h.csv(ROOT / case / "switches.csv")
                for ir, method in [(2, "Q"), (3, "H")]:
                    panel = panels[ir - 1]
                    det = pred.det.values.copy()
                    if active.any():
                        det[active] = h.evaluate(
                            m, ir, ids[active], xy[active]
                        )[2]
                    sample = ev[(ev.method == method) & ev.core]
                    panel.axhline(0, color="0.55", lw=0.6)
                    panel.set_yscale("symlog", linthresh=0.01)
                    det[
                        np.r_[
                            False,
                            (np.diff(ids) != 0)
                            | ((np.diff(pred.owner) != 0) & ~active[1:]),
                        ]
                    ] = np.nan
                    panel.plot(tv, det, color=colors[method], lw=0.8)
                    for kind, marker, color in [
                        ("matched", "o", "#008564"),
                        ("extra", "x", "#cf3056"),
                        ("ambiguous", "|", "#825db8"),
                        ("falseSky", "|", "0.4"),
                    ]:
                        v = sample[sample.classification == kind]
                        panel.scatter(
                            v.radius,
                            np.zeros(len(v)),
                            s=19,
                            marker=marker,
                            color=color,
                            zorder=4,
                        )
                    jump = sw[(sw.method == method) & (sw.kind == "jump")]
                    panel.scatter(
                        jump.radius,
                        np.full(len(jump), 0.95),
                        transform=panel.get_xaxis_transform(),
                        marker="v",
                        s=9,
                        color="#c64d30",
                    )
                    panels[-1].scatter(
                        tv,
                        np.full_like(tv, ir),
                        c=np.select(
                            [det > 0, det < 0],
                            ["#15548c", "#d66528"],
                            default="#e5e7ec",
                        ),
                        s=4,
                        marker="s",
                    )
                for panel in panels:
                    for row in ref.itertuples():
                        color = "#148975" if row.resolved else "#777777"
                        panel.axvspan(
                            row.radius - row.uncertainty,
                            row.radius + row.uncertainty,
                            color=color,
                            alpha=0.13,
                        )
                        panel.axvline(
                            row.radius,
                            color=color,
                            lw=0.8,
                            ls="-" if row.resolved else ":",
                        )
                    panel.set_xlim(l, r)
                panels[-1].set_ylim(3.5, 1.5)
                panels[-1].set_yticks([2, 3], ["Q", "H"])
                panels[-1].set_xlabel("Cut radius (px)")
            for row, label in enumerate(
                ["Transverse (px)", "Q signed area", "H signed area", "Parity"]
            ):
                axes[row, 0].set_ylabel(label)
            fig.suptitle(
                f"Region {j+1}    /    {policy}    ·    green escape, navy"
                " capture, orange boundary    ·    teal verified, dotted"
                " uncertain    ·    ○ match, × extra, ▼ jump    · "
                "   blue +, orange −",
                ha="center",
                weight="bold",
            )
            fig.savefig(out / f"region{j}{policy}.png", dpi=160)
            plt.close(fig)
            print(j, policy, z.v._peak_memory(), flush=True)


def audit(out):
    # Recount directly from the frozen event and reference ledgers.
    old = h.csv(h.ROOT / "score/cuts.csv")
    comparison = []
    shifts = []
    joins = []
    boundary = []
    for group in "ABC":
        c = read_scores(group, "cuts")
        t = read_scores(group, "roots")
        ev = read_scores(group, "events")
        for row in c.itertuples():

            def subset(x):
                return x[
                    (x.case == row.case)
                    & (x.k == row.k)
                    & (x.method == row.method)
                    & x.core
                ]

            a = subset(t)
            y = subset(ev)
            eq(len(a), row.total)
            eq(a.strict.count(), row.strict)
            eq(a.native.sum(), row.native)
            eq(
                (y.smooth & (y.classification == "extra")).sum(),
                row.smoothExtra,
            )
            if group == "A" and row.K == 0:
                o = old[
                    (old.arm == "E66")
                    & (old.k == row.k)
                    & (old.i == row.i)
                    & (old.method == row.method)
                ].iloc[0]
                for key in [
                    "strict",
                    "native",
                    "extra",
                    "smoothExtra",
                    "sky",
                    "ambiguous",
                    "falseSky",
                    "match",
                    "jumps",
                    "creases",
                ]:
                    observed = getattr(
                        row, "geometric" if key == "match" else key
                    )
                    if observed != o[key]:
                        comparison.append(
                            dict(
                                case=row.case,
                                k=row.k,
                                method=row.method,
                                key=key,
                                old=o[key],
                                current=observed,
                            )
                        )
        for case, i, reg, pol, n, ks in schedules(group):
            m = ROOT / case
            bits = h.csv(m / "pieces.csv")
            switches = h.csv(m / "switches.csv")
            for k in ks:
                p = bits[bits.k == k]
                l, r = (0, z.end(k)) if group == "A" else REG[reg][2:]
                sky = p[p.visible == 1]
                length = (
                    (np.minimum(sky.hi, r) - np.maximum(sky.lo, l))
                    .clip(lower=0)
                    .sum()
                )
                boundary.append(
                    dict(
                        case=case,
                        k=k,
                        skyLength=length,
                        unknown=(
                            (p.visible < 0) & (p.hi > l) & (p.lo < r)
                        ).sum(),
                        missing=(
                            (p.visible == 1) & ~p.ok & (p.hi > l) & (p.lo < r)
                        ).sum(),
                        changes=str(
                            p.lo[
                                (p.visible.diff().abs() == 1)
                                & p.lo.between(l, r)
                            ].tolist()
                        ),
                    )
                )
                for method in "QH":
                    sw = switches[
                        (switches.method == method)
                        & (switches.k == k)
                        & switches.radius.between(l, r)
                    ]
                    jumps = sw[sw.kind == "jump"]
                    creases = sw[sw.kind == "crease"]
                    joins.append(
                        dict(
                            case=case,
                            k=k,
                            method=method,
                            jumps=len(jumps),
                            p50=jumps.jump.median(),
                            p95=jumps.jump.quantile(0.95),
                            peak=jumps.jump.max(),
                            creases=len(creases),
                            p95Slope=creases.slope.quantile(0.95),
                            peakSlope=creases.slope.max(),
                            flip=(sw.left * sw.right < 0).sum(),
                        )
                    )
            if group == "C":
                loose = h.csv(ROOT / "score" / ("B" + case[1:]) / "samples.csv")
                tight = h.csv(ROOT / "score" / case / "samples.csv")
                for method in ["Q", "H", "H0", "L"]:
                    x = loose[(loose.method == method) & loose.core].set_index(
                        "radius"
                    )
                    y = tight[tight.method == method].set_index("radius")
                    eq(x.index.values, y.index.values)
                    for uniform in [True, False]:
                        a = x.uniform == uniform
                        ok = a & x.err.notna() & y.err.notna()
                        shifts.append(
                            dict(
                                case=case,
                                method=method,
                                uniform=uniform,
                                total=a.sum(),
                                loose=x.err[a].count(),
                                tight=y.err[a].count(),
                                common=ok.sum(),
                                rmsLoose=np.sqrt((x.err[ok] ** 2).mean()),
                                rmsTight=np.sqrt((y.err[ok] ** 2).mean()),
                                p95Loose=x.err[ok].quantile(0.95),
                                p95Tight=y.err[ok].quantile(0.95),
                            )
                        )
    table(out / "boundaries.csv", boundary)
    table(out / "joins.csv", joins)
    table(out / "paired.csv", shifts)
    table(
        out / "differences.csv",
        pd.DataFrame(
            comparison, columns="case k method key old current".split()
        ),
    )
    print("control differences", comparison[:10])
    df = h.csv(ROOT / "summary/levels.csv")
    a = df[df.stage == "A"]
    cols = "sky native strict smoothExtra limited gained lost onSupport".split()
    stat = a.groupby(["method", "pol", "K"])[cols].sum()
    print(stat)
    table(out / "shallow.csv", stat.reset_index())
    for i in range(3):
        cand = h.csv(ROOT / f"orders{i}.csv")
        table(
            out / f"distribution{i}.csv",
            cand[["extent", "residual", "length", "A", "AR"]]
            .describe(percentiles=[0.1, 0.5, 0.9, 0.99])
            .reset_index(),
        )


if __name__ == "__main__":
    run()
