# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Opt-in P7A.4c visibility-only boundary experiment."""

import itertools
import time
from pathlib import Path

import numba
import numpy as np
import pandas as pd
import scipy
from numba import njit
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq
from scipy.spatial import Delaunay, cKDTree
from scipy.stats import t

from spectre.Visualization import BeamCombined as x

a, b, c, v, l, r = x.a, x.b, x.c, x.v, x.l, x.r
sha = b.sha
ROOT = Path("out/boundary7a4c/run1")
FIX = ["B", "E66", "E33+C33", "E52", "E33"]
ORDERS = {
    "E52+V14": ("E52", 14),
    "E33+V33": ("E33", 33),
    "V66": ("B", 66),
    "E66+V14": ("E66", 14),
}
ARMS = FIX + list(ORDERS)
NAMES = [
    f"{arm}/R{k}"
    for arm in ARMS
    for k in range(3 if arm in ORDERS else 1 if arm in ("E52", "E33") else 2)
]
PRIMARY = [(2, 8), (2, 3), (2, 10)]
EPS = 1.0e-11


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def topology(points):
    """Exact local integer circle test. Flip disjoint violating edges."""
    if len(points) < 3 or not np.any(
        cross(points[1] - points[0], points - points[0])
    ):
        return np.empty((0, 3), int)
    tri = Delaunay(points).simplices.astype(int)
    for _ in range(100):
        xyz = points[tri]
        eq(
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
            (np.sign(test) == sign) | ((test == 0) & (np.minimum(s, z) < u))
        )
        if not len(bad):
            eq(np.unique(tri), np.arange(len(points)))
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


@njit
def locate(x, starts, faces, affine):
    out = np.full(len(x), -1, np.int32)
    for i in range(len(x)):
        u, v = x[i]
        col, row = int(np.floor(u)), int(np.floor(v))
        if col < -3 or col >= 131 or row < -3 or row >= 99:
            continue
        cell = (row + 3) * 134 + col + 3
        for j in range(starts[cell], starts[cell + 1]):
            f = faces[j]
            x0, y0, m, n, s, t = affine[f]
            dx, dy = u - x0, v - y0
            a, b = m * dx + n * dy, s * dx + t * dy
            if min(a, b, 1 - a - b) >= -EPS:
                out[i] = f
                break
    return out


def spatial(xyz):
    bins = [[] for _ in range(134 * 102)]
    low = np.floor(xyz.min(1) - 1e-12).astype(int)
    high = np.floor(xyz.max(1) + 1e-12).astype(int)
    for i, ((u, w), (p, q)) in enumerate(zip(low, high)):
        for yy in range(w, q + 1):
            for xx in range(u, p + 1):
                bins[(yy + 3) * 134 + xx + 3].append(i)
    start = np.cumsum([0] + list(map(len, bins)))
    return start, np.array(list(itertools.chain.from_iterable(bins)), np.int32)


class Mesh:
    def __init__(self, points, label, scale=6):
        key, index = np.unique(
            np.asarray(points, dtype=np.int64), axis=0, return_inverse=True
        )
        hi = np.full(len(key), -1)
        lo = np.ones(len(key), int)
        np.maximum.at(hi, index, label)
        np.minimum.at(lo, index, label)
        self.label = np.where(hi == lo, hi, -1)
        self.xy = key / scale
        self.tri = topology(key)
        self.xyz = self.xy[self.tri]
        self.val = self.label[self.tri]
        self.valid = (self.val >= 0).all(1)
        self.mixed = self.valid & (np.ptp(self.val, axis=1) > 0)
        self.edges = {}
        self.sides = {}
        for i in np.flatnonzero(self.mixed):
            sides = []
            for j, k in itertools.combinations(self.tri[i], 2):
                if self.label[j] != self.label[k]:
                    pair = tuple(sorted((int(j), int(k))))
                    sides.append(pair)
                    self.edges.setdefault(pair, []).append(i)
            self.sides[i] = sides
        mat = self.xyz[:, 1:] - self.xyz[:, :1]
        self.affine = np.column_stack(
            [
                self.xyz[:, 0],
                np.linalg.inv(mat.transpose(0, 2, 1)).reshape(len(mat), 4),
            ]
        )
        self.start, self.faces = spatial(self.xyz)
        self.scores = 2.0 * self.val - 1
        self.refined = np.zeros(len(self.tri), bool)
        self.digest = a.digest(
            dict(key=key, scale=np.array(scale), tri=self.tri, label=self.label)
        )
        self.bound = {edge: self.xy[list(edge)].mean(0) for edge in self.edges}

    def find(self, x):
        return locate(x, self.start, self.faces, self.affine)

    def adjust(self, brackets, invalid):
        for edge in invalid:
            self.valid[self.edges[edge]] = False
        for edge, ends in brackets.items():
            self.bound[edge] = np.mean(ends, axis=0)
            self.refined[self.edges[edge]] = True
        for i in np.flatnonzero(self.refined & self.valid):
            p, q = [self.bound[e] for e in self.sides[i]]
            score = cross(q - p, self.xyz[i] - p)
            score *= np.sign(score[0]) * self.scores[i, 0]
            assert np.all(score * self.scores[i] > 0)
            self.scores[i] = score / np.max(abs(score))

    def classify(self, x, base, face=None):
        if face is None:
            face = self.find(x)
        y = base.copy()
        reason = np.where(face < 0, 1, 0).astype(np.int8)
        if len(self.tri):
            reason[(face >= 0) & ~self.valid[face]] = 2
            good = (reason == 0) & (base >= 0)
            y[good] = self.val[face[good], 0]
            ids = np.flatnonzero(good & self.mixed[face])
            f = face[ids]
            z = self.affine[f]
            dx, dy = (x[ids] - z[:, :2]).T
            u = z[:, 2] * dx + z[:, 3] * dy
            w = z[:, 4] * dx + z[:, 5] * dy
            t = self.scores[f]
            y[ids] = (t[:, 0] * (1 - u - w) + t[:, 1] * u + t[:, 2] * w) > EPS
        reason[base < 0] = 3
        return y, reason


def foundation(angle):
    p, fs, ids, sets = x.frames(angle)
    search = x.Search(fs, ids, sets)
    m, _ = x.read(angle)
    b.orientation(x.baseline(angle).metadata, angle)
    eq(len(p["ids"]), 12260 if angle == 60 else 27)
    eq(p["mask"][p["ids"]], 0)
    eq((search.label < 0).any(), False)
    grid = np.rint(6 * (search.xy + search.off)).astype(int)
    close(grid / 6, search.xy + search.off, rtol=0, atol=2e-14)
    eq(len(np.unique(grid, axis=0)), len(grid))
    arms = {name: search.index[x.NAMES.index(name)] for name in FIX}
    for name in FIX:
        f = fs[x.NAMES.index(name)]
        eq(f.central_flagged.any(), False)
        eq(c.d.visible(f.central), search.label[arms[name]])
    return p, search, grid, arms


def order_weights(mesh, p):
    mass = np.zeros(len(mesh.tri))
    outside = invalid = 0.0
    for ids in np.array_split(p["ids"], max(1, len(p["ids"]) // 128)):
        points = r.node_positions(ids, p["nodes"], b.SIZE).reshape(-1, 2)
        face = mesh.find(points)
        w = np.tile(p["w"], len(ids))
        outside += w[face < 0].sum()
        invalid += w[(face >= 0) & ~mesh.valid[face]].sum()
        good = (face >= 0) & mesh.mixed[face]
        np.add.at(mass, face[good], w[good])
    weights = {
        edge: float(0.5 * mass[faces].sum())
        for edge, faces in sorted(mesh.edges.items())
    }
    close(sum(weights.values()), mass.sum(), rtol=1.0e-12)
    return weights, mass, outside, invalid


def initial(angle, create):
    p, search, grid, arms = foundation(angle)
    meshes = {}
    for name, ix in arms.items():
        mesh = Mesh(grid[ix], search.label[ix])
        meshes[name] = mesh
        if name == "E33+C33":
            continue
        weight, mass, outside, invalid = order_weights(mesh, p)
        path = ROOT / f"initial{angle}_{name}.json"
        record = dict(
            topology=mesh.digest,
            weights=[[i, j, val] for (i, j), val in weight.items()],
            mass=a.digest(dict(mass=mass)),
            mixed=mass.sum(),
            outside=outside,
            invalid=invalid,
            homogeneous=len(p["ids"]) - outside - invalid - mass.sum(),
        )
        if create:
            b.seal(path, record)
        else:
            saved = b.read(path)
            saved.pop("digest")
            eq(saved, r._jsonable(record))
        print(
            angle,
            name,
            len(mesh.edges),
            mass.sum(),
            outside,
            invalid,
            v._peak_memory(),
            flush=True,
        )
    return p, search, grid, arms, meshes


def lock():
    for line in (ROOT / "protocol.lock").read_text().splitlines():
        expected, file = line.split()
        eq(sha(file), expected)


def prepare():
    lock()
    for angle in x.ANGLES:
        initial(angle, True)
    b.seal(
        ROOT / "initial.json",
        dict(
            protocol=sha(ROOT / "protocol.lock"),
            source=sha(__file__),
            numpy=np.__version__,
            scipy=scipy.__version__,
            numba=numba.__version__,
            files={f.name: sha(f) for f in ROOT.glob("initial*.json")},
        ),
    )


def segments(mesh, rule):
    if rule == 1:
        return np.array(
            [
                [mesh.bound[edge] for edge in sides]
                for sides in mesh.sides.values()
            ]
        ).reshape(-1, 2, 2)
    delta = mesh.xyz[:, 1:] - mesh.xyz[:, :1]
    centers = (
        mesh.xyz[:, 0]
        + np.linalg.solve(delta, ((delta**2).sum(2) / 2)[:, :, None])[:, :, 0]
    )
    result = []
    for edge, faces in mesh.edges.items():
        if len(faces) == 2:
            result.append(centers[faces])
        else:
            # Outward ray, beyond all possible query projections.
            start = centers[faces[0]]
            u, z = mesh.xy[list(edge)]
            d = z - u
            normal = np.array([d[1], -d[0]]) / np.linalg.norm(d)
            if normal @ (mesh.xyz[faces[0]].mean(0) - u) > 0:
                normal = -normal
            result.append(
                [start, start + normal * (np.linalg.norm(start) + 200)]
            )
    return np.array(result).reshape(-1, 2, 2)


@njit
def distance(points, segs):
    result = np.empty(len(points))
    for i in range(len(points)):
        best = np.inf
        x, y = points[i]
        for j in range(len(segs)):
            u, w = segs[j, 0, 0], segs[j, 0, 1]
            dx, dy = segs[j, 1, 0] - u, segs[j, 1, 1] - w
            t = min(
                1.0,
                max(
                    0.0,
                    ((x - u) * dx + (y - w) * dy)
                    / max(1.0e-30, dx * dx + dy * dy),
                ),
            )
            best = min(best, (x - u - t * dx) ** 2 + (y - w - t * dy) ** 2)
        result[i] = np.sqrt(best)
    return result


def controls(out):
    lock()
    out.mkdir()
    x.verify(out / "historical")
    est = pd.read_csv(x.ROOT / "results/estimates.csv")
    fine = est[est.n == 32].set_index("pair")
    eq(fine.loc["B to E66", "gain"], 9923)
    eq(fine.loc["E66 to E52+C14", "gain"], -672)
    eq(fine.loc["E66 to E33+C33", "gain"], 1447)
    rows = []
    launches = []
    for angle in x.ANGLES:
        p, search, grid, arms = foundation(angle)
        arms["E14"] = search.index[1]
        meshes = {
            name: Mesh(grid[ix], search.label[ix]) for name, ix in arms.items()
        }
        m = x.read(angle)[0]
        for name, (n, k) in zip(x.NAMES[5:], x.SPLITS):
            mesh = meshes["E" + str(n) if n else "B"]
            ids = [
                m["union"].index(q) + search.first
                for q in m["arms"][name]["order"][n:]
            ]
            pts = grid[ids] / 6
            if angle == 60 and n in (52, 33):
                eq(search.label[ids], 0)
            parent = search.keys[ids, 0]
            old = np.array(
                [
                    search.owners(pp, search.off[row : row + 1])[
                        0, x.NAMES.index("E" + str(n) if n else "B")
                    ]
                    for pp, row in zip(parent, ids)
                ]
            )
            base = search.label[old]
            for rule, lab in enumerate([base, mesh.classify(pts, base)[0]]):
                delta = distance(pts, segments(mesh, rule))
                for i, d in enumerate(delta):
                    launches.append(
                        dict(
                            angle=angle,
                            arm=name,
                            rank=i + 1,
                            rule=rule,
                            predicted=lab[i],
                            sky=search.label[ids[i]],
                            signed=d * (2 * lab[i] - 1),
                        )
                    )
        for n in ((16,) if angle == 60 else l.STAGES):
            stage = f"{angle}_{n}"
            g = a.load_geometry(stage)
            design = a.Design(
                g, b.read(b.ROOT / "sample.json") if angle == 60 else None
            )
            ref = np.load(a.ROOT / f"results/{stage}.npy").ravel()
            labels = np.load(x.ROOT / f"complete{angle}/{stage}.npz")["labels"]
            points = (b.h.positions(g["ids"])[:, None, None] + g["xy"]).reshape(
                -1, 2
            )
            weights = np.repeat(design.w.ravel(), 8 * 2 * n * n) / (
                design.n * 8 * 2 * n * n
            )
            if stage == "90_32":
                eq(
                    (labels[[0, 4]].reshape(2, -1) != ref).sum(1),
                    [14995, 13333],
                )
            for name in FIX[:3]:
                mesh = meshes[name]
                base = labels[x.NAMES.index(name)].ravel()
                face = mesh.find(points)
                mixed = (face >= 0) & mesh.mixed[face]
                for rule, lab in enumerate(
                    [base, mesh.classify(points, base, face)[0]]
                ):
                    d = distance(points, segments(mesh, rule))
                    bins = np.where(
                        np.isfinite(d),
                        np.searchsorted(
                            [1 / 32, 1 / 16, 1 / 8, 1 / 4, 1 / 2], d
                        ),
                        6,
                    )
                    code = bins * 4 + lab * 2 + ref
                    for part, mask in [
                        ("mixed", mixed),
                        ("homogeneous", (face >= 0) & ~mixed),
                        ("outside", face < 0),
                    ]:
                        raw = np.bincount(code[mask], minlength=28).reshape(
                            7, 4
                        )
                        mass = np.bincount(
                            code[mask], weights=weights[mask], minlength=28
                        ).reshape(7, 4)
                        for j, (cc, fc, fs, ss) in enumerate(mass):
                            rows.append(
                                dict(
                                    stage=stage,
                                    arm=name,
                                    rule=rule,
                                    part=part,
                                    bin=j,
                                    correctCapture=cc,
                                    falseCapture=fc,
                                    falseSky=fs,
                                    correctSky=ss,
                                    loss=fc + fs,
                                    imbalance=fc - fs,
                                    **{
                                        f"raw{i}": num
                                        for i, num in enumerate(raw[j])
                                    },
                                )
                            )
            print("distance bins", stage, v._peak_memory(), flush=True)
    pd.DataFrame(rows).to_csv(out / "bins.csv", index=False)
    pd.DataFrame(launches).to_csv(out / "C.csv", index=False)
    b.seal(
        ROOT / "controls.json",
        dict(
            initial=b.read(ROOT / "initial.json")["digest"],
            source=sha(__file__),
            bins=sha(out / "bins.csv"),
            C=sha(out / "C.csv"),
        ),
    )


def encode(key):
    # key is in sixths, stored exactly as a dyadic pair.
    col, row = np.clip(
        np.floor((np.array(key) + 3) / 6), [0, 0], [127, 95]
    ).astype(int)
    return (
        int(row * 128 + col),
        float((key[0] - 6 * col) / 6),
        float((key[1] - 6 * row) / 6),
    )


def state(mesh, weights):
    return {
        e: dict(
            ends=[
                tuple(np.rint(mesh.xy[i] * 6))
                for i in sorted(e, key=lambda j: mesh.label[j])
            ],
            depth=0,
            weight=w,
        )
        for e, w in sorted(weights.items())
        if w > 0
    }


def pick(edges):
    options = [e for e, item in edges.items() if not item.get("retired")]
    if not options:
        return None
    return min(
        options,
        key=lambda e: (-edges[e]["weight"] * 2.0 ** -edges[e]["depth"], e),
    )


def update(item, mid, label):
    if label < 0 or mid in item["ends"]:
        item["retired"] = True
    else:
        item["ends"][label] = mid
        item["depth"] += 1


def journal(path, record):
    if path.exists():
        old = b.read(path)
        eq({k: v for k, v in old.items() if k != "digest"}, r._jsonable(record))
        return old
    return b.seal(path, record)


def check_initial():
    lock()
    init = b.read(ROOT / "initial.json")
    eq(init["protocol"], sha(ROOT / "protocol.lock"))
    for file, value in init["files"].items():
        eq(value, sha(ROOT / file))
    eq(b.read(ROOT / "controls.json")["initial"], init["digest"])
    return init["digest"]


def trusted(data, i):
    code, flags = v.beam_central_outcomes(data, [i])
    return -1 if flags["Union"][0] else int(c.d.visible(code)[0])


def orders(angle, resume=False, cold=False):
    init = check_initial()
    path = ROOT / f"v{angle}"
    if cold:
        assert path.is_dir()
    else:
        path.mkdir(exist_ok=resume)
    p, search, grid, arms = foundation(angle)
    plan = x.read(angle)[0]
    old = x.archived(angle)
    cache = {}
    for i, row in enumerate(grid):
        anchor = (int(search.keys[i, 0]), *search.off[i])
        cache[anchor] = (
            int(search.keys[i, 1]),
            lambda i=i: int(search.label[i]),
        )
    for i, key in enumerate(plan["old"]):
        ix = old.launch_rows[i]
        data = old.arrays
        anchor = (int(data["RayIndex"][ix]), *data["PixelOffset"][ix])
        cache[anchor] = (
            int(data["SampleId"][ix]),
            lambda ix=ix: trusted(data, ix),
        )
    results = {}
    allocated = {}
    tracer = None
    attempted = 0
    for name, (prefix, k) in ORDERS.items():
        ix = arms[prefix]
        mesh = Mesh(grid[ix], search.label[ix])
        record = b.read(ROOT / f"initial{angle}_{prefix}.json")
        eq(record["topology"], mesh.digest)
        edges = state(mesh, {(i, j): w for i, j, w in record["weights"]})
        active = {tuple(q) for q in grid[ix]}
        history = []
        count = 0
        while count < k:
            e = pick(edges)
            if e is None:
                break
            item = edges[e]
            u, w = item["ends"]
            mid = tuple((np.array(u) + w) * 0.5)
            anchor = encode(mid)
            depth = item["depth"]
            L = float(np.linalg.norm(np.subtract(u, w)) / 6)
            before = dict(
                init=init,
                angle=angle,
                arm=name,
                step=len(history),
                edge=e,
                ends=[u, w],
                depth=depth,
                length=L,
                weight=item["weight"],
                priority=item["weight"] * 2.0**-depth,
                key=mid,
                anchor=anchor,
                state=r._sha256_json(list(edges.values())),
            )
            log = path / f"{name}_{len(history):03d}.json"
            if cold and not log.exists():
                raise ValueError("Incomplete journal")
            ticket = journal(log, before)
            duplicate = mid in active
            if mid in (u, w):
                update(item, mid, -1)
                history.append(
                    dict(
                        **before,
                        duplicate=True,
                        label=-1,
                        sid=-1,
                        source="stagnation",
                    )
                )
                continue
            if anchor in cache:
                sid, fetch = cache[anchor]
                label = fetch()
                source = "archive"
            elif anchor in allocated:
                sid, label = allocated[anchor]
                source = "shared"
            else:
                if duplicate or len(allocated) >= 127:
                    raise ValueError("Identity or budget")
                seq = len(allocated)
                sid = 1000000 + seq
                file = path / f"beam{seq:03d}.h5"
                ids = np.array([[anchor[0], sid, *anchor[1:]]])
                if cold and not file.exists():
                    raise ValueError("Missing saved tangent")
                if x.pending(file, resume or cold):
                    if len(list(path.glob("*.reserved"))) >= 127:
                        raise ValueError("Reservation ceiling")
                    if tracer is None:
                        tracer = x.live(angle, x.baseline(angle))[0]
                        eq(b.key(tracer.metadata()), plan["cacheKey"])
                    b.reserve(file, 1, 1, ticket["digest"])
                    start = time.monotonic()
                    arrays, meta = tracer.trace(
                        batch=r.STUDY_BATCH,
                        ray_indices=ids[:, 0].astype(np.uint64),
                        sample_ids=ids[:, 1].astype(np.uint64),
                        pixel_offsets=np.ascontiguousarray(ids[:, 2:]),
                    )
                    attempted += 1
                    r.check_rows(arrays, meta, ids, plan["cacheKey"])
                    r.write_chunk(
                        str(file),
                        arrays,
                        meta,
                        dict(Seal=ticket["digest"], Version=1),
                    )
                    b.publish(file, 1, start)
                b.receipt(file, 1, ticket["digest"])
                attrs, arrays, meta = r.read_chunk(str(file))
                eq(attrs["Seal"], ticket["digest"])
                r.check_rows(arrays, meta, ids, plan["cacheKey"])
                label = trusted(arrays, 0)
                allocated[anchor] = (sid, label)
                source = "new"
            update(item, mid, label)
            history.append(
                dict(
                    **before,
                    duplicate=duplicate,
                    label=label,
                    sid=sid,
                    source=source,
                    remaining=L if label < 0 else L / 2,
                )
            )
            count += int(not duplicate)
            active.add(mid)
        results[name] = dict(
            history=history,
            count=count,
            escaped=sum(h["label"] == 1 for h in history if not h["duplicate"]),
            invalid=sum(h["label"] < 0 for h in history),
        )
        print(
            angle,
            name,
            count,
            results[name]["escaped"],
            "escaped",
            len(allocated),
            "distinct",
            flush=True,
        )
    eq(len(allocated), len(list(path.glob("*.reserved"))))
    eq(attempted, tracer.num_traced_samples if tracer else 0)
    result = dict(angle=angle, init=init, orders=results, new=len(allocated))
    if cold:
        saved = b.read(ROOT / f"orders{angle}.json")
        saved.pop("digest")
        eq(r._jsonable(result), saved)
    else:
        journal(ROOT / f"orders{angle}.json", result)
    print("tangent attempts", angle, attempted, v._peak_memory(), flush=True)


def tangents(resume=False):
    check_initial()
    b.rt.initialize(num_threads=6)
    eq(b.rt.num_threads(), 6)
    for angle in x.ANGLES:
        orders(angle, resume)


def choose(N, cap=524288):
    if N <= cap:
        return np.arange(N)
    rng = np.random.Generator(np.random.PCG64DXSM(740203))
    return np.sort(rng.choice(N, cap, replace=False))


def covariance(values, N):
    n = len(values)
    if n == N:
        return np.zeros((values.shape[1],) * 2)
    return N**2 * (1 - n / N) / n * np.cov(values, rowvar=False, ddof=1)


def uncertainty(y, C):
    raw = (np.sum((y - y.mean()) ** 2) - np.trace(C) + C.sum() / 8) / 56
    sampling = C.sum() / 64
    return dict(
        mean=y.mean(),
        se=np.sqrt(max(raw, 0) + sampling),
        raw=raw,
        sampling=sampling,
        sd=y.std(ddof=1),
    )


def decision(fine, mid, cov):
    shift = abs(fine["mean"] - mid["mean"])
    se = np.sqrt(max(0, fine["se"] ** 2 + mid["se"] ** 2 - 2 * cov))
    conflict = shift > 2 * se
    status = "inconclusive"
    if not conflict:
        if fine["adjLo"] > 0 and mid["lower"] > 0:
            status = "improvement"
        if fine["adjHi"] < 0 and mid["upper"] < 0:
            status = "deterioration"
    return dict(
        shift=shift,
        shiftSE=se,
        conflict=conflict,
        status=status,
        resolved=abs(fine["mean"]) > 0
        and max(shift, (fine["hi"] - fine["lo"]) / 2) <= abs(fine["mean"]) / 4,
    )


def mesh_order(base, history):
    import copy

    fixed = copy.copy(base)
    fixed.valid = base.valid.copy()
    fixed.scores = base.scores.copy()
    fixed.bound = base.bound.copy()
    fixed.refined = base.refined.copy()
    refined = {}
    invalid = set()
    for h in history:
        edge = tuple(h["edge"])
        if h["label"] < 0:
            invalid.add(edge)
        else:
            ends = np.array(h["ends"]) / 6
            ends[h["label"]] = np.array(h["key"]) / 6
            refined[edge] = ends
    fixed.adjust(refined, invalid)
    return fixed


@njit
def predict_tri(face, xy, base, affine, scores, valid, refined):
    y = base.copy()
    reason = np.zeros(len(face), np.int8)
    fine = np.zeros(len(face), np.bool_)
    for i, j in enumerate(face):
        if base[i] < 0:
            reason[i] = 3
        elif j < 0:
            reason[i] = 1
        elif not valid[j]:
            reason[i] = 2
        else:
            fine[i] = refined[j]
            a, b, c = scores[j]
            if a == b and b == c:
                y[i] = a > 0
            else:
                u, w, m, n, s, t = affine[j]
                dx = xy[i, 0] - u
                dy = xy[i, 1] - w
                y[i] = (
                    a
                    + (b - a) * (m * dx + n * dy)
                    + (c - a) * (s * dx + t * dy)
                ) > EPS
    return y, reason, fine


class Scene:
    def __init__(self, angle):
        p, search, grid, arms = foundation(angle)
        self.angle = angle
        self.p = p
        self.search = search
        self.mesh = {}
        self.extra = {}
        self.fixed = {}
        self.digests = {}
        self.orders = b.read(ROOT / f"orders{angle}.json")
        eq(self.orders["init"], check_initial())
        for name, ix in arms.items():
            self.mesh[name] = Mesh(grid[ix], search.label[ix])
            extra = ix[ix >= search.first]
            self.extra[name] = np.column_stack(
                (search.keys[extra], search.off[extra], search.label[extra])
            )
        for name, (prefix, k) in ORDERS.items():
            order = self.orders["orders"][name]
            history = order["history"]
            used = [h for h in history if not h["duplicate"]]
            ix = arms[prefix]
            d = max([h["depth"] + 1 for h in used] + [0])
            assert d < 24
            keys = np.array([h["key"] for h in used]).reshape(-1, 2)
            labels = np.array([h["label"] for h in used], int)
            sites = np.vstack([grid[ix], keys]) * 2**d
            eq(sites, np.rint(sites))
            self.mesh[name] = Mesh(
                sites, np.r_[search.label[ix], labels], 6 * 2**d
            )
            self.fixed[name] = mesh_order(self.mesh[prefix], history)
            self.extra[name] = np.vstack(
                [
                    self.extra[prefix],
                    np.array(
                        [
                            [
                                h["anchor"][0],
                                h["sid"],
                                *h["anchor"][1:],
                                h["label"],
                            ]
                            for h in used
                        ]
                    ).reshape(-1, 5),
                ]
            )
            self.digests[name + "R2"] = a.digest(
                dict(
                    scores=self.fixed[name].scores, valid=self.fixed[name].valid
                )
            )
            for mesh in (self.mesh[name], self.fixed[name]):
                if len(keys):
                    y, reason = mesh.classify(keys / 6, labels)
                    eq(y, labels)
                    if order["invalid"] == 0:
                        eq(reason, 0)
        for name, mesh in self.mesh.items():
            self.digests[name] = mesh.digest
            y, reason = mesh.classify(mesh.xy, mesh.label)
            eq(y, mesh.label)
        self.candidates = {}
        for name, data in self.extra.items():
            pos = b.h.positions(data[:, 0]) + data[:, 2:4]
            self.candidates[name] = cKDTree(pos)
        self.base = c.Search(search.fs[0])
        self.radius = (
            max(
                4.0,
                2
                + max(
                    np.linalg.norm(
                        m.xyz - np.roll(m.xyz, 1, axis=1), axis=2
                    ).max()
                    for m in self.mesh.values()
                ),
            )
            + 1.0e-9
        )
        allxy = np.vstack([m.xy for m in self.mesh.values()])
        labels = np.concatenate([m.label for m in self.mesh.values()])
        centers = b.h.positions(p["ids"])
        self.active = np.ones(len(centers), bool)
        if np.all(labels >= 0):
            self.active = (
                np.maximum(
                    *[
                        cKDTree(allxy[labels == k]).query(centers)[0]
                        for k in (0, 1)
                    ]
                )
                <= self.radius
            )
        # For fallback mass, retain every disk that may leave the center hull.
        self.margin = np.min(np.c_[centers, [127, 95] - centers], axis=1) < 2
        if not all(m.valid.all() for m in self.mesh.values()):
            self.active[:] = True
        self.active |= self.margin
        print(
            angle,
            "certificate radius",
            self.radius,
            "active",
            self.active.sum(),
            "peak",
            v._peak_memory(),
            flush=True,
        )

    def predict(self, parent, offset, check=False):
        s = self.search
        center = np.array([parent % 128, parent // 128])
        xy = center + offset
        ds, cand = s.tree.query(xy, k=2)
        win = cand[:, 0].copy()
        rank = s.priority + (s.keys[:, 0] != parent) * (s.priority.max() + 1)
        for i in np.flatnonzero(ds[:, 1] - ds[:, 0] < 1.0e-10):
            ids = s.tree.query_ball_point(xy[i], ds[i, 0] + 2.0e-10)
            delta = (offset[i] - s.off[ids]) + (center - s.xy[ids])
            win[i] = ids[np.lexsort((rank[ids], (delta**2).sum(1)))[0]]
        best = (((offset - s.off[win]) + (center - s.xy[win])) ** 2).sum(1)
        labels = []
        reasons = []
        updated = []
        faces = {}
        for name in ARMS:
            lab = s.label[win].copy()
            closeby = self.candidates[name].query_ball_point(
                center, 4 + 1.0e-10
            )
            if closeby:
                dist = best.copy()
                ray, sid = s.keys[win].T.copy()
                for row in closeby:
                    p, k, u, w, z = self.extra[name][row]
                    d = (
                        ((offset - [u, w]) + (center - [p % 128, p // 128]))
                        ** 2
                    ).sum(1)
                    take = d < dist
                    if (d == dist).any():
                        better = ((p == parent) & (ray != parent)) | (
                            ((p == parent) == (ray == parent))
                            & ((p < ray) | ((p == ray) & (k < sid)))
                        )
                        take |= (d == dist) & better
                    dist[take] = d[take]
                    lab[take] = z
                    ray[take] = p
                    sid[take] = k
            labels.append(lab)
            reasons.append(np.zeros(len(xy), np.int8))
            updated.append(np.zeros(len(xy), bool))
            faces[name] = self.mesh[name].find(xy)
            for mesh, orig in [(self.mesh[name], name)] * (
                name not in ("E52", "E33")
            ) + (
                [(self.fixed[name], ORDERS[name][0])] if name in ORDERS else []
            ):
                y, why, refined = predict_tri(
                    faces[orig],
                    xy,
                    lab,
                    mesh.affine,
                    mesh.scores,
                    mesh.valid,
                    mesh.refined,
                )
                if check:
                    eq(mesh.classify(xy, lab, faces[orig]), (y, why))
                labels.append(y)
                reasons.append(why)
                updated.append(refined)
        return np.stack(labels, 1), np.stack(reasons, 1), np.stack(updated, 1)


def seal_mesh():
    values = {}
    for angle in x.ANGLES:
        orders(angle, True, True)
        sc = Scene(angle)
        values[str(angle)] = dict(orders=sc.orders["digest"], meshes=sc.digests)
    b.seal(ROOT / "geometry.json", dict(source=sha(__file__), views=values))


def frozen(angle):
    sc = Scene(angle)
    view = b.read(ROOT / "geometry.json")["views"][str(angle)]
    eq(view["orders"], sc.orders["digest"])
    eq(view["meshes"], sc.digests)
    return sc


def complete(out):
    out.mkdir()
    result = []
    for angle in x.ANGLES:
        sc = frozen(angle)
        for n in ((16,) if angle == 60 else l.STAGES):
            stage = f"{angle}_{n}"
            g = a.load_geometry(stage)
            design = a.Design(
                g, b.read(b.ROOT / "sample.json") if angle == 60 else None
            )
            raw = []
            for i, parent in enumerate(g["ids"]):
                raw.append(
                    sc.predict(parent, g["xy"][i].reshape(-1, 2), check=True)
                )
            labels, why, refined = [
                np.stack(part).reshape(len(raw), 8, 2 * n * n, -1)
                for part in zip(*raw)
            ]
            old = np.load(x.ROOT / f"complete{angle}/{stage}.npz")["labels"]
            eq(
                labels[:, :, :, [0, 2, 4, 6, 7]].transpose(3, 0, 1, 2),
                old[[0, 4, 6, 3, 2]],
            )
            truth = np.load(a.ROOT / f"results/{stage}.npy")
            eq((labels < 0).any(), False)
            np.savez(
                out / f"{stage}.npz",
                labels=labels,
                reasons=why,
                refined=refined,
            )
            base = labels[..., 0]
            comp = labels[..., 2]

            def measure(z):
                return design.measure(z.mean(-1), design.n)

            for j, name in enumerate(NAMES):
                y = labels[..., j]
                correct = y == truth
                miss = (base == 0) & (truth == 1)
                persistent = miss & (comp == 0)
                loss = measure(~correct)
                fields = dict(
                    loss=loss,
                    gain=measure(comp != truth) - loss,
                    falseCapture=measure((y == 0) & (truth == 1)),
                    falseSky=measure((y == 1) & (truth == 0)),
                    introduced=measure((base == truth) & ~correct),
                    original=measure(miss & correct),
                    persistent=measure(persistent & correct),
                    recovery=measure(persistent & correct)
                    / measure(persistent),
                    fallback=measure(why[..., j] != 0),
                )
                for k in (0, 1):
                    error = (base == k) & (truth != k)
                    fields["correct" + str(k)] = measure(
                        error & correct
                    ) / measure(error)
                for key, obj in fields.items():
                    result.append(
                        dict(
                            stage=stage,
                            method=name,
                            metric=key,
                            total=obj.value * design.n,
                            **design.stats(obj),
                        )
                    )
            print(stage, "complete", v._peak_memory(), flush=True)
    pd.DataFrame(result).to_csv(out / "scores.csv", index=False)
    b.seal(
        ROOT / "complete.json",
        dict(
            geometry=b.read(ROOT / "geometry.json")["digest"],
            files={p.name: sha(p) for p in out.iterdir()},
        ),
    )


def screening(out):
    eq(
        b.read(ROOT / "complete.json")["geometry"],
        b.read(ROOT / "geometry.json")["digest"],
    )
    out.mkdir()
    sc = frozen(60)
    files = []
    for n in l.STAGES:
        start = time.monotonic()
        rows = []
        counts = np.zeros((len(NAMES), 4), int)
        q = 2 * n * n
        for i, parent in enumerate(sc.p["ids"]):
            if not sc.active[i]:
                counts[:, 0] += 8 * q
                continue
            offsets = np.concatenate([l.sample(n, j, parent) for j in range(8)])
            labels, why, updated = sc.predict(parent, offsets)
            keep = np.flatnonzero(x.needed(labels))
            for k in range(len(NAMES)):
                counts[k] += np.bincount(why[:, k], minlength=4)
            if len(keep):
                rows.append(
                    (
                        c.phase.launches([parent], offsets[keep]),
                        keep,
                        labels[keep],
                        why[keep],
                        updated[keep],
                    )
                )
        launch, index, y, reason, updated = map(np.concatenate, zip(*rows))
        eq(counts.sum(1), 12260 * 8 * q)
        file = out / f"stage{n}.npz"
        np.savez(
            file,
            launch=launch,
            index=index,
            y=y,
            reason=reason,
            updated=updated,
            counts=counts,
            active=sc.active,
        )
        files.append(
            dict(
                n=n,
                logical=12260 * 8 * q,
                size=len(y),
                sha=sha(file),
                seconds=time.monotonic() - start,
            )
        )
        print(files[-1], v._peak_memory(), flush=True)
    b.seal(
        ROOT / "predictions.json",
        dict(
            source=sha(__file__),
            geometry=b.read(ROOT / "geometry.json")["digest"],
            files=files,
            methods=NAMES,
            folder=out.name,
        ),
    )


def stages():
    record = b.read(ROOT / "predictions.json")
    eq(record["geometry"], b.read(ROOT / "geometry.json")["digest"])
    for row in record["files"]:
        path = ROOT / record["folder"] / ("stage%d.npz" % row["n"])
        eq(sha(path), row["sha"])
        yield row["n"], dict(np.load(path))


def cache(fp):
    old = b.read(x.ROOT / "manifest.json")
    eq(fp, old["fingerprint"])
    return v.read_reference_files(
        l.cache_files()
        + [
            str(l.path_for(ch))
            for ch in b.read(l.ROOT / "manifest.json")["chunks"]
        ]
        + [str(x.rayfile(ch)) for ch in old["chunks"]],
        fp,
    )


def request():
    unique, occ = l.dedup(np.concatenate([s["launch"] for n, s in stages()]))
    key = v.ray_key(b.key(x.baseline(60).metadata))
    fp = v._sha256(key)
    hit, _ = cache(fp).get(unique)
    missing = np.flatnonzero(~hit)
    selected = missing[choose(len(missing))]
    path = ROOT / "request.npz"
    with path.open("xb") as stream:
        np.savez(stream, unique=unique, occ=occ, hit=hit, selected=selected)
    start = 0
    for n, s in stages():
        take = occ[start : start + len(s["y"])]
        print(n, len(take), hit[take].sum(), np.isin(take, selected).sum())
        start += len(take)
    print(
        "unique",
        len(unique),
        "hits",
        hit.sum(),
        "missing",
        len(missing),
        "attempt",
        len(selected),
        "duplicates",
        len(occ) - len(unique),
    )
    b.seal(
        ROOT / "manifest.json",
        dict(
            request=sha(path),
            predictions=b.read(ROOT / "predictions.json")["digest"],
            rayKey=key,
            fingerprint=fp,
            unique=len(unique),
            hits=hit.sum(),
            missing=len(missing),
            cap=len(selected),
            pi=len(selected) / len(missing) if len(missing) else 1.0,
            chunks=x.chunks(unique[selected], fp),
            source=sha(__file__),
        ),
    )


def checked():
    m = b.read(ROOT / "manifest.json")
    check_initial()
    eq(b.read(ROOT / "predictions.json")["methods"], NAMES)
    eq(m["request"], sha(ROOT / "request.npz"))
    eq(m["predictions"], b.read(ROOT / "predictions.json")["digest"])
    eq(m["rayKey"], v.ray_key(b.key(x.baseline(60).metadata)))
    eq(v._sha256(m["rayKey"]), m["fingerprint"])
    req = dict(np.load(ROOT / "request.npz"))
    keys = req["unique"]
    eq(keys, v.unique_launches(keys))
    eq(keys[req["occ"]], np.concatenate([s["launch"] for n, s in stages()]))
    hit, data = cache(m["fingerprint"]).get(keys)
    eq(hit, req["hit"])
    ix = np.flatnonzero(~hit)
    eq(req["selected"], ix[choose(len(ix))])
    missing = keys[req["selected"]]
    eq(len(missing), m["cap"])
    eq(m["cap"], min(524288, len(ix)))
    eq(m["missing"], len(ix))
    eq(m["hits"], hit.sum())
    eq(x.chunks(missing, m["fingerprint"]), m["chunks"])
    return m, req, missing, data


def rayfile(ch):
    return ROOT / ("ordinary_%04d.h5" % ch["id"])


def ordinary(resume):
    m, req, missing, data = checked()
    live = []

    def factory():
        if not live:
            b.rt.initialize(num_threads=6)
            eq(b.rt.num_threads(), 6)
            live.append(x.live(60, x.baseline(60))[1])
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
    eq(count, sum(ref.num_rays for ref in live))
    print(
        "ordinary attempts",
        count,
        "reused",
        len(missing) - count,
        "seconds",
        time.monotonic() - t0,
        v._peak_memory(),
    )


def reference(out):
    m, req, missing, data = checked()
    hit = req["hit"]
    flags = v.crossing_flags(data, v.reference_outcomes(data))
    print(
        "cache flags",
        [(key, int(val[hit].sum())) for key, val in flags.items()],
    )
    codes = np.full(len(hit), -2, int)
    codes[hit] = v.reference_outcomes(
        {k: z[hit] for k, z in data.items()}, conservative=True
    )
    ledger = []
    for ch in m["chunks"]:
        path = rayfile(ch)
        b.receipt(path, ch["count"], m["digest"])
        part = slice(ch["start"], ch["start"] + ch["count"])
        data = l.validate(path, m, ch, missing[part])
        code = v.reference_outcomes(data, conservative=True)
        codes[req["selected"][part]] = code
        ledger.append(
            dict(
                **ch,
                sha=sha(path),
                ambiguous=np.sum(data["Ambiguous"]),
                grazing=np.sum(data["Grazing"]),
                sky=(code == v.SKY).sum(),
                capture=(code == v.CAPTURED_OUTCOME).sum(),
                unknown=(c.d.visible(code) < 0).sum(),
                failed=(data["RayStatus"] == v.FAILED).sum(),
                seconds=b.read(path.with_suffix(".receipt"))["seconds"],
            )
        )
    pd.DataFrame(ledger).to_csv(out / "ledger.csv", index=False)
    np.save(out / "codes.npy", codes)
    print(
        "reference outcomes", np.unique(codes, return_counts=True), v.OUTCOMES
    )
    # Campaign census. Refuse to use the census estimator on partial data.
    eq(m["pi"], 1.0)
    eq((codes < 0).any(), False)
    return c.d.visible(codes)[req["occ"]]


def intervals(y):
    stats = uncertainty(y, np.zeros((8, 8)))
    for k, prob in [("", 0.975), ("adj", 1 - 0.05 / 6)]:
        half = t.ppf(prob, 7) * stats["se"]
        stats[k + "Lo" if k else "lo"] = stats["mean"] - half
        stats[k + "Hi" if k else "hi"] = stats["mean"] + half
    return stats


def analyze(out):
    out.mkdir()
    truth = reference(out)
    start = 0
    results = []
    fallback = []
    draws = []
    for n, s in stages():
        q = 2 * n * n
        logical = 12260 * q
        y = s["y"].astype(int)
        ref = truth[start : start + len(y)]
        start += len(y)
        draw = s["index"] // q
        parents = s["launch"][:, 0].astype(int)
        print(
            n,
            "support",
            len(ref),
            "unknown",
            (ref < 0).sum(),
            (y < 0).sum(),
            flush=True,
        )
        for k, name in enumerate(NAMES):
            good, hull, bad, unknown = s["counts"][k]
            fallback.append(
                dict(
                    n=n,
                    method=name,
                    good=good,
                    hull=hull,
                    invalid=bad,
                    unknown=unknown,
                    fraction=1 - good / (8 * logical),
                )
            )

        def counts(z):
            return np.bincount(draw, weights=z, minlength=8).astype(int)

        def save(pair, d):
            row = dict(n=n, pair=pair)
            scale = 1.0e6 / logical
            for k, z in d.items():
                row[k] = z.sum()
            stats = intervals(d["gain"] * scale)
            low = intervals(d["low"] * scale)
            high = intervals(d["high"] * scale)
            stats.update(
                lower=low["mean"],
                upper=high["mean"],
                adjLo=low["adjLo"],
                adjHi=high["adjHi"],
            )
            results.append(dict(**row, **stats))
            for j in range(8):
                draws.append(
                    dict(
                        n=n,
                        pair=pair,
                        draw=j,
                        ppm=d["gain"][j] * scale,
                        **{k: z[j] for k, z in d.items()},
                    )
                )

        gains = {}
        for i, j in itertools.combinations(range(len(NAMES)), 2):
            pair = NAMES[i] + " to " + NAMES[j]
            z = x.transitions(y[:, i], y[:, j], ref, y[:, 0])
            inside = (s["reason"][:, [i, j]] == 0).all(1)
            z["interior"] = z["gain"] * inside
            z["refined"] = z["gain"] * s["updated"][:, j]
            z["untouched"] = z["interior"] - z["refined"]
            d = {key: counts(val) for key, val in z.items()}
            save(pair, d)
            gains[i, j] = d["gain"]
            if (i, j) in PRIMARY:
                np.save(
                    out / f"map{n}_{j}.npy",
                    np.bincount(
                        parents, weights=z["gain"], minlength=128 * 96
                    ).reshape(96, 128),
                )
        eq(gains[2, 8], gains[6, 8] + gains[2, 6])
        eq(gains[2, 10], gains[2, 8] + gains[8, 10])
        eq(gains[8, 9] - gains[2, 3], gains[3, 9] - gains[2, 8])
        # Both component contrasts use the same truth, including completions.
        delta = (y[:, 9] - y[:, 8]) - (y[:, 3] - y[:, 2])
        eq((y < 0).any(), False)
        gain = np.where(ref < 0, 0, delta * (2 * ref - 1))
        gap = np.where(ref < 0, abs(delta), 0)
        save(
            "interaction",
            dict(
                gain=counts(gain),
                low=counts(gain - gap),
                high=counts(gain + gap),
            ),
        )
        print(n, v._peak_memory(), flush=True)
    eq(start, len(truth))
    df = pd.DataFrame(results)
    rows = []
    for pair, group in df.groupby("pair"):
        mid, fine = group.iloc[1], group.iloc[2]
        rows.append(dict(pair=pair, **decision(fine, mid, 0)))
    pd.DataFrame(rows).to_csv(out / "decisions.csv", index=False)
    pd.DataFrame(draws).to_csv(out / "draws.csv", index=False)
    pd.DataFrame(fallback).to_csv(out / "fallback.csv", index=False)
    df.to_csv(out / "matrix.csv", index=False)


def brute(mesh, xy, base):
    """Slow exhaustive locator with oriented areas, independent of bins."""
    out = []
    u, w, z = mesh.xyz.transpose(1, 0, 2)
    area = cross(w - u, z - u)
    for point, lab in zip(xy, base):
        weights = (
            np.stack(
                [
                    cross(w - point, z - point),
                    cross(z - point, u - point),
                    cross(u - point, w - point),
                ],
                1,
            )
            / area[:, None]
        )
        possible = np.flatnonzero(weights.min(1) >= -EPS)
        if len(possible) and mesh.valid[possible[0]] and lab >= 0:
            f = possible[0]
            lab = int(weights[f] @ mesh.scores[f] > EPS)
        out.append(lab)
    return np.array(out)


def direct(sc, parent, offset):
    s = sc.search
    center = np.array([parent % 128, parent // 128])
    base = np.column_stack([s.keys, s.off, s.label])[: s.first]
    result = []
    for name in ARMS:
        rows = np.vstack([base, sc.extra[name]])
        p, k, u, w, z = rows.T
        labels = []
        for diff in offset:
            d = diff - rows[:, 2:4] + (center - b.h.positions(p.astype(int)))
            dist = (d * d).sum(1)
            ids = np.flatnonzero(dist == dist.min())
            labels.append(
                z[ids[np.lexsort((k[ids], p[ids], p[ids] != parent))[0]]]
            )
        result.append(labels)
        if name not in ("E52", "E33"):
            result.append(brute(sc.mesh[name], offset + center, labels))
        if name in ORDERS:
            result.append(brute(sc.fixed[name], offset + center, labels))
    eq(np.array(result).T, sc.predict(parent, offset)[0])
    return np.array(result).T


def audit(out):
    for name, value in b.read(ROOT / "complete.json")["files"].items():
        eq(sha(ROOT / "complete" / name), value)
    for key in ("bins", "C"):
        eq(
            sha(ROOT / "diagnosis2" / (key + ".csv")),
            b.read(ROOT / "controls.json")[key],
        )
    check_initial()
    for angle in x.ANGLES:
        initial(angle, False)
        orders(angle, True, True)
    ordinary(True)
    eq(
        len(list(ROOT.glob("ordinary_*.reserved"))),
        len(b.read(ROOT / "manifest.json")["chunks"]),
    )
    sc = frozen(60)
    req = dict(np.load(ROOT / "request.npz"))
    ref = c.d.visible(np.load(out / "codes.npy"))[req["occ"]]
    saved = pd.read_csv(out / "draws.csv")
    start = 0
    for n, s in stages():
        q = 2 * n * n
        launch = s["launch"]
        y = s["y"]
        truth = ref[start : start + len(y)]
        start += len(y)
        eq((truth < 0).any(), False)
        for i, j in PRIMARY:
            signed = abs(y[:, i] - truth) - abs(y[:, j] - truth)
            sub = saved[
                (saved.n == n) & (saved.pair == (NAMES[i] + " to " + NAMES[j]))
            ]
            for d in range(8):
                part = signed[s["index"] // q == d]
                eq(sub.iloc[d].corrected, (part > 0).sum())
                eq(sub.iloc[d].newWrong, (part < 0).sum())
                eq(sub.iloc[d].gain, part.sum())
            eq(np.load(out / f"map{n}_{j}.npy").sum(), signed.sum())
            print(n, j, "direct recount", signed.sum(), flush=True)
        for p in np.unique(launch[:, 0]).astype(int):
            ix = np.flatnonzero(launch[:, 0] == p)
            offsets = np.vstack([l.sample(n, j, p) for j in range(8)])
            eq(offsets[s["index"][ix]], launch[ix, 1:])
            pred = sc.predict(p, offsets, check=True)
            eq(np.flatnonzero(x.needed(pred[0])), s["index"][ix])
            for part, key in zip(pred, ["y", "reason", "updated"]):
                eq(part[s["index"][ix]], s[key][ix])
        for pos in np.linspace(0, len(launch) - 1, 16, dtype=int):
            direct(sc, int(launch[pos, 0]), launch[pos : pos + 1, 1:])
        for p in sc.p["ids"][~sc.active][::1100]:
            row = direct(sc, p, l.sample(n, 0, p)[:2])
            eq(row, row[0, 0])
        print("verified", n, v._peak_memory(), flush=True)
    eq(start, len(ref))


def figures(out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    data = ROOT / "results"
    out.mkdir()
    sc = frozen(60)
    arm = "E52+V14"
    hist = sc.orders["orders"][arm]["history"]
    origin = np.array(hist[0]["key"]) / 6
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
    for ax, m, title in zip(
        axes,
        [sc.mesh["E52"], sc.mesh[arm], sc.fixed[arm]],
        [
            "E52 · midpoint",
            "With V14 · retriangulated",
            "Fixed mesh · final brackets",
        ],
    ):
        ax.add_collection(
            LineCollection(
                m.xyz[:, [0, 1, 2, 0]], colors="#c6cdd3", linewidths=0.8
            )
        )
        ax.add_collection(
            LineCollection(segments(m, 1), colors="#ac3868", linewidths=2)
        )
        for k, col in enumerate(["#232d39", "#209adc"]):
            ax.scatter(*m.xy[m.label == k].T, s=22, color=col, zorder=4)
        if m is sc.fixed[arm]:
            for h in hist:
                ends = np.array(h["ends"]) / 6
                ends[h["label"]] = np.array(h["key"]) / 6
                ax.plot(*ends.T, color="#e38c0b", lw=4)
                ax.plot(*ends.mean(0), marker="x", color="#752046", ms=8)
                ax.scatter(
                    *(np.array(h["key"]) / 6),
                    marker="D",
                    s=25,
                    c=["#232d39", "#209adc"][h["label"]],
                    zorder=5,
                )
        ax.set_xlim(origin[0] - 0.68, origin[0] + 0.68)
        ax.set_ylim(origin[1] + 0.68, origin[1] - 0.68)
        ax.set_aspect("equal")
        ax.set_title(title)
    fig.savefig(out / "geometry.png", dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), layout="constrained")
    images = [np.load(data / f"map32_{j}.npy") / 16384 for i, j in PRIMARY]
    limit = np.max(np.abs(images))
    for ax, img, title in zip(
        axes, images, ["Placement", "Reconstruction", "Combined"]
    ):
        im = ax.imshow(
            img, cmap="RdBu", vmin=-limit, vmax=limit, interpolation="nearest"
        )
        ax.set_title(title)
        ax.scatter(
            *(b.h.positions(np.flatnonzero(sc.p["mask"]))).T,
            marker="x",
            s=6,
            c="black",
        )
    fig.colorbar(im, ax=axes, label="Decrease in mismatch per parent")
    fig.savefig(out / "maps.png", dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    tab = pd.read_csv(data / "matrix.csv")
    idx = tab[(tab.n == 32) & tab.pair.str.startswith("B/R0 to ")].set_index(
        "pair"
    )
    for ax, key, title in zip(
        axes,
        ["captureGain", "skyGain"],
        ["Fewer false captures", "Fewer false skies"],
    ):
        values = np.full((len(ARMS), 3), np.nan)
        values[0, 0] = 0
        for name in NAMES[1:]:
            arm, rule = name.split("/R")
            values[ARMS.index(arm), int(rule)] = (
                idx.loc["B/R0 to " + name, key] / 200.86784
            )
        ax.imshow(values, cmap="RdBu", vmin=-150, vmax=150, aspect="auto")
        for (i, j), value in np.ndenumerate(values):
            if np.isfinite(value):
                ax.text(
                    j,
                    i,
                    f"{value:+.1f}",
                    ha="center",
                    va="center",
                    color="white" if abs(value) > 90 else "black",
                )
        ax.set_xticks(range(3), ["R0", "R1", "R2"])
        ax.set_yticks(range(len(ARMS)), ARMS)
        ax.set_title(title + " per million vs B")
    fig.savefig(out / "direction.png", dpi=180)
    plt.close(fig)
    print(v._peak_memory())


def main():
    import argparse

    actions = {
        "prepare": prepare,
        "controls": lambda: controls(ROOT / "diagnosis2"),
        "seal": seal_mesh,
        "complete": lambda: complete(ROOT / "complete"),
        "screen": lambda: screening(ROOT / "screen"),
        "request": request,
        "score": lambda: analyze(ROOT / "results"),
        "audit": lambda: audit(ROOT / "results"),
        "figures": lambda: figures(ROOT / "figures"),
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=[*actions, "tangents", "ordinary"])
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--live", action="store_true")
    args = parser.parse_args()
    if args.stage in actions:
        if args.live or args.resume:
            parser.error("Offline action")
        with c.d.offline():
            actions[args.stage]()
    elif args.live:
        check_initial()
        if args.stage == "ordinary":
            for angle in x.ANGLES:
                frozen(angle)
            ordinary(args.resume)
        else:
            tangents(args.resume)
    else:
        parser.error("Tracing requires --live")


if __name__ == "__main__":
    main()
