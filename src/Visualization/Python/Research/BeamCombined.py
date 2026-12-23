# Distributed under the MIT License.
# See LICENSE.txt for details.
"""P7A.4b frozen, equal-cost capture-side experiment."""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq

from spectre.Visualization import BeamMissedSky as a

b, c, v, r, l = a.b, a.c, a.v, a.r, a.loc
sha = b.sha
ROOT = Path("out/combined7a4b/run1")
ANGLES = (60, 90)
SPLITS = [(52, 14), (33, 33), (14, 52), (0, 66), (66, 14)]
NAMES = [
    "B",
    "E14",
    "E33",
    "E52",
    "E66",
    "E52+C14",
    "E33+C33",
    "E14+C52",
    "C66",
    "E66+C14",
]
START = [3, 2, 1, 0, 4]
PAIRS = list(
    dict.fromkeys(
        [(i, k) for i in (0, 4) for k in range(10) if k != i]
        + [(i, k) for k, i in enumerate(START, 5)]
        + [(i, 4) for i in START[:4]]
    )
)


def flag(label, d, conflict=False):
    return (
        (label == 0)
        & np.isfinite(d)
        & (d >= 0)
        & (d < 1 / 3)
        & ~np.asarray(conflict)
    )


def identities(keys, beams):
    enc = r.launch_encoding(keys, b.SIZE)
    return np.column_stack(
        (
            enc["RayIndex"],
            1 + int(beams.arrays["SampleId"].max()) + enc["Local"],
            enc["PixelOffset"],
        )
    )


def baseline(angle):
    if angle == 60:
        return b.load_base()
    eq(angle, 90)
    beams = c.d.load_beams(
        ["out/beam_comparison/Beam_beams" + s + ".h5" for s in ("", "_batch1")]
    )
    r.check_baseline(r.read_plan(str(c.d.ROOT / "C_plan.json")), beams)
    return beams


def inputs(angle):
    beams = baseline(angle)
    b.orientation(beams.metadata, angle)
    image = r.render_production(beams, v.white_sky, (16, 32))
    index = r.frame_index(image)
    trust = a.cal.trusted_classes(index, beams.arrays)
    nodes, w = c.grid(16, 32, 0)
    eq(len(w), 512)
    if angle == 60:
        p, m, s = l.archive()
        keys = m["keys"]
        E = m["arms"]["E"]["order"][:66]
        eq(p["mask"], index.mask_code)
        ids = p["parent"]
        label = p["visibility"]
        dist = p["distance"]
        selected = p["E"]
        eq(identities(keys, beams), m["identities"])
    else:
        m = r.read_plan(str(c.d.ROOT / "C_plan.json"))
        eq(m["PlanDigest"], c.d.DIGEST)
        table = r.plan_launches(m)
        keys = table["Keys"].tolist()
        eq(
            identities(keys, beams),
            np.column_stack(
                [table[k] for k in ("RayIndex", "SampleId", "PixelOffset")]
            ),
        )
        E = m["Arms"]["E-risk"]["Launches"][:66]
        ids = np.array(m["Cohort"]["Parents"])
        eq(len(ids), 27)
        eq(3381 in ids, False)
        selected = np.isin(ids, m["Arms"]["E-risk"]["Targets"])
        s = b.read(c.ROOT / "protocol.json")
        eq(s["parents"], ids)
        features, geo = a.cal.compute_features(image, index, trust, ids)
        dist = geo.nearest.distance2
        label = c.d.visible(
            l.neighbors.variant_outcomes(geo.nearest, r.CONSERVATIVE)
        )
    eq(v.ray_key(b.key(beams.metadata)), s["rayKey"])
    eq(index.mask_code[ids], 0)
    eq(len(set(map(tuple, E))), 66)
    eq(len(keys), 194 if angle == 60 else 391)
    eq(len(index.column), 16704 if angle == 60 else 16640)
    eq(trust.contradictory.any(), False)
    d1 = np.concatenate(
        [
            a.cal.nearest_class(
                index, part, nodes, trust.escaped, num_candidates=3
            )[1]
            for part in np.array_split(ids, 12)
        ]
    )
    for i in np.linspace(0, len(ids) - 1, 6, dtype=int):
        a.distances(index, ids[i], nodes, trust.escaped)
        direct = l.neighbors.nearest_owners(
            index, [ids[i]], nodes, np.full((1, 512), 4.0)
        )
        eq(dist[i], direct["Distance2"][0])
        eq(
            label[i],
            c.d.visible(v.beam_outcomes(index.classes[direct["Row"][0]])),
        )
    screen = dict(
        ids=ids,
        mask=index.mask_code,
        area=image.pixel_solid_angle.ravel()[ids],
        E=selected,
        label=label,
        dist=dist,
        d1=d1,
        w=w,
        nodes=nodes,
        C=flag(label, d1),
    )
    return beams, screen, E, keys


def placement(keys, z, weights, distance, prefix, k):
    best = distance.copy()
    for key in prefix:
        np.minimum(best, r.squared_distances(z, np.array(key) / 6.0), out=best)
    excluded = set(map(tuple, prefix))
    available = (
        keys[[tuple(x) not in excluded for x in keys]] if len(keys) else keys
    )
    order, gains = b.greedy(available, z, weights, best, k)
    return order, gains, len(available)


def plan(angle, protocol):
    beams, p, E, old = inputs(angle)
    positive = p["C"].any(1)
    ids = p["ids"][positive]
    pool = r.candidate_pool(ids, b.SIZE)
    for size in r.SCORING_QUADRATURES:
        x = c.grid(*size, 0)[0]
        assert np.max(abs(x - np.rint(x * 6) / 6), axis=1).min() > 1.0e-11
    saved, off = r.existing_lattice_keys(beams.arrays, b.SIZE)
    eq(off, 0)
    used = c.cKDTree(saved).query(pool)[0] == 0
    keys = pool[~used]
    z = r.node_positions(p["ids"], p["nodes"], b.SIZE)[p["C"]]
    weights = np.broadcast_to(p["w"], p["C"].shape)[p["C"]]
    dist = p["dist"][p["C"]]
    print(
        angle,
        len(ids),
        "overlap",
        (positive & p["E"]).sum(),
        "flags",
        len(z),
        "mass",
        weights.sum(),
        "pool",
        len(pool),
        "available",
        len(keys),
        flush=True,
    )
    arms = {}
    for i, n in enumerate((0, 14, 33, 52, 66)):
        arms[NAMES[i]] = dict(order=E[:n], K=n, e=n)
    for name, (n, k) in zip(NAMES[5:], SPLITS):
        order, gains, count = placement(keys, z, weights, dist, E[:n], k)
        full = E[:n] + order
        eq(len(set(map(tuple, full))), len(full))
        arms[name] = dict(
            order=full,
            K=len(full),
            e=n,
            gains=gains,
            available=count,
            requested=k,
            saturated=len(order) < k,
            omitted=[q for q in order if q in E[n:]],
        )
        print(
            name,
            count,
            len(order),
            "omitted",
            len(arms[name]["omitted"]),
            flush=True,
        )
    union = r.canonical_keys(
        [q for arm in arms.values() for q in arm["order"]]
    ).tolist()
    missing = [q for q in union if q not in old]
    eq(all(q in old for q in E), True)
    if len(missing) > 179:
        raise ValueError("Tangent ceiling")
    path = ROOT / f"screen{angle}.npz"
    with path.open("xb") as f:
        np.savez(f, **p)
    print(
        angle,
        "union",
        len(union),
        "new",
        len(missing),
        "cache",
        len(union) - len(missing),
        flush=True,
    )
    return b.seal(
        ROOT / f"plan{angle}.json",
        dict(
            protocol=protocol["digest"],
            angle=angle,
            screen=sha(path),
            cacheKey=b.key(beams.metadata),
            arms=arms,
            old=old,
            union=union,
            missing=missing,
            ids=identities(missing, beams),
            pool=len(pool),
            baseExcluded=int(used.sum()),
            gridExcluded=0,
            positive=len(ids),
            overlap=(positive & p["E"]).sum(),
            flags=len(z),
            mass=weights.sum(),
            unknown=(p["label"] < 0).sum(),
            absent=(~np.isfinite(p["d1"])).sum(),
            conflicts=0,
        ),
    )


def freeze():
    protocol = b.seal(
        ROOT / "protocol.json",
        dict(
            version=1,
            source=sha(__file__),
            primary="60 deg E66 to E52+C14 32x64",
            splits=SPLITS,
            rule=(
                "known B capture and trusted B escape distance strictly below"
                " 1/3, positive mass"
            ),
            grid=[16, 32],
            stages=l.STAGES,
            seed=l.SEED,
            names=NAMES,
            pairs=PAIRS,
            decision=(
                "paired t7, intermediate sign, <=2 combined SE, 25% shift and"
                " half-width"
            ),
            caps=[179, 179, 524288, 0],
            diagnosis=b.read(a.ROOT / "geometry/lock.json")["digest"],
        ),
    )
    plans = [plan(i, protocol) for i in ANGLES]
    b.seal(ROOT / "plans.json", dict(plans=[x["digest"] for x in plans]))


def read(angle):
    m = b.read(ROOT / f"plan{angle}.json")
    eq(b.read(ROOT / "plans.json")["plans"][ANGLES.index(angle)], m["digest"])
    eq(m["protocol"], b.read(ROOT / "protocol.json")["digest"])
    eq(m["angle"], angle)
    file = ROOT / f"screen{angle}.npz"
    eq(sha(file), m["screen"])
    return m, dict(np.load(file))


def archived(angle):
    if angle == 60:
        return b.study(*b.checked())
    return c.phase.load()[3]


def check_cost(m):
    if m["arms"]["E52+C14"]["K"] != 66 or len(m["ids"]) > 179:
        raise ValueError("Infeasible or over budget")
    eq(m["missing"], [x for x in m["union"] if x not in m["old"]])
    eq(len(m["ids"]), len(m["missing"]))


def preflight():
    rows = []
    for angle in ANGLES:
        m, p = read(angle)
        check_cost(m)
        beam = baseline(angle)
        eq(b.key(beam.metadata), m["cacheKey"])
        eq(identities(m["missing"], beam), m["ids"])
        old = archived(angle)
        eq(len(old.available), len(m["old"]))
        for i, row in enumerate(identities(m["old"], beam)):
            eq(
                row,
                np.hstack(
                    [
                        old.arrays[k][old.launch_rows[i]]
                        for k in ("RayIndex", "SampleId", "PixelOffset")
                    ]
                ),
            )
        # Only coordinates enter placement. Repeat without any cached labels.
        positive = p["C"].any(1)
        pool = r.candidate_pool(p["ids"][positive], b.SIZE)
        saved, _ = r.existing_lattice_keys(beam.arrays, b.SIZE)
        keys = pool[c.cKDTree(saved).query(pool)[0] != 0]
        z = r.node_positions(p["ids"], p["nodes"], b.SIZE)[p["C"]]
        for name, (n, k) in zip(NAMES[5:], SPLITS):
            entry = m["arms"][name]
            prefix = m["arms"]["E66"]["order"][:n]
            order, gains, count = placement(
                keys,
                z,
                np.broadcast_to(p["w"], p["C"].shape)[p["C"]],
                p["dist"][p["C"]],
                prefix,
                k,
            )
            eq(entry["order"], prefix + order)
            eq(entry["gains"], gains)
        eq(p["C"], flag(p["label"], p["d1"]))
    a.audit(a.ROOT / "results")
    print(a.localized())
    for stage in a.STAGES:
        g = a.load_geometry(stage)
        truth, _ = a.references(stage, g)
        eq(truth, np.load(a.ROOT / f"results/{stage}.npy"))
        x, _, _, y, _ = g["labels"]
        survey = stage.startswith("60")
        d = a.Design(g, b.read(b.ROOT / "sample.json") if survey else None)

        def stat(mask):
            return d.measure(mask.mean(-1), d.n)

        z = (x == 0) & (y == 0) & (truth == 1)
        hit = flag(x, g["dist"][1])
        det = stat(hit & z)
        for key, value in dict(
            Z0=stat(z),
            J1=stat((x == 1) & (y == 0) & (truth == 1)),
            fraction=stat(hit) / stat(x == 0),
            precision=det / stat(hit),
            recall=det / stat(z),
            detected=det,
        ).items():
            rows.append(dict(stage=stage, metric=key, **d.stats(value)))
    df = pd.DataFrame(rows)
    print(df.to_string(index=False))
    df.to_csv(ROOT / "fixed.csv", index=False, mode="x")
    b.seal(
        ROOT / "preflight.json",
        dict(
            plans=b.read(ROOT / "plans.json")["digest"],
            fixed=sha(ROOT / "fixed.csv"),
            source=sha(__file__),
        ),
    )


def guard():
    pre = b.read(ROOT / "preflight.json")
    eq(pre["plans"], b.read(ROOT / "plans.json")["digest"])
    eq(pre["fixed"], sha(ROOT / "fixed.csv"))
    for angle in ANGLES:
        check_cost(read(angle)[0])


def live(angle, beam):
    probe, tracer, ref = b.live(angle, dict(beam.metadata, EscapeRadius=np.nan))
    b.orientation(probe, angle)
    eq(b.key(probe), b.key(beam.metadata))
    return tracer, ref


def tangent_file(angle):
    return ROOT / f"tangent{angle}.h5"


def read_tangent(m):
    path = tangent_file(m["angle"])
    b.receipt(path, len(m["ids"]), m["digest"])
    attrs, arrays, meta = r.read_chunk(str(path))
    eq(attrs["Seal"], m["digest"])
    r.check_rows(arrays, meta, np.array(m["ids"]), m["cacheKey"])
    return arrays


def pending(path, resume):
    if path.exists():
        if not resume:
            raise ValueError("Explicit resume required")
        return False
    if path.with_suffix(".reserved").exists():
        raise ValueError("Uncertain attempts cannot be repeated")
    return True


def tangent(resume):
    guard()
    started = False
    for angle in ANGLES:
        m, p = read(angle)
        path = tangent_file(angle)
        ids = np.array(m["ids"])
        work = pending(path, resume)
        if work:
            if not started:
                b.rt.initialize(num_threads=6)
                eq(b.rt.num_threads(), 6)
                started = True
            tracer, _ = live(angle, baseline(angle))
            eq(b.key(tracer.metadata()), m["cacheKey"])
            b.reserve(path, len(ids), 179, m["digest"])
            t = time.monotonic()
            data, meta = tracer.trace(
                batch=r.STUDY_BATCH,
                ray_indices=ids[:, 0].astype(np.uint64),
                sample_ids=ids[:, 1].astype(np.uint64),
                pixel_offsets=np.ascontiguousarray(ids[:, 2:]),
            )
            eq(tracer.num_traced_samples, len(ids))
            r.check_rows(data, meta, ids, m["cacheKey"])
            r.write_chunk(
                str(path), data, meta, dict(Seal=m["digest"], Version=1)
            )
            b.publish(path, len(ids), t)
        arrays = read_tangent(m)
        print(
            angle,
            "attempts",
            len(ids) if work else 0,
            b.f.status_counts(arrays),
            "fields",
            list(arrays),
            flush=True,
        )


def frames(angle):
    m, p = read(angle)
    beam = baseline(angle)
    old = archived(angle)
    new = read_tangent(m)
    ids = identities(m["union"], beam)
    lookup = {
        (x, y): i
        for i, (x, y) in enumerate(zip(new["RayIndex"], new["SampleId"]))
    }
    rows = []
    for key, (x, y, *_) in zip(m["union"], ids):
        if key in m["old"]:
            rows.append((old.arrays, old.launch_rows[m["old"].index(key)]))
        else:
            rows.append((new, lookup[x, y]))
    arrays = {k: np.stack([data[k][i] for data, i in rows]) for k in new}
    eq(
        np.column_stack(
            [arrays[k] for k in ("RayIndex", "SampleId", "PixelOffset")]
        ),
        ids,
    )
    extra = r.StudyRows(arrays, old.metadata, {i: i for i in range(len(ids))})
    sets = [
        [m["union"].index(key) for key in m["arms"][name]["order"]]
        for name in NAMES
    ]
    fs = [r.union_frame(beam, extra, s, p["mask"]) for s in sets]
    for f, s in zip(fs, sets):
        eq(len(f.index.column), beam.num_rows + len(s))
    return p, fs, ids, sets


def needed(labels):
    return np.any(labels != labels[:, :1], axis=1) | (labels[:, 0] < 0)


def transitions(x, y, ref, base):
    d = l.signed(x, y, ref)
    d["captureGain"] = d["toSky"].astype(int) - d["falseCapture"]
    d["skyGain"] = d["toCapture"].astype(int) - d["falseSky"]
    d["original"] = d["toSky"] & (base == 0)
    d["induced"] = d["toSky"] & (base == 1)
    d["lostCorrection"] = d["newWrong"] & (base != ref) & (base >= 0)
    d["newRegression"] = d["newWrong"] & (base == ref)
    eq(d["gain"], d["captureGain"] + d["skyGain"])
    return d


def chunks(unique, fp, cap=524288):
    parts = []
    for i, start in enumerate(range(0, len(unique), 512)):
        x = unique[start : start + 512]
        parts.append(
            dict(id=i, start=start, count=len(x), digest=v.launch_digest(x, fp))
        )
    c.enforce(parts, cap)
    return parts


class Search:
    def __init__(self, fs, ids, sets):
        self.fs = fs
        rows = fs[0].index.rows
        self.first = len(rows["RayIndex"])
        allrows = np.vstack(
            [
                np.column_stack(
                    [rows[k] for k in ("RayIndex", "SampleId", "PixelOffset")]
                ),
                ids,
            ]
        )
        self.keys = allrows[:, :2].astype(int)
        self.off = allrows[:, 2:]
        self.xy = b.h.positions(self.keys[:, 0])
        positions = self.xy + self.off
        eq(len(np.unique(positions, axis=0)), len(positions))
        eq(len(np.unique(self.keys, axis=0)), len(positions))
        self.tree = c.cKDTree(positions[: self.first])
        self.near = c.cKDTree(positions[self.first :])
        self.enabled = [
            np.array([i for i, s in enumerate(sets) if j in s])
            for j in range(len(ids))
        ]
        self.label = np.full(len(allrows), -2, np.int8)
        self.index = []
        lookup = {tuple(key): i for i, key in enumerate(self.keys)}
        for f, s in zip(fs, sets):
            rows = f.index.rows
            ix = np.array(
                [lookup[key] for key in zip(rows["RayIndex"], rows["SampleId"])]
            )
            eq(sorted(ix[ix >= self.first] - self.first), sorted(s))
            self.index.append(ix)
            lab = c.d.visible(v.beam_outcomes(f.index.classes))
            lab[(f.central == v.SKY) & ~f.central_flagged] = 1
            lab[f.central_flagged] = -1
            seen = self.label[ix] != -2
            eq(self.label[ix[seen]], lab[seen])
            self.label[ix] = lab
        eq((self.label == -2).any(), False)
        centers = allrows[: self.first][allrows[: self.first, 1] == 0]
        eq(np.sort(centers[:, 0]), np.arange(12288))
        eq(centers[:, 2:], 0)
        self.priority = (
            self.keys[:, 0] * (self.keys[:, 1].max() + 1) + self.keys[:, 1]
        )

    def owners(self, parent, x):
        center = np.array([parent % 128, parent // 128])
        ds, idx = self.tree.query(x + center, k=2)
        win = idx[:, 0].copy()
        rank = self.priority + (self.keys[:, 0] != parent) * (
            self.priority.max() + 1
        )
        for i in np.flatnonzero(ds[:, 1] - ds[:, 0] < 1.0e-10):
            ids = self.tree.query_ball_point(x[i] + center, ds[i, 0] + 2.0e-10)
            delta = (x[i] - self.off[ids]) + (center - self.xy[ids])
            win[i] = ids[np.lexsort((rank[ids], (delta**2).sum(1)))[0]]
        ds = (((x - self.off[win]) + (center - self.xy[win])) ** 2).sum(1)
        owner = np.tile(win, (len(NAMES), 1)).astype(np.int32)
        cur = np.tile(ds, (len(NAMES), 1))
        for j in self.near.query_ball_point(center, 4 + 1.0e-10):
            row = self.first + j
            dd = (((x - self.off[row]) + (center - self.xy[row])) ** 2).sum(1)
            ids = np.flatnonzero(dd <= ds)
            if len(ids):
                for k in self.enabled[j]:
                    take = ids[
                        l.outranks(
                            dd[ids], cur[k, ids], rank[row], rank[owner[k, ids]]
                        )
                    ]
                    owner[k, take] = row
                    cur[k, take] = dd[take]
        return owner.T

    def oracle(self, parent, x, y):
        for i, f in enumerate(self.fs):
            direct = l.neighbors.nearest_owners(
                f.index, [parent], x, np.full((1, len(x)), 4.0)
            )
            eq(direct["CoincidentVisibilityConflict"].any(), False)
            eq(self.index[i][direct["Row"][0]], y[:, i])


def screen():
    guard()
    p, fs, ids, sets = frames(60)
    search = Search(fs, ids, sets)
    centers = b.h.positions(p["ids"])
    active = l.eligible(search.near.query(centers)[0]) | (
        not np.all(search.label[: search.first] >= 0)
    )
    checks = set()
    for region in (
        active,
        ~active,
        p["C"].any(1),
        p["E"],
        (centers == 0).any(1),
        active & ~p["E"],
    ):
        pool = p["ids"][region]
        checks.update(pool[np.linspace(0, len(pool) - 1, 4, dtype=int)])
    rows = []
    for n in l.STAGES:
        t = time.monotonic()
        records = []
        for i, parent in enumerate(p["ids"]):
            if not active[i] and parent not in checks:
                continue
            x = np.concatenate([l.sample(n, j, parent) for j in range(8)])
            owner = search.owners(parent, x)
            if parent in checks:
                ix = np.linspace(0, len(x) - 1, 128, dtype=int)
                search.oracle(parent, x[ix], owner[ix])
            labels = search.label[owner]
            keep = np.flatnonzero(needed(labels))
            if not active[i]:
                eq(len(keep), 0)
            if len(keep):
                records.append(
                    (
                        c.phase.launches([parent], x[keep]),
                        keep,
                        labels[keep],
                        owner[keep],
                    )
                )
        launch, index, labels, owner = map(np.concatenate, zip(*records))
        path = ROOT / f"stage{n}.npz"
        with path.open("xb") as stream:
            np.savez(
                stream,
                launch=launch,
                index=index,
                labels=labels,
                owner=owner,
                keys=search.keys,
                active=active,
                first=search.first,
            )
        rows.append(
            dict(
                n=n,
                logical=12260 * 16 * n * n,
                count=len(launch),
                changes=(labels != labels[:, :1]).sum(0),
                unknown=(labels < 0).sum(),
                sha=sha(path),
                seconds=time.monotonic() - t,
            )
        )
        print(rows[-1], v._peak_memory(), flush=True)
    eq(sum(x["logical"] for x in rows), 263639040)
    b.seal(
        ROOT / "geometry.json",
        dict(
            plans=b.read(ROOT / "plans.json")["digest"],
            tangent=sha(tangent_file(60)),
            rows=rows,
            active=active.sum(),
            checks=sorted(checks),
            source=sha(__file__),
        ),
    )


def stages():
    g = b.read(ROOT / "geometry.json")
    eq(g["plans"], b.read(ROOT / "plans.json")["digest"])
    eq(g["tangent"], sha(tangent_file(60)))
    for row in g["rows"]:
        n = row["n"]
        path = ROOT / f"stage{n}.npz"
        eq(sha(path), row["sha"])
        yield n, dict(np.load(path))


def cache(fp):
    m = b.read(l.ROOT / "manifest.json")
    eq(m["fingerprint"], fp)
    return v.read_reference_files(
        l.cache_files() + [str(l.path_for(ch)) for ch in m["chunks"]], fp
    )


def request():
    guard()
    unique, index = l.dedup(np.concatenate([s["launch"] for _, s in stages()]))
    key = v.ray_key(read(60)[0]["cacheKey"])
    fp = v._sha256(key)
    found, _ = cache(fp).get(unique)
    start = 0
    for n, s in stages():
        end = start + len(s["launch"])
        print(
            n,
            "requests",
            end - start,
            "hits",
            found[index[start:end]].sum(),
            "missing",
            (~found[index[start:end]]).sum(),
        )
        start = end
    print(
        "unique",
        len(unique),
        "duplicates",
        len(index) - len(unique),
        "missing",
        (~found).sum(),
    )
    parts = chunks(unique[~found], fp)
    path = ROOT / "request.npz"
    with path.open("xb") as stream:
        np.savez(stream, unique=unique, hit=found, occurrence=index)
    b.seal(
        ROOT / "manifest.json",
        dict(
            rayKey=key,
            fingerprint=fp,
            geometry=b.read(ROOT / "geometry.json")["digest"],
            request=sha(path),
            hits=found.sum(),
            count=len(unique),
            cap=(~found).sum(),
            chunks=parts,
            source=sha(__file__),
        ),
    )


def checked():
    guard()
    m = b.read(ROOT / "manifest.json")
    eq(m["geometry"], b.read(ROOT / "geometry.json")["digest"])
    eq(m["request"], sha(ROOT / "request.npz"))
    eq(m["rayKey"], v.ray_key(read(60)[0]["cacheKey"]))
    eq(m["fingerprint"], v._sha256(m["rayKey"]))
    req = dict(np.load(ROOT / "request.npz"))
    x = req["unique"]
    eq(x[req["occurrence"]], np.concatenate([s["launch"] for _, s in stages()]))
    eq(v.unique_launches(x), x)
    hit, data = cache(m["fingerprint"]).get(x)
    eq(hit, req["hit"])
    missing = x[~hit]
    eq(len(missing), m["cap"])
    eq(chunks(missing, m["fingerprint"]), m["chunks"])
    return m, req, missing, data


def rayfile(ch):
    return ROOT / ("ordinary_%04d.h5" % ch["id"])


def ordinary(resume):
    m, req, missing, _ = checked()
    tracers = []

    def factory():
        if not tracers:
            b.rt.initialize(num_threads=6)
            eq(b.rt.num_threads(), 6)
            tracers.append(live(60, baseline(60))[1])
        return tracers[0]

    for ch in m["chunks"]:
        path = rayfile(ch)
        if not pending(path, resume):
            b.receipt(path, ch["count"], m["digest"])
            l.validate(
                path, m, ch, missing[ch["start"] : ch["start"] + ch["count"]]
            )
    count = 0
    start = time.monotonic()
    for ch in m["chunks"]:
        path = rayfile(ch)
        t = time.monotonic()
        added = l.run(
            path,
            m,
            ch,
            missing[ch["start"] : ch["start"] + ch["count"]],
            factory,
        )
        if added:
            b.publish(path, added, t)
        count += added
    eq(count, sum(t.num_rays for t in tracers))
    print(
        "new",
        count,
        "reused",
        len(missing) - count,
        "seconds",
        time.monotonic() - start,
        v._peak_memory(),
    )


def secondary(angle, out):
    p, fs, ids, sets = frames(angle)
    methods = [c.Search(f) for f in fs]
    s = b.read(
        b.ROOT / "sample.json" if angle == 60 else c.ROOT / "protocol.json"
    )
    parents = np.array(s["parents"])
    area = p["area"][np.searchsorted(p["ids"], parents)]
    banks = np.empty((2, 8, len(parents), 10, 4, 3))
    archive = np.load(
        b.ROOT / "results/flux.npz" if angle == 60 else c.ROOT / "offline.npz"
    )
    eq(archive["parents"], parents)
    original = archive["banks"]
    eidx = list(archive["methods"]).index("E66") if angle == 60 else 6
    active = []
    for i, parent in enumerate(parents):
        near = (
            np.linalg.norm(
                b.h.positions(ids[:, 0].astype(int))
                + ids[:, 2:]
                - b.h.positions(np.array([parent])),
                axis=1,
            )
            <= 4 + 1.0e-10
        )
        use = [near[rows].any() for rows in sets]
        active.append(use)
        for purpose in range(2):
            for j in range(8):
                values = banks[purpose, j, i]
                values[:] = original[purpose, j, i, 0]
                if any(use):
                    x = (
                        b.points(purpose + 1, j, parent)
                        if angle == 60
                        else c.sample(c.STREAMS[purpose], 64, j, parent)
                    )
                    base = methods[0].evaluate(parent, x)
                    close(
                        values[0],
                        area[i] * base["values"].mean(0),
                        rtol=1.0e-11,
                        atol=1.0e-18,
                    )
                    for k in np.flatnonzero(use):
                        y = methods[k].evaluate(parent, x, base)
                        values[k] = area[i] * y["values"].mean(0)
                close(
                    values[4],
                    original[purpose, j, i, eidx],
                    rtol=1.0e-11,
                    atol=1.0e-18,
                )
        if i % 20 == 0:
            print("banks", angle, i, v._peak_memory(), flush=True)
    np.save(out / f"banks{angle}.npy", banks)
    for n in ((16,) if angle == 60 else l.STAGES):
        stage = f"{angle}_{n}"
        g = a.load_geometry(stage)
        eq(g["ids"], parents)
        design = a.Design(g, s if angle == 60 else None)
        shape = (10, len(parents), 8, 2 * n * n)
        lab = np.empty(shape, np.int8)
        angles = np.empty(shape)
        closer = np.zeros(shape, bool)
        Q = np.empty(banks.shape[1:])
        R = np.empty_like(Q[:, :, :1])
        truth = np.load(a.ROOT / f"results/{stage}.npy")
        for ch in s["chunks"]:
            if ch.get("n", 16) != n:
                continue
            parent, j = ch["parent"], ch["j"]
            i = s["parents"].index(parent)
            data = (
                b.valid_reference(s, ch)
                if angle == 60
                else c.phase.validate(
                    c.phase.path(c.ROOT, ch), c.ticket(s, ch), ch
                )
            )
            x = data["Launches"][:, 1:]
            eq(x, g["xy"][i, j])
            code = v.reference_outcomes(data, conservative=True)
            eq(c.d.visible(code), truth[i, j])
            R[j, i, 0] = area[i] * c.intensity(code, data["SkyDirection"]).mean(
                0
            )
            base = methods[0].evaluate(parent, x)
            for k, search in enumerate(methods):
                y = search.evaluate(parent, x, base) if active[i][k] else base
                lab[k, i, j] = c.d.visible(y["code"])
                Q[j, i, k] = area[i] * y["values"].mean(0)
                angles[k, i, j] = c.angle(y, code, data["SkyDirection"])
                closer[k, i, j] = c.d.distance_change(
                    np.sqrt(base["dist"]), np.sqrt(y["dist"])
                )[1]
        eq(lab[[0, 3, 4]], g["labels"][[0, 2, 3]])
        old = (
            archive
            if angle == 60
            else np.load(c.ROOT / f"results/paired{n}.npz")
        )
        close(
            Q[:, :, [0, 4]], old["Q"][:, :, [0, eidx]], atol=1e-18, rtol=1.0e-11
        )
        close(R, old["R"], atol=1e-18, rtol=1.0e-11)
        direct, cv, control = c.gains(*banks, Q, R)
        np.savez(
            out / (stage + ".npz"),
            labels=lab,
            Q=Q,
            R=R,
            direct=direct,
            cv=cv,
            angles=angles,
            closer=closer,
        )
        rows = []

        def mean(y):
            return design.measure(y.mean(-1), design.n)

        def add(key, value, other="", sky="", p95=np.nan):
            rows.append(
                dict(
                    stage=stage,
                    method=NAMES[k],
                    metric=key,
                    other=other,
                    sky=sky,
                    total=value.value * design.n,
                    p95=p95,
                    **design.stats(value),
                )
            )

        x = lab[0]
        persistent = (x == 0) & (lab[4] == 0) & (truth == 1)
        marked = persistent & flag(x, g["dist"][1])
        joint = np.isfinite(angles).all(0)
        for k, y in enumerate(lab):
            known = np.isfinite(angles[k])
            alpha = angles[k][joint]
            weights = np.broadcast_to(design.w[:, :, None], joint.shape)[joint]
            sq = mean(np.where(joint, angles[k] ** 2, 0))
            rms = sq / mean(joint)
            root = np.sqrt(rms.value)
            add(
                "RMS",
                a.Estimate(root, rms.linear / (2 * root)),
                p95=v.weighted_quantile(alpha, weights, 0.95),
            )
            for key, z in dict(
                loss=y != truth,
                falseCapture=(y == 0) & (truth == 1),
                falseSky=(y == 1) & (truth == 0),
                persistent=(x == 0) & (y == 0) & (truth == 1),
                flaggedRecovered=marked & (y == 1),
                common=joint,
                own=known,
                gained=known & ~np.isfinite(angles[0]),
                lost=~known & np.isfinite(angles[0]),
                closerWorse=closer[k] & (angles[k] > angles[0]),
            ).items():
                add(key, mean(z))
            add("squared", sq)
            add("flagFraction", mean(marked & (y == 1)) / mean(marked))
            for side in (0, 1):
                wrong = (x == side) & (x != truth)
                add(
                    "correct" + str(side),
                    mean(wrong & (y == truth)) / mean(wrong),
                )
            for other in (0, 4):
                add(
                    "gain",
                    mean((lab[other] != truth).astype(int) - (y != truth)),
                    NAMES[other],
                )
                for metric, array in (("fluxCV", cv), ("fluxDirect", direct)):
                    for h, sky in enumerate(c.SKIES):
                        gain = array[:, :, k, h] - array[:, :, other, h]
                        add(
                            metric,
                            design.measure(gain.T, design.n),
                            NAMES[other],
                            sky,
                        )
        pd.DataFrame(rows).to_csv(out / (stage + ".csv"), index=False)
        print(stage, "finished", v._peak_memory(), flush=True)


def reference(out):
    m, req, missing, data = checked()
    hit = req["hit"]
    outcomes = np.empty(len(hit), int)
    outcomes[hit] = v.reference_outcomes(
        {k: x[hit] for k, x in data.items()}, conservative=True
    )
    parts = []
    ledger = []
    for ch in m["chunks"]:
        path = rayfile(ch)
        b.receipt(path, ch["count"], m["digest"])
        x = missing[ch["start"] : ch["start"] + ch["count"]]
        data = l.validate(path, m, ch, x)
        code = v.reference_outcomes(data, conservative=True)
        parts.append(code)
        ledger.append(
            dict(
                **ch,
                sha=sha(path),
                sky=(code == v.SKY).sum(),
                capture=(code == v.CAPTURED_OUTCOME).sum(),
                unknown=(c.d.visible(code) < 0).sum(),
                failed=(data["RayStatus"] == v.FAILED).sum(),
                seconds=b.read(path.with_suffix(".receipt"))["seconds"],
            )
        )
    outcomes[~hit] = np.concatenate(parts)
    pd.DataFrame(ledger).to_csv(out / "ledger.csv", index=False)
    outcomes = outcomes[req["occurrence"]]
    np.save(out / "outcomes.npy", outcomes)
    return c.d.visible(outcomes)


def domains(p):
    E = p["E"]
    C = p["C"].any(1)
    reg = a.regions(p["ids"], p["ids"][C | E])
    return dict(
        all=np.ones(len(E), bool),
        E=E,
        C=C,
        both=C & E,
        Conly=C & ~E,
        Eonly=E & ~C,
        neither=~(C | E),
        neighbor=reg == 2,
        other=reg == 3,
    )


def analyze(out):
    out.mkdir()
    truth = reference(out)
    p = read(60)[1]
    ids = p["ids"]
    groups = domains(p)
    result, draws, regions, winners = [], [], [], []
    estimates = {}
    start = 0
    for n, s in stages():
        labels = s["labels"]
        ref = truth[start : start + len(labels)]
        start += len(labels)
        q = 2 * n * n
        den = q * len(ids)
        parent = np.searchsorted(ids, s["launch"][:, 0])
        eq(ids[parent], s["launch"][:, 0])
        draw = s["index"] // q
        parent_table = pd.DataFrame(
            dict(parent=ids, active=s["active"], **groups)
        )
        totals = {}
        for i, k in PAIRS:
            pair = NAMES[i] + " to " + NAMES[k]
            d = transitions(labels[:, i], labels[:, k], ref, labels[:, 0])
            totals[i, k] = d["gain"]
            counts = {
                key: np.bincount(draw, weights=y, minlength=8).astype(int)
                for key, y in d.items()
            }
            for j in range(8):
                draws.append(
                    dict(
                        n=n,
                        pair=pair,
                        j=j,
                        **{key: y[j] for key, y in counts.items()},
                        perMillion=counts["gain"][j] * 1e6 / den,
                    )
                )
            estimate = l.summary(
                *(counts[key] / den for key in ("gain", "low", "high"))
            )
            estimates[n, i, k] = estimate
            per = np.bincount(
                parent, weights=d["gain"], minlength=len(ids)
            ).astype(int)
            parent_table[pair] = per
            parent_table[pair + " flips"] = np.bincount(
                parent, weights=d["changed"], minlength=len(ids)
            ).astype(int)
            result.append(
                dict(
                    n=n,
                    pair=pair,
                    **estimate,
                    **{key: y.sum() for key, y in counts.items()},
                    perMillion=1.0e6 * estimate["mean"],
                    total=estimate["mean"] * len(ids),
                    better=(per > 0).sum(),
                    worse=(per < 0).sum(),
                    zero=(per == 0).sum(),
                )
            )
            for key, group in groups.items():
                take = group[parent]
                values = {name: y[take].sum() for name, y in d.items()}
                regions.append(
                    dict(
                        n=n,
                        pair=pair,
                        domain=key,
                        N=group.sum(),
                        **values,
                        perMillion=1e6 * values["gain"] / (den * 8),
                    )
                )
            eq(
                sum(
                    per[groups[key]].sum()
                    for key in ("both", "Conly", "Eonly", "neither")
                ),
                d["gain"].sum(),
            )
            changed = d["changed"]
            keys = s["owner"][changed][:, [i, k]]
            pairs = np.where(keys >= s["first"], keys - s["first"], -1)
            unique, inv = np.unique(pairs, axis=0, return_inverse=True)
            gain = np.bincount(inv, weights=d["gain"][changed]).astype(int)
            eq(gain.sum(), d["gain"].sum())
            for (left, right), cnt, value in zip(
                unique, np.bincount(inv), gain
            ):
                winners.append(
                    dict(
                        n=n,
                        pair=pair,
                        left=left,
                        right=right,
                        count=cnt,
                        gain=value,
                    )
                )
        for k, i in enumerate(START, 5):
            if i != 4:
                eq(totals[4, k], totals[i, k] - totals[i, 4])
        if n == 32:
            eq(totals[0, 4].sum(), 9923)
        parent_table.to_csv(out / f"parents{n}.csv", index=False)
    eq(start, len(truth))
    decisions = [
        dict(
            pair=NAMES[i] + " to " + NAMES[k],
            **l.decision(estimates[32, i, k], estimates[16, i, k]),
        )
        for i, k in PAIRS
    ]
    for key, rows in dict(
        estimates=result,
        draws=draws,
        domains=regions,
        winners=winners,
        decisions=decisions,
    ).items():
        pd.DataFrame(rows).to_csv(out / (key + ".csv"), index=False)
    print([x for x in decisions if x["pair"] == "E66 to E52+C14"])
    b.seal(
        out / "lock.json",
        dict(
            manifest=b.read(ROOT / "manifest.json")["digest"],
            files={x.name: sha(x) for x in sorted(out.iterdir())},
        ),
    )


def verify(out):
    result = ROOT / "results"
    lock = b.read(result / "lock.json")
    eq(lock["manifest"], b.read(ROOT / "manifest.json")["digest"])
    for name, value in lock["files"].items():
        eq(sha(result / name), value)
    out.mkdir()
    truth = reference(out)
    eq(
        len(list(ROOT.glob("*.reserved"))),
        2 + len(b.read(ROOT / "manifest.json")["chunks"]),
    )
    eq(list(ROOT.glob("*.partial")), [])
    for name in ("ledger.csv", "outcomes.npy"):
        eq(sha(out / name), sha(result / name))
    launches = []
    support = []
    for angle in ANGLES:
        m, p = read(angle)
        search = Search(*frames(angle)[1:])
        for j, key in enumerate(m["union"]):
            row = search.first + j
            ray, sid = search.keys[row]
            ranks = {
                name: arm["order"].index(key) + 1 if key in arm["order"] else 0
                for name, arm in m["arms"].items()
            }
            launches.append(
                dict(
                    angle=angle,
                    union=j,
                    i=key[0],
                    j=key[1],
                    ray=ray,
                    sid=sid,
                    sky=search.label[row],
                    cached=key in m["old"],
                    **ranks,
                )
            )
        for n in ((16,) if angle == 60 else l.STAGES):
            stage = f"{angle}_{n}"
            g = a.load_geometry(stage)
            s = np.load(ROOT / f"complete{angle}/{stage}.npz")
            labels = s["labels"]
            ref = np.load(a.ROOT / f"results/{stage}.npy")
            for i, parent in enumerate(g["ids"]):
                x = g["xy"][i].reshape(-1, 2)
                eq(
                    search.label[search.owners(parent, x)].T,
                    labels[:, i].reshape(10, -1),
                )
            design = a.Design(
                g, b.read(b.ROOT / "sample.json") if angle == 60 else None
            )
            banks = np.load(ROOT / f"complete{angle}/banks{angle}.npy")
            direct, cv, _ = c.gains(*banks, s["Q"], s["R"])
            eq(direct, s["direct"])
            eq(cv, s["cv"])
            z = (
                (labels[0] == 0)
                & (labels[4] == 0)
                & (ref == 1)
                & flag(labels[0], g["dist"][1])
            )
            for i, k in PAIRS:
                diff = (labels[i] != ref).astype(int) - (labels[k] != ref)
                value = design.measure(diff.mean(-1), design.n)
                units = g["ids"] // 2 if angle == 60 else g["ids"]
                support.append(
                    dict(
                        stage=stage,
                        pair=NAMES[i] + " to " + NAMES[k],
                        **design.stats(value),
                        total=value.value * design.n,
                        changed=(diff != 0).sum(),
                        units=len(
                            np.unique(units[np.any(diff != 0, axis=(1, 2))])
                        ),
                        flaggedUnits=len(np.unique(units[z.any((1, 2))])),
                        recoveredUnits=len(
                            np.unique(units[(z & (labels[k] == 1)).any((1, 2))])
                        ),
                    )
                )
    pd.DataFrame(launches).to_csv(out / "launches.csv", index=False)
    pd.DataFrame(support).to_csv(out / "complete.csv", index=False)
    p, fs, ids, sets = frames(60)
    search = Search(fs, ids, sets)
    saved = pd.read_csv(result / "draws.csv")
    start = 0
    for n, s in stages():
        expected = l.eligible(search.near.query(b.h.positions(p["ids"]))[0])
        eq(expected, s["active"])
        index = 0
        for parent in p["ids"][expected]:
            x = np.concatenate([l.sample(n, j, parent) for j in range(8)])
            owner = search.owners(parent, x)
            labels = search.label[owner]
            keep = np.flatnonzero(
                np.any(labels[:, 1:] != labels[:, :1], axis=1)
            )
            if not len(keep):
                continue
            sub = slice(index, index + len(keep))
            eq(s["launch"][sub], c.phase.launches([parent], x[keep]))
            eq(s["index"][sub], keep)
            eq(s["owner"][sub], owner[keep])
            eq(s["labels"][sub], labels[keep])
            search.oracle(parent, x[keep], owner[keep])
            index += len(keep)
        eq(index, len(s["launch"]))
        ref = truth[start : start + index]
        start += index
        for i, k in PAIRS:
            left, right = s["labels"][:, [i, k]].T
            gain = abs(left - ref) - abs(right - ref)
            row = saved[
                (saved.n == n) & (saved.pair == NAMES[i] + " to " + NAMES[k])
            ]
            eq(
                row.gain.to_numpy(),
                [gain[s["index"] // (2 * n * n) == j].sum() for j in range(8)],
            )
        print(
            "direct ownership and absolute loss recount passed",
            n,
            index,
            v._peak_memory(),
            flush=True,
        )
    eq(start, len(truth))


def figures():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import SymLogNorm

    out = ROOT / "figures"
    out.mkdir()
    result = ROOT / "results"
    estimates = pd.read_csv(result / "estimates.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    for n, color in zip(l.STAGES, ["#8391a1", "#b05526", "#006857"]):
        rows = estimates[estimates.n == n].set_index("pair")
        for ax, arm, x in [
            (axes[0], NAMES[1:5], [14, 33, 52, 66]),
            (axes[1], NAMES[4:9], [0, 14, 33, 52, 66]),
        ]:
            values = rows.loc[["B to " + name for name in arm]]
            ax.errorbar(
                x,
                values.perMillion,
                yerr=(values.hi - values["mean"]) * 1.0e6,
                label=f"{n} × {2*n}",
                color=color,
                marker="o",
                capsize=3,
            )
            ax.set_xticks(x)
    for ax, title, xlabel in zip(
        axes,
        ["Frozen E prefixes", "Equal cost · 66 launches"],
        ["E launches", "C launches replacing E"],
    ):
        ax.set(
            title=title,
            xlabel=xlabel,
            ylabel="Mismatch removed vs B per million",
        )
        ax.grid(alpha=0.2)
        ax.legend(frameon=False)
    fig.savefig(out / "gains.png", dpi=165)
    plt.close(fig)
    parents = pd.read_csv(result / "parents32.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    for ax, name in zip(axes, NAMES[5:7]):
        values = np.full(12288, np.nan)
        values[parents.parent] = parents["E66 to " + name] / 16384 * 1e6
        cmap = plt.get_cmap("RdBu").copy()
        cmap.set_bad("#4f5154")
        im = ax.imshow(
            values.reshape(96, 128),
            cmap=cmap,
            norm=SymLogNorm(61, vmin=-9000, vmax=9000),
            interpolation="nearest",
        )
        ax.set(
            title=name + " relative to E66", xlabel="Pixel x", ylabel="Pixel y"
        )
    fig.colorbar(im, ax=axes, label="Mismatch removed per million", shrink=0.75)
    fig.savefig(out / "maps.png", dpi=200)
    plt.close(fig)


def main(command):
    start = time.monotonic()
    if command == "tangent":
        tangent(False)
    elif command == "ordinary":
        ordinary(False)
    elif command == "resume-tangent":
        tangent(True)
    elif command == "resume-ordinary":
        ordinary(True)
    else:
        with c.d.offline():
            if command == "plan":
                freeze()
            elif command == "preflight":
                preflight()
            elif command == "screen":
                screen()
            elif command == "request":
                request()
            elif command == "resume":
                tangent(True)
                ordinary(True)
            elif command == "analyze":
                analyze(ROOT / "results")
            elif command in ("complete60", "complete90"):
                out = ROOT / command
                out.mkdir()
                secondary(int(command[-2:]), out)
            elif command == "audit":
                verify(ROOT / "audit")
            elif command == "figures":
                figures()
            else:
                raise ValueError(command)
    print(command, time.monotonic() - start, v._peak_memory())


if __name__ == "__main__":
    main(sys.argv[1])
