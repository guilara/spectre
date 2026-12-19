# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Opt-in P7A.3c localized binary validation of the frozen 60-degree frame."""

import itertools
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as equal
from scipy.spatial import cKDTree
from scipy.stats import t

from spectre.Visualization import BeamNeighbors as neighbors
from spectre.Visualization import BeamTransfer as b
from spectre.Visualization import BeamValidation as v

ROOT = Path("out/validation7a3c/run1")
OLD = b.ROOT
RESULT = OLD / "results"
N = 12260
J = 8
CAP = 524288
SEED = 7303603
STAGES = (8, 16, 32)
METHODS = ["B"] + [arm + str(k) for k in (26, 52, 66) for arm in "EMU"]
PAIRS = [(0, i) for i in range(1, 10)] + [(8, 7), (9, 7)]
LABELS = [METHODS[i] + "-" + METHODS[k] for i, k in PAIRS]
PRIMARY = "B-E66"
# Indices -1 are unknown. Store the three-dimensional truth table once.
BOUNDS = np.array(
    [b.h.bounds(*x) for x in itertools.product((0, 1, -1), repeat=3)],
    dtype=np.int8,
).reshape(3, 3, 3, 2)
NEEDS = np.any(BOUNDS[:, :, 0] != BOUNDS[:, :, 1], axis=-1)
sha = b.sha


def sample(n, j, parent):
    rng = np.random.Generator(
        np.random.PCG64DXSM([SEED, n, 2 * n, j, int(parent)])
    )
    x = rng.random((n, 2 * n, 2))
    return b.c.transform(
        (np.arange(n)[:, None] + x[..., 0]) / n,
        (np.arange(2 * n) + x[..., 1]) / (2 * n),
    ).reshape(-1, 2)


def bits(labels):
    result = np.zeros(len(labels), np.uint16)
    for flag, (i, k) in enumerate(PAIRS):
        result |= NEEDS[labels[:, i], labels[:, k]].astype(np.uint16) << flag
    return result


def eligible(d, d0=0.0):
    # Nonfinite bounds cannot justify a disk exclusion.
    return ~np.isfinite(d + d0) | (d <= 4 + d0 + 1.0e-10)


def outranks(distance, old, rank, old_rank):
    return (distance < old) | ((distance == old) & (rank < old_rank))


def archive():
    scene = b.scene()
    m = b.planned()
    s = b.read(OLD / "sample.json")
    equal(s["plan"], m["digest"])
    equal(s["rayKey"], v.ray_key(scene["cacheKey"]))
    equal(s["fingerprint"], v._sha256(s["rayKey"]))
    equal(scene["recipe"]["inclination"], 60.0)
    b.orientation(scene["metadata"], 60)
    p = b.pop()
    equal(len(p["parent"]), N)
    equal(p["parent"], np.flatnonzero(p["mask"] == 0))
    equal(len(p["mask"]), 12288)
    equal(m["costs"], [26, 52, 66])
    equal(len(m["keys"]), 194)
    return p, m, s


class Search:
    def __init__(self, p, m, s):
        beams = b.load_base()
        extra = b.study(m, s)
        equal(beams.num_rows, 16704)
        self.sets = b.prefixes(m)
        equal(list(self.sets), METHODS)
        self.frames = [
            b.r.union_frame(beams, extra, ids, p["mask"])
            for ids in self.sets.values()
        ]
        index = self.frames[0].index
        rows = index.rows
        base = np.column_stack(
            (rows["RayIndex"], rows["SampleId"], rows["PixelOffset"])
        )
        self.first = len(base)
        ids = np.concatenate([base, np.asarray(m["identities"])])
        self.keys = ids[:, :2].astype(np.int64)
        self.off = ids[:, 2:]
        self.centers = b.h.positions(self.keys[:, 0])
        xy = self.centers + self.off
        equal(len(np.unique(xy, axis=0)), len(ids))
        equal(len(np.unique(self.keys, axis=0)), len(ids))
        self.tree = cKDTree(xy[: self.first])
        self.positions = xy
        self.near = cKDTree(xy[self.first :])
        self.code = np.full(len(ids), -1, dtype=np.int16)
        lookup = {tuple(key): i for i, key in enumerate(self.keys)}
        for frame in self.frames:
            idx = frame.index
            order = np.array(
                [
                    lookup[key]
                    for key in zip(idx.rows["RayIndex"], idx.rows["SampleId"])
                ]
            )
            code = v.beam_outcomes(idx.classes)
            equal(frame.central_flagged.any(), False)
            established = self.code[order] >= 0
            equal(self.code[order][established], code[established])
            self.code[order] = code
        equal((self.code >= 0).all(), True)
        self.visible = b.c.d.visible(self.code).astype(np.int8)
        # Every node has its own central anchor as an admissible competitor.
        center = base[base[:, 1] == 0]
        equal(np.sort(center[:, 0]), b.h.IDS)
        equal(center[:, 2:], 0)
        self.all_known = (self.visible[: self.first] >= 0).all()
        self.priority = (
            self.keys[:, 0] * (1 + self.keys[:, 1].max()) + self.keys[:, 1]
        )
        self.span = self.priority.max() + 1
        self.additions = [
            (int(row) + self.first, i)
            for i, name in enumerate(METHODS[1:], 1)
            for row in self.sets[name][
                len(self.sets[METHODS[i - 3]]) if i > 3 else 0 :
            ]
        ]

    def nearby(self, parent):
        center = np.array([parent % 128, parent // 128])
        return set(
            self.first + i
            for i in self.near.query_ball_point(center, 4 + 1.0e-10)
        )

    def predict(self, parent, x):
        center = np.array([parent % 128, parent // 128])
        ds, idx = self.tree.query(x + center, k=2)
        winner = idx[:, 0].copy()
        rank = self.priority + (self.keys[:, 0] != parent) * self.span
        for i in np.flatnonzero(ds[:, 1] - ds[:, 0] < 1.0e-10):
            options = self.tree.query_ball_point(
                x[i] + center, ds[i, 0] + 2.0e-10
            )
            delta = (x[i] - self.off[options]) + (
                center - self.centers[options]
            )
            winner[i] = options[
                np.lexsort((rank[options], (delta**2).sum(1)))[0]
            ]
        delta = (x - self.off[winner]) + (center - self.centers[winner])
        best = (delta**2).sum(1)
        owners = np.empty((10, len(x)), np.int32)
        owners[0] = winner
        distances = [best.copy() for _ in range(3)]
        nearby = self.nearby(parent)
        for i in range(1, 10):
            owners[i] = owners[i - 3 if i > 3 else 0]
            current = distances[(i - 1) % 3]
            for row, level in self.additions:
                if level != i or row not in nearby:
                    continue
                delta = (x - self.off[row]) + (center - self.centers[row])
                d2 = np.sum(delta**2, axis=1)
                update = outranks(d2, current, rank[row], rank[owners[i]])
                current[update] = d2[update]
                owners[i, update] = row
        return owners.T

    def oracle(self, parent, x, owners):
        for i, frame in enumerate(self.frames):
            direct = neighbors.nearest_owners(
                frame.index, [parent], x, np.full((1, len(x)), 4.0)
            )
            row = direct["Row"][0]
            equal(direct["CoincidentVisibilityConflict"].any(), False)
            for k, field in enumerate(["RayIndex", "SampleId"]):
                equal(self.keys[owners[:, i], k], frame.index.rows[field][row])
            equal(
                self.code[owners[:, i]],
                v.beam_outcomes(frame.index.classes[row]),
            )


def protocol():
    p, m, s = archive()
    sources = {
        name: sha(OLD / name)
        for name in (
            "scene.json",
            "round.json",
            "population.json",
            "plan.json",
            "sample.json",
            "SHA256SUMS",
        )
    }
    return dict(
        version=1,
        source=sha(__file__),
        archive=sources,
        scene=b.scene()["digest"],
        population=m["population"],
        plan=m["digest"],
        sample=s["digest"],
        fingerprint=s["fingerprint"],
        rayKey=s["rayKey"],
        seed=SEED,
        stages=STAGES,
        draws=J,
        parents=N,
        methods=METHODS,
        contrasts=LABELS,
        primary=PRIMARY,
        cap=CAP,
        tangent=0,
        numpy=np.__version__,
        stream=(
            "PCG64DXSM [7303603,Nr,2*Nr,j,parent] radial-major, 2 jitters per"
            " cell, Gaussian inverse CDF, 1/(N*Q)"
        ),
        decision=(
            "fine t7 95% lower >0 and intermediate >0 or reverse, conservative"
            " bounds, replay and closure, veto persistent >2 combined SE shift."
            " Magnitude: nonzero fine, half-width and stage shift <=25%."
        ),
    )


def survey():
    p, m, s = archive()
    search = Search(p, m, s)
    owners = []
    launch = []
    for ch in s["chunks"]:
        x = b.points(0, ch["j"], ch["parent"])
        pred = search.predict(ch["parent"], x)
        search.oracle(ch["parent"], x, pred)
        owners.append(pred)
        launch.append(b.c.phase.launches([ch["parent"]], x))
        if ch["id"] % 128 == 0:
            print("direct replay", ch["id"], v._peak_memory(), flush=True)
    owners = np.concatenate(owners)
    labels = search.visible[owners]
    where = bits(labels)
    launch = np.concatenate(launch)
    digest = v.launch_digest(launch[where != 0], s["fingerprint"])
    equal(len(launch), 516096)
    equal(np.count_nonzero(where), 349)
    print("Predictions sealed", digest, flush=True)
    labels.setflags(write=False)
    refs = np.concatenate(
        [
            v.reference_outcomes(b.valid_reference(s, ch), conservative=True)
            for ch in s["chunks"]
        ]
    )
    truth = b.c.d.visible(refs)
    equal((truth >= 0).all(), True)
    equal((labels >= 0).all(), True)
    equal(bits(labels), where)
    equal(v.launch_digest(launch[bits(labels) != 0], s["fingerprint"]), digest)
    local = pd.read_csv(RESULT / "localization.csv")
    saved = pd.read_csv(RESULT / "nodes.csv", float_precision="round_trip")
    totals = pd.read_csv(
        RESULT / "visibility.csv", float_precision="round_trip"
    )
    savings = pd.read_csv(RESULT / "savings.csv", index_col=0)
    equal(local.parent.to_numpy(), launch[::512, 0])
    equal(local.j.to_numpy(), np.tile(np.arange(8), len(s["parents"])))

    def counts(x):
        return x.reshape(-1, 512).sum(1)

    details = {}
    for i, name in enumerate(METHODS):
        rows = saved[saved.method == name]
        equal(rows.parent.to_numpy(), local.parent.to_numpy())
        equal(rows.j.to_numpy(), local.j.to_numpy())
        equal(
            counts(owners[:, i] != owners[:, 0]), rows.changed.to_numpy() * 512
        )
        equal(counts(labels[:, i] != truth), rows.H.to_numpy() * 512)
    for bit, (i, k) in enumerate(PAIRS):
        a, z = labels[:, i], labels[:, k]
        change = a != z
        gain = (a != truth).astype(int) - (z != truth)
        equal(gain, (z - a) * (2 * truth - 1))
        equal(change, (where & (1 << bit)) != 0)
        reduced = np.where(change, truth, -1)
        equal(BOUNDS[a, z, reduced, 0], gain)
        equal(BOUNDS[a, z, reduced, 1], gain)
        name = METHODS[k] if not i else METHODS[i] + "-E"
        rows = saved[saved.method == name]
        for field, y in [
            ("gain", gain),
            ("corrected", gain == 1),
            ("newWrong", gain == -1),
        ]:
            equal(counts(y), rows[field].to_numpy() * 512)
        if not i:
            equal(counts(change), local[name].to_numpy())
        value = b.estimate(s, counts(gain).reshape(-1, 8) / 512, N)["mean"]
        old = totals[(totals.method == name) & (totals.domain == "all")][
            "mean"
        ].item()
        close(value, old, atol=1.0e-18, rtol=0)
        details[LABELS[bit]] = dict(
            changed=int(change.sum()),
            corrected=int((gain == 1).sum()),
            newWrong=int((gain == -1).sum()),
            survey=value,
        )
    for idx, k in enumerate((26, 52, 66)):
        equal(
            counts((where & (7 << (idx * 3))) != 0),
            local["union" + str(k)].to_numpy(),
        )
    equal(counts(where != 0), local.unionAll.to_numpy())
    for col in savings.index:
        equal(local[col].sum(), savings.loc[col, "rays"])
    equal(local.union66.sum(), 326)
    equal([details["B-" + a + "66"]["changed"] for a in "EMU"], [271, 55, 0])
    equal(details[PRIMARY]["corrected"], 236)
    print(details[PRIMARY], flush=True)
    b.seal(
        ROOT / "replay.json",
        dict(
            details=details,
            request=digest,
            nodes=len(launch),
            union66=326,
            unionAll=349,
        ),
    )


def domains(p):
    e, m = p["E"], p["M"]
    return dict(
        all=np.ones(N, bool),
        E=e,
        M=m,
        both=e & m,
        Eonly=e & ~m,
        Monly=m & ~e,
        neither=~(e | m),
        outsideE=~e,
        outsideM=~m,
    )


def stage(search, p, n, active, checks):
    started = time.monotonic()
    q = 2 * n * n
    fields = {
        k: [] for k in ("launch", "draw", "index", "mask", "owners", "codes")
    }
    per = np.zeros((N, 10), np.int32)
    for i, parent in enumerate(p["parent"]):
        if not active[i]:
            if parent in checks:
                x = sample(n, 0, parent)
                owner = search.predict(parent, x)
                search.oracle(parent, x, owner)
                equal(bits(search.visible[owner]), 0)
            continue
        x = np.concatenate([sample(n, j, parent) for j in range(J)])
        owners = search.predict(parent, x)
        if parent in checks:
            search.oracle(parent, x[:q], owners[:q])
        labels = search.visible[owners]
        mask = bits(labels)
        keep = np.flatnonzero(mask)
        per[i, 0] = len(keep)
        per[i, 1:] = np.sum(labels[:, 1:] != labels[:, :1], axis=0)
        if not len(keep):
            continue
        fields["launch"].append(b.c.phase.launches([parent], x[keep]))
        fields["draw"].append(keep // q)
        fields["index"].append(keep % q)
        fields["mask"].append(mask[keep])
        fields["owners"].append(search.keys[owners[keep]])
        fields["codes"].append(search.code[owners[keep]])
    file = ROOT / f"stage{n}.npz"
    sparse = {k: np.concatenate(y) for k, y in fields.items()}
    with file.open("xb") as stream:
        np.savez(
            stream,
            **sparse,
            parent=p["parent"],
            active=active,
            counts=per,
            weight=1 / q,
            populationWeight=1 / (q * N),
        )
    bits_array = sparse["mask"]
    logical = N * J * q
    equal(logical, {8: 12554240, 16: 50216960, 32: 200867840}[n])
    counts = {
        tag: int(np.count_nonzero(bits_array & (1 << i)))
        for i, tag in enumerate(LABELS)
    }
    result = dict(
        n=n,
        logical=logical,
        pruned=int((~active).sum()) * q * J,
        union=len(bits_array),
        union66=int(np.count_nonzero(bits_array & (7 << 6))),
        counts=counts,
        skipped=logical - len(bits_array),
        predictionUnknown=int(
            (b.c.d.visible(sparse["codes"]) < 0).any(axis=1).sum()
        ),
        sha=sha(file),
        seconds=time.monotonic() - started,
        peak=v._peak_memory(),
    )
    print(result, flush=True)
    return result


def screen():
    replay = b.read(ROOT / "replay.json")
    frozen = b.seal(
        ROOT / "protocol.json", dict(**protocol(), replay=replay["digest"])
    )
    p, m, s = archive()
    search = Search(p, m, s)
    dist = search.near.query(b.h.positions(p["parent"]))[0]
    active = eligible(dist) | (not search.all_known)
    xy = b.h.positions(p["parent"])
    boundary = (
        (xy[:, 0] == 0) | (xy[:, 0] == 127) | (xy[:, 1] == 0) | (xy[:, 1] == 95)
    )
    checks = set()
    for group in (
        boundary,
        p["E"],
        p["M"],
        ~active,
        active & ~(p["E"] | p["M"]),
        p["near"][p["parent"]],
    ):
        ids = p["parent"][group]
        checks.update(ids[np.linspace(0, len(ids) - 1, 5, dtype=int)])
    equal(
        active,
        (
            np.array([bool(search.nearby(parent)) for parent in p["parent"]])
            if search.all_known
            else True
        ),
    )
    print("active", active.sum(), "checks", sorted(checks), flush=True)
    results = [stage(search, p, n, active, checks) for n in STAGES]
    b.seal(
        ROOT / "geometry.json",
        dict(
            protocol=frozen["digest"],
            stages=results,
            oracle=sorted(checks),
            pruned=int((~active).sum()),
            baseKnown=search.all_known,
        ),
    )


def geometry():
    config = b.read(ROOT / "protocol.json")
    g = b.read(ROOT / "geometry.json")
    equal(g["protocol"], config["digest"])
    equal(config["replay"], b.read(ROOT / "replay.json")["digest"])
    equal(config["rayKey"], archive()[2]["rayKey"])
    for x in g["stages"]:
        equal(sha(ROOT / f"stage{x['n']}.npz"), x["sha"])
    return g


def dedup(launch):
    x = v.unique_launches(launch)
    lookup = {tuple(row): i for i, row in enumerate(x)}
    idx = np.array([lookup[tuple(row)] for row in launch], dtype=int)
    equal(x[idx], launch)
    return x, idx


def cache_files():
    return [
        str(b.c.phase.path(OLD, ch))
        for ch in b.read(OLD / "sample.json")["chunks"]
    ]


def plan():
    g = geometry()
    s = archive()[2]
    launch = np.concatenate(
        [np.load(ROOT / f"stage{n}.npz")["launch"] for n in STAGES]
    )
    unique, idx = dedup(launch)
    fp = s["fingerprint"]
    # Validate archived identities and result digests before counting any hits.
    cache = v.read_reference_files(cache_files(), fp)
    hit, _ = cache.get(unique)
    missing = unique[~hit]
    file = ROOT / "request.npz"
    with file.open("xb") as stream:
        np.savez(stream, unique=unique, occurrence=idx, hit=hit)
    chunks = []
    for start in range(0, len(missing), 512):
        part = missing[start : start + 512]
        chunks.append(
            dict(
                id=len(chunks),
                start=start,
                count=len(part),
                digest=v.launch_digest(part, fp),
            )
        )
    obj = dict(
        geometry=g["digest"],
        request=sha(file),
        rayKey=s["rayKey"],
        fingerprint=fp,
        logical=sum(x["logical"] for x in g["stages"]),
        occurrences=len(idx),
        unique=len(unique),
        duplicates=len(idx) - len(unique),
        hits=int(hit.sum()),
        missing=len(missing),
        cap=min(CAP, len(missing)),
        digestLaunches=v.launch_digest(unique, fp),
        chunks=chunks,
        source=sha(__file__),
    )
    print(
        {k: y for k, y in obj.items() if k not in ("rayKey", "chunks")},
        flush=True,
    )
    b.seal(ROOT / "manifest.json", obj)
    b.c.enforce(chunks, CAP)


def check_request():
    g = geometry()
    m = b.read(ROOT / "manifest.json")
    equal(m["geometry"], g["digest"])
    equal(m["request"], sha(ROOT / "request.npz"))
    equal(m["rayKey"], b.read(ROOT / "protocol.json")["rayKey"])
    equal(m["fingerprint"], v._sha256(m["rayKey"]))
    req = dict(np.load(ROOT / "request.npz"))
    unique = req["unique"]
    equal(v.unique_launches(unique), unique)
    equal(v.launch_digest(unique, m["fingerprint"]), m["digestLaunches"])
    launch = np.concatenate(
        [np.load(ROOT / f"stage{n}.npz")["launch"] for n in STAGES]
    )
    equal(unique[req["occurrence"]], launch)
    missing = unique[~req["hit"]]
    equal(len(missing), m["missing"])
    equal(m["cap"], min(CAP, len(missing)))
    b.c.enforce(m["chunks"], m["cap"])
    count = 0
    for i, ch in enumerate(m["chunks"]):
        equal(ch["id"], i)
        equal(ch["start"], count)
        part = missing[count : count + ch["count"]]
        equal(ch["digest"], v.launch_digest(part, m["fingerprint"]))
        count += ch["count"]
    equal(count, len(missing))
    return m, req, missing


def validate(path, m, ch, launch):
    equal(
        json.loads(path.with_suffix(".reserved").read_text()),
        [len(launch), m["digest"]],
    )
    attrs, data = v.read_reference_chunk(str(path))
    equal(attrs["RayKey"], m["rayKey"])
    equal(attrs["ChunkIndex"], ch["id"])
    equal(attrs["LaunchDigest"], ch["digest"])
    equal(data["Launches"], launch)
    equal(data["Reused"].any(), False)
    return data


def run(path, m, ch, launch, factory):
    equal(v.launch_digest(launch, m["fingerprint"]), ch["digest"])
    if path.exists():
        validate(path, m, ch, launch)
        return 0
    if path.with_suffix(".reserved").exists():
        raise ValueError("Uncertain attempt. No retry.")
    ref = factory()
    b.reserve(path, len(launch), ch["count"], m["digest"])
    start = time.monotonic()
    data = ref.trace(
        launch[:, 0].astype(np.uint64), np.ascontiguousarray(launch[:, 1:])
    )
    tmp = path.with_suffix(".partial")
    v.write_reference_chunk(
        str(tmp),
        m["rayKey"],
        ch["id"],
        dict(data, Launches=launch, Reused=np.zeros(len(launch), bool)),
        time.monotonic() - start,
    )
    validate(tmp, m, ch, launch)
    os.link(tmp, path)
    tmp.unlink()
    return len(launch)


def path_for(ch):
    return ROOT / ("localized_%04d.h5" % ch["id"])


def trace(resume):
    m, req, missing = check_request()
    if not resume and any(ROOT.glob("localized_*")):
        raise ValueError("Use explicit resume")
    cached = v.read_reference_files(cache_files(), m["fingerprint"])
    equal(cached.get(req["unique"])[0], req["hit"])
    for ch in m["chunks"]:
        path = path_for(ch)
        if path.exists():
            validate(
                path, m, ch, missing[ch["start"] : ch["start"] + ch["count"]]
            )
        elif path.with_suffix(".reserved").exists():
            raise ValueError("Uncertain reservation, stop")
    live = []

    def factory():
        if not live:
            scene = b.scene()
            b.rt.initialize(num_threads=6)
            equal(b.rt.num_threads(), 6)
            meta = dict(scene["metadata"], EscapeRadius=np.nan)
            ref = v.ReferenceRayTracer(
                b.rt.KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.5]),
                b.camera(60).make_camera(integration_time=500.0),
                meta,
            )
            check = ref.metadata()
            b.orientation(check, 60)
            equal(b.key(check), scene["cacheKey"])
            equal(v.ray_key(b.key(check)), m["rayKey"])
            live.append(ref)
        return live[0]

    start = time.monotonic()
    count = 0
    for ch in m["chunks"]:
        t0 = time.monotonic()
        launch = missing[ch["start"] : ch["start"] + ch["count"]]
        work = run(path_for(ch), m, ch, launch, factory)
        count += work
        print(ch["id"], work, count, time.monotonic() - t0, flush=True)
    equal(count, sum(ref.num_rays for ref in live))
    print(
        "attempts",
        count,
        "reused",
        len(missing) - count,
        "tangent 0",
        "seconds",
        time.monotonic() - start,
        v._peak_memory(),
    )


def reference():
    m, req, missing = check_request()
    outcomes = np.full(len(req["unique"]), -1, int)
    ledger = []
    if req["hit"].any():
        found, data = v.read_reference_files(
            cache_files(), m["fingerprint"]
        ).get(req["unique"][req["hit"]])
        equal(found.all(), True)
        outcomes[req["hit"]] = v.reference_outcomes(data, conservative=True)
    parts = []
    for ch in m["chunks"]:
        path = path_for(ch)
        data = validate(
            path, m, ch, missing[ch["start"] : ch["start"] + ch["count"]]
        )
        code = v.reference_outcomes(data, conservative=True)
        parts.append(code)
        ledger.append(
            dict(
                **ch,
                sha=sha(path),
                failed=int((data["RayStatus"] == v.FAILED).sum()),
                unknown=int((b.c.d.visible(code) < 0).sum()),
                sky=int((code == v.SKY).sum()),
                capture=int((code == v.CAPTURED_OUTCOME).sum()),
            )
        )
    if parts:
        outcomes[~req["hit"]] = np.concatenate(parts)
    equal(np.any(outcomes < 0), False)
    return outcomes[req["occurrence"]], ledger


def summary(values, low, high):
    avg = values.mean()
    sd = values.std(ddof=1)
    se = sd / np.sqrt(J)

    def margin(x):
        return t.ppf(0.975, 7) * x.std(ddof=1) / np.sqrt(J)

    return dict(
        mean=avg,
        sd=sd,
        se=se,
        lower=low.mean(),
        upper=high.mean(),
        lo=low.mean() - margin(low),
        hi=high.mean() + margin(high),
    )


def decision(fine, mid):
    shift = abs(fine["mean"] - mid["mean"])
    conflict = shift > 2 * np.hypot(fine["se"], mid["se"])
    status = "inconclusive"
    if not conflict:
        if fine["lo"] > 0 and mid["lower"] > 0:
            status = "improvement"
        if fine["hi"] < 0 and mid["upper"] < 0:
            status = "deterioration"
    avg = fine["mean"]
    half = (fine["hi"] - fine["lo"]) / 2
    return dict(
        status=status,
        change=shift,
        combinedSE=np.hypot(fine["se"], mid["se"]),
        conflict=conflict,
        halfWidth=half,
        resolved=abs(avg) > 0 and max(half, shift) <= 0.25 * abs(avg),
    )


def signed(a, z, truth):
    lo, hi = BOUNDS[a, z, truth].T
    known = lo == hi
    gain = np.where(known, lo, 0)
    good = gain == 1
    bad = gain == -1
    equal(gain, good.astype(int) - bad)
    complete = (a >= 0) & (z >= 0) & (truth >= 0)
    equal((good | bad)[complete], (a != z)[complete])
    equal(gain[complete], ((z - a) * (2 * truth - 1))[complete])
    return dict(
        gain=gain,
        low=lo,
        high=hi,
        unknown=~known,
        changed=(a != z) & (a >= 0) & (z >= 0),
        corrected=good,
        newWrong=bad,
        toSky=good & (truth == 1),
        toCapture=good & (truth == 0),
        falseSky=bad & (z == 1),
        falseCapture=bad & (z == 0),
    )


def aggregate(parent, draw, values):
    return (
        np.bincount(parent * J + draw, weights=values, minlength=N * J)
        .reshape(N, J)
        .astype(np.int64)
    )


def summarize_stage(out, n, refcode, p, m):
    started = time.monotonic()
    q = 2 * n * n
    data = dict(np.load(ROOT / f"stage{n}.npz"))
    ids = p["parent"]
    parent = np.searchsorted(ids, data["launch"][:, 0])
    equal(ids[parent], data["launch"][:, 0])
    labels = b.c.d.visible(data["codes"])
    equal(bits(labels), data["mask"])
    ref = b.c.d.visible(refcode)
    members = domains(p)
    rows = []
    stats = []
    domain_rows = []
    parent_frame = pd.DataFrame(
        dict(parent=ids, E=p["E"], M=p["M"], pruned=~data["active"])
    )
    contribution = []
    overlay = {
        tuple(row[:2].astype(int)): i
        for i, row in enumerate(np.asarray(m["identities"]))
    }
    winner = np.array(
        [
            [overlay.get(tuple(key), -1) for key in keys]
            for keys in data["owners"]
        ]
    )
    for name, (i, k) in zip(LABELS, PAIRS):
        terms = signed(labels[:, i], labels[:, k], ref)
        counts = {
            tag: aggregate(parent, data["draw"], value)
            for tag, value in terms.items()
        }
        sums = {tag: x.sum(0) for tag, x in counts.items()}
        for j in range(J):
            raw = {tag: x[j] for tag, x in sums.items()}
            rows.append(
                dict(
                    n=n,
                    contrast=name,
                    j=j,
                    denominator=N * q,
                    **raw,
                    perMillion=raw["gain"] * 1.0e6 / (N * q),
                )
            )
        avg = summary(*[sums[key] / (N * q) for key in ("gain", "low", "high")])
        scale = N * q * J
        totals = {tag: int(x.sum()) for tag, x in sums.items()}
        cost = int(METHODS[k][1:])
        stats.append(
            dict(
                n=n,
                contrast=name,
                **avg,
                **totals,
                **{
                    tag + "Mass": value / scale for tag, value in totals.items()
                },
                perMillion=avg["mean"] * 1.0e6,
                weightedTotal=N * avg["mean"],
                perLaunch=avg["mean"] / cost if i == 0 else np.nan,
            )
        )
        g = counts["gain"].sum(1)
        change = counts["changed"].sum(1)
        parent_frame[name] = g
        parent_frame[name + "Changed"] = change
        parent_frame[name + "Unknown"] = counts["unknown"].sum(1)
        for partition in (
            ("E", "outsideE"),
            ("M", "outsideM"),
            ("both", "Eonly", "Monly", "neither"),
        ):
            for matrix in counts.values():
                equal(
                    sum(matrix[members[tag]].sum(0) for tag in partition),
                    matrix.sum(0),
                )
        for domain, inside in members.items():
            size = inside.sum()
            vals = summary(
                *[
                    counts[z][inside].sum(0) / (size * q)
                    for z in ("gain", "low", "high")
                ]
            )
            domain_rows.append(
                dict(
                    n=n,
                    contrast=name,
                    domain=domain,
                    parents=size,
                    **vals,
                    contribution=g[inside].sum() / scale,
                    weightedTotal=g[inside].sum() / (J * q),
                    benefiting=int((g[inside] > 0).sum()),
                    worsening=int((g[inside] < 0).sum()),
                    unchanged=int((g[inside] == 0).sum()),
                    changedParents=int((change[inside] > 0).sum()),
                    certifiedPruned=int((inside & ~data["active"]).sum()),
                )
            )
        # The repair winner receives credit for a B contrast. For two
        # repairs retain both winners, using -1 for a baseline winner.
        shift = terms["changed"] | terms["unknown"]
        pairs = winner[shift][:, [i, k]]
        if not i:
            equal(np.any(pairs[:, 1] < 0), False)
        for left, right in np.unique(pairs, axis=0):
            hit = shift & (winner[:, i] == left) & (winner[:, k] == right)
            gain = int(terms["gain"][hit].sum())
            contribution.append(
                dict(
                    n=n,
                    contrast=name,
                    left=int(left),
                    right=int(right),
                    count=int(hit.sum()),
                    gain=gain,
                    perMillion=gain * 1.0e6 / scale,
                )
            )
        equal(
            sum(x["gain"] for x in contribution if x["contrast"] == name),
            totals["gain"],
        )
    parent_frame.to_csv(out / f"parents{n}.csv", index=False)
    print(
        "analysis", n, time.monotonic() - started, v._peak_memory(), flush=True
    )
    return rows, stats, domain_rows, contribution


def analyze():
    p, m, _ = archive()
    ref, ledger = reference()
    out = ROOT / "results"
    out.mkdir()
    pd.DataFrame(ledger).to_csv(out / "ledger.csv", index=False)
    np.save(out / "outcomes.npy", ref)
    tables = {tag: [] for tag in ("draws", "estimates", "domains", "launches")}
    start = 0
    for n in STAGES:
        stop = start + len(np.load(ROOT / f"stage{n}.npz")["mask"])
        for rows, part in zip(
            tables.values(), summarize_stage(out, n, ref[start:stop], p, m)
        ):
            rows.extend(part)
        start = stop
    equal(start, len(ref))
    for key, rows in tables.items():
        pd.DataFrame(rows).to_csv(out / (key + ".csv"), index=False)
    report = []
    for tag in LABELS:
        pilot, mid, fine = [
            row for row in tables["estimates"] if row["contrast"] == tag
        ]
        record = dict(contrast=tag, **decision(fine, mid))
        report.append(record)
        print(tag, record, flush=True)
    pd.DataFrame(report).to_csv(out / "decisions.csv", index=False)
    b.seal(
        out / "lock.json",
        dict(
            manifest=b.read(ROOT / "manifest.json")["digest"],
            files={file.name: sha(file) for file in out.iterdir()},
            decision=report[6],
        ),
    )


def audit():
    out = ROOT / "results"
    lock = b.read(out / "lock.json")
    for name, digest in lock["files"].items():
        equal(sha(out / name), digest)
    config = b.read(ROOT / "protocol.json")
    equal(sha(ROOT / "screen_source.py"), config["source"])
    manifest = b.read(ROOT / "manifest.json")
    equal(sha(ROOT / "trace_source.py"), manifest["source"])
    equal(lock["manifest"], manifest["digest"])
    equal(len(list(ROOT.glob("*.reserved"))), len(manifest["chunks"]))
    equal(len(list(ROOT.glob("localized_*.h5"))), len(manifest["chunks"]))
    equal(len(list(ROOT.glob("*.partial"))), 0)
    ref, ledger = reference()
    equal(np.load(out / "outcomes.npy"), ref)
    p, m, s = archive()
    search = Search(p, m, s)
    start = 0
    draws = pd.read_csv(out / "draws.csv")
    totals = pd.read_csv(out / "estimates.csv", float_precision="round_trip")
    for n in STAGES:
        data = dict(np.load(ROOT / f"stage{n}.npz"))
        launch = data["launch"]
        # Regenerate every recorded position and check independent direct
        # ownership including all competitors, even losing prefixes.
        for parent in np.unique(launch[:, 0].astype(int)):
            inside = launch[:, 0] == parent
            x = launch[inside, 1:]
            initial = np.concatenate([sample(n, j, parent) for j in range(8)])
            sparse = data["draw"][inside] * (2 * n * n) + data["index"][inside]
            equal(initial[sparse], x)
            rows = search.predict(parent, x)
            equal(search.keys[rows], data["owners"][inside])
            equal(search.code[rows], data["codes"][inside])
            search.oracle(parent, x, rows)
        z = b.c.d.visible(ref[start : start + len(launch)])
        start += len(launch)
        labels = b.c.d.visible(data["codes"])
        for label, (i, k) in zip(LABELS, PAIRS):
            x, y = labels[:, i], labels[:, k]
            low, high = BOUNDS[x, y, z].T
            known = (x >= 0) & (y >= 0) & (z >= 0)
            gain = np.where(known, np.abs(x - z) - np.abs(y - z), 0)
            draw = draws[(draws.n == n) & (draws.contrast == label)]
            for col, values in (
                ("gain", gain),
                ("low", low),
                ("high", high),
                ("corrected", gain == 1),
                ("newWrong", gain == -1),
            ):
                equal(
                    draw[col].to_numpy(),
                    [values[data["draw"] == j].sum() for j in range(J)],
                )
            expected = totals[
                (totals.n == n) & (totals.contrast == label)
            ].iloc[0]
            close(
                expected["mean"],
                gain.sum() / (J * N * 2 * n * n),
                atol=1.0e-18,
                rtol=0,
            )
            close(
                expected["se"],
                np.sqrt(((draw.gain - draw.gain.mean()) ** 2).sum() / 56)
                / (N * 2 * n * n),
                atol=1.0e-18,
                rtol=0,
            )
        print("Audited", n, len(launch), v._peak_memory(), flush=True)
    print(
        "Verified sparse identities, archived keys, direct owners, ledgers,"
        " closure and independent estimates"
    )


def figures():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, SymLogNorm

    out = ROOT / "results"
    parents = pd.read_csv(out / "parents32.csv")
    totals = pd.read_csv(out / "estimates.csv", float_precision="round_trip")
    draws = pd.read_csv(out / "draws.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    for ax, key, title in zip(
        axes,
        [PRIMARY, PRIMARY + "Changed"],
        ["B − E66 gain", "Changed visibility mass"],
    ):
        values = np.full(12288, np.nan)
        values[parents.parent] = parents[key] / (8 * 2048)
        val = np.nanmax(abs(values))
        norm = (
            SymLogNorm(1 / 16384, vmin=-val, vmax=val)
            if key == PRIMARY
            else LogNorm(1 / 16384, val)
        )
        cmap = plt.get_cmap("RdBu" if key == PRIMARY else "viridis").copy()
        cmap.set_bad("#b5b5b5")
        if key != PRIMARY:
            values[values == 0] = 1.0e-10
            cmap.set_under("#f7f7f7")
        pic = ax.imshow(
            values.reshape(96, 128),
            cmap=cmap,
            norm=norm,
            interpolation="nearest",
        )
        fig.colorbar(pic, ax=ax, shrink=0.8)
        ax.set_title(title, loc="left")
        ax.set_xlabel("Pixel x")
        ax.set_ylabel("Pixel y")
    fig.savefig(out / "maps.png", dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), layout="constrained")
    for i, (arm, color) in enumerate(
        zip("EMU", ["#b3471c", "#125489", "#087968"])
    ):
        z = totals[
            (totals.n == 32) & totals.contrast.str.startswith("B-" + arm)
        ]
        axes[0].errorbar(
            z.contrast.str[3:].astype(int) + 0.35 * (i - 1),
            z.perMillion,
            yerr=(z.hi - z["mean"]) * 1.0e6,
            marker="os^"[i],
            label=arm,
            capsize=4,
            color=color,
        )
    axes[0].legend(frameon=False)
    axes[0].set_xticks([26, 52, 66])
    axes[0].set_xlabel("Added launches")
    axes[0].set_title("Fine draw means and 95% intervals", loc="left")
    for i, n in enumerate(STAGES):
        y = draws[(draws.n == n) & (draws.contrast == PRIMARY)].perMillion
        axes[1].scatter(
            i + np.linspace(-0.19, 0.19, J), y, color="#125489", s=22
        )
        axes[1].errorbar(
            i,
            y.mean(),
            yerr=t.ppf(0.975, 7) * y.std() / np.sqrt(8),
            color="#b3471c",
            fmt="D",
            capsize=5,
        )
    axes[1].set_xticks([0, 1, 2], ["8 × 16", "16 × 32", "32 × 64"])
    axes[1].set_xlabel("Strata per parent")
    axes[1].set_title("B − E66 draws and 95% intervals", loc="left")
    for ax in axes:
        ax.set_ylabel("Mismatch removed per million")
        ax.grid(axis="y", alpha=0.18)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / "curves.png", dpi=170)
    plt.close(fig)


def main(command):
    if command in ("trace", "resume"):
        return trace(command == "resume")
    with b.c.d.offline():
        if command == "replay":
            return survey()
        if command == "screen":
            return screen()
        if command == "plan":
            return plan()
        if command == "analyze":
            return analyze()
        if command == "figures":
            return figures()
        if command == "audit":
            return audit()
        raise ValueError(command)


if __name__ == "__main__":
    main(sys.argv[1])
