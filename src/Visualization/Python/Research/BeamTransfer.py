# Distributed under the MIT License.
# See LICENSE.txt for details.
"""P7A.3b. Separate, explicitly budgeted inclined-view study."""

import json
import os
import sys
import time
from dataclasses import replace
from pathlib import Path

import h5py
import numpy as np
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as equal

import spectre.RayTracer as rt
from spectre.RayTracer import ReadBeams
from spectre.Visualization import BeamContinuous as c
from spectre.Visualization import BeamHoldout as h
from spectre.Visualization import BeamRefinement as f
from spectre.Visualization import BeamRepair as r
from spectre.Visualization import BeamValidation as v
from spectre.Visualization.RenderBlackHole import scene_camera

ROOT = Path("out/validation7a3b/run1")
CENTERS = ROOT / "centers.h5"
ROUND = ROOT / "round.h5"
REQUEST = ROOT / "request.h5"
SIZE = (128, 96)
COUNT = 12288
SEED = 7303601
POINTS = 7303602
sha = v._file_sha256
recipe = dict(
    mass=1.0,
    spin=0.5,
    distance=50.0,
    inclination=60.0,
    azimuth=None,
    bl_radial_direction=False,
    velocity=None,
    observer=None,
    projection="perspective",
    fov=30.0,
    angular_extent=(360.0, 180.0),
    resolution=SIZE,
)


def seal(path, content):
    obj = r._jsonable(content)
    obj["digest"] = r._sha256_json(obj)
    with path.open("x") as stream:
        json.dump(obj, stream, indent=1, allow_nan=False)
    print(path, obj["digest"], flush=True)
    return obj


def read(path):
    obj = json.loads(path.read_text())
    digest = obj.pop("digest")
    equal(digest, r._sha256_json(obj))
    return dict(obj, digest=digest)


def scene():
    return read(ROOT / "scene.json")


def camera(angle):
    cam = replace(
        scene_camera(**dict(recipe, inclination=angle)), mass=1.0, spin=0.5
    )
    pos, forward, up, right = cam.geometry()
    theta = np.radians(angle)
    close(
        pos,
        [np.hypot(50, 0.5) * np.sin(theta), 0, 50 * np.cos(theta)],
        atol=1.0e-13,
    )
    close(forward, -pos / np.linalg.norm(pos), atol=1.0e-14)
    close(np.cross(forward, up), right)
    equal(up[2] > 0 and right[1] > 0, True)
    return cam


def live(angle, metadata):
    bg = rt.KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.5])
    cam = camera(angle).make_camera(integration_time=500.0)
    ref = v.ReferenceRayTracer(bg, cam, metadata)
    probe = ref.metadata()
    beam = f.AnalyticBeamTracer(bg, cam, **ref.options, **ref.stencil)
    return probe, beam, ref


def key(meta):
    return ReadBeams.cache_key(meta)


def orientation(meta, angle):
    def vector(name, axes):
        return np.array([meta["Camera" + name + k] for k in axes])

    x, y, z = pos = vector("Position", "XYZ")
    close(pos, camera(angle).geometry()[0], atol=1.0e-13)
    # Kerr-Schild g = eta + 2 H l tensor l, at Boyer-Lindquist r=50.
    a = 0.5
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


def preflight():
    old = json.loads((c.ROOT / "protocol.json").read_text())["settings"]
    baseline = json.loads((c.d.ROOT / "C_plan.json").read_text())["Inputs"]
    equal(old["CacheKey"], baseline["CacheKey"])
    equal(
        old["CacheKey"],
        json.loads((h.ROOT / "verified/decision.json").read_text())["baseline"][
            "key"
        ],
    )
    inventory = {}
    for file in sorted(Path("out").glob("**/*beams*.h5")):
        if ROOT in file.parents:
            continue
        with h5py.File(file) as handle:
            if "Beams" in handle:
                attrs = handle["Beams/Frame0.dat"].attrs
                inventory[str(file)] = [
                    float(attrs["CameraPosition" + k]) for k in "XYZ"
                ]
                equal(abs(inventory[str(file)][2]) < 1.0e-10, True)
                if file in (
                    h.BC / "Beam_beams.h5",
                    h.BC / "Beam_beams_batch1.h5",
                ):
                    equal(attrs["CacheKey"], old["CacheKey"])
    old["EscapeRadius"] = np.nan
    rt.initialize(num_threads=6)
    original = live(90, old)[0]
    equal(key(original), old["CacheKey"])
    orientation(original, 90)
    meta = live(60, old)[0]
    tetrad = orientation(meta, 60)
    fields = {}
    for line in key(original).splitlines():
        k, value = line.split("=", 1)
        new = dict(x.split("=", 1) for x in key(meta).splitlines())[k]
        if value != new and not k.startswith("Camera"):
            raise ValueError(k)
        fields[k] = dict(old=value, new=new, derivedChange=value != new)
    equal(key(original) != key(meta), True)
    print(
        "threads",
        rt.num_threads(),
        "position",
        camera(60).geometry()[0],
        flush=True,
    )
    equal(rt.num_threads(), 6)
    seal(
        ROOT / "scene.json",
        dict(
            version=1,
            recipe=recipe,
            onlyInputChange="inclination 90 to 60 degrees from +z",
            inventory=inventory,
            unknown=["Central.h5", "Supersampled.h5"],
            tetrad=tetrad,
            fields=fields,
            cacheKey=key(meta),
            metadata=meta,
            source=sha(__file__),
            rules={k: vars(x) for k, x in r.RULES.items()},
            baseline=[
                COUNT,
                (
                    "one production factor 3 radius 2 round, 8 missing per"
                    " selected center"
                ),
            ],
            screen=[16, 32],
            arms=["E", "M", "U"],
            placement=(
                "P7A.2 sixth pixel greedy, E/M normalized flagged, U equal"
                " area, K=min(66,achieved), score 26/52 when available"
            ),
            caps=[198, 524288],
            sampleSeed=SEED,
            pointSeed=POINTS,
            sampling=(
                "PCG64DXSM [seed, category, visibility] horizontal 2x1 blocks"
                " sorted by y*64+k. Categories both/E/M/reached/remote;"
                " sky/capture/mixed/incomplete. 64 blocks min(2,Nh), then max"
                " [4,4,3,2,1]*sqrt(Nh)/(nh+1), ascending ties. Reach radius 4."
            ),
            points=(
                "8 draws PCG64DXSM [pointSeed,0 Q/1 A/2 D,j,parent], Gaussian"
                " inverse CDF independent jitters row-major 16x32 Q 64x128 A,D"
            ),
            primary=(
                "population B minus E mismatch at matched cost, conservative,"
                " design-weighted block sums / N"
            ),
            secondary=(
                "M-E U-E selected spillover angles localized differences and"
                " independent-bank Gcv and direct four skies"
            ),
            decision=(
                "two-stage variance with finite population correction plus"
                " Nh/nh sum(v), 95% normal and t(min(7, noncensus nh-1)), both"
                " lower >0 improve, both upper <0 deteriorate, otherwise"
                " inconclusive; require complete coverage, valid replay and"
                " positive variance if unsampled"
            ),
        ),
    )


def acquire():
    s = scene()
    metadata = dict(s["metadata"], EscapeRadius=np.nan)
    rt.initialize(num_threads=6)
    equal(rt.num_threads(), 6)
    probe, beam, ref = live(60, metadata)
    equal(key(probe), s["cacheKey"])
    equal(key(beam.metadata()), s["cacheKey"])
    return beam, ref


def reserve(path, count, limit, digest):
    if not 0 < count <= limit:
        raise ValueError("Cost out of bounds")
    with path.with_suffix(".reserved").open("x") as stream:
        json.dump([count, digest], stream)
        stream.flush()
        os.fsync(stream.fileno())


def receipt(path, count, digest):
    equal(
        json.loads(path.with_suffix(".reserved").read_text()), [count, digest]
    )
    equal(read(path.with_suffix(".receipt"))["sha"], sha(path))


def publish(path, count, started):
    seal(
        path.with_suffix(".receipt"),
        dict(count=count, sha=sha(path), seconds=time.monotonic() - started),
    )
    print(
        "attempted",
        count,
        "seconds",
        time.monotonic() - started,
        v._peak_memory(),
        flush=True,
    )


def check_round(plan):
    n = len(plan.eligible_parents)
    equal(plan.batch, 1)
    equal(plan.factor, 3)
    equal(plan.filter_radius, 2)
    equal(plan.num_requests, 8 * n)
    equal(plan.num_reused, n)
    equal(len(np.unique(plan.requests[:, [0, 2, 3]], axis=0)), 8 * n)
    equal(np.any(np.all(plan.pixel_offsets == 0, axis=1)), False)
    return n


def load_base(complete=True):
    s = scene()
    receipt(CENTERS, COUNT, s["digest"])
    paths = [str(CENTERS)]
    if complete:
        cost = read(ROOT / "round.json")
        equal(cost["centers"], sha(CENTERS))
        equal(cost["scene"], s["digest"])
        equal(cost["request"], sha(REQUEST))
        plan = f.read_plan(str(REQUEST))
        check_round(plan)
        receipt(ROUND, plan.num_requests, cost["digest"])
        paths.append(str(ROUND))
    beams = f.load_beams(paths)
    equal(key(beams.metadata), s["cacheKey"])
    f.check_baseline(beams)
    ids = f.identity_table(beams.arrays)
    equal(ids[ids[:, 1] == 0], np.column_stack((h.IDS, np.zeros((COUNT, 3)))))
    if complete:
        equal(ids[ids[:, 1] != 0], plan.requests)
    print("rows", len(ids), f.status_counts(beams.arrays), flush=True)
    return beams


def trace_baseline(first):
    s = scene()
    if first:
        path, count, digest, limit = CENTERS, COUNT, s["digest"], COUNT
    else:
        beams = load_base(False)
        plan = f.plan_refinement(beams)
        n = check_round(plan)
        if not REQUEST.exists():
            f.write_plan(plan, str(REQUEST))
        equal(f.read_plan(str(REQUEST)).request_digest, plan.request_digest)
        costs = dict(
            scene=s["digest"],
            centers=sha(CENTERS),
            request=sha(REQUEST),
            parents=n,
            count=plan.num_requests,
            total=COUNT + plan.num_requests,
        )
        file = ROOT / "round.json"
        if not file.exists():
            seal(file, costs)
        stored = read(file)
        equal({k: stored[k] for k in costs}, costs)
        print(costs, flush=True)
        path, count, digest, limit = (
            ROUND,
            plan.num_requests,
            stored["digest"],
            8 * n,
        )
    beam, _ = acquire()
    tmp = path.with_suffix(".partial.h5")
    if path.exists() or tmp.exists():
        raise ValueError("No overwrite")
    reserve(path, count, limit, digest)
    start = time.monotonic()
    if first:
        f.trace_and_refine(beam, 0, str(tmp)[:-3])
    else:
        beam.trace(
            batch=1,
            output_file_name=str(tmp),
            ray_indices=plan.ray_indices,
            pixel_offsets=plan.pixel_offsets,
            sample_ids=plan.sample_ids,
        )
    equal(beam.num_traced_samples, count)
    os.link(tmp, path)
    tmp.unlink()
    publish(path, count, start)
    load_base(not first)


def main(command):
    if command == "scene":
        preflight()
    elif command in ("centers", "round"):
        trace_baseline(command == "centers")
    else:
        dispatch(command)


def population():
    beams = load_base()
    image = r.render_production(beams, v.white_sky, (16, 32))
    index = r.frame_index(image)
    active = h.IDS[index.mask_code == 0]
    trusted = r.trusted_classes(index, beams.arrays)
    footprints = h.cal.parent_footprints(image, h.IDS)
    invalid = ~np.isfinite(image.footprints["AngularJacobian"]).all((1, 2))
    equal(image.rows["BeamValid"][invalid].any(), False)
    center = v.center_rows(image.rows)[1]
    cap = (image.rows["RayStatus"][center] == 2).reshape(96, 128)
    edge = np.zeros_like(cap)
    for field, mask in [(cap, edge), (cap.T, edge.T)]:
        boundary = np.diff(field, axis=0)
        mask[:-1] |= boundary
        mask[1:] |= boundary
    near = (
        c.cKDTree(h.positions(h.IDS[edge.ravel()])).query(h.positions(h.IDS))[0]
        <= 2
    )
    data = dict(
        parent=active,
        mask=index.mask_code,
        area=image.pixel_solid_angle.ravel()[active],
        near=near,
    )
    pieces = {}
    for start in range(0, len(active), 128):
        ids = active[start : start + 128]
        features, geometry = h.cal.compute_features(
            image, index, trusted, ids, footprints=footprints
        )
        r.check_controls(geometry, "16x32")
        masks, selected, _ = h.cal.decide(list(r.RULES.values()), features)
        part = dict(
            distance=geometry.nearest.distance2,
            visibility=c.d.visible(
                h.neighbors.variant_outcomes(geometry.nearest, r.CONSERVATIVE)
            ),
        )
        for arm, rule in r.RULES.items():
            part[arm] = selected[rule]
            part[arm + "Flag"] = masks[rule.base]
        for k, x in part.items():
            pieces.setdefault(k, []).append(x)
        if start % 2048 == 0:
            print(start, v._peak_memory(), flush=True)
    data.update({k: np.concatenate(x) for k, x in pieces.items()})
    file = ROOT / "population.npz"
    with file.open("xb") as out:
        np.savez(out, **data)
    info = dict(
        N=len(active),
        near=int(near[active].sum()),
        masks={k: int(image.masks[k].sum()) for k in h.neighbors.MASK_REASONS},
        E=data["E"].sum(),
        M=data["M"].sum(),
        both=(data["E"] & data["M"]).sum(),
        invalid=invalid.sum(),
        invalidCaptured=(invalid & (image.rows["RayStatus"] == 2)).sum(),
        status=f.status_counts(beams.arrays),
    )
    print(info, flush=True)
    seal(
        ROOT / "population.json",
        dict(
            info=info,
            source=sha(__file__),
            archive=sha(file),
            baseline=[sha(CENTERS), sha(ROUND)],
            scene=scene()["digest"],
        ),
    )


def pop():
    m = read(ROOT / "population.json")
    equal(m["scene"], scene()["digest"])
    equal(m["baseline"], [sha(CENTERS), sha(ROUND)])
    equal(m["archive"], sha(ROOT / "population.npz"))
    return dict(np.load(ROOT / "population.npz"))


def greedy(keys, z, a, b, limit=66):
    """Lazy heap of upper bounds, recomputing stale maxima exactly."""
    import heapq
    import math

    keys = r.canonical_keys(keys)
    keep = (a > 0) & (b > 0)
    if not keep.any() or not len(keys):
        return [], []
    z, a, b = z[keep], a[keep], b[keep]
    tree = c.cKDTree(z)
    radius = np.sqrt(b.max()) * (1 + 1.0e-12)
    points = keys / 6.0

    def score(i, ids):
        ids = np.asarray(ids, dtype=int)
        dist = r.squared_distances(z[ids], points[i])
        use = dist < b[ids]
        selected = ids[use]
        return (
            math.fsum(a[selected] * (b[selected] - dist[use])),
            selected,
            dist[use],
        )

    heap = []
    for start in range(0, len(keys), 1024):
        lists = tree.query_ball_point(
            points[start : start + 1024], radius, return_sorted=False
        )
        for i, ids in enumerate(lists, start):
            g = score(i, ids)[0]
            if g > 0:
                heap.append((-g, i))
    heapq.heapify(heap)
    chosen = []
    gains = []
    while heap and len(chosen) < limit:
        previous, i = heapq.heappop(heap)
        gain, ids, dist = score(i, tree.query_ball_point(points[i], radius))
        if not gain:
            continue
        if heap and (-gain, i) > heap[0]:
            heapq.heappush(heap, (-gain, i))
            continue
        b[ids] = dist
        chosen.append(keys[i].tolist())
        gains.append(gain)
    return chosen, gains


def plan():
    p = pop()
    beams = load_base()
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
    for arm in ("E", "M", "U"):
        eligible = np.ones(len(p["parent"]), bool) if arm == "U" else p[arm]
        ids = p["parent"][eligible]
        if not len(ids):
            raise ValueError("No eligible " + arm)
        pool = r.candidate_pool(ids, SIZE)
        used = c.cKDTree(saved).query(pool)[0] == 0
        keys = pool[~used]
        z = r.node_positions(ids, nodes, SIZE).reshape(-1, 2)
        b = p["distance"][eligible].ravel()
        a = (
            np.full(len(b), 1 / 512)
            if arm == "U"
            else (w * p[arm + "Flag"][eligible]).ravel()
        )
        ordered, gains = greedy(keys, z, a, b)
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
        del pool, keys, z, a, b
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
    if len(union) > 198:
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


def planned():
    m = read(ROOT / "plan.json")
    equal(m["population"], read(ROOT / "population.json")["digest"])
    return m


def points(purpose, j, parent):
    n = 16 if purpose == 0 else 64
    rng = np.random.Generator(
        np.random.PCG64DXSM([POINTS, purpose, j, int(parent)])
    )
    u, vv = rng.random((n, 2 * n, 2)).transpose(2, 0, 1)
    return c.transform(
        (np.arange(n)[:, None] + u) / n, (np.arange(2 * n) + vv) / (2 * n)
    ).reshape(-1, 2)


def blocks(ids):
    groups = {}
    for index, p in enumerate(ids):
        groups.setdefault(int(p) // 2, []).append(index)
    equal(sum(map(len, groups.values())), len(set(ids)))
    return groups


def design(p, m):
    groups = blocks(p["parent"])
    reached = (
        c.cKDTree(np.array(m["keys"]) / 6).query(h.positions(p["parent"]))[0]
        <= 4 + 1.0e-12
    )
    strata = {}
    for block, idx in groups.items():
        e = p["E"][idx].any()
        other = p["M"][idx].any()
        cat = (
            0
            if e and other
            else 1 if e else 2 if other else 3 if reached[idx].any() else 4
        )
        v0 = p["visibility"][idx]
        vis = (
            3
            if (v0 < 0).any()
            else 0 if (v0 == 1).all() else 1 if (v0 == 0).all() else 2
        )
        strata.setdefault((cat, vis), []).append(block)
    chosen = h.draw(strata, SEED)
    rows = []
    sample = []
    for k, (draw, pi) in chosen.items():
        if len(draw) < 2 and len(strata[k]) > 1:
            raise ValueError("Single noncensus unit")
        rows.append(
            dict(
                code=k,
                Nh=len(strata[k]),
                nh=len(draw),
                pi=pi,
                units=strata[k],
                chosen=draw,
            )
        )
        for b in draw:
            sample.extend(p["parent"][groups[b]].tolist())
    equal(sorted(b for a in strata.values() for b in a), sorted(groups))
    equal(len(set(sample)), len(sample))
    equal(sum(len(x[0]) for x in chosen.values()), min(64, len(groups)))
    return rows, sorted(sample)


def ticket(m, ch):
    return dict(
        parents=[ch["parent"]],
        entries=[dict(offsets=points(0, ch["j"], ch["parent"]))],
        digest=m["digest"],
        fingerprint=m["fingerprint"],
        rayKey=m["rayKey"],
    )


def sample():
    p = pop()
    m = planned()
    strata, parents = design(p, m)
    ray = v.ray_key(scene()["cacheKey"])
    fp = v._sha256(ray)
    chunks = []
    beams = load_base()
    anchors = (
        h.positions(beams.arrays["RayIndex"]) + beams.arrays["PixelOffset"]
    )
    tree = c.cKDTree(anchors)
    grid = c.cKDTree(c.grid(16, 32, 0)[0])
    nanchor = nscreen = 0
    for parent in parents:
        for j in range(8):
            offsets = points(0, j, parent)
            nanchor += np.sum(
                tree.query(offsets + h.positions(np.array([parent])))[0]
                < 1.0e-12
            )
            nscreen += np.sum(grid.query(offsets)[0] < 1.0e-12)
            chunks.append(
                dict(
                    id=len(chunks),
                    parent=parent,
                    j=j,
                    start=0,
                    entry=0,
                    count=512,
                    digest=v.launch_digest(
                        c.phase.launches([parent], offsets), fp
                    ),
                )
            )
    c.enforce(chunks, 524288)
    print(
        "tangent",
        len(m["keys"]),
        "parents",
        len(parents),
        "ordinary",
        len(chunks) * 512,
        flush=True,
    )
    for row in strata:
        print(row["code"], row["Nh"], row["nh"], row["pi"])
    seal(
        ROOT / "sample.json",
        dict(
            plan=m["digest"],
            strata=strata,
            parents=parents,
            seed=SEED,
            pointSeed=POINTS,
            rayKey=ray,
            fingerprint=fp,
            chunks=chunks,
            screenCoincidences=nscreen,
            anchorCoincidences=nanchor,
            source=sha(__file__),
            numpy=np.__version__,
        ),
    )


def checked():
    p = pop()
    m = planned()
    s = read(ROOT / "sample.json")
    equal(s["plan"], m["digest"])
    equal(s["rayKey"], v.ray_key(scene()["cacheKey"]))
    equal(s["fingerprint"], v._sha256(s["rayKey"]))
    strata, parents = design(p, m)
    equal(r._jsonable(strata), s["strata"])
    equal(parents, s["parents"])
    c.enforce(s["chunks"], 524288)
    equal(
        [(ch["parent"], ch["j"]) for ch in s["chunks"]],
        [(p, j) for p in parents for j in range(8)],
    )
    for i, ch in enumerate(s["chunks"]):
        equal(ch["id"], i)
        equal(ch["count"], 512)
        c.phase.table(ticket(s, ch), ch)
    return m, s


TANGENT = ROOT / "tangents.h5"


def tangents():
    m, s = checked()
    load_base()
    ids = np.asarray(m["identities"])
    equal(len(ids), len(m["keys"]))
    equal(len(np.unique(ids[:, :2], axis=0)), len(ids))
    beam, _ = acquire()
    reserve(TANGENT, len(ids), 198, s["digest"])
    start = time.monotonic()
    data, meta = beam.trace(
        batch=r.STUDY_BATCH,
        ray_indices=ids[:, 0].astype(np.uint64),
        sample_ids=ids[:, 1].astype(np.uint64),
        pixel_offsets=np.ascontiguousarray(ids[:, 2:]),
    )
    r.check_rows(data, meta, ids, scene()["cacheKey"])
    r.write_chunk(str(TANGENT), data, meta, dict(Seal=s["digest"], Version=1))
    publish(TANGENT, len(ids), start)
    study(m, s)


def study(m, s):
    receipt(TANGENT, len(m["keys"]), s["digest"])
    attrs, arrays, meta = r.read_chunk(str(TANGENT))
    equal(attrs["Seal"], s["digest"])
    ids = np.array(m["identities"])
    r.check_rows(arrays, meta, ids, scene()["cacheKey"])
    lookup = {
        (int(p), int(k)): i
        for i, (p, k) in enumerate(zip(arrays["RayIndex"], arrays["SampleId"]))
    }
    print("experimental", f.status_counts(arrays), flush=True)
    return r.StudyRows(
        arrays,
        meta,
        {i: lookup[int(x[0]), int(x[1])] for i, x in enumerate(ids)},
    )


def valid_reference(s, ch):
    path = c.phase.path(ROOT, ch)
    equal(path.with_suffix(".reserved").read_text(), s["digest"])
    return c.phase.validate(path, ticket(s, ch), ch)


def references(resume):
    m, s = checked()
    load_base()
    study(m, s)
    if not resume and any(ROOT.glob("ordinary_*")):
        raise ValueError("Explicit resume required")
    for ch in s["chunks"]:
        path = c.phase.path(ROOT, ch)
        if path.exists():
            valid_reference(s, ch)
        elif path.with_suffix(".reserved").exists():
            raise ValueError("Uncertain attempt. Cannot replace.")
    ref = []

    def factory():
        if not ref:
            ref.append(acquire()[1])
        return ref[0]

    started = time.monotonic()
    attempts = 0
    cache = v.ReferenceLookup(s["fingerprint"])
    statuses = np.zeros(5, int)
    for ch in s["chunks"]:
        t0 = time.monotonic()
        n = c.phase.run_chunk(ROOT, ticket(s, ch), ch, cache, factory)
        result = valid_reference(s, ch)
        statuses += np.bincount(result["RayStatus"], minlength=5)
        attempts += n
        print(ch["id"], n, time.monotonic() - t0, attempts, flush=True)
    equal(attempts, sum(x.num_rays for x in ref))
    equal(statuses.sum(), 512 * len(s["chunks"]))
    print(
        "attempted",
        attempts,
        "reused",
        statuses.sum() - attempts,
        "statuses",
        statuses,
        "seconds",
        time.monotonic() - started,
        v._peak_memory(),
    )


def prefixes(m):
    lookup = {tuple(x): i for i, x in enumerate(m["keys"])}
    frames = {"B": []}
    for k in m["costs"]:
        for arm in ("E", "M", "U"):
            rows = [lookup[tuple(x)] for x in m["arms"][arm]["order"][:k]]
            equal(len(set(rows)), k)
            frames[arm + str(k)] = rows
    return frames


def changes(base, y):
    changed = (base["ray"] != y["ray"]) | (base["sid"] != y["sid"])
    equal((y["dist"] > base["dist"]).any(), False)
    equal((~changed & (y["dist"] != base["dist"])).any(), False)
    return changed


def paired(a, b, ref):
    known = (a >= 0) & (b >= 0) & (ref >= 0)
    loss = (a != ref) & known
    new = (b != ref) & known
    corrected = loss & ~new
    wrong = new & ~loss
    shift = (a != b) & (a >= 0) & (b >= 0)
    gain = loss.astype(int) - new
    equal(gain, corrected.astype(int) - wrong)
    equal(
        gain.sum(),
        np.sum(2 * (b[shift & known] == ref[shift & known]).astype(int) - 1),
    )
    uncertain = ~known & ~((a == b) & (a >= 0))
    return dict(
        gain=gain,
        corrected=corrected,
        newWrong=wrong,
        persistent=loss & new,
        fixedSky=corrected & (ref == 1),
        fixedCapture=corrected & (ref == 0),
        wrongSky=wrong & (b == 1),
        wrongCapture=wrong & (b == 0),
        gainLow=gain - uncertain,
        gainHigh=gain + uncertain,
        unknown=~known,
    )


def geometry(states, ref, direction, methods, klist):
    baseline = states[0]
    alpha = [c.angle(y, ref, direction) for y in states]
    vis = [c.d.visible(y["code"]) for y in states]
    truth = c.d.visible(ref)
    result = {}
    local = {}
    for k in klist:
        ids = [0] + [methods.index(a + str(k)) for a in "EMU"]
        joint = np.all(np.isfinite([alpha[i] for i in ids]), axis=0)
        union = np.zeros(len(ref), bool)
        for i in ids:
            y = states[i]
            old = alpha[0]
            new = alpha[i]
            own = np.isfinite(new)
            both = own & np.isfinite(old)
            closer = both & (y["dist"] < baseline["dist"])
            high = closer & (baseline["extent"] > 2 * np.pi)
            changed = changes(baseline, y)
            unknown = (vis[i] < 0) | (vis[0] < 0)
            shift = (vis[i] != vis[0]) & ~unknown
            equal((shift & ~changed).any(), False)
            union |= shift | unknown
            name = methods[i]
            mass = dict(
                H=(vis[i] != truth) & (vis[i] >= 0) & (truth >= 0),
                falseSky=(vis[i] == 1) & (truth == 0),
                falseCapture=(vis[i] == 0) & (truth == 1),
                ownSky=own,
                ownSq=np.where(own, new**2, 0),
                pairSky=both,
                pairSq=np.where(both, new**2, 0),
                pairOldSq=np.where(both, old**2, 0),
                skyGained=own & ~both,
                skyLost=~own & np.isfinite(old),
                closer=closer,
                worse=closer & (new > old),
                high=high,
                highBetter=high & (new < old),
                changed=changed,
                changedVisibility=shift,
                predictionUnknown=unknown,
                **paired(vis[0], vis[i], truth),
            )
            if i or k == klist[0]:
                result[name] = {key: x.mean() for key, x in mass.items()}
            result[name]["joint" + str(k)] = joint.mean()
            result[name]["jointSq" + str(k)] = np.where(joint, new**2, 0).mean()
            if i:
                local[name] = shift | unknown
        local["union" + str(k)] = union
        for i in ids[2:]:
            contrast = paired(vis[i], vis[ids[1]], truth)
            result[methods[i] + "-E"] = {
                key: y.mean() for key, y in contrast.items()
            }
    local["unionAll"] = np.any(list(local.values()), axis=0)
    return result, {key: int(y.sum()) for key, y in local.items()}


def validate_changes(base, y, parent, x, extra):
    # Recompute every new distance with the production displacement grouping.
    if not len(extra):
        return
    offset = h.positions(np.array([parent])) - h.positions(
        extra[:, 0].astype(int)
    )
    delta = x[:, None, :] - extra[None, :, 2:] + offset
    nearest = np.min((delta**2).sum(-1), axis=1)
    equal(y["dist"], np.minimum(base["dist"], nearest))
    changed = changes(base, y)
    equal(changed[nearest > base["dist"]], False)
    equal(changed[nearest < base["dist"]], True)


def reconstruct(out, p, m, s):
    import pandas as pd

    beams = load_base()
    added = study(m, s)
    sets = prefixes(m)
    methods = list(sets)
    frames = [
        c.Search(r.union_frame(beams, added, ids, p["mask"]))
        for ids in sets.values()
    ]
    extra = [np.asarray(m["identities"])[ids] for ids in sets.values()]
    locations = [np.asarray(m["keys"])[ids] / 6 for ids in sets.values()]
    shape = (8, len(s["parents"]), len(methods), 4, 3)
    Q = np.empty(shape)
    R = np.full((8, len(s["parents"]), 1, 4, 3), np.nan)
    banks = np.empty((2, *shape))
    measures = []
    local = []
    flags = []
    for t, parent in enumerate(s["parents"]):
        center = h.positions(np.array([parent]))
        active = [
            np.any(np.linalg.norm(loc - center, axis=1) <= 4 + 1.0e-12)
            for loc in locations
        ]
        area = p["area"][np.searchsorted(p["parent"], parent)]
        for j in range(8):
            ch = s["chunks"][8 * t + j]
            data = valid_reference(s, ch)
            ref = v.reference_outcomes(data, conservative=True)
            direction = data["SkyDirection"]
            if np.isin(ref, [v.SKY, v.CAPTURED_OUTCOME]).all():
                R[j, t, 0] = area * c.intensity(ref, direction).mean(0)
            else:
                flags.append(
                    dict(parent=parent, j=j, counts=np.bincount(ref).tolist())
                )
            for purpose in range(3):
                x = (
                    data["Launches"][:, 1:]
                    if purpose == 0
                    else points(purpose, j, parent)
                )
                base = frames[0].evaluate(parent, x)
                states = [base]
                for i in range(1, len(methods)):
                    y = (
                        frames[i].evaluate(parent, x, base)
                        if active[i]
                        else base
                    )
                    if purpose == 0:
                        validate_changes(base, y, parent, x, extra[i])
                    states.append(y)
                target = Q if purpose == 0 else banks[purpose - 1]
                target[j, t] = area * np.array(
                    [y["values"].mean(0) for y in states]
                )
                if purpose == 0:
                    result, bits = geometry(
                        states, ref, direction, methods, m["costs"]
                    )
                    local.append(dict(parent=parent, j=j, **bits))
                    for label, values in result.items():
                        measures.append(
                            dict(parent=parent, j=j, method=label, **values)
                        )
        if t % 10 == 0:
            print("scored", t + 1, v._peak_memory(), flush=True)
    direct, cv, control = c.gains(*banks, Q, R)
    np.savez(
        out / "flux.npz",
        methods=methods,
        parents=s["parents"],
        skies=c.SKIES,
        Q=Q,
        R=R,
        banks=banks,
        Rcv=control,
        direct=direct,
        cv=cv,
    )
    pd.DataFrame(measures).to_csv(out / "nodes.csv", index=False)
    pd.DataFrame(local).to_csv(out / "localization.csv", index=False)
    c.d.dump(out / "incomplete.json", flags)


def estimate(s, values, denom, details=False):
    """Linearized design estimator. Inputs have axes sampled parent, draw."""
    parents = np.array(s["parents"])
    groups = blocks(parents)
    terms = []
    records = []
    units = []
    df = 7
    for row in s["strata"]:
        N, n = row["Nh"], row["nh"]
        y = np.stack([values[groups[b]].sum(0) for b in row["chosen"]])
        terms.append((N, y))
        if N > n:
            df = min(df, n - 1)
        if details:
            mean, var, noise = h.variance([(N, y)], denom)
            records.append(
                dict(
                    code=str(row["code"]),
                    N=N,
                    n=n,
                    contribution=mean,
                    variance=var,
                    conditional=noise,
                    nonzero=int((y.mean(1) != 0).sum()),
                )
            )
            for b, z in zip(row["chosen"], y):
                units.append(
                    dict(
                        block=b,
                        code=str(row["code"]),
                        pi=n / N,
                        contribution=N / n * z.mean() / denom,
                        drawVar=z.var(ddof=1) / 8,
                    )
                )
    mean, var, noise = h.variance(terms, denom)
    se = np.sqrt(var)
    normal = 1.959963984540054 * se
    critical = c.t.ppf(0.975, df) * se
    out = dict(
        N=denom,
        mean=mean,
        se=se,
        variance=var,
        conditional=noise,
        spatial=var - noise,
        negativeSpatial=var < noise,
        lo=mean - normal,
        hi=mean + normal,
        df=df,
        tLo=mean - critical,
        tHi=mean + critical,
    )
    return (out, records, units) if details else out


def classify(est, complete):
    if not complete:
        return "unresolved"
    if est["se"] > 0:
        if min(est["lo"], est["tLo"]) > 0:
            return "improvement"
        if max(est["hi"], est["tHi"]) < 0:
            return "deterioration"
    return "inconclusive"


def summarize(out, p, m, s):
    import pandas as pd

    geo = pd.read_csv(out / "nodes.csv", float_precision="round_trip")
    archive = dict(np.load(out / "flux.npz"))
    methods = list(archive["methods"])
    equal(methods, list(prefixes(m)))
    ids = np.searchsorted(p["parent"], s["parents"])
    equal(p["parent"][ids], s["parents"])
    e, other = p["E"], p["M"]
    domains = dict(
        all=np.ones(len(e), bool),
        E=e,
        M=other,
        both=e & other,
        neither=~e & ~other,
        unselectedE=~e,
        unselectedM=~other,
        Eonly=e & ~other,
        Monly=other & ~e,
    )
    outcomes = []
    contributions = []
    influence = []
    photometry = []
    angles = []
    frames = {
        tag: group.sort_values(["parent", "j"])
        for tag, group in geo.groupby("method")
    }

    def field(tag, key):
        data = frames[tag]
        equal(data.parent.to_numpy().reshape(-1, 8)[:, 0], s["parents"])
        return data[key].to_numpy().reshape(-1, 8)

    N = len(e)
    weights = np.zeros(len(s["parents"]))
    for row in s["strata"]:
        weights[np.isin(np.array(s["parents"]) // 2, row["chosen"])] = (
            1 / row["pi"]
        )
    equal((weights >= 1).all(), True)

    def total(x):
        return weights @ x.mean(1)

    def mean(tag, key):
        return total(field(tag, key)) / N

    for tag in methods:
        row = dict(method=tag, N=N)
        for key in (
            "ownSky",
            "ownSq",
            "pairSky",
            "pairSq",
            "pairOldSq",
            "skyGained",
            "skyLost",
            "closer",
            "worse",
            "high",
            "highBetter",
            "changed",
            "changedVisibility",
            "predictionUnknown",
        ):
            row[key] = mean(tag, key)
        for k in m["costs"]:
            if tag == "B" or tag[1:] == str(k):
                row["joint" + str(k)] = mean(tag, "joint" + str(k))
                row["jointSq" + str(k)] = mean(tag, "jointSq" + str(k))
                row["jointRMS" + str(k)] = np.sqrt(
                    c.ratio(row["jointSq" + str(k)], row["joint" + str(k)])
                )
        row["ownRMS"] = np.sqrt(c.ratio(row["ownSq"], row["ownSky"]))
        row["pairRMS"] = np.sqrt(c.ratio(row["pairSq"], row["pairSky"]))
        row["pairBRMS"] = np.sqrt(c.ratio(row["pairOldSq"], row["pairSky"]))
        row["worseFraction"] = c.ratio(row["worse"], row["closer"])
        row["highBetterFraction"] = c.ratio(row["highBetter"], row["high"])
        angles.append(row)
    for tag in frames:
        if tag.endswith("-E"):
            before = tag[:-2]
            after = "E" + before[1:]
        else:
            before, after = "B", tag
        raw = field(tag, "gain")
        missing = field(tag, "unknown")
        equal(raw, field(tag, "corrected") - field(tag, "newWrong"))
        if not missing.any():
            equal(raw, field(before, "H") - field(after, "H"))
        for domain, keep in domains.items():
            count = int(keep.sum())
            member = keep[ids, None]
            if count == 0:
                continue

            def restrict(x):
                return np.where(member, x, 0.0)

            x = restrict(raw)
            b = restrict(field(before, "H"))
            base = total(b) / count
            est, terms, units = estimate(s, x, count, True)
            info = dict(
                method=tag, domain=domain, comparator=before, repair=after
            )
            for collection, items in (
                (contributions, terms),
                (influence, units),
            ):
                collection.extend(dict(**info, **row) for row in items)
            extra = {
                key: total(restrict(field(tag, key))) / count
                for key in (
                    "corrected",
                    "newWrong",
                    "persistent",
                    "fixedSky",
                    "fixedCapture",
                    "wrongSky",
                    "wrongCapture",
                    "unknown",
                    "gainLow",
                    "gainHigh",
                )
            }
            complete = extra["unknown"] == 0 and member.any()
            relative = c.ratio(est["mean"], base) if complete else np.nan
            rel = estimate(s, x - relative * b, count)
            relse = c.ratio(rel["se"], base)
            outcomes.append(
                dict(
                    **info,
                    **est,
                    **extra,
                    sampled=int(member.sum()),
                    lossBefore=base,
                    lossAfter=total(restrict(field(after, "H"))) / count,
                    relative=relative,
                    relativeSE=relse,
                    relativeLo=relative - 1.95996398454 * relse,
                    relativeHi=relative + 1.95996398454 * relse,
                    decision=classify(est, complete),
                )
            )
            for k, sky in enumerate(c.SKIES):

                def contrast(style):
                    a = archive[style]
                    return restrict(
                        (
                            a[:, :, methods.index(after), k]
                            - a[:, :, methods.index(before), k]
                        ).T
                    )

                cv = contrast("cv")
                direct = contrast("direct")
                valid = np.isfinite(cv).all() and member.any()
                summary = estimate(s, cv, count)
                check = estimate(s, direct, count)
                photometry.append(
                    dict(
                        **info,
                        sky=sky,
                        **summary,
                        direct=check["mean"],
                        directSE=check["se"],
                        missingParents=int((~np.isfinite(cv).all(1)).sum()),
                        sampled=int(member.sum()),
                        decision=classify(summary, valid),
                    )
                )
    for file, records in [
        ("visibility", outcomes),
        ("geometry", angles),
        ("strata", contributions),
        ("influence", influence),
        ("photometry", photometry),
    ]:
        pd.DataFrame(records).to_csv(out / (file + ".csv"), index=False)
    local = pd.read_csv(out / "localization.csv")
    counts = local.drop(columns=["parent", "j"]).sum()
    pd.DataFrame(
        dict(rays=counts, fraction=counts / (len(local) * 512))
    ).to_csv(out / "savings.csv")
    pd.DataFrame(
        dict(
            parent=s["parents"],
            block=np.array(s["parents"]) // 2,
            pi=1 / weights,
            E=e[ids],
            M=other[ids],
            near=p["near"][p["parent"][ids]],
        )
    ).to_csv(out / "members.csv", index=False)
    print(
        pd.DataFrame(outcomes)
        .query("domain=='all'")[
            ["method", "mean", "se", "lo", "hi", "tLo", "tHi", "decision"]
        ]
        .to_string(index=False),
        flush=True,
    )


def figures(out, m):
    import matplotlib
    import pandas as pd

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    vis = pd.read_csv(out / "visibility.csv")
    photo = pd.read_csv(out / "photometry.csv")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    costs = m["costs"]
    for ax, table, ylabel, title, factor in [
        (axes[0], vis, "Mismatch removed per million", "Visibility", 1.0e6),
        (
            axes[1],
            photo[photo.sky == "texture"],
            "Squared flux gain per parent × 10¹⁵",
            "Texture (exploratory)",
            1.0e15,
        ),
    ]:
        ax.axhline(0, c=".35", lw=1, ls="--")
        ax.grid(axis="y", alpha=0.18)
        for i, (arm, color, marker) in enumerate(
            zip("EMU", ["#ad4422", "#135f90", "#187661"], "os^")
        ):
            labels = ["B"] + [arm + str(x) for x in costs]
            sub = table[table.domain == "all"].set_index("method").loc[labels]
            x = np.arange(len(labels)) + (i - 1) * 0.08
            ax.errorbar(
                x,
                sub["mean"] * factor,
                yerr=(sub.hi - sub["mean"]) * factor,
                color=color,
                marker=marker,
                capsize=4,
                label=arm,
            )
        ax.set_title(title, loc="left")
        ax.set_xticks(np.arange(len(labels)), [0] + costs)
        ax.set_xlabel("Added launches per arm")
        ax.set_ylabel(ylabel)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].legend(frameon=False, ncol=3)
    fig.savefig(out / "cost.png", dpi=170)
    plt.close(fig)


def analyze():
    m, s = checked()
    p = pop()
    out = ROOT / "results"
    out.mkdir()
    reconstruct(out, p, m, s)
    summarize(out, p, m, s)
    figures(out, m)
    print("peak", v._peak_memory())


def dispatch(command):
    if command == "tangents":
        return tangents()
    if command in ("references", "resume"):
        return references(command == "resume")
    with c.d.offline():
        if command == "population":
            return population()
        if command == "plan":
            return plan()
        if command == "sample":
            return sample()
        if command == "analyze":
            return analyze()
    raise ValueError(command)


if __name__ == "__main__":
    main(sys.argv[1])
