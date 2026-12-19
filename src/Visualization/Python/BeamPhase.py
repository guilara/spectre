# Distributed under the MIT License.
# See LICENSE.txt for details.

"""P7A.2c. Frozen C prefixes with independent rotated reference rays."""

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

from spectre.Visualization import BeamCalibration as calibration
from spectre.Visualization import BeamRepair as r
from spectre.Visualization import BeamReversal as d
from spectre.Visualization import BeamValidation as v

ROOT = Path("out/repair7a2c/run1")
REQUEST = "out/validation5b/C_request.h5"
STAGES = ((8, 0.5, 1), (8, 0.25, 2), (8, 0.75, 2), (16, 0.5, 3))
BUDGET = 24192
METHODS = [(a, k) for a in d.ARMS for k in (26, 52, 66)] + [("M-risk", 104)]
POOLS = {
    8: {
        "half-pool": [0, 0.5],
        "full": [0, 0.25, 0.5, 0.75],
        "rotated": [0.25, 0.5, 0.75],
    },
    16: {"full": [0, 0.5], "rotated": [0.5]},
}
TOL = 1.0e-12


def sign(x):
    if x is None or not np.isfinite(x) or abs(x) <= TOL:
        return 0
    return 1 if x > 0 else -1


def rotate(n, s):
    p, w = r.quadrature_nodes(n, 2 * n, 2.0)
    if s == 0:
        return p, w
    a = s * np.pi / n
    return p @ np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]]), w


def interleave(n, phases):
    nodes, weights = zip(*(rotate(n, s) for s in phases))
    xy = np.concatenate([x.reshape(n, -1, 2) for x in nodes], 1)
    w = np.concatenate([x.reshape(n, -1) for x in weights], 1)
    m = xy.shape[1]
    radians = 2 * np.pi / m
    angles = np.arctan2(xy[:, :, 1], xy[:, :, 0])
    order = np.sort(np.mod(angles + 0.5 * radians, 2 * np.pi), axis=1)
    close(
        order / radians,
        np.broadcast_to(np.arange(m) + 0.5, order.shape),
        atol=2e-13,
        rtol=0,
    )
    direct, dw = r.quadrature_nodes(n, m, 2.0)
    close(
        np.linalg.norm(xy.reshape(-1, 2), axis=1),
        np.linalg.norm(direct, axis=1),
        rtol=0,
        atol=2e-15,
    )
    close(w.ravel(), dw, rtol=0, atol=2.0e-15)
    return dict(radial=n, azimuth=m, origin=0, freshOrigin=radians / 2)


def launches(parents, nodes):
    return v._canonical(
        np.column_stack(
            [np.repeat(parents, len(nodes)), np.tile(nodes, (len(parents), 1))]
        ),
        3,
    )


def load():
    plan = r.read_plan(str(d.ROOT / "C_plan.json"))
    equal(plan["PlanDigest"], d.DIGEST)
    req = v.read_request(REQUEST)
    equal(req.request_digest, plan["Inputs"]["Request"]["RequestDigest"])
    equal(req.filter_radius, 2.0)
    beams = d.load_beams(
        [
            "out/beam_comparison/Beam_beams" + suffix + ".h5"
            for suffix in ("", "_batch1")
        ]
    )
    r.check_baseline(plan, beams)
    equal(beams.num_rows, 16640)
    equal(list(beams.batches), [0, 1])
    study = r.read_study_rows(plan, [str(d.ROOT / "C_rows")])
    equal(len(study.available), 391)
    keys = r.plan_launches(plan)["Keys"]
    equal(len(np.unique(keys, axis=0)), 391)
    for arm, k in METHODS:
        ids = r._launch_ids(plan, arm, k)
        equal(len(set(ids)), k)
        equal(keys[ids], plan["Arms"][arm]["Launches"][:k])
    return plan, req, beams, study


def phase_zero(plan, req, beams, study):
    # Preserve the archived parent decisions even in the verification pass.
    def frozen(rule, features, masks):
        name = next(n for n, x in r.RULES.items() if x == rule)
        return np.isin(features.parents, plan["Screening"]["Selected"][name])

    def references():
        return v.read_reference_files(
            ["out/validation5b/C_rays"], req.ray_fingerprint
        )

    with patch.object(calibration, "parent_selection", frozen):
        summary, parents, records, nodes = r.score_repair(
            plan, req, beams, study, references, r.SKIES, node_data=True
        )
    old = json.loads((d.ROOT / "C_full_summary.json").read_text())
    for k in old:
        if k != "Timing":
            d.check(old[k], summary[k])
    d.check(json.loads((d.ROOT / "C_full_parents.json").read_text()), parents)
    pd.testing.assert_frame_equal(
        pd.read_csv(d.ROOT / "C_full_arms.csv"),
        pd.DataFrame(records),
        check_dtype=False,
        atol=1.0e-14,
        rtol=1.0e-11,
    )
    with h5py.File(d.ROOT / "C_full_nodes.h5") as h:
        equal(h.attrs["PlanDigest"], d.DIGEST)
        for group, data in nodes.items():
            for field, x in data.items():
                equal(h[group][field][()], x)
    image = r.render_production(beams, v.white_sky, (16, 32))
    good = image.rows["BeamValid"]
    equal(np.isfinite(image.footprints["AngularJacobian"][good]).all(), True)
    print(
        "Verified", len(nodes), "groups, invalid trusted matrices 0", flush=True
    )
    return references()


def manifest(plan, req, beams, study):
    parents = plan["Cohort"]["Parents"]
    equal(sorted(set(req.parents) - set(parents)), [3381])
    equal(len(parents), 27)
    anchor = set()
    for t in [beams.arrays, study.arrays]:
        ray = t["RayIndex"].astype(int)
        anchor.update(
            map(tuple, np.c_[ray % 128, ray // 128] + t["PixelOffset"])
        )

    def positions(x):
        return set(
            map(
                tuple,
                r.node_positions(parents, x, req.resolution).reshape(-1, 2),
            )
        )

    planning = positions(rotate(16, 0)[0])
    entries = []
    chunks = []
    tables = []
    for n, s, stage in STAGES:
        x, w = rotate(n, s)
        table = launches(parents, x)
        tables.append(table)
        loc = positions(x)
        entries.append(
            dict(
                n=n,
                phase=s,
                stage=stage,
                offsets=x,
                weights=w,
                rows=len(table),
                anchorHits=sorted(loc & anchor),
                planningHits=sorted(loc & planning),
            )
        )
        for start in range(0, len(table), 576):
            part = table[start : start + 576]
            chunks.append(
                dict(
                    id=len(chunks),
                    stage=stage,
                    entry=len(entries) - 1,
                    start=start,
                    count=len(part),
                    digest=v.launch_digest(part, req.ray_fingerprint),
                )
            )
    equal(len(v.unique_launches(np.concatenate(tables))), BUDGET)
    body = v._jsonable(
        dict(
            schema="C phase study v1",
            plan=d.DIGEST,
            parents=parents,
            request=req.request_digest,
            rayKey=req.ray_key,
            fingerprint=req.ray_fingerprint,
            cacheKey=req.cache_key,
            settings=plan["Inputs"]["BeamSettings"],
            methods=METHODS,
            primary=66,
            threshold=TOL,
            order="target,ring,azimuth",
            entries=entries,
            chunks=chunks,
            maximum=BUDGET,
            interleaved=[
                interleave(n, ph)
                for n in POOLS
                for name, ph in POOLS[n].items()
                if name != "rotated"
            ],
        )
    )
    return dict(body, digest=r._sha256_json(body))


def table(m, c):
    e = m["entries"][c["entry"]]
    x = launches(m["parents"], e["offsets"])[
        c["start"] : c["start"] + c["count"]
    ]
    equal(v.launch_digest(x, m["fingerprint"]), c["digest"])
    return x


def path(root, c):
    return root / f"ordinary_{c['id']:03d}.h5"


def validate(file, m, c):
    attrs, data = v.read_reference_chunk(str(file))
    equal(attrs["RayKey"], m["rayKey"])
    equal(attrs["ChunkIndex"], c["id"])
    equal(attrs["LaunchDigest"], c["digest"])
    equal(data["Launches"], table(m, c))
    return data


def acquire(req):
    import spectre.RayTracer as rt
    from spectre.Visualization.RenderBlackHole import scene_camera

    rt.initialize(num_threads=6)
    cam = scene_camera(
        mass=1.0,
        spin=0.5,
        distance=50.0,
        inclination=90.0,
        azimuth=None,
        bl_radial_direction=False,
        velocity=None,
        observer=None,
        projection="perspective",
        fov=30.0,
        angular_extent=(360.0, 180.0),
        resolution=(128, 96),
    )
    tracer = v.ReferenceRayTracer(
        rt.KerrSchild(mass=1.0, spin=[0.0, 0.0, 0.5]),
        replace(cam, mass=1.0, spin=0.5).make_camera(integration_time=500.0),
        req.metadata,
    )
    v.check_live_configuration(req, tracer.metadata())
    return tracer


def run_chunk(root, m, c, cache, factory):
    file = path(root, c)
    ticket = file.with_suffix(".reserved")
    if ticket.exists():
        equal(ticket.read_text(), m["digest"])
    if file.exists():
        validate(file, m, c)
        if not ticket.exists():
            raise ValueError("Missing reservation")
        return 0
    if ticket.exists():
        raise ValueError("Interrupted attempt, no automatic retry")
    x = table(m, c)
    found, result = cache.get(x)
    todo = x[~found]
    if len(todo):
        tracer = factory()
    # Reserve before calling. A crashed worker still consumes its slot.
    with ticket.open("x") as f:
        f.write(m["digest"])
        f.flush()
        os.fsync(f.fileno())
    start = time.perf_counter()
    if len(todo):
        traced = tracer.trace(
            todo[:, 0].astype(np.uint64), np.ascontiguousarray(todo[:, 1:])
        )
        for key, (shape, dtype) in v.RESULT_ARRAYS.items():
            result[key][~found] = np.asarray(traced[key], dtype=dtype).reshape(
                (len(todo),) + shape
            )
    tmp = file.with_suffix(".partial")
    v.write_reference_chunk(
        str(tmp),
        m["rayKey"],
        c["id"],
        dict(result, Launches=x, Reused=found),
        elapsed=time.perf_counter() - start,
    )
    validate(tmp, m, c)
    os.link(tmp, file)
    tmp.unlink()
    return len(todo)


def merged(root, m, chunks):
    files = []
    for c in chunks:
        file = path(root, c)
        equal(file.with_suffix(".reserved").read_text(), m["digest"])
        validate(file, m, c)
        files.append(str(file))
    lookup = v.read_reference_files(files, m["fingerprint"])
    equal(lookup.num_duplicates, 0)
    equal(len(lookup.rows), sum(c["count"] for c in chunks))
    return lookup


def execute(root, m, req, resume):
    cache = v.read_reference_files(
        ["out/validation5b/C_rays"], req.ray_fingerprint
    )
    live = []

    def factory():
        if not live:
            live.append(acquire(req))
        return live[0]

    if resume:
        for c in m["chunks"]:
            if path(root, c).exists():
                validate(path(root, c), m, c)
    elif list(root.glob("ordinary_*")):
        raise ValueError("Explicit resume required")
    total = 0
    for stage in (1, 2, 3):
        start = time.perf_counter()
        chunks = [c for c in m["chunks"] if c["stage"] == stage]
        count = sum(c["count"] for c in chunks)
        attempted = 0
        for c in chunks:
            work = run_chunk(root, m, c, cache, factory)
            attempted += work
            print(
                "worker=0 stage",
                stage,
                "chunk",
                c["id"],
                "attempted",
                work,
                "seconds",
                time.perf_counter() - start,
                flush=True,
            )
        lookup = merged(root, m, chunks)
        status = np.concatenate([x["RayStatus"] for x in lookup.tables])
        elapsed = time.perf_counter() - start
        total += attempted
        print(
            json.dumps(
                dict(
                    stage=stage,
                    requested=count,
                    reused=count - attempted,
                    attempted=attempted,
                    failed=int((status == 4).sum()),
                    statuses=np.bincount(status.astype(int)).tolist(),
                    remaining=0,
                    seconds=elapsed,
                    rate=attempted / elapsed,
                    peak=v._peak_memory(),
                    cumulative=total,
                )
            ),
            flush=True,
        )
    equal(total, sum(t.num_rays for t in live))
    merged(root, m, m["chunks"])
    print("attempted", total, "tangent=0")


def prefix(plan, arm, k):
    if (arm, k) not in METHODS:
        raise ValueError("Unplanned prefix")
    ids = r._launch_ids(plan, arm, k)
    equal(len(set(ids)), k)
    return ids


def pool(values):
    return np.concatenate(values, axis=1)


def normalized(weights):
    w = np.concatenate([x / x.sum() / len(weights) for x in weights])
    close(w.sum(), 1, rtol=0, atol=1e-14)
    return w


def main(command):
    with d.offline():
        inputs = load()
        m = manifest(*inputs)
        file = ROOT / "manifest.json"
        if command == "prepare":
            phase_zero(*inputs)
            with file.open("x") as stream:
                json.dump(m, stream, allow_nan=False, indent=1)
            print(m["digest"], m["interleaved"])
            return
        equal(json.loads(file.read_text()), m)
        if command == "analyze":
            analyze(inputs, m)
            return
    if command not in ("trace", "resume"):
        raise ValueError(command)
    execute(ROOT, m, inputs[1], command == "resume")


def samples(code, direction):
    return dict(
        vis=d.visible(code),
        code=code,
        direction=direction,
        valid=(code == v.SKY) & np.isfinite(direction).all(2),
    )


def reconstruct(inputs, m):
    plan, req, beams, study = inputs
    lookup = merged(ROOT, m, m["chunks"])
    cached = v.read_reference_files(
        ["out/validation5b/C_rays"], req.ray_fingerprint
    )
    parents = np.array(m["parents"])
    image = v.render_production(beams, v.white_sky, (16, 32))
    mask = r.frame_index(image).mask_code
    equal(mask[parents], np.zeros(len(parents)))
    area = image.pixel_solid_angle.ravel()[parents]
    equal(np.all(np.isfinite(area) & (area > 0)), True)
    states = {}
    complete = np.ones(len(parents), bool)
    with h5py.File(d.ROOT / "C_full_nodes.h5") as archive:
        for method in [None] + METHODS:
            ids = [] if not method else prefix(plan, *method)
            frame = r.union_frame(beams, study, ids, mask)
            for n, s in [(8, 0), (16, 0)] + [(n, s) for n, s, _ in STAGES]:
                offsets, w = rotate(n, s)
                if not method:
                    found, result = (lookup if s else cached).get(
                        launches(parents, offsets)
                    )
                    equal(found.all(), True)
                    shape = (len(parents), len(w))
                    ref = samples(
                        v.reference_outcomes(
                            result, found, conservative=True
                        ).reshape(shape),
                        result["SkyDirection"].reshape(shape + (3,)),
                    )
                    states[n, s] = {"ref": ref}
                    complete &= np.all(
                        (ref["code"] == v.CAPTURED_OUTCOME) | ref["valid"], 1
                    )
                    print(
                        "reference",
                        n,
                        s,
                        dict(
                            zip(
                                *np.unique(
                                    np.array(v.OUTCOMES)[ref["code"]],
                                    return_counts=True,
                                )
                            )
                        ),
                        flush=True,
                    )
                # Any existing same-parent winner is a valid upper bound.
                bound = r.nearest_owners(frame.index, parents, offsets)[
                    "Distance2"
                ]
                owner, _ = r.union_nearest(frame, parents, offsets, bound)
                state = samples(
                    d.variant_outcomes(owner, r.CONSERVATIVE), owner.direction
                )
                state.update(
                    ray=owner.ray_index,
                    sample=owner.sample_id,
                    dist=owner.distance2,
                    extent=owner.extent,
                    xy=d.physical(owner, 128),
                )
                if s == 0:
                    arm, k = method or ("U", 0)
                    tag = "common:104" if k == 66 else "nominal:" + str(k)
                    old = archive[f"{n}x{2*n}/{arm}/{tag}"]
                    for field, name in (
                        ("ray", "OwnerRayIndex"),
                        ("sample", "OwnerSampleId"),
                        ("code", "Outcome"),
                    ):
                        equal(state[field], old[name][()])
                states[n, s][method] = state
                complete &= np.all(
                    (state["code"] == v.CAPTURED_OUTCOME) | state["valid"], 1
                )
    return states, parents, area, complete


def intensity(x, sky):
    y = np.zeros_like(x["direction"])
    y[x["valid"]] = sky(x["direction"][x["valid"]])
    return y


def pooled(states, n, phases, key):
    return {
        field: pool([states[n, s][key][field] for s in phases])
        for field in states[n, phases[0]][key]
    }


def measure(plan, n, label, phases, method, states, parents, area, complete):
    arm, k = method
    meta = dict(n=n, phase=label, arm=arm, k=k)
    B, A, R = [pooled(states, n, phases, key) for key in (None, method, "ref")]
    w = normalized([rotate(n, s)[1] for s in phases])
    lam = np.broadcast_to(w, A["vis"].shape)
    close(lam.sum(), 27, atol=1e-13, rtol=0)
    mirror = r.mirror_weights(parents, np.ones(len(parents), bool), (128, 96))
    a, b, ref = [x["vis"] for x in (A, B, R)]
    mask = d.visibility(b, a, ref)
    change = (A["ray"] != B["ray"]) | (A["sample"] != B["sample"])
    equal(A["code"][~change], B["code"][~change])
    equal(A["direction"][~change], B["direction"][~change])
    _, strict = d.distance_change(B["dist"], A["dist"])

    def angle(x):
        joint = x["valid"] & R["valid"]
        alpha = np.full(joint.shape, np.nan)
        alpha[joint] = v.angle_between(
            x["direction"][joint], R["direction"][joint]
        )
        return alpha

    old, new = angle(B), angle(A)
    angular = d.angular(old, new, strict)
    extent = angular["closer"] & (B["extent"] > 2 * np.pi)
    scores = dict(
        **mask,
        **angular,
        changed=change,
        high=extent,
        highBetter=extent & (new < old),
        net=mask["corrected"].astype(float) - mask["newWrong"],
    )
    for tag, vis in (("B", b), ("A", a)):
        known = (vis >= 0) & (ref >= 0)
        scores[tag + "H"] = known & (vis != ref)
        scores[tag + "FalseSky"] = (vis == 1) & (ref == 0)
        scores[tag + "FalseCapture"] = (vis == 0) & (ref == 1)
        scores[tag + "Unknown"] = ~known
    close(
        (lam * mask["known"] * ((b != ref).astype(int) - (a != ref))).sum(1),
        (lam * scores["net"]).sum(1),
        atol=1e-14,
    )
    parent = dict(
        target=parents,
        area=area,
        mirror=mirror,
        complete=complete,
        selected=np.isin(parents, plan["Arms"][arm]["Targets"]),
    )
    rows = []
    keys = np.array(plan["Arms"][arm]["Launches"][:k])
    ranks = {tuple(key): i for i, key in enumerate(keys)}
    xy = A["xy"][change]
    integer = np.rint(xy * 6).astype(int)
    close(integer / 6, xy, rtol=0, atol=1e-13)
    win = np.array([ranks[tuple(x)] for x in integer], int)
    launch = dict(
        i=keys[:, 0],
        j=keys[:, 1],
        rank=np.arange(k) + 1,
        wins=np.bincount(win, minlength=k),
    )

    def by_launch(key, value):
        launch[key] = np.bincount(win, weights=value[change], minlength=k)

    for key, val in scores.items():
        parent[key] = (lam * val).sum(1)
        by_launch(key, lam * val)
    for weighting, omega in [
        ("raw", np.ones(len(parents))),
        ("mirror", mirror),
    ]:
        row = dict(
            meta,
            weighting=weighting,
            winners=len(set(win)),
            complete=int(complete.sum()),
            highCount=int(extent.sum()),
            highImproved=int((extent & (new < old)).sum()),
        )
        for key in scores:
            row[key] = omega @ parent[key]
        row["Gv"] = row["BH"] - row["AH"]
        row["minGv"] = row["Gv"] - row["AUnknown"]
        row["maxGv"] = row["Gv"] + row["BUnknown"]
        row["worseShare"] = d.ratio(row["worse"], row["closer"])
        for tag, alpha in (("B", old), ("A", new)):
            stats = r._angles(alpha, lam * omega[:, None], angular["joint"])
            row.update({tag + key: x for key, x in stats.items()})
        rows.append(row)
    mass = lam * area[:, None]
    for name, sky in r.SKIES.items():
        target = intensity(R, sky)
        reference = (mass[..., None] * target).sum(1)
        den = (reference**2).sum(1)
        parent[name + "Den"] = np.where(complete, den, np.nan)
        errors = []
        for tag, state in (("B", B), ("A", A)):
            u = intensity(state, sky) - target
            e, T, L = d.flux(u, mass)
            errors.append((u, e, T, L))
            if name == "white":
                close(
                    e[complete, 0],
                    (mass * (state["vis"] - ref)).sum(1)[complete],
                    atol=1e-16,
                )
            for channel in range(3):
                parent[name + "Ref" + str(channel)] = np.where(
                    complete, reference[:, channel], np.nan
                )
                parent[name + tag + str(channel)] = np.where(
                    complete, (reference + e)[:, channel], np.nan
                )
            for metric, x in {
                "T": T,
                "L": L,
                "Cancel": T - L,
                "Num": L**2,
            }.items():
                parent[name + tag + metric] = np.where(complete, x, np.nan)
        (u0, e0, t0, l0), (u1, e1, t1, l1) = errors
        credit = d.attribution(e0, e1, u1 - u0, mass * complete[:, None])
        close(
            credit.sum(1),
            np.where(complete, l0 * l0 - l1 * l1, 0),
            rtol=1e-10,
            atol=1e-22,
        )
        causes = dict(
            Visibility=a != b,
            Shared=(a == 1) & (b == 1) & (ref == 1),
            FalseSky=(a == 1) & (b == 1) & (ref == 0),
        )
        close(sum(credit * x for x in causes.values()), credit, atol=1e-22)
        for cause, inside in dict(causes, Credit=change).items():
            key = name + cause
            parent[key] = np.where(complete, (credit * inside).sum(1), np.nan)
            by_launch(key, credit * inside)
        close(launch[name + "Credit"].sum(), credit.sum(), atol=1e-22)
        for row, omega in zip(rows, [np.ones(len(parents)), mirror]):
            for suffix in ["Den", "ANum", "BNum", "Credit", *causes]:
                key = name + suffix
                row[key] = omega[complete] @ parent[key][complete]
            denominator = row[name + "Den"]
            for tag in ("A", "B"):
                base = name + tag
                square = d.ratio(row[base + "Num"], denominator)
                row[base + "R2"] = square
                row[base + "R"] = None if square is None else np.sqrt(square)
            row[name + "CancellationCases"] = int(
                (complete & (t1 < t0) & (l1 > l0)).sum()
            )
            row[name + "Gain"] = d.ratio(row[name + "Credit"], denominator)
            if name == "texture":
                row["Gt"] = row[name + "Gain"]
    for row in rows:
        row["vSign"] = (
            sign(row["Gv"]) if row["AUnknown"] + row["BUnknown"] == 0 else 0
        )
        row["tSign"] = sign(row["Gt"]) if complete.all() else 0
    return (
        rows,
        pd.DataFrame(parent).assign(**meta),
        pd.DataFrame(launch).assign(**meta),
        dict(changed=change, net=scores["net"], ref=ref, rank=win, weight=lam),
    )


def analyze(inputs, m):
    plan = inputs[0]
    states, parents, area, complete = reconstruct(inputs, m)
    rows, byparent, bylaunch, local = [], [], [], []
    archive = json.loads((d.ROOT / "C_full_summary.json").read_text())
    for n in POOLS:
        singles = sorted(s for size, s in states if size == n)
        groups = {str(float(s)): [s] for s in singles}
        for method in METHODS:
            arm, k = method
            individual = {}
            for label, phases in (groups | POOLS[n]).items():
                result, p, l, z = measure(
                    plan,
                    n,
                    label,
                    phases,
                    method,
                    states,
                    parents,
                    area,
                    complete,
                )
                if label in groups:
                    individual[phases[0]] = result
                    if k == 66:
                        node = r.node_positions(
                            parents, rotate(n, phases[0])[0], (128, 96)
                        )
                        rank = np.zeros_like(z["net"], int)
                        rank[z["changed"]] = z["rank"] + 1
                        local.append(
                            pd.DataFrame(
                                dict(
                                    n=n,
                                    arm=arm,
                                    phase=label,
                                    target=np.repeat(parents, node.shape[1]),
                                    x=node[..., 0].ravel(),
                                    y=node[..., 1].ravel(),
                                    rank=rank.ravel(),
                                    weight=z["weight"].ravel(),
                                    net=z["net"].ravel(),
                                    ref=z["ref"].ravel(),
                                )
                            )
                        )
                else:
                    for i, row in enumerate(result):
                        for field in ("BH", "AH", "Gv"):
                            close(
                                row[field],
                                np.mean(
                                    [individual[s][i][field] for s in phases]
                                ),
                                rtol=0,
                                atol=1e-13,
                            )
                if label == "0.0":
                    levels = archive["Quadratures"][f"{n}x{2*n}"]["Variants"][
                        r.CONSERVATIVE
                    ]["Arms"][arm]
                    for tag, key in [
                        ("B", "nominal:0"),
                        ("A", "common:104" if k == 66 else f"nominal:{k}"),
                    ]:
                        metrics = levels[key]["Groups"]["All"]
                        close(
                            result[0][tag + "H"],
                            metrics["Visibility"]["Total"],
                            atol=1e-13,
                        )
                        for sky in r.SKIES:
                            close(
                                result[0][sky + tag + "R"],
                                metrics["Flux"][sky]["RelativeL2"],
                                rtol=1e-11,
                                atol=1e-14,
                            )
                for row in result:
                    row["pool"] = label not in groups
                rows.extend(result)
                byparent.append(p)
                bylaunch.append(l)
    report = pd.DataFrame(rows)
    targets = pd.concat(byparent, ignore_index=True)
    # Preserve the three flux vectors and their changes from phase zero.
    ids = ["n", "arm", "k", "target"]
    baseline = targets[targets.phase == "0.0"].set_index(ids)
    differences = {}
    for sky in r.SKIES:
        for side in ("Ref", "B", "A"):
            cols = [sky + side + str(i) for i in range(3)]
            delta = (
                targets[cols].values
                - baseline.loc[
                    pd.MultiIndex.from_frame(targets[ids]), cols
                ].values
            )
            differences[sky + side + "Shift"] = np.linalg.norm(delta, axis=1)
    targets = pd.concat([targets, pd.DataFrame(differences)], axis=1)
    decisions = []
    for (arm, n, mode), group in report[
        (report.k == 66) & ~report.pool
    ].groupby(["arm", "n", "weighting"]):
        for end, flag in [("Gv", "vSign"), ("Gt", "tSign")]:
            initial = group.iloc[0][flag]
            reversals = group.loc[group[flag] * initial < 0, "phase"].tolist()
            decisions.append(
                dict(
                    arm=arm,
                    n=n,
                    weighting=mode,
                    endpoint=end,
                    minimum=group[end].min(),
                    maximum=group[end].max(),
                    reversals=reversals,
                    inconclusive=group.loc[group[flag] == 0, "phase"].tolist(),
                )
            )
    out = ROOT / sys.argv[2]
    out.mkdir()
    report.to_csv(out / "scores.csv", index=False)
    targets.to_csv(out / "parents.csv.gz", index=False)
    pd.concat(bylaunch).to_csv(out / "launches.csv", index=False)
    points = pd.concat(local, ignore_index=True)
    points.to_csv(out / "nodes.csv.gz", index=False)
    d.dump(
        out / "decisions.json",
        dict(
            manifest=m["digest"],
            excluded=parents[~complete],
            sensitivity=decisions,
        ),
    )
    figures(out, report, points, plan)
    print(
        "Complete",
        complete.sum(),
        "of",
        len(complete),
        "peak",
        v._peak_memory(),
    )


def figures(out, report, points, plan):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    subset = report[(report.k == 66) & (report.weighting == "raw")]
    colors = ["#12678a", "#c1532f"]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.5), layout="constrained")
    for j, (metric, title) in enumerate(
        [
            ("Gv", "Visibility gain"),
            ("Gt", "Texture gain in squared relative L2"),
        ]
    ):
        for col in range(2):
            ax = axes[j, col]
            ax.axhline(0, color="#414655", lw=0.9)
            ax.grid(axis="y", alpha=0.2)
            ax.set_title(title if not col else "Pooled nodes")
            for idx, arm in enumerate(d.ARMS):
                group = subset[subset.arm == arm]
                for n, marker in [(8, "o"), (16, "s")]:
                    data = group[group.n == n]
                    if not col:
                        single = data[~data.pool]
                        ax.plot(
                            single.phase.astype(float),
                            single[metric],
                            marker=marker,
                            color=colors[idx],
                            linestyle="-" if n == 8 else "--",
                            label=f"{arm} {n}×{2*n}",
                        )
                        ax.set_xticks(
                            [0, 0.25, 0.5, 0.75], ["0", "¼", "½", "¾"]
                        )
                    else:
                        values = data[data.pool]
                        pos = np.arange(len(values)) + (0 if n == 8 else 3)
                        ax.bar(
                            pos + 0.33 * (idx - 0.5),
                            values[metric],
                            width=0.32,
                            color=colors[idx],
                        )
                        ax.set_xticks(
                            np.arange(5),
                            ["8×32", "8×64", "8 rot.", "16×64", "16 rot."],
                        )
    axes[0, 0].legend(ncol=2, fontsize=8)
    axes[1, 0].set_xlabel("Rotation (azimuth steps)")
    fig.suptitle("66 launches per arm   /   positive values favor repair")
    fig.savefig(out / "gains.png", dpi=160)
    plt.close(fig)
    for arm, size, targets in [
        ("M-risk", 8, [5421, 6829, 4655, 7599]),
        ("M-risk", 16, [5038, 7214, 3132, 9148]),
        ("E-risk", 8, [3764, 3765, 8501, 9148]),
        ("E-risk", 16, [3135, 9151, 3008, 9280]),
    ]:
        phases = ["0.0", "0.25", "0.5", "0.75"] if size == 8 else ["0.0", "0.5"]
        fig, axes = plt.subplots(
            4,
            len(phases),
            figsize=(13 if size == 8 else 9, 13),
            layout="constrained",
        )
        u, vv = np.array(plan["Arms"][arm]["Launches"][:66]).T / 6
        for i, target in enumerate(targets):
            for j, s in enumerate(phases):
                ax = axes[i, j]
                x = points[
                    (points.n == size)
                    & (points.phase == s)
                    & (points.target == target)
                    & (points.arm == arm)
                ]
                for mask, color in [
                    (x.ref == 0, "#374357"),
                    (x.ref == 1, "#cbd2d9"),
                    ((x["rank"] > 0) & (x.net == 0), "#478bda"),
                    (x.net > 0, "#00865c"),
                    (x.net < 0, "#dc4937"),
                ]:
                    ax.scatter(
                        x.x[mask],
                        x.y[mask],
                        s=6 + 2300 * x.weight[mask],
                        c=color,
                    )
                ax.scatter(
                    u, vv, marker="*", s=95, c="#ffcf51", edgecolors="black"
                )
                a, b = target % 128, target // 128
                ax.set(
                    xlim=(a - 2.1, a + 2.1),
                    ylim=(b + 2.1, b - 2.1),
                    aspect="equal",
                    title=f"{target}    s={s}",
                )
        fig.suptitle(
            f"{arm}   /   {size}×{size*2}   /   green corrected · red new error"
            " · blue changed neutral · stars launches"
        )
        fig.savefig(out / (arm + str(size) + ".png"), dpi=140)
        plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1])
