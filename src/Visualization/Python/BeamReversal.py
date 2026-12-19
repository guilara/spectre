# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline P7A.2b replay. Run from the repository root with a fresh output path."""

import json
import sys
import traceback
from contextlib import ExitStack, contextmanager
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as equal

import spectre.RayTracer as rt
from spectre.Visualization import BeamRepair as r
from spectre.Visualization import BeamValidation as v
from spectre.Visualization.BeamNeighbors import variant_outcomes
from spectre.Visualization.BeamRefinement import load_beams

ROOT = Path("out/repair7a2")
DIGEST = "27e2d61735ad5919ece1ad4d97c9bdcb012d93c49930dd119ed8344f651d3e60"
GRIDS = ("16x32", "8x16")
EDGES = {
    "decrease": [0, 0.01, 0.05, 0.1, 0.25],
    "extent": [0.1, 1, np.pi, 2 * np.pi],
    "residual": [0.03, 0.1, 0.3, 1],
    "opposite": [0.1, 0.25, 0.5, 1],
}
ARMS = ("M-risk", "E-risk")


@contextmanager
def offline():
    with ExitStack() as stack:
        for name in (
            "initialize",
            "KerrSchild",
            "trace_beams",
            "trace_reference_rays",
            "trace_frame",
            "trace_light_beams",
            "beam_metadata",
        ):
            stack.enter_context(
                patch.object(
                    rt, name, side_effect=AssertionError(name), create=True
                )
            )
        yield


def dump(path, obj):
    path.write_text(json.dumps(r._jsonable(obj), indent=2, allow_nan=False))


def check(a, b):
    if isinstance(a, dict):
        equal(sorted(a), sorted(b))
        for k in a:
            check(a[k], b[k])
    elif isinstance(a, list):
        equal(len(a), len(b))
        for x, y in zip(a, b):
            check(x, y)
    elif isinstance(a, float):
        close(a, b, rtol=1e-11, atol=1e-14)
    else:
        equal(a, b)


def warning(out, plan, beams, req):
    def replay():
        return r.plan_repair(
            req,
            beams,
            cohort=r.read_cohort(
                "out/calibration7a1/C_summary.json", r.PRIMARY, (16, 32)
            ),
            cohort_source=plan["Cohort"]["Source"],
            request_path=plan["Inputs"]["Request"]["Path"],
        )

    try:
        with np.errstate(invalid="raise"):
            replay()
    except FloatingPointError as error:
        (out / "trap.txt").write_text(traceback.format_exc())
        frames = [
            f
            for f, _ in traceback.walk_tb(error.__traceback__)
            if f.f_code.co_name == "central_footprints"
        ]
        local = frames[-1].f_locals
        rows = local["rows"]
        idx = local["center"]
        mat = local["footprints"]["AngularJacobian"][idx]
        missing = ~np.isfinite(mat).all(axis=(1, 2))
        bad = idx[missing]
        table = pd.DataFrame(
            {
                key: rows[key][bad]
                for key in ("RayIndex", "SampleId", "RayStatus", "BeamValid")
            }
        )
        table["finiteEntries"] = np.isfinite(mat[missing]).sum((1, 2))
        table["target"] = table.RayIndex.isin(plan["Cohort"]["Parents"])
        table.to_csv(out / "unavailable.csv", index=False)
        equal(local["valid"][missing].sum(), 0)
        equal(table.BeamValid.sum(), 0)
    else:
        raise ValueError("determinant warning not reproduced")
    original = np.linalg.det

    def finite_det(x):
        if x.ndim != 3 or np.isfinite(x).all():
            return original(x)
        equal(x, mat)
        result = np.full(len(x), np.nan)
        result[~missing] = original(x[~missing])
        return result

    with (
        patch.object(np.linalg, "det", finite_det),
        np.errstate(invalid="raise"),
    ):
        regenerated = replay()
    equal(regenerated["PlanDigest"], DIGEST)
    r.write_plan(regenerated, str(out / "replay_plan.json"))
    return (
        table.groupby(["RayStatus", "BeamValid", "finiteEntries"])
        .size()
        .reset_index(name="rows")
        .to_dict("records")
    )


def verify(out):
    plan = r.read_plan(str(ROOT / "C_plan.json"))
    equal(plan["PlanDigest"], DIGEST)
    beams = load_beams(
        [
            "out/beam_comparison/Beam_beams" + suffix + ".h5"
            for suffix in ("", "_batch1")
        ]
    )
    equal(beams.num_rows, 16640)
    equal(list(beams.batches), [0, 1])
    req = r.read_request("out/validation5b/C_request.h5")
    equal(plan["Cohort"]["MaskedRequestParents"], [3381])
    equal(len(plan["Cohort"]["Parents"]), 27)
    equal(
        plan["Screening"]["Overlap"], dict(Both=9, MOnly=4, EOnly=4, Neither=10)
    )
    bad = warning(out, plan, beams, req)
    study = r.read_study_rows(plan, [str(ROOT / "C_rows")])
    keys = r.plan_launches(plan)["Keys"]
    equal(len(set(map(tuple, keys))), 391)
    equal(len(study.available), 391)
    lookup = r.read_reference_files(
        ["out/validation5b/C_rays"], req.ray_fingerprint
    )
    summary, parents, records, nodes = r.score_repair(
        plan, req, beams, study, lambda: lookup, r.SKIES, node_data=True
    )
    saved = json.loads((ROOT / "C_full_summary.json").read_text())
    for k in saved:
        if k != "Timing":
            check(saved[k], summary[k])
    check(json.loads((ROOT / "C_full_parents.json").read_text()), parents)
    equal(summary["Untraced"], [])
    pd.testing.assert_frame_equal(
        pd.read_csv(ROOT / "C_full_arms.csv"),
        pd.DataFrame(records),
        check_dtype=False,
        atol=1e-14,
        rtol=1e-11,
    )
    equal(
        (ROOT / "C_full_table.txt").read_text().splitlines(),
        r.summary_table(summary, plan),
    )
    with h5py.File(ROOT / "C_full_nodes.h5") as h:
        equal(h.attrs["PlanDigest"], DIGEST)
        for path, data in nodes.items():
            equal(sorted(h[path]), sorted(data))
            for key, array in data.items():
                equal(h[path][key][()], array)
    dump(
        out / "checks.json",
        dict(
            plan=DIGEST,
            groups=len(nodes),
            rows=len(study.available),
            unavailable=bad,
            integrations=0,
            matched=[
                "plan",
                "summary except Timing",
                "parents",
                "arms",
                "table",
                "nodes",
            ],
        ),
    )
    return plan, beams, req, study, lookup, summary, nodes


def visibility(old, new, ref):
    # +1 sky, 0 captured, -1 unknown
    a = (old >= 0) & (ref >= 0)
    b = (new >= 0) & (ref >= 0)
    both = a & b
    wrong = old != ref
    error = new != ref
    return dict(
        corrected=both & wrong & ~error,
        newWrong=both & ~wrong & error,
        persistent=both & wrong & error,
        correct=both & ~wrong & ~error,
        lost=a & ~b,
        restored=b & ~a,
        unknown=~b,
        known=both,
    )


def split(f, c):
    w, fnet = f
    z, cnet = c
    a = fnet / w if w else None
    b = cnet / z if z else None
    weight = rate = single = 0.0
    if w and z:
        weight = (w - z) * (a + b) / 2
        rate = (w + z) * (a - b) / 2
    else:
        single = fnet - cnet
    close(weight + rate + single, fnet - cnet, atol=1e-14)
    return dict(
        Wf=w,
        Wc=z,
        rf=a,
        rc=b,
        weight=weight,
        rate=rate,
        single=single,
        gap=fnet - cnet,
    )


def flux(u, mass):
    vector = (mass[..., None] * u).sum(axis=1)
    T = (mass * np.linalg.norm(u, axis=-1)).sum(axis=1)
    L = np.linalg.norm(vector, axis=-1)
    if np.any(T < L - 1e-15):
        raise ValueError("negative cancellation")
    return vector, T, L


def attribution(a, b, du, mass):
    return -mass * np.einsum("pc,pqc->pq", a + b, du)


def distance_change(before, after):
    d = before - after
    if np.any(d < -1e-14):
        raise ValueError("increasing distance")
    return d, d > 0


def visible(code):
    return np.where(v._VISIBILITY_KNOWN[code], v._VISIBLE[code].astype(int), -1)


def light(n, code):
    if not np.isin(code, [v.SKY, v.CAPTURED_OUTCOME]).all():
        raise ValueError("Incomplete support in C, stop attribution")
    result = {}
    for name, sky in r.SKIES.items():
        x = np.zeros_like(n)
        x[code == v.SKY] = sky(n[code == v.SKY])
        result[name] = x
    return result


def state(o, ref, refdir):
    code = variant_outcomes(o, r.CONSERVATIVE)
    trust = (code == v.SKY) & (ref == v.SKY)
    alpha = np.full(code.shape, np.nan)
    alpha[trust] = v.angle_between(o.direction[trust], refdir[trust])
    return dict(
        owner=o,
        code=code,
        vis=visible(code),
        alpha=alpha,
        light=light(o.direction, code),
    )


def physical(o, nx):
    return (
        np.stack([o.ray_index % nx, o.ray_index // nx], axis=-1)
        + o.owner_offset
    )


def changes(old, new):
    a, b = old["owner"], new["owner"]
    changed = (a.ray_index != b.ray_index) | (a.sample_id != b.sample_id)
    equal(a.direction[~changed], b.direction[~changed])
    equal(old["code"][~changed], new["code"][~changed])
    return changed


def angular(old, new, strict):
    joint = np.isfinite(old) & np.isfinite(new)
    return dict(
        joint=joint,
        closer=joint & strict,
        worse=joint & strict & (new > old),
        skyLost=np.isfinite(old) & ~joint,
        skyGained=np.isfinite(new) & ~joint,
        oldSq=np.where(joint, old**2, 0),
        newSq=np.where(joint, new**2, 0),
    )


def ratio(a, b):
    return a / b if b else None


def compare(ctx, old, new, kind):
    f, geom, ref, sky, keys, selected, label, mirror, orders = ctx
    grid, arm, k = label
    w = f.lam
    area = geom.solid_angle
    mass = w * area[:, None]
    a, b = old["owner"], new["owner"]
    ch = changes(old, new)
    decrease, strict = distance_change(
        np.sqrt(a.distance2), np.sqrt(b.distance2)
    )
    equal(strict & ~ch, np.zeros_like(ch))
    before, after = old["vis"], new["vis"]
    masks = visibility(before, after, ref)
    net = masks["corrected"].astype(float) - masks["newWrong"]
    stats = angular(old["alpha"], new["alpha"], strict)
    p, q = np.where(ch)
    win = physical(b, 128)[ch]
    ij = np.rint(win * 6).astype(int)
    close(ij / 6, win, atol=1e-13, rtol=0)
    index = np.array([orders[tuple(x)] for x in ij], dtype=int)
    if len(index) and (max(index) > k or (kind == "step" and min(index) != k)):
        raise ValueError("prefix leak")
    data = dict(
        **masks,
        **stats,
        net=net,
        changed=ch,
        ties=ch & ~strict,
        changedKnown=ch & masks["known"],
        oldH=(before != ref) & masks["known"],
        newH=(after != ref) & masks["known"],
    )
    meta = dict(grid=grid, arm=arm, k=k, comparison=kind)
    row = dict(
        meta,
        n=len(p),
        closerCount=int(stats["closer"].sum()),
        worseCount=int(stats["worse"].sum()),
        incomplete=0,
    )
    parent = dict(
        target=f.parents, selected=selected, area=area, mirrorWeight=mirror
    )
    launch = dict(
        rank=np.arange(1, k + 1),
        i=keys[:k, 0],
        j=keys[:k, 1],
        wins=np.bincount(index, minlength=k + 1)[1:],
    )

    def group(name, x):
        parent[name] = x.sum(1)
        row[name] = float(x.sum())
        row["mirror_" + name] = float(mirror @ parent[name])
        launch[name] = np.bincount(index, weights=x[ch], minlength=k + 1)[1:]

    for name, x in data.items():
        group(name, w * x)
    close(row["oldH"] - row["newH"], row["net"], atol=1e-13)
    close(launch["net"].sum(), row["net"], atol=1e-13)
    row["worseShare"] = ratio(row["worse"], row["closer"])
    row["worseCountShare"] = ratio(row["worseCount"], row["closerCount"])
    for name in ("old", "new"):
        row[name + "RMS"] = np.sqrt(row[name + "Sq"] / row["joint"])
        row["mirror_" + name + "RMS"] = np.sqrt(
            row["mirror_" + name + "Sq"] / row["mirror_joint"]
        )
    coords = r.node_positions(f.parents, geom.nodes, f.resolution)[ch]
    xy = physical(a, 128)[ch]
    details = dict(
        target=f.parents[p],
        node=q,
        x=coords[:, 0],
        y=coords[:, 1],
        weight=w[ch],
        selected=selected[p],
        oldRay=a.ray_index[ch],
        oldSample=a.sample_id[ch],
        oldX=xy[:, 0],
        oldY=xy[:, 1],
        i=ij[:, 0],
        j=ij[:, 1],
        rank=index,
        oldDistance=np.sqrt(a.distance2[ch]),
        newDistance=np.sqrt(b.distance2[ch]),
        tie=~strict[ch],
        oldTies=a.tie_count[ch],
        newTies=b.tie_count[ch],
        old=before[ch],
        new=after[ch],
        ref=ref[ch],
        oldOutcome=old["code"][ch],
        newOutcome=new["code"][ch],
        oldAngle=old["alpha"][ch],
        newAngle=new["alpha"][ch],
        oldExtent=a.extent[ch],
        newExtent=b.extent[ch],
        baselineExtent=f.extent[ch],
        residual=f.residual_median[ch],
        opposite=f.d_opp[ch],
        oldConflict=a.visibility_conflict[ch],
        newConflict=b.visibility_conflict[ch],
        net=net[ch],
    )
    bins = []
    for feature, values in dict(
        decrease=decrease,
        extent=f.extent,
        residual=f.residual_median,
        opposite=f.d_opp,
    ).items():
        edges = EDGES[feature]
        code = np.where(
            np.isfinite(values),
            np.searchsorted(edges, values, side="left") + 1,
            0,
        )
        block = []
        for i in range(len(edges) + 2):
            inside = code == i
            block.append(
                dict(
                    meta,
                    feature=feature,
                    bin=i,
                    **{
                        name: float((w * x)[inside].sum())
                        for name, x in stats.items()
                    },
                    closerCount=int(stats["closer"][inside].sum()),
                    worseCount=int(stats["worse"][inside].sum()),
                )
            )
        for name in stats:
            close(sum(z[name] for z in block), row[name], atol=1e-13)
        bins.extend(block)
    for x in (0, 1):
        for y in (0, 1):
            for z in (0, 1):
                mask = (before == x) & (after == y) & (ref == z)
                group(f"class{x}{y}{z}", w * mask)
                group(f"changed{x}{y}{z}", w * mask * ch)
    for name, target in sky.items():
        u = old["light"][name] - target
        t = new["light"][name] - target
        e0, T0, L0 = flux(u, mass)
        e, T, L = flux(t, mass)
        if name == "white":
            for vec, vis in ((e0, before), (e, after)):
                close(vec[:, 0], (mass * (vis - ref)).sum(1), atol=1e-17)
        denom = np.sum((mass[..., None] * target).sum(1) ** 2, axis=1)
        credit = attribution(e0, e, t - u, mass)
        close(credit.sum(1), L0**2 - L**2, atol=1e-22)
        vis = before != after
        shared = (before == 1) & (after == 1)
        for term, mask in dict(
            credit=ch, visibility=vis, direction=shared, other=~(vis | shared)
        ).items():
            group(name + "_" + term, credit * mask)
        close(launch[name + "_credit"].sum(), (L0**2 - L**2).sum(), atol=1e-22)
        close(
            sum(
                row[name + "_" + term]
                for term in ("visibility", "direction", "other")
            ),
            row[name + "_credit"],
            atol=1e-22,
        )
        details[name + "Credit"] = credit[ch]
        for key, val in dict(
            T0=T0,
            T=T,
            L0=L0,
            L=L,
            cancel0=T0 - L0,
            cancel=T - L,
            den=denom,
            num0=L0**2,
            num=L**2,
        ).items():
            key = name + "_" + key
            parent[key] = val
            row[key] = val.sum()
            row["mirror_" + key] = mirror @ val
        for prefix in ("", "mirror_"):
            base = prefix + name + "_"
            row[base + "rel"] = (
                np.sqrt(row[base + "num"] / row[base + "den"])
                if row[base + "den"]
                else None
            )
            row[base + "reduction"] = ratio(
                row[base + "credit"], row[base + "den"]
            )
    return (
        row,
        [pd.DataFrame(x).assign(**meta) for x in (parent, launch, details)],
        bins,
    )


def decompose(frame, columns, arm, level):
    group = frame.groupby(["grid", *columns])[
        ["changedKnown", "net", "texture_credit"]
    ].sum()
    fine, coarse = [group.loc[x] for x in GRIDS]
    rows = []
    for key in fine.index.union(coarse.index):
        f, c = fine.loc[key], coarse.loc[key]
        result = split((f.changedKnown, f.net), (c.changedKnown, c.net))
        rows.append(
            dict(
                arm=arm,
                group=level,
                key=str(key),
                fineNet=f.net,
                coarseNet=c.net,
                fineTexture=f.texture_credit,
                coarseTexture=c.texture_credit,
                **result,
            )
        )
    close(
        sum(x["gap"] for x in rows),
        fine.net.sum() - coarse.net.sum(),
        atol=1e-13,
    )
    return rows


def plot(out, arm, targets, panels, keys):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(
        len(targets), 2, figsize=(10, 5 * len(targets)), squeeze=False
    )
    for i, target in enumerate(targets):
        for j, grid in enumerate(GRIDS):
            ax = axes[i, j]
            x, y, w, ref, ch, net = panels[arm, grid, target]
            for mask, color, name in [
                (ref == 0, "#212c3c", "Reference capture"),
                (ref == 1, "#c6d0d8", "Reference sky"),
                (ch & (net == 0), "#5695d4", "Changed, neutral"),
                (net > 0, "#00865c", "Corrected"),
                (net < 0, "#dc4937", "New error"),
            ]:
                ax.scatter(
                    x[mask],
                    y[mask],
                    s=8 + 8000 * w[mask],
                    color=color,
                    label=name,
                    alpha=0.85,
                )
            u, v = keys[:66].T / 6
            ax.scatter(
                u,
                v,
                marker="*",
                s=115,
                c="#ffc44a",
                edgecolors="black",
                label="New launch",
            )
            a, b = target % 128, target // 128
            ax.set(
                xlim=(a - 2.1, a + 2.1),
                ylim=(b + 2.1, b - 2.1),
                aspect="equal",
                title=f"Target {target}   /   {grid}",
                xlabel="Right (pixels)",
                ylabel="Down (pixels)",
            )
            ax.ticklabel_format(useOffset=False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=3, loc="lower center", markerscale=0.65)
    fig.suptitle(f"{arm}   /   66 launches     •     marker area = 8 + 8000 λ")
    fig.tight_layout(rect=(0, 0.07, 1, 0.96))
    fig.savefig(out / (arm + ".png"), dpi=150)
    plt.close(fig)


def main(out):
    out.mkdir(parents=True)
    plan, beams, req, study, lookup, summary, nodes = verify(out)
    print("Archive matched", flush=True)
    screen = r.screen(beams, req.parents, plan["Cohort"]["Parents"])
    parents = screen.cohort
    mirror = r.mirror_weights(
        parents, np.ones(len(parents), bool), req.resolution
    )
    inputs = {}
    for qi, quad in enumerate(req.quadratures):
        grid = "%dx%d" % tuple(quad)
        image = r.render_production(beams, r.white_sky, quad)
        f, g = r.compute_features(
            image, r.frame_index(image), screen.trusted, parents
        )
        close(f.lam.sum(1), 1, rtol=0, atol=1e-14)
        close(f.lam.sum(), 27, atol=1e-13)
        table = r._request_node_table(req, qi)[
            [list(req.parents).index(p) for p in parents]
        ]
        found, result = lookup.get(table[:, :, [0, 3, 4]].reshape(-1, 3))
        equal(found.all(), True)
        ref = r.reference_outcomes(result, found, conservative=True).reshape(
            f.lam.shape
        )
        direction = result["SkyDirection"].reshape(f.lam.shape + (3,))
        inputs[grid] = (
            f,
            g,
            ref,
            direction,
            light(direction, ref),
            state(g.nearest, ref, direction),
        )
    rows, bins, parts, panels = [], [], [[], [], []], {}
    for arm in ARMS:
        keys = np.array(plan["Arms"][arm]["Launches"])
        orders = {tuple(x): i + 1 for i, x in enumerate(keys)}
        selected = np.isin(parents, plan["Arms"][arm]["Targets"])
        previous = {grid: x[-1] for grid, x in inputs.items()}
        for k in range(len(keys) + 1):
            if k % 10 == 0:
                print(arm, k, flush=True)
            if k:
                ids = r._launch_ids(plan, arm, k)
                frame = r.union_frame(beams, study, ids, screen.index.mask_code)
            for grid, (f, g, ref, direction, sky, base) in inputs.items():
                if k:
                    owner, _ = r.union_nearest(
                        frame, parents, g.nodes, g.production.distance2
                    )
                    current = state(owner, ref, direction)
                else:
                    current = base
                ctx = (
                    f,
                    g,
                    visible(ref),
                    sky,
                    keys,
                    selected,
                    (grid, arm, k),
                    mirror,
                    orders,
                )
                for kind, old in [("prefix", base), ("step", previous[grid])]:
                    if not k and kind == "step":
                        continue
                    row, tables, block = compare(ctx, old, current, kind)
                    if kind == "step" and len(tables[2]):
                        equal(tables[2]["rank"].unique(), [k])
                    rows.append(row)
                    bins.extend(block)
                    for store, df in zip(parts, tables):
                        store.append(df)
                    if kind == "prefix" and k in (0, 26, 52, 66, 104):
                        tag = "common:104" if k == 66 else f"nominal:{k}"
                        saved = nodes[f"{grid}/{arm}/{tag}"]
                        equal(
                            saved["OwnerRayIndex"], current["owner"].ray_index
                        )
                        equal(
                            saved["OwnerSampleId"], current["owner"].sample_id
                        )
                        equal(saved["Alpha"], current["alpha"])
                        levels = summary["Quadratures"][grid]["Variants"][
                            "Conservative"
                        ]["Arms"][arm]
                        metrics = levels[tag]["Groups"]["All"]
                        for name in sky:
                            close(
                                row[name + "_rel"],
                                metrics["Flux"][name]["RelativeL2"],
                                atol=1e-14,
                                rtol=1e-11,
                            )
                        close(
                            row["newH"],
                            metrics["Visibility"]["Total"],
                            atol=1e-13,
                        )
                        close(
                            row["newRMS"],
                            metrics["Angles"]["Paired"]["RMS"],
                            atol=1e-13,
                        )
                if k == 66:
                    xy = r.node_positions(parents, g.nodes, req.resolution)
                    changed = changes(base, current)
                    net = (base["vis"] != visible(ref)).astype(float) - (
                        current["vis"] != visible(ref)
                    )
                    for h, t in enumerate(parents):
                        panels[arm, grid, t] = (
                            xy[h, :, 0],
                            xy[h, :, 1],
                            f.lam[h],
                            visible(ref)[h],
                            changed[h],
                            net[h],
                        )
                previous[grid] = current
    curve = pd.DataFrame(rows)
    curve.to_csv(out / "curve.csv", index=False)
    pd.DataFrame(bins).to_csv(out / "bins.csv", index=False)
    frames = []
    for name, part in zip(("parents", "launches", "nodes"), parts):
        df = pd.concat(part, ignore_index=True)
        df.to_csv(out / (name + ".csv.gz"), index=False)
        frames.append(df)
    decomposed = []
    for arm in ARMS:

        def subset(df):
            return df[
                (df.arm == arm) & (df.comparison == "prefix") & (df.k == 66)
            ].copy()

        targets, launches = map(subset, frames[:2])
        targets["mirror"] = targets.target % 128 + 128 * np.minimum(
            targets.target // 128, 95 - targets.target // 128
        )
        for df, cols, name in [
            (targets, ["target"], "target"),
            (targets, ["mirror"], "mirror"),
            (launches, ["i", "j"], "launch"),
        ]:
            results = decompose(df, cols, arm, name)
            decomposed.extend(results)
            if name == "target":
                leaders = sorted(results, key=lambda x: -abs(x["gap"]))
                top = list(
                    dict.fromkeys(
                        [
                            int(leaders[0]["key"]),
                            3925 if arm == "M-risk" else 3135,
                        ]
                    )
                )
                if len(top) == 1:
                    top.append(int(leaders[1]["key"]))
                plot(
                    out,
                    arm,
                    top,
                    panels,
                    np.array(plan["Arms"][arm]["Launches"]),
                )
    pd.DataFrame(decomposed).to_csv(out / "gap.csv", index=False)
    dump(
        out / "summary.json",
        dict(
            checks=json.loads((out / "checks.json").read_text()),
            edges=EDGES,
            binRule="0 undefined, 1 through n+1 right closed, all nodes",
            curve=rows,
            gaps=decomposed,
        ),
    )


if __name__ == "__main__":
    with offline():
        main(Path(sys.argv[1]))
