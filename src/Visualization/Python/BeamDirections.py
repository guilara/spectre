# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Offline P7A.4e. Paired hybrid direction and flux diagnostics."""

import itertools
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_equal as eq
from scipy.stats import t

from spectre.Visualization import BeamBoundary as w

b, c, v, x, r, a = w.b, w.c, w.v, w.x, w.r, w.a
ROOT = Path("out/transfer7a4de/run1/e")
METHODS = ["R0", "D1", "D2", "D3"]


def lock():
    for line in (ROOT / "protocol.lock").read_text().splitlines():
        digest, file = line.split()
        eq(b.sha(file), digest)
    return b.sha(ROOT / "protocol.lock")


def angle(u, z):
    return np.arctan2(np.linalg.norm(np.cross(u, z), axis=-1), (u * z).sum(-1))


def nearest(order, dist, ray, sid, parent, extent=None):
    args = (
        (sid, ray, ray != parent, dist)
        if extent is None
        else (sid, ray, dist, extent)
    )
    return order[np.arange(len(order)), np.lexsort(args, axis=1)[:, 0]]


def hybrid(base, vis):
    eq(np.isin(base, [0, 1]).all() and np.isin(vis, [0, 1]).all(), True)
    return (base == 0) & (vis == 1)


class Field:
    def __init__(self, sc, arm, energy):
        idx = x.NAMES.index(arm)
        self.frame = sc.search.fs[idx]
        self.m = sc.mesh[arm]
        self.index = self.frame.index
        self.rows = self.index.rows
        self.p = self.rows["RayIndex"]
        self.sid = self.rows["SampleId"]
        self.off = self.rows["PixelOffset"]
        self.xy = b.h.positions(self.p)
        self.z = self.xy + self.off
        self.grid = np.lexsort(self.z.T[::-1])
        close(self.z[self.grid], self.m.xy, atol=2e-14, rtol=0)
        self.lab = np.empty(len(self.z), int)
        self.lab[self.grid] = self.m.label
        self.L = np.array(
            [energy[(int(p), *off)] for p, off in zip(self.p, self.off)]
        )
        self.usable = (
            (self.lab == 1)
            & (v.beam_outcomes(self.index.classes) == v.SKY)
            & self.rows["BeamValid"].astype(bool)
        )
        for k in ["SkyMap", "Basis"]:
            self.usable &= np.isfinite(self.index.footprints[k]).all((1, 2))
        self.trees = [
            (ids, c.cKDTree(self.z[ids]))
            for ids in (np.arange(len(self.z)), np.flatnonzero(self.usable))
        ]
        print(
            arm,
            len(self.z),
            self.usable.sum(),
            ((self.lab == 1) & ~self.usable).sum(),
        )

    def evaluate(self, parent, offset, verify=False):
        center = np.array([parent % 128, parent // 128])
        xy = offset + center

        def delta(ids, rows):
            return (offset[ids] - self.off[rows]) + (center - self.xy[rows])

        def closest(ids, k):
            pool, tree = self.trees[k]
            if not len(pool):
                raise ValueError("No usable direction support")
            if len(pool) == 1:
                return np.full(len(ids), pool[0])
            dist, rows = tree.query(xy[ids], k=2)
            owner = pool[rows[:, 0]]
            for i in np.flatnonzero(dist[:, 1] - dist[:, 0] < 1e-10):
                options = pool[
                    tree.query_ball_point(xy[ids[i]], dist[i, 0] + 2e-10)
                ]
                d = (delta(ids[i], options) ** 2).sum(1)
                owner[i] = options[
                    np.lexsort(
                        (
                            self.sid[options],
                            self.p[options],
                            self.p[options] != parent,
                            d,
                        )
                    )[0]
                ]
            return owner

        allids = np.arange(len(xy))
        row = closest(allids, 0)
        base = self.lab[row]
        face = self.m.find(xy)
        vis, why = self.m.classify(xy, base, face)
        new = np.flatnonzero(hybrid(base, vis))
        _, _, ext, direction = r.predict_nodes(
            self.index, row, delta(allids, row)
        )
        if verify:
            old = c.Search(self.frame).evaluate(parent, offset)
            eq(old["direction"], direction)
            eq(old["ray"], self.p[row])
            eq(old["sid"], self.sid[row])
        out = dict(
            lab=np.column_stack([base, vis]),
            why=why,
            face=face,
            eligible=np.zeros(len(row), int),
            outside=np.zeros(len(row), bool),
        )
        for name, val in dict(
            owner=row,
            direction=direction,
            extent=ext,
            distance=np.linalg.norm(delta(allids, row), axis=1),
        ).items():
            out[name] = np.repeat(val[:, None], 4, axis=1)
        if len(new):
            candidates = self.grid[self.m.tri[face[new]]]
            good = self.usable[candidates]
            count = good.sum(1)
            out["eligible"][new] = count
            d1 = closest(new, 1)
            out["outside"][new] = (candidates != d1[:, None]).all(1)
            dist = (delta(new[:, None], candidates) ** 2).sum(-1)
            dist[~good] = np.inf
            extent = np.full_like(dist, np.inf)
            off = delta(new[:, None], candidates)
            extent[good] = r.predict_nodes(
                self.index, candidates[good], off[good]
            )[2]
            args = (
                candidates,
                dist,
                self.p[candidates],
                self.sid[candidates],
                parent,
            )
            d2 = nearest(*args)
            d3 = nearest(*args, extent)
            for k, donor in enumerate([d1, d2, d3], 1):
                donor = np.where(count, donor, d1)
                dis = delta(new, donor)
                _, _, D, n = r.predict_nodes(self.index, donor, dis)
                out["owner"][new, k] = donor
                out["distance"][new, k] = np.linalg.norm(dis, axis=1)
                out["extent"][new, k] = D
                out["direction"][new, k] = n
        out["direction"][vis == 0, 1:] = np.nan
        shared = (base == 1) & (vis == 1)
        for k in range(1, 4):
            eq(out["direction"][shared, k], direction[shared])
        out["L"] = self.L[out["owner"]]
        return out


def energies(angle):
    m = x.read(angle)[0]
    data = {}
    for rows in [
        x.baseline(angle).arrays,
        x.archived(angle).arrays,
        x.read_tangent(m),
    ]:
        for p, off, state in zip(
            rows["RayIndex"], rows["PixelOffset"], rows["State"]
        ):
            data[int(p), *off] = state[-1]
    return data


def references(stage, g):
    survey = stage.startswith("60")
    root = b.ROOT if survey else c.ROOT
    s = b.read(root / ("sample.json" if survey else "protocol.json"))
    a.support(stage, g, s)
    n = int(stage.split("_")[1])
    shape = g["xy"].shape[:-1]
    result = dict(
        ref=np.full(shape, -2),
        sky=np.full((*shape, 3), np.nan),
        Lref=np.full(shape, np.nan),
    )
    for ch in s["chunks"]:
        if ch.get("n", 16) != n:
            continue
        p, j = ch["parent"], ch["j"]
        i = s["parents"].index(p)
        path = c.phase.path(root, ch)
        eq(path.with_suffix(".reserved").read_text(), s["digest"])
        ticket = b.ticket(s, ch) if survey else c.ticket(s, ch)
        data = c.phase.validate(path, ticket, ch)
        eq(data["Launches"], c.phase.launches([p], g["xy"][i, j]))
        eq(result["ref"][i, j], -2)
        vis = c.d.visible(v.reference_outcomes(data, conservative=True))
        result["ref"][i, j] = vis
        result["sky"][i, j] = data["SkyDirection"]
        result["Lref"][i, j] = data["State"][:, -1]
        eq((data["LaunchEnergy"][vis == 1] > 0).all(), True)
    eq(result["ref"], np.load(a.ROOT / f"results/{stage}.npy"))
    return result


def generate(folder, audit=False):
    if not audit:
        folder.mkdir()
    seals = {}
    for view in (60, 90):
        sc = w.frozen(view)
        en = energies(view)
        for n in ((16,) if view == 60 else (8, 16, 32)):
            stage = f"{view}_{n}"
            g = a.load_geometry(stage)
            orig = np.load(w.ROOT / f"complete/{stage}.npz")["labels"]
            for arm, k in (("E66", 2), ("B", 0)):
                field = Field(sc, arm, en)
                allrows = [
                    field.evaluate(p, off.reshape(-1, 2), i == 0)
                    for i, (p, off) in enumerate(zip(g["ids"], g["xy"]))
                ]
                data = {
                    name: (
                        np.stack([row[name] for row in allrows]).reshape(
                            *g["xy"].shape[:-1], *val.shape[1:]
                        )
                    )
                    for name, val in allrows[0].items()
                }
                eq(data["lab"], orig[..., k : k + 2])
                data["area"] = sc.p["area"][
                    np.searchsorted(sc.p["ids"], g["ids"])
                ]
                eq(
                    sc.p["ids"][np.searchsorted(sc.p["ids"], g["ids"])],
                    g["ids"],
                )
                path = folder / f"{stage}_{arm}.npz"
                data["identity"] = np.column_stack(
                    [field.p, field.sid, field.off]
                )
                seals[path.name] = a.digest(data)
                if not audit:
                    np.savez(path, **data)
                print(path, seals[path.name], v._peak_memory(), flush=True)
            truth = references(stage, g)
            path = folder / f"{stage}.npz"
            seals[path.name] = a.digest(truth)
            if not audit:
                np.savez(path, **truth)
    if audit:
        eq(b.read(folder / "lock.json")["files"], seals)
    else:
        b.seal(folder / "lock.json", dict(protocol=lock(), files=seals))


def paired_cross(u, z):
    """Parent by draw arrays. Average over ordered distinct draws."""
    j = u.shape[1]
    return ((u.sum(1) * z.sum(1) - (u * z).sum(1)).sum(-1)) / (j * (j - 1))


def pseudo(u, z):
    full = paired_cross(u, z)
    return 8 * full[:, None] - 7 * np.stack(
        [
            paired_cross(np.delete(u, i, 1), np.delete(z, i, 1))
            for i in range(8)
        ],
        1,
    )


def statistics(design, values, den=None):
    num = design.measure(values, design.n)
    if den is None:
        return design.stats(num)
    ratio = num / design.measure(den, design.n)
    result = design.stats(ratio)
    if not design.survey:
        totals = values.sum(0)
        counts = den.sum(0)
        left = counts.sum() - counts
        if np.all(left > 0):
            sub = (totals.sum() - totals) / left
            se = sub.std() * np.sqrt(7)
            for k, q in [("normal", 1.959963985), ("", design.crit)]:
                result["lo" if not k else "normalLo"] = ratio.value - q * se
                result["hi" if not k else "normalHi"] = ratio.value + q * se
            result["se"] = se
        else:
            for key in ["se", "lo", "hi", "normalLo", "normalHi"]:
                result[key] = np.nan
    return result


def support_fields(mask, weights, ids):
    mass = (weights * mask).sum((1, 2))
    return dict(
        count=mask.sum(),
        mass=mass.sum(),
        parents=(mass > 0).sum(),
        blocks=len(np.unique(ids[mass > 0] // 2)),
    )


def light(mask, directions):
    if not np.isfinite(directions[mask]).all():
        raise ValueError("Incomplete sky direction")
    return c.intensity(
        np.where(mask.ravel(), v.SKY, v.CAPTURED_OUTCOME),
        directions.reshape(-1, 3),
    ).reshape(*mask.shape, 4, 3)


def measure(g, design, d, truth, prior, info, table, out):
    ids = g["ids"]
    p = len(ids)
    ref = truth["ref"] == 1
    base, vis = np.moveaxis(d["lab"] == 1, -1, 0)
    new = ~base & vis
    removed = base & ~vis
    shared = base & vis
    weight = np.broadcast_to(
        design.w[:, :, None] / (design.n * 8 * ref.shape[-1]), ref.shape
    )
    can = d["eligible"]
    changed = d["owner"][..., 2] != d["owner"][..., 3]
    directions = d["direction"]
    valid = np.isfinite(directions).all(-1)
    common = valid[..., 1:].all(-1)
    local = new & (can >= 2)
    strata = dict(
        new=new,
        removed=removed,
        shared=shared,
        dark=~vis & ~base,
        unknown=d["lab"].min(-1) < 0,
        hull=d["why"] == 1,
        invalid=d["why"] == 2,
        missingShared=shared & ~valid[..., 0],
        missingNew=new & ~common,
        outside=new & d["outside"],
        changed=new & changed,
        two=local,
        persistent=new & ~prior,
        induced=new & prior,
    )
    for k in range(4):
        strata["eligible" + str(k)] = new & (can == k)
    for name, mask in strata.items():
        table["coverage"].append(
            dict(
                **info,
                subset=name,
                **support_fields(mask, weight, ids),
                trueSky=(mask & ref).sum(),
                trueMass=weight[mask & ref].sum(),
                falseMass=weight[mask & ~ref].sum(),
                capture=(mask & ~ref).sum(),
            )
        )
    eq((new & ~common).sum(), 0)
    eq((shared & ~valid[..., 0]).sum(), 0)
    sets = dict(
        new=new & common,
        native=new & (can > 0) & common,
        fallback=new & (can == 0) & common,
        shared=shared,
        changed=local & changed,
        multiple=local,
        persistent=new & ~prior,
        induced=new & prior,
        removed=removed,
        own=vis,
    )
    errors = angle(directions, truth["sky"][..., None, :])
    for name, region in sets.items():
        for k, method in enumerate(METHODS):
            if k == 0 and name not in ("shared", "own", "removed"):
                continue
            if k and name == "removed":
                continue
            mask = (
                ref
                & (base if name == "own" and not k else region)
                & valid[..., k]
            )
            alpha = errors[..., k][mask]
            row = dict(
                **info,
                method=method,
                subset=name,
                **support_fields(mask, weight, ids),
            )
            if len(alpha):
                ww = weight[mask]
                stats = v.angular_statistics(alpha, ww)
                row.update(
                    {
                        z: stats[z]
                        for z in ("RMS", "Median", "P95", "P99", "Max")
                    }
                )
                ind = np.unravel_index(
                    np.flatnonzero(mask)[np.argmax(alpha)], mask.shape
                )
                off = g["xy"][ind]
                ext = d["extent"][..., k][mask]
                L = (d["L"][..., k] - truth["Lref"])[mask]
                loc = ids[ind[0]]
                av = lambda val: np.average(val, weights=ww)
                donor = d["identity"][d["owner"][ind + (k,)]]
                contribution = np.bincount(
                    np.where(design.survey, ids // 2, ids),
                    weights=np.where(mask, errors[..., k] ** 2 * weight, 0).sum(
                        (1, 2)
                    ),
                )
                row.update(
                    parent=loc,
                    draw=ind[1],
                    node=ind[2],
                    u=off[0],
                    v=off[1],
                    donor=donor[0],
                    sid=donor[1],
                    distance=av(d["distance"][..., k][mask]),
                    extent=av(ext),
                    overPi=av(ext > np.pi),
                    over2pi=av(ext > 2 * np.pi),
                    energyRMS=np.sqrt(av(L**2)),
                    energyBias=av(L),
                    maxUnit=contribution.argmax(),
                    influence=(
                        contribution.max() / contribution.sum()
                        if contribution.sum()
                        else np.nan
                    ),
                )
                row.update(
                    statistics(
                        design,
                        np.where(mask, errors[..., k] ** 2, 0).mean(-1),
                        mask.mean(-1),
                    )
                )
            table["angles"].append(row)
        if name in (
            "new",
            "native",
            "changed",
            "multiple",
            "own",
            "persistent",
            "induced",
        ):
            mask = ref & region & common
            if not mask.any():
                continue
            for i, j in itertools.combinations([1, 2, 3], 2):
                values = np.where(
                    mask, errors[..., i] ** 2 - errors[..., j] ** 2, 0
                ).mean(-1)
                den = mask.mean(-1)
                table["angularPairs"].append(
                    dict(
                        **info,
                        subset=name,
                        pair=f"D{i}-D{j}",
                        **statistics(design, values, den),
                    )
                )
                for draw in range(8):
                    table["rates"].append(
                        dict(
                            **info,
                            subset=name,
                            pair=f"D{i}-D{j}",
                            draw=draw,
                            numerator=(design.w[:, 0] * values[:, draw]).sum()
                            / design.n,
                            support=(design.w[:, 0] * den[:, draw]).sum()
                            / design.n,
                        )
                    )
    area = d["area"][:, None, None, None]
    target = light(ref, truth["sky"]).mean(2) * area
    flux = []
    added = []
    lost = light(removed, directions[..., 0, :]).mean(2) * area
    for k in range(4):
        flux.append(
            light(vis if k else base, directions[..., k, :]).mean(2) * area
        )
        added.append(
            light(new if k else np.zeros_like(new), directions[..., k, :]).mean(
                2
            )
            * area
        )
    for k in [1, 2, 3]:
        eq(flux[k][:, :, 0], flux[1][:, :, 0])
        close(flux[k] - flux[0], added[k] - lost, atol=2e-19)
    err = np.stack(flux, 2) - target[:, :, None]
    norm = pseudo(target, target)
    sq = pseudo(err, err)
    prefix = info["stage"] + "_" + info["arm"]
    np.savez(
        out / (prefix + ".npz"),
        ids=ids,
        flux=np.stack(flux, 2),
        reference=target,
        added=np.stack(added, 2),
        removed=lost,
        pseudo=sq,
        norm=norm,
    )
    for sky, texture in enumerate(c.SKIES):
        scale = statistics(design, norm[..., sky])
        for k, method in enumerate(METHODS):
            val = sq[:, :, k, sky]
            st = statistics(design, val)
            ratio = statistics(design, val, norm[..., sky])
            table["loss"].append(
                dict(
                    **info,
                    sky=texture,
                    method=method,
                    **st,
                    reference=scale["mean"],
                    referenceLo=scale["lo"],
                    ratio=ratio["mean"] if scale["lo"] > 0 else np.nan,
                    relativeL2=(
                        np.sqrt(ratio["mean"])
                        if scale["lo"] > 0 and ratio["lo"] > 0
                        else np.nan
                    ),
                    complete=p,
                )
            )
        for i, j in itertools.combinations(range(4), 2):
            pair = METHODS[i] + "-" + METHODS[j]
            val = sq[:, :, i, sky] - sq[:, :, j, sky]
            e = -(err[:, :, i, sky] + err[:, :, j, sky])
            up = pseudo(e, added[j][:, :, sky] - added[i][:, :, sky])
            down = pseudo(e, -lost[:, :, sky]) if i == 0 else np.zeros_like(val)
            close(val, up + down, atol=1e-22)
            table["gains"].append(
                dict(
                    **info,
                    sky=texture,
                    pair=pair,
                    **statistics(design, val),
                    new=statistics(design, up)["mean"],
                    removed=statistics(design, down)["mean"],
                    rescue=0,
                )
            )
            raw = (err[:, :, i, sky] ** 2 - err[:, :, j, sky] ** 2).sum(-1)
            for draw in range(8):
                table["draws"].append(
                    dict(
                        **info,
                        sky=texture,
                        pair=pair,
                        draw=draw,
                        raw=(design.w[:, 0] * raw[:, draw]).sum() / design.n,
                        pseudo=(design.w[:, 0] * val[:, draw]).sum() / design.n,
                    )
                )
    print(prefix, new.sum(), changed.sum(), v._peak_memory(), flush=True)


def analyze(folder, out):
    out.mkdir()
    manifest = b.read(folder / "lock.json")
    eq(manifest["protocol"], lock())

    def load(name):
        d = dict(np.load(folder / name))
        eq(a.digest(d), manifest["files"][name])
        return d

    table = {
        key: []
        for key in [
            "coverage",
            "angles",
            "angularPairs",
            "rates",
            "loss",
            "gains",
            "draws",
        ]
    }
    for stage in ["60_16", "90_8", "90_16", "90_32"]:
        g = a.load_geometry(stage)
        design = a.Design(
            g,
            b.read(b.ROOT / "sample.json") if stage.startswith("60") else None,
        )
        truth = load(stage + ".npz")
        for arm in ("B", "E66"):
            data = load(stage + "_" + arm + ".npz")
            if arm == "B":
                prior = data["lab"][..., 0] == 1
            measure(
                g,
                design,
                data,
                truth,
                prior,
                dict(stage=stage, arm=arm),
                table,
                out,
            )
    for key, rows in table.items():
        pd.DataFrame(rows).to_csv(out / (key + ".csv"), index=False)


def continuity(out):
    rows = []
    for view in (60, 90):
        sc = w.frozen(view)
        ids = a.load_geometry(f"{view}_16")["ids"]
        centers = b.h.positions(ids)
        tree = c.cKDTree(centers)
        en = energies(view)
        for arm in ("B", "E66"):
            field = Field(sc, arm, en)
            m = field.m
            pairs = {}
            for i, tri in enumerate(m.tri):
                for edge in itertools.combinations(tri, 2):
                    pairs.setdefault(tuple(sorted(edge)), []).append(i)
            for eps in (1e-4, 1e-6):
                probes = []
                for edge, faces in pairs.items():
                    if len(faces) != 2 or not m.mixed[faces].any():
                        continue
                    u, z = m.xy[list(edge)]
                    dx, dy = z - u
                    step = eps * np.array([-dy, dx]) / np.hypot(dx, dy)
                    for f in [0.25, 0.5, 0.75]:
                        mid = u + f * (z - u)
                        probes.append(
                            (np.array([mid - step, mid + step]), edge, faces, f)
                        )
                pts = np.stack([q[0] for q in probes])
                actual = m.find(pts.reshape(-1, 2)).reshape(-1, 2)
                faces = np.stack([q[2] for q in probes])
                dist, _ = tree.query(pts)
                keep = (dist <= 2).all(1)
                groups = {}
                for i in np.flatnonzero(keep):
                    possible = tree.query_ball_point(pts[i].mean(0), 2 + eps)
                    j = min(
                        possible,
                        key=lambda j: (
                            np.linalg.norm(centers[j] - pts[i].mean(0)),
                            ids[j],
                        ),
                    )
                    groups.setdefault(j, []).append(i)
                print(view, arm, eps, len(pts), keep.sum(), flush=True)
                for j, indices in groups.items():
                    data = field.evaluate(
                        ids[j], pts[indices].reshape(-1, 2) - centers[j]
                    )
                    for pos, i in enumerate(indices):
                        sl = slice(2 * pos, 2 * pos + 2)
                        base, vis = data["lab"][sl].T
                        if sorted(actual[i]) != sorted(faces[i]):
                            group = "skipped"
                        elif vis[0] != vis[1]:
                            group = "crossing"
                        elif not vis[0]:
                            group = "capture"
                        elif not base.all():
                            group = "new"
                        else:
                            group = "shared"
                        row = dict(
                            view=view,
                            arm=arm,
                            epsilon=eps,
                            probe=i,
                            parent=ids[j],
                            fraction=probes[i][3],
                            group=group,
                        )
                        if group in ("new", "shared"):
                            for k in range(1, 4):
                                u, z = data["direction"][sl, k]
                                row[f"D{k}"] = angle(u, z)
                                row[f"switch{k}"] = int(
                                    np.ptp(data["owner"][sl, k]) > 0
                                )
                        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(out / "edges.csv", index=False)
    summary = []
    for key, sub in df.groupby(["view", "arm", "epsilon", "group"]):
        for k in (1, 2, 3):
            vals = sub[f"D{k}"]
            summary.append(
                dict(
                    view=key[0],
                    arm=key[1],
                    eps=key[2],
                    group=key[3],
                    count=len(sub),
                    method=k,
                    switches=sub[f"switch{k}"].sum(),
                    median=vals.median(),
                    p95=vals.quantile(0.95),
                    worst=vals.max(),
                )
            )
    pd.DataFrame(summary).to_csv(out / "jumps.csv", index=False)
    print(v._peak_memory())


def audit(out):
    bank = ROOT / "bank"
    generate(bank, True)
    rows = pd.read_csv(out / "angles.csv", float_precision="round_trip")
    for stage in ("60_16", "90_8", "90_16", "90_32"):
        g = a.load_geometry(stage)
        design = a.Design(
            g,
            b.read(b.ROOT / "sample.json") if stage.startswith("60") else None,
        )
        sc = w.frozen(int(stage[:2]))
        ref = dict(np.load(bank / (stage + ".npz")))
        for arm in ("E66", "B"):
            data = dict(np.load(bank / (stage + "_" + arm + ".npz")))
            lab = data["lab"]
            mask = (lab[..., 0] == 0) & (lab[..., 1] == 1) & (ref["ref"] == 1)
            weights = np.broadcast_to(design.w[:, :, None], mask.shape)[mask]
            sample = np.nonzero(mask)
            ids = g["ids"][sample[0]]
            offset = g["xy"][mask]
            real = ref["sky"][mask]
            close(np.linalg.norm(real, axis=1), 1.0, atol=1e-10)
            frame = sc.search.fs[x.NAMES.index(arm)]
            rows0 = frame.index.rows
            for k in (1, 2, 3):
                donor = data["owner"][..., k][mask]
                delta = (
                    offset
                    - rows0["PixelOffset"][donor]
                    + (
                        b.h.positions(ids)
                        - b.h.positions(rows0["RayIndex"][donor])
                    )
                )
                d = np.einsum(
                    "nij,njk,nk->ni",
                    rows0["SkyJacobian"][donor],
                    rows0["PixelJacobian"][donor],
                    delta,
                )
                length = np.linalg.norm(d, axis=1)
                launch = rows0["SkyDirection"][donor]
                close((launch * d).sum(1), 0.0, atol=1e-8)
                pred = launch * np.cos(length[:, None]) + d * np.sinc(
                    length[:, None] / np.pi
                )
                close(pred, data["direction"][..., k, :][mask], atol=1e-8)
                err = np.arccos(np.clip((pred * real).sum(1), -1, 1))
                record = rows[
                    (rows.arm == arm)
                    & (rows.stage == stage)
                    & (rows.method == METHODS[k])
                    & (rows.subset == "new")
                ].iloc[0]
                close(
                    np.average(err**2, weights=weights),
                    record["mean"],
                    atol=1e-9,
                )
            saved = np.load(out / f"{stage}_{arm}.npz")
            e = saved["flux"] - saved["reference"][:, :, None]
            direct = (
                sum(
                    (e[:, i] * e[:, j]).sum(-1)
                    for i in range(8)
                    for j in range(8)
                    if i != j
                )
                / 56
            )
            close(direct, saved["pseudo"].mean(1), atol=1.0e-23)
            print(
                "independent angular and flux audit",
                stage,
                arm,
                mask.sum(),
                flush=True,
            )


def figures(out):
    import matplotlib.pyplot as plt

    for stage in ["60_16", "90_32"]:
        g = a.load_geometry(stage)
        saved = np.load(out / f"{stage}_E66.npz")
        pred = np.load(ROOT / f"bank/{stage}_E66.npz")
        truth = np.load(ROOT / f"bank/{stage}.npz")
        mask = (
            (pred["lab"][..., 0] == 0)
            & (pred["lab"][..., 1] == 1)
            & (truth["ref"] == 1)
        )
        ids = saved["ids"]
        xy = b.h.positions(ids)
        pos = xy[np.nonzero(mask)[0]] + g["xy"][mask]
        directions = pred["direction"]
        fig, axes = plt.subplots(1, 4, figsize=(15, 4), layout="constrained")
        for ax, vec, title in zip(
            axes,
            [
                truth["sky"][mask],
                directions[..., 1, :][mask],
                directions[..., 3, :][mask],
            ],
            ["Reference", "Nearest escape", "Minimum extent"],
        ):
            ax.scatter(
                *pos.T, s=10, c=np.clip((vec + 1) / 2, 0, 1), linewidths=0
            )
            ax.set_title(title)
        z = (saved["flux"][:, :, 3, 1] - saved["reference"][:, :, 1]).mean(
            (1, 2)
        ) / pred["area"]
        limit = abs(z).max()
        ax = axes[3]
        im = ax.scatter(
            *xy.T, s=14, c=z, cmap="RdBu_r", vmin=-limit, vmax=limit, marker="s"
        )
        fig.colorbar(im, ax=ax, shrink=0.7)
        ax.set_title("D3 smooth residual")
        for ax in axes:
            ax.set_facecolor("#e5e9ee")
            ax.set_xlim(25, 103)
            ax.set_ylim(84, 12)
            ax.set_aspect("equal")
        fig.savefig(ROOT / f"{stage}.png", dpi=180)
        plt.close(fig)
    print(v._peak_memory())


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage",
        choices=[
            "generate",
            "analyze",
            "continuity",
            "audit",
            "figures",
            "seal",
            "verify",
        ],
    )
    args = parser.parse_args()
    with c.d.offline():
        digest = lock()
        out = ROOT / "results"
        if args.stage == "generate":
            generate(ROOT / "bank")
        elif args.stage == "analyze":
            analyze(ROOT / "bank", out)
        elif args.stage == "continuity":
            if (out / "edges.csv").exists():
                raise FileExistsError()
            continuity(out)
        elif args.stage == "audit":
            audit(out)
        elif args.stage == "figures":
            if (ROOT / "60_16.png").exists():
                raise FileExistsError()
            figures(out)
        else:
            record = dict(
                protocol=digest,
                bank=b.read(ROOT / "bank/lock.json")["digest"],
                files={p.name: b.sha(p) for p in out.iterdir()},
            )
            if args.stage == "seal":
                b.seal(ROOT / "result.json", record)
            else:
                old = b.read(ROOT / "result.json")
                old.pop("digest")
                eq(old, record)
        print(v._peak_memory())


if __name__ == "__main__":
    main()
