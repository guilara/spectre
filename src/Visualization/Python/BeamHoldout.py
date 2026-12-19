# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Offline P7A.3 population audit. No ordinary outcomes are read."""

import json
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from numpy.testing import assert_equal as equal
from scipy.spatial import cKDTree

from spectre.Visualization import BeamCalibration as cal
from spectre.Visualization import BeamContinuous as c
from spectre.Visualization import BeamNeighbors as neighbors
from spectre.Visualization import BeamRepair as r
from spectre.Visualization import BeamReversal as d
from spectre.Visualization import BeamValidation as v

ROOT = Path("out/validation7a3/run1")
BC = Path("out/beam_comparison")
SIZE = (128, 96)
IDS = np.arange(np.prod(SIZE))


def positions(ids, size=SIZE):
    return np.column_stack((ids % size[0], ids // size[0]))


def project(xy, size):
    # Identical perspective opening angles, center sampling and tetrad.
    scale = np.asarray(SIZE) / size
    return (xy + 0.5) * scale - 0.5, 2 * max(scale)


def reflect(xy):
    return xy * [1, -1] + [0, SIZE[1] - 1]


def disks(xy, centers, radius):
    dist = cKDTree(centers).query(xy)[0]
    return dist == 0, dist <= 2 + radius


def baseline():
    beams = d.load_beams(
        [str(BC / ("Beam_beams" + s + ".h5")) for s in ("", "_batch1")]
    )
    equal(beams.num_rows, 16640)
    equal(list(beams.batches), [0, 1])
    r.check_baseline(r.read_plan(str(d.ROOT / "C_plan.json")), beams)
    image = r.render_production(beams, v.white_sky, r.SCREENING_QUADRATURE)
    index = r.frame_index(image)
    rows = image.rows
    invalid = ~np.isfinite(image.footprints["AngularJacobian"]).all((1, 2))
    equal(rows["BeamValid"][invalid].any(), False)
    centers = v.center_rows(rows)[1]
    equal(rows["RayIndex"][centers], IDS)
    equal(rows["PixelOffset"][centers], 0)
    masked = index.mask_code != 0
    equal(masked.sum(), 48)
    capture = (rows["RayStatus"][centers] == 2).reshape(96, 128)
    equal(capture, capture[::-1])
    edge = np.zeros_like(capture)
    for axis in (0, 1):
        edges = np.diff(capture, axis=axis)
        for start in (0, 1):
            part = np.swapaxes(edge, 0, axis)
            part[start : start + len(part) - 1] |= np.swapaxes(edges, 0, axis)
    near = cKDTree(positions(IDS[edge.ravel()])).query(positions(IDS))[0] <= 2
    return beams, image, index, masked, near


def screen(beams, image, index, masked, near):
    trusted = r.trusted_classes(index, beams.arrays)
    data = pd.DataFrame(dict(parent=IDS, masked=masked, nearShadow=near))
    footprints = cal.parent_footprints(image, IDS)
    for arm in r.RULES:
        data[arm] = False
        data[arm + "Weight"] = np.nan
    active = IDS[~masked]
    for start in range(0, len(active), 128):
        ids = active[start : start + 128]
        features, geometry = cal.compute_features(
            image, index, trusted, ids, footprints=footprints
        )
        r.check_controls(geometry, "16x32")
        masks, selected, _ = cal.decide(list(r.RULES.values()), features)
        for arm, rule in r.RULES.items():
            data.loc[ids, arm] = selected[rule]
            data.loc[ids, arm + "Weight"] = cal.flagged_weight(
                masks[rule.base], features.lam
            )
        if start % 1024 == 0:
            print(start, v._peak_memory(), flush=True)
    data.to_csv(ROOT / "screen.csv", index=False, mode="x")
    print(data.sum(), v._peak_memory())


def camera(metadata, base):
    for key in base:
        if key.startswith(("Camera", "Projection")) or key in (
            "Epoch",
            "Frame",
            "CenterRays",
            "Background",
            "CoordinateFrame",
        ):
            equal(metadata[key], base[key], err_msg=key)


def targeted(base):
    paths = sorted(Path("out/validation5b").glob("*_request.h5"))
    reqs = {p.stem.split("_")[0]: v.read_request(str(p)) for p in paths}
    equal(sorted(reqs), ["B", "C", "D2", "E128", "E256"])
    rows = []
    history = {}
    for label, req in reqs.items():
        camera(req.metadata, base)
        equal(req.frame, 0)
        equal(req.filter_radius, 2)
        equal(req.resolution, (256, 192) if label == "E256" else SIZE)
        centers, radius = project(
            positions(req.parents, req.resolution), req.resolution
        )
        for p, (x, y) in zip(req.parents, centers):
            rows.append(dict(run=label, parent=int(p), x=x, y=y, radius=radius))
        history[label] = dict(
            parents=req.parents.tolist(),
            resolution=list(req.resolution),
            requestDigest=req.request_digest,
        )
        if label != "E128":
            files = sorted(
                paths[0].parent.glob(label + "_rays_reference_chunk*.h5")
            )
            ids = []
            for file in files:
                with h5py.File(file) as h:
                    g = h["ReferenceRays"]
                    equal(v._decode(g.attrs["RayKey"]), req.ray_key)
                    ids.extend(g["Launches"][:, 0].astype(int))
            equal(np.sort(ids), np.sort(req.launches[:, 0]))
            history[label]["chunks"] = len(files)
    equal(np.isin(reqs["E128"].parents, reqs["C"].parents).all(), True)
    for file in sorted(Path("out/neighbors7a").glob("*_parents.json")):
        label = file.name.split("_")[0]
        source = "B" if label == "Frame" else label
        # Only project the membership column. Never inspect error fields.
        for q, records in json.loads(file.read_text()).items():
            if q in ("8x16", "16x32"):
                ids = sorted(x["RayIndex"] for x in records)
                equal(ids, reqs[source].parents.tolist())
    frozen = json.loads(Path("out/calibration7a1/C_frozen.json").read_text())
    equal(frozen["Context"]["RequestDigest"], reqs["C"].request_digest)
    history["calibration"] = frozen["Digest"]
    for label in ("B", "C"):
        plan = r.read_plan(str(d.ROOT / (label + "_plan.json")))
        cohort = plan["Cohort"]
        equal(
            sorted(cohort["Parents"] + cohort["MaskedRequestParents"]),
            reqs[label].parents.tolist(),
        )
        history[label + "Repair"] = cohort
    equal(plan["PlanDigest"], d.DIGEST)
    for file in (c.phase.ROOT / "manifest.json", c.ROOT / "protocol.json"):
        m = json.loads(file.read_text())
        equal(m["plan"], d.DIGEST)
        equal(m["parents"], cohort["Parents"])
        equal(m["rayKey"], reqs["C"].ray_key)
        history[str(file)] = m["parents"]
    return pd.DataFrame(rows), history


def experimental_positions(base):
    frames = []
    for glob in (
        "out/beam_comparison/Incremental/*batch2*rank*.h5",
        "out/beam_comparison/LogCheck_beams*.h5",
        "out/validation5b/E256/Beam_beams*.h5",
        "out/repair7a2/*_rows_chunk*.h5",
    ):
        for file in sorted(Path(".").glob(glob)):
            with h5py.File(file) as h:
                if "Beams" in h:
                    g = h["Beams/Frame0.dat"]
                    camera(g.attrs, base)
                    equal(
                        list(g.attrs["Legend"][:4]),
                        ["RayIndex", "SampleId", "OffsetRight", "OffsetDown"],
                    )
                    size = tuple(
                        int(g.attrs[k])
                        for k in ("ResolutionRight", "ResolutionDown")
                    )
                    ids, off = g[:, 0].astype(int), g[:, 2:4]
                else:
                    g = h["BeamRepairRows"]
                    size = SIZE
                    ids, off = g["RayIndex"][:].astype(int), g["PixelOffset"][:]
                xy, _ = project(positions(ids, size) + off, size)
                frames.append(
                    pd.DataFrame(dict(file=str(file), x=xy[:, 0], y=xy[:, 1]))
                )
    data = pd.concat(frames, ignore_index=True)
    xy = data[["x", "y"]].to_numpy()
    keys = np.rint(xy * 6)
    data["onLattice"] = (
        abs(xy - keys / 6)
        <= r.coincidence_tolerance(np.maximum(abs(xy), abs(keys / 6)))
    ).all(1)
    return data


def legacy(path, count):
    # Read only the identity column, never the status or phase space.
    with h5py.File(path) as h:
        g = h["Camera/Frame0.dat"]
        equal(g.attrs["Legend"][0], "RayIndex")
        ids = g[:, 0]
        equal(np.sort(ids), np.arange(count))
        return dict(
            frame=0,
            uniqueIds=len(ids),
            first=int(min(ids)),
            last=int(max(ids)),
            inputSource=str(h.attrs["InputSource.yaml"][0]),
            fields=list(g.attrs["Legend"]),
            cameraAvailable="Projection" in g.attrs,
        )


def ledger(data, targets, compared):
    xy = positions(IDS)
    direct, mirror, buffer, reflected = np.zeros((4, len(data)), bool)
    for radius, group in targets.groupby("radius"):
        centers = group[["x", "y"]].to_numpy()
        a, b = disks(xy, centers, radius)
        direct |= a
        buffer |= b
        a, b = disks(xy, reflect(centers), radius)
        mirror |= a
        reflected |= b
    data["historical"] = direct
    data["mirror"] = mirror
    data["directDisk"] = buffer
    data["mirrorDisk"] = reflected
    data["targetedOnly"] = ~(data.masked | buffer | reflected)
    data["centerCompared"] = np.isin(IDS, compared)
    data["eligible"] = data.targetedOnly & ~data.centerCompared
    return data


def counts(data):
    result = {}
    for field in (
        "historical",
        "mirror",
        "directDisk",
        "mirrorDisk",
        "masked",
        "targetedOnly",
        "centerCompared",
        "eligible",
    ):
        keep = data[field]
        result[field] = dict(
            total=int(keep.sum()),
            masked=int((keep & data.masked).sum()),
            near=int((keep & data.nearShadow).sum()),
            E=int((keep & data.E).sum()),
            M=int((keep & data.M).sum()),
            both=int((keep & data.E & data.M).sum()),
        )
    result["overlaps"] = dict(
        centers=int((data.historical & data.mirror).sum()),
        disks=int((data.directDisk & data.mirrorDisk).sum()),
        union=int((data.directDisk | data.mirrorDisk).sum()),
        bufferOnly=int(
            (
                (data.directDisk | data.mirrorDisk)
                & ~(data.historical | data.mirror)
            ).sum()
        ),
    )
    return result


def verify_extent(index, data, targets):
    # Independent tree search over the entire donor frame, counting
    # every near tie as a potential flag.
    xy = positions(IDS)
    for radius, group in targets.groupby("radius"):
        centers = group[["x", "y"]].to_numpy()
        for point in np.vstack([centers, reflect(centers)]):
            distance2 = np.sum((xy - point) ** 2, axis=1)
            equal(
                data.targetedOnly.to_numpy()[
                    distance2 <= (radius + 2) ** 2
                ].any(),
                False,
            )
    nodes, w = c.grid(16, 32, 0)
    launch = positions(index.rows["RayIndex"]) + index.rows["PixelOffset"]
    tree = cKDTree(launch)
    maps = index.footprints["SkyMap"]
    upper = np.zeros(len(data))
    for first in range(0, len(data), 128):
        ids = IDS[first : first + 128]
        z = xy[ids, None, :] + nodes
        dist, owner = tree.query(z, k=2)
        chosen = owner[:, :, 0]
        delta = z - launch[chosen]
        lengths = np.linalg.norm(
            np.einsum("...ij,...j->...i", maps[chosen], delta), axis=-1
        )
        tied = dist[:, :, 1] - dist[:, :, 0] < 1.0e-10
        # A near tie could use another donor. Count every near tie as
        # potentially flagged. Check that no unknown maps occur on sky.
        equal(
            np.isfinite(
                lengths[index.classes[chosen] == neighbors._ESCAPED_CLASS]
            ).all(),
            True,
        )
        upper[ids] = np.sum(w * ((lengths > 2 * np.pi - 1.0e-9) | tied), axis=1)
    equal((data.EWeight.fillna(0).to_numpy() <= upper + 1.0e-14).all(), True)
    data["independentUpper"] = upper
    return dict(
        maxWeight=float(data.EWeight[data.targetedOnly].max()),
        maximumIndependent=float(upper[data.targetedOnly].max()),
        possible=int(np.sum(upper[data.targetedOnly] > 0.001)),
    )


def plot(data):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), layout="constrained")
    colors = ["#edf2f6", "#acc5db", "#557999", "#222e39"]
    fields = [
        np.select(
            [data.masked, data.directDisk, data.mirrorDisk], [3, 2, 1], 0
        ),
        np.where(data.targetedOnly, 0, 1),
        np.where(data.targetedOnly, 0, 1),
    ]
    for ax, field, title in zip(
        axes,
        fields,
        ["Targeted history", "E-risk eligibility", "M-risk eligibility"],
    ):
        ax.imshow(
            field.reshape(96, 128),
            cmap=ListedColormap(colors),
            vmin=0,
            vmax=3,
            interpolation="nearest",
        )
        ax.set_title(title, loc="left", weight="bold")
        ax.set_xticks([0, 32, 64, 96, 127])
        ax.set_yticks([0, 24, 48, 72, 95])
    axes[0].legend(
        handles=[
            Patch(color=colors[i], label=label)
            for i, label in enumerate(
                ["Outside buffer", "Mirror only", "Direct buffer", "Masked"]
            )
        ],
        ncol=2,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.1),
        frameon=False,
        fontsize=9,
    )
    for ax, field in zip(axes[1:], ["E", "M"]):
        for keep, color, label in (
            (~data.targetedOnly, "#8d3219", "Excluded"),
            (data.targetedOnly, "#006a53", "Remaining"),
        ):
            points = positions(IDS[data[field] & keep])
            ax.scatter(
                *points.T,
                s=10 if label == "Excluded" else 60,
                c=color,
                label=f"{label} ({len(points)})",
                linewidths=0,
            )
        ax.legend(
            ncol=2,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.1),
            frameon=False,
            fontsize=9,
        )
    fig.suptitle(
        "Targeted experiments alone leave no eligible E-risk pixels",
        fontsize=15,
    )
    fig.savefig(ROOT / "exclusions.png", dpi=160)
    plt.close(fig)


def audit():
    beams, image, index, masked, near = baseline()
    data = pd.read_csv(ROOT / "screen.csv", float_precision="round_trip")
    equal(data.parent.to_numpy(), IDS)
    equal(data.masked.to_numpy(), masked)
    equal(data.nearShadow.to_numpy(), near)
    for arm, rule in r.RULES.items():
        equal(
            data[arm].to_numpy(),
            data[arm + "Weight"].to_numpy() > rule.fraction,
        )
    base = beams.metadata
    equal(
        base["Background"], "KerrSchild(Mass=1,Spin=[0,0,0.5],Center=[0,0,0])"
    )
    for key, value in dict(
        Projection="Perspective(OpeningAngle)",
        ProjectionParameter0=30,
        Frame=0,
        Epoch=0,
        IntegrationTime=500,
        TargetRadius=100,
        AbsTol=1.0e-6,
        RelTol=1.0e-6,
        CameraUpZ=1,
        CenterRays=1,
    ).items():
        equal(base[key], value)
    equal(np.isnan(base["EscapeRadius"]), True)
    for key in (
        "CameraPositionZ",
        "CameraForwardZ",
        "CameraRightZ",
        "CameraVelocityZ",
    ):
        equal(abs(base[key]) < 1.0e-12, True)
    targets, history = targeted(base)
    launches = experimental_positions(base)
    history["legacy"] = {
        label: legacy(BC / (label + ".h5"), len(IDS) * factor)
        for label, factor in [("Central", 1), ("Supersampled", 16)]
    }
    diagnostic = BC / "diagnostics/analyze.py"
    equal("loc(legacy != status)" in diagnostic.read_text(), True)
    with (BC / "diagnostics/summary.txt").open() as f:
        equal(any(line.startswith("status disagreements") for line in f), True)
    history["centralComparison"] = str(diagnostic)
    data = ledger(data, targets, IDS)
    result = counts(data)
    result["extentCheck"] = verify_extent(index, data, targets)
    result["eligibleMWithoutLegacy"] = IDS[data.M & data.targetedOnly].tolist()
    result["baseline"] = dict(
        rows=beams.num_rows,
        centers=len(IDS),
        active=int((~masked).sum()),
        key=base["CacheKey"],
    )
    result["plan"] = dict(
        **gate(data.targetedOnly, data.E, data.M),
        attempted=dict(ordinary=0, tangent=0),
        reserved=0,
        reused=0,
        failed=0,
        remainingCeilings=dict(ordinary=524288, tangent=198),
    )
    if result["plan"]["status"] != "blocked":
        raise ValueError("Reassess legacy provenance before planning")
    for key in (
        "targetedOnly",
        "extentCheck",
        "eligibleMWithoutLegacy",
        "overlaps",
    ):
        print(key, result[key])
    result["excludedLaunchRows"] = len(launches)
    result["latticeRows"] = int(launches.onLattice.sum())
    result["populationDigest"] = r._sha256_json(
        dict(
            parents=IDS[data.targetedOnly].tolist(),
            E=IDS[data.E].tolist(),
            M=IDS[data.M].tolist(),
            screen=v._file_sha256(ROOT / "screen.csv"),
        )
    )
    plot(data)
    targets.to_csv(ROOT / "targets.csv", index=False, mode="x")
    launches.to_csv(ROOT / "experimental.csv", index=False, mode="x")
    data.to_csv(ROOT / "ledger.csv", index=False, mode="x")
    d.dump(ROOT / "history.json", history)
    d.dump(ROOT / "decision.json", result)
    print(v._peak_memory())


def gate(keep, e, m):
    missing = [
        name
        for name, selected in (("E", e), ("M", m))
        if not np.any(keep & selected)
    ]
    if missing:
        return dict(
            status="blocked", emptySelectors=missing, matchedCostUpperBound=0
        )
    return dict(status="requires legacy provenance check")


# Pure design routines for synthetic verification only. The gate precedes any
# application of these routines to the study population.
def units(ids):
    result = {}
    for p in sorted(ids):
        key = min(p, (95 - p // 128) * 128 + p % 128)
        result.setdefault(key, []).append(p)
    equal(sum(map(len, result.values())), len(set(ids)))
    return result


def draw(strata, seed=730301):
    keys = sorted(k for k in strata if len(strata[k]))
    count = {k: len(strata[k]) for k in keys}
    seats = {k: min(2, count[k]) for k in keys}
    for _ in range(min(64, sum(count.values())) - sum(seats.values())):
        best = max(
            (k for k in keys if seats[k] < count[k]),
            key=lambda k: (4, 4, 3, 2, 1)[k[0]]
            * np.sqrt(count[k])
            / (seats[k] + 1),
        )
        seats[best] += 1
    result = {}
    for k in keys:
        rng = np.random.Generator(np.random.PCG64DXSM([seed, *k]))
        chosen = rng.choice(sorted(strata[k]), seats[k], replace=False)
        result[k] = (np.sort(chosen), seats[k] / count[k])
    return result


def variance(strata, denominator):
    """Inputs are (population unit count, unit × draw parent sums)."""
    if denominator <= 0:
        raise ValueError("Empty domain")
    total = var = conditional = 0.0
    for N, y in strata:
        n, j = y.shape
        if n < 1 or n > N or (n == 1 and N > 1) or j < 2:
            raise ValueError("Invalid stratum")
        means = y.mean(1)
        total += N * means.mean()
        noise = y.var(1, ddof=1).sum() / j
        conditional += (N / n) ** 2 * noise
        var += N / n * noise
        if n < N:
            var += N**2 * (1 - n / N) * means.var(ddof=1) / n
    return (
        total / denominator,
        var / denominator**2,
        conditional / denominator**2,
    )


def bounds(a, b, ref):
    """Binary disagreement difference, with -1 denoting unknown."""
    possible = [
        int(i != k) - int(j != k)
        for i in (0, 1)
        for j in (0, 1)
        for k in (0, 1)
        if a in (-1, i) and b in (-1, j) and ref in (-1, k)
    ]
    return min(possible), max(possible)


def offsets(purpose, j, parent):
    n = 16 if purpose == 0 else 64
    rng = np.random.Generator(np.random.PCG64DXSM([730302, purpose, j, parent]))
    u, vv = rng.random((n, 2 * n, 2)).transpose(2, 0, 1)
    return c.transform(
        (np.arange(n)[:, None] + u) / n, (np.arange(2 * n) + vv) / (2 * n)
    ).reshape(-1, 2)


if __name__ == "__main__":
    with d.offline():
        if sys.argv[1:] == ["preflight"]:
            ROOT = ROOT / "verified"
            ROOT.mkdir()
            screen(*baseline())
            audit()
        elif sys.argv[1:] == ["resume"]:
            ROOT = ROOT / "verified"
            # Recheck the immutable inputs and the full saved gate decision.
            import tempfile
            from shutil import copyfile

            saved = ROOT
            with tempfile.TemporaryDirectory() as tmp:
                ROOT = Path(tmp)
                copyfile(saved / "screen.csv", ROOT / "screen.csv")
                audit()
                for file in ROOT.iterdir():
                    equal(
                        v._file_sha256(file), v._file_sha256(saved / file.name)
                    )
            print(
                "Validated blocked preflight. Tangent and ordinary attempts 0."
            )
        else:
            raise SystemExit(
                "Choose preflight or resume. No tracing entry point."
            )
