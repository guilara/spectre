# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Uncalibrated C8 diffuse patches from chronological photon records."""

from dataclasses import dataclass
from math import isclose, radians, tan
from operator import index

from . import ReadEvents as ev
from ._Pybindings import C8, _filter_sources, _source_nodes, event_metadata


@dataclass(frozen=True)
class Patch:
    """Ordered targets, target mask and explicit direct fallback C8 keys."""

    request: ev.Request
    targets: tuple
    mask: tuple
    reconstruct: bool
    fallback: tuple


def _layout(meta, targets, mask, reconstruct, fallback):
    w, h = (int(meta["Resolution" + a]) for a in ("Right", "Down"))
    u, v = (meta["ProjectionParameter" + str(i)] for i in range(2))
    if not (
        meta["Projection"] == "Perspective(OpeningAngle)"
        and meta["CenterRays"]
        and not meta["OnlyUpperHalf"]
        and 0 < u < 180
        and 0 < v < 180
        and isclose(
            tan(radians(u) / 2) / w, tan(radians(v) / 2) / h, rel_tol=1.0e-12
        )
    ):
        raise ValueError("Require centered perspective with square pixels")
    if (
        len(set(targets)) != len(targets)
        or len(set(fallback)) != len(fallback)
        or (fallback and not reconstruct)
        or (reconstruct and meta["EventMethod"] == "Ray")
    ):
        raise ValueError("Duplicate target or incompatible reconstruction")
    grid = C8(w, h, False, 0.5 / tan(radians(u) / 2))
    samples = {}
    pixels = {}
    direct = set(fallback)
    for (x, y), active in zip(targets, mask, strict=True):
        if not (0 <= x < w and 0 <= y < h):
            raise ValueError("Pixel outside grid")
        if not active:
            continue
        omega, nodes = _source_nodes(grid, x, y)
        rows = []
        for parent, key, dx, dy, weight in nodes:
            if reconstruct and key not in direct:
                owner = (parent, 8 * w * h + parent, 0.0, 0.0)
                route = "prediction"
            else:
                owner = (parent, key, dx, dy)
                route = "fallback" if reconstruct else "direct"
            samples[owner[1]] = owner
            rows.append(((parent, key, dx, dy), owner, route, weight))
        pixels[x, y] = (omega, rows)
    if not direct.issubset(samples) or any(k >= 8 * w * h for k in direct):
        raise ValueError("Unused fallback")
    return tuple(samples.values()), pixels


def plan(
    session, policy, targets, *, mask=None, reconstruct=False, fallback=()
):
    """Plan exact node solves or fixed parent donors with explicit exceptions."""
    meta, _ = event_metadata(session, policy)
    targets = tuple((index(x), index(y)) for x, y in targets)
    mask = (True,) * len(targets) if mask is None else tuple(map(bool, mask))
    fallback = tuple(map(index, fallback))
    samples, _ = _layout(meta, targets, mask, reconstruct, fallback)
    return Patch(
        ev.plan(session, policy, samples), targets, mask, reconstruct, fallback
    )


def render(patch, table, *, preview_zero=False):
    """Replay a complete Events table. Return active pixels keyed by (x,y).

    Each pixel retains the ordered raw owner records. Masks are normalized
    weight, target assessment, usable, uncertain geometry and missing.
    """
    ev.validate(table)
    m = table.metadata
    samples, pixels = _layout(
        m, patch.targets, patch.mask, patch.reconstruct, patch.fallback
    )
    if (
        table.ranks != 1
        or table.rank != 0
        or samples != patch.request.samples
        or len(samples) != len(table.samples)
        or type(preview_zero) is not bool
    ):
        raise ValueError("Incomplete patch or invalid preview mode")
    data = table.lookup(samples, patch.request.key)
    records = {
        s[1]: {k: v[i].copy() for k, v in data.items()}
        for i, s in enumerate(samples)
    }
    result = {}
    for xy, (omega, rows) in pixels.items():
        inputs = []
        audit = []
        for node, owner, route, weight in rows:
            a = records[owner[1]]
            flagged = any(a[k][0] for k in ("Grazing", "Boundary", "Ambiguous"))
            columns = None
            if route == "prediction" and a["Reason"] == ev.Reason.Valid:
                columns = a["PixelJacobian"].T @ a["Jacobian"]
            delta = (node[2] - owner[2], node[3] - owner[3])
            inputs.append(
                (
                    weight,
                    int(a["Evidence"][0]),
                    int(a["Stop"][0]),
                    flagged,
                    delta,
                    a["Sky"][0],
                    columns,
                )
            )
            audit.append((node, owner, route, a))
        pixel = _filter_sources(omega, inputs, preview_zero)
        pixel.update(
            omega=omega,
            records=audit,
            frame=m["Frame"],
            epoch=m["Epoch"],
            key=patch.request.key,
            preview_zero=preview_zero,
        )
        result[xy] = pixel
    return result
