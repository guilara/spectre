# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Opt-in, uncalibrated spherical diffuse reconstruction from event tables."""

import numpy as np

from . import ReadEvents as ev
from ._Pybindings import _SphericalFilter, diffuse_skies

VERSION = "SphericalFilter-v1/C8-r0-v1/7562000/log"


def layout(meta):
    """Validate the full-sphere layout before scheduling tangent donors."""
    w, h = (int(meta["Resolution" + a]) for a in ("Right", "Down"))
    if not (
        meta["Projection"] == "Spherical(AngularExtent)"
        and meta["ProjectionParameter0"] == 360
        and meta["ProjectionParameter1"] == 180
        and meta["CenterRays"] == 1
        and meta["OnlyUpperHalf"] == 0
        and meta["NumRays"] == w * h
        and meta["EventMethod"] == "Tangent"
    ):
        raise ValueError("Require centered full-sphere tangent donors")
    return _SphericalFilter(w, h)


def reconstruct(table, identity):
    """Return lattice and node rows (launch, prediction, excursion).

    Identity is (VERSION, expected event key). Supply a complete merged frame
    in global pixel order. NaN predictions are unresolved, including displaced
    samples whose center has evidence for model absence.
    """
    ev.validate(table)
    g = layout(table.metadata)
    samples = table.samples
    n = int(table.metadata["NumRays"])
    if not (
        identity == (VERSION, table.request.key)
        and table.ranks == 1
        and table.rank == 0
        and np.array_equal(samples[:, 0], np.arange(n))
        and len(np.unique(samples[:, 1])) == n
        and not samples[:, 2:].any()
    ):
        raise ValueError("Mismatched spherical frame or donor coverage")
    d = table.arrays
    good = (d["Reason"] == ev.Reason.Valid) & (
        d["Assessment"][:, 0] == ev.Assessment.Crossing
    )
    for flag in ("Grazing", "Ambiguous", "Boundary"):
        good &= d[flag][:, 0] == 0
    rows = np.column_stack(
        (
            d["Direction"],
            d["Axes"].reshape(n, 6),
            d["Sky"][:, 0],
            d["Jacobian"].reshape(n, 6),
            good,
        )
    )
    return g, g.predict(rows)


def render(grid, nodes, first, count):
    """Filter bounded diffuse channels on a target tile.

    Return linear zero previews, strict means, conditional flux bounds and
    fractions in predicted, directly absent, unresolved order. This path
    makes no direct measurements at displaced nodes.
    """
    valid = np.isfinite(nodes[:, 6])
    value = np.zeros((len(nodes), 11))
    value[valid, :8] = diffuse_skies(np.ascontiguousarray(nodes[valid, 3:6]))
    value[:, 8] = valid
    value[:, 10] = ~valid
    mean = grid.average(first, count, value)
    area = np.array([grid.area(j) for j in range(first, first + count)])[
        :, None
    ]
    known = mean[:, :8]
    unknown = mean[:, 10:]
    return dict(
        partition=mean[:, 8:],
        preview_zero=known,
        strict=np.where(unknown > 0, np.nan, known),
        lower=area * known,
        upper=area * (known + unknown),
    )
