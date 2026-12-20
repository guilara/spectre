# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Opt-in endpoint substitutions on fixed Kerr beam meshes."""

import numpy as np
from numpy.linalg import norm
from numpy.testing import assert_allclose, assert_equal

from spectre.Visualization import BeamPair as pair


def transport(a, b, t):
    """Move both columns on the shorter arc, leaving missing values masked."""
    out = np.full_like(t, np.nan, dtype=float)
    den = 1 + np.sum(a * b, axis=1)
    good = (den > 1.0e-8) & np.isfinite(t).all((1, 2)) & np.isfinite(den)
    x, y, v = a[good], b[good], t[good]
    for u in x, y:
        assert_allclose(norm(u, axis=1), 1, rtol=2e-12, atol=2e-12)
    scale = np.maximum(1, norm(v, axis=(1, 2)))

    def dot(u, w):
        return (u[:, None] @ w) / scale[:, None, None]

    assert_allclose(dot(x, v), 0, atol=2.0e-12)
    w = v - (x + y)[:, :, None] * dot(y, v) * (scale / den[good])[:, None, None]
    same = (x == y).all(1)
    w[same] = v[same]
    # Short arcs here have condition close to one. Allow the inverse
    # denominator for a near-antipodal round trip.
    condition = den[good] / 2
    assert_allclose(dot(y, w) * condition[:, None, None], 0, atol=2.0e-12)

    def gram(m):
        return m.transpose(0, 2, 1) @ m

    assert_allclose(
        (gram(v) - gram(w)) * (condition / scale**2)[:, None, None],
        0,
        atol=2.0e-12,
    )
    j, s, _ = pair.jac(x, v)
    k, r, _ = pair.jac(y, w)
    assert_allclose((j - k) * condition / scale**2, 0, atol=2.0e-12)
    assert_allclose((s - r) * (condition / scale)[:, None], 0, atol=2.0e-12)
    back = (
        w - (x + y)[:, :, None] * dot(x, w) * (scale / den[good])[:, None, None]
    )
    assert_allclose(
        (back - v) * (condition / scale)[:, None, None], 0, atol=2.0e-12
    )
    out[good] = w
    return out


def mix(n, v, limit=np.inf):
    """Use directions from n and transported derivatives from v."""
    assert_equal(n["identity"], v["identity"])
    out = {k: a.copy() for k, a in n.items()}
    valid = n["usable"] & v["usable"]
    t = np.full_like(n["t"], np.nan)
    t[valid] = transport(v["n"][valid], n["n"][valid], v["t"][valid])
    valid &= np.isfinite(t).all((1, 2))
    if np.isfinite(limit):
        valid &= pair.e.angle(n["n"], v["n"]) <= limit
    out["label"][~valid] = -1
    out["label"][(n["label"] == 0) & (v["label"] == 0)] = 0
    out["n"][~valid] = np.nan
    t[~valid] = np.nan
    out.update(t=t, usable=valid)
    out["J"], out["sv"], out["reliable"] = pair.jac(out["n"], t)
    out["angular"] = np.where(valid, v["angular"], np.nan)
    return out


def gains(loss):
    """Signed gains for the two swap orders, allowing undefined support."""
    a, b, c, d = np.asarray(loss, float)
    slope = ((a - b) + (c - d)) / 2
    direction = ((a - c) + (b - d)) / 2
    scale = np.maximum(1, np.max(np.abs(loss), axis=0))
    assert_allclose(
        (slope + direction) / scale, (a - d) / scale, rtol=0, atol=1.0e-14
    )
    return dict(
        AB=a - b,
        CD=c - d,
        AC=a - c,
        BD=b - d,
        interaction=(a - b) - (c - d),
        GT=slope,
        Gn=direction,
        net=a - d,
    )


def check_launch(a, b):
    for k in [
        "identity",
        "LaunchAxes",
        "LaunchDirection",
        "PixelJacobian",
        "LaunchEnergy",
    ]:
        assert_equal(a[k], b[k])
    assert_equal(a["audit"][:, 10:31], b["audit"][:, 10:31])


def correct(y, f, w):
    """Apply the fixed-radius event map to physical fixed-time columns."""
    x = y[:3]
    den = x @ f[:3]
    if not np.isfinite(den) or abs(den) <= 1e-12 * norm(x) * norm(f[:3]):
        raise ValueError("Grazing or invalid crossing")
    wc = w - np.outer(f, x @ w[:3] / den)
    n = -y[3:6] / norm(y[3:6])
    s = -(np.eye(3) - np.outer(n, n)) @ wc[3:6] / norm(y[3:6])
    return wc, s
