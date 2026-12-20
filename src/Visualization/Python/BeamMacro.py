# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Full cubic Hsieh-Clough-Tocher element for Cartesian beam data."""

import numpy as np

from spectre.Visualization import BeamHermite as h


def edges(tri):
    """Canonical edge direction runs from lower to higher vertex index."""
    pairs = np.stack([tri, np.roll(tri, -1, axis=1)], axis=-1)
    unique, inv = np.unique(
        np.sort(pairs, axis=-1).reshape(-1, 2), axis=0, return_inverse=True
    )
    return unique, inv.reshape(-1, 3)


def normals(segment):
    tangent = segment[..., 1, :] - segment[..., 0, :]
    length = np.linalg.norm(tangent, axis=-1)
    if np.any(length <= 0):
        raise ValueError("Zero length")
    tangent = tangent / length[..., None]
    return np.stack([-tangent[..., 1], tangent[..., 0]], axis=-1)


def children(x):
    return np.stack(
        [
            x,
            np.roll(x, -1, axis=1),
            np.broadcast_to(x.mean(1, keepdims=True), x.shape),
        ],
        axis=2,
    )


def operator(x, normal):
    """Return the verified 30 by 12 physical interpolation operator per face.

    Rows for internal traces sample unisolvent nodes of degrees 3 and 2.
    QR solves the redundant consistent system in translated, scaled cells.
    """
    if not np.isfinite(x).all() or not np.isfinite(normal).all():
        raise ValueError("Nonfinite geometry")
    scale = np.linalg.norm(x - np.roll(x, 1, axis=1), axis=-1).max(1)
    if np.any(abs(np.linalg.det(x[:, 1:] - x[:, :1])) <= 1.0e-9 * scale**2):
        raise ValueError("Degenerate cell")
    local = (x - x[:, :1]) / scale[:, None, None]
    sub = children(local)
    a = np.zeros((len(x), 42, 30))
    rhs = np.zeros((len(x), 42, 12))
    # Evaluate all ten scalar basis functions in parallel.
    for i in range(3):
        j = (i + 1) % 3
        s = slice(10 * i, 10 * i + 10)
        row = 7 * i

        def jet(k, p):
            return h.raw(3, np.eye(10), *h.basis(sub[:, k], p))

        for r, k in enumerate((i, j)):
            v, t = jet(i, local[:, k])
            l = row + 3 * r
            a[:, l, s] = v
            a[:, l + 1 : l + 3, s] = t.swapaxes(1, 2)
            rhs[:, l : l + 3, 3 * k : 3 * k + 3] = np.eye(3)
        _, t = jet(i, (local[:, i] + local[:, j]) / 2)
        a[:, row + 6, s] = (t @ normal[:, i, :, None])[..., 0]
        rhs[:, row + 6, 9 + i] = 1
        for k, sign in [(i, 1), (j, -1)]:
            block = slice(10 * k, 10 * k + 10)
            edge = sub[:, i, 1:]
            m = normals(edge)
            for r, u in enumerate([0.0, 1.0 / 3, 2.0 / 3, 1.0, 0.0, 0.5, 1.0]):
                v, t = jet(k, (1 - u) * edge[:, 0] + u * edge[:, 1])
                a[:, 21 + row + r, block] = sign * (
                    v if r < 4 else (t @ m[..., None])[..., 0]
                )
    cond = np.linalg.cond(a)
    if np.any(cond > 1.0e8):
        raise ValueError("Ill-conditioned macroelement")
    q, r = np.linalg.qr(a)
    mat = np.linalg.solve(r, q.swapaxes(1, 2) @ rhs)
    residual = abs(a @ mat - rhs).max((1, 2))
    if np.any(residual > 1.0e-10):
        raise ValueError("Inconsistent traces")
    mat[:, :, [1, 2, 4, 5, 7, 8, 9, 10, 11]] *= scale[:, None, None]
    return mat, cond, residual


def controls(mat, n, t, g):
    """Pack three vertex jets and three shared physical normal derivatives."""
    if not np.isfinite(g).all():
        raise ValueError("Missing edge normal")
    jets = np.concatenate([n[:, :, None, :], t.swapaxes(-1, -2)], axis=2)
    data = np.concatenate([jets.reshape(-1, 9, 3), g], axis=1)
    return (mat @ data).reshape(-1, 3, 10, 3)


def estimate(t, normal):
    return ((t + np.roll(t, -1, axis=1)) @ normal[..., None])[..., 0] / 2


def valid(n, ctrl):
    axis = n.sum(1)
    axis /= np.maximum(np.linalg.norm(axis, axis=1, keepdims=True), 1.0e-100)
    return (ctrl * axis[:, None, None, :]).sum(-1).min(-1) > 1.0e-8
