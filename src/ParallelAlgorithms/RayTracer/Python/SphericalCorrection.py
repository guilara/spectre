# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Opt-in geometric diagnostics for shared spherical diffuse samples."""

import numpy as np

EXPONENTIAL_VERSION = "SphericalExp-v1"


def variation(center, target, axes, columns):
    """Apply angular columns to the spherical log in recorded launch axes."""
    c = np.clip(np.sum(center * target, axis=-1), -1, 1)
    v = target - c[..., None] * center
    s = np.linalg.norm(v, axis=-1)
    if np.any((s < 1.0e-14) & (c < 0)):
        raise ValueError("Antipodal launch")
    factor = np.divide(np.arctan2(s, c), s, out=np.ones_like(s), where=s > 0)
    local = np.einsum("...ij,...j->...i", axes, v * factor[..., None])
    return np.einsum("...ij,...i->...j", columns, local)


def exponential(sky, change):
    """Exponential map for tangent changes, retaining the original length."""
    length = np.linalg.norm(change, axis=-1)
    if np.any(np.abs(np.sum(sky * change, axis=-1)) > 1.0e-9 * (1 + length)):
        raise ValueError("Non-tangent sky variation")
    return (
        np.cos(length)[..., None] * sky
        + np.sinc(length / np.pi)[..., None] * change
    )


def neighbors(width, height):
    """Return left, right, up and down owners including seam and pole joins."""
    if width < 4 or width % 2 or height < 2:
        raise ValueError("Unsupported full sphere")
    index = np.arange(width * height).reshape(height, width)
    up = np.roll(index, 1, axis=0)
    down = np.roll(index, -1, axis=0)
    up[0] = np.roll(index[0], width // 2)
    down[-1] = np.roll(index[-1], width // 2)
    return np.stack(
        [np.roll(index, 1, axis=1), np.roll(index, -1, axis=1), up, down],
        axis=-1,
    ).reshape(-1, 4)


def affordable(work, limit):
    """Length of the longest consecutive prefix within an integer budget."""
    work = np.asarray(work)
    if (
        work.ndim != 1
        or work.dtype.kind not in "iu"
        or np.any(work < 0)
        or limit < 0
    ):
        raise ValueError("Invalid work or ceiling")
    cost = np.cumsum(work, dtype=np.uint64)
    if np.any(cost[1:] < cost[:-1]):
        raise OverflowError("Work overflow")
    return int(np.searchsorted(cost, limit, side="right"))
