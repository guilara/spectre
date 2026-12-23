# Distributed under the MIT License.
# See LICENSE.txt for details.
"""Local triangular beam experiments. No tracer or reference data."""

from functools import lru_cache
from itertools import permutations
from math import factorial, prod

import numpy as np

from spectre.Visualization import BeamHermite as h


def center(x, controls, point, direction):
    """Replace the bubble at the realized point, retaining radial scale."""
    bary, grad = h.basis(x, point)
    if not np.all(bary > 0) or not np.isfinite(direction).all():
        raise ValueError("Unavailable or exterior centroid")
    value, _ = h.raw(3, controls, bary, grad)
    new = controls.copy()
    new[-1] += (np.linalg.norm(value) * direction - value) / (6 * bary.prod())
    return new


def split(tri, index):
    return [[tri[i], tri[(i + 1) % 3], index] for i in range(3)]


def features(x, n, t):
    length, extent, residual, rate = [], [], [], []
    for i, j in permutations(range(3), 2):
        e = x[j] - x[i]
        length.append(np.linalg.norm(e))
        extent.append(np.linalg.norm(t[i] @ e))
        residual.append(np.linalg.norm(n[j] - n[i] - (t[i] + t[j]) @ e / 2))
        rate.append(residual[-1] / length[-1])
    sv = np.linalg.svd(t, compute_uv=False)
    stable = np.all(sv[:, 1] > 1e-12 * sv[:, 0])
    s = min(sv[:, 1])
    return dict(
        longest=max(length),
        a=max(extent),
        R=max(residual),
        D=max(rate),
        s=s,
        W=max(rate) / s if stable else np.nan,
    )


def orders(frame):
    out = {}
    for key in ("a", "R", "D", "W", "gc", "vertex", "combined", "longest"):
        fields = {
            "vertex": ["mixed", "D"],
            "combined": ["mixed", "flag", "D"],
        }.get(key, [key])
        out[key] = frame.sort_values(
            fields + ["face"],
            ascending=[False] * len(fields) + [True],
            na_position="first" if key == "W" else "last",
        ).face.tolist()
    return out


@lru_cache(None)
def indices(d):
    return tuple(
        (i, j, d - i - j) for i in range(d + 1) for j in range(d + 1 - i)
    )


@lru_cache(None)
def mult(a):
    return factorial(sum(a)) // prod(map(factorial, a))


def lift(array):
    ratios = [float(x).as_integer_ratio() for x in np.ravel(array)]
    den = max(b for _, b in ratios)
    vals = [a * (den // b) for a, b in ratios]
    return np.array(vals, dtype=object).reshape(np.shape(array)).tolist(), den


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
CHILDREN = (
    ((0, 0), (0, 1), (0, 2)),
    ((0, 1), (1, 1), (1, 2)),
    ((0, 2), (1, 2), (2, 2)),
    ((1, 2), (0, 2), (0, 1)),
)


def numerator(x, ctrl, d):
    """Exact Bernstein vector and positive denominator on binary inputs."""
    c, q = lift(ctrl)
    p, r = lift(x)
    u, v = [[a - b for a, b in zip(y, p[0])] for y in p[1:]]
    det = u[0] * v[1] - u[1] * v[0]
    axis = list(map(sum, zip(*c[:3])))
    if not det or min(dot(axis, w) for w in c) <= 0:
        raise ValueError("No common positive projection or degenerate face")
    a = {tuple(k.count(i) for i in range(3)): w for k, w in zip(h.powers(d), c)}

    def derivative(i):
        return {
            k: [
                d * mult(k) * (b - e)
                for b, e in zip(a[add(k, UNIT[i])], a[add(k, UNIT[0])])
            ]
            for k in indices(d - 1)
        }

    cross = {k: [0] * 3 for k in indices(2 * d - 2)}
    dv = derivative(2)
    for i, w in derivative(1).items():
        for k, y in dv.items():
            z = cross[add(i, k)]
            for l in range(3):
                z[l] += w[l - 2] * y[l - 1] - w[l - 1] * y[l - 2]
    n = 3 * d - 2
    poly = dict.fromkeys(indices(n), 0)
    for i, w in a.items():
        for k, y in cross.items():
            poly[add(i, k)] += mult(i) * dot(w, y)
    scale = factorial(n) * r * r * (1 if det > 0 else -1)
    return tuple(poly[i] * (scale // mult(i)) for i in indices(n)), factorial(
        n
    ) * q**3 * abs(det)


@lru_cache(None)
def transforms(n):
    """Integer blossom matrices. Each argument contributes a factor two."""
    rows = []
    for child in CHILDREN:
        for k in indices(n):
            weights = {(0, 0, 0): 1}
            for m, pair in zip(k, child):
                for _ in range(m):
                    tmp = {}
                    for alpha, w in weights.items():
                        for i in pair:
                            beta = add(alpha, UNIT[i])
                            tmp[beta] = tmp.get(beta, 0) + w
                    weights = tmp
            rows.append(
                tuple((indices(n).index(i), w) for i, w in weights.items())
            )
    return rows


def vertices(path):
    v = np.eye(3)
    for i in path:
        v = v[np.array(CHILDREN[int(i)])].mean(1)
    return v


def certify(x, ctrl, d=3, depth=6, limit=4096):
    """Return leaves, strict interior sign witnesses and visited count."""
    a, _ = numerator(x, ctrl, d)
    n = 3 * d - 2
    weights = tuple(map(mult, indices(n)))
    todo = [("", a)]
    visited = 0
    leaves = []
    witness = {}
    while todo:
        path, c = todo.pop()
        visited += 1
        sign = 1 if min(c) > 0 else -1 if max(c) < 0 else 0
        if len(witness) < 2:
            val = dot(c, weights)
            if val:
                witness.setdefault(1 if val > 0 else -1, path)
        if sign or len(path) >= depth or visited + len(todo) + 4 > limit:
            leaves.append((path, sign))
        else:
            data = [sum(c[i] * w for i, w in row) for row in transforms(n)]
            for i in reversed(range(4)):
                todo.append(
                    (path + str(i), data[i * len(c) : (i + 1) * len(c)])
                )
    assert sum(4 ** (depth - len(k)) for k, _ in leaves) == 4**depth
    return leaves, witness, visited
