# Distributed under the MIT License.
# See LICENSE.txt for details.
from check import *


def oracle(y, a):
    x, b, z = y[:3]
    pi = y[3:6]
    u = (x * x + b * b + z * z - a * a) * 0.5
    d = np.sqrt(u * u + a * a * z * z)
    r = np.sqrt(u + d)
    dr = (r * r * y[:3] + [0, 0, a * a * z]) / (2 * r * d)
    H = 2 * r**3 / (r**4 + a * a * z * z)
    dh = H * (
        3 * dr / r
        - (4 * r**3 * dr + [0, 0, 2 * a * a * z]) / (r**4 + a * a * z * z)
    )
    l = np.array(
        [
            (r * x + a * b) / (r * r + a * a),
            (r * b - a * x) / (r * r + a * a),
            z / r,
        ]
    )
    dl = np.array([[r, -a, 0], [a, r, 0], [0, 0, 1 / r]], dtype=y.dtype)
    dl[:, :2] = (dl[:, :2] + np.outer(dr, y[:2] - 2 * r * l[:2])) / (
        r * r + a * a
    )
    dl[:, 2] -= dr * z / r**2
    ll = np.outer(l, l)
    gamma = np.eye(3) + H * ll
    dg = dh[:, None, None] * ll + H * (
        dl[:, :, None] * l + l[:, None] * dl[:, None, :]
    )
    G = np.linalg.inv(gamma)
    dG = -G @ dg @ G
    alpha = (1 + H) ** (-0.5)
    da = -(alpha**3) * dh / 2
    beta = G @ (H * l)
    db = dG @ (H * l) + (np.outer(dh, l) + H * dl) @ G
    cov = db @ gamma
    K = (np.einsum("k,kij->ij", beta, dg) + cov + cov.T) / (2 * alpha)
    v = G @ pi
    L = alpha * v @ K @ v - v @ da
    return (
        np.r_[
            alpha * v - beta,
            -da + db @ pi - alpha * 0.5 * (dG @ pi) @ pi - pi * L,
            L,
        ],
        G,
    )


def verify():
    run()
    err = []
    for a in (0.0, 0.5, 0.999):
        for x in (
            [1.3, 1.7, 0.51],
            [3.0, -1.0, 4.0],
            [43.0, 2.0, 25.0],
            [1.16, 0.04, 0.03] if a == 0.999 else [2.3, 0.2, 0.1],
        ):
            y = np.r_[x, 0.9, -0.6, 0.23, 0.7]
            for constrained in [False, True]:
                if constrained:
                    y[3:6] /= np.sqrt(y[3:6] @ oracle(y, a)[1] @ y[3:6])
                for w in np.vstack(
                    [np.eye(7), [1.0, -0.2, 0.4, 0.5, -0.37, 0.2, -0.7]]
                ):
                    f, v, n = local(y, w, a)
                    g = oracle(y + 1e-25j * w, a)[0]
                    for left, right in [(f, g.real), (v, g.imag / 1e-25)]:
                        close(left, right, rtol=2e-12, atol=2e-12)
                        err.append(max(abs(left - right)))
    print("complex step max", max(err))


if __name__ == "__main__":
    verify()
