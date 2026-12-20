# Distributed under the MIT License.
# See LICENSE.txt for details.
import ctypes as c
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose as close

import spectre
import spectre.RayTracer

lib = c.CDLL(str(Path(__file__).parent / "binding/_Pybindings.so"))
arr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
lib.local_rates.argtypes = c.c_double, c.c_double, arr, arr
lib.local_rates.restype = None


def local(y, w, a=0.999, eta=1.0e-5):
    out = np.empty(143)
    data = np.ascontiguousarray(np.r_[y, w], dtype=float)
    assert data.shape == (14,)
    lib.local_rates(a, eta, data, out)
    overlap = out[21:].reshape(-1, 2)
    close(*overlap.T, rtol=2e-12, atol=2e-12)
    return out[:21].reshape(3, 7)


def run():
    worst = 0
    for a in (0.0, 0.5, 0.999):
        for x in (
            [1.3, 1.7, 0.51],
            [3.0, -1.0, 4.0],
            [43.0, 2.0, 25.0],
            [1.16, 0.04, 0.03] if a == 0.999 else [2.3, 0.2, 0.1],
        ):
            for scale in [1.0, 0.3]:
                y = np.r_[x, np.array([0.9, -0.6, 0.23]) * scale, 0.7]
                w = np.array([1.0, -0.2, 0.4, 0.5, -0.37, 0.2, -0.7])
                u = w[::-1]
                f, v, n = local(y, w, a)
                for col, val in [
                    (w * 0, 0),
                    (w * 2, v * 2),
                    (w + u * 0.37, v + 0.37 * local(y, u, a)[1]),
                    (np.eye(7)[6], 0),
                ]:
                    close(local(y, col, a)[1], val, atol=2e-12, rtol=2e-12)

                def fd(h):
                    return (
                        local(y + h * w, w, a)[0] - local(y - h * w, w, a)[0]
                    ) / (2 * h)

                for step in [1e-3, 5e-4]:
                    diff = (
                        64 * fd(step / 4) - 20 * fd(step / 2) + fd(step)
                    ) / 45 - v
                    worst = max(worst, max(abs(diff)))
                    close(diff, 0, atol=2e-10)
    print("Richardson max", worst)


if __name__ == "__main__":
    run()
