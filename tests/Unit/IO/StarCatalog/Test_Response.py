# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Synthetic energy integrals with generated colour matching functions."""

import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import Test_Lookup as lookup

WAVE = np.linspace(360.0, 830.0, 9401)
BANDS = np.exp(-(((WAVE - np.array([[610], [545], [455]])) / 68) ** 2))
BANDS[:, [0, -1]] *= 0.5
BANDS *= 683 * 0.05
C = 299792458.0 * 1e9  # nm / s


def spectra(w):
    return np.array(
        [
            1e-6 * (w / 500) ** -2,
            1e-6 * (w / 500) ** -5 / np.expm1(2400 / w),
            1e-6 * (0.01 + np.exp(-(((w - 520) / 2) ** 2))),
        ]
    )


def integrate(g):
    return (g**5 * spectra(g * WAVE)) @ BANDS.T


def fixture():
    data = np.zeros((133, 62, 3), dtype="<f8")
    for i in range(133):
        data[i, :3] = np.log(integrate(0.72 + i / 200))
    mask = np.ones((133, 62), dtype="u1")
    mask[56, 61] = 0
    return b"GSCXYZ1S" + mask.tobytes() + data.tobytes()


def bolometric():
    # Isolated Gaussian line, integrated over its entire numerical support.
    observed = np.linspace(200.0, 900.0, 35001)
    step = observed[1] - observed[0]
    line = np.exp(-(((observed - 520) / 2) ** 2))
    energy = np.sum(line) * step
    np.testing.assert_allclose(energy, 2 * np.sqrt(np.pi), rtol=1e-11)
    for g in [0.72, 1.0, 1.38]:
        shifted = np.exp(-(((g * observed - 520) / 2) ** 2))
        for mu in (0.0, 0.125, g**-2, 3.5):
            ratio = np.sum(mu * g**5 * shifted) * step / energy
            expected = g**2 if mu == g**-2 else mu * g**4
            np.testing.assert_allclose(ratio, expected, rtol=1e-12, atol=0)


def analytic(exe, file, pin, products):
    queries = []
    expected = []
    for g in [0.72, 0.7331, 0.997, 1.0, 1.17, 1.2736, 1.38]:
        nu = C / WAVE
        source = C / (nu / g)
        f_nu = spectra(source) * source**2 / C
        converted = (g**3 * f_nu * C / WAVE**2) @ BANDS.T
        truth = integrate(g)
        np.testing.assert_allclose(converted, truth, rtol=2e-13)
        np.testing.assert_allclose(truth[0], integrate(1)[0] * g**3, rtol=2e-13)
        for mu in (0.0, 0.125, 0.25, g**-2, 3.5):
            for shape in range(3):
                queries.append(f"{shape} {g} {mu}\n")
                expected.append(mu * truth[shape])
    proc = subprocess.run(
        [exe, file, pin, *products],
        input="".join(queries),
        text=True,
        capture_output=True,
        check=True,
    )
    got = np.fromstring(proc.stdout, sep=" ").reshape(-1, 3)
    np.testing.assert_allclose(got, expected, rtol=0.005, atol=0)
    values = got.reshape(-1, 5, 3, 3)
    np.testing.assert_allclose(values[:, 2], 2 * values[:, 1], rtol=1e-13)
    g, mu = 1.17, 3.5
    row = values[4, 4, 0]
    for wrong in (
        integrate(g)[0],
        mu**2 * integrate(g)[0],
        mu * integrate(1 / g)[0],
        mu * g * integrate(g)[0],
    ):
        assert not np.allclose(row, wrong, rtol=0.005, atol=0)


def main(tools):
    bolometric()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        file = root / "response"
        data = fixture()
        pin = hashlib.sha256(data).hexdigest()
        file.write_bytes(data)
        base, kd, fits, masks = lookup.build(root, 83, tools)
        analytic(
            tools[0],
            file,
            pin,
            [*base, *kd, *fits[:2], *masks["HighContrast"][:2]],
        )

        def reject(raw, reason, expected=None):
            file.write_bytes(raw)
            result = subprocess.run(
                [tools[0], file, expected or hashlib.sha256(raw).hexdigest()],
                capture_output=True,
                text=True,
            )
            assert result.returncode == 1 and reason in result.stderr, result

        reject(data, "digest", "0" * 64)
        reject(data[:-1], "mapped file")
        reject(data + b"x", "mapped file")
        reject(b"OLDTABLE" + data[8:], "version")
        reject(data[:8] + b"\x02" + data[9:], "mask")
        reject(data[:8] + b"\0" + data[9:], "coefficient")
        reject(
            data[:-8] + np.array([np.nan], dtype="<f8").tobytes(), "coefficient"
        )


if __name__ == "__main__":
    main(sys.argv[1:])
