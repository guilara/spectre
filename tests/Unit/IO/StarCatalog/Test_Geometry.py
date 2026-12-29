# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Independent high-precision half-angle reference in degrees."""

import math
import random
import subprocess
import sys
from decimal import Decimal as D
from decimal import getcontext

getcontext().prec = 112
PI = D(
    "3.141592653589793238462643383279502884197169399375105820974944"
    "59230781640628620899862803482534211706798214808651328230665"
)


def sine(degrees):
    x = degrees * PI / 180
    term = total = x
    for k in range(1, 70):
        term *= -x * x / ((2 * k) * (2 * k + 1))
        total += term
    return total


def oracle(case):
    x, y, u, v, r = map(D, case)
    h = (
        sine((y - v) / 2) ** 2
        + sine(90 - y) * sine(90 - v) * sine((x - u) / 2) ** 2
    )
    margin = sine(r / 2) ** 2 - h
    if abs(margin) < D("1e-100"):
        return "B"
    return "I" if margin > 0 else "O"


def vectors():
    rng = random.Random(73404)
    for _ in range(320):
        yield (
            rng.random() * 360,
            rng.random() * 180 - 90,
            rng.random() * 360,
            rng.random() * 180 - 90,
            rng.random() * 180,
        )
    # Binary64 only proposes hard radii. Decimal decides their signs.
    for _ in range(40):
        x, y, u, v = (
            rng.random() * 360,
            rng.random() * 160 - 80,
            rng.random() * 360,
            rng.random() * 160 - 80,
        )
        a, b, t = map(math.radians, (y, v, x - u))
        r = math.degrees(
            math.acos(
                math.sin(a) * math.sin(b)
                + math.cos(a) * math.cos(b) * math.cos(t)
            )
        )
        for radius in (math.nextafter(r, 0.0), r, math.nextafter(r, 180.0)):
            yield (x, y, u, v, radius)
    for _ in range(80):
        yield (
            42 + rng.random() * 1e-7,
            12 + rng.random() * 1e-7,
            42.0,
            12.0,
            rng.random() * 1e-7,
        )
    for x, y, r in [
        (1.0, 0.0, 1.0),
        (359.0, 0.0, 1.0),
        (0.0, 1.0, 1.0),
        (90.0, 30.0, 90.0),
        (0.0, 90.0, 90.0),
        (0.0, -90.0, 90.0),
        (180.0, 0.0, 180.0),
        (1e-15, 0.0, 1e-15),
        (1e-12, 1e-12, 1.414213562373095e-12),
    ]:
        for radius in (r, math.nextafter(r, 0.0), math.nextafter(r, 180.0)):
            yield (x, y, 0.0, 0.0, radius)
    for x in (math.nextafter(90.0, 0.0), math.nextafter(90.0, 180.0)):
        yield (x, 30.0, 0.0, 0.0, 90.0)
    yield (180.0, 1e-14, 0.0, 0.0, math.nextafter(180.0, 0.0))
    yield (180.0, 1e-13, 0.0, 0.0, math.nextafter(180.0, 0.0))
    yield (123.0, 90.0, 321.0, 90.0, 0.0)
    yield (60.0, -90.0, 1.0, -90.0, 0.0)
    yield (180.0, -20.0, 0.0, 20.0, 180.0)
    # Probe both filters with narrow off-meridian rims. Decimal decides
    # membership from the exact input doubles, including the proposed radii.
    for _ in range(48):
        u = rng.uniform(1, 359)
        v = rng.uniform(-89, 89)
        x = u + rng.uniform(-0.8, 0.8)
        y = v + rng.uniform(-0.5, 0.5)
        h = math.sin(math.radians(y - v) / 2) ** 2 + (
            math.cos(math.radians(y))
            * math.cos(math.radians(v))
            * math.sin(math.radians(x - u) / 2) ** 2
        )
        r = math.degrees(2 * math.asin(math.sqrt(h)))
        for factor in (0.999999, 1.0, 1.000001):
            yield (x, y, u, v, r * factor)


def compare(exe):
    cases = list(vectors())
    text = "".join(" ".join(map(str, c)) + "\n" for c in cases)
    result = subprocess.run(
        [exe], input=text, capture_output=True, text=True, check=True
    )
    digits, *answers = result.stdout.splitlines()
    print(digits)
    counts = dict(
        pairs=len(cases),
        inside=0,
        outside=0,
        unresolved=0,
        fallback=0,
        forced=0,
    )
    for case, answer in zip(cases, answers, strict=True):
        truth = oracle(case)
        first, slow, second, forced = answer
        if (
            first != second
            or (first == "I" and truth == "O")
            or (first == "O" and truth != "O")
            or (first == "U" and truth != "B")
        ):
            raise RuntimeError((case, answer, truth))
        counts[{"I": "inside", "O": "outside", "U": "unresolved"}[first]] += 1
        counts["fallback"] += int(slow)
        counts["forced"] += int(forced)
        if first == "U":
            print("unresolved", case)
    if not 0 < counts["fallback"] < counts["forced"]:
        raise RuntimeError(counts)
    print(counts)


if __name__ == "__main__":
    compare(sys.argv[1])
