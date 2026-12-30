# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Deterministic offline star recipes. All sky angles are in degrees.

Directions use a right-handed synthetic equator and fixed inertial rotation.
The random counters, floating-point order and rounding are part of each
recipe. There are no measured bands, distances or calibrated fluxes.
"""

from functools import lru_cache

import numpy as np

SEED = 728435921
PRESETS = ("v1", "v2", "v2.1")
BLOCK_SIZE = 100000
DEGREE = np.pi / 180
ID_BASE = 1 << 63
RECORD = np.dtype(
    [
        ("id", "<u8"),
        ("lon", "<f8"),
        ("lat", "<f8"),
        ("component", "u1"),
        ("pop", "u1"),
        ("T", "<u2"),
        ("A", "<f4"),
        ("L", "<f4"),
        ("XYZ", "<f4", 3),
    ]
)
ORIGINAL = {
    "seed": 728435921,
    "names": ["iso", "thin", "thick", "bulge", "one", "two"],
    "counts": [3000000, 7500000, 3500000, 2000000, 3000000, 1000000],
    "block": 100000,
    "stride": 100,
    "clouds": [[-80, -33], [-56, -33]],
    "anchor": [81.28, -69.78],
    "knots": [
        [-139, -1, 0.38],
        [-104, -1, 0.23],
        [-44, -1.6, 0.54],
        [-20, 2, 0.28],
        [12, -1, 0.4],
        [23, 2.6, 0.23],
        [62, 1, 0.5],
        [115, 1, 0.36],
    ],
    "one_knots": [
        [-2.25, 1.35],
        [-1.55, 1.95],
        [-2.8, 0.65],
        [0.6, 2.55],
        [2.9, 0.9],
        [1.7, -1.9],
    ],
    "two_knots": [[-1.6, 0.25], [0.55, 1.2]],
    "psf": [0.63, 3],
    "stretch": [0.22, 650],
    "views": {
        "sky": [3072, 1536, 0, 0, 360],
        "cloud-one": [1536, 1152, -80, -33, 18],
        "cloud-two": [1280, 960, -56, -33, 11],
        "plane": [1536, 864, 0, 0, 68],
    },
}
EXTENDED = {
    "seed": 728435921,
    "names": [
        "iso",
        "thin",
        "thick",
        "bulge",
        "one",
        "two",
        "spiral",
        "globular",
        "open-cluster",
        "red-association",
    ],
    "counts": [
        2400000,
        7500000,
        3500000,
        2000000,
        3000000,
        1000000,
        300000,
        140000,
        60000,
        100000,
    ],
    "centres": [
        [-80, -33],
        [-56, -33],
        [75, 38],
        [145, -45],
        [-150, 55],
        [-35, 40],
    ],
    "sizes": [11, 5, 10, 3.7, 7, 8],
    "fields": [14, 6, 11, 12],
    "spiral": [55, 0.70, 18],
    "arms": [[0, 4.25], [0, 3.6], [0, 2.1], [1, 3.25], [1, 1.78]],
    "blue": [
        [-2.9, -1.15],
        [-2.05, -0.25],
        [-1.4, -0.48],
        [-0.5, 1.05],
        [0.24, 0.61],
        [1.35, 1.5],
        [2.1, 0.5],
        [3.03, 0.1],
    ],
    "red": [[-3, -0.93], [-0.7, 1.35], [2.5, 0.61], [2.1, -1.23]],
}
EXPOSURE = {"stretch": [0.034, 4200], "chroma": 1.32}
TEMPERATURES = np.array(
    [[3200, 4600], [4200, 5800], [5300, 7500], [8000, 16000], [16000, 30000]]
)


def direction(lon, lat):
    """Unit vector along longitude and latitude in degrees."""
    a, b = lon * DEGREE, lat * DEGREE
    return np.stack(
        [np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)], -1
    )


def frame(lon, lat):
    """Rows are local east, north and centre unit vectors."""
    return np.stack(
        [direction(lon + 90, 0), direction(lon, lat + 90), direction(lon, lat)]
    )


ROTATION = frame(*ORIGINAL["anchor"]).T @ frame(*ORIGINAL["clouds"][0])


def inertial(rows):
    """Return row vectors in the fixed inertial frame."""
    return direction(rows["lon"], rows["lat"]) @ ROTATION.T


def offset(center, east, north):
    """Exponential map of local tangent offsets in degrees."""
    r = np.hypot(east, north)
    scale = DEGREE * np.sinc(r / 180)
    e, n, f = frame(*center)
    v = (
        (east * scale)[..., None] * e
        + (north * scale)[..., None] * n
        + np.cos(r * DEGREE)[..., None] * f
    )
    return (
        np.arctan2(v[..., 1], v[..., 0]) / DEGREE,
        np.arctan2(v[..., 2], np.hypot(v[..., 0], v[..., 1])) / DEGREE,
    )


class Draws:
    """SplitMix64 finalizer on immutable row counters and numbered streams."""

    def __init__(self, index, seed):
        self.index = index
        self.seed = seed

    def __call__(self, stream, indices=slice(None)):
        with np.errstate(over="ignore"):
            bits = self.index[indices].astype("u8") + np.uint64(
                self.seed + stream * 10**10
            )
            for shift, factor in [
                (30, 0xBF58476D1CE4E5B9),
                (27, 0x94D049BB133111EB),
            ]:
                bits = (bits ^ (bits >> shift)) * np.uint64(factor)
            return ((bits ^ (bits >> 31)) >> 11) * 2.0**-53

    def normal(self, stream):
        return np.sqrt(-2 * np.log1p(-self(stream))) * np.cos(
            2 * np.pi * self(stream + 1)
        )


def foreground_dust(lon, lat):
    """Periodic plane screen in magnitudes at 550 nm."""
    a = lon * DEGREE
    height = lat - 1.5 * np.sin(a - 0.4) - 0.6 * np.sin(2 * a + 0.7)
    patch = np.exp(
        0.36 * np.sin(19 * a + 1.2 * lat)
        + 0.27 * np.cos(37 * a - 0.8 * lat)
        + 0.21 * np.sin(81 * a + 2 * lat)
        + 0.13 * np.sin(151 * a - 3 * lat)
    )
    return patch * (
        0.42 * np.exp(-0.5 * (height / 4) ** 2)
        + sum(
            depth
            * np.exp(
                -0.5
                * (
                    (
                        height
                        - center
                        - 0.9 * np.sin(frequency * a + center)
                        - 0.34 * np.sin(17 * a - center)
                    )
                    / width
                )
                ** 2
            )
            for center, frequency, depth, width in [
                (-1.7, 6, 1.8, 0.44),
                (0.15, 4, 3, 0.65),
                (1.9, 7, 1.3, 0.38),
            ]
        )
    )


@lru_cache(maxsize=1)
def reference_colors():
    """Unity-shift XYZ for 50 K and 0.01 mag bins.

    Wyman, Sloan and Shirley (2013), multi-lobe analytic approximation
    to CIE XYZ. Wavelength is in nm. Normalize intrinsic Planck Y first.
    """
    w = np.arange(380.0, 781.0, 5)

    def bell(m, p, q):
        return np.exp(-0.5 * ((w - m) * np.where(w < m, p, q)) ** 2)

    cm = np.stack(
        [
            0.362 * bell(442, 0.0624, 0.0374)
            + 1.056 * bell(599.8, 0.0264, 0.0323)
            - 0.065 * bell(501.1, 0.049, 0.0382),
            0.821 * bell(568.8, 0.0213, 0.0247)
            + 0.286 * bell(530.9, 0.0613, 0.0322),
            1.217 * bell(437, 0.0845, 0.0278)
            + 0.681 * bell(459, 0.0385, 0.0725),
        ],
        1,
    )
    T = np.arange(3200, 30001, 50)[:, None]

    def B(x):
        return x**-5 / np.expm1(14387769 / (T * x))

    L = B(w) / (B(w) @ cm[:, 1])[:, None]
    E = 10 ** (-0.4 * np.arange(401)[:, None] * 0.01 * (w / 550) ** -1.45)
    return np.stack([L @ (E * f).T for f in cm.T], 2)


def apply_extinction(temperature, extinction, luminosity):
    """Apply the combined screen once, returning linear relative XYZ."""
    return (
        reference_colors()[
            (temperature - 3200) // 50, np.rint(extinction * 100).astype(int)
        ]
        * luminosity[:, None]
    )


def generate_isotropic_field(draw):
    """Uniform longitude and sine latitude."""
    return 360 * draw(1) - 180, np.arcsin(2 * draw(2) - 1) / DEGREE


def generate_disk(draw, region, thin):
    """Warped disk with latitude rejection for spherical area."""
    lon, lat = generate_isotropic_field(draw)
    longitude = lon * DEGREE
    target = longitude.copy()
    # Fixed historical inverse CDF for the longitudinal enhancement.
    for _ in range(7):
        longitude -= (
            longitude
            + 0.55 * np.sin(longitude)
            + 0.06 * (np.sin(2 * longitude + 0.4) - np.sin(0.4))
            - target
        ) / (1 + 0.55 * np.cos(longitude) + 0.12 * np.cos(2 * longitude + 0.4))
    lon = longitude / DEGREE
    midplane = 1.5 * np.sin(longitude - 0.4) + 0.6 * np.sin(2 * longitude + 0.7)
    remaining = np.arange(len(lat))
    stream = 40
    while len(remaining):
        value = draw(stream, remaining) - 0.5
        lat[remaining] = midplane[remaining] - (2 if thin else 8) * np.sign(
            value
        ) * np.log1p(-2 * np.abs(value))
        remaining = remaining[
            (np.abs(lat[remaining]) >= 90)
            | (draw(stream + 1, remaining) > np.cos(lat[remaining] * DEGREE))
        ]
        stream += 2
    region[:] = 2 if thin else 1
    if thin:
        x, y, selector = draw.normal(4), draw.normal(6), draw(3)
        for index, (east, north, width) in enumerate(ORIGINAL["knots"]):
            members = (selector >= index * 0.0014) & (
                selector < (index + 0.55 + 0.055 * index) * 0.0014
            )
            lon[members], lat[members] = offset(
                (east, north), x[members] * width, y[members] * width
            )
            region[members] = 4 if index % 3 else 3
    return lon, lat


def generate_bulge(draw, region):
    """Two overlapping tilted populations about the synthetic origin."""
    scale = np.where(draw(3) < 0.8, 1, 1.85)
    x = draw.normal(4)
    region[:] = 1
    return offset(
        (0, 0),
        13 * x * scale,
        6 * draw.normal(6) * scale + 0.15 * 13 * x * scale,
    )


def generate_cloud_one(draw, region, x, y, selector):
    """Barred oval with a broken arm and extended halo."""
    region[:] = 5
    east = 2.65 * x + 0.24 * y * y - 0.1
    north = 1.96 * y - 0.28 * x
    members = selector < 0.29
    east[members] = 1.76 * x[members] + 0.24
    north[members] = 0.48 * y[members] + 0.37 * east[members] - 0.65
    region[members] = 1
    members = (selector >= 0.29) & (selector < 0.47)
    angle = 0.05 + 3.95 * draw(8) + 0.32 * (draw(8) > 0.52)
    radius = 2.05 + 0.65 * angle + 0.37 * x
    east[members] = (radius * np.cos(angle) + 0.48)[members]
    north[members] = (0.8 * radius * np.sin(angle) + 0.24 * y)[members]
    region[members] = 3
    members = selector > 0.96
    east[members] = 4.6 * x[members]
    north[members] = 3.65 * y[members]
    knots = ORIGINAL["one_knots"]
    edges = [0.47, 0.51, 0.525, 0.536, 0.556, 0.578, 0.59]
    width = [0.37, 0.22, 0.18, 0.41, 0.33, 0.3]

    return east, north, knots, edges, width


def generate_cloud_two(draw, region, x, y, selector):
    """Inclined core with a broken wing and tidal tail."""
    east = 0.79 * x - 0.44 * y + 0.12
    north = 1.16 * y + 0.16 * x
    region[:] = 1
    members = selector < 0.36
    extent = 3.4 * draw(8) + 0.56 * (draw(8) > 0.54)
    east[members] = (-extent + 0.48 * x)[members]
    north[members] = (0.58 * np.sin(1.7 * extent) + 0.38 * y + 0.64)[members]
    region[members] = 3
    members = (selector >= 0.36) & (selector < 0.44)
    east[members] = (-1.4 - 1.6 * np.abs(x))[members]
    north[members] = (0.53 * y + 0.13 * east)[members]
    region[members] = 5
    knots = ORIGINAL["two_knots"]
    edges = [0.44, 0.505, 0.54]
    width = [0.25, 0.19]

    return east, north, knots, edges, width


def generate_cloud(draw, region, first):
    """Add the compact associations and internal dust in tangent space."""
    x, y, selector = draw.normal(4), draw.normal(6), draw(3)
    recipe = generate_cloud_one if first else generate_cloud_two
    east, north, knots, edges, width = recipe(draw, region, x, y, selector)
    for index, (lon, lat) in enumerate(knots):
        members = (selector >= edges[index]) & (selector < edges[index + 1])
        scale = width[index] * np.where(draw(9) < 0.26, 0.37, 1)
        east[members] = (lon + x * scale)[members]
        north[members] = (lat + y * scale)[members]
        region[members] = 4
    internal = (
        0.32
        * draw(10)
        * np.exp(
            0.62 * np.sin(3 * east + north)
            + 0.43 * np.cos(4 * north - east)
            + 0.38 * np.sin(9 * east - 7 * north)
        )
    )

    return offset(ORIGINAL["clouds"][0 if first else 1], east, north), internal


def spiral_offset(arm, radius, phase=0):
    """Projected logarithmic spiral offsets in east and north degrees."""
    position_angle, ratio, pitch = EXTENDED["spiral"]
    position_angle *= DEGREE
    angle = np.log(radius / 4.25) / np.tan(pitch * DEGREE) + arm * np.pi + phase
    east = radius * np.cos(angle)
    north = ratio * radius * np.sin(angle)
    return east * np.sin(position_angle) - north * np.cos(
        position_angle
    ), east * np.cos(position_angle) + north * np.sin(position_angle)


def short_arm_radius_offset(fraction):
    """Smooth transition in degrees on the shorter arm only."""
    t = np.clip((fraction - 0.75) / 0.16, 0.0, 1.0)
    return 0.18 * (t * t * (3 - 2 * t))


def generate_spiral_galaxy(
    draw, region, selector, x, y, fraction, azimuth, smooth
):
    """Old disk, unequal arms, a dust lane and fixed blue knots."""
    # symmetric old disk with soft gamma profile
    radius = -1.06 * np.log((1 - draw(8)) * (1 - draw(9)))
    east, north = spiral_offset(0, radius, 2 * np.pi * azimuth)
    region[:] = 1
    core = selector < 0.15
    east[core] = 0.49 * x[core]
    north[core] = 0.4 * y[core]
    region[core] = 0
    arm = (selector > 0.679).astype(int)
    members = (selector >= 0.37) & (selector < 0.91)
    radius = 1.12 + (4.13 - 0.96 * arm) * fraction + 0.14 * x

    # The historical window is independent of the short-arm correction.
    step = 0.18 * (fraction > 0.82)
    if smooth:
        step = np.where(arm == 1, short_arm_radius_offset(fraction), step)
    radius += 0.25 * ((fraction > 0.35) & (fraction < 0.75)) + step
    center_east, center_north = spiral_offset(
        arm, np.maximum(0.15, radius), 0.15 * y
    )
    east[members] = center_east[members] + 0.11 * x[members]
    north[members] = center_north[members] + 0.11 * draw.normal(10)[members]
    region[members] = 2
    internal = np.where(
        members & (arm == 0),
        0.72 * np.exp(-0.5 * ((y - 1.05) / 0.52) ** 2),
        0.08 * draw(12),
    )
    for knot, (arm, radius) in enumerate(EXTENDED["arms"]):
        members = (selector >= [0.91, 0.949, 0.963, 0.974, 0.99][knot]) & (
            selector < [0.949, 0.963, 0.974, 0.99, 1][knot]
        )
        center_east, center_north = spiral_offset(arm, radius)
        east[members] = center_east + 0.16 * x[members]
        north[members] = center_north + 0.16 * y[members]
        region[members] = 3

    return east, north, internal


def generate_globular_cluster(draw, region, fraction, azimuth):
    """Softly truncated, centrally concentrated gold cluster."""
    radius = 0.45 * np.sqrt(fraction / (1 - fraction))
    radius = (
        radius / (1 + (radius / 2.2) ** 4) ** 0.25 * (0.96 + 0.08 * draw(8))
    )
    east = radius * np.cos(2 * np.pi * azimuth)
    north = radius * np.sin(2 * np.pi * azimuth)
    region[:] = 4
    east += 0.06 * radius * radius

    return east, north


def generate_open_cluster(index, region, selector, x, y, fraction):
    """Loose blue chain with two orange guides."""
    group = np.searchsorted(
        [0.09, 0.26, 0.34, 0.47, 0.58, 0.81, 0.94], fraction
    )
    center_east, center_north = np.array(EXTENDED["blue"])[group].T
    width = np.where(
        selector < 0.3, 0.8, np.where(selector < 0.74, 0.34, 0.125)
    )
    east = center_east + width * x
    north = center_north + 0.85 * width * y
    region[:] = 2
    region[selector > 0.74] = 3
    # Orange guide stars
    for guide, (center_east, center_north) in enumerate(
        [(-2.55, 0.82), (2.6, -0.75)]
    ):
        members = index == 100 * guide
        east[members] = center_east
        north[members] = center_north
        region[members] = 6

    return east, north


def generate_red_association(draw, region, selector, x, y, fraction, azimuth):
    """Broken arc with patchy internal extinction."""
    group = np.searchsorted([0.26, 0.69, 0.90], fraction)
    center_east, center_north = np.array(EXTENDED["red"])[group].T
    east = center_east + 0.45 * x
    north = (
        center_north + 0.42 * y + np.array([0.44, 0.11, -0.32, 0.08])[group] * x
    )
    members = selector < 0.25
    extent = -3.9 + 8 * draw(8)
    east[members] = (extent + 0.32 * x)[members]
    north[members] = (1.45 - 0.205 * (extent + 0.12) ** 2 + 0.39 * y)[members]
    members = selector < 0.07
    east[members] = (-3.9 - 0.72 * x)[members]
    north[members] = (-2.1 + 0.64 * y - 0.4 * x)[members]
    region[:] = 5
    region[selector < 0.25] = 7
    internal = np.maximum(
        0.35,
        3.15
        + 0.39 * np.cos(4 * east + north)
        + 0.28 * np.sin(7 * north - east)
        + 0.52 * (azimuth - 0.5)
        - 0.95 * (draw(9) < 0.07),
    )

    return east, north, internal


FIELD_WEIGHTS = np.array(
    [
        [0.015, 0.36, 0.48, 0.14, 0.005],
        [0.032, 0.75, 0.20, 0.018, 0],
        [0.01, 0.22, 0.44, 0.31, 0.02],
        [0.006, 0.064, 0.20, 0.66, 0.07],
        [0.004, 0.036, 0.08, 0.68, 0.2],
        [0.012, 0.27, 0.45, 0.26, 0.008],
    ]
)

LANDMARK_WEIGHTS = np.array(
    [
        [0.055, 0.81, 0.135, 0, 0],
        [0.014, 0.4, 0.39, 0.19, 0.006],
        [0.002, 0.04, 0.12, 0.73, 0.108],
        [0, 0.015, 0.035, 0.63, 0.32],
        [0.085, 0.68, 0.228, 0.007, 0],
        [0.18, 0.77, 0.05, 0, 0],
        [1, 0, 0, 0, 0],
        [0.06, 0.8, 0.14, 0, 0],
    ]
)


def _positions(name, draw, index, region, smooth):
    """Return (longitude, latitude) and internal extinction."""
    if name == "iso":
        return generate_isotropic_field(draw), 0
    if name in ("thin", "thick"):
        return generate_disk(draw, region, name == "thin"), 0
    if name == "bulge":
        return generate_bulge(draw, region), 0
    if name in ("one", "two"):
        return generate_cloud(draw, region, name == "one")
    selector, x, y, fraction, azimuth = (
        draw(1),
        draw.normal(2),
        draw.normal(4),
        draw(6),
        draw(7),
    )
    internal = 0
    if name == "spiral":
        east, north, internal = generate_spiral_galaxy(
            draw, region, selector, x, y, fraction, azimuth, smooth
        )
    elif name == "globular":
        east, north = generate_globular_cluster(draw, region, fraction, azimuth)
    elif name == "open-cluster":
        east, north = generate_open_cluster(
            index, region, selector, x, y, fraction
        )
    else:
        east, north, internal = generate_red_association(
            draw, region, selector, x, y, fraction, azimuth
        )
    return (
        offset(
            EXTENDED["centres"][EXTENDED["names"].index(name) - 4], east, north
        ),
        internal,
    )


def _photometry(rows, name, draw, region, index, internal):
    """Draw population and intrinsic Y, then apply both screens once."""
    field = name in ORIGINAL["names"]
    weights = FIELD_WEIGHTS if field else LANDMARK_WEIGHTS
    thresholds = weights.cumsum(1)[region, :4]
    value = draw(13)[:, None]
    population = (value > thresholds if field else value >= thresholds).sum(1)
    if name == "open-cluster":
        population = np.where((population == 0) & (region != 6), 2, population)
    rows["pop"] = population
    low, high = TEMPERATURES[population].T
    if name == "red-association":
        high = np.where(
            population == 0, 3800, np.where(population == 1, 4950, high)
        )
    if name == "globular":
        high = np.where(population == 0, 4250, high)
    rows["T"] = 50 * np.rint((low + (high - low) * draw(14)) / 50)
    depth = np.where(draw(11) < 0.19, 0, 0.25 + 0.75 * draw(12))
    rows["A"] = np.round(
        np.clip(
            foreground_dust(rows["lon"], rows["lat"]) * depth + internal, 0, 4
        ),
        2,
    )
    if field:
        scale = [0.32, 1, 0.78, 1, 0.46, 0.36][ORIGINAL["names"].index(name)]
        luminosity = (
            (0.00025 + 0.99975 * draw(15)) ** (-0.82)
            * np.array([5, 1, 0.93, 1.28, 1.85])[population]
            * scale
        )
    else:
        luminosity = (
            (0.002 + 0.998 * draw(15)) ** (-0.76)
            * np.array([3.1, 1, 1, 1.36, 1.65])[population]
            * np.array([0.78, 0.71, 1.55, 1.9, 1.04, 16, 1, 11])[region]
        )
    if name == "red-association":
        luminosity = np.minimum(
            430, luminosity * np.where(population == 0, 4, 1)
        )
    if name == "open-cluster":
        luminosity[region == 6] = 1250
        rows["T"][region == 6] = 3500
        luminosity[(index % 7500 == 500) & (population >= 3)] = 1000
    rows["L"] = luminosity
    rows["XYZ"] = apply_extinction(rows["T"], rows["A"], rows["L"])


def layout(preset):
    """Yield first physical row, component name and count in storage order."""
    if preset not in PRESETS:
        raise ValueError("Unknown sky preset")
    params = ORIGINAL if preset == "v1" else EXTENDED
    names = params["names"]
    order = names if preset == "v1" else [names[0], *names[6:], *names[1:6]]
    first = 0
    for name in order:
        count = params["counts"][names.index(name)]
        yield first, name, count
        first += count


def identity_start(name):
    """First unsigned ID for a component, independent of recipe and file."""
    code = EXTENDED["names"].index(name)
    return ID_BASE + sum((ORIGINAL["counts"] + EXTENDED["counts"][6:])[:code])


def generate_synthetic_sky(preset, seed, start, stop, stride=1):
    """Generate a bounded slice by physical row, including mixed blocks."""
    if (
        not 0 <= start < stop <= 20000000
        or stop - start > BLOCK_SIZE
        or stride not in (1, 100)
    ):
        raise ValueError("Invalid sky slice")
    rows = np.empty(len(range(start, stop, stride)), RECORD)
    for first, name, count in layout(preset):
        begin = max(0, (first - start + stride - 1) // stride)
        end = min(len(rows), (first + count - start + stride - 1) // stride)
        if end <= begin:
            continue
        batch = rows[begin:end]
        index = start + stride * np.arange(begin, end) - first
        code = EXTENDED["names"].index(name)
        base = identity_start(name)
        counter = (
            base - ID_BASE if name in ORIGINAL["names"] else 100000000 * code
        )
        draw = Draws(counter + index, seed)
        batch["id"] = np.uint64(base) + index.astype("u8")
        batch["component"] = code
        region = np.zeros(len(index), int)
        (batch["lon"], batch["lat"]), internal = _positions(
            name, draw, index, region, preset == "v2.1"
        )
        _photometry(batch, name, draw, region, index, internal)
    return rows
