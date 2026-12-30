# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Optional flat previews of verified synthetic catalogues."""

import json

import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import gaussian_filter

from . import SyntheticSky as sky

PADDING = sky.ORIGINAL["psf"][1] + 2


def deposit(image, x, y, flux, wrap):
    """Bilinear deposition at zero-based pixel centres, including the seam."""
    width = image.shape[1]
    left = np.floor(x).astype(int)
    top = np.floor(y).astype(int)
    for col, wx in [(left, 1 - (x - left)), (left + 1, x - left)]:
        for row, wy in [(top, 1 - (y - top)), (top + 1, y - top)]:
            np.add.at(
                image,
                (row, col % width if wrap else col),
                flux * (wx * wy)[:, None],
            )


def tone(image):
    """D65 linear sRGB with a luminance shoulder and radial gamut compression."""
    gain, white = sky.EXPOSURE["stretch"]
    rgb = (
        image
        @ np.array(
            [
                [3.2404542, -1.5371385, -0.4985314],
                [-0.969266, 1.8760108, 0.041556],
                [0.0556434, -0.2040259, 1.0572252],
            ]
        ).T
    )
    Y = image[:, :, 1:2]
    chrom = sky.EXPOSURE["chroma"] * (rgb / np.maximum(Y, 1e-25) - 1)
    val = np.arcsinh(Y * gain) / np.arcsinh(white * gain)
    v = np.maximum(0, val - 0.55)
    lum = np.minimum(val, 0.55) + 0.45 * v / (0.45 + v)
    d = lum * chrom
    t = np.minimum(
        1,
        np.minimum(
            (1 - lum) / np.maximum(1e-15, d.max(2, keepdims=True)),
            lum / np.maximum(1e-15, -d.min(2, keepdims=True)),
        ),
    )
    rgb = np.clip(lum + t * d, 0, 1)
    enc = np.where(
        rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055
    )
    return np.rint(255 * enc).astype("u1")


def _display(linear, wrap):
    sigma, radius = sky.ORIGINAL["psf"]
    filtered = gaussian_filter(
        linear,
        sigma=(sigma, sigma, 0),
        radius=(radius, radius, 0),
        mode=("constant", "wrap" if wrap else "constant", "constant"),
    )
    filtered = filtered[PADDING:-PADDING]
    if not wrap:
        filtered = filtered[:, PADDING:-PADDING]
    image = Image.new("RGB", (filtered.shape[1], filtered.shape[0]))
    for row in range(0, filtered.shape[0], 96):
        image.paste(Image.fromarray(tone(filtered[row : row + 96])), (0, row))
    return image


def landmarks(preset):
    """Fixed synthetic coordinates of centres, knots and orientation markers."""
    points = {"Bulge": [0, 0]}
    centres = sky.EXTENDED["centres"]
    for name, position in zip(
        (
            "Cloud One",
            "Cloud Two",
            "Spiral",
            "Globular",
            "Open cluster",
            "Red association",
        ),
        centres,
    ):
        points[name] = position
        if preset == "v1" and name == "Cloud Two":
            break
    for number, (lon, lat, _) in enumerate(sky.ORIGINAL["knots"], 1):
        points[f"Disk {number}"] = [lon, lat]
    points["Bar"] = list(sky.offset(centres[0], 0.24, -0.5612))
    groups = [
        ("C1 knot", 0, sky.ORIGINAL["one_knots"]),
        ("C2 knot", 1, sky.ORIGINAL["two_knots"]),
    ]
    if preset != "v1":
        groups.extend(
            [
                (
                    "Arm",
                    2,
                    [sky.spiral_offset(*knot) for knot in sky.EXTENDED["arms"]],
                ),
                ("Chain", 4, sky.EXTENDED["blue"]),
                ("Guide", 4, [(-2.55, 0.82), (2.6, -0.75)]),
                ("Arc", 5, sky.EXTENDED["red"]),
            ]
        )
    for name, index, knots in groups:
        for number, pair in enumerate(knots, 1):
            points[f"{name} {number}"] = list(sky.offset(centres[index], *pair))
    return points


def _annotate(image, points):
    draw = ImageDraw.Draw(image, "RGBA")
    w, h = image.size
    for x in range(0, w, 256):
        draw.line((x, 0, x, h), (160, 208, 250, 70))
    for y in range(256, h, 256):
        draw.line((0, y, w, y), (160, 208, 250, 70))
    labels = {
        "Cloud One": (-142, 145),
        "Cloud Two": (90, 120),
        "Bulge": (120, -155),
        "Spiral": (128, -112),
        "Globular": (-164, 99),
        "Open cluster": (137, -105),
        "Red association": (-176, -113),
    }
    for name, (lon, lat) in points.items():
        x = (lon / 360 + 0.5) * w
        y = (0.5 - lat / 180) * h
        draw.ellipse((x - 5, y - 5, x + 5, y + 5), outline="#9fdffa", width=2)
        if name in labels:
            dx, dy = labels[name]
            draw.line((x, y, x + dx, y + dy), "#ffd59e", 2)
            draw.text(
                (x + dx, y + dy),
                name,
                "#ffd59e",
                anchor="lm" if dx > 0 else "rm",
                stroke_width=2,
                stroke_fill="black",
                font_size=28,
            )


def _deposit_panorama(image, lon, lat, flux):
    """Wrap longitude only. Keep polar spill until after convolution."""
    height = image.shape[0] - 2 * PADDING
    deposit(
        image,
        (lon / 360 + 0.5) * image.shape[1] - 0.5,
        (0.5 - lat / 180) * height - 0.5 + PADDING,
        flux,
        True,
    )


def render_preview(batches, recipe, digest, target):
    """Consume the entire verified stream before publishing any image."""
    w, h = 3072, 1536
    panorama = np.zeros((h + 2 * PADDING, w, 3))
    detail = recipe.preset != "v1"
    if detail:
        spiral = np.zeros((864 + 2 * PADDING, 1080 + 2 * PADDING, 3))
        basis = sky.frame(*sky.EXTENDED["centres"][2])
        focal = 540 / np.tan(7 * sky.DEGREE)
    for rows in batches:
        flux = rows["XYZ"].astype(float) * recipe.stride
        _deposit_panorama(panorama, rows["lon"], rows["lat"], flux)
        if detail:
            east, north, depth = (
                sky.direction(rows["lon"], rows["lat"]) @ basis.T
            ).T
            x = 539.5 + focal * east / np.maximum(depth, 1e-12)
            y = 431.5 - focal * north / np.maximum(depth, 1e-12)
            keep = (depth > 0) & (x >= -4) & (x < 1084) & (y >= -4) & (y < 868)
            deposit(
                spiral, x[keep] + PADDING, y[keep] + PADDING, flux[keep], False
            )
    points = landmarks(recipe.preset)
    replay = dict(
        manifest_sha256=digest,
        recipe=recipe.preset,
        seed=recipe.seed,
        sample_weight=recipe.stride,
        pixels=(
            "Top left edges, lon=x*360/3072-180, lat=90-y*180/1536. East right,"
            " north up. Wrap longitude."
        ),
        column_to_inertial=sky.ROTATION.tolist(),
        inverse=sky.ROTATION.T.tolist(),
        anchor=sky.ORIGINAL["anchor"],
        center_deg=0,
        EN_center_synthetic=sky.frame(*sky.ORIGINAL["clouds"][0]).tolist(),
        EN_center_inertial=sky.frame(*sky.ORIGINAL["anchor"]).tolist(),
        views={
            name: view
            for name, view in sky.ORIGINAL["views"].items()
            if name != "plane" or not detail
        },
        landmarks={
            key: dict(
                lb=value,
                inertial=(sky.ROTATION @ sky.direction(*value)).tolist(),
            )
            for key, value in points.items()
        },
        exposure=sky.EXPOSURE,
        psf_sigma_radius=sky.ORIGINAL["psf"],
    )
    if detail:
        replay["views"].update(
            {
                name: [1080, 864, *centre, span]
                for name, centre, span in zip(
                    sky.EXTENDED["names"][6:],
                    sky.EXTENDED["centres"][2:],
                    sky.EXTENDED["fields"],
                )
            }
        )
        replay.update(
            spiral_view=[1080, 864, 75, 38, 14],
            spiral_pa_ratio_pitch=sky.EXTENDED["spiral"],
        )
    target.mkdir(parents=True)
    image = _display(panorama, True)
    image.save(target / "sky.png")
    _annotate(image, points)
    image.save(target / "landmarks.png")
    if detail:
        _display(spiral, False).save(target / "spiral.png")
    (target / "camera-replay.json").write_text(
        json.dumps(replay, indent=2) + "\n"
    )
