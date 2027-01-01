# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Export a sealed ScreenTiles image without tracing or resampling."""

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import click
import h5py
import numpy as np
from PIL import Image

import spectre
from spectre.Visualization.RenderBeams import linear_to_srgb

_SIGNALS = {
    "stars": (("X", "Y", "Z"), "StarCatalog"),
    "white": (("white",), "UniformWhite"),
    "direction": (("dirR", "dirG", "dirB"), "CelestialDirection"),
    "checker": (("checker",), "BlackWhiteCheckerboard"),
    "band": (("bandR", "bandG", "bandB"), "AnalyticGalacticPlane"),
    "colored": (("coloredR", "coloredG", "coloredB"), "ColoredCheckerboard"),
}
_ALIASES = {name: key for key, (_, name) in _SIGNALS.items()}
_ASSESSMENTS = ("crossing", "model-absent", "numerical-miss", "incomplete")
_CHANNELS = (
    *_SIGNALS,
    *_ALIASES,
    "support",
    "unknown",
    "coverage",
    *_ASSESSMENTS,
)


def _verify(path):
    # Use the same full native reader as the ScreenTiles post-run check.
    # Build-tree wrappers need not have their bin directory on PATH.
    binary = Path(spectre.__file__).resolve().parents[2] / "TestScreenImage"
    if binary.parent.name != "bin" or not binary.is_file():
        binary = shutil.which("TestScreenImage")
    if not binary:
        raise click.ClickException(
            "Build TestScreenImage and put its bin directory on PATH."
        )
    result = subprocess.run(
        [binary, "verify", path], capture_output=True, text=True
    )
    if result.returncode or not result.stdout.startswith("Verified frame "):
        raise click.ClickException(
            f"Verification failed for {path}. Check the image manifest,"
            f" winning packs and checksums. {result.stderr.strip()}"
        )


def _display(values, exposure, tone_map):
    # Map the peak with a common RGB gain, preserving hue through clipping.
    positive = np.maximum(values, 0.0)
    peak = positive.max(axis=1, keepdims=True)
    ratios = positive / np.where(peak > 0, peak, 1)
    gain = 2.0**exposure
    level = np.minimum(peak, 1 / gain) * gain
    if tone_map == "asinh":
        level = np.arcsinh(10 * level) / np.arcsinh(10)
    return linear_to_srgb(ratios * level)


def _layout(manifest):
    # Native verification has already bound every descriptor to its column.
    if "Provenance" in manifest:
        rows = manifest["Channels/Descriptors"][:]
        if manifest["Provenance"].attrs["ImageMajor"] == 3:
            if list(rows["Name"]) != [b"X", b"Y", b"Z"] or any(
                r["Role"] != b"integrated"
                or r["Space"] != b"CIE-XYZ"
                or r["Background"] != b"StarCatalog"
                or r["Unit"] != b"relative-Y"
                for r in rows
            ):
                raise ValueError("Invalid integrated XYZ descriptors")
            return {"stars": [0, 1, 2]}, 3
        if not manifest["Provenance"].attrs["Legacy"] or any(
            r["Space"] != b"linear" or r["Role"] != b"component" for r in rows
        ):
            raise ValueError("Expected linear ScreenTiles diffuse means")
        positions = {
            (r["Background"].decode(), r["Component"].decode()): i
            for i, r in enumerate(rows)
        }
        layout = {}
        for key, (labels, background) in _SIGNALS.items():
            if key == "stars":
                continue
            components = (
                ("Value",) if len(labels) == 1 else ("Red", "Green", "Blue")
            )
            if (background, components[0]) in positions:
                layout[key] = [positions[background, c] for c in components]
        if sum(map(len, layout.values())) != len(rows):
            raise ValueError("Incomplete or unknown diffuse components")
        return layout, len(rows)

    count = int(manifest["Channels"][0])
    if not manifest["Legacy"][0] or any(
        manifest[f"Space{i}"][0] != b"linear"
        or manifest[f"Role{i}"][0] != b"component"
        for i in range(count)
    ):
        raise ValueError("Expected linear ScreenTiles diffuse means")
    indices = {manifest[f"Name{i}"][0].decode("ascii"): i for i in range(count)}
    layout = {
        name: [indices[key] for key in components]
        for name, (components, _) in _SIGNALS.items()
        if name != "stars" and all(key in indices for key in components)
    }
    if sum(map(len, layout.values())) != count:
        raise ValueError("Incomplete or unknown diffuse components")
    if manifest["ImageMinor"][0] == 1:
        stored = manifest["Backgrounds"][0].decode("ascii").split(",")
        if stored != [_SIGNALS[name][1] for name in layout]:
            raise ValueError("Backgrounds disagree with stored components")
    return layout, count


def _pixels(
    pack, start, count, channel, strict, exposure, tone_map, layout, stride
):
    if "stars" in layout:
        mask = pack["Support"][start : start + count]
        missing = mask != 0
        if channel == "support":
            return (~missing).astype(np.uint8)[:, None] * 255, np.count_nonzero(
                missing
            )
        xyz = pack["IntegratedXYZ"][3 * start : 3 * (start + count)].reshape(
            -1, 3
        )
        # CIE XYZ to linear sRGB, D65. Apply display transfer only here.
        rgb = (
            xyz
            @ np.array(
                [
                    [3.2404542, -1.5371385, -0.4985314],
                    [-0.969266, 1.8760108, 0.041556],
                    [0.0556434, -0.2040259, 1.0572252],
                ]
            ).T
        )
        values = _display(rgb, exposure, tone_map)
    else:
        unknown = pack["Unknown"][start : start + count]
        missing = unknown > 0
        if channel in _SIGNALS:
            means = pack["Means"][
                stride * start : stride * (start + count)
            ].reshape(-1, stride)
            values = _display(means[:, layout[channel]], exposure, tone_map)
        elif channel in _ASSESSMENTS:
            offset = 4 * start + _ASSESSMENTS.index(channel)
            values = pack["Assessment"][offset : 4 * (start + count) : 4][
                :, None
            ]
        else:
            values = (unknown if channel == "unknown" else 1 - unknown)[:, None]
    pixels = np.floor(255 * np.clip(values, 0, 1) + 0.5).astype(np.uint8)
    if strict:
        pixels = np.column_stack((pixels, (~missing).astype(np.uint8) * 255))
    return pixels, np.count_nonzero(missing)


def _read(path, channel, strict, exposure, tone_map):
    _verify(path)
    with h5py.File(path, "r") as manifest:
        layout, stride = _layout(manifest)
        if "stars" in layout:
            click.echo(
                "WARNING Experimental stellar map may omit folds or windings",
                err=True,
            )
            if channel not in ("stars", "support"):
                raise ValueError("Choose stars or support for a stellar image")
        elif channel == "support":
            raise ValueError("Support requires a stellar image")
        if channel in _SIGNALS and channel not in layout:
            available = ", ".join(
                f"{key} ({_SIGNALS[key][1]})" for key in layout
            )
            raise ValueError(
                f"Missing {_SIGNALS[channel][1]}. Available signals:"
                f" {available}"
            )
        if "Provenance" in manifest:
            width, height, frame = (
                int(manifest["Image"].attrs[key])
                for key in ("Width", "Height", "Frame")
            )
            attempt = int(manifest["Storage"].attrs["Attempt"])
            receipts = manifest["Storage/Packs"][:].reshape(-1, 4)
        else:
            width, height, frame, attempt = (
                int(manifest[key][0])
                for key in ("Width", "Height", "Frame", "Attempt")
            )
            receipts = manifest["Packs"][:].reshape(-1, 4)

    # Native verification proves exact coverage, including clipped edges,
    # and validates channel names, units, causes and finite sample values.
    depth = len(_SIGNALS[channel][0]) if channel in layout else 1
    raster = np.empty((height, width, depth + strict), dtype=np.uint8)
    total = 0
    for node, tiles, _, _ in receipts:
        if not tiles:
            continue
        source = path.parent / f"attempt-{attempt}" / f"pack-{node}.h5"
        with h5py.File(source, "r") as pack:
            for row in pack["Rectangles"][:].reshape(-1, 8):
                _, x, y, w, h, start, count, _ = map(int, row)
                pixels, missing = _pixels(
                    pack,
                    start,
                    count,
                    channel,
                    strict,
                    exposure,
                    tone_map,
                    layout,
                    stride,
                )
                raster[y : y + h, x : x + w] = pixels.reshape(h, w, -1)
                total += missing
    return (
        frame,
        total,
        Image.fromarray(raster[:, :, 0] if raster.shape[2] == 1 else raster),
    )


def _publish(image, output):
    # A same-directory hard link publishes without a check/rename race.
    with tempfile.NamedTemporaryFile(dir=output.parent) as file:
        image.save(file, format="PNG")
        file.flush()
        with Image.open(file.name) as decoded:
            if decoded.size != image.size or decoded.mode != image.mode:
                raise ValueError("PNG dimensions or mode changed")
            decoded.verify()
        os.link(file.name, output)


@click.command(name="render-image")
@click.argument("manifest", required=False, type=click.Path(path_type=Path))
@click.option(
    "--output", "-o", type=click.Path(path_type=Path), help="New PNG path."
)
@click.option(
    "--channel",
    type=click.Choice(_CHANNELS),
    default="direction",
    show_default=True,
)
@click.option(
    "--strict",
    is_flag=True,
    help="Make signals with unknown support transparent.",
)
@click.option(
    "--exposure",
    type=click.FloatRange(-32, 32),
    default=0.0,
    show_default=True,
    help="Signal gain in stops.",
)
@click.option(
    "--tone-map",
    type=click.Choice(["linear", "asinh"]),
    default="linear",
    show_default=True,
)
@click.option(
    "--list-channels",
    is_flag=True,
    help="Describe signals and diagnostic scales.",
)
@click.option(
    "--list-backgrounds",
    is_flag=True,
    help="Print one public background name per line without exporting.",
)
def render_image_command(
    manifest,
    output,
    channel,
    strict,
    exposure,
    tone_map,
    list_channels,
    list_backgrounds,
):
    """Export a published ScreenTiles frame.h5 or its directory as a PNG."""
    channel = _ALIASES.get(channel, channel)
    if manifest is not None:
        path = manifest.absolute()
        if path.is_dir():
            path /= "frame.h5"
        if (
            path.name != "frame.h5"
            or not path.is_file()
            or any(part.is_symlink() for part in (path, *path.parents))
        ):
            raise click.ClickException(
                f"Expected a published frame.h5 without symlinks at {path}"
            )
    if list_channels or list_backgrounds:
        signals = _SIGNALS
        if manifest is not None:
            _verify(path)
            try:
                with h5py.File(path, "r") as file:
                    signals, _ = _layout(file)
            except (OSError, ValueError, KeyError) as error:
                raise click.ClickException(str(error)) from error
        if list_backgrounds:
            for name in signals:
                click.echo(_SIGNALS[name][1])
            return
        for name in signals:
            meaning = _SIGNALS[name][1]
            click.echo(f"{meaning}  (--channel {name})")
        if "stars" in signals:
            click.echo("support  white where local support is clear")
            if manifest is not None:
                return
        click.echo(
            "unknown  unknown weight fraction\ncoverage  1 minus unknown"
        )
        for name, meaning in zip(
            _ASSESSMENTS,
            (
                "source crossings",
                "source absent in the model",
                "numerical misses",
                "incomplete traces",
            ),
        ):
            click.echo(f"{name}  weight fraction of {meaning}")
        click.echo("All fractions use black = 0 and white = 1.")
        return
    if manifest is None or output is None:
        raise click.UsageError(
            "Supply a published frame.h5 and --output FILE.png"
        )
    if not np.isfinite(exposure):
        raise click.UsageError("Exposure must be finite")
    if channel not in _SIGNALS and (strict or exposure or tone_map != "linear"):
        raise click.UsageError(
            "Strict, exposure and tone mapping apply only to signals"
        )
    if (
        output.suffix.lower() != ".png"
        or not output.parent.is_dir()
        or os.path.lexists(output)
        or any(part.is_symlink() for part in output.absolute().parents)
    ):
        raise click.ClickException(
            "Choose a new .png in an existing directory without symlinks:"
            f" {output}"
        )
    try:
        frame, total, image = _read(path, channel, strict, exposure, tone_map)
        _publish(image, output)
    except (OSError, ValueError, KeyError, RuntimeError) as error:
        raise click.ClickException(str(error)) from error
    click.echo(
        f"{path} frame={frame} channel={channel} {image.width}x{image.height}"
        + (
            f" flagged_pixels={total}"
            if channel in ("stars", "support")
            else f" unknown_pixels={total}"
        )
        + f" -> {output.absolute()}"
    )
