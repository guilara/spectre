# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Export a sealed ScreenTiles diffuse image without tracing or resampling."""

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
    "direction": (slice(1, 4), "sky direction RGB (default)"),
    "white": (slice(0, 1), "white sky response"),
    "checker": (slice(4, 5), "checkerboard response"),
    "band": (slice(5, 8), "sky band RGB"),
}
_ASSESSMENTS = ("crossing", "model-absent", "numerical-miss", "incomplete")
_CHANNELS = (*_SIGNALS, "unknown", "coverage", *_ASSESSMENTS)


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
            f"Verification failed for {path}. Check Image 1.0 manifest,"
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


def _pixels(pack, start, count, channel, strict, exposure, tone_map):
    unknown = pack["Unknown"][start : start + count]
    missing = unknown > 0
    if channel in _SIGNALS:
        means = pack["Means"][8 * start : 8 * (start + count)].reshape(-1, 8)
        values = _display(means[:, _SIGNALS[channel][0]], exposure, tone_map)
    elif channel in _ASSESSMENTS:
        offset = 4 * start + _ASSESSMENTS.index(channel)
        values = pack["Assessment"][offset : 4 * (start + count) : 4][:, None]
    else:
        values = (unknown if channel == "unknown" else 1 - unknown)[:, None]
    pixels = np.floor(255 * np.clip(values, 0, 1) + 0.5).astype(np.uint8)
    if strict:
        pixels = np.column_stack((pixels, (~missing).astype(np.uint8) * 255))
    return pixels, np.count_nonzero(missing)


def _read(path, channel, strict, exposure, tone_map):
    _verify(path)
    with h5py.File(path, "r") as manifest:
        if manifest["Channels"][0] != 8 or any(
            manifest[f"Space{i}"][0] != b"linear"
            or manifest[f"Role{i}"][0] != b"component"
            for i in range(8)
        ):
            raise ValueError("Expected eight linear Image 1.0 diffuse means")
        width, height, frame, attempt = (
            int(manifest[key][0])
            for key in ("Width", "Height", "Frame", "Attempt")
        )
        receipts = manifest["Packs"][:].reshape(-1, 4)

    # Native verification proves exact coverage, including clipped edges,
    # and validates channel names, units, causes and finite sample values.
    depth = 3 if channel in ("direction", "band") else 1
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
                    pack, start, count, channel, strict, exposure, tone_map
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
def render_image_command(
    manifest, output, channel, strict, exposure, tone_map, list_channels
):
    """Export a published ScreenTiles frame.h5 or its directory as a PNG."""
    if list_channels:
        for name, (_, meaning) in _SIGNALS.items():
            click.echo(f"{name}  {meaning}")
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
        f" unknown_pixels={total} -> {output.absolute()}"
    )
