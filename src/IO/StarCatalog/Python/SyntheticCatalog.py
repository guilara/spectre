# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline synthetic sky CLI and portable, checksummed block storage."""

import fcntl
import hashlib
import json
import os
import shutil
import tempfile
from dataclasses import dataclass
from pathlib import Path

import click
import numpy as np
import yaml

from . import SyntheticSky as sky
from .Prepare import _directory, _Loader, _mapping


class IntegrityError(Exception):
    """Invalid catalogue or interrupted checkpoint."""


class CapacityError(Exception):
    """Insufficient space for the selected workload."""


@dataclass(frozen=True)
class Recipe:
    preset: str
    sample: bool
    seed: int = sky.SEED

    def __post_init__(self):
        if (
            self.preset not in sky.PRESETS
            or type(self.sample) is not bool
            or type(self.seed) is not int
            or not 0 <= self.seed < 2**32
        ):
            raise ValueError(
                "Expected v1, v2 or v2.1, boolean Sample and uint32 Seed"
            )

    @property
    def stride(self):
        return 100 if self.sample else 1

    @property
    def stem(self):
        return "sample" if self.sample else "manifest"

    @property
    def rows(self):
        return 20000000 // self.stride

    def metadata(self):
        params = dict(
            sky.ORIGINAL if self.preset == "v1" else sky.EXTENDED,
            seed=self.seed,
        )
        return dict(
            schema_version=1,
            recipe=self.preset,
            canonical_seed=self.seed == sky.SEED,
            seed=self.seed,
            stride=self.stride,
            rows=self.rows,
            bytes=sky.RECORD.itemsize,
            schema=sky.RECORD.descr,
            parameters=params,
            config=dict(sky.ORIGINAL, seed=self.seed),
            rotation=sky.ROTATION.tolist(),
            units=(
                "Static synthetic lon/lat degrees, T kelvin, A550 mag,"
                " intrinsic L and attenuated XYZ in relative Y units"
            ),
            spectrum=(
                "Planck / Wyman et al. 2013 analytic XYZ, 380-780 nm by 5 nm,"
                " unity shift, extinction exponent -1.45"
            ),
            exposure=sky.EXPOSURE,
        )


def _encode(value):
    return (json.dumps(value, sort_keys=True, allow_nan=False) + "\n").encode()


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _read(path, limit):
    if path.is_symlink() or not path.is_file() or path.stat().st_size > limit:
        raise IntegrityError(f"Missing or invalid file {path}")
    with path.open("rb") as source:
        return source.read(limit + 1)


def _atomic(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as target:
        scratch = Path(target.name)
        try:
            target.write(data)
            target.flush()
            os.fsync(target.fileno())
            scratch.replace(path)
        finally:
            scratch.unlink(missing_ok=True)


def _check(rows, recipe, block):
    """Check IDs against storage offsets, including both parts of block 28."""
    start = block * sky.BLOCK_SIZE
    indices = start + np.arange(len(rows)) * recipe.stride
    for first, name, count in sky.layout(recipe.preset):
        selected = (indices >= first) & (indices < first + count)
        if not selected.any():
            continue
        expected = np.uint64(sky.identity_start(name)) + (
            indices[selected] - first
        ).astype("u8")
        if not np.array_equal(rows["id"][selected], expected) or not np.all(
            rows["component"][selected] == sky.EXTENDED["names"].index(name)
        ):
            raise IntegrityError(f"Invalid identity in block {block}")
    for field, low, high in [
        ("lon", -180, 180),
        ("lat", -90, 90),
        ("A", 0, 4),
        ("T", 3200, 30000),
        ("pop", 0, 4),
    ]:
        if not np.all((rows[field] >= low) & (rows[field] <= high)):
            raise IntegrityError(f"Invalid {field}")
    for field in ("L", "XYZ"):
        if not np.isfinite(rows[field]).all() or np.any(rows[field] <= 0):
            raise IntegrityError(f"Invalid {field}")
    if np.any(rows["T"] % 50) or np.any(
        rows["XYZ"][:, 1] > rows["L"] * 1.000001
    ):
        raise IntegrityError("Invalid temperature grid or attenuation")


def _block(recipe, block, data):
    if len(data) != sky.BLOCK_SIZE // recipe.stride * sky.RECORD.itemsize:
        raise IntegrityError(f"Wrong block size {block}")
    rows = np.frombuffer(data, sky.RECORD)
    _check(rows, recipe, block)
    codes = np.unique(rows["component"]).tolist()
    record = dict(
        file=f"{block:03}.bin",
        rows=len(rows),
        codes=codes,
        first=str(rows["id"][0]),
        last=str(rows["id"][-1]),
        sha=_digest(data),
    )
    if recipe.preset == "v1":
        record.update(
            c=codes[0], first=int(rows["id"][0]), last=int(rows["id"][-1])
        )
    return rows, record


def _check_space(path, required):
    for parent in path.parents:
        if any(
            (parent / marker).exists()
            for marker in ("manifest.complete", "sample.complete", "plan.json")
        ):
            raise IntegrityError("Cannot write inside another catalogue")
    while not path.exists():
        path = path.parent
    if shutil.disk_usage(path).free < required + 16 * 1024**2:
        raise CapacityError(f"Need {required} bytes plus 16 MiB reserve")


def write_catalogue(root, recipe, chunk_size=sky.BLOCK_SIZE, resume=False):
    """Commit blocks independently. Publish the manifest digest last."""
    if type(chunk_size) is not int or not 1 <= chunk_size <= sky.BLOCK_SIZE:
        raise ValueError("Invalid chunk size")
    root = Path(root).absolute()
    if root.is_symlink() or (root.exists() and not resume):
        raise IntegrityError("Destination already exists")
    if not resume:
        _check_space(root, recipe.rows * sky.RECORD.itemsize)
        root.mkdir(parents=True)
    directory = os.open(root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(directory, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return _write_blocks(root, recipe, chunk_size, resume, directory)
    finally:
        os.close(directory)


def _write_blocks(root, recipe, chunk_size, resume, directory):
    plan = _encode(recipe.metadata())
    if resume:
        if (
            any(
                (root / f"{stem}.complete").exists()
                for stem in ("manifest", "sample")
            )
            or _read(root / "plan.json", 65536) != plan
        ):
            raise IntegrityError("Sealed or incompatible destination")
    size = sky.BLOCK_SIZE // recipe.stride * sky.RECORD.itemsize
    blocks = range(200)
    pending = sum(not (root / f"{i:03}.sha").exists() for i in blocks)
    if resume:
        _check_space(root, pending * size)
    else:
        _atomic(root / "plan.json", plan)
    records = []
    payload = hashlib.sha256()
    for block in blocks:
        receipt = root / f"{block:03}.sha"
        path = root / f"{block:03}.bin"
        if receipt.exists():
            data = _read(path, size)
            if _read(receipt, 64) != _digest(data).encode():
                raise IntegrityError(f"Damaged block {block}")
            _, record = _block(recipe, block, data)
        else:
            first = block * sky.BLOCK_SIZE
            stop = first + sky.BLOCK_SIZE
            step = chunk_size * recipe.stride
            data = bytearray()
            for start in range(first, stop, step):
                data.extend(
                    sky.generate_synthetic_sky(
                        recipe.preset,
                        recipe.seed,
                        start,
                        min(stop, start + step),
                        recipe.stride,
                    ).tobytes()
                )
            _, record = _block(recipe, block, data)
            if path.exists() or path.is_symlink():
                if _read(path, size) != data:
                    raise IntegrityError(f"Unrecognized partial block {block}")
            else:
                _atomic(path, data)
            _atomic(receipt, record["sha"].encode())
        os.fsync(directory)
        records.append(record)
        payload.update(data)
    manifest = _encode(
        dict(
            recipe.metadata(),
            chunks=records,
            payload_sha256=payload.hexdigest(),
        )
    )
    _atomic(root / f"{recipe.stem}.json", manifest)
    _atomic(
        root / f"{recipe.stem}.complete", (_digest(manifest) + "\n").encode()
    )
    os.fsync(directory)
    return payload.hexdigest()


def _manifest(root, recipe):
    data = _read(root / f"{recipe.stem}.json", 1024**2)
    digest = _digest(data)
    if _read(root / f"{recipe.stem}.complete", 65) != (digest + "\n").encode():
        raise IntegrityError("Manifest digest mismatch")
    try:
        manifest = json.loads(data)
        chunks = manifest["chunks"]
        payload = manifest["payload_sha256"]
        if (
            not isinstance(chunks, list)
            or len(chunks) != 200
            or not isinstance(payload, str)
            or _encode(
                dict(recipe.metadata(), chunks=chunks, payload_sha256=payload)
            )
            != data
        ):
            raise IntegrityError("Incompatible manifest")
    except (ValueError, KeyError, TypeError, RecursionError) as error:
        raise IntegrityError("Malformed manifest") from error
    return chunks, payload, digest


def stream(root, recipe, only=None, disable=(), size=sky.BLOCK_SIZE):
    """Read verified batches. Exhaust the iterator to verify the payload."""
    if type(size) is not int or not 1 <= size <= sky.BLOCK_SIZE:
        raise ValueError("Invalid batch size")
    root = Path(root)
    chunks, expected, _ = _manifest(root, recipe)
    names = (
        sky.ORIGINAL["names"]
        if recipe.preset == "v1"
        else sky.EXTENDED["names"]
    )
    selected = {names.index(n) for n in (names if only is None else only)} - {
        names.index(n) for n in disable
    }
    payload = hashlib.sha256()
    for block, record in enumerate(chunks):
        data = _read(
            root / f"{block:03}.bin", sky.BLOCK_SIZE * sky.RECORD.itemsize
        )
        rows, actual = _block(recipe, block, data)
        if _encode(actual) != _encode(record):
            raise IntegrityError(f"Invalid block {block}")
        payload.update(data)
        if not selected.issuperset(actual["codes"]):
            rows = rows[np.isin(rows["component"], list(selected))]
        for start in range(0, len(rows), size):
            yield rows[start : start + size]
    if payload.hexdigest() != expected:
        raise IntegrityError("Payload digest mismatch")


def parse(path):
    with path.open("rb") as source:
        data = source.read(65537)
    if len(data) > 65536:
        raise ValueError("YAML exceeds 64 KiB")
    mapping_seen = False
    for event in yaml.parse(data, Loader=_Loader):
        if isinstance(event, yaml.events.MappingStartEvent):
            if mapping_seen:
                raise ValueError("Only flat YAML settings are supported")
            mapping_seen = True
        if (
            getattr(event, "anchor", None)
            or getattr(event, "tag", None)
            or isinstance(event, yaml.events.SequenceStartEvent)
        ):
            raise ValueError("Expected plain scalar settings")
    config = _mapping(
        yaml.load(data, Loader=_Loader),
        ("Version", "Preset", "Sample", "Output"),
        ("Seed", "ChunkSize"),
    )
    if type(config["Version"]) is not int or config["Version"] != 1:
        raise ValueError("Unsupported Version")
    chunk = config.get("ChunkSize", sky.BLOCK_SIZE)
    if type(chunk) is not int or not 1 <= chunk <= sky.BLOCK_SIZE:
        raise ValueError("ChunkSize must be 1 to 100000")
    return (
        Recipe(
            config["Preset"], config["Sample"], config.get("Seed", sky.SEED)
        ),
        _directory(path.resolve().parent, config["Output"]),
        chunk,
    )


@click.command(name="generate-synthetic-sky")
@click.argument(
    "yaml_file", type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
@click.option("--dry-run", is_flag=True, help="Print the plan without writes.")
@click.option(
    "--generate",
    is_flag=True,
    help="Create a new catalogue. Sample: false writes 20 million rows.",
)
@click.option(
    "--resume", is_flag=True, help="Continue an incomplete matching catalogue."
)
@click.option("--verify-only", is_flag=True, help="Verify every block offline.")
@click.option(
    "--preview",
    type=click.Path(path_type=Path),
    help="Render a verified catalogue to a new directory.",
)
@click.pass_context
def generate_synthetic_sky_command(
    ctx, yaml_file, dry_run, generate, resume, verify_only, preview
):
    """Generate an offline point sky. YAML keys: Version (1), Preset
    (v1, v2 or v2.1), Output, Sample (true for 200k rows), optional Seed
    and ChunkSize. Choose one operation explicitly."""
    if (
        any(
            ctx.get_parameter_source(k)
            in (
                click.core.ParameterSource.DEFAULT_MAP,
                click.core.ParameterSource.ENVIRONMENT,
            )
            for k in ctx.params
        )
        or sum((dry_run, generate, resume, verify_only, preview is not None))
        != 1
    ):
        raise click.UsageError("Supply exactly one operation explicitly")
    try:
        recipe, root, chunk = parse(yaml_file)
        result = dict(
            output=str(root),
            preset=recipe.preset,
            rows=recipe.rows,
            bytes=recipe.rows * sky.RECORD.itemsize,
            seed=recipe.seed,
            canonical_seed=recipe.seed == sky.SEED,
        )
        if generate or resume:
            click.echo(
                f"Writing {recipe.rows:,} synthetic stars ({result['bytes']:,}"
                " payload bytes)",
                err=True,
            )
            result["payload_sha256"] = write_catalogue(
                root, recipe, chunk, resume
            )
        elif verify_only or preview is not None:
            _, payload, digest = _manifest(root, recipe)
            batches = stream(root, recipe)
            if preview is None:
                if sum(map(len, batches)) != recipe.rows:
                    raise IntegrityError("Incorrect count")
            else:
                from .SyntheticPreview import render_preview

                target = _directory(Path.cwd(), str(preview))
                if target.is_relative_to(root) or target.exists():
                    raise IntegrityError(
                        "Choose a fresh preview directory outside the catalogue"
                    )
                _check_space(target, 64 * 1024**2)
                render_preview(batches, recipe, digest, target)
                result["preview"] = str(target)
            result.update(payload_sha256=payload, manifest_sha256=digest)
        click.echo(json.dumps(result, sort_keys=True))
    except (ValueError, OverflowError, yaml.YAMLError) as error:
        raise click.UsageError(str(error)) from error
    except (IntegrityError, OSError, CapacityError, ImportError) as error:
        click.echo(str(error), err=True)
        ctx.exit(6 if isinstance(error, CapacityError) else 5)
