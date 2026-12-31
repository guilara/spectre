# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Publish immutable views of the deep-cone Gaia DR4 D1 release."""

import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import tempfile
from pathlib import Path

import click
import numpy as np

from .Gaia import SCHEMA

# Coverage is tied to these particular complete source selections.
SOURCES = {
    "Original": (
        19474958,
        "a287f99cd2d91e3402fcb3008a46b4ba211d89819f3d2d9a2833a785c7c1d154",
        "139bde87ccca98df3c4332de09d8141524757c34a5f484b782f6cb58fccb1a95",
        "closed cone, G < 20.5, including foreground",
    ),
    "Exterior": (
        20000000,
        "226f61fa6aebcba88f11a08f7d4229a81bb836db35a5a68882ca80e863f8c2f5",
        "2d8018d97dbf344143e4c4d8bb7539e69022921896368f52e8b07c9053b1f33f",
        "outside cone, first 20000000 by stored G then signed ID",
    ),
}
XYZ = "21e8d7dd679933b595165bbf82de9557f9ef90b1777c11dab2ef8c1fc6039d8d"
NOTICES = {
    "LICENSE.txt": (
        "5b92b6c205ea8172d34440a37622a192254cb496d8cf8343e72836e293e7105f"
    ),
    "extinction.LICENSE": (
        "df75f2ad9af898349a03dec1458ccb0de4dd1f82a81bb2873769daae11fe2916"
    ),
    "upstream.md": (
        "deff9bc90b9287b911998430b3925b63a3edd6db54563ef1730dfd5eba682924"
    ),
}
CREDIT = b"""Private use only. Retain ESA release terms and acknowledge
ESA/Gaia/DPAC and Gaia Multilateral Agreement funding institutions.
Keep Gaia passbands v3.4/v3.5 CC BY-SA 3.0 IGO, CK04 via STScI/MAST,
Fitzpatrick F19, dust_extinction, CIE 1931 2 degree CC BY-SA 4.0 and
MIT notices. Cite SpECTRE and follow docs/PublicationPolicy.md.
"""
BASE = ("manifest", "rows", "locations", "index", "import.json")
VIEWS = {"LMC": ("Original",), "AllSky": ("Original", "Exterior")}


def require(condition, message):
    if not condition:
        raise click.ClickException(str(message))


def pin(value):
    require(
        isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value),
        "Expected SHA256",
    )
    return value


def unique(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "Duplicate descriptor key")
    return obj


def encode(value):
    return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode()


def descriptor(indices):
    populations = []
    for name, digest in indices.items():
        count, base, fit, coverage = SOURCES[name]
        populations.append(
            dict(
                name=name,
                rows=count,
                coverage=coverage,
                base=[name + "/Base/manifest", base],
                fits=[name + "/Fits/manifest.json", fit],
                index=[name + "/Index/tree", pin(digest)],
            )
        )
    return dict(
        format="StarCatalog-1",
        kind="GaiaDR4",
        model="D1-CK04-F19-v1.3",
        frame="ICRS",
        degrees=[81.28, -69.78, 12],
        epoch=None,
        rates="electron/s",
        native=["GSC11LE!", "GSCFit1", "DR4KD1LE"],
        response=["Response/local.bin", XYZ, "GSCXYZ1", "Y in lux"],
        populations=populations,
    )


def regular(path):
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, path)
    return info.st_size


def digest(data):
    if isinstance(data, bytes):
        return hashlib.sha256(data).hexdigest()
    regular(data)
    with data.open("rb") as stream:
        h = hashlib.sha256()
        while data := stream.read(1024**2):
            h.update(data)
        return h.hexdigest()


def directory(path):
    require(path.is_dir() and not path.is_symlink(), path)


def publish(root, relative, source):
    """Install one independent file without replacing any existing name."""
    target = root / relative
    folder = root
    for part in Path(relative).parts[:-1]:
        folder = folder / part
        folder.mkdir(exist_ok=True, mode=0o700)
        directory(folder)
    if target.is_symlink() or target.exists():
        require(digest(target) == digest(source), f"Conflicting {target}")
        return
    # Keep unfinished files outside both views, on the same filesystem.
    with tempfile.NamedTemporaryFile(dir=root.parent) as tmp:
        if isinstance(source, bytes):
            tmp.write(source)
        else:
            regular(source)
            with source.open("rb") as stream:
                shutil.copyfileobj(stream, tmp, 1024**2)
        tmp.flush()
        os.fsync(tmp.fileno())
        os.link(tmp.name, target)
    fd = os.open(target.parent, os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def members(name):
    for item in BASE:
        yield f"{name}/Base/{item}"
    for item in ("plan.json", "manifest.json"):
        yield f"{name}/Fits/{item}"
    for start in range(0, SOURCES[name][0], 1024):
        yield f"{name}/Fits/{start}.fit"


def common():
    yield "Response/local.bin", XYZ
    yield "Notices/CREDITS.txt", digest(CREDIT)
    for item, value in NOTICES.items():
        yield "Notices/" + item, value


def inputs(name, base, fits, response, notices):
    for relative in members(name):
        _, kind, item = relative.split("/")
        yield relative, (base if kind == "Base" else fits) / item
    if name == "Original":
        yield "Response/local.bin", response
        yield "Notices/CREDITS.txt", CREDIT
        for item in NOTICES:
            yield "Notices/" + item, notices / item


def layout(root, paths):
    folders = set()
    for item in paths:
        if (root / item).parent not in folders:
            for folder in reversed((root / item).parents):
                if folder.is_relative_to(root) and folder not in folders:
                    directory(folder)
                    folders.add(folder)
        regular(root / item)


def verify_native(root, name, index, native):
    count, base, fit, _ = SOURCES[name]
    folder = root / name
    # The descriptor has no epoch override. Use the sealed native schema.
    source = folder / "Base/import.json"
    require(regular(source) <= 4 << 20, "Oversize base description")
    meta = json.loads(source.read_bytes(), object_pairs_hook=unique)
    require(
        meta["schema"] == SCHEMA
        and meta["population"] == name
        and meta["scope"] == "complete",
        "Unexpected Gaia schema or population",
    )
    rows = folder / "Base/rows"
    require(rows.stat().st_size == 56 * count, "Wrong row count")
    require(
        (folder / "Base/locations").stat().st_size == 9 * count,
        "Wrong locator count",
    )
    plan = json.loads((folder / "Fits/plan.json").read_bytes())
    require(plan["block"] == 1024 and plan["count"] == count, "Wrong layout")
    args = [
        native,
        folder / "Base",
        base,
        folder / "Fits",
        fit,
        root / "Response/local.bin",
        XYZ,
    ]
    if index is not None:
        args.extend([folder / "Index", pin(index)])
    result = subprocess.run(args, input=b"", check=False)
    require(result.returncode == 0, "Native D1 verification failed")


def check_ids(root):
    """Merge two increasing signed-ID streams in bounded memory."""

    def blocks(name):
        with (root / name / "Base/rows").open("rb") as stream:
            previous = None
            while data := stream.read(65536 * 56):
                ids = np.frombuffer(data, "<i8")[::7]
                require(
                    (previous is None or previous < ids[0])
                    and (ids[1:] > ids[:-1]).all(),
                    "Unordered IDs",
                )
                previous = ids[-1]
                yield ids

    a, b = map(blocks, VIEWS["AllSky"])
    x, y = next(a, None), next(b, None)
    while x is not None and y is not None:
        require(
            not np.intersect1d(x, y, assume_unique=True).size,
            "Population overlap",
        )
        if x[-1] < y[-1]:
            x = next(a, None)
        else:
            y = next(b, None)
    for stream in (a, b):
        for _ in stream:
            pass


def inventory(root, indices, native, view, document):
    paths = dict(common())
    for name, index in indices.items():
        paths.update(dict.fromkeys(members(name)))
        paths[name + "/Index/tree"] = index
    layout(root, paths)
    for rel, expected in paths.items():
        value = digest(root / rel)
        require(expected in (None, value), f"Wrong {rel}")
        paths[rel] = value
    for name, index in indices.items():
        verify_native(root, name, index, native)
    if view == "AllSky":
        check_ids(root)
        # A fresh combined transfer must also recover the original view.
        layout(root, ["LMC.yaml", "Checksums/LMC.sha256"])
        lmc = {k: v for k, v in paths.items() if not k.startswith("Exterior/")}
        first = encode(descriptor({"Original": indices["Original"]}))
        lmc["LMC.yaml"] = digest(first)
        require(digest(root / "LMC.yaml") == digest(first), "Wrong LMC")
        first_sum = digest(lines(lmc))
        require(
            digest(root / "Checksums/LMC.sha256") == first_sum,
            "Wrong LMC inventory",
        )
        paths["Checksums/LMC.sha256"] = first_sum
        paths["LMC.yaml"] = digest(first)
    paths[view + ".yaml"] = digest(document)
    return lines(paths)


def lines(paths):
    return "".join(f"{paths[k]}  {k}\n" for k in sorted(paths)).encode()


def load(root, view, external, native):
    directory(root)
    checksum = f"Checksums/{view}.sha256"
    layout(root, [checksum, view + ".yaml"])
    require(digest(root / checksum) == pin(external), "Wrong inventory pin")
    path = root / (view + ".yaml")
    require(regular(path) < 16384, "Oversize descriptor")
    document = path.read_bytes()
    parsed = json.loads(document, object_pairs_hook=unique)
    names = VIEWS[view]
    indices = {
        name: entry["index"][1]
        for name, entry in zip(names, parsed["populations"], strict=True)
    }
    # Only generated paths are ever opened. Enforce even scalar types.
    require(document == encode(descriptor(indices)), "Invalid descriptor")
    expected = inventory(root, indices, native, view, document)
    require(digest(expected) == external, "Inventory mismatch")
    return indices, sorted(
        [checksum]
        + [line.split("  ", 1)[1] for line in expected.decode().splitlines()]
    )


def stage_files(root, name, sources, native):
    root.mkdir(mode=0o700, exist_ok=True)
    directory(root)
    for rel, source in sources:
        publish(root, rel, source)
    layout(root, list(members(name)) + list(dict(common())))
    for rel, value in common():
        require(digest(root / rel) == value, rel)
    verify_native(root, name, None, native)


def release(root, indices, index, native, view):
    directory(root)
    name = VIEWS[view][-1]
    directory(index)
    require(digest(index / "tree") == pin(indices[name]), "Wrong index")
    publish(root, name + "/Index/tree", index / "tree")
    document = encode(descriptor(indices))
    data = inventory(root, indices, native, view, document)
    publish(root, "Checksums/" + view + ".sha256", data)
    publish(root, view + ".yaml", document)
    return digest(data)


@click.group()
@click.option("--native", default="StarCheckD1", show_default=True)
@click.pass_context
def package(ctx, native):
    """Assemble or check the pinned Gaia DR4 D1 views offline."""
    ctx.obj = native


def population_options(f):
    for key in ("base", "fits"):
        f = click.option(
            "--" + key, required=True, type=click.Path(path_type=Path)
        )(f)
    return f


def original_options(f):
    for key in ("response", "notices"):
        f = click.option(
            "--" + key, required=True, type=click.Path(path_type=Path)
        )(f)
    return population_options(f)


@package.command()
@click.option(
    "--population", type=click.Choice(list(SOURCES)), default="Original"
)
@population_options
@click.option("--response", type=click.Path(path_type=Path))
@click.option("--notices", type=click.Path(path_type=Path))
@click.option("--index", type=click.Path(path_type=Path))
def plan(population, base, fits, response, notices, index):
    """Count files and bytes before copying. Index is optional."""
    if population == "Original":
        require(response and notices, "Supply --response and --notices")
    paths = dict(inputs(population, base, fits, response, notices))
    if index:
        paths["tree"] = index / "tree"
    sizes = [
        len(p) if isinstance(p, bytes) else regular(p) for p in paths.values()
    ]
    click.echo(
        json.dumps(
            dict(
                files=len(paths),
                bytes=sum(sizes),
                largest=max(sizes),
                rounded_4096=sum((n + 4095) // 4096 * 4096 for n in sizes),
                includes_index=bool(index),
            )
        )
    )


@package.command()
@click.argument("root", type=click.Path(path_type=Path))
@original_options
@click.pass_obj
def stage(native, root, base, fits, response, notices):
    """Copy and reopen Original without publishing a descriptor."""
    stage_files(
        root,
        "Original",
        inputs("Original", base, fits, response, notices),
        native,
    )
    click.echo("Original staged and verified")


def index_options(f):
    f = click.option("--index", required=True, type=click.Path(path_type=Path))(
        f
    )
    f = click.option("--index-pin", required=True)(f)
    f = click.option(
        "--verified-lookup",
        is_flag=True,
        required=True,
        help=(
            "Attest successful independent verification and D1 lookup "
            "for this exact tree pin."
        ),
    )(f)
    return click.argument("root", type=click.Path(path_type=Path))(f)


@package.command()
@index_options
@click.pass_obj
def complete(native, root, index, index_pin, verified_lookup):
    """Publish LMC last. Print the external inventory pin."""
    require(verified_lookup, "Missing independent lookup approval")
    click.echo(
        release(root, {"Original": pin(index_pin)}, index, native, "LMC")
    )


@package.command()
@index_options
@population_options
@click.option("--lmc-pin", required=True)
@click.pass_obj
def extend(
    native, root, index, index_pin, verified_lookup, base, fits, lmc_pin
):
    """Verify LMC, add Exterior and publish AllSky last."""
    require(verified_lookup, "Missing independent lookup approval")
    indices, _ = load(root, "LMC", lmc_pin, native)
    indices["Exterior"] = pin(index_pin)
    require(digest(index / "tree") == index_pin, "Wrong index")
    stage_files(
        root, "Exterior", inputs("Exterior", base, fits, None, None), native
    )
    click.echo(release(root, indices, index, native, "AllSky"))


def view_options(f):
    f = click.option("--pin", "external", required=True)(f)
    return click.argument("file", type=click.Path(path_type=Path))(f)


def open_view(file, external, native):
    require(file.name in ("LMC.yaml", "AllSky.yaml"), "Unknown entry point")
    return load(file.parent.absolute(), file.stem, external, native)


@package.command()
@view_options
@click.pass_obj
def verify(native, file, external):
    """Authenticate all files and reopen one view offline."""
    open_view(file, external, native)
    click.echo("Verified " + file.name)


@package.command("list")
@view_options
@click.pass_obj
def transfer_list(native, file, external):
    """Print only sorted relative transfer paths after verification."""
    for name in open_view(file, external, native)[1]:
        click.echo(name)
