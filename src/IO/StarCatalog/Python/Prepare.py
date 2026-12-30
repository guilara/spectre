# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Configuration and Click entry point for observation acquisition."""

import json
import math
import os
import time
from dataclasses import dataclass
from pathlib import Path

import click
import yaml

from . import Acquisition, Esa, Gaia

_DEFAULT_LIMITS = dict(
    Workers=1,
    OutstandingJobs=1,
    TransferGiB=4,
    DiskGiB=8,
    MinFreeGiB=5,
    MemoryGiB=4,
)
_DEFAULT_PRODUCTS = dict(Color="None", Foreground=[], Preview="None")


class _Loader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        mapping = super().construct_mapping(node, deep)
        if len(mapping) != len(node.value) or not all(
            isinstance(k, str) for k in mapping
        ):
            raise ValueError("Duplicate or non-string mapping key")
        return mapping


def _mapping(obj, required, optional=()):
    if (
        not isinstance(obj, dict)
        or not set(required) <= obj.keys()
        or obj.keys() - set(required) - set(optional)
    ):
        raise ValueError(f"Expected keys {required}, optional {list(optional)}")
    return obj


def _number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("Expected a finite number")
    return float(value)


def _directory(base, value):
    if not isinstance(value, str) or not value.strip() or "\0" in value:
        raise ValueError("Expected nonempty directory path")
    path = base / Path(value).expanduser()
    if any(p.is_symlink() for p in (path, *path.parents)):
        raise ValueError("Symlink in acquisition path")
    path = path.resolve()
    if path.exists() and not path.is_dir():
        raise ValueError("Expected directory")
    return path


@dataclass(frozen=True)
class Plan:
    shells: list
    products: dict
    limits: dict
    output: Path
    cache: Path
    stripes: tuple = ()

    @property
    def receipt(self):
        if self.stripes:
            return Acquisition._path(self.output, Esa.identity(self) + ".esa")
        name = Acquisition.digest(Acquisition.canonical(self.shells))
        return Acquisition._path(self.output, name + ".json")


def parse(path):
    """Read one bounded, alias-free document, independent of Click defaults."""
    path = Path(path).resolve()
    with path.open("rb") as source:
        data = source.read(65537)
    if len(data) > 65536:
        raise ValueError("YAML exceeds 64 KiB")
    depth = 0
    for event in yaml.parse(data, Loader=_Loader):
        if getattr(event, "anchor", None) or getattr(event, "tag", None):
            raise ValueError("YAML tags, anchors and aliases are disabled")
        if isinstance(event, yaml.events.CollectionStartEvent):
            depth += 1
            if depth > 12:
                raise ValueError("Excessive YAML nesting")
        elif isinstance(event, yaml.events.CollectionEndEvent):
            depth -= 1
    config = _mapping(
        yaml.load(data, Loader=_Loader),
        ("Version", "Release", "Field", "Depth", "Output"),
        ("Cache", "Products", "Limits", "Provider", "RABreaks", "Pilot"),
    )
    if (
        type(config["Version"]) is not int
        or config["Version"] != 1
        or config["Release"] != "GaiaDR4"
    ):
        raise ValueError("Expected Version 1 and Release GaiaDR4")
    field = _mapping(config["Field"], ("Frame", "CenterDeg", "RadiusDeg"))
    center = field["CenterDeg"]
    if (
        field["Frame"] != "ICRS"
        or not isinstance(center, list)
        or len(center) != 2
    ):
        raise ValueError("Expected ICRS and two coordinates")
    x, y = map(_number, center)
    r = _number(field["RadiusDeg"])
    if not (0 <= x < 360 and -90 <= y <= 90 and 0 < r <= 180):
        raise ValueError("Invalid ICRS cone")
    depth = config["Depth"]
    if isinstance(depth, dict) and "BrightestExterior" in depth:
        _mapping(depth, ("BrightestExterior",))
        target = depth["BrightestExterior"]
        if (
            type(target) is not int
            or not 1 <= target < Gaia.END_ID
            or config.get("Provider") != "ESA"
            or "RABreaks" in config
        ):
            raise ValueError("Expected a positive global ESA exterior rank")
        pilot = config.get("Pilot")
        if "Pilot" in config:
            _mapping(pilot, ("PageRows", "MaxRows"))
            page, cap = pilot["PageRows"], pilot["MaxRows"]
            if (
                type(page) is not int
                or type(cap) is not int
                or not 1 <= page <= 1000
                or not 1 <= cap <= min(target, 2000, 3 * page)
            ):
                raise ValueError("Invalid exterior pilot bounds")
        shells = [
            dict(
                schema=Gaia.SCHEMA,
                cone=[x, y, r],
                exterior=target,
                pilot=pilot,
            )
        ]
    else:
        if "Pilot" in config:
            raise ValueError("Pilot requires BrightestExterior")
        depth = _mapping(config["Depth"], ("GMaxExclusive",), ("Breaks",))
        breaks = depth.get("Breaks", [])
        if not isinstance(breaks, list) or len(breaks) > 31:
            raise ValueError("Expected at most 31 breaks")
        edges = list(map(_number, [*breaks, depth["GMaxExclusive"]]))
        if not all(-100 < v < 100 for v in edges) or any(
            a >= b for a, b in zip(edges, edges[1:])
        ):
            raise ValueError(
                "Expected increasing magnitude limits in (-100,100)"
            )
        shells = [
            dict(schema=Gaia.SCHEMA, cone=[x, y, r], magnitudes=[a, b])
            for a, b in zip([None] + edges, edges)
        ]
    products = {
        **_DEFAULT_PRODUCTS,
        **_mapping(
            config.get("Products", {}), (), (*_DEFAULT_PRODUCTS, "ShiftRange")
        ),
    }
    if (
        products["Color"] not in ("None", "D1Preview")
        or products["Preview"] not in ("None", "Density")
        or products["Foreground"]
        not in ([], [{"Policy": "LmcDr4Experimental", "Version": 1}])
    ):
        raise ValueError("Unknown product")
    if (
        products["Foreground"]
        and type(products["Foreground"][0]["Version"]) is not int
    ):
        raise ValueError("Invalid policy version")
    if "ShiftRange" in products:
        interval = products["ShiftRange"]
        if (
            products["Color"] != "D1Preview"
            or not isinstance(interval, list)
            or len(interval) != 2
            or not 0 < _number(interval[0]) <= _number(interval[1])
        ):
            raise ValueError("Invalid D1 shift range")
    limits = {
        **_DEFAULT_LIMITS,
        **_mapping(
            config.get("Limits", {}), (), (*_DEFAULT_LIMITS, "ReturnedRows")
        ),
    }
    for key, value in limits.items():
        if key == "ReturnedRows":
            if (
                type(value) is not int
                or not 0 < value < Gaia.END_ID
                or config.get("Provider") != "ESA"
                or "exterior" in shells[0]
            ):
                raise ValueError(
                    "ReturnedRows requires a positive ESA cone budget"
                )
        elif key in ("Workers", "OutstandingJobs"):
            if type(value) is not int or value != 1:
                raise ValueError("Version 1 supports one worker and job")
        elif not 0 < _number(value) <= 1024**2:
            raise ValueError("Invalid resource limit")
    output = _directory(path.parent, config["Output"])
    default = (
        Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache")
        / "spectre/star-catalog"
    )
    cache = _directory(path.parent, config.get("Cache", str(default)))
    if (
        output.is_relative_to(cache)
        or cache.is_relative_to(output)
        or path.is_relative_to(cache)
        or path.is_relative_to(output)
    ):
        raise ValueError("Use disjoint dedicated output and cache directories")
    stripes = ()
    if "Provider" in config or "RABreaks" in config:
        cuts = config.get("RABreaks", [])
        if (
            config.get("Provider") != "ESA"
            or not isinstance(cuts, list)
            or len(cuts) >= 1024
        ):
            raise ValueError("Expected ESA with at most 1023 RA breaks")
        bounds = [0.0, *map(_number, cuts), 360.0]
        stripes = tuple(zip(bounds, bounds[1:]))
        if any(left >= right for left, right in stripes):
            raise ValueError("Expected increasing interior RA breaks")
    return Plan(shells, products, limits, output, cache, stripes)


def execute(
    plan,
    dry_run,
    offline,
    verify_only,
    acquire_only,
    transport=None,
    clock=time.time,
    live=False,
    pause_after_leaf=False,
):
    if live and (
        not acquire_only
        or offline
        or verify_only
        or dry_run
        or not plan.stripes
    ):
        raise ValueError(
            "--live requires Provider ESA and --acquire-only alone"
        )
    ranked = "exterior" in plan.shells[0]
    if pause_after_leaf and (not live or ranked):
        raise ValueError("--pause-after-leaf requires a live ESA cone")
    verify = Esa.verify if plan.stripes else Acquisition.verify
    if dry_run:
        existing = verify(plan) if plan.receipt.exists() else None
        return dict(
            scope="plan only",
            provider=Esa.describe(plan) if plan.stripes else None,
            shells=plan.shells,
            products=plan.products,
            limits=plan.limits,
            output=str(plan.output),
            cache=str(plan.cache),
            receipt=str(plan.receipt),
            receipt_present=plan.receipt.exists(),
            cache_present=plan.cache.exists(),
            rows=existing["count"] if existing else "unknown",
            verified=bool(existing),
            optional_products_available=False,
            transfer="unknown",
            live=False,
            deployment=False,
        )
    if plan.products != _DEFAULT_PRODUCTS:
        raise Acquisition.Unavailable(
            "Color, foreground and preview unavailable"
        )
    if ranked and live and transport is None:
        raise Acquisition.Unavailable(
            "Exterior TAP ranking is unqualified. Use --dry-run."
        )
    if plan.stripes and (acquire_only or verify_only):
        result = (
            Esa.acquire(
                plan, transport, clock, pause_after_leaf=pause_after_leaf
            )
            if live
            else verify(plan)
        )
        return dict(
            scope=result["scope"],
            deployable=False,
            receipt=str(plan.receipt),
            sha256=Acquisition.digest(Acquisition.canonical(result)),
            rows=result["count"],
            units=result["units"],
        )
    if verify_only or (offline and acquire_only):
        result = Acquisition.verify(plan)
    elif acquire_only:
        result = Acquisition.acquire(plan, transport, clock)
    else:
        raise Acquisition.Unavailable(
            "Deployment unavailable. Use --dry-run, --acquire-only or"
            " --verify-only."
        )
    return dict(
        scope="Verified base observations only",
        deployable=False,
        receipt=str(plan.receipt),
        rows=result["count"],
        revision=result["revision"],
    )


@click.command(name="prepare-star-catalog")
@click.argument(
    "yaml_file", type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
@click.option(
    "--dry-run", is_flag=True, help="Show the offline plan without writes."
)
@click.option(
    "--acquire-only",
    is_flag=True,
    help="Acquire base observations only. Network requires --live.",
)
@click.option(
    "--offline",
    is_flag=True,
    help="Forbid transport and require local evidence.",
)
@click.option(
    "--verify-only",
    is_flag=True,
    help="Verify an existing acquisition receipt offline.",
)
@click.option(
    "--live",
    is_flag=True,
    help="Permit bounded ESA requests for an ESA acquisition.",
)
@click.option(
    "--pause-after-leaf",
    is_flag=True,
    help="Defer before the next request after one new verified ESA cone leaf.",
)
@click.pass_context
def prepare_star_catalog_command(
    ctx,
    yaml_file,
    dry_run,
    acquire_only,
    offline,
    verify_only,
    live,
    pause_after_leaf,
):
    """Plan or verify Gaia base observations. No deployable catalogue."""
    if any(
        ctx.get_parameter_source(k)
        in (
            click.core.ParameterSource.DEFAULT_MAP,
            click.core.ParameterSource.ENVIRONMENT,
        )
        for k in ctx.params
    ):
        raise click.UsageError("Supply all acquisition options explicitly")
    if sum((dry_run, verify_only, acquire_only)) > 1:
        raise click.UsageError("Choose one operation")
    try:
        plan = parse(yaml_file)
        result = execute(
            plan,
            dry_run,
            offline,
            verify_only,
            acquire_only,
            live=live,
            pause_after_leaf=pause_after_leaf,
        )
        click.echo(json.dumps(result, sort_keys=True))
    except (ValueError, OverflowError, yaml.YAMLError) as error:
        raise click.UsageError(str(error)) from error
    except (
        Acquisition.Unavailable,
        Acquisition.Deferred,
        Gaia.IntegrityError,
        Acquisition.ResourceLimit,
        OSError,
    ) as error:
        click.echo(str(error), err=True)
        if isinstance(error, Acquisition.Unavailable):
            ctx.exit(3)
        if isinstance(error, Acquisition.Deferred):
            ctx.exit(4)
        if isinstance(error, Acquisition.ResourceLimit):
            ctx.exit(6)
        ctx.exit(5)
