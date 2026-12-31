# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Offline Gaia imports and explicit survey acquisition."""

import json
from pathlib import Path

import click
import numpy as np

from .Package import package
from .Survey import need
from .SurveySource import validate_source_manifest


@click.group()
def survey():
    """Verify, import or acquire a Gaia DR4 survey."""


survey.add_command(package)


def source(f):
    for opt in [
        click.option("--evidence", help="Original SHA256SUMS digest"),
        click.option("--pin", required=True),
        click.argument("parent", type=click.Path(exists=True)),
    ]:
        f = opt(f)
    return f


@survey.command()
@source
@click.option(
    "--replay",
    type=click.Choice(["all", "edges"]),
    default="edges",
    show_default=True,
)
@click.option(
    "--other",
    type=click.Path(exists=True),
    help="Optional exterior manifest for intersection",
)
@click.option("--other-pin")
def verify_source(parent, pin, evidence, replay, other, other_pin):
    """Check a pinned acquisition and optionally its disjoint complement."""

    def one(path, pin, evidence):
        root, pop, parts, ids, n = validate_source_manifest(
            path, pin, evidence, replay
        )
        click.echo(
            json.dumps(
                dict(
                    population=pop,
                    partitions=len(parts),
                    count=len(ids),
                    wire=n,
                    replay=replay,
                    excess=sum(
                        r.get("total", r["count"]) - r["count"] for r in parts
                    ),
                    tie=parts[-1].get("tie"),
                )
            )
        )
        if parts[-1].get("tie"):
            from .SurveySource import read_partition

            last = read_partition(root, parts[-1])
            mag = float(parts[-1]["tie"][0])
            tied = last["source_id"][
                last["phot_g_mean_mag"].astype(float) == mag
            ]
            click.echo(
                json.dumps(
                    dict(
                        below=len(ids) - len(tied),
                        accepted=list(map(str, tied)),
                    )
                )
            )
        return pop, ids

    pop, ids = one(parent, pin, evidence)
    if other:
        need(
            pop == "Original" and other_pin,
            "expected cone then pinned exterior",
        )
        p, y = one(other, other_pin, None)
        need(p == "Exterior", "wrong population")
        for start in range(0, len(ids), 65536):
            x = ids[start : start + 65536]
            need(
                not (
                    y[np.minimum(len(y) - 1, np.searchsorted(y, x))] == x
                ).any(),
                "overlap",
            )
        click.echo(f"Disjoint total {len(y)+len(ids)}")


@survey.command(name="import")
@source
@click.option("--output", type=click.Path(path_type=Path), required=True)
@click.option("--selection", type=click.Path(path_type=Path))
@click.option("--selection-pin")
@click.option("--complete", is_flag=True)
@click.option("--mask", type=click.Path(path_type=Path))
@click.option("--mask-pin")
@click.option("--store", type=click.Path(path_type=Path))
@click.option("--native-dir", type=click.Path(path_type=Path), required=True)
@click.option("--chunk", type=click.IntRange(1, 32768), default=32768)
@click.option("--fan", type=click.IntRange(2, 32), default=4)
@click.option("--verify", help="Reopen only, with this base digest")
def import_command(**kwargs):
    """Prepare a separate native catalogue from one pinned survey."""
    from .SurveyImport import prepare

    click.echo(json.dumps(prepare(**kwargs)))


def configuration(f):
    return click.argument("config", type=click.File("rb"))(f)


@survey.command()
@configuration
def plan(config):
    """Print the campaign policy without creating a campaign."""
    from . import SurveyJobs as jobs

    click.echo(json.dumps(jobs.plan(json.load(config))))


@survey.command()
@click.argument("root", type=click.Path(path_type=Path, exists=True))
def status(root):
    """Read local progress without taking the writer lease."""
    from . import SurveyJobs as jobs

    state = jobs.status(root)
    fields = (
        "identity",
        "calls",
        "jobs",
        "bytes",
        "verified",
        "until",
        "intent",
        "job",
        "stop",
    )
    click.echo(
        json.dumps(
            dict(
                sealed=(root / "manifest.json").is_file(),
                partitions=len(state["parts"]),
                **{k: state.get(k) for k in fields},
            )
        )
    )


def live(config, root, resume):
    from . import SurveyJobs as jobs

    click.echo(
        jobs.acquire(root, json.load(config), jobs.Transport(), resume=resume)
    )


def campaign(f):
    f = click.option("--root", type=click.Path(path_type=Path), required=True)(
        configuration(f)
    )
    return click.option(
        "--live",
        required=True,
        is_flag=True,
        expose_value=False,
        help="Allow anonymous ESA network access.",
    )(f)


@survey.command()
@campaign
def acquire(config, root):
    """Start a new live ESA campaign in an absent directory."""
    live(config, root, False)


@survey.command()
@campaign
def resume(config, root):
    """Reattach to a live campaign with exactly the same policy."""
    live(config, root, True)
