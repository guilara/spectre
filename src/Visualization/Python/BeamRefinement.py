# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Resume the shadow-edge refinement of saved beam tables.

A frame traced with `spectre.RayTracer.trace_beams` and refined in batches
(see `RenderBeams`) can be refined further later without retracing anything
that is already saved. The workflow has four steps, each of which can run in
its own process:

1. Plan (`load_beams`, `plan_refinement`, `write_plan`): load and validate the
   saved files of a frame, evaluate the production shadow-edge rule
   (`RenderBeams.subdivision_requests`) once on the merged frame, and list the
   samples of the complete 3 x 3 grids of the eligible parents that are not
   saved yet. Planning reads only the beam tables: it neither constructs a
   background nor evaluates the spacetime.
2. Execute (`execute_plan`): check the plan against the baseline files and the
   identity of the live background and camera, then trace only the requested
   samples with `trace_beams` as a new batch, stage the rank files, and
   publish them with a manifest once the batch is complete.
3. Resume locally (`resume_refinement`): repeat 1 and 2 for a number of
   additional rounds.
4. Replay (`load_beams` with the baseline files and the manifests of new
   batches, then `RenderBeams.render_beams`): render the union without
   tracing. The original files alone still render the original frame.

An additional round evaluates the refinement rule once on the current merged
frame and traces its missing offsets. It doesn't subdivide already refined
parents again; a round can expose new eligible parents, which the next round
handles.

Request file (version 1). An H5 file with the group `BeamRequest`:

- Text attributes (ASCII): `RequestSchema` ("SpECTRE RayTracer beam
  request"), `CacheKey` (the canonical configuration text of `cache_key`, so
  also C++ can compare it with `beam_cache_key`), `Fingerprint` (SHA-256 of
  `CacheKey`), `BaselineDigest`, `RequestDigest`, `Rule`.
- Numeric attributes (float64): `RequestVersion`, `Frame`, `Batch` (the next
  unused batch number), `NumRequests`, `NumBaselineRows`,
  `NumEligibleParents`, `NumEscapedParents`, `NumCapturedParents`,
  `SubdivisionFactor`, `FilterRadius`.
- Datasets (float64): `Requests` (n, 4) and `Baseline` (m, 4) with the columns
  (RayIndex, SampleId, OffsetRight, OffsetDown), sorted by (RayIndex,
  SampleId); `EligibleParents` (k,); `BaselineBatches` (b,).

Indices are stored as doubles, like in the beam tables, and must be below
2^53. Offsets keep their float64 bits. `BaselineDigest` is the SHA-256 of the
text "BeamIdentities v1 <m>\\n" followed by the little-endian float64 bytes of
`Baseline` (with -0 stored as +0). `RequestDigest` is the SHA-256 of the text
"BeamRequest v1\\n" and the lines "Frame=<f>", "Batch=<b>",
"SubdivisionFactor=<k>", "FilterRadius=<R 17 digits>",
"BaselineDigest=<hex>", "CacheKey" with the cache key text appended, followed
by the identity bytes of `Requests` as for the baseline. The physical
configuration is identified by `CacheKey`, which doesn't depend on how the
work is split into ranks.

Batch layout. Executing a plan with output prefix P and batch b stages the
rank files in 'P_beams_batch<b>.staging/' (as 'rank<r>.partial.h5' while
tracing and 'rank<r>.h5' once validated), then moves them to
'P_beams_batch<b>_rank<r>.h5' and writes the manifest 'P_beams_batch<b>.json'
last. Only a batch with a manifest is complete. The manifest (JSON) holds
`Schema` ("SpECTRE RayTracer beam batch manifest"), `Version` (1), `Frame`,
`Batch`, `NumRanks`, `NumSamples`, `Fingerprint`, `RequestDigest`,
`BaselineDigest`, `ResultDigest` (identity digest of the published rows), and
`Files`, a list of {`Path` (relative to the manifest), `Rank`, `NumRows`,
`Sha256`}. Baseline files are never written to.

Recovery. Executing the same plan with the same prefix and number of ranks
again resumes an interrupted batch: '.partial.h5' files are deleted and their
ranks traced anew; validated staged ranks and already moved rank files are
reused; a batch whose files were all moved gets its manifest. Executing with
'ranks' (`--beam-rank`) only stages, and a call for all ranks publishes, so
concurrent rank jobs never publish. A published batch is never traced again.

Reading beam files imports `spectre.RayTracer.ReadBeams`, whose package also
loads the compiled ray tracer bindings (`PyRayTracer`, built with Kokkos).
This is an import dependency only: planning and replay don't construct a
background, don't evaluate the metric and don't read volume data.

C++ workers (e.g. a `NumericData` background that the Python bindings can't
construct) execute a request with `ray_tracing::execute_beam_request` (see
`BeamRequest.hpp`), which checks the live configuration and the baseline
files before integrating. Each worker writes its rank to
'P_beams_batch<b>.staging/rank<r>.partial.h5' and renames it to 'rank<r>.h5'
when it returns, with the same number of ranks for every worker. Then
`execute_plan` (or `render-black-hole --execute-request`) validates and
publishes them without constructing a background or tracing.
"""

import hashlib
import json
import logging
import os
import re
import tempfile
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import h5py
import numpy as np

from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    FAILED,
    FILTER_RADIUS,
    OUTSIDE_BACKGROUND,
    SUBDIVISION_FACTOR,
    TIME_LIMIT_REACHED,
    check_beam_metadata,
    merge_beams,
    subdivision_grid,
    subdivision_requests,
    subdivision_samples,
)

logger = logging.getLogger(__name__)

REQUEST_SCHEMA = "SpECTRE RayTracer beam request"
REQUEST_VERSION = 1
REQUEST_GROUP = "BeamRequest"
IDENTITY_COLUMNS = ("RayIndex", "SampleId", "OffsetRight", "OffsetDown")
MANIFEST_SCHEMA = "SpECTRE RayTracer beam batch manifest"
MANIFEST_VERSION = 1
STAGING_SCHEMA = "SpECTRE RayTracer beam batch staging"
# Integers above this aren't exact in the float64 columns
MAX_EXACT_INDEX = 2**53
# Offsets closer than this are the same sample (as in `subdivision_samples`)
OFFSET_TOLERANCE = 1e-12
SHADOW_EDGE_RULE = (
    "ShadowEdge: single-sample parents whose filter disk contains captured "
    "and escaped samples and no invalid sample (RenderBeams."
    "subdivision_requests), subdivided on the regular grid of "
    "RenderBeams.subdivision_grid ExactLongitude/v1"
)


def _reader():
    try:
        from spectre.RayTracer import ReadBeams
    except ImportError as error:
        raise ImportError(
            "Reading beam files imports 'spectre.RayTracer.ReadBeams', whose "
            "package also loads the compiled ray tracer bindings. Build the "
            "'PyRayTracer' target (SpECTRE configured with Kokkos). This is an "
            "import dependency only: planning and replay don't evaluate the "
            "spacetime or read volume data."
        ) from error
    return ReadBeams


def _decode(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.ndarray) and value.shape == ():
        value = value[()]
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.number):
        return float(value)
    return value


def partition_ranks(num_rays: int, rank: int, num_ranks: int):
    """First parent pixel and number of parent pixels of a rank, as
    `ray_tracing::partition_ranks` (the split of `trace_frame` and
    `trace_beams`)."""
    values = _reader()._indices(
        [num_rays, rank, num_ranks], "partition", int(np.iinfo(np.uintp).max)
    )
    num_rays, rank, num_ranks = map(int, values)
    if rank >= num_ranks:
        raise ValueError(f"Rank {rank} outside [0, {num_ranks})")
    start = num_rays * rank // num_ranks
    end = num_rays * (rank + 1) // num_ranks
    return start, end - start


def identity_table(arrays: Dict[str, np.ndarray]) -> np.ndarray:
    """(RayIndex, SampleId, OffsetRight, OffsetDown) of each row as float64
    (n, 4), sorted by (RayIndex, SampleId), with -0 replaced by +0."""
    indices = _reader()._indices
    ray_index = indices(arrays["RayIndex"], "RayIndex").reshape(-1)
    sample_id = indices(arrays["SampleId"], "SampleId").reshape(-1)
    offsets = np.asarray(
        arrays.get("PixelOffset", np.zeros((len(ray_index), 2))), dtype=float
    ).reshape(-1, 2)
    if not np.all(np.isfinite(offsets)):
        raise ValueError("Non-finite pixel offsets")
    table = np.column_stack(
        [
            ray_index.astype(np.float64),
            sample_id.astype(np.float64),
            offsets[:, 0],
            offsets[:, 1],
        ]
    ).reshape(-1, 4)
    order = np.lexsort((table[:, 1], table[:, 0]))
    # Adding +0 turns -0 into +0, so equal offsets have equal bytes
    return np.ascontiguousarray(table[order] + 0.0, dtype=np.float64)


def _identity_bytes(table: np.ndarray) -> bytes:
    return np.ascontiguousarray(
        np.asarray(table, dtype=np.float64).reshape(-1, 4) + 0.0, dtype="<f8"
    ).tobytes()


def identity_digest(table: np.ndarray) -> str:
    """SHA-256 of the canonical sample identities (see the module
    documentation)."""
    table = np.asarray(table, dtype=np.float64).reshape(-1, 4)
    digest = hashlib.sha256(f"BeamIdentities v1 {len(table)}\n".encode())
    digest.update(_identity_bytes(table))
    return digest.hexdigest()


def request_digest(
    frame: int,
    batch: int,
    cache_key: str,
    baseline_digest: str,
    requests: np.ndarray,
    factor: int,
    filter_radius: float,
) -> str:
    """SHA-256 that identifies a request (see the module documentation)."""
    header = (
        "BeamRequest v1\n"
        f"Frame={int(frame)}\n"
        f"Batch={int(batch)}\n"
        f"SubdivisionFactor={int(factor)}\n"
        f"FilterRadius={format(float(filter_radius), '.17g')}\n"
        f"BaselineDigest={baseline_digest}\n"
        "CacheKey\n"
    )
    digest = hashlib.sha256(header.encode())
    digest.update(cache_key.encode("utf-8"))
    digest.update(_identity_bytes(requests))
    return digest.hexdigest()


def _file_sha256(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as open_file:
        for chunk in iter(lambda: open_file.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def diff_cache_keys(expected: str, actual: str) -> List[str]:
    """Entries that differ between two canonical cache keys, formatted as
    'Key: expected ..., actual ...'."""

    def entries(key):
        result = {}
        for line in key.splitlines():
            name, _, value = line.partition("=")
            result[name] = value
        return result

    expected_entries = entries(expected)
    actual_entries = entries(actual)
    return [
        f"{name}: expected {expected_entries.get(name, '<missing>')!r},"
        f" actual {actual_entries.get(name, '<missing>')!r}"
        for name in sorted(set(expected_entries) | set(actual_entries))
        if expected_entries.get(name) != actual_entries.get(name)
    ]


@dataclass(frozen=True)
class FileProvenance:
    """Storage metadata of one beam file, read before merging.

    `read_beams` replaces `Batch` by `Batches` and may drop `NumRanks`, so the
    per-file entries are kept here.
    """

    path: str
    batch: int
    rank: int
    num_ranks: int
    num_samples: int
    num_rows: int
    cache_key: str


def read_provenance(path: str, frame: int = 0) -> FileProvenance:
    """Read the storage metadata of the table `Beams/Frame<frame>` of a beam
    file without reading its rows."""
    subfile_name = f"Beams/Frame{frame}.dat"
    with h5py.File(path, "r") as h5file:
        if subfile_name not in h5file:
            raise ValueError(
                f"The file '{path}' has no beam table '{subfile_name}'."
            )
        dataset = h5file[subfile_name]
        attrs = {key: _decode(value) for key, value in dataset.attrs.items()}
        num_rows = int(dataset.shape[0]) if dataset.ndim == 2 else 0
    missing = [
        key
        for key in ("Batch", "Rank", "NumRanks", "NumSamples", "CacheKey")
        if key not in attrs
    ]
    if missing:
        raise ValueError(
            f"The beam table in '{path}' lacks the entries {missing}."
        )
    for field in ("Rank", "NumRanks", "NumSamples", "Batch"):
        _reader()._indices(attrs[field], field)
    if attrs["Rank"] >= attrs["NumRanks"]:
        raise ValueError("Rank outside partition")
    return FileProvenance(
        path=os.path.abspath(path),
        batch=int(attrs["Batch"]),
        rank=int(attrs["Rank"]),
        num_ranks=int(attrs["NumRanks"]),
        num_samples=int(attrs["NumSamples"]),
        num_rows=num_rows,
        cache_key=str(attrs["CacheKey"]),
    )


@dataclass(frozen=True)
class BeamSet:
    """A validated frame of beams: the merged arrays and metadata (as from
    `read_beams` or `merge_beams`), and the files and their provenance."""

    arrays: Dict[str, np.ndarray]
    metadata: Dict
    files: Tuple[str, ...] = ()
    provenance: Tuple[FileProvenance, ...] = ()

    @property
    def batches(self) -> Tuple[int, ...]:
        values = self.metadata.get("Batches", [self.metadata.get("Batch", 0)])
        return tuple(sorted(map(int, _reader()._indices(values, "Batches"))))

    @property
    def frame(self) -> int:
        return int(_reader()._indices(self.metadata.get("Frame", 0), "Frame"))

    @property
    def num_rows(self) -> int:
        return len(self.arrays["RayIndex"])


def read_manifest(path: str, frame: Optional[int] = None) -> Tuple[str, ...]:
    """The files of a completed batch, after checking its manifest and the
    SHA-256 of each file. Raises `ValueError` if a file is missing or was
    modified after publication."""
    with open(path) as open_file:
        manifest = json.load(open_file)
    if (
        manifest.get("Schema") != MANIFEST_SCHEMA
        or manifest.get("Version") != MANIFEST_VERSION
    ):
        raise ValueError(
            f"'{path}' is not a beam batch manifest of version "
            f"{MANIFEST_VERSION}."
        )
    for field in ("Frame", "NumRanks", "Batch"):
        _reader()._indices(manifest[field], field)
    _reader()._indices([entry["Rank"] for entry in manifest["Files"]], "Rank")
    if frame is not None and int(manifest["Frame"]) != int(frame):
        raise ValueError(
            f"The manifest '{path}' describes frame {manifest['Frame']}, not "
            f"frame {frame}."
        )
    directory = os.path.dirname(os.path.abspath(path))
    files = []
    ranks = sorted(int(entry["Rank"]) for entry in manifest["Files"])
    if len(ranks) != manifest["NumRanks"] or ranks != list(range(len(ranks))):
        raise ValueError(
            f"The manifest '{path}' lists ranks {ranks} but the batch has "
            f"{manifest['NumRanks']} ranks."
        )
    for entry in manifest["Files"]:
        file_path = os.path.join(directory, entry["Path"])
        if not os.path.isfile(file_path):
            raise ValueError(
                f"The file '{file_path}' of the manifest '{path}' is missing."
            )
        if _file_sha256(file_path) != entry["Sha256"]:
            raise ValueError(
                f"The file '{file_path}' changed after the manifest '{path}' "
                "was written."
            )
        files.append(file_path)
    return tuple(files)


def load_beams(
    files: Iterable[str],
    manifests: Iterable[str] = (),
    frame: int = 0,
) -> BeamSet:
    """Read and validate a frame from explicit beam files and the manifests of
    completed batches (`read_beams` checks the schema, the configuration, the
    ranks and rows of every batch, unique keys and the geometric invariants).

    Raises `ValueError` if a file is given twice (directly or through a
    manifest), or if `read_beams` rejects the files.
    """
    paths = [os.path.abspath(path) for path in files]
    for manifest in manifests:
        paths.extend(read_manifest(manifest, frame=frame))
    if not paths:
        raise ValueError("No beam files given.")
    real_paths = [os.path.realpath(path) for path in paths]
    repeated = sorted(
        {path for path in real_paths if real_paths.count(path) > 1}
    )
    if repeated:
        raise ValueError(f"The beam files {repeated} are given more than once.")
    provenance = tuple(read_provenance(path, frame) for path in paths)
    arrays, metadata = _reader().read_beams(paths, frame=frame)
    return BeamSet(arrays, metadata, tuple(paths), provenance)


def status_counts(arrays: Dict[str, np.ndarray]) -> Dict[str, int]:
    """Number of rows per outcome. Saved rows keep their status: a failed or
    unavailable sample is never retried or turned into a capture."""
    status = np.asarray(arrays["RayStatus"])
    beam_valid = np.asarray(arrays["BeamValid"], dtype=bool)
    escaped = status == ESCAPED
    return {
        "valid escaped": int(np.sum(escaped & beam_valid)),
        "captured": int(np.sum(status == CAPTURED)),
        "escaped without derivatives": int(np.sum(escaped & ~beam_valid)),
        "failed": int(np.sum(status == FAILED)),
        "time limit reached": int(np.sum(status == TIME_LIMIT_REACHED)),
        "outside background": int(np.sum(status == OUTSIDE_BACKGROUND)),
    }


def check_refinement_patterns(
    arrays: Dict[str, np.ndarray], factor: int = SUBDIVISION_FACTOR
):
    """Check that every parent with several samples holds exactly the
    factor x factor grid of `subdivision_grid`.

    A partial batch must not make a parent look refined merely because it has
    more than one sample, so incomplete or unrecognized patterns raise
    `ValueError`.
    """
    grid = subdivision_grid(factor)
    ray_index = _reader()._indices(arrays["RayIndex"], "RayIndex")
    offsets = np.asarray(arrays["PixelOffset"], dtype=float).reshape(-1, 2)
    order = np.lexsort((np.asarray(arrays["SampleId"]), ray_index))
    ray_index = ray_index[order]
    offsets = offsets[order]
    pixels, first, counts = np.unique(
        ray_index, return_index=True, return_counts=True
    )
    problems = []
    for pixel, start, count in zip(pixels, first, counts):
        if count == 1:
            continue
        own = offsets[start : start + count]
        matches = np.all(
            np.abs(own[:, np.newaxis] - grid[np.newaxis]) <= OFFSET_TOLERANCE,
            axis=-1,
        )
        num_missing = int(np.sum(~np.any(matches, axis=0)))
        num_other = int(np.sum(~np.any(matches, axis=1)))
        if num_missing > 0 or num_other > 0:
            problems.append((int(pixel), num_missing, num_other))
    if problems:
        pixel, num_missing, num_other = problems[0]
        raise ValueError(
            f"{len(problems)} parent pixels have incomplete or unrecognized "
            f"refinement patterns, e.g. parent {pixel} lacks {num_missing} of "
            f"the {factor} x {factor} grid offsets and has {num_other} other "
            "offsets. Refinement can't continue from a partial batch: finish "
            "its request with '--execute-request' (it publishes a manifest), "
            "or leave its files out."
        )


def check_baseline(beam_set: BeamSet, factor: int = SUBDIVISION_FACTOR):
    """Check that a frame can be refined further: every parent pixel has a
    sample and every refined parent holds a complete grid."""
    nx, ny = check_beam_metadata(beam_set.metadata)
    num_rays = nx * ny
    present = np.unique(np.asarray(beam_set.arrays["RayIndex"]))
    if len(present) != num_rays:
        raise ValueError(
            f"The beams cover {len(present)} of the {num_rays} parent pixels. "
            "Give the files of all ranks of the initial batch."
        )
    check_refinement_patterns(beam_set.arrays, factor)


@dataclass(frozen=True)
class RefinementPlan:
    """The outstanding samples of one round of shadow-edge refinement.

    Attributes:
      frame, batch: The frame and the batch number of the new samples (the
        next unused one).
      cache_key, fingerprint: Canonical configuration text and its SHA-256
        (None if the beams aren't reusable).
      baseline_batches, baseline, baseline_digest: The batches, sample
        identities (m, 4) and their digest that the plan was made from.
      eligible_parents: Parents that the rule selected.
      requests: Missing samples (n, 4): RayIndex, SampleId, OffsetRight,
        OffsetDown, sorted by key.
      factor, filter_radius: Subdivision factor and filter radius of the rule.
      num_escaped_parents, num_captured_parents: Central samples of the
        eligible parents.
    """

    frame: int
    batch: int
    cache_key: str
    fingerprint: Optional[str]
    baseline_batches: Tuple[int, ...]
    baseline: np.ndarray
    baseline_digest: str
    eligible_parents: np.ndarray
    requests: np.ndarray
    factor: int = SUBDIVISION_FACTOR
    filter_radius: float = FILTER_RADIUS
    num_escaped_parents: int = 0
    num_captured_parents: int = 0

    @property
    def num_requests(self) -> int:
        return len(self.requests)

    @property
    def num_candidates(self) -> int:
        """Locations of the complete grids, including the existing ones."""
        return len(self.eligible_parents) * self.factor**2

    @property
    def num_reused(self) -> int:
        return self.num_candidates - self.num_requests

    @property
    def ray_indices(self) -> np.ndarray:
        return _reader()._indices(self.requests[:, 0], "RayIndex")

    @property
    def sample_ids(self) -> np.ndarray:
        return _reader()._indices(self.requests[:, 1], "SampleId")

    @property
    def pixel_offsets(self) -> np.ndarray:
        return np.ascontiguousarray(self.requests[:, 2:4], dtype=np.float64)

    @property
    def request_digest(self) -> str:
        return request_digest(
            self.frame,
            self.batch,
            self.cache_key,
            self.baseline_digest,
            self.requests,
            self.factor,
            self.filter_radius,
        )


def plan_refinement(
    beam_set: BeamSet,
    factor: int = SUBDIVISION_FACTOR,
    filter_radius: float = FILTER_RADIUS,
    batch: Optional[int] = None,
) -> RefinementPlan:
    """Evaluate the shadow-edge rule once on the merged frame and list the
    missing samples of the complete grids of the eligible parents.

    The candidates are the offsets of `subdivision_grid` in its order. Each is
    matched to the saved offsets of the same parent (`subdivision_samples`),
    so existing samples are reused whatever their IDs, and the new samples get
    the IDs that an uninterrupted run gives them: consecutive after the
    largest ID of the parent, in grid order. This neither evaluates the
    spacetime nor depends on the number of ranks or the order of the files.

    Raises `ValueError` if the frame doesn't cover every parent, if a refined
    parent has an incomplete pattern, or if new IDs would not be exact in the
    float64 columns.
    """
    reader = _reader()
    arrays = beam_set.arrays
    metadata = beam_set.metadata
    baseline = identity_table(arrays)
    _check_identities(baseline, "baseline identities")
    _reader()._indices([beam_set.frame, factor], "Frame or SubdivisionFactor")
    check_baseline(beam_set, factor)
    eligible = np.asarray(
        subdivision_requests(arrays, metadata, filter_radius=filter_radius),
        dtype=np.int64,
    )
    ray_indices, pixel_offsets, sample_ids = subdivision_samples(
        arrays, eligible, factor=factor
    )
    requests = identity_table(
        {
            "RayIndex": ray_indices,
            "SampleId": sample_ids,
            "PixelOffset": pixel_offsets,
        }
    )
    if len(requests) > 0 and np.max(requests[:, 1]) >= MAX_EXACT_INDEX:
        raise ValueError("New sample IDs would not be exact in float64.")
    center_status = np.asarray(arrays["RayStatus"])[
        np.isin(np.asarray(arrays["RayIndex"]).astype(np.int64), eligible)
    ]
    cache_key = reader.cache_key(metadata)
    batches = beam_set.batches
    _reader()._indices(batches, "BaselineBatches")
    if batch is None:
        batch = int(max(batches)) + 1
    _reader()._indices(batch, "Batch")
    return RefinementPlan(
        frame=beam_set.frame,
        batch=int(batch),
        cache_key=cache_key,
        fingerprint=reader.fingerprint(metadata),
        baseline_batches=tuple(batches),
        baseline=baseline,
        baseline_digest=identity_digest(baseline),
        eligible_parents=eligible,
        requests=requests,
        factor=int(factor),
        filter_radius=float(filter_radius),
        num_escaped_parents=int(np.sum(center_status == ESCAPED)),
        num_captured_parents=int(np.sum(center_status == CAPTURED)),
    )


def summarize_plan(plan: RefinementPlan, beam_set: BeamSet) -> List[str]:
    """Lines of the dry-run summary of a plan."""
    counts = status_counts(beam_set.arrays)
    num_parents = len(np.unique(np.asarray(beam_set.arrays["RayIndex"])))
    lines = [
        (
            f"Input: {len(beam_set.files)} files, batches"
            f" {list(beam_set.batches)}, {beam_set.num_rows} rows of"
            f" {num_parents} parent pixels"
        ),
        "Saved rows (kept as they are): "
        + ", ".join(f"{name} {count}" for name, count in counts.items()),
        (
            f"Eligible parents: {len(plan.eligible_parents)}"
            f" ({plan.num_escaped_parents} escaped and"
            f" {plan.num_captured_parents} captured centers)"
        ),
        (
            f"Complete {plan.factor} x {plan.factor} grids:"
            f" {plan.num_candidates} locations, {plan.num_reused} reused saved"
            f" rows (including centers), {plan.num_requests} missing launches"
        ),
        (
            f"Next batch: {plan.batch}, frame {plan.frame}, fingerprint"
            f" {plan.fingerprint}"
        ),
        f"Request digest: {plan.request_digest}",
    ]
    return lines


def warn_escape_radius(metadata: Dict, log: logging.Logger = logger):
    """Warn if an escape radius at or inside the target radius competes with
    the readout on the target sphere. The saved configuration is kept."""
    escape_radius = float(metadata.get("EscapeRadius", np.nan))
    target_radius = float(metadata.get("TargetRadius", np.nan))
    if np.isfinite(escape_radius) and escape_radius <= target_radius:
        log.warning(
            f"The escape radius {escape_radius:g} is at or inside the target"
            f" radius {target_radius:g}, so rays can stop as escaped before"
            " the readout. Resumed batches keep this configuration."
        )


def _write_text(group, name: str, value: str):
    if not value.isascii():
        raise ValueError(f"The request entry '{name}' must be ASCII text.")
    group.attrs.create(name, data=value, dtype=h5py.string_dtype("ascii"))


def _validate_plan(plan):
    fields = dict(line.split("=", 1) for line in plan.cache_key.splitlines())
    for key in (
        "CacheReusable",
        "BackgroundBoostX",
        "BackgroundBoostY",
        "BackgroundBoostZ",
        "AbsTol",
        "RelTol",
        "AngularAbsTol",
        "AngularRelTol",
        "LengthScale",
        "PhysicalLength",
    ):
        if key in fields:
            fields[key] = float(fields[key])
    if not _reader().cache_reusable(fields):
        raise ValueError(
            "Plan background is not reusable. Regenerate the plan."
        )
    for field, values in (
        ("Frame", plan.frame),
        ("Batch", plan.batch),
        ("BaselineBatches", plan.baseline_batches),
        ("EligibleParents", plan.eligible_parents),
        ("SubdivisionFactor", plan.factor),
        ("NumEscapedParents", plan.num_escaped_parents),
        ("NumCapturedParents", plan.num_captured_parents),
        ("NumRequests", len(plan.requests)),
        ("NumBaselineRows", len(plan.baseline)),
    ):
        _reader()._indices(values, field)
    _check_identities(plan.requests, "requests")
    _check_identities(plan.baseline, "baseline identities")
    saved = {tuple(row[:2]): row[2:] for row in plan.baseline}
    for row in plan.requests:
        previous = saved.get(tuple(row[:2]))
        if previous is not None:
            if not np.array_equal(previous, row[2:]):
                raise ValueError("Requested key has conflicting offsets")
            raise ValueError("Requested sample already in baseline")
    if plan.batch in plan.baseline_batches:
        raise ValueError("Plan reuses a baseline batch")
    if plan.fingerprint != hashlib.sha256(
        plan.cache_key.encode()
    ).hexdigest() or plan.baseline_digest != identity_digest(plan.baseline):
        raise ValueError("Stale plan fingerprint or baseline digest")


def write_plan(plan: RefinementPlan, file_name: str):
    """Write the request file of a plan (see the module documentation).

    Raises `ValueError` if the beams aren't reusable (no fingerprint) or if
    the file exists.
    """
    if plan.fingerprint is None:
        raise ValueError(
            "The beams aren't reusable (CacheReusable is 0 or the background "
            "isn't identified), so no executable plan can be made. Replay "
            "them without '--plan-refinement'."
        )
    if os.path.exists(file_name):
        raise ValueError(f"The request file '{file_name}' already exists.")
    _validate_plan(plan)
    with h5py.File(file_name, "w-") as h5file:
        group = h5file.create_group(REQUEST_GROUP)
        for name, value in (
            ("RequestSchema", REQUEST_SCHEMA),
            ("CacheKey", plan.cache_key),
            ("Fingerprint", plan.fingerprint),
            ("BaselineDigest", plan.baseline_digest),
            ("RequestDigest", plan.request_digest),
            ("Rule", SHADOW_EDGE_RULE),
        ):
            _write_text(group, name, value)
        for name, value in (
            ("RequestVersion", REQUEST_VERSION),
            ("Frame", plan.frame),
            ("Batch", plan.batch),
            ("NumRequests", plan.num_requests),
            ("NumBaselineRows", len(plan.baseline)),
            ("NumEligibleParents", len(plan.eligible_parents)),
            ("NumEscapedParents", plan.num_escaped_parents),
            ("NumCapturedParents", plan.num_captured_parents),
            ("SubdivisionFactor", plan.factor),
            ("FilterRadius", plan.filter_radius),
        ):
            group.attrs.create(name, data=float(value), dtype=np.float64)
        for name, values in (
            ("Requests", plan.requests),
            ("Baseline", plan.baseline),
        ):
            dataset = group.create_dataset(
                name,
                data=np.asarray(values, dtype=np.float64).reshape(-1, 4),
                dtype=np.float64,
            )
            _write_text(dataset, "Columns", ",".join(IDENTITY_COLUMNS))
        group.create_dataset(
            "EligibleParents",
            data=np.asarray(plan.eligible_parents, dtype=np.float64),
            dtype=np.float64,
        )
        group.create_dataset(
            "BaselineBatches",
            data=np.asarray(plan.baseline_batches, dtype=np.float64),
            dtype=np.float64,
        )


def _check_identities(table: np.ndarray, name: str):
    if table.ndim != 2 or table.shape[1] != 4:
        raise ValueError(f"Invalid {name} shape, expected (n, 4)")
    if not np.all(np.isfinite(table)):
        raise ValueError(f"The {name} hold non-finite values.")
    indices = table[:, :2]
    if np.any(indices < 0) or np.any(indices >= MAX_EXACT_INDEX):
        raise ValueError(f"The {name} hold indices outside [0, 2^53).")
    if np.any(np.round(indices) != indices):
        raise ValueError(f"The {name} hold non-integer indices.")
    order = np.lexsort((table[:, 1], table[:, 0]))
    if not np.array_equal(order, np.arange(len(table))):
        raise ValueError(f"The {name} aren't sorted by (RayIndex, SampleId).")
    repeated = np.all(table[1:, :2] == table[:-1, :2], axis=1)
    if np.any(repeated):
        row = np.nonzero(repeated)[0][0]
        raise ValueError(
            f"The {name} repeat the key (RayIndex {table[row, 0]:.0f}, "
            f"SampleId {table[row, 1]:.0f})."
        )


def read_plan(file_name: str) -> RefinementPlan:
    """Read a request file and check that it wasn't modified: the version,
    both digests, the fingerprint, the counts, and that the requests have
    unique keys that are not in the baseline."""
    with h5py.File(file_name, "r") as h5file:
        if REQUEST_GROUP not in h5file:
            raise ValueError(f"'{file_name}' is not a beam request file.")
        group = h5file[REQUEST_GROUP]
        attrs = {key: _decode(value) for key, value in group.attrs.items()}
        if (
            attrs.get("RequestSchema") != REQUEST_SCHEMA
            or attrs.get("RequestVersion") != REQUEST_VERSION
        ):
            raise ValueError(
                f"'{file_name}' is not a beam request of version "
                f"{REQUEST_VERSION}."
            )

        for name, rank in (
            ("Requests", 2),
            ("Baseline", 2),
            ("EligibleParents", 1),
            ("BaselineBatches", 1),
        ):
            dataset = group[name]
            if (
                dataset.ndim != rank
                or (rank == 2 and dataset.shape[1] != 4)
                or dataset.dtype.kind != "f"
                or dataset.dtype.itemsize != 8
            ):
                raise ValueError(f"Invalid request layout for {name}")

        def table(name):
            return np.asarray(group[name][()], dtype=np.float64).reshape(-1, 4)

        requests = table("Requests")
        baseline = table("Baseline")
        eligible = np.asarray(group["EligibleParents"][()], dtype=np.float64)
        batches = np.asarray(group["BaselineBatches"][()], dtype=np.float64)
    for field in (
        "Frame",
        "Batch",
        "NumRequests",
        "NumBaselineRows",
        "NumEligibleParents",
        "NumEscapedParents",
        "NumCapturedParents",
        "SubdivisionFactor",
    ):
        _reader()._indices(attrs[field], field)
    _reader()._indices(eligible, "EligibleParents")
    _reader()._indices(batches, "BaselineBatches")
    cache_key = str(attrs["CacheKey"])
    entries = dict(line.split("=", 1) for line in cache_key.splitlines())
    if (
        entries.get("Projection") == "Spherical(AngularExtent)"
        and entries.get("ProjectionParameter0") != "360"
        and attrs.get("Rule") != SHADOW_EDGE_RULE
    ):
        raise ValueError("Regenerate the partial panorama request")
    plan = RefinementPlan(
        frame=int(attrs["Frame"]),
        batch=int(attrs["Batch"]),
        cache_key=cache_key,
        fingerprint=str(attrs["Fingerprint"]),
        baseline_batches=tuple(int(batch) for batch in batches),
        baseline=baseline,
        baseline_digest=str(attrs["BaselineDigest"]),
        eligible_parents=eligible.astype(np.int64),
        requests=requests,
        factor=int(attrs["SubdivisionFactor"]),
        filter_radius=float(attrs["FilterRadius"]),
        num_escaped_parents=int(attrs["NumEscapedParents"]),
        num_captured_parents=int(attrs["NumCapturedParents"]),
    )
    problems = []
    if hashlib.sha256(cache_key.encode()).hexdigest() != plan.fingerprint:
        problems.append("the fingerprint doesn't match the cache key")
    if identity_digest(baseline) != plan.baseline_digest:
        problems.append("the baseline doesn't match its digest")
    if plan.request_digest != attrs["RequestDigest"]:
        problems.append("the requests don't match their digest")
    if (
        attrs["NumRequests"] != len(requests)
        or attrs["NumBaselineRows"] != len(baseline)
        or attrs["NumEligibleParents"] != len(eligible)
    ):
        problems.append("the counts don't match the tables")
    if problems:
        raise ValueError(
            f"The request file '{file_name}' was modified: "
            + "; ".join(problems)
            + ". Make a new plan with '--plan-refinement'."
        )
    _check_identities(requests, "requests")
    _check_identities(baseline, "baseline identities")
    baseline_keys = set(map(tuple, baseline[:, :2]))
    if any(tuple(key) in baseline_keys for key in requests[:, :2]):
        raise ValueError(
            f"The request file '{file_name}' requests samples that its "
            "baseline already holds."
        )
    if plan.batch in plan.baseline_batches:
        raise ValueError(
            f"The request file '{file_name}' reuses the baseline batch "
            f"number {plan.batch}."
        )
    _validate_plan(plan)
    return plan


class AnalyticBeamTracer:
    """Traces beams with `spectre.RayTracer.trace_beams` for a background and
    camera that the Python bindings construct, and counts the calls.

    Use it through a factory so that the background is only constructed when
    samples are actually traced. `metadata()` returns the live configuration
    by calling `trace_beams` with an empty list of samples on the initialized
    background and camera: the production metadata, without integrating.

    Counters: `num_trace_calls` (rank-local `trace_beams` calls),
    `num_traced_samples` (logical trajectories), `num_probes` (calls without
    samples that only read the configuration).
    """

    def __init__(
        self,
        background,
        camera,
        target_radius: float,
        frame: int = 0,
        background_id: str = "",
        **trace_options,
    ):
        self.background = background
        self.camera = camera
        self.target_radius = target_radius
        self.frame = frame
        self.background_id = background_id
        self.trace_options = trace_options
        self.num_trace_calls = 0
        self.num_traced_samples = 0
        self.num_probes = 0

    def _trace_beams(self, **kwargs):
        from spectre.RayTracer import trace_beams

        return trace_beams(
            self.background,
            self.camera,
            target_radius=self.target_radius,
            frame=self.frame,
            background_id=self.background_id,
            **self.trace_options,
            **kwargs,
        )

    def metadata(self) -> Dict:
        self.num_probes += 1
        _, metadata = self._trace_beams(
            rank=0,
            num_ranks=1,
            ray_indices=np.zeros(0, dtype=np.uint64),
            pixel_offsets=np.zeros((0, 2)),
            sample_ids=np.zeros(0, dtype=np.uint64),
        )
        return metadata

    def trace(
        self,
        batch: int,
        rank: int = 0,
        num_ranks: int = 1,
        output_file_name: Optional[str] = None,
        ray_indices=None,
        pixel_offsets=None,
        sample_ids=None,
    ):
        self.num_trace_calls += 1
        arrays, metadata = self._trace_beams(
            rank=rank,
            num_ranks=num_ranks,
            ray_indices=ray_indices,
            pixel_offsets=pixel_offsets,
            sample_ids=sample_ids,
            batch=batch,
            output_file_name=output_file_name,
        )
        self.num_traced_samples += len(arrays["RayIndex"])
        return arrays, metadata


def check_live_identity(
    cache_key: str, live_metadata: Dict, log: logging.Logger = logger
):
    """Check that the live background and camera reproduce the saved
    configuration before anything is integrated.

    `live_metadata` must come from the initialized live background and camera
    (e.g. `AnalyticBeamTracer.metadata`), never from the saved files. Raises
    `ValueError` listing the differing entries.
    """
    reader = _reader()
    if not reader.cache_reusable(live_metadata):
        differences = diff_cache_keys(
            cache_key, reader.cache_key(live_metadata)
        )
        raise ValueError(
            "The live background cannot be identified for reuse. "
            "Regenerate with a verified analytic background. "
            + ", ".join(differences)
        )
    live_key = reader.cache_key(live_metadata)
    if live_key != cache_key:
        differences = diff_cache_keys(cache_key, live_key)
        raise ValueError(
            "The live configuration differs from the saved beams in "
            f"{len(differences)} entries, so nothing was traced:\n  "
            + "\n  ".join(differences)
        )
    warn_escape_radius(live_metadata, log)


def _check_plan_against_baseline(
    plan: RefinementPlan, baseline: BeamSet
) -> str:
    """'fresh' if the plan was made from these files, 'completed' if they
    already hold every request. Otherwise raises `ValueError`."""
    reader = _reader()
    if plan.fingerprint is None:
        raise ValueError("The plan has no fingerprint, so it can't execute.")
    _validate_plan(plan)
    if not reader.cache_reusable(baseline.metadata):
        raise ValueError("Baseline background is not reusable")
    key = reader.cache_key(baseline.metadata)
    if key != plan.cache_key:
        raise ValueError(
            "The baseline files belong to a different configuration than the "
            "plan:\n  "
            + "\n  ".join(diff_cache_keys(plan.cache_key, key))
        )
    if baseline.frame != plan.frame:
        raise ValueError(
            f"The baseline is frame {baseline.frame}, the plan frame "
            f"{plan.frame}."
        )
    table = identity_table(baseline.arrays)
    saved = {
        (row[0], row[1]): (row[2], row[3]) for row in table.tolist()
    }  # exact float64 values
    num_present = 0
    for row in plan.requests.tolist():
        offsets = saved.get((row[0], row[1]))
        if offsets is None:
            continue
        if offsets != (row[2], row[3]):
            raise ValueError(
                f"The saved sample (RayIndex {row[0]:.0f}, SampleId "
                f"{row[1]:.0f}) has the offsets {offsets}, but the plan "
                f"requests {(row[2], row[3])}. Make a new plan with "
                "'--plan-refinement'."
            )
        num_present += 1
    if identity_digest(table) == plan.baseline_digest:
        if num_present > 0:
            raise ValueError("The plan requests samples of its own baseline.")
        if baseline.metadata.get("Projection") == "Spherical(AngularExtent)":
            eligible = subdivision_requests(
                baseline.arrays,
                baseline.metadata,
                filter_radius=plan.filter_radius,
            )
            if not np.array_equal(eligible, plan.eligible_parents):
                raise ValueError(
                    "Stale panorama subdivision. Regenerate the plan."
                )
        return "fresh"
    if num_present == plan.num_requests:
        return "completed"
    raise ValueError(
        "The baseline files differ from the baseline of the plan (digest "
        f"{identity_digest(table)} instead of {plan.baseline_digest}, "
        f"{num_present} of {plan.num_requests} requests present). The plan is "
        "stale: make a new plan from the current files with "
        "'--plan-refinement'."
    )


@dataclass(frozen=True)
class BatchPaths:
    """Where a batch of an output prefix is staged and published."""

    manifest: str
    staging: str
    ranks: Tuple[str, ...]

    def staged(self, rank: int) -> str:
        return os.path.join(self.staging, f"rank{rank}.h5")

    def partial(self, rank: int) -> str:
        return os.path.join(self.staging, f"rank{rank}.partial.h5")

    @property
    def marker(self) -> str:
        return os.path.join(self.staging, "staging.json")


def batch_paths(output_prefix: str, batch: int, num_ranks: int) -> BatchPaths:
    base = os.path.abspath(f"{output_prefix}_beams_batch{batch}")
    return BatchPaths(
        manifest=base + ".json",
        staging=base + ".staging",
        ranks=tuple(f"{base}_rank{rank}.h5" for rank in range(num_ranks)),
    )


def _read_rows(path: str, frame: int) -> np.ndarray:
    reader = _reader()
    with h5py.File(path, "r") as h5file:
        dataset = h5file[f"Beams/Frame{frame}.dat"]
        if (
            dataset.ndim != 2
            or dataset.shape[1] != len(reader.LEGEND)
            or dataset.dtype.kind != "f"
            or dataset.dtype.itemsize != 8
        ):
            raise ValueError(f"Invalid beam table layout in {path}")
        legend = [_decode(column) for column in dataset.attrs["Legend"]]
        if legend != reader.LEGEND:
            raise ValueError(f"The beam table in '{path}' has other columns.")
        return np.asarray(dataset[()], dtype=np.float64).reshape(
            -1, len(reader.LEGEND)
        )


def validate_rank_file(
    path: str, plan: RefinementPlan, rank: int, num_ranks: int, num_rays: int
):
    """Check a rank file of a plan: its batch, rank, partition, configuration
    and exactly the samples of the plan that the rank owns, with identical
    offsets. Raises `ValueError`."""
    provenance = read_provenance(path, plan.frame)
    with h5py.File(path, "r") as file:
        dataset = file[f"Beams/Frame{plan.frame}.dat"]
        attrs = {
            k: _decode(v)
            for k, v in dataset.attrs.items()
            if k != "Legend" and not k.endswith(".ver")
        }
    if not _reader().cache_reusable(attrs):
        raise ValueError(f"Unverified or stale rank metadata in {path}")
    expected = {
        "batch": plan.batch,
        "rank": rank,
        "num_ranks": num_ranks,
        "num_samples": plan.num_requests,
    }
    differing = [
        f"{name} {getattr(provenance, name)} (expected {value})"
        for name, value in expected.items()
        if getattr(provenance, name) != value
    ]
    if provenance.cache_key != plan.cache_key:
        differing.append("the configuration")
    if differing:
        raise ValueError(
            f"The rank file '{path}' doesn't belong to this plan: "
            + ", ".join(differing)
            + "."
        )
    rows = _read_rows(path, plan.frame)
    actual = identity_table(
        {
            "RayIndex": rows[:, 0],
            "SampleId": rows[:, 1],
            "PixelOffset": rows[:, 2:4],
        }
    )
    start, count = partition_ranks(num_rays, rank, num_ranks)
    owned = (plan.requests[:, 0] >= start) & (
        plan.requests[:, 0] < start + count
    )
    if not np.array_equal(actual, plan.requests[owned]):
        raise ValueError(
            f"The rank file '{path}' doesn't hold exactly the"
            f" {int(np.sum(owned))} requested samples of rank {rank} of"
            f" {num_ranks} (found {len(actual)} rows)."
        )


@dataclass(frozen=True)
class ExecutionResult:
    """Outcome of `execute_plan`.

    status: 'completed' (published now), 'already completed' (nothing to
    do), 'empty' (no requests), or 'staged' (some ranks still missing, or
    'ranks' was given: only a call for all ranks publishes).
    """

    status: str
    files: Tuple[str, ...] = ()
    manifest: Optional[str] = None
    traced_ranks: Tuple[int, ...] = ()
    reused_ranks: Tuple[int, ...] = ()
    missing_ranks: Tuple[int, ...] = ()


def _write_json(path: str, content: Dict):
    # A unique temporary file in the same directory, renamed atomically, so
    # concurrent writers of the same content and interrupted writes never
    # leave a partial file under the final name. A killed process may leave
    # its '<name>.<random>.tmp' behind; it is never read.
    directory, name = os.path.split(os.path.abspath(path))
    handle, temporary = tempfile.mkstemp(
        prefix=name + ".", suffix=".tmp", dir=directory
    )
    try:
        # 'mkstemp' creates the file readable by its owner only, and
        # 'os.replace' keeps that mode. Give the file the permissions of one
        # made with 'open', like the H5 files of the batch.
        umask = os.umask(0)
        os.umask(umask)
        os.fchmod(handle, 0o666 & ~umask)
        with os.fdopen(handle, "w") as open_file:
            json.dump(content, open_file, indent=2, sort_keys=True)
            open_file.write("\n")
            open_file.flush()
            os.fsync(open_file.fileno())
        os.replace(temporary, path)
    except BaseException:
        if os.path.exists(temporary):
            os.remove(temporary)
        raise


def _staging_marker(plan: RefinementPlan, num_ranks: int) -> Dict:
    return {
        "Schema": STAGING_SCHEMA,
        "Version": 1,
        "Frame": plan.frame,
        "Batch": plan.batch,
        "NumRanks": num_ranks,
        "RequestDigest": plan.request_digest,
    }


def _publish(
    plan: RefinementPlan,
    paths: BatchPaths,
    num_ranks: int,
    num_rays: int,
    log,
) -> Tuple[str, ...]:
    reader = _reader()
    for rank in range(num_ranks):
        staged = paths.staged(rank)
        published = paths.ranks[rank]
        if os.path.exists(staged):
            if os.path.exists(published):
                raise ValueError(
                    f"Both '{staged}' and '{published}' exist. Remove the one "
                    "that doesn't belong to this plan."
                )
            os.replace(staged, published)
    arrays, _ = reader.read_beams(list(paths.ranks), frame=plan.frame)
    result = identity_table(arrays)
    if not np.array_equal(result, plan.requests):
        raise ValueError(
            "The traced samples differ from the requested ones, so the batch "
            "isn't published."
        )
    manifest = {
        "Schema": MANIFEST_SCHEMA,
        "Version": MANIFEST_VERSION,
        "Frame": plan.frame,
        "Batch": plan.batch,
        "NumRanks": num_ranks,
        "NumSamples": plan.num_requests,
        "Fingerprint": plan.fingerprint,
        "RequestDigest": plan.request_digest,
        "BaselineDigest": plan.baseline_digest,
        "ResultDigest": identity_digest(result),
        "Files": [
            {
                "Path": os.path.basename(path),
                "Rank": rank,
                "NumRows": _num_owned(plan, num_rays, rank, num_ranks),
                "Sha256": _file_sha256(path),
            }
            for rank, path in enumerate(paths.ranks)
        ],
    }
    _write_json(paths.manifest, manifest)
    if os.path.exists(paths.marker):
        os.remove(paths.marker)
    try:
        os.rmdir(paths.staging)
    except OSError:
        log.warning(f"Left the staging directory '{paths.staging}' in place.")
    return tuple(paths.ranks)


def _num_owned(
    plan: RefinementPlan, num_rays: int, rank: int, num_ranks: int
) -> int:
    start, count = partition_ranks(num_rays, rank, num_ranks)
    return int(
        np.sum(
            (plan.requests[:, 0] >= start)
            & (plan.requests[:, 0] < start + count)
        )
    )


def execute_plan(
    plan: RefinementPlan,
    baseline: BeamSet,
    make_tracer: Callable,
    output_prefix: str,
    num_ranks: int = 1,
    ranks: Optional[Sequence[int]] = None,
    log: logging.Logger = logger,
) -> ExecutionResult:
    """Trace the requested samples of a plan as a new batch and publish it.

    Checks, before anything is integrated: that the baseline files are the
    plan's baseline (or already hold every request, which makes this a
    no-op), that the batch doesn't collide with existing output, and that
    the live configuration of the tracer equals the plan's
    (`check_live_identity`). `make_tracer` is only called if a rank must be
    traced, so a completed or empty plan constructs no background.

    Each rank traces the global request list with `trace_beams`, which
    selects the samples of the parents it owns. Its output is written to
    'rank<r>.partial.h5' in the staging directory, validated against the
    plan and renamed to 'rank<r>.h5'. Validated staged ranks of the same plan
    and partition are reused after an interruption. Once all ranks are staged,
    the files are moved to the published names and the manifest is written
    last (see the module documentation).

    Arguments:
      plan, baseline: The plan and the validated baseline files.
      make_tracer: Callable returning a tracer with `metadata()` and
        `trace(...)` (e.g. `AnalyticBeamTracer`).
      output_prefix: Prefix of the new batch files.
      num_ranks: Number of ranks to split the new batch into.
      ranks: Ranks to trace in this call (default all). Other ranks may be
        staged by other processes, including C++ workers. With 'ranks' the
        batch is only staged; execute again without it to publish.
    """
    _reader()._indices(num_ranks, "NumRanks")
    if num_ranks < 1:
        raise ValueError(f"Need at least one rank, got {num_ranks}.")
    if plan.num_requests == 0:
        _check_plan_against_baseline(plan, baseline)
        log.info("The plan requests no samples: nothing to trace.")
        return ExecutionResult("empty")
    state = _check_plan_against_baseline(plan, baseline)
    if state == "completed":
        log.info(
            "The beam files already hold every requested sample: nothing to"
            " trace."
        )
        return ExecutionResult("already completed")
    paths = batch_paths(output_prefix, plan.batch, num_ranks)
    baseline_paths = {os.path.realpath(path) for path in baseline.files}
    for path in (paths.manifest,) + paths.ranks:
        if os.path.realpath(path) in baseline_paths:
            raise ValueError(
                f"The output '{path}' is a baseline file. Choose a fresh "
                "output prefix."
            )
    if os.path.exists(paths.manifest):
        with open(paths.manifest) as open_file:
            existing = json.load(open_file)
        if existing.get("RequestDigest") == plan.request_digest:
            files = read_manifest(paths.manifest, frame=plan.frame)
            for file in files:
                info = read_provenance(file, plan.frame)
                validate_rank_file(
                    file,
                    plan,
                    info.rank,
                    len(files),
                    int(baseline.metadata["NumRays"]),
                )
            log.info(
                f"The batch {plan.batch} of this plan was already published"
                f" ({paths.manifest}): nothing to trace."
            )
            return ExecutionResult(
                "already completed", files=files, manifest=paths.manifest
            )
        raise ValueError(
            f"The manifest '{paths.manifest}' belongs to a different request. "
            "Choose a fresh output prefix."
        )
    for path in paths.ranks:
        if os.path.exists(path) and not os.path.isdir(paths.staging):
            raise ValueError(
                f"The file '{path}' exists without a manifest or a staging "
                "directory. Choose a fresh output prefix."
            )
    num_rays = int(baseline.metadata["NumRays"])
    selected = range(num_ranks) if ranks is None else sorted(set(ranks))
    for rank in selected:
        _reader()._indices(rank, "Rank")
        if not 0 <= rank < num_ranks:
            raise ValueError(f"Rank {rank} is out of range for {num_ranks}.")
    # Read-only checks of existing staged output first, then the live
    # configuration, and only then any write: a rejected partition or
    # configuration leaves no staging directory behind
    marker = _staging_marker(plan, num_ranks)
    has_marker = os.path.isdir(paths.staging) and os.path.exists(paths.marker)
    if has_marker:
        with open(paths.marker) as open_file:
            existing = json.load(open_file)
        if existing != marker:
            raise ValueError(
                f"The staging directory '{paths.staging}' belongs to another "
                f"request or partition ({existing.get('NumRanks')} ranks, "
                f"request {existing.get('RequestDigest')}). Finish it with its "
                "own plan and '--beam-ranks', or move it away and execute "
                "again."
            )
    elif os.path.isdir(paths.staging):
        # Rank files of C++ workers are validated below like any staged rank
        unknown = sorted(
            name
            for name in os.listdir(paths.staging)
            if not re.fullmatch(
                r"rank[0-9]+(\.partial)?\.h5|staging\.json(\..+\.tmp)?", name
            )
        )
        if unknown:
            raise ValueError(
                f"The staging directory '{paths.staging}' holds {unknown}. "
                "Move it away and execute again."
            )
    # Validate all prior work before dispatching even the first missing rank.
    for rank in range(num_ranks):
        for path in (paths.ranks[rank], paths.staged(rank)):
            if os.path.exists(path):
                try:
                    validate_rank_file(path, plan, rank, num_ranks, num_rays)
                except (ValueError, OSError, KeyError) as error:
                    raise ValueError(
                        f"{error} It is not merged. If incomplete, delete it "
                        "and execute again."
                    ) from error
    tracer = None
    if any(
        not os.path.exists(paths.ranks[rank])
        and not os.path.exists(paths.staged(rank))
        for rank in selected
    ):
        tracer = make_tracer()
        check_live_identity(plan.cache_key, tracer.metadata(), log)
    if not has_marker:
        os.makedirs(paths.staging, exist_ok=True)
        _write_json(paths.marker, marker)

    traced, reused = [], []
    for rank in selected:
        for path in (paths.ranks[rank], paths.staged(rank)):
            if os.path.exists(path):
                reused.append(rank)
                log.info(f"Reusing the validated rank {rank}: {path}")
                break
        else:
            partial = paths.partial(rank)
            if os.path.exists(partial):
                # Output of an interrupted trace, never counted as complete
                os.remove(partial)
            num_owned = _num_owned(plan, num_rays, rank, num_ranks)
            log.info(
                f"Tracing batch {plan.batch}, rank {rank} of {num_ranks}:"
                f" {num_owned} of {plan.num_requests} samples"
            )
            tracer.trace(
                batch=plan.batch,
                rank=rank,
                num_ranks=num_ranks,
                output_file_name=partial,
                ray_indices=plan.ray_indices,
                pixel_offsets=plan.pixel_offsets,
                sample_ids=plan.sample_ids,
            )
            validate_rank_file(partial, plan, rank, num_ranks, num_rays)
            os.replace(partial, paths.staged(rank))
            traced.append(rank)
    missing = tuple(
        rank
        for rank in range(num_ranks)
        if not os.path.exists(paths.staged(rank))
        and not os.path.exists(paths.ranks[rank])
    )
    if missing or ranks is not None:
        # Only a call for all ranks publishes, so concurrent rank jobs never
        # race to publish the same batch
        log.info(
            f"Batch {plan.batch} is staged in '{paths.staging}'"
            + (
                f" but ranks {list(missing)} are missing. Execute them, then"
                if missing
                else " with all ranks."
            )
            + " Execute again without '--beam-rank' to publish."
        )
        return ExecutionResult(
            "staged",
            traced_ranks=tuple(traced),
            reused_ranks=tuple(reused),
            missing_ranks=missing,
        )
    files = _publish(plan, paths, num_ranks, num_rays, log)
    log.info(
        f"Published batch {plan.batch} ({plan.num_requests} samples,"
        f" {num_ranks} ranks): {paths.manifest}"
    )
    return ExecutionResult(
        "completed",
        files=files,
        manifest=paths.manifest,
        traced_ranks=tuple(traced),
        reused_ranks=tuple(reused),
    )


@dataclass
class RefinementReport:
    """Outcome of `resume_refinement`.

    Attributes:
      final: The merged frame after the last round.
      plans: The plan of every evaluated round.
      manifests: Manifests of the batches published (or found complete).
      stopping_reason: Why the rounds ended.
      remaining_requests: Parents that the rule still selects in `final`.
      num_trace_calls, num_traced_samples, num_probes: Rank-local trace calls,
        logical trajectories, and calls without samples.
    """

    final: BeamSet
    plans: List[RefinementPlan] = field(default_factory=list)
    manifests: List[str] = field(default_factory=list)
    stopping_reason: str = ""
    remaining_requests: np.ndarray = field(
        default_factory=lambda: np.zeros(0, dtype=np.int64)
    )
    num_trace_calls: int = 0
    num_traced_samples: int = 0
    num_probes: int = 0


def resume_refinement(
    baseline: BeamSet,
    rounds: int,
    make_tracer: Callable,
    output_prefix: str,
    num_ranks: int = 1,
    factor: int = SUBDIVISION_FACTOR,
    filter_radius: float = FILTER_RADIUS,
    log: logging.Logger = logger,
) -> RefinementReport:
    """Run additional rounds of shadow-edge refinement on saved beams.

    Each round plans on the current merged frame (`plan_refinement`), stops
    if nothing is missing, executes the plan as a new batch under the output
    prefix (`execute_plan`) and reloads the union from the files. The tracer
    is constructed at most once, when the first sample must be traced. Zero
    rounds only validate the baseline. The rounds stop at the budget even if
    requests remain; they are reported in `remaining_requests`.
    """
    if rounds < 0:
        raise ValueError(f"The number of rounds must be >= 0, got {rounds}.")
    check_baseline(baseline, factor)
    tracers = []

    def cached_tracer():
        if not tracers:
            tracers.append(make_tracer())
        return tracers[0]

    report = RefinementReport(final=baseline)
    current = baseline
    stopping_reason = (
        f"reached the budget of {rounds} additional round(s)"
        if rounds > 0
        else "zero additional rounds requested"
    )
    for round_index in range(rounds):
        plan = plan_refinement(current, factor, filter_radius)
        report.plans.append(plan)
        log.info(f"Round {round_index + 1} of {rounds}:")
        for line in summarize_plan(plan, current):
            log.info("  " + line)
        if plan.num_requests == 0:
            stopping_reason = "no samples are missing"
            break
        result = execute_plan(
            plan,
            current,
            cached_tracer,
            output_prefix,
            num_ranks=num_ranks,
            log=log,
        )
        if result.status not in ("completed", "already completed"):
            raise ValueError(
                f"Round {round_index + 1} ended with status '{result.status}'."
            )
        if result.manifest is None:
            stopping_reason = "the beam files already held every request"
            break
        report.manifests.append(result.manifest)
        current = load_beams(current.files + result.files, frame=current.frame)
        log.info(
            f"  Merged {len(current.files)} files: {current.num_rows} rows in"
            f" batches {list(current.batches)}"
        )
    report.final = current
    report.stopping_reason = stopping_reason
    report.remaining_requests = np.asarray(
        subdivision_requests(
            current.arrays, current.metadata, filter_radius=filter_radius
        ),
        dtype=np.int64,
    )
    if tracers:
        report.num_trace_calls = tracers[0].num_trace_calls
        report.num_traced_samples = tracers[0].num_traced_samples
        report.num_probes = tracers[0].num_probes
    return report


def trace_and_refine(
    tracer,
    refinements: int,
    beam_file_prefix: Optional[str] = None,
    factor: int = SUBDIVISION_FACTOR,
    filter_radius: float = FILTER_RADIUS,
    log: logging.Logger = logger,
) -> Tuple[BeamSet, List[str]]:
    """Trace a fresh frame and up to 'refinements' rounds of shadow-edge
    refinement, as `render-black-hole --beams` does.

    Batch 0 traces every pixel. Round k plans with `plan_refinement` (the
    same rule and IDs as `resume_refinement`) and traces the missing samples
    as batch k. With 'beam_file_prefix', batch 0 goes to '<prefix>.h5' and
    batch k to '<prefix>_batch<k>.h5' (single rank). Returns the merged
    in-memory frame and the files written.
    """
    import time

    file_names = []

    def trace(batch, **samples):
        file_name = None
        if beam_file_prefix is not None:
            file_name = beam_file_prefix + (
                ".h5" if batch == 0 else f"_batch{batch}.h5"
            )
            file_names.append(file_name)
        # Announced before the call, which blocks until the batch is done
        log.info(
            f"Tracing batch {batch}: "
            + (
                "one beam per pixel"
                if "ray_indices" not in samples
                else f"{len(samples['ray_indices'])} samples"
            )
            + (f", writing {file_name}" if file_name else "")
            + " ..."
        )
        start = time.perf_counter()
        table = tracer.trace(
            batch=batch,
            rank=0,
            num_ranks=1,
            output_file_name=file_name,
            **samples,
        )
        log.info(
            f"Traced {len(table[0]['RayIndex'])} beams in batch {batch} in"
            f" {time.perf_counter() - start:.1f} s"
        )
        return table

    current = BeamSet(*trace(0))
    for batch in range(1, refinements + 1):
        plan = plan_refinement(current, factor, filter_radius, batch=batch)
        if plan.fingerprint is None:
            raise ValueError("Cannot extend an unidentified background")
        if plan.num_requests == 0:
            break
        log.info(
            f"Subdividing {len(plan.eligible_parents)} pixels on shadow"
            f" edges into {factor} x {factor} samples:"
            f" {plan.num_requests} new samples"
        )
        current = BeamSet(
            *merge_beams(
                (current.arrays, current.metadata),
                trace(
                    batch,
                    ray_indices=plan.ray_indices,
                    pixel_offsets=plan.pixel_offsets,
                    sample_ids=plan.sample_ids,
                ),
            )
        )
    return current, file_names
