# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Validate the beam reconstruction with independently traced ordinary rays.

This opt-in diagnostic measures, at selected output pixels ("parents") and at
each node of the production footprint quadrature, how well the extended-sky
renderer (`RenderBeams.render_beams`) predicts (1) capture versus escape,
(2) the source direction of rays that reach the sky and (3) the linear
radiance and flux. At every node p_q the production estimate (the nearest
sample s of the parent, its linear map T_s and the exponential map of
d_q = T_s (p_q - o_s), see `RenderBeams.beam_node_diagnostics`) is compared
with an ordinary ray launched through the camera at the parent's continuous
position plus p_q and integrated on its own
(`spectre.RayTracer.trace_reference_rays`). Nothing of production changes:
the defaults, beam evolution, filter, masks, sample selection, refinement and
cache formats are those of `RenderBeams` and `BeamRefinement`, and reference
rows never enter a beam table.

Workflow (three independent steps, see `spectre validate-beams --help`):

1. Plan offline (`plan_validation`, `write_request`): load and validate the
   beam files, reproduce the production masks and node assignments, select
   parents (explicit pixels, rectangles, normalized image positions, the
   extrapolation criterion and deterministic controls), and list the unique
   ray launches. Prints costs before anything is traced.
2. Trace (`execute_request`): check the live background and camera against
   the request (`spectre.RayTracer.beam_metadata`) before integrating, then
   trace the launches in chunks of bounded size. Each chunk is written to its
   own file, validated, and reused on restart. Launches found in earlier
   results with the same ray identity are copied instead of traced.
3. Analyze offline (`analyze_validation`): load the request, the reference
   results and a chosen beam geometry; check identities, offsets, coverage and
   duplicate keys; and report visibility, angular and photometric errors per
   parent and selection group, for several skies, without tracing.

Identity. The physical configuration of a ray is the beam cache key
(`ReadBeams.cache_key`: camera pose and tetrad, background with parameters or
a versioned dataset identifier, epoch, target and escape radii, tolerances)
followed by the line `ReferenceSolver=<REFERENCE_SOLVER>`. Its SHA-256 is the
`RayFingerprint`. A launch is (RayIndex, OffsetRight, OffsetDown) with the
float64 bits of the offsets, so a ray is reused only for the same
fingerprint and the same launch; changing the pose, resolution, background,
integration settings or an offset gives a different identity. The sky,
exposure, quadrature labels and beam refinement batches are not part of it.

Request file (version 1). An H5 file with the group `BeamValidationRequest`:

- Text attributes: `Schema`, `CacheKey`, `Fingerprint` (beam fingerprint),
  `RayKey`, `RayFingerprint`, `MetadataJson` (the beam metadata, which
  reproduces `CacheKey`), `SelectionJson` (criteria, coordinates and labels),
  `ProvenanceJson` (beam files, SHA-256, batches, identity digest),
  `LaunchDigest`, `RequestDigest`.
- Numeric attributes: `Version`, `Frame`, `ResolutionRight`,
  `ResolutionDown`, `FilterRadius`, `ChunkSize`.
- Datasets (float64): `Quadratures` (k, 2) of (N_r, N_phi); `Parents` (p,);
  `Launches` (n, 3) of (RayIndex, OffsetRight, OffsetDown), unique and sorted;
  `Nodes` (m, 7) of `NODE_COLUMNS`; `Anchors` (a, 5) of `ANCHOR_COLUMNS`.
  Labels are in `SelectionJson`.

Reference results (version 1). Each chunk c of `ChunkSize` consecutive
launches is written to '<prefix>_reference_chunk<c:05d>.h5' (first as
'.partial.h5') with the group `ReferenceRays`: text attributes `Schema`,
`RayKey`, `RayFingerprint`, `LaunchDigest` (of the chunk's launches) and
`ResultDigest`; numeric attributes `Version`, `ChunkIndex`, `NumRows`,
`NumIntegrated`, `NumReused`, `ElapsedSeconds`; datasets `Launches` (n, 3),
`RayStatus`, `DegeneratePole`, `Crossed`, `Ambiguous`, `Grazing`, `Reused`
(n,), `LaunchEnergy`, `Time` (n,), `State` (n, 7), `SkyDirection` (n, 3) and
`LaunchDirection` (n, 3). Any process that can trace the rays (e.g. a C++
worker with `ray_tracing::trace_reference_rays` for a `NumericData`
background) can write this layout; `read_reference_files` validates it.

Estimators. For path X = b (beam) or r (ray) and node weights w_q
(W = sum_q w_q), with v_Xq = 1 for sky and 0 for capture:
f_X = sum_q w_q v_Xq / W, Ibar_X = sum_q w_q v_Xq I(n_Xq) / W and
F_X = Omega Ibar_X, where Omega is the production solid angle of the parent.
The radiance is never divided by the escaped weight. Unknown contributions
(failed, time-limited, escaped without crossing, missing, ...) invalidate the
full estimators of the parent, and their weight is reported.

Flagged crossings. A reference crossing is 'Ambiguous' if the accepted step
that holds it has more than one sign change of x . x - R^2 at its dense
samples, and 'Grazing' if the ray is almost tangent to the target sphere
there. The primary (conservative) statistics treat these nodes as uncertain
visibility ('flagged_crossing'), so they leave the angles and make the
photometric estimates of their parents incomplete, keeping the normalization
W; the 'Inclusive' statistics keep them as sky nodes. Counts and weights of
each flag and of their union are reported (`crossing_flags`).

Anchors. With '--anchors' (default) the request also holds the launches of
all saved samples of the selected parents (central and off-center
refinement samples). `analyze_anchors` compares their ordinary rays with the
saved central geodesics at identical launches: capture/escape agreement,
source-direction angle and target-crossing time. This is the integration
discrepancy of the two solvers, separate from the extrapolation error of the
node statistics.
"""

import hashlib
import json
import logging
import os
import re
import time
from dataclasses import dataclass, field
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import click
import h5py
import numpy as np

from spectre.Visualization.BeamRefinement import (
    BeamSet,
    _write_json,
    identity_digest,
    identity_table,
    load_beams,
)
from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    FAILED,
    FILTER_RADIUS,
    MAX_CONDITION_NUMBER,
    MISSING_CLASS,
    NUM_AZIMUTHAL,
    NUM_RADIAL,
    OUTSIDE_BACKGROUND,
    SAMPLE_CLASSES,
    TIME_LIMIT_REACHED,
    BeamImage,
    beam_node_diagnostics,
    check_beam_metadata,
    quadrature_nodes,
    render_beams,
)

logger = logging.getLogger(__name__)

REQUEST_SCHEMA = "SpECTRE RayTracer beam validation request"
REQUEST_VERSION = 1
REQUEST_GROUP = "BeamValidationRequest"
RESULT_SCHEMA = "SpECTRE RayTracer reference rays"
RESULT_VERSION = 1
RESULT_GROUP = "ReferenceRays"
REFERENCE_SOLVER = (
    "ReferenceRays v1: ray_tracing::trace_reference_rays, one seven-state "
    "integrate_ray solve per launch (Dormand-Prince 5(4) with its own steps), "
    "first outward crossing of the target sphere on the dense output, "
    "launched at the pixel index of trace_beams"
)
LAUNCH_COLUMNS = ("RayIndex", "OffsetRight", "OffsetDown")
NODE_COLUMNS = (
    "RayIndex",
    "QuadratureIndex",
    "NodeIndex",
    "OffsetRight",
    "OffsetDown",
    "Weight",
    "LaunchRow",
)
ANCHOR_COLUMNS = (
    "RayIndex",
    "SampleId",
    "OffsetRight",
    "OffsetDown",
    "LaunchRow",
)
RESULT_ARRAYS = {
    "RayStatus": ((), np.int32),
    "DegeneratePole": ((), np.bool_),
    "Crossed": ((), np.bool_),
    "Ambiguous": ((), np.bool_),
    "Grazing": ((), np.bool_),
    "LaunchEnergy": ((), np.float64),
    "Time": ((), np.float64),
    "State": ((7,), np.float64),
    "SkyDirection": ((3,), np.float64),
    "LaunchDirection": ((3,), np.float64),
}
DEFAULT_CHUNK_SIZE = 256
# Thresholds (radians) of the extrapolation range D_q
EXTRAPOLATION_THRESHOLDS = (
    0.01,
    0.05,
    0.1,
    0.5,
    1.0,
    np.pi / 2.0,
    np.pi,
    2.0 * np.pi,
)
# Bin edges of D_q and of the anchor distance |p_q - o_s| (pixels)
EXTENT_BINS = (0.0,) + EXTRAPOLATION_THRESHOLDS + (np.inf,)
ANCHOR_DISTANCE_BINS = (0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, np.inf)
# Tolerance of unit directions of valid crossings
UNIT_TOLERANCE = 1e-8

# Node outcomes of both paths
OUTCOMES = (
    "sky",
    "captured",
    "escaped_without_crossing",
    "time_limit_reached",
    "failed",
    "outside_background",
    "degenerate_pole",
    "missing",
    "unavailable",
    "invalid_direction",
    # A reference crossing flagged ambiguous or grazing, in the conservative
    # analysis only (see `reference_outcomes`): its visibility is uncertain
    "flagged_crossing",
)
SKY, CAPTURED_OUTCOME = 0, 1
FLAGGED_CROSSING = OUTCOMES.index("flagged_crossing")
_OUTCOME = {name: code for code, name in enumerate(OUTCOMES)}
# Outcomes whose visibility is known, and those that are visible
_VISIBILITY_KNOWN = np.isin(
    np.arange(len(OUTCOMES)),
    [
        _OUTCOME["sky"],
        _OUTCOME["captured"],
        _OUTCOME["escaped_without_crossing"],
    ],
)
_VISIBLE = np.isin(
    np.arange(len(OUTCOMES)),
    [_OUTCOME["sky"], _OUTCOME["escaped_without_crossing"]],
)
# Outcomes whose visibility is uncertain (reported apart from the unknown
# visibility of failed or missing rays)
_UNCERTAIN = np.isin(np.arange(len(OUTCOMES)), [FLAGGED_CROSSING])
# Analysis variants: flagged reference crossings excluded (primary) or kept
CONSERVATIVE, INCLUSIVE = "Conservative", "Inclusive"

# `LightBeamStatus` values of the beam tables ('BeamReason')
_BEAM_REASON_DEGENERATE_POLE = 1
_BEAM_REASON_AMBIGUOUS = 3
_BEAM_REASON_GRAZING = 4

# Deterministic controls of `select_controls`
CONTROLS = (
    "smooth",
    "texture-transition",
    "parity-change",
    "shadow-boundary",
    "captured",
    "elongated",
    "masked",
)
# 'mixed' is the shadow-boundary control (a mixed-visibility parent)
CONTROL_ALIASES = {"mixed": "shadow-boundary"}


# ---------------------------------------------------------------------------
# Skies
# ---------------------------------------------------------------------------


def white_sky(directions) -> np.ndarray:
    """Unit linear intensity in three channels, so Ibar_X = f_X."""
    return np.ones((len(directions), 3))


def smooth_sky(directions) -> np.ndarray:
    """Smooth linear RGB I_i(n) = (1 + n^i) / 2."""
    directions = np.asarray(directions, dtype=float)
    return 0.5 * (1.0 + directions)


def checker_sky(directions) -> np.ndarray:
    """Plain checkerboard on the tiles of the production sky texture (same
    orientation and addressing as `RenderBlackHole.sky_colors`), linear
    intensity 1 on tiles with even i_theta + i_phi and 0 otherwise, without
    borders or dashes."""
    from spectre.Visualization.RenderBlackHole import (
        GRID_NUM_PHI,
        GRID_NUM_THETA,
    )

    directions = np.asarray(directions, dtype=float)
    norm = np.linalg.norm(directions, axis=1)
    theta = np.arccos(np.clip(directions[:, 2] / norm, -1.0, 1.0))
    phi = np.arctan2(directions[:, 1], directions[:, 0])
    i_theta = np.clip(
        np.floor(theta / np.pi * GRID_NUM_THETA).astype(int),
        0,
        GRID_NUM_THETA - 1,
    )
    i_phi = np.floor(
        (phi % (2.0 * np.pi)) / (2.0 * np.pi) * GRID_NUM_PHI
    ).astype(int) % (GRID_NUM_PHI)
    value = ((i_theta + i_phi) % 2 == 0).astype(float)
    return np.repeat(value[:, np.newaxis], 3, axis=1)


def texture_sky(directions) -> np.ndarray:
    """The archived production texture (`RenderBlackHole.linear_sky_colors`):
    sRGB tiles with white borders and black dashes, decoded to linear RGB."""
    from spectre.Visualization.RenderBlackHole import linear_sky_colors

    return linear_sky_colors(np.asarray(directions, dtype=float))


SKIES = {
    "white": white_sky,
    "smooth": smooth_sky,
    "checker": checker_sky,
    "texture": texture_sky,
}


def production_sky_resolution() -> float:
    """The sky resolution that `render-black-hole` passes to `render_beams`
    (it only sets the 'unresolved' flags)."""
    from spectre.Visualization.RenderBlackHole import SKY_TEXTURE_RESOLUTION

    return SKY_TEXTURE_RESOLUTION


def render_production(
    beam_set: BeamSet, sky: Callable, quadrature: Tuple[int, int]
) -> BeamImage:
    """`render_beams` with the settings of `render-black-hole` (filter radius,
    condition number and sky resolution) and the given sky."""
    return render_beams(
        beam_set.arrays,
        beam_set.metadata,
        sky=sky,
        num_radial=int(quadrature[0]),
        num_azimuthal=int(quadrature[1]),
        filter_radius=FILTER_RADIUS,
        max_condition_number=MAX_CONDITION_NUMBER,
        sky_resolution=production_sky_resolution(),
    )


# ---------------------------------------------------------------------------
# Identities
# ---------------------------------------------------------------------------


def _reader():
    from spectre.RayTracer import ReadBeams

    return ReadBeams


def ray_key(cache_key: str) -> str:
    """Canonical text of the physical configuration of a reference ray."""
    return cache_key + f"ReferenceSolver={REFERENCE_SOLVER}\n"


def _sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _canonical(table, num_columns: int) -> np.ndarray:
    # Adding +0 turns -0 into +0, so equal values have equal bytes
    return np.ascontiguousarray(
        np.asarray(table, dtype=np.float64).reshape(-1, num_columns) + 0.0,
        dtype="<f8",
    )


def launch_digest(launches, ray_fingerprint: str) -> str:
    """SHA-256 of a launch table (n, 3) and the ray fingerprint."""
    table = _canonical(launches, 3)
    digest = hashlib.sha256(
        f"ReferenceLaunches v1 {len(table)}\n{ray_fingerprint}\n".encode()
    )
    digest.update(table.tobytes())
    return digest.hexdigest()


def unique_launches(launches) -> np.ndarray:
    """Launches (n, 3) sorted by (RayIndex, OffsetRight, OffsetDown) with
    exact duplicates removed (-0 and +0 are the same offset)."""
    table = _canonical(launches, 3)
    if len(table) == 0:
        return table
    order = np.lexsort((table[:, 2], table[:, 1], table[:, 0]))
    table = table[order]
    keep = np.ones(len(table), dtype=bool)
    keep[1:] = np.any(table[1:] != table[:-1], axis=1)
    return np.ascontiguousarray(table[keep])


def _launch_keys(launches) -> List[Tuple[float, float, float]]:
    return [tuple(row) for row in _canonical(launches, 3).tolist()]


def _file_sha256(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as open_file:
        for chunk in iter(lambda: open_file.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _jsonable(value):
    """JSON-compatible copy with NaN and infinities as None."""
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        value = float(value)
        return value if np.isfinite(value) else None
    return value


# ---------------------------------------------------------------------------
# Footprint diagnostics
# ---------------------------------------------------------------------------


def center_rows(rows: Dict[str, np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
    """The pixels with samples and, for each, the row of its sample nearest
    to the pixel center (ties to the lowest SampleId; rows sorted by
    (RayIndex, SampleId) as in `BeamImage.rows`)."""
    order = np.lexsort(
        (
            rows["SampleId"],
            np.sum(rows["PixelOffset"] ** 2, axis=-1),
            rows["RayIndex"],
        )
    )
    pixels, first = np.unique(rows["RayIndex"][order], return_index=True)
    return pixels, order[first]


def central_footprints(image: BeamImage) -> Dict[str, np.ndarray]:
    """Footprint quantities of the central sample of every pixel, as images
    (ny, nx): R sigma_max, sigma_1, sigma_2, signed det J, parity of T and
    whether the central sample is a valid escape with a footprint."""
    ny, nx = image.pixel_solid_angle.shape
    rows = image.rows
    footprints = image.footprints
    radius = image.quadrature[2]
    pixels, center = center_rows(rows)
    valid = (
        (rows["RayStatus"][center] == ESCAPED)
        & rows["BeamValid"][center]
        & np.all(np.isfinite(footprints["SkyMap"][center]), axis=(1, 2))
    )

    def image_of(values, fill=np.nan):
        result = np.full(nx * ny, fill, dtype=np.asarray(values).dtype)
        result[pixels] = values
        return result.reshape(ny, nx)

    singular = footprints["SingularValues"][center]
    det_j = np.linalg.det(footprints["AngularJacobian"][center])
    nan = np.nan
    return {
        "Row": image_of(center.astype(np.int64), -1),
        "Valid": image_of(valid, False),
        "RSigmaMax": image_of(np.where(valid, radius * singular[:, 0], nan)),
        "SigmaMax": image_of(np.where(valid, singular[:, 0], nan)),
        "SigmaMin": image_of(np.where(valid, singular[:, 1], nan)),
        "DetJ": image_of(np.where(valid, det_j, nan)),
        "Parity": image_of(np.where(valid, footprints["Parity"][center], nan)),
    }


def minimal_rotation(source, target) -> Tuple[np.ndarray, str]:
    """The rotation U with U source = target about source x target, and a
    flag: 'ok', 'coincident' (identity) or 'antipodal' (ambiguous, NaN)."""
    source = np.asarray(source, dtype=float)
    target = np.asarray(target, dtype=float)
    axis = np.cross(source, target)
    cosine = float(np.dot(source, target))
    sine = float(np.linalg.norm(axis))
    if sine <= 1e-12 and cosine > 0.0:
        return np.eye(3), "coincident"
    if 1.0 + cosine <= 1e-12:
        return np.full((3, 3), np.nan), "antipodal"
    cross = np.array(
        [
            [0.0, -axis[2], axis[1]],
            [axis[2], 0.0, -axis[0]],
            [-axis[1], axis[0], 0.0],
        ]
    )
    return np.eye(3) + cross + cross @ cross / (1.0 + cosine), "ok"


def transported_footprint_difference(
    n_first, basis_first, map_first, n_second, basis_second, map_second
) -> Tuple[float, str]:
    """Relative difference of the footprint shapes C = T T^T of two samples
    after parallel transport into the tangent basis of the first.

    U is the minimal rotation taking n_second to n_first (along the shorter
    great circle), P[a, b] = e_first,a . U e_second,b and C2' = P C2 P^T.
    Returns norm_F(C1 - C2') / max(norm_F(C1), norm_F(C2')) and a flag:
    'ok', 'coincident' (identity rotation, basis conversion only), 'missing'
    (a map or direction isn't finite), 'antipodal' (ambiguous transport) or
    'zero_denominator'. C loses the sign of det T: compare parities apart.
    """
    arrays = [n_first, basis_first, map_first, n_second, basis_second]
    arrays.append(map_second)
    if not all(np.all(np.isfinite(np.asarray(a, dtype=float))) for a in arrays):
        return np.nan, "missing"
    rotation, flag = minimal_rotation(n_second, n_first)
    if flag == "antipodal":
        return np.nan, flag
    basis_first = np.asarray(basis_first, dtype=float)
    basis_second = np.asarray(basis_second, dtype=float)
    transport = basis_first @ rotation @ basis_second.T
    first = np.asarray(map_first, dtype=float)
    second = np.asarray(map_second, dtype=float)
    shape_first = first @ first.T
    shape_second = transport @ second @ second.T @ transport.T
    denominator = max(np.linalg.norm(shape_first), np.linalg.norm(shape_second))
    if not denominator > 0.0:
        return np.nan, "zero_denominator"
    return float(np.linalg.norm(shape_first - shape_second) / denominator), flag


def neighbor_footprint_differences(image: BeamImage, ray_indices) -> List[Dict]:
    """`transported_footprint_difference` between the central footprint of
    each pixel and those of its right, left, down and up neighbors."""
    ny, nx = image.pixel_solid_angle.shape
    centers = central_footprints(image)
    footprints = image.footprints
    rows = image.rows
    result = []
    for ray in np.asarray(ray_indices, dtype=np.int64):
        x, y = int(ray % nx), int(ray // nx)
        row = int(centers["Row"][y, x])
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            x2, y2 = x + dx, y + dy
            if not (0 <= x2 < nx and 0 <= y2 < ny):
                continue
            row2 = int(centers["Row"][y2, x2])
            entry = {
                "RayIndex": int(ray),
                "Neighbor": [x2, y2],
                "Parity": [
                    float(centers["Parity"][y, x]),
                    float(centers["Parity"][y2, x2]),
                ],
            }
            if (
                row < 0
                or row2 < 0
                or not centers["Valid"][y, x]
                or not centers["Valid"][y2, x2]
            ):
                entry.update(Difference=np.nan, Flag="missing")
            else:
                value, flag = transported_footprint_difference(
                    rows["SkyDirection"][row],
                    footprints["Basis"][row],
                    footprints["SkyMap"][row],
                    rows["SkyDirection"][row2],
                    footprints["Basis"][row2],
                    footprints["SkyMap"][row2],
                )
                entry.update(Difference=value, Flag=flag)
            entry["ParityChange"] = bool(
                np.isfinite(entry["Parity"][0])
                and np.isfinite(entry["Parity"][1])
                and entry["Parity"][0] != entry["Parity"][1]
            )
            result.append(entry)
    return result


def extrapolation_statistics(
    diagnostics, thresholds: Sequence[float] = EXTRAPOLATION_THRESHOLDS
) -> Dict[str, np.ndarray]:
    """Per parent: the maximum D_q over the reconstructed sky nodes (NaN if
    there are none) and, for each threshold t, the weight fraction
    sum(w_q for reconstructed sky nodes with D_q > t) / W (strictly
    greater)."""
    weights = diagnostics.weights
    total = np.sum(weights)
    escaped = diagnostics.node_class == SAMPLE_CLASSES.index("escaped")
    extent = np.where(escaped, diagnostics.extent, -np.inf)
    maximum = np.max(extent, axis=1) if extent.shape[1] else np.zeros(0)
    maximum = np.where(np.any(escaped, axis=1), maximum, np.nan)
    fractions = np.stack(
        [
            np.sum(np.where(escaped & (extent > t), weights, 0.0), axis=1)
            / total
            for t in thresholds
        ],
        axis=1,
    ).reshape(len(extent), len(thresholds))
    return {"MaxExtent": maximum, "ExceedanceFractions": fractions}


# ---------------------------------------------------------------------------
# Population statistics, archived images and selections (offline)
# ---------------------------------------------------------------------------


def frame_statistics(beam_set: BeamSet) -> Dict:
    """Counts of rows, parents and parents with nine samples."""
    ray_index = np.asarray(beam_set.arrays["RayIndex"]).astype(np.int64)
    _, counts = np.unique(ray_index, return_counts=True)
    return {
        "Rows": int(len(ray_index)),
        "Parents": int(len(counts)),
        "NineSampleParents": int(np.sum(counts == 9)),
        "Batches": list(beam_set.batches),
    }


def population_extrapolation(
    image: BeamImage,
    threshold: float = 2.0 * np.pi,
    weight_fraction: float = 0.1,
    block_size: int = 1024,
) -> Dict:
    """Extrapolation statistics of all unmasked pixels of an image, computed
    in blocks: the parents with any reconstructed sky node with D_q above
    'threshold', and those with strictly more than 'weight_fraction' of the
    total Gaussian weight above it. Also returns per-pixel images of the
    maximum D_q and the fraction above the threshold."""
    ny, nx = image.pixel_solid_angle.shape
    masked = image.masks["masked"].reshape(-1)
    maximum = np.full(nx * ny, np.nan)
    fraction = np.full(nx * ny, np.nan)
    for start in range(0, nx * ny, block_size):
        block = np.arange(start, min(start + block_size, nx * ny))
        diagnostics = beam_node_diagnostics(image, block)
        stats = extrapolation_statistics(diagnostics, (threshold,))
        maximum[block] = stats["MaxExtent"]
        fraction[block] = stats["ExceedanceFractions"][:, 0]
    unmasked = ~masked
    above = unmasked & (np.nan_to_num(maximum, nan=-np.inf) > threshold)
    heavy = unmasked & (np.nan_to_num(fraction, nan=0.0) > weight_fraction)
    return {
        "Threshold": float(threshold),
        "WeightFraction": float(weight_fraction),
        "Masked": int(np.sum(masked)),
        "Unmasked": int(np.sum(unmasked)),
        "AnyAboveThreshold": int(np.sum(above)),
        "WeightAboveFraction": int(np.sum(heavy)),
        "HeavyParents": np.nonzero(heavy)[0],
        "MaxExtent": maximum.reshape(ny, nx),
        "FractionAbove": fraction.reshape(ny, nx),
    }


def compare_archived_image(image: BeamImage, npz_path: str) -> Dict:
    """Compare a replayed image with an archived '<prefix>_linear.npz' of
    `render-black-hole`: the number of differing pixels of each mask, and the
    maximum absolute and relative differences of the linear flux and solid
    angle where both are finite."""
    archived = np.load(npz_path)
    result = {"File": os.path.abspath(npz_path), "MaskDifferences": {}}
    for name, mask in image.masks.items():
        key = f"mask_{name}"
        if key in archived:
            result["MaskDifferences"][name] = int(np.sum(archived[key] != mask))
    for name, values in (
        ("linear", image.linear),
        ("pixel_solid_angle", image.pixel_solid_angle),
    ):
        if name not in archived:
            continue
        old = np.asarray(archived[name], dtype=float)
        if old.shape != values.shape:
            result[name] = {"ShapeMismatch": [old.shape, values.shape]}
            continue
        both = np.isfinite(old) & np.isfinite(values)
        difference = np.abs(old - values)[both]
        scale = np.abs(old)[both]
        result[name] = {
            "NaNPatternDifferences": int(
                np.sum(np.isfinite(old) != np.isfinite(values))
            ),
            "MaxAbsDifference": float(np.max(difference, initial=0.0)),
            "MaxRelDifference": float(
                np.max(
                    np.divide(
                        difference,
                        scale,
                        out=np.zeros_like(difference),
                        where=scale > 0,
                    ),
                    initial=0.0,
                )
            ),
        }
    return result


def _edge_parents(ray_indices, resolution, filter_radius) -> np.ndarray:
    """Parents whose filter disk reaches beyond the image (launches outside
    [-1/2, N - 1/2] in pixel index)."""
    nx, ny = resolution
    ray_indices = np.asarray(ray_indices, dtype=np.int64)
    x = ray_indices % nx
    y = ray_indices // nx
    return (
        (x - filter_radius < -0.5)
        | (x + filter_radius > nx - 0.5)
        | (y - filter_radius < -0.5)
        | (y + filter_radius > ny - 0.5)
    )


@dataclass
class Selection:
    """Selected parents with their labels, and the selection record."""

    labels: Dict[int, List[str]] = field(default_factory=dict)
    criteria: List[Dict] = field(default_factory=list)

    def add(self, ray_index: int, label: str):
        labels = self.labels.setdefault(int(ray_index), [])
        if label not in labels:
            labels.append(label)

    @property
    def parents(self) -> np.ndarray:
        return np.asarray(sorted(self.labels), dtype=np.int64)


def select_controls(
    image: BeamImage,
    names: Iterable[str],
    texture: Optional[Callable] = None,
    elongated_max_extent: float = 0.05,
) -> List[Dict]:
    """Deterministic control parents, chosen away from the image edges.

    - smooth: escaped pixel farthest from any non-escaped pixel, then the
      smallest maximum D_q, then the lowest RayIndex.
    - texture-transition: escaped pixel with maximum D_q below 0.1 rad whose
      linear texture varies most over its nodes (weighted variance).
    - parity-change: escaped pixel whose central det J has the opposite sign
      of a neighbor's, with the smallest maximum D_q.
    - shadow-boundary (alias 'mixed'): mixed pixel whose captured weight
      fraction is closest to 1/2.
    - captured: fully captured pixel farthest from any non-captured pixel.
    - elongated: escaped pixel with R sigma_max <= 'elongated_max_extent' rad
      and the largest sigma_max / sigma_min of its central footprint.
    - masked: the masked pixel with the lowest RayIndex (kept apart from the
      primary comparison).

    Ties go to the lowest RayIndex. Returns a list of {Control, RayIndex, X,
    Y, Criterion, Score}; a control without candidates has RayIndex None.
    """
    ny, nx = image.pixel_solid_angle.shape
    radius = image.quadrature[2]
    all_pixels = np.arange(nx * ny)
    interior = ~_edge_parents(all_pixels, (nx, ny), radius)
    masks = {name: mask.reshape(-1) for name, mask in image.masks.items()}
    population = population_extrapolation(image, threshold=0.1)
    max_extent = population["MaxExtent"].reshape(-1)
    centers = central_footprints(image)
    x_all = all_pixels % nx
    y_all = all_pixels // nx

    def distance_to(candidates, others):
        if not np.any(others):
            return np.full(int(np.sum(candidates)), np.inf)
        ox, oy = x_all[others], y_all[others]
        cx, cy = x_all[candidates], y_all[candidates]
        result = np.empty(len(cx))
        for start in range(0, len(cx), 512):
            block = slice(start, start + 512)
            result[block] = np.min(
                (cx[block, None] - ox[None]) ** 2
                + (cy[block, None] - oy[None]) ** 2,
                axis=1,
            )
        return np.sqrt(result)

    def best(candidates, *keys):
        """Lowest lexicographic (keys..., RayIndex) among the candidates."""
        indices = np.nonzero(candidates)[0]
        if len(indices) == 0:
            return None
        # np.lexsort sorts by its last key first
        order = np.lexsort(
            (indices,) + tuple(np.asarray(k) for k in reversed(keys))
        )
        return int(indices[order[0]])

    escaped = masks["escaped"] & interior
    chosen = []
    for requested in names:
        name = CONTROL_ALIASES.get(requested, requested)
        if name not in CONTROLS:
            raise ValueError(
                f"Unknown control '{requested}', use one of {CONTROLS}."
            )
        pixel, criterion, score = None, "", None
        if name == "smooth":
            distance = np.full(nx * ny, -np.inf)
            distance[escaped] = distance_to(escaped, ~masks["escaped"])
            extent = np.nan_to_num(max_extent, nan=np.inf)
            pixel = best(escaped, -distance[escaped], extent[escaped])
            criterion = (
                "escaped, farthest from non-escaped pixels, then smallest"
                " max D_q"
            )
            score = None if pixel is None else float(distance[pixel])
        elif name == "texture-transition":
            texture = texture or texture_sky
            candidates = escaped & (np.nan_to_num(max_extent, nan=np.inf) < 0.1)
            indices = np.nonzero(candidates)[0]
            variance = np.full(nx * ny, -np.inf)
            for start in range(0, len(indices), 1024):
                block = indices[start : start + 1024]
                diagnostics = beam_node_diagnostics(image, block)
                weights = diagnostics.weights / np.sum(diagnostics.weights)
                colors = texture(diagnostics.direction.reshape(-1, 3)).reshape(
                    len(block), len(weights), -1
                )
                mean = np.einsum("q,pqc->pc", weights, colors)
                variance[block] = np.einsum(
                    "q,pqc->p", weights, (colors - mean[:, None]) ** 2
                )
            pixel = best(candidates, -variance[candidates])
            criterion = (
                "escaped, max D_q < 0.1 rad, largest weighted variance of the"
                " linear texture over the nodes"
            )
            score = None if pixel is None else float(variance[pixel])
        elif name == "parity-change":
            parity = centers["Parity"]
            change = np.zeros((ny, nx), dtype=bool)
            for axis in (0, 1):
                differs = np.isfinite(np.diff(parity, axis=axis)) & (
                    np.diff(parity, axis=axis) != 0.0
                )
                if axis == 0:
                    change[:-1] |= differs
                    change[1:] |= differs
                else:
                    change[:, :-1] |= differs
                    change[:, 1:] |= differs
            candidates = escaped & change.reshape(-1)
            extent = np.nan_to_num(max_extent, nan=np.inf)
            pixel = best(candidates, extent[candidates])
            criterion = (
                "escaped, central det J sign differs from a neighbor's,"
                " smallest max D_q"
            )
            score = None if pixel is None else float(max_extent[pixel])
        elif name == "shadow-boundary":
            candidates = masks["mixed"] & interior
            indices = np.nonzero(candidates)[0]
            balance = np.full(nx * ny, np.inf)
            if len(indices) > 0:
                diagnostics = beam_node_diagnostics(image, indices)
                captured = diagnostics.node_class == SAMPLE_CLASSES.index(
                    "captured"
                )
                fraction = np.sum(
                    np.where(captured, diagnostics.weights, 0.0), axis=1
                ) / np.sum(diagnostics.weights)
                balance[indices] = np.abs(fraction - 0.5)
            pixel = best(candidates, balance[candidates])
            criterion = "mixed, captured weight fraction closest to 1/2"
            score = None if pixel is None else float(balance[pixel])
        elif name == "captured":
            candidates = masks["captured"] & interior
            distance = np.full(nx * ny, -np.inf)
            distance[candidates] = distance_to(candidates, ~masks["captured"])
            pixel = best(candidates, -distance[candidates])
            criterion = "fully captured, farthest from non-captured pixels"
            score = None if pixel is None else float(distance[pixel])
        elif name == "elongated":
            extent = centers["RSigmaMax"].reshape(-1)
            ratio = (centers["SigmaMax"] / centers["SigmaMin"]).reshape(-1)
            candidates = (
                escaped
                & np.isfinite(ratio)
                & (np.nan_to_num(extent, nan=np.inf) <= elongated_max_extent)
            )
            pixel = best(candidates, -ratio[candidates])
            criterion = (
                f"escaped, R sigma_max <= {elongated_max_extent:g} rad,"
                " largest sigma_max / sigma_min"
            )
            score = None if pixel is None else float(ratio[pixel])
        elif name == "masked":
            candidates = masks["masked"]
            pixel = best(candidates)
            criterion = "masked, lowest RayIndex (reported apart)"
        chosen.append(
            {
                "Control": name,
                "RayIndex": pixel,
                "X": None if pixel is None else int(pixel % nx),
                "Y": None if pixel is None else int(pixel // nx),
                "Criterion": criterion,
                "Score": score,
            }
        )
    return chosen


def normalized_pixel(
    position: Sequence[float], resolution: Sequence[int]
) -> Dict:
    """The pixel containing a normalized image position (u, v) in [0, 1)
    (right, down; the pixel centers are at ((i + 1/2) / N)), and the pointing
    difference between the pixel center and the position, in output pixels
    and normalized units."""
    nx, ny = (int(n) for n in resolution)
    u, v = (float(p) for p in position)
    if not (0.0 <= u < 1.0 and 0.0 <= v < 1.0):
        raise ValueError(
            f"Normalized positions must be in [0, 1), got ({u}, {v})."
        )
    x = min(int(np.floor(u * nx)), nx - 1)
    y = min(int(np.floor(v * ny)), ny - 1)
    offset = ((x + 0.5) - u * nx, (y + 0.5) - v * ny)
    return {
        "Requested": [u, v],
        "Pixel": [x, y],
        "RayIndex": x + nx * y,
        "PointingOffsetPixels": list(offset),
        "PointingOffsetNormalized": [offset[0] / nx, offset[1] / ny],
    }


# ---------------------------------------------------------------------------
# Requests (plan)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ValidationRequest:
    """Selected parents, their quadrature nodes and anchors, and the unique
    ray launches (see the module documentation for the file format)."""

    cache_key: str
    fingerprint: str
    metadata: Dict
    frame: int
    resolution: Tuple[int, int]
    filter_radius: float
    quadratures: Tuple[Tuple[int, int], ...]
    parents: np.ndarray
    labels: Tuple[Tuple[str, ...], ...]
    launches: np.ndarray
    nodes: np.ndarray
    anchors: np.ndarray
    selection: Dict
    provenance: Dict
    chunk_size: int = DEFAULT_CHUNK_SIZE

    @property
    def ray_key(self) -> str:
        return ray_key(self.cache_key)

    @property
    def ray_fingerprint(self) -> str:
        return _sha256(self.ray_key)

    @property
    def launch_digest(self) -> str:
        return launch_digest(self.launches, self.ray_fingerprint)

    @property
    def num_chunks(self) -> int:
        return -(-len(self.launches) // self.chunk_size)

    def chunk(self, index: int) -> np.ndarray:
        return self.launches[
            index * self.chunk_size : (index + 1) * self.chunk_size
        ]

    @property
    def request_digest(self) -> str:
        digest = hashlib.sha256(
            (
                f"BeamValidationRequest v{REQUEST_VERSION}\n"
                f"Frame={self.frame}\n"
                f"Resolution={self.resolution[0]}x{self.resolution[1]}\n"
                f"FilterRadius={format(self.filter_radius, '.17g')}\n"
                f"ChunkSize={self.chunk_size}\n"
                f"RayFingerprint={self.ray_fingerprint}\n"
                f"Selection={json.dumps(self.selection, sort_keys=True)}\n"
                f"Provenance={json.dumps(self.provenance, sort_keys=True)}\n"
            ).encode()
        )
        for name, table, width in (
            ("Quadratures", self.quadratures, 2),
            ("Parents", self.parents, 1),
            ("Launches", self.launches, 3),
            ("Nodes", self.nodes, len(NODE_COLUMNS)),
            ("Anchors", self.anchors, len(ANCHOR_COLUMNS)),
        ):
            canonical = _canonical(table, width)
            digest.update(f"{name} {canonical.shape}\n".encode())
            digest.update(canonical.tobytes())
        return digest.hexdigest()

    def node_table(self, quadrature_index: int) -> np.ndarray:
        """Node rows of one quadrature, sorted by (RayIndex, NodeIndex)."""
        rows = self.nodes[self.nodes[:, 1] == quadrature_index]
        return rows[np.lexsort((rows[:, 2], rows[:, 0]))]


def beam_provenance(beam_set: BeamSet) -> Dict:
    """Files (with SHA-256), batches and the identity digest of a beam set."""
    return {
        "Files": [
            {
                "Path": provenance.path,
                "Sha256": _file_sha256(provenance.path),
                "Batch": provenance.batch,
                "Rank": provenance.rank,
                "NumRows": provenance.num_rows,
            }
            for provenance in beam_set.provenance
        ],
        "Batches": list(beam_set.batches),
        "NumRows": beam_set.num_rows,
        "IdentityDigest": identity_digest(identity_table(beam_set.arrays)),
    }


def _metadata_json(metadata: Dict) -> Dict:
    return {
        key: value if isinstance(value, str) else float(value)
        for key, value in metadata.items()
        if not isinstance(value, (list, tuple, np.ndarray))
    }


def build_request(
    beam_set: BeamSet,
    selection: Selection,
    quadratures: Sequence[Tuple[int, int]] = ((NUM_RADIAL, NUM_AZIMUTHAL),),
    anchors: bool = True,
    chunk_size: int = DEFAULT_CHUNK_SIZE,
    filter_radius: float = FILTER_RADIUS,
) -> ValidationRequest:
    """The request of a selection: for each quadrature, the exact production
    nodes p_q and weights w_q of each parent, and, with 'anchors', the saved
    samples of each parent as extra launches (a numerical control that
    compares the beams' central rays with ordinary rays at the same launch).
    Launches are deduplicated by exact (RayIndex, offset) bits."""
    reader = _reader()
    metadata = beam_set.metadata
    nx, ny = check_beam_metadata(metadata)
    cache_key = reader.cache_key(metadata)
    fingerprint = reader.fingerprint(metadata)
    if fingerprint is None:
        raise ValueError(
            "The beams aren't reusable (CacheReusable 0: the background isn't"
            " identified specifically), so reference rays can't be matched"
            " to them. Trace the beams with a 'background_id' that names the"
            " dataset and its version."
        )
    if chunk_size < 1:
        raise ValueError(f"The chunk size must be positive, got {chunk_size}.")
    parents = selection.parents
    if np.any((parents < 0) | (parents >= nx * ny)):
        raise ValueError(
            f"Selected parents {parents[(parents < 0) | (parents >= nx * ny)]}"
            f" are outside the {nx} x {ny} image."
        )
    quadratures = tuple((int(nr), int(nphi)) for nr, nphi in quadratures)
    if len(set(quadratures)) != len(quadratures):
        raise ValueError(f"The quadratures {quadratures} repeat.")
    node_rows, launch_rows = [], []
    for index, (num_radial, num_azimuthal) in enumerate(quadratures):
        nodes, weights = quadrature_nodes(
            num_radial, num_azimuthal, filter_radius
        )
        for parent in parents:
            for node, (offset, weight) in enumerate(zip(nodes, weights)):
                node_rows.append(
                    [parent, index, node, offset[0], offset[1], weight, -1]
                )
    anchor_rows = []
    if anchors and len(parents) > 0:
        ray_index = np.asarray(beam_set.arrays["RayIndex"]).astype(np.int64)
        own = np.isin(ray_index, parents)
        for row in np.nonzero(own)[0]:
            offset = beam_set.arrays["PixelOffset"][row]
            anchor_rows.append(
                [
                    ray_index[row],
                    int(beam_set.arrays["SampleId"][row]),
                    offset[0],
                    offset[1],
                    -1,
                ]
            )
    node_table = np.asarray(node_rows, dtype=np.float64).reshape(
        -1, len(NODE_COLUMNS)
    )
    anchor_table = np.asarray(anchor_rows, dtype=np.float64).reshape(
        -1, len(ANCHOR_COLUMNS)
    )
    launch_rows = np.concatenate(
        [node_table[:, [0, 3, 4]], anchor_table[:, [0, 2, 3]]]
    )
    launches = unique_launches(launch_rows)
    index = {key: row for row, key in enumerate(_launch_keys(launches))}
    node_table[:, 6] = [
        index[key] for key in _launch_keys(node_table[:, [0, 3, 4]])
    ]
    anchor_table[:, 4] = [
        index[key] for key in _launch_keys(anchor_table[:, [0, 2, 3]])
    ]
    labels = tuple(tuple(selection.labels[int(p)]) for p in parents)
    edge = _edge_parents(parents, (nx, ny), filter_radius)
    record = {
        "Criteria": selection.criteria,
        "Parents": [
            {
                "RayIndex": int(parent),
                "X": int(parent % nx),
                "Y": int(parent // nx),
                "Labels": list(label),
                "Edge": bool(is_edge),
            }
            for parent, label, is_edge in zip(parents, labels, edge)
        ],
    }
    return ValidationRequest(
        cache_key=cache_key,
        fingerprint=fingerprint,
        metadata=_metadata_json(metadata),
        frame=beam_set.frame,
        resolution=(nx, ny),
        filter_radius=float(filter_radius),
        quadratures=quadratures,
        parents=parents,
        labels=labels,
        launches=launches,
        nodes=node_table,
        anchors=anchor_table,
        selection=_jsonable(record),
        provenance=_jsonable(beam_provenance(beam_set)),
        chunk_size=int(chunk_size),
    )


def write_request(request: ValidationRequest, file_name: str):
    """Write a request file. Raises `ValueError` if the file exists."""
    if os.path.exists(file_name):
        raise ValueError(f"The request file '{file_name}' already exists.")
    string = h5py.string_dtype("utf-8")
    with h5py.File(file_name, "w-") as h5file:
        group = h5file.create_group(REQUEST_GROUP)
        for name, value in (
            ("Schema", REQUEST_SCHEMA),
            ("CacheKey", request.cache_key),
            ("Fingerprint", request.fingerprint),
            ("RayKey", request.ray_key),
            ("RayFingerprint", request.ray_fingerprint),
            ("MetadataJson", json.dumps(request.metadata, sort_keys=True)),
            ("SelectionJson", json.dumps(request.selection, sort_keys=True)),
            ("ProvenanceJson", json.dumps(request.provenance, sort_keys=True)),
            ("LaunchDigest", request.launch_digest),
            ("RequestDigest", request.request_digest),
        ):
            group.attrs.create(name, data=value, dtype=string)
        for name, value in (
            ("Version", REQUEST_VERSION),
            ("Frame", request.frame),
            ("ResolutionRight", request.resolution[0]),
            ("ResolutionDown", request.resolution[1]),
            ("FilterRadius", request.filter_radius),
            ("ChunkSize", request.chunk_size),
        ):
            group.attrs.create(name, data=float(value), dtype=np.float64)
        for name, table, columns in (
            (
                "Quadratures",
                np.asarray(request.quadratures),
                ("NumRadial", "NumAzimuthal"),
            ),
            ("Parents", request.parents, ("RayIndex",)),
            ("Launches", request.launches, LAUNCH_COLUMNS),
            ("Nodes", request.nodes, NODE_COLUMNS),
            ("Anchors", request.anchors, ANCHOR_COLUMNS),
        ):
            dataset = group.create_dataset(
                name,
                data=_canonical(table, len(columns)).reshape(
                    (-1,) if len(columns) == 1 else (-1, len(columns))
                ),
            )
            dataset.attrs.create(
                "Columns", data=",".join(columns), dtype=string
            )


def _decode(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.ndarray) and value.shape == ():
        value = value[()]
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.number):
        return float(value)
    return value


def read_request(file_name: str) -> ValidationRequest:
    """Read a request file and check that it wasn't modified (schema,
    version, metadata against the cache key, fingerprints and digests)."""
    with h5py.File(file_name, "r") as h5file:
        if REQUEST_GROUP not in h5file:
            raise ValueError(f"'{file_name}' is not a beam validation request.")
        group = h5file[REQUEST_GROUP]
        attrs = {key: _decode(value) for key, value in group.attrs.items()}
        tables = {
            name: np.asarray(group[name][()], dtype=np.float64)
            for name in (
                "Quadratures",
                "Parents",
                "Launches",
                "Nodes",
                "Anchors",
            )
        }
    if (
        attrs.get("Schema") != REQUEST_SCHEMA
        or attrs.get("Version") != REQUEST_VERSION
    ):
        raise ValueError(
            f"'{file_name}' is not a beam validation request of version"
            f" {REQUEST_VERSION}."
        )
    metadata = json.loads(attrs["MetadataJson"])
    selection = json.loads(attrs["SelectionJson"])
    labels = {
        entry["RayIndex"]: tuple(entry["Labels"])
        for entry in selection["Parents"]
    }
    parents = tables["Parents"].astype(np.int64).reshape(-1)
    request = ValidationRequest(
        cache_key=attrs["CacheKey"],
        fingerprint=attrs["Fingerprint"],
        metadata=metadata,
        frame=int(attrs["Frame"]),
        resolution=(
            int(attrs["ResolutionRight"]),
            int(attrs["ResolutionDown"]),
        ),
        filter_radius=float(attrs["FilterRadius"]),
        quadratures=tuple(
            (int(row[0]), int(row[1]))
            for row in tables["Quadratures"].reshape(-1, 2)
        ),
        parents=parents,
        labels=tuple(labels.get(int(p), ()) for p in parents),
        launches=tables["Launches"].reshape(-1, 3),
        nodes=tables["Nodes"].reshape(-1, len(NODE_COLUMNS)),
        anchors=tables["Anchors"].reshape(-1, len(ANCHOR_COLUMNS)),
        selection=selection,
        provenance=json.loads(attrs["ProvenanceJson"]),
        chunk_size=int(attrs["ChunkSize"]),
    )
    reader = _reader()
    problems = []
    if reader.cache_key(metadata) != request.cache_key:
        problems.append("the metadata don't reproduce the cache key")
    if _sha256(request.cache_key) != request.fingerprint:
        problems.append("the fingerprint doesn't match the cache key")
    if attrs["RayKey"] != request.ray_key:
        problems.append("the ray key doesn't match the cache key")
    if attrs["RayFingerprint"] != request.ray_fingerprint:
        problems.append("the ray fingerprint doesn't match the ray key")
    if attrs["LaunchDigest"] != request.launch_digest:
        problems.append("the launches don't match their digest")
    if attrs["RequestDigest"] != request.request_digest:
        problems.append("the request doesn't match its digest")
    if not np.array_equal(unique_launches(request.launches), request.launches):
        problems.append("the launches aren't unique and sorted")
    if problems:
        raise ValueError(
            f"The request file '{file_name}' was modified: "
            + "; ".join(problems)
            + ". Make a new plan."
        )
    return request


def summarize_request(
    request: ValidationRequest, num_cached: Optional[int] = None
) -> List[str]:
    """Lines of the cost summary of a request."""
    nx, _ = request.resolution
    num_nodes = len(request.nodes)
    lines = [
        f"Selected parents: {len(request.parents)}",
    ]
    for parent, labels in zip(request.parents, request.labels):
        lines.append(
            f"  ({int(parent % nx)}, {int(parent // nx)}) RayIndex"
            f" {int(parent)}: {', '.join(labels)}"
        )
    for index, (nr, nphi) in enumerate(request.quadratures):
        count = int(np.sum(request.nodes[:, 1] == index))
        lines.append(f"Quadrature {nr} x {nphi}: {count} requested nodes")
    lines += [
        f"Node rows: {num_nodes}, anchor rows: {len(request.anchors)}",
        (
            f"Unique launches: {len(request.launches)} in {request.num_chunks}"
            f" chunks of {request.chunk_size}"
        ),
    ]
    if num_cached is not None:
        lines.append(
            f"Cache hits: {num_cached}, missing launches (to integrate):"
            f" {len(request.launches) - num_cached}"
        )
    lines.append(f"Ray fingerprint: {request.ray_fingerprint}")
    lines.append(f"Request digest: {request.request_digest}")
    escape = float(request.metadata.get("EscapeRadius", np.nan))
    target = float(request.metadata.get("TargetRadius", np.nan))
    if np.isfinite(escape) and escape <= target:
        lines.append(
            f"WARNING: the escape radius {escape:g} is at or inside the"
            f" target radius {target:g}: rays can stop as escaped before the"
            " target crossing (premature termination). The matched"
            " configuration is kept; such nodes are reported as"
            " 'escaped_without_crossing'."
        )
    return lines


# ---------------------------------------------------------------------------
# Reference results
# ---------------------------------------------------------------------------


def result_digest(arrays: Dict[str, np.ndarray]) -> str:
    """SHA-256 of the launches and result arrays of a chunk."""
    digest = hashlib.sha256(f"ReferenceRayResults v{RESULT_VERSION}\n".encode())
    digest.update(_canonical(arrays["Launches"], 3).tobytes())
    for name in sorted(RESULT_ARRAYS) + ["Reused"]:
        values = np.ascontiguousarray(np.asarray(arrays[name]))
        if values.dtype.kind == "f":
            values = np.ascontiguousarray(values.astype("<f8") + 0.0)
        else:
            values = np.ascontiguousarray(values.astype("<i8"))
        digest.update(f"{name} {values.shape}\n".encode())
        digest.update(values.tobytes())
    return digest.hexdigest()


def chunk_path(prefix: str, index: int, partial: bool = False) -> str:
    return f"{prefix}_reference_chunk{index:05d}" + (
        ".partial.h5" if partial else ".h5"
    )


def write_reference_chunk(
    path: str,
    ray_key_text: str,
    chunk_index: int,
    arrays: Dict[str, np.ndarray],
    elapsed: float = 0.0,
):
    """Write the results of one chunk (see the module documentation)."""
    fingerprint = _sha256(ray_key_text)
    string = h5py.string_dtype("utf-8")
    with h5py.File(path, "w-") as h5file:
        group = h5file.create_group(RESULT_GROUP)
        for name, value in (
            ("Schema", RESULT_SCHEMA),
            ("RayKey", ray_key_text),
            ("RayFingerprint", fingerprint),
            ("LaunchDigest", launch_digest(arrays["Launches"], fingerprint)),
            ("ResultDigest", result_digest(arrays)),
        ):
            group.attrs.create(name, data=value, dtype=string)
        reused = np.asarray(arrays["Reused"], dtype=bool)
        for name, value in (
            ("Version", RESULT_VERSION),
            ("ChunkIndex", chunk_index),
            ("NumRows", len(reused)),
            ("NumIntegrated", int(np.sum(~reused))),
            ("NumReused", int(np.sum(reused))),
            ("ElapsedSeconds", elapsed),
        ):
            group.attrs.create(name, data=float(value), dtype=np.float64)
        group.create_dataset("Launches", data=_canonical(arrays["Launches"], 3))
        group.create_dataset("Reused", data=reused)
        for name, (shape, dtype) in RESULT_ARRAYS.items():
            group.create_dataset(
                name,
                data=np.asarray(arrays[name], dtype=dtype).reshape(
                    (len(reused),) + shape
                ),
            )


def read_reference_chunk(path: str) -> Tuple[Dict, Dict[str, np.ndarray]]:
    """Read and validate one result file: schema, fingerprint of the ray key,
    launch and result digests, shapes, and unit directions of crossings.
    Returns (attributes, arrays)."""
    with h5py.File(path, "r") as h5file:
        if RESULT_GROUP not in h5file:
            raise ValueError(f"'{path}' holds no reference rays.")
        group = h5file[RESULT_GROUP]
        attrs = {key: _decode(value) for key, value in group.attrs.items()}
        arrays = {name: group[name][()] for name in group}
    if (
        attrs.get("Schema") != RESULT_SCHEMA
        or attrs.get("Version") != RESULT_VERSION
    ):
        raise ValueError(f"'{path}' is not a reference ray file of version 1.")
    problems = []
    if _sha256(attrs["RayKey"]) != attrs["RayFingerprint"]:
        problems.append("the ray fingerprint doesn't match the ray key")
    num_rows = int(attrs["NumRows"])
    for name, (shape, _) in dict(
        RESULT_ARRAYS, Launches=((3,), None), Reused=((), None)
    ).items():
        if name not in arrays or arrays[name].shape != (num_rows,) + shape:
            problems.append(f"'{name}' is missing or has the wrong shape")
    if not problems:
        if (
            launch_digest(arrays["Launches"], attrs["RayFingerprint"])
            != attrs["LaunchDigest"]
        ):
            problems.append("the launches don't match their digest")
        if result_digest(arrays) != attrs["ResultDigest"]:
            problems.append("the results don't match their digest")
        crossed = np.asarray(arrays["Crossed"], dtype=bool)
        norms = np.linalg.norm(arrays["SkyDirection"][crossed], axis=-1)
        if np.any(np.abs(norms - 1.0) > UNIT_TOLERANCE):
            problems.append("a crossing has a non-unit source direction")
    if problems:
        raise ValueError(
            f"The reference ray file '{path}' is invalid: "
            + "; ".join(problems)
            + "."
        )
    return attrs, arrays


@dataclass
class ReferenceLookup:
    """Reference results keyed by launch, for one ray fingerprint."""

    ray_fingerprint: str
    rows: Dict[Tuple[float, float, float], Tuple[int, int]] = field(
        default_factory=dict
    )
    tables: List[Dict[str, np.ndarray]] = field(default_factory=list)
    files: List[str] = field(default_factory=list)
    num_duplicates: int = 0
    num_other_fingerprint: int = 0

    def get(self, launches) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
        """Whether each launch is known, and the result arrays (NaN, False or
        -1 where unknown)."""
        keys = _launch_keys(launches)
        found = np.zeros(len(keys), dtype=bool)
        fills = {np.float64: np.nan, np.int32: -1, np.bool_: False}
        result = {
            name: np.full((len(keys),) + shape, fills[dtype], dtype=dtype)
            for name, (shape, dtype) in RESULT_ARRAYS.items()
        }
        for index, key in enumerate(keys):
            location = self.rows.get(key)
            if location is None:
                continue
            found[index] = True
            table, row = self.tables[location[0]], location[1]
            for name in RESULT_ARRAYS:
                result[name][index] = table[name][row]
        return found, result


def _same_result(lhs, row_lhs, rhs, row_rhs) -> bool:
    for name in RESULT_ARRAYS:
        a = np.asarray(lhs[name][row_lhs])
        b = np.asarray(rhs[name][row_rhs])
        if not np.array_equal(a, b, equal_nan=a.dtype.kind == "f"):
            return False
    return True


def read_reference_files(
    paths: Iterable[str], ray_fingerprint: str, strict: bool = True
) -> ReferenceLookup:
    """Collect reference results from files and output prefixes (all
    '<prefix>_reference_chunk*.h5'). Results of another ray fingerprint are
    skipped (counted) or, with 'strict', rejected. A launch found twice must
    have bitwise identical results, else `ValueError`."""
    lookup = ReferenceLookup(ray_fingerprint)
    files = []
    for path in paths:
        if os.path.isfile(path):
            files.append(path)
            continue
        directory, base = os.path.split(os.path.abspath(path))
        pattern = re.compile(re.escape(base) + r"_reference_chunk[0-9]+\.h5")
        if os.path.isdir(directory):
            files.extend(
                os.path.join(directory, name)
                for name in sorted(os.listdir(directory))
                if pattern.fullmatch(name)
            )
    for path in files:
        attrs, arrays = read_reference_chunk(path)
        if attrs["RayFingerprint"] != ray_fingerprint:
            if strict:
                raise ValueError(
                    f"The reference rays in '{path}' belong to another"
                    " configuration (ray fingerprint"
                    f" {attrs['RayFingerprint']}, expected {ray_fingerprint})."
                )
            lookup.num_other_fingerprint += 1
            continue
        table_index = len(lookup.tables)
        lookup.tables.append(arrays)
        lookup.files.append(os.path.abspath(path))
        for row, key in enumerate(_launch_keys(arrays["Launches"])):
            existing = lookup.rows.get(key)
            if existing is not None:
                if not _same_result(
                    lookup.tables[existing[0]], existing[1], arrays, row
                ):
                    raise ValueError(
                        f"The launch {key} has different results in"
                        f" '{lookup.files[existing[0]]}' and '{path}'."
                    )
                lookup.num_duplicates += 1
                continue
            lookup.rows[key] = (table_index, row)
    return lookup


def crossing_flags(
    results: Dict[str, np.ndarray], outcome: np.ndarray
) -> Dict[str, np.ndarray]:
    """Masks of the reference crossings flagged 'Ambiguous', 'Grazing',
    'Both' and 'Union' (either flag, each crossing once), among the rays
    with outcome 'sky' in the inclusive classification (`reference_outcomes`
    with `conservative=False`)."""
    shape = np.shape(outcome)
    sky = np.asarray(outcome) == SKY
    ambiguous = sky & np.asarray(results["Ambiguous"], dtype=bool).reshape(
        shape
    )
    grazing = sky & np.asarray(results["Grazing"], dtype=bool).reshape(shape)
    return {
        "Ambiguous": ambiguous,
        "Grazing": grazing,
        "Both": ambiguous & grazing,
        "Union": ambiguous | grazing,
    }


def reference_outcomes(
    results: Dict[str, np.ndarray], found=None, conservative: bool = False
) -> np.ndarray:
    """Outcome code (`OUTCOMES`) of each reference ray.

    With 'conservative', crossings flagged ambiguous or grazing (see
    `crossing_flags`) are 'flagged_crossing' instead of 'sky': the integrator
    stopped at the first outward crossing it located, so a further crossing
    (re-entry) or a missed earlier one can't be excluded, and their
    visibility and direction are uncertain. The inclusive classification
    keeps them as 'sky'.
    """
    status = np.asarray(results["RayStatus"])
    crossed = np.asarray(results["Crossed"], dtype=bool)
    n = np.asarray(results["SkyDirection"], dtype=float).reshape(-1, 3)
    outcome = np.full(len(status), _OUTCOME["failed"])
    outcome[status == CAPTURED] = _OUTCOME["captured"]
    outcome[status == TIME_LIMIT_REACHED] = _OUTCOME["time_limit_reached"]
    outcome[status == OUTSIDE_BACKGROUND] = _OUTCOME["outside_background"]
    outcome[status == FAILED] = _OUTCOME["failed"]
    escaped = status == ESCAPED
    outcome[escaped & ~crossed] = _OUTCOME["escaped_without_crossing"]
    unit = np.all(np.isfinite(n), axis=1) & (
        np.abs(np.linalg.norm(np.nan_to_num(n), axis=1) - 1.0) <= UNIT_TOLERANCE
    )
    outcome[escaped & crossed & unit] = _OUTCOME["sky"]
    outcome[escaped & crossed & ~unit] = _OUTCOME["invalid_direction"]
    outcome[np.asarray(results["DegeneratePole"], dtype=bool)] = _OUTCOME[
        "degenerate_pole"
    ]
    if conservative:
        outcome[crossing_flags(results, outcome)["Union"]] = FLAGGED_CROSSING
    if found is not None:
        outcome[~np.asarray(found, dtype=bool)] = _OUTCOME["missing"]
    return outcome


def beam_outcomes(node_class: np.ndarray) -> np.ndarray:
    """Outcome code (`OUTCOMES`) of the production nodes from their sample
    classes (`NodeDiagnostics.node_class`)."""
    mapping = np.array(
        [
            _OUTCOME["sky"],
            _OUTCOME["captured"],
            _OUTCOME["failed"],
            _OUTCOME["time_limit_reached"],
            _OUTCOME["unavailable"],
            _OUTCOME["missing"],
        ]
    )
    assert len(mapping) == MISSING_CLASS + 1
    return mapping[np.asarray(node_class)]


# ---------------------------------------------------------------------------
# Tracing
# ---------------------------------------------------------------------------


def tracer_options(metadata: Dict) -> Dict:
    """The solver settings of saved beams as keyword arguments of
    `trace_reference_rays` and `beam_metadata`."""
    escape_radius = float(metadata["EscapeRadius"])
    return {
        "target_radius": float(metadata["TargetRadius"]),
        "frame": int(metadata["Frame"]),
        "abs_tol": float(metadata["AbsTol"]),
        "rel_tol": float(metadata["RelTol"]),
        "escape_radius": escape_radius if np.isfinite(escape_radius) else None,
        "max_redshift": float(metadata["MaxRedshift"]),
        "pole_tolerance": float(metadata["PoleTolerance"]),
        "grazing_tolerance": float(metadata["GrazingTolerance"]),
        "num_crossing_samples": int(metadata["NumCrossingSamples"]),
    }


class ReferenceRayTracer:
    """Traces reference rays with `spectre.RayTracer.trace_reference_rays`
    for a background and camera that the Python bindings construct, with the
    solver settings of the saved beams, and counts the calls.

    `metadata()` returns the live configuration from the initialized
    background and camera (`spectre.RayTracer.beam_metadata`) without
    integrating. Counters: `num_calls`, `num_rays`, `num_probes`.
    """

    def __init__(
        self, background, camera, saved_metadata: Dict, background_id=""
    ):
        self.background = background
        self.camera = camera
        self.background_id = background_id
        self.options = tracer_options(saved_metadata)
        self.stencil = {
            "length_scale": float(saved_metadata["LengthScale"]),
            "stencil_scale": float(saved_metadata["StencilScale"]),
            "max_stencil_retries": int(saved_metadata["MaxStencilRetries"]),
        }
        self.num_calls = 0
        self.num_rays = 0
        self.num_probes = 0

    def metadata(self) -> Dict:
        from spectre.RayTracer import beam_metadata

        self.num_probes += 1
        return beam_metadata(
            self.background,
            self.camera,
            background_id=self.background_id,
            **self.options,
            **self.stencil,
        )

    def trace(self, ray_indices, pixel_offsets) -> Dict[str, np.ndarray]:
        from spectre.RayTracer import trace_reference_rays

        self.num_calls += 1
        self.num_rays += len(ray_indices)
        return trace_reference_rays(
            self.background,
            self.camera,
            ray_indices=np.asarray(ray_indices, dtype=np.uint64),
            pixel_offsets=np.asarray(pixel_offsets, dtype=np.float64),
            **self.options,
        )


def check_live_configuration(
    request: ValidationRequest, live_metadata: Dict, log=logger
):
    """Check that the live background and camera reproduce the request's
    configuration before anything is integrated. Raises `ValueError`."""
    from spectre.Visualization.BeamRefinement import diff_cache_keys

    reader = _reader()
    if not reader.cache_reusable(live_metadata):
        raise ValueError(
            "The live background isn't identified specifically"
            f" ('{live_metadata.get('Background')}', CacheReusable 0), so it"
            " can't be matched to the request. Give a 'background_id' that"
            " names the dataset and its version."
        )
    live_key = reader.cache_key(live_metadata)
    if live_key != request.cache_key:
        differences = diff_cache_keys(request.cache_key, live_key)
        raise ValueError(
            "The live configuration differs from the request in"
            f" {len(differences)} entries, so nothing was traced:\n  "
            + "\n  ".join(differences)
        )
    escape = float(live_metadata.get("EscapeRadius", np.nan))
    target = float(live_metadata.get("TargetRadius", np.nan))
    if np.isfinite(escape) and escape <= target:
        log.warning(
            f"The escape radius {escape:g} is at or inside the target radius"
            f" {target:g}: reference rays can stop as escaped before the"
            " target crossing. The matched configuration is kept."
        )


@dataclass
class TraceReport:
    """Outcome of `execute_request`."""

    completed_chunks: List[int] = field(default_factory=list)
    reused_chunks: List[int] = field(default_factory=list)
    remaining_chunks: List[int] = field(default_factory=list)
    num_integrated: int = 0
    num_copied: int = 0
    num_calls: int = 0
    num_probes: int = 0
    num_tangent_solves: int = 0
    elapsed: float = 0.0
    peak_memory: Optional[str] = None
    stopping_reason: str = ""


def _peak_memory() -> Optional[str]:
    try:
        import resource
        import sys

        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except (ImportError, OSError):
        return None
    # Kilobytes on Linux, bytes on macOS
    megabytes = peak / (1024.0 * 1024.0 if sys.platform == "darwin" else 1024.0)
    return f"{megabytes:.0f} MB (process peak resident set)"


def execute_request(
    request: ValidationRequest,
    make_tracer: Callable,
    output_prefix: str,
    max_launches: Optional[int] = None,
    max_chunks: Optional[int] = None,
    cache: Iterable[str] = (),
    log=logger,
) -> TraceReport:
    """Trace the launches of a request in chunks (see the module
    documentation).

    Chunks are processed in order. A chunk whose file exists is validated
    against the request and reused; a '.partial.h5' file is deleted. Launches
    found in the 'cache' files and prefixes (same ray fingerprint) are copied.
    The tracer is constructed only if a launch must be integrated, and its
    live configuration is checked first. Processing stops before a chunk
    whose integrations would exceed 'max_launches', or after 'max_chunks'
    newly written chunks; run again to continue.
    """
    start = time.perf_counter()
    report = TraceReport()
    lookup = read_reference_files(cache, request.ray_fingerprint, strict=False)
    if lookup.num_other_fingerprint:
        log.info(
            f"Skipped {lookup.num_other_fingerprint} cache files of other"
            " configurations."
        )
    tracers = []
    num_new_chunks = 0
    for index in range(request.num_chunks):
        launches = request.chunk(index)
        path = chunk_path(output_prefix, index)
        partial = chunk_path(output_prefix, index, partial=True)
        if os.path.exists(path):
            attrs, arrays = read_reference_chunk(path)
            if attrs[
                "RayFingerprint"
            ] != request.ray_fingerprint or not np.array_equal(
                _canonical(arrays["Launches"], 3), _canonical(launches, 3)
            ):
                raise ValueError(
                    f"The file '{path}' belongs to another request (other"
                    " ray configuration or launches). Choose a fresh output"
                    " prefix."
                )
            report.reused_chunks.append(index)
            continue
        if os.path.exists(partial):
            os.remove(partial)
        found, copied = lookup.get(launches)
        missing = ~found
        num_missing = int(np.sum(missing))
        if (max_chunks is not None and num_new_chunks >= max_chunks) or (
            max_launches is not None
            and report.num_integrated + num_missing > max_launches
        ):
            report.remaining_chunks = list(range(index, request.num_chunks))
            report.stopping_reason = "reached the work limit"
            break
        chunk_start = time.perf_counter()
        results = copied
        if num_missing > 0:
            if not tracers:
                tracers.append(make_tracer())
                check_live_configuration(request, tracers[0].metadata(), log)
            log.info(
                f"Tracing chunk {index + 1} of {request.num_chunks}:"
                f" {num_missing} rays ({len(launches) - num_missing} copied)"
            )
            traced = tracers[0].trace(
                launches[missing, 0].astype(np.uint64), launches[missing, 1:3]
            )
            for name, (shape, dtype) in RESULT_ARRAYS.items():
                values = np.asarray(traced[name], dtype=dtype).reshape(
                    (num_missing,) + shape
                )
                results[name][missing] = values
        results = dict(results, Launches=launches, Reused=found)
        write_reference_chunk(
            partial,
            request.ray_key,
            index,
            results,
            elapsed=time.perf_counter() - chunk_start,
        )
        read_reference_chunk(partial)
        os.replace(partial, path)
        report.completed_chunks.append(index)
        report.num_integrated += num_missing
        report.num_copied += int(np.sum(found))
        num_new_chunks += 1
    else:
        report.stopping_reason = "all chunks are complete"
    if tracers:
        report.num_calls = tracers[0].num_calls
        report.num_probes = tracers[0].num_probes
    report.elapsed = time.perf_counter() - start
    report.peak_memory = _peak_memory()
    return report


# ---------------------------------------------------------------------------
# Comparison of the beam and ray estimates
# ---------------------------------------------------------------------------


def weighted_quantile(values, weights, quantile: float) -> float:
    """The smallest value whose cumulative weight (values sorted ascending)
    reaches 'quantile' of the total weight. NaN for no values."""
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    if len(values) == 0 or not np.sum(weights) > 0.0:
        return np.nan
    order = np.argsort(values, kind="stable")
    cumulative = np.cumsum(weights[order])
    index = np.searchsorted(cumulative, quantile * cumulative[-1], side="left")
    return float(values[order][min(index, len(values) - 1)])


def angular_statistics(alpha, weights) -> Dict:
    """Count, weight, weighted RMS (normalized by the weight), median, p95,
    p99 and maximum of angles; all undefined (None) without values."""
    alpha = np.asarray(alpha, dtype=float).reshape(-1)
    weights = np.asarray(weights, dtype=float).reshape(-1)
    total = float(np.sum(weights))
    if len(alpha) == 0 or not total > 0.0:
        return {
            "Count": int(len(alpha)),
            "Weight": total,
            "RMS": None,
            "Median": None,
            "P95": None,
            "P99": None,
            "Max": None,
            "ArgMax": None,
        }
    return {
        "Count": int(len(alpha)),
        "Weight": total,
        "RMS": float(np.sqrt(np.sum(weights * alpha**2) / total)),
        "Median": weighted_quantile(alpha, weights, 0.5),
        "P95": weighted_quantile(alpha, weights, 0.95),
        "P99": weighted_quantile(alpha, weights, 0.99),
        "Max": float(np.max(alpha)),
        "ArgMax": int(np.argmax(alpha)),
    }


def angle_between(lhs, rhs) -> np.ndarray:
    """atan2(|a x b|, a . b), accurate near 0 and pi."""
    lhs = np.asarray(lhs, dtype=float)
    rhs = np.asarray(rhs, dtype=float)
    return np.arctan2(
        np.linalg.norm(np.cross(lhs, rhs), axis=-1),
        np.einsum("...i,...i->...", lhs, rhs),
    )


def compare_nodes(
    weights,
    beam_outcome,
    beam_direction,
    ray_outcome,
    ray_direction,
    solid_angle,
    sky: Optional[Callable] = None,
) -> Dict[str, np.ndarray]:
    """Compare beam and ray estimates of parents (p) at nodes (q).

    Arguments:
      weights: w_q (q,).
      beam_outcome, ray_outcome: Outcome codes (`OUTCOMES`) (p, q).
      beam_direction, ray_direction: n_b and n_r (p, q, 3), used only where
        the outcome is 'sky'.
      solid_angle: Omega of each parent (p,).
      sky: Linear intensity I(n) (m, C), evaluated only at visible nodes with
        a direction. None skips the photometric terms.

    Returns per-parent arrays: W; FB, FR (coverage f_X, NaN if a visibility
    of that path is unknown); BothSky, BothCaptured, BeamOnlySky,
    RayOnlySky (weight fractions of nodes with both visibilities known);
    SignedCoverage f_b - f_r, AbsCoverage, Disagreement (beam-only plus
    ray-only); VisibilityUnknownWeight (fraction of W where a visibility is
    not known), split into UncertainVisibilityWeight (a 'flagged_crossing')
    and UnknownVisibilityWeight (everything else, e.g. failed or missing);
    MissingWeight (fraction of W whose contribution is unknown for the full
    estimator); Complete; per-node
    JointValid and Alpha (radians, NaN elsewhere). With a sky also IbarB,
    IbarR, FluxB, FluxR, FluxDifference and its decomposition
    CommonSkyTerm + BeamOnlyTerm + RayOnlyTerm (p, C), NaN unless Complete.
    """
    weights = np.asarray(weights, dtype=float)
    total = np.sum(weights)
    beam_outcome = np.asarray(beam_outcome)
    ray_outcome = np.asarray(ray_outcome)
    num_parents, num_nodes = beam_outcome.shape
    beam_direction = np.asarray(beam_direction, dtype=float).reshape(
        num_parents, num_nodes, 3
    )
    ray_direction = np.asarray(ray_direction, dtype=float).reshape(
        num_parents, num_nodes, 3
    )
    solid_angle = np.asarray(solid_angle, dtype=float).reshape(num_parents)

    def known_direction(outcome, direction):
        return (outcome == SKY) & np.all(np.isfinite(direction), axis=-1)

    beam_known = _VISIBILITY_KNOWN[beam_outcome]
    ray_known = _VISIBILITY_KNOWN[ray_outcome]
    beam_visible = _VISIBLE[beam_outcome] & beam_known
    ray_visible = _VISIBLE[ray_outcome] & ray_known
    beam_has_direction = known_direction(beam_outcome, beam_direction)
    ray_has_direction = known_direction(ray_outcome, ray_direction)
    both_known = beam_known & ray_known

    def fraction(mask):
        return np.sum(np.where(mask, weights, 0.0), axis=1) / total

    result = {
        "W": np.full(num_parents, total),
        "FB": np.where(
            np.all(beam_known, axis=1), fraction(beam_visible), np.nan
        ),
        "FR": np.where(
            np.all(ray_known, axis=1), fraction(ray_visible), np.nan
        ),
        "BothSky": fraction(both_known & beam_visible & ray_visible),
        "BothCaptured": fraction(both_known & ~beam_visible & ~ray_visible),
        "BeamOnlySky": fraction(both_known & beam_visible & ~ray_visible),
        "RayOnlySky": fraction(both_known & ~beam_visible & ray_visible),
        "VisibilityUnknownWeight": fraction(~both_known),
    }
    uncertain = _UNCERTAIN[beam_outcome] | _UNCERTAIN[ray_outcome]
    result["UncertainVisibilityWeight"] = fraction(~both_known & uncertain)
    result["UnknownVisibilityWeight"] = fraction(~both_known & ~uncertain)
    result["SignedCoverage"] = result["FB"] - result["FR"]
    result["AbsCoverage"] = np.abs(result["SignedCoverage"])
    result["Disagreement"] = result["BeamOnlySky"] + result["RayOnlySky"]
    # A node contributes to the full estimators if each path is captured or
    # visible with a direction
    beam_complete = (beam_outcome == CAPTURED_OUTCOME) | beam_has_direction
    ray_complete = (ray_outcome == CAPTURED_OUTCOME) | ray_has_direction
    node_complete = beam_complete & ray_complete
    result["MissingWeight"] = fraction(~node_complete)
    result["Complete"] = np.all(node_complete, axis=1)
    joint = beam_has_direction & ray_has_direction
    alpha = np.full((num_parents, num_nodes), np.nan)
    if np.any(joint):
        alpha[joint] = angle_between(
            beam_direction[joint], ray_direction[joint]
        )
    result["JointValid"] = joint
    result["Alpha"] = alpha
    if sky is None:
        return result

    def intensities(has_direction, direction):
        values = None
        if np.any(has_direction):
            evaluated = np.asarray(sky(direction[has_direction]), dtype=float)
            if evaluated.ndim == 1:
                evaluated = evaluated[:, np.newaxis]
            values = evaluated
        return values

    beam_values = intensities(beam_has_direction, beam_direction)
    ray_values = intensities(ray_has_direction, ray_direction)
    num_channels = next(
        (v.shape[1] for v in (beam_values, ray_values) if v is not None), 1
    )
    beam_intensity = np.zeros((num_parents, num_nodes, num_channels))
    ray_intensity = np.zeros((num_parents, num_nodes, num_channels))
    if beam_values is not None:
        beam_intensity[beam_has_direction] = beam_values
    if ray_values is not None:
        ray_intensity[ray_has_direction] = ray_values

    def average(values, mask):
        return (
            np.einsum(
                "q,pqc->pc",
                weights,
                np.where(mask[..., np.newaxis], values, 0.0),
            )
            / total
        )

    complete = result["Complete"][:, np.newaxis]
    omega = solid_angle[:, np.newaxis]
    ibar_beam = average(beam_intensity, beam_has_direction)
    ibar_ray = average(ray_intensity, ray_has_direction)
    common = omega * average(beam_intensity - ray_intensity, joint)
    beam_only = omega * average(
        beam_intensity, beam_has_direction & ~ray_visible
    )
    ray_only = -omega * average(
        ray_intensity, ray_has_direction & ~beam_visible
    )
    for name, values in (
        ("IbarB", ibar_beam),
        ("IbarR", ibar_ray),
        ("FluxB", omega * ibar_beam),
        ("FluxR", omega * ibar_ray),
        ("FluxDifference", omega * (ibar_beam - ibar_ray)),
        ("CommonSkyTerm", common),
        ("BeamOnlyTerm", beam_only),
        ("RayOnlyTerm", ray_only),
    ):
        result[name] = np.where(complete, values, np.nan)
    return result


def relative_l2(difference, reference) -> Optional[float]:
    """norm(difference) / norm(reference) over finite entries, None if the
    reference norm is zero or there are no entries."""
    difference = np.asarray(difference, dtype=float)
    reference = np.asarray(reference, dtype=float)
    finite = np.isfinite(difference) & np.isfinite(reference)
    norm = np.linalg.norm(reference[finite])
    if not np.any(finite) or not norm > 0.0:
        return None
    return float(np.linalg.norm(difference[finite]) / norm)


# ---------------------------------------------------------------------------
# Analysis (offline)
# ---------------------------------------------------------------------------


def check_beams_for_request(request: ValidationRequest, beam_set: BeamSet):
    """Check that a beam set describes the request's configuration and frame
    (`ValueError` otherwise). The beam files may differ from the planning
    files, e.g. by refinement batches: the reference rays depend only on the
    configuration and the launches."""
    reader = _reader()
    key = reader.cache_key(beam_set.metadata)
    if key != request.cache_key:
        from spectre.Visualization.BeamRefinement import diff_cache_keys

        raise ValueError(
            "The beam files belong to another configuration than the"
            " request:\n  "
            + "\n  ".join(diff_cache_keys(request.cache_key, key))
        )
    if beam_set.frame != request.frame:
        raise ValueError(
            f"The beams are frame {beam_set.frame}, the request frame"
            f" {request.frame}."
        )
    nx, ny = check_beam_metadata(beam_set.metadata)
    if (nx, ny) != tuple(request.resolution):
        raise ValueError("The beams have another resolution than the request.")
    present = np.unique(np.asarray(beam_set.arrays["RayIndex"]))
    if len(present) != nx * ny:
        raise ValueError(
            f"The beams cover {len(present)} of the {nx * ny} pixels. The"
            " production masks and node assignments need the complete frame:"
            " give the files of all ranks of batch 0."
        )


def _histogram_statistics(values, alpha, weights, edges) -> List[Dict]:
    result = []
    for low, high in zip(edges[:-1], edges[1:]):
        inside = (
            (values > low) & (values <= high) if low > 0 else (values <= high)
        )
        stats = angular_statistics(alpha[inside], weights[inside])
        stats.pop("ArgMax")
        stats.update(Low=low, High=high)
        result.append(stats)
    return result


@dataclass
class QuadratureAnalysis:
    """Analysis of one quadrature: per-parent rows and pooled summaries.

    `parent_rows` and `groups` hold the conservative (primary) statistics,
    with the inclusive ones under the key `INCLUSIVE`. `flux` maps each
    variant (`CONSERVATIVE`, `INCLUSIVE`) to the per-sky flux arrays.
    """

    quadrature: Tuple[int, int]
    parent_rows: List[Dict]
    groups: Dict[str, Dict]
    node_data: Dict[str, np.ndarray]
    flux: Dict[str, Dict[str, Dict[str, np.ndarray]]]
    production_check: Dict[str, Dict]


_FLUX_KEYS = (
    "IbarB",
    "IbarR",
    "FluxB",
    "FluxR",
    "FluxDifference",
    "CommonSkyTerm",
    "BeamOnlyTerm",
    "RayOnlyTerm",
)
_COVERAGE_KEYS = (
    "FB",
    "FR",
    "BothSky",
    "BothCaptured",
    "BeamOnlySky",
    "RayOnlySky",
    "SignedCoverage",
    "AbsCoverage",
    "Disagreement",
    "VisibilityUnknownWeight",
    "UncertainVisibilityWeight",
    "UnknownVisibilityWeight",
)
_VISIBILITY_KEYS = (
    "BothSky",
    "BothCaptured",
    "BeamOnlySky",
    "RayOnlySky",
    "VisibilityUnknownWeight",
    "UncertainVisibilityWeight",
    "UnknownVisibilityWeight",
)


def _flag_summary(flags: Dict[str, np.ndarray], weights, members) -> Dict:
    """Counts and Gaussian weights of the flagged reference crossings of the
    member parents (`crossing_flags`, 'Union' counts a crossing with both
    flags once). 'WeightFractionSum' adds w_q / W over the flagged nodes of
    all members, i.e. in units of the total weight of one parent."""
    weights = np.asarray(weights, dtype=float)
    total = float(np.sum(weights))
    members = np.asarray(members, dtype=bool)
    result = {}
    for name, mask in flags.items():
        selected = mask & members[:, np.newaxis]
        per_parent = np.sum(np.where(selected, weights, 0.0), axis=1) / total
        result[name] = {
            "Nodes": int(np.sum(selected)),
            "Parents": int(np.sum(np.any(selected, axis=1))),
            "WeightFractionSum": float(np.sum(per_parent)),
            "MaxParentWeightFraction": float(np.max(per_parent, initial=0.0)),
        }
    return result


def analyze_quadrature(
    request: ValidationRequest,
    quadrature_index: int,
    beam_set: BeamSet,
    lookup: ReferenceLookup,
    skies: Dict[str, Callable],
    allow_partial: bool = False,
) -> QuadratureAnalysis:
    """Compare beam and ray estimates at the nodes of one quadrature.

    Two variants of every statistic. The conservative (primary) one treats
    reference crossings flagged ambiguous or grazing as uncertain visibility
    ('flagged_crossing', see `reference_outcomes`): they leave the angular
    statistics, count in 'UncertainVisibilityWeight' and 'MissingWeight', and
    make the photometric estimates of their parents incomplete. The inclusive
    one (key `INCLUSIVE`) keeps them as sky nodes. Both normalize by the full
    W = sum_q w_q. The counts and weights of the flags are reported per
    parent and group ('FlaggedCrossings').
    """
    quadrature = request.quadratures[quadrature_index]
    nx, ny = request.resolution
    nodes_table = request.node_table(quadrature_index)
    parents = request.parents
    nodes, weights = quadrature_nodes(
        quadrature[0], quadrature[1], request.filter_radius
    )
    num_nodes = len(nodes)
    total_weight = float(np.sum(weights))
    if len(nodes_table) != len(parents) * num_nodes:
        raise ValueError("The request's node table is incomplete.")
    table = nodes_table.reshape(len(parents), num_nodes, len(NODE_COLUMNS))
    if not np.array_equal(
        table[:, :, 0], np.repeat(parents[:, None], num_nodes, axis=1)
    ) or not np.array_equal(
        table[:, :, 2], np.tile(np.arange(num_nodes), (len(parents), 1))
    ):
        raise ValueError("The request's node table doesn't match its parents.")
    # The production nodes must be exactly (bitwise) those of the request
    if not (
        np.array_equal(
            table[:, :, 3:5], np.broadcast_to(nodes, table[:, :, 3:5].shape)
        )
        and np.array_equal(
            table[:, :, 5], np.broadcast_to(weights, table[:, :, 5].shape)
        )
    ):
        raise ValueError(
            "The request's node offsets or weights differ from the production"
            f" quadrature {quadrature[0]} x {quadrature[1]}."
        )
    launches = table[:, :, [0, 3, 4]].reshape(-1, 3)
    found, results = lookup.get(launches)
    if not np.all(found) and not allow_partial:
        raise ValueError(
            f"{int(np.sum(~found))} of {len(found)} node launches of quadrature"
            f" {quadrature[0]} x {quadrature[1]} have no reference result."
            " Trace the remaining chunks, or analyze with '--allow-partial'"
            " to report the missing weight."
        )
    shape = (len(parents), num_nodes)
    outcomes = {
        CONSERVATIVE: (
            reference_outcomes(results, found, conservative=True).reshape(shape)
        ),
        INCLUSIVE: reference_outcomes(results, found).reshape(shape),
    }
    flags = crossing_flags(results, outcomes[INCLUSIVE])
    ray_direction = results["SkyDirection"].reshape(len(parents), num_nodes, 3)
    images = {}
    production_check = {}
    for name, sky in skies.items():
        images[name] = render_production(beam_set, sky, quadrature)
    first_image = (
        next(iter(images.values()))
        if images
        else render_production(beam_set, white_sky, quadrature)
    )
    diagnostics = beam_node_diagnostics(first_image, parents)
    beam_outcome = beam_outcomes(diagnostics.node_class)
    masked = first_image.masks["masked"].reshape(-1)[parents]

    def compare(ray_outcome, sky=None):
        return compare_nodes(
            weights,
            beam_outcome,
            diagnostics.direction,
            ray_outcome,
            ray_direction,
            diagnostics.solid_angle,
            sky=sky,
        )

    comparisons = {
        variant: {name: compare(outcome, sky) for name, sky in skies.items()}
        for variant, outcome in outcomes.items()
    }
    geometries = {
        variant: (
            next(iter(comparisons[variant].values()))
            if skies
            else compare(outcome)
        )
        for variant, outcome in outcomes.items()
    }
    # The diagnostic beam estimate, Omega sum_q w_q I(n_b) / W over the
    # escaped nodes, reproduces the production image at every unmasked parent
    # (independently of the reference rays)
    for name in skies:
        linear = images[name].linear.reshape(nx * ny, -1)[parents]
        valid = ~masked & np.all(np.isfinite(linear), axis=1)
        beam_flux = (
            np.einsum(
                "q,pqc->pc",
                weights,
                _evaluate(skies[name], diagnostics.direction, linear.shape[1]),
            )
            / total_weight
            * diagnostics.solid_angle[:, None]
        )
        difference = np.abs(linear - beam_flux)[valid]
        production_check[name] = {
            "Parents": int(np.sum(valid)),
            "MaxAbsDifference": float(np.max(difference, initial=0.0)),
            "MaxRelDifference": float(
                np.max(
                    difference
                    / np.maximum(np.abs(linear[valid]), np.finfo(float).tiny),
                    initial=0.0,
                )
            ),
        }
    extrapolation = extrapolation_statistics(diagnostics)
    centers = central_footprints(first_image)
    labels = request.labels
    x = parents % nx
    y = parents // nx
    anchor_distance = np.linalg.norm(
        nodes[np.newaxis] - diagnostics.owner_offset, axis=-1
    )
    weights_per_node = np.broadcast_to(weights, shape)

    def worst_node(p, node, alpha=None):
        entry = {
            "Node": int(node),
            "Offset": nodes[node].tolist(),
            "AnchorSampleId": int(diagnostics.sample_id[p, node]),
            "AnchorOffset": diagnostics.owner_offset[p, node].tolist(),
            "Extent": float(diagnostics.extent[p, node]),
        }
        if alpha is not None:
            entry = dict(
                RayIndex=int(parents[p]),
                X=int(x[p]),
                Y=int(y[p]),
                **entry,
                Alpha=float(alpha),
            )
        return entry

    def parent_metrics(p, variant):
        geometry = geometries[variant]
        ray_outcome = outcomes[variant]
        alpha, joint = geometry["Alpha"], geometry["JointValid"]
        stats = angular_statistics(alpha[p][joint[p]], weights[joint[p]])
        worst = None
        if stats["ArgMax"] is not None:
            worst = worst_node(p, np.nonzero(joint[p])[0][stats["ArgMax"]])
        joint_sky_weight = float(
            np.sum(weights[(beam_outcome[p] == SKY) & (ray_outcome[p] == SKY)])
        )
        metrics = {
            "Complete": bool(geometry["Complete"][p]),
            "MissingWeight": float(geometry["MissingWeight"][p]),
        }
        for key in _COVERAGE_KEYS:
            metrics[key] = float(geometry[key][p])
        metrics.update(
            {
                # Weight of the nodes with an angle, relative to the nodes
                # that both paths put on the sky and to the total weight
                "JointWeightCoverage": (
                    stats["Weight"] / joint_sky_weight
                    if joint_sky_weight > 0
                    else None
                ),
                "JointWeightFraction": stats["Weight"] / total_weight,
                "Angle": {k: v for k, v in stats.items() if k != "ArgMax"},
                "WorstNode": worst,
                "Flux": {
                    name: {
                        key: comparison[key][p].tolist() for key in _FLUX_KEYS
                    }
                    for name, comparison in comparisons[variant].items()
                },
            }
        )
        return metrics

    def group_metrics(members, variant):
        geometry = geometries[variant]
        alpha, joint = geometry["Alpha"], geometry["JointValid"]
        valid = members & geometry["Complete"]
        node_mask = joint & members[:, None]
        worst = None
        if np.any(node_mask):
            masked_alpha = np.where(node_mask, alpha, -np.inf)
            p, node = np.unravel_index(np.argmax(masked_alpha), alpha.shape)
            worst = worst_node(p, node, alpha[p, node])
        summary = {
            "Parents": int(np.sum(members)),
            "CompleteParents": int(np.sum(valid)),
            "ParentsWithMissingWeight": int(
                np.sum(members & (geometry["MissingWeight"] > 0.0))
            ),
            "MeanMissingWeight": _mean(geometry["MissingWeight"][members]),
            "MeanVisibility": {
                key: _mean(geometry[key][members]) for key in _VISIBILITY_KEYS
            },
            "MeanDisagreement": _mean(geometry["Disagreement"][members]),
            "MaxDisagreement": _max(geometry["Disagreement"][members]),
            "MeanAbsCoverage": _mean(geometry["AbsCoverage"][members]),
            "MeanSignedCoverage": _mean(geometry["SignedCoverage"][members]),
            "WorstNode": worst,
            "Angle": {
                k: v
                for k, v in angular_statistics(
                    alpha[node_mask],
                    weights_per_node[node_mask] / total_weight,
                ).items()
                if k != "ArgMax"
            },
            "AngleByExtent": _histogram_statistics(
                diagnostics.extent[node_mask],
                alpha[node_mask],
                weights_per_node[node_mask],
                EXTENT_BINS,
            ),
            "AngleByAnchorDistance": _histogram_statistics(
                anchor_distance[node_mask],
                alpha[node_mask],
                weights_per_node[node_mask],
                ANCHOR_DISTANCE_BINS,
            ),
            "Flux": {},
        }
        for name, comparison in comparisons[variant].items():
            difference = comparison["FluxDifference"][valid]
            reference = comparison["FluxR"][valid]
            terms = (
                comparison["CommonSkyTerm"][valid]
                + comparison["BeamOnlyTerm"][valid]
                + comparison["RayOnlyTerm"][valid]
            )
            omega = diagnostics.solid_angle[valid][:, None]
            summary["Flux"][name] = {
                "RelativeL2": relative_l2(difference, reference),
                "MeanAbsError": _mean(np.abs(difference)),
                "MaxAbsError": _max(np.abs(difference)),
                "SignedMean": (
                    np.mean(difference, axis=0).tolist()
                    if len(difference)
                    else None
                ),
                "RadianceRelativeL2": relative_l2(
                    difference / omega, reference / omega
                ),
                "RadianceMaxAbsError": _max(np.abs(difference / omega)),
                "CommonSkySum": (
                    np.sum(comparison["CommonSkyTerm"][valid], axis=0).tolist()
                ),
                "BeamOnlySum": (
                    np.sum(comparison["BeamOnlyTerm"][valid], axis=0).tolist()
                ),
                "RayOnlySum": (
                    np.sum(comparison["RayOnlyTerm"][valid], axis=0).tolist()
                ),
                "DecompositionResidual": _max(np.abs(terms - difference)),
                "FluxErrorByMaxExtent": _flux_by_extent(
                    extrapolation["MaxExtent"][valid],
                    np.abs(difference / omega),
                ),
            }
        return summary

    # Weight of each conservative outcome (shows 'flagged_crossing')
    ray_reasons = np.zeros((len(parents), len(OUTCOMES)))
    for code in range(len(OUTCOMES)):
        ray_reasons[:, code] = (
            np.sum(
                np.where(outcomes[CONSERVATIVE] == code, weights, 0.0), axis=1
            )
            / total_weight
        )
    parent_rows = []
    for p, parent in enumerate(parents):
        row = {
            "RayIndex": int(parent),
            "X": int(x[p]),
            "Y": int(y[p]),
            "Labels": list(labels[p]),
            "Masked": bool(masked[p]),
            "Edge": bool(
                _edge_parents([parent], (nx, ny), request.filter_radius)[0]
            ),
            "SolidAngle": float(diagnostics.solid_angle[p]),
            "RayOutcomeWeights": {
                OUTCOMES[c]: float(ray_reasons[p, c])
                for c in range(len(OUTCOMES))
                if ray_reasons[p, c] > 0
            },
            "FlaggedCrossings": {
                name: {
                    "Nodes": int(np.sum(mask[p])),
                    "WeightFraction": (
                        float(np.sum(weights[mask[p]])) / total_weight
                    ),
                }
                for name, mask in flags.items()
            },
            "RayAmbiguousNodes": int(np.sum(flags["Ambiguous"][p])),
            "RayGrazingNodes": int(np.sum(flags["Grazing"][p])),
            "MaxExtent": float(extrapolation["MaxExtent"][p]),
            "ExceedanceFractions": dict(
                zip(
                    [format(t, ".6g") for t in EXTRAPOLATION_THRESHOLDS],
                    extrapolation["ExceedanceFractions"][p].tolist(),
                )
            ),
            "Center": {
                "RSigmaMax": float(centers["RSigmaMax"][y[p], x[p]]),
                "SigmaMax": float(centers["SigmaMax"][y[p], x[p]]),
                "SigmaMin": float(centers["SigmaMin"][y[p], x[p]]),
                "DetJ": float(centers["DetJ"][y[p], x[p]]),
            },
        }
        row.update(parent_metrics(p, CONSERVATIVE))
        row[INCLUSIVE] = parent_metrics(p, INCLUSIVE)
        parent_rows.append(row)
    # Groups: each label, all primary (unmasked) parents, and masked parents
    group_members = {"all": ~masked, "masked": masked.copy()}
    for p, label_list in enumerate(labels):
        for label in label_list:
            group_members.setdefault(label, np.zeros(len(parents), dtype=bool))
            group_members[label][p] = not masked[p]
    groups = {}
    for group, members in group_members.items():
        summary = group_metrics(members, CONSERVATIVE)
        summary[INCLUSIVE] = group_metrics(members, INCLUSIVE)
        summary["FlaggedCrossings"] = _flag_summary(flags, weights, members)
        groups[group] = summary
    node_data = {
        "RayIndex": np.repeat(parents, num_nodes),
        "Node": np.tile(np.arange(num_nodes), len(parents)),
        "Offset": np.tile(nodes, (len(parents), 1)),
        "Weight": np.tile(weights, len(parents)),
        "AnchorSampleId": diagnostics.sample_id.reshape(-1),
        "AnchorOffset": diagnostics.owner_offset.reshape(-1, 2),
        "AnchorDistance": anchor_distance.reshape(-1),
        "BeamOutcome": beam_outcome.reshape(-1),
        "RayOutcome": outcomes[INCLUSIVE].reshape(-1),
        "RayOutcomeConservative": outcomes[CONSERVATIVE].reshape(-1),
        "BeamDirection": diagnostics.direction.reshape(-1, 3),
        "RayDirection": ray_direction.reshape(-1, 3),
        "Extent": diagnostics.extent.reshape(-1),
        "Alpha": geometries[INCLUSIVE]["Alpha"].reshape(-1),
        "AlphaConservative": geometries[CONSERVATIVE]["Alpha"].reshape(-1),
        "Degenerate": diagnostics.degenerate.reshape(-1),
        "Unresolved": diagnostics.unresolved.reshape(-1),
        "Ambiguous": flags["Ambiguous"].reshape(-1),
        "Grazing": flags["Grazing"].reshape(-1),
        "FlaggedCrossing": flags["Union"].reshape(-1),
        "RayTime": results["Time"],
    }
    flux = {
        variant: {
            name: {
                key: comparison[key]
                for key in ("FluxB", "FluxR", "IbarB", "IbarR", "Complete")
            }
            for name, comparison in comparisons[variant].items()
        }
        for variant in outcomes
    }
    return QuadratureAnalysis(
        quadrature=quadrature,
        parent_rows=parent_rows,
        groups=groups,
        node_data=node_data,
        flux=flux,
        production_check=production_check,
    )


def _evaluate(sky, directions, num_channels):
    shape = directions.shape[:-1]
    flat = directions.reshape(-1, 3)
    finite = np.all(np.isfinite(flat), axis=1)
    values = np.zeros((len(flat), num_channels))
    if np.any(finite):
        evaluated = np.asarray(sky(flat[finite]), dtype=float)
        values[finite] = evaluated.reshape(int(np.sum(finite)), -1)
    return values.reshape(shape + (num_channels,))


def _mean(values) -> Optional[float]:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return float(np.mean(values)) if len(values) else None


def _max(values) -> Optional[float]:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return float(np.max(values)) if len(values) else None


def _flux_by_extent(max_extent, radiance_error) -> List[Dict]:
    result = []
    max_extent = np.nan_to_num(np.asarray(max_extent), nan=0.0)
    error = (
        np.max(np.asarray(radiance_error).reshape(len(max_extent), -1), axis=1)
        if len(max_extent)
        else np.zeros(0)
    )
    for low, high in zip(EXTENT_BINS[:-1], EXTENT_BINS[1:]):
        inside = (
            (max_extent > low) & (max_extent <= high)
            if low > 0
            else (max_extent <= high)
        )
        result.append(
            {
                "Low": low,
                "High": high,
                "Parents": int(np.sum(inside)),
                "MeanMaxRadianceError": _mean(error[inside]),
                "MaxRadianceError": _max(error[inside]),
            }
        )
    return result


def beam_central_outcomes(
    arrays: Dict[str, np.ndarray], rows
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """Outcome code (`OUTCOMES`) of the saved central geodesics of beam rows
    (from 'RayStatus', 'CentralValid', 'SkyDirection' and 'BeamReason'), and
    masks of the central crossings that the table flags 'Ambiguous' or
    'Grazing' ('BeamReason'; a beam whose side stencil was also unavailable
    records only 'Unavailable', so its flags are unknown)."""
    rows = np.asarray(rows, dtype=np.int64)
    status = np.asarray(arrays["RayStatus"]).astype(np.int64)[rows]
    crossed = np.asarray(arrays["CentralValid"], dtype=bool)[rows]
    reason = np.asarray(arrays["BeamReason"]).astype(np.int64)[rows]
    n = np.asarray(arrays["SkyDirection"], dtype=float)[rows].reshape(-1, 3)
    outcome = np.full(len(rows), _OUTCOME["failed"])
    outcome[status == CAPTURED] = _OUTCOME["captured"]
    outcome[status == TIME_LIMIT_REACHED] = _OUTCOME["time_limit_reached"]
    outcome[status == OUTSIDE_BACKGROUND] = _OUTCOME["outside_background"]
    escaped = status == ESCAPED
    outcome[escaped & ~crossed] = _OUTCOME["escaped_without_crossing"]
    unit = np.all(np.isfinite(n), axis=1) & (
        np.abs(np.linalg.norm(np.nan_to_num(n), axis=1) - 1.0) <= UNIT_TOLERANCE
    )
    outcome[escaped & crossed & unit] = SKY
    outcome[escaped & crossed & ~unit] = _OUTCOME["invalid_direction"]
    outcome[reason == _BEAM_REASON_DEGENERATE_POLE] = _OUTCOME[
        "degenerate_pole"
    ]
    sky = outcome == SKY
    flags = {
        "Ambiguous": sky & (reason == _BEAM_REASON_AMBIGUOUS),
        "Grazing": sky & (reason == _BEAM_REASON_GRAZING),
    }
    flags["Union"] = flags["Ambiguous"] | flags["Grazing"]
    return outcome, flags


def _anchor_statistics(subset: np.ndarray, data: Dict) -> Dict:
    """Statistics of `analyze_anchors` over a subset of the anchors."""
    found = data["Found"]
    beam_outcome = data["BeamOutcome"]
    ray_outcome = data["RayOutcome"]
    beam_flags = data["BeamFlags"]
    ray_flags = data["RayFlags"]
    known = subset & found
    pairs = {}
    for beam, ray in zip(beam_outcome[known], ray_outcome[known]):
        key = f"{OUTCOMES[beam]}/{OUTCOMES[ray]}"
        pairs[key] = pairs.get(key, 0) + 1
    escaped_captured = int(
        np.sum(
            known & (beam_outcome == SKY) & (ray_outcome == CAPTURED_OUTCOME)
        )
    )
    captured_escaped = int(
        np.sum(
            known & (beam_outcome == CAPTURED_OUTCOME) & (ray_outcome == SKY)
        )
    )
    joint = known & (beam_outcome == SKY) & (ray_outcome == SKY)
    flagged = beam_flags["Union"] | ray_flags["Union"]

    def angle_statistics(mask):
        indices = np.nonzero(mask)[0]
        stats = angular_statistics(data["Alpha"][mask], np.ones(len(indices)))
        stats.pop("Weight")
        arg_max = stats.pop("ArgMax")
        stats["WorstAnchor"] = None
        if arg_max is not None:
            index = indices[arg_max]
            stats["WorstAnchor"] = {
                "RayIndex": int(data["RayIndex"][index]),
                "SampleId": int(data["SampleId"][index]),
                "Offset": data["Offset"][index].tolist(),
                "Alpha": float(data["Alpha"][index]),
            }
        return stats

    def time_statistics(mask):
        values = data["TimeDifference"][mask]
        values = values[np.isfinite(values)]
        if len(values) == 0:
            return {
                "Count": 0,
                "SignedMean": None,
                "MedianAbs": None,
                "RMS": None,
                "P95Abs": None,
                "MaxAbs": None,
            }
        absolute = np.abs(values)
        ones = np.ones(len(values))
        return {
            "Count": int(len(values)),
            "SignedMean": float(np.mean(values)),
            "MedianAbs": weighted_quantile(absolute, ones, 0.5),
            "RMS": float(np.sqrt(np.mean(values**2))),
            "P95Abs": weighted_quantile(absolute, ones, 0.95),
            "MaxAbs": float(np.max(absolute)),
        }

    return {
        "Anchors": int(np.sum(subset)),
        "WithReference": int(np.sum(known)),
        "MissingReference": int(np.sum(subset & ~found)),
        # Counts of 'beam outcome/ray outcome' (inclusive classification)
        "OutcomePairs": pairs,
        "CaptureEscapeDisagreements": {
            "BeamEscapedRayCaptured": escaped_captured,
            "BeamCapturedRayEscaped": captured_escaped,
            "Total": escaped_captured + captured_escaped,
        },
        "OtherOutcomeDifferences": int(
            np.sum(known & (beam_outcome != ray_outcome))
            - escaped_captured
            - captured_escaped
        ),
        "JointlyEscaped": int(np.sum(joint)),
        "Flagged": {
            "RayAmbiguous": int(np.sum(joint & ray_flags["Ambiguous"])),
            "RayGrazing": int(np.sum(joint & ray_flags["Grazing"])),
            "BeamAmbiguous": int(np.sum(joint & beam_flags["Ambiguous"])),
            "BeamGrazing": int(np.sum(joint & beam_flags["Grazing"])),
            "Any": int(np.sum(joint & flagged)),
        },
        CONSERVATIVE: {
            "Angle": angle_statistics(joint & ~flagged),
            "TimeDifference": time_statistics(joint & ~flagged),
        },
        INCLUSIVE: {
            "Angle": angle_statistics(joint),
            "TimeDifference": time_statistics(joint),
        },
    }


def analyze_anchors(
    request: ValidationRequest, beam_set: BeamSet, lookup: ReferenceLookup
) -> Dict:
    """Compare ordinary reference rays with the saved central geodesics of
    the beams at identical launches ('anchors'), which measures the
    integration discrepancy of the two solvers without any spatial
    extrapolation. Kept apart from the quadrature-node statistics.

    The anchors are all saved samples of the selected parents in the analyzed
    beam set, reported for 'All', 'Central' (offset exactly (0, 0)) and
    'OffCenter' (refinement samples). Their launches are in the request if it
    was planned with anchors (deduplicated with the node launches, and copied
    from earlier results with '--cache'); samples of batches added after
    planning count as 'MissingReference' unless the reference files hold
    them.

    Each subset reports: the anchors with a reference result; the pairs of
    outcomes; capture/escape disagreements; the jointly escaped anchors with
    the angle between the saved n_s and n_r (median, RMS, p95, p99, maximum)
    and the target-crossing time difference t_r - t_s. 'Conservative'
    excludes crossings flagged ambiguous or grazing on either side (counted
    under 'Flagged'), 'Inclusive' keeps them.
    """
    arrays = beam_set.arrays
    ray_index = np.asarray(arrays["RayIndex"]).astype(np.int64)
    rows = np.nonzero(np.isin(ray_index, request.parents))[0]
    offsets = np.asarray(arrays["PixelOffset"], dtype=float)[rows].reshape(
        -1, 2
    )
    launches = np.column_stack([ray_index[rows].astype(float), offsets])
    found, results = lookup.get(launches)
    ray_outcome = reference_outcomes(results, found)
    beam_outcome, beam_flags = beam_central_outcomes(arrays, rows)
    joint = (beam_outcome == SKY) & (ray_outcome == SKY)
    alpha = np.full(len(rows), np.nan)
    if np.any(joint):
        alpha[joint] = angle_between(
            np.asarray(arrays["SkyDirection"], dtype=float)[rows][joint],
            results["SkyDirection"][joint],
        )
    data = {
        "Found": found,
        "BeamOutcome": beam_outcome,
        "RayOutcome": ray_outcome,
        "BeamFlags": beam_flags,
        "RayFlags": crossing_flags(results, ray_outcome),
        "Alpha": alpha,
        "TimeDifference": (
            np.asarray(results["Time"], dtype=float)
            - np.asarray(arrays["Time"], dtype=float)[rows]
        ),
        "RayIndex": ray_index[rows],
        "SampleId": np.asarray(arrays["SampleId"]).astype(np.int64)[rows],
        "Offset": offsets,
    }
    central = np.all(offsets == 0.0, axis=1)
    return {
        "PlannedAnchors": int(len(request.anchors)),
        "All": _anchor_statistics(np.ones(len(rows), dtype=bool), data),
        "Central": _anchor_statistics(central, data),
        "OffCenter": _anchor_statistics(~central, data),
    }


def cross_quadrature(analyses: Sequence[QuadratureAnalysis]) -> List[Dict]:
    """Beam versus beam and ray versus ray across pairs of quadratures, over
    the parents that are complete in both (the ray-versus-ray change estimates
    the sensitivity of the finite reference quadrature). 'Skies' holds the
    conservative comparison, `INCLUSIVE` the inclusive one."""
    result = []
    for first in range(len(analyses)):
        for second in range(first + 1, len(analyses)):
            lhs, rhs = analyses[first], analyses[second]
            entry = {
                "Quadratures": [list(lhs.quadrature), list(rhs.quadrature)],
                "Skies": {},
                INCLUSIVE: {},
            }
            for variant, target in (
                (CONSERVATIVE, entry["Skies"]),
                (INCLUSIVE, entry[INCLUSIVE]),
            ):
                lhs_flux, rhs_flux = lhs.flux[variant], rhs.flux[variant]
                for sky in lhs_flux:
                    if sky not in rhs_flux:
                        continue
                    both = lhs_flux[sky]["Complete"] & rhs_flux[sky]["Complete"]
                    target[sky] = {
                        "Parents": int(np.sum(both)),
                        "BeamRelativeL2": relative_l2(
                            rhs_flux[sky]["FluxB"][both]
                            - lhs_flux[sky]["FluxB"][both],
                            rhs_flux[sky]["FluxB"][both],
                        ),
                        "RayRelativeL2": relative_l2(
                            rhs_flux[sky]["FluxR"][both]
                            - lhs_flux[sky]["FluxR"][both],
                            rhs_flux[sky]["FluxR"][both],
                        ),
                    }
            result.append(entry)
    return result


def analyze_validation(
    request: ValidationRequest,
    beam_set: BeamSet,
    lookup: ReferenceLookup,
    skies: Dict[str, Callable],
    quadrature_indices: Optional[Sequence[int]] = None,
    allow_partial: bool = False,
) -> Tuple[Dict, List[QuadratureAnalysis]]:
    """Run the analysis of every requested quadrature, the anchor control,
    the neighbor footprint comparison and the cross-quadrature comparison.
    Returns (summary, per-quadrature analyses)."""
    check_beams_for_request(request, beam_set)
    if quadrature_indices is None:
        quadrature_indices = range(len(request.quadratures))
    analyses = [
        analyze_quadrature(
            request, index, beam_set, lookup, skies, allow_partial=allow_partial
        )
        for index in quadrature_indices
    ]
    image = render_production(beam_set, white_sky, request.quadratures[0])
    footprint = neighbor_footprint_differences(image, request.parents)
    found, _ = lookup.get(request.launches)
    summary = {
        "Request": {
            "RayFingerprint": request.ray_fingerprint,
            "RequestDigest": request.request_digest,
            "Parents": int(len(request.parents)),
            "Launches": int(len(request.launches)),
            "LaunchesWithResults": int(np.sum(found)),
            "PlanningBeams": request.provenance,
        },
        "AnalysisBeams": beam_provenance(beam_set),
        "SameBeamsAsPlan": (
            beam_provenance(beam_set)["IdentityDigest"]
            == request.provenance.get("IdentityDigest")
        ),
        "ReferenceFiles": lookup.files,
        "DuplicateLaunches": lookup.num_duplicates,
        "Skies": list(skies),
        "Quadratures": {
            f"{a.quadrature[0]}x{a.quadrature[1]}": {
                "ProductionReplayCheck": a.production_check,
                "Groups": a.groups,
            }
            for a in analyses
        },
        "CrossQuadrature": cross_quadrature(analyses),
        "Anchors": analyze_anchors(request, beam_set, lookup),
        "NeighborFootprints": footprint,
        "Notes": [
            (
                "Targeted selection: these statistics describe the selected"
                " parents only and are not a full-frame error estimate."
            ),
            (
                "Masked parents are reported in the group 'masked' and excluded"
                " from all other groups."
            ),
            (
                "A fixed finite quadrature is not the exact pixel integral; the"
                " ray-versus-ray change across quadratures estimates its"
                " sensitivity."
            ),
            (
                "Primary statistics are conservative: reference crossings"
                " flagged ambiguous or grazing have uncertain visibility, leave"
                " the angular statistics and make the photometric estimates of"
                " their parents incomplete. 'Inclusive' keeps them as sky"
                " nodes; 'FlaggedCrossings' reports their counts and weights."
                " Both use the full Gaussian normalization."
            ),
            (
                "'Anchors' compares ordinary rays with the saved central"
                " geodesics at identical launches (integration discrepancy"
                " without extrapolation), apart from the node statistics."
            ),
        ],
    }
    return _jsonable(summary), analyses


def write_analysis(
    output_prefix: str,
    summary: Dict,
    analyses: Sequence[QuadratureAnalysis],
    write_nodes: bool = False,
) -> List[str]:
    """Write '<prefix>_summary.json', '<prefix>_parents.json' and, with
    'write_nodes', '<prefix>_nodes.h5'. Refuses to overwrite."""
    paths = [output_prefix + "_summary.json", output_prefix + "_parents.json"]
    if write_nodes:
        paths.append(output_prefix + "_nodes.h5")
    for path in paths:
        if os.path.exists(path):
            raise ValueError(
                f"The file '{path}' already exists. Choose a fresh output"
                " prefix."
            )
    _write_json(paths[0], summary)
    _write_json(
        paths[1],
        _jsonable(
            {
                f"{a.quadrature[0]}x{a.quadrature[1]}": a.parent_rows
                for a in analyses
            }
        ),
    )
    if write_nodes:
        with h5py.File(paths[2], "w-") as h5file:
            h5file.attrs["Outcomes"] = ",".join(OUTCOMES)
            for analysis in analyses:
                num_radial, num_azimuthal = analysis.quadrature
                group = h5file.create_group(
                    f"Quadrature{num_radial}x{num_azimuthal}"
                )
                for name, values in analysis.node_data.items():
                    group.create_dataset(name, data=np.asarray(values))
    return paths


# ---------------------------------------------------------------------------
# Planning driver
# ---------------------------------------------------------------------------


def plan_validation(
    beam_set: BeamSet,
    quadratures: Sequence[Tuple[int, int]] = ((NUM_RADIAL, NUM_AZIMUTHAL),),
    pixels: Sequence[Tuple[int, int]] = (),
    regions: Sequence[Tuple[int, int, int, int]] = (),
    normalized: Sequence[Tuple[float, float]] = (),
    select_extrapolation: bool = False,
    extrapolation_threshold: float = 2.0 * np.pi,
    weight_fraction: float = 0.1,
    selection_quadrature: Optional[Tuple[int, int]] = None,
    controls: Sequence[str] = (),
    elongated_max_extent: float = 0.05,
    anchors: bool = True,
    chunk_size: int = DEFAULT_CHUNK_SIZE,
    archived: Sequence[Tuple[str, int, int]] = (),
    population: bool = True,
    log=logger,
) -> Tuple[ValidationRequest, Dict]:
    """Offline planning: reproduce the production masks and extrapolation
    statistics of every quadrature, optionally compare archived images,
    select parents and build the request. Integrates nothing.

    Returns the request and a report (frame counts, masks, population
    statistics, archived-image checks, controls and normalized positions).
    """
    nx, ny = check_beam_metadata(beam_set.metadata)
    quadratures = tuple((int(a), int(b)) for a, b in quadratures)
    if selection_quadrature is None:
        selection_quadrature = quadratures[-1]
    selection_quadrature = tuple(int(n) for n in selection_quadrature)
    report = {"Frame": frame_statistics(beam_set), "Quadratures": {}}
    if report["Frame"]["Parents"] != nx * ny:
        raise ValueError(
            f"The beams cover {report['Frame']['Parents']} of the {nx * ny}"
            " pixels. Planning needs the complete frame (all ranks of batch"
            " 0) for the production masks and neighbor rules."
        )
    images = {}
    for quadrature in sorted(set(quadratures) | {selection_quadrature}):
        image = render_production(beam_set, white_sky, quadrature)
        images[quadrature] = image
        entry = {
            "Masks": {
                name: int(np.sum(mask)) for name, mask in image.masks.items()
            }
        }
        if population or (
            select_extrapolation and quadrature == selection_quadrature
        ):
            stats = population_extrapolation(
                image, extrapolation_threshold, weight_fraction
            )
            entry["Population"] = {
                key: stats[key]
                for key in (
                    "Threshold",
                    "WeightFraction",
                    "Masked",
                    "Unmasked",
                    "AnyAboveThreshold",
                    "WeightAboveFraction",
                )
            }
            entry["Population"]["HeavyParents"] = [
                [int(p % nx), int(p // nx)] for p in stats["HeavyParents"]
            ]
            images[quadrature] = (image, stats)
        report["Quadratures"][f"{quadrature[0]}x{quadrature[1]}"] = entry
    report["Archived"] = []
    for path, num_radial, num_azimuthal in archived:
        image = render_production(
            beam_set, texture_sky, (num_radial, num_azimuthal)
        )
        result = compare_archived_image(image, path)
        result["Quadrature"] = [num_radial, num_azimuthal]
        report["Archived"].append(result)

    def image_of(quadrature):
        value = images[quadrature]
        return value[0] if isinstance(value, tuple) else value

    selection = Selection()
    for x, y in pixels:
        if not (0 <= x < nx and 0 <= y < ny):
            raise ValueError(f"The pixel ({x}, {y}) is outside the image.")
        selection.add(x + nx * y, "pixel")
    if pixels:
        selection.criteria.append(
            {"Label": "pixel", "Pixels": [list(p) for p in pixels]}
        )
    for x0, y0, x1, y1 in regions:
        label = f"region:{x0},{y0}-{x1},{y1}"
        if not (0 <= x0 <= x1 < nx and 0 <= y0 <= y1 < ny):
            raise ValueError(f"The region {label} is outside the image.")
        for y in range(y0, y1 + 1):
            for x in range(x0, x1 + 1):
                selection.add(x + nx * y, label)
        selection.criteria.append(
            {"Label": label, "Rectangle": [x0, y0, x1, y1], "Inclusive": True}
        )
    report["Normalized"] = []
    for position in normalized:
        entry = normalized_pixel(position, (nx, ny))
        label = (
            f"normalized:{entry['Requested'][0]:g},{entry['Requested'][1]:g}"
        )
        selection.add(entry["RayIndex"], label)
        entry["Label"] = label
        report["Normalized"].append(entry)
        selection.criteria.append(entry)
    if select_extrapolation:
        _, stats = images[selection_quadrature]
        label = (
            f"extrapolation:D>{extrapolation_threshold:.6g},"
            f"w>{weight_fraction:g}@{selection_quadrature[0]}x"
            f"{selection_quadrature[1]}"
        )
        for parent in stats["HeavyParents"]:
            selection.add(int(parent), label)
        selection.criteria.append(
            {
                "Label": label,
                "Rule": (
                    "unmasked parents with sum(w_q for reconstructed sky"
                    " nodes with D_q > threshold) / W > fraction (strict)"
                ),
                "Count": int(len(stats["HeavyParents"])),
            }
        )
    report["Controls"] = []
    if controls:
        names = list(CONTROLS) if "all" in controls else list(controls)
        chosen = select_controls(
            image_of(selection_quadrature),
            names,
            elongated_max_extent=elongated_max_extent,
        )
        for control in chosen:
            report["Controls"].append(control)
            selection.criteria.append(
                dict(control, Label=f"control:{control['Control']}")
            )
            if control["RayIndex"] is None:
                log.warning(
                    f"No candidate for the control '{control['Control']}'."
                )
                continue
            selection.add(control["RayIndex"], f"control:{control['Control']}")
    request = build_request(
        beam_set,
        selection,
        quadratures=quadratures,
        anchors=anchors,
        chunk_size=chunk_size,
    )
    return request, _jsonable(report)


def summarize_plan_report(report: Dict) -> List[str]:
    """Lines of the offline reproduction summary (experiment A)."""
    frame = report["Frame"]
    lines = [
        f"Frame: {frame['Parents']} parents, {frame['Rows']} rows,"
        f" {frame['NineSampleParents']} nine-sample parents, batches"
        f" {frame['Batches']}"
    ]
    for name, entry in report["Quadratures"].items():
        masks = entry["Masks"]
        lines.append(
            f"Quadrature {name}: masked {masks['masked']}, unmasked"
            f" {sum(masks[k] for k in ('escaped', 'captured', 'mixed'))}"
            " (escaped "
            f"{masks['escaped']}, captured {masks['captured']}, mixed"
            f" {masks['mixed']}), needs subdivision"
            f" {masks['needs_subdivision']}"
        )
        if "Population" in entry:
            stats = entry["Population"]
            lines.append(
                f"  Unmasked parents with any D_q > {stats['Threshold']:.6g}:"
                f" {stats['AnyAboveThreshold']}; with more than"
                f" {stats['WeightFraction']:g} of the weight above it:"
                f" {stats['WeightAboveFraction']}"
            )
    for entry in report.get("Archived", []):
        lines.append(
            f"Archived {entry['File']} at {entry['Quadrature']}: mask"
            f" differences {entry['MaskDifferences']}, linear"
            f" {entry.get('linear')}"
        )
    for control in report.get("Controls", []):
        lines.append(
            f"Control {control['Control']}: "
            + (
                "none"
                if control["RayIndex"] is None
                else (
                    f"({control['X']}, {control['Y']}), score"
                    f" {control['Score']}"
                )
            )
            + f" [{control['Criterion']}]"
        )
    for entry in report.get("Normalized", []):
        lines.append(
            f"Normalized {entry['Requested']} -> pixel {entry['Pixel']},"
            f" pointing offset {entry['PointingOffsetPixels']} pixels"
        )
    return lines


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

# Options of 'render-black-hole' that fix the camera and background of the
# trace step
SCENE_OPTIONS = (
    "mass",
    "spin",
    "distance",
    "inclination",
    "azimuth",
    "bl_radial_direction",
    "velocity",
    "observer",
    "projection",
    "fov",
    "angular_extent",
    "resolution",
    "integration_time",
    "num_threads",
)


def _scene_options(function):
    """Add the scene options of 'render-black-hole' to a command."""
    import copy

    from spectre.Visualization.RenderBlackHole import render_black_hole_command

    params = [
        copy.copy(param)
        for param in render_black_hole_command.params
        if param.name in SCENE_OPTIONS
    ]
    if not hasattr(function, "__click_params__"):
        function.__click_params__ = []
    # 'click.command' reverses the list of decorated parameters
    function.__click_params__.extend(reversed(params))
    return function


def _load(replay_beams, beam_batch, frame=0) -> BeamSet:
    try:
        beam_set = load_beams(replay_beams, manifests=beam_batch, frame=frame)
    except ValueError as error:
        raise click.ClickException(str(error))
    for provenance in beam_set.provenance:
        logger.info(
            f"Beams {provenance.path}: batch {provenance.batch}, rank"
            f" {provenance.rank} of {provenance.num_ranks},"
            f" {provenance.num_rows} rows"
        )
    return beam_set


@click.group(name="validate-beams")
def validate_beams_command():
    """Validate the beam reconstruction with independently traced rays

    Three steps: 'plan' (offline: reproduce masks, select parents, write a
    request), 'trace' (integrate the reference rays of a request in chunks,
    resumable) and 'analyze' (offline: compare beams and rays at every
    quadrature node). See 'spectre.Visualization.BeamValidation'.
    """
    pass


_beam_files = [
    click.option(
        "--replay-beams",
        multiple=True,
        required=True,
        type=click.Path(exists=True, dir_okay=False),
        help="Beam files of the frame (all ranks of batch 0, and batches).",
    ),
    click.option(
        "--beam-batch",
        multiple=True,
        type=click.Path(exists=True, dir_okay=False),
        help="Manifests of completed refinement batches to include.",
    ),
]


def _with(options):
    def decorator(function):
        for option in reversed(options):
            function = option(function)
        return function

    return decorator


@validate_beams_command.command(name="plan")
@_with(_beam_files)
@click.option(
    "--quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    multiple=True,
    default=[(NUM_RADIAL, NUM_AZIMUTHAL)],
    show_default=True,
    metavar="NR NPHI",
    help="Production quadratures to request nodes of (repeat for several).",
)
@click.option(
    "--pixel",
    type=(int, int),
    multiple=True,
    metavar="X Y",
    help="Select a pixel (zero-based, right and down from the upper left).",
)
@click.option(
    "--region",
    type=(int, int, int, int),
    multiple=True,
    metavar="X0 Y0 X1 Y1",
    help="Select an inclusive rectangle of pixels.",
)
@click.option(
    "--normalized",
    type=(float, float),
    multiple=True,
    metavar="U V",
    help=(
        "Select the pixel containing the normalized image position (U, V) in"
        " [0, 1) (right, down), e.g. to match locations across resolutions."
        " The pointing difference to the pixel center is reported."
    ),
)
@click.option(
    "--select-extrapolation",
    is_flag=True,
    help=(
        "Select the unmasked parents with strictly more than"
        " '--weight-fraction' of the Gaussian weight on reconstructed sky"
        " nodes with D_q > '--extrapolation-threshold'."
    ),
)
@click.option(
    "--extrapolation-threshold",
    type=float,
    default=2.0 * np.pi,
    show_default="2 pi",
    help="Threshold on D_q in radians.",
)
@click.option("--weight-fraction", type=float, default=0.1, show_default=True)
@click.option(
    "--selection-quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    default=None,
    metavar="NR NPHI",
    help="Quadrature of the generated selections (default: the last one).",
)
@click.option(
    "--control",
    type=click.Choice(list(CONTROLS) + list(CONTROL_ALIASES) + ["all"]),
    multiple=True,
    help="Add a deterministic control parent (repeat for several).",
)
@click.option(
    "--elongated-max-extent",
    type=float,
    default=0.05,
    show_default=True,
    help="Largest R sigma_max (rad) of the 'elongated' control.",
)
@click.option(
    "--anchors/--no-anchors",
    default=True,
    show_default=True,
    help=(
        "Also trace ordinary rays at the saved samples of the selected"
        " parents (the numerical floor of the comparison)."
    ),
)
@click.option(
    "--chunk-size",
    type=click.IntRange(min=1),
    default=DEFAULT_CHUNK_SIZE,
    show_default=True,
)
@click.option(
    "--check-npz",
    type=(click.Path(exists=True, dir_okay=False), int, int),
    multiple=True,
    metavar="FILE NR NPHI",
    help="Compare an archived '_linear.npz' rendered at NR x NPHI.",
)
@click.option(
    "--population/--no-population",
    default=True,
    show_default=True,
    help="Report the extrapolation statistics of all unmasked parents.",
)
@click.option(
    "--cache",
    multiple=True,
    type=click.Path(),
    help="Reference result files or prefixes to count cache hits in.",
)
@click.option(
    "--request-file",
    type=click.Path(dir_okay=False),
    help="Write the request here (without it, a dry run).",
)
@click.option(
    "--report",
    type=click.Path(dir_okay=False),
    help="Write the planning report (JSON) here.",
)
def plan_command(
    replay_beams,
    beam_batch,
    quadrature,
    pixel,
    region,
    normalized,
    select_extrapolation,
    extrapolation_threshold,
    weight_fraction,
    selection_quadrature,
    control,
    elongated_max_extent,
    anchors,
    chunk_size,
    check_npz,
    population,
    cache,
    request_file,
    report,
):
    """Select parents and write a validation request, without tracing"""
    for path in (request_file, report):
        if path is not None and os.path.exists(path):
            raise click.ClickException(f"The file '{path}' already exists.")
    beam_set = _load(replay_beams, beam_batch)
    try:
        request, plan_report = plan_validation(
            beam_set,
            quadratures=quadrature,
            pixels=pixel,
            regions=region,
            normalized=normalized,
            select_extrapolation=select_extrapolation,
            extrapolation_threshold=extrapolation_threshold,
            weight_fraction=weight_fraction,
            selection_quadrature=selection_quadrature,
            controls=control,
            elongated_max_extent=elongated_max_extent,
            anchors=anchors,
            chunk_size=chunk_size,
            archived=check_npz,
            population=population,
        )
    except ValueError as error:
        raise click.ClickException(str(error))
    for line in summarize_plan_report(plan_report):
        logger.info(line)
    num_cached = None
    if cache:
        lookup = read_reference_files(
            cache, request.ray_fingerprint, strict=False
        )
        num_cached = int(np.sum(lookup.get(request.launches)[0]))
    for line in summarize_request(request, num_cached):
        logger.info(line)
    if report is not None:
        _write_json(report, plan_report)
        logger.info(f"Wrote the planning report {report}.")
    if request_file is not None:
        write_request(request, request_file)
        logger.info(f"Wrote the request file {request_file}.")
    logger.info("Planning only: nothing was traced.")


@validate_beams_command.command(name="trace")
@click.argument("request_file", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--output-prefix",
    "-o",
    required=True,
    help="Prefix of the result chunks '<prefix>_reference_chunk<c>.h5'.",
)
@click.option(
    "--max-launches",
    type=click.IntRange(min=0),
    help="Stop before a chunk whose integrations would exceed this total.",
)
@click.option(
    "--max-chunks",
    type=click.IntRange(min=0),
    help="Write at most this many new chunks in this call.",
)
@click.option(
    "--cache",
    multiple=True,
    type=click.Path(),
    help="Earlier result files or prefixes to copy identical launches from.",
)
@_scene_options
def trace_command(
    request_file, output_prefix, max_launches, max_chunks, cache, **scene
):
    """Trace the reference rays of a request (Kerr-Schild via Python)

    Give the same scene options as the 'render-black-hole --beams' run whose
    beams the request was planned from. The live configuration is compared
    with the request before any ray is integrated. Run again with the same
    prefix to continue or resume.
    """
    from dataclasses import replace

    from spectre.Visualization.RenderBlackHole import (
        _require_ray_tracer,
        scene_camera,
    )

    try:
        request = read_request(request_file)
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    mass, spin = scene["mass"], scene["spin"]
    camera = scene_camera(
        mass=mass,
        spin=spin,
        distance=scene["distance"],
        inclination=scene["inclination"],
        azimuth=scene["azimuth"],
        bl_radial_direction=scene["bl_radial_direction"],
        velocity=scene["velocity"],
        observer=scene["observer"],
        projection=scene["projection"],
        fov=scene["fov"],
        angular_extent=scene["angular_extent"],
        resolution=scene["resolution"],
    )

    def make_tracer():
        _require_ray_tracer()
        import spectre.RayTracer as ray_tracer

        ray_tracer.initialize(num_threads=scene["num_threads"])
        background = ray_tracer.KerrSchild(mass=mass, spin=[0.0, 0.0, spin])
        live_camera = replace(camera, mass=mass, spin=spin).make_camera(
            integration_time=scene["integration_time"]
        )
        return ReferenceRayTracer(background, live_camera, request.metadata)

    for line in summarize_request(request):
        logger.info(line)
    try:
        result = execute_request(
            request,
            make_tracer,
            output_prefix,
            max_launches=max_launches,
            max_chunks=max_chunks,
            cache=cache,
        )
    except ValueError as error:
        raise click.ClickException(str(error))
    logger.info(
        f"Stopped: {result.stopping_reason}. Wrote chunks"
        f" {result.completed_chunks}, reused existing chunks"
        f" {len(result.reused_chunks)}, remaining chunks"
        f" {len(result.remaining_chunks)}. Integrated {result.num_integrated}"
        f" ordinary rays in {result.num_calls} 'trace_reference_rays' calls"
        f" ({result.num_probes} configuration checks, 0 tangent solves),"
        f" copied {result.num_copied} rows from the cache, in"
        f" {result.elapsed:.1f} s. Peak memory: {result.peak_memory}."
    )


@validate_beams_command.command(name="analyze")
@click.argument("request_file", type=click.Path(exists=True, dir_okay=False))
@_with(_beam_files)
@click.option(
    "--reference",
    multiple=True,
    required=True,
    type=click.Path(),
    help="Reference result files or prefixes (repeatable).",
)
@click.option(
    "--sky",
    type=click.Choice(list(SKIES)),
    multiple=True,
    default=list(SKIES),
    show_default=True,
    help="Skies to evaluate both estimates against.",
)
@click.option(
    "--quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    multiple=True,
    metavar="NR NPHI",
    help="Analyze only these requested quadratures (default all).",
)
@click.option(
    "--allow-partial",
    is_flag=True,
    help="Report parents with missing reference rays (with their weight).",
)
@click.option("--output-prefix", "-o", required=True)
@click.option(
    "--write-nodes",
    is_flag=True,
    help="Also write the per-node data '<prefix>_nodes.h5'.",
)
def analyze_command(
    request_file,
    replay_beams,
    beam_batch,
    reference,
    sky,
    quadrature,
    allow_partial,
    output_prefix,
    write_nodes,
):
    """Compare beam and ray estimates offline, without tracing"""
    try:
        request = read_request(request_file)
        beam_set = _load(replay_beams, beam_batch, frame=request.frame)
        lookup = read_reference_files(reference, request.ray_fingerprint)
        indices = None
        if quadrature:
            indices = [request.quadratures.index(tuple(q)) for q in quadrature]
        summary, analyses = analyze_validation(
            request,
            beam_set,
            lookup,
            {name: SKIES[name] for name in sky},
            quadrature_indices=indices,
            allow_partial=allow_partial,
        )
        paths = write_analysis(output_prefix, summary, analyses, write_nodes)
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    for name, entry in summary["Quadratures"].items():
        all_parents = entry["Groups"].get("all", {})
        for variant, group in (
            (CONSERVATIVE, all_parents),
            (INCLUSIVE, all_parents.get(INCLUSIVE, {})),
        ):
            angle = group.get("Angle", {})
            logger.info(
                f"Quadrature {name} ({variant.lower()}):"
                f" {group.get('CompleteParents')} of {group.get('Parents')}"
                " unmasked parents complete; mean disagreement"
                f" {group.get('MeanDisagreement')}; angle RMS"
                f" {angle.get('RMS')}, p95 {angle.get('P95')}, max"
                f" {angle.get('Max')} rad"
            )
            for sky_name, flux in group.get("Flux", {}).items():
                logger.info(
                    f"  {sky_name}: flux relative L2 {flux['RelativeL2']}, max"
                    f" |dF| {flux['MaxAbsError']}, decomposition residual"
                    f" {flux['DecompositionResidual']}"
                )
        flagged = all_parents.get("FlaggedCrossings", {})
        logger.info(
            "  Flagged reference crossings (nodes, summed weight fraction): "
            + ", ".join(
                f"{key} {value['Nodes']} / {value['WeightFractionSum']:.3g}"
                for key, value in flagged.items()
            )
        )
        logger.info(
            f"  Production replay check: {entry['ProductionReplayCheck']}"
        )
    for subset in ("Central", "OffCenter"):
        anchors = summary["Anchors"][subset]
        angle = anchors[CONSERVATIVE]["Angle"]
        times = anchors[CONSERVATIVE]["TimeDifference"]
        logger.info(
            f"Anchors {subset}: {anchors['WithReference']} of"
            f" {anchors['Anchors']} traced, capture/escape disagreements"
            f" {anchors['CaptureEscapeDisagreements']['Total']}, jointly"
            f" escaped {anchors['JointlyEscaped']} (flagged"
            f" {anchors['Flagged']['Any']}); angle median {angle['Median']},"
            f" RMS {angle['RMS']}, p95 {angle['P95']}, max {angle['Max']}"
            f" rad; |dt| max {times['MaxAbs']}"
        )
    logger.info(f"Cross-quadrature: {summary['CrossQuadrature']}")
    logger.info("Wrote " + ", ".join(paths) + ". Nothing was traced.")
