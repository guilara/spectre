# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Can saved neighboring beams improve the rendering? An offline comparison.

The production renderer (`RenderBeams.render_beams`) gives every node p_q of
the Gaussian filter disk of a parent pixel P to the nearest saved sample of P
itself. The outer nodes of the disk (up to two output pixels away) can be much
closer to a launch of another pixel. This opt-in study measures, at the nodes
of saved validation requests (`BeamValidation`), what changes when each node
uses the nearest saved launch anywhere in the frame, and whether one launch
predicts the nearby launches. It never integrates a ray, initializes a camera
or background, reads volume data, requests samples or changes production
output: the predictions use the saved beam tables only, and the independently
traced reference rays of the request (matched by the original requested
launch) are used for scoring only.

Coordinates. Zero-based pixel indices (x, y) from the top left, right and
down positive, RayIndex = x + N_x y. The launch of sample s of parent H is at
x_s = X_H + o_s in pixel units, with X_H = (x_H, y_H) and the saved offset
o_s (the pixel-center convention of the camera is common to all launches, so
it cancels in differences). Node q of parent P is at x_q = X_P + p_q.

Methods, from the beam geometry alone:

- A, 'Production': `RenderBeams.beam_node_diagnostics`, unchanged (nearest
  sample of P, ties to the lowest SampleId). Checked against `render_beams`.
- B, 'Nearest': s(q) = argmin_s |delta_qs|^2 over all saved samples of the
  frame, delta_qs = (p_q - o_s) + (X_P - X_H) (the production subtraction,
  plus the integer parent shift, so a sample of P has bitwise the production
  distance and B can't be farther than A). Exact ties prefer the target
  parent, then the smaller RayIndex and SampleId. The search covers every
  parent H with |X_H - X_P|_inf <= max_q (|p_q|_inf + |delta_A,q|) + max_s
  |o_s|_inf, a superset of all samples not farther than A's owner. Selection
  is by position only: a captured winner contributes zero, an invalid winner
  stays unknown. The owner's own n, oriented basis, S and displaced A give
  d_q = T_s delta_qs and n_b = n_s cos|d| + e_a d_a sin|d| / |d|
  (`RenderBeams.sky_point`). Both methods use the target parent's production
  solid angle, and the target keeps its production mask.
- C, local consistency of B's owners (a diagnostic, not a flux estimate): for
  each owner s, up to `num_neighbors` nearest distinct saved positions t
  within `neighbor_radius` output pixels (not coincident with s, any status).
  For two valid escaped samples, epsilon_st is the angle between the
  forward prediction of s at x_t and the saved n_t, epsilon_ts the reverse
  (with t's own map), and the pair residual is their maximum. Opposite
  visibilities, invalid neighbors and unavailable maps are counted. A
  captured or invalid owner, or one without angular pairs, has an undefined
  (NaN) residual, never zero.

Scoring against the reference rays of the request (`compare_nodes`): for
each method the visibility combinations, angles on jointly trusted sky (own
support and the paired support where A, B and the reference all have
trusted directions), and the linear flux F = Omega sum_q w_q v_q I(n_q) / W
for several skies, in the conservative (flagged crossings uncertain) and
inclusive variants of `BeamValidation`.

Projections: 'Perspective(OpeningAngle)' and 'Spherical(AngularExtent)'.
A 360-degree spherical frame is periodic horizontally (nearest periodic
image for distances and displacements), never vertically. Spherical frames
that reach a pole are rejected.
"""

import hashlib
import logging
import math
import os
import time
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import click
import h5py
import numpy as np

from spectre.Visualization.BeamRefinement import BeamSet, _write_json
from spectre.Visualization.BeamValidation import (
    _VISIBILITY_KNOWN,
    _VISIBLE,
    ANCHOR_DISTANCE_BINS,
    CONSERVATIVE,
    EXTENT_BINS,
    FLAGGED_CROSSING,
    INCLUSIVE,
    NODE_COLUMNS,
    OUTCOMES,
    SKIES,
    ReferenceLookup,
    ValidationRequest,
    _beam_files,
    _edge_parents,
    _evaluate,
    _jsonable,
    _load,
    _peak_memory,
    _with,
    angle_between,
    angular_statistics,
    beam_outcomes,
    beam_provenance,
    check_beams_for_request,
    compare_archived_image,
    compare_nodes,
    neighbor_footprint_differences,
    read_reference_files,
    read_request,
    reference_outcomes,
    relative_l2,
    render_production,
    texture_sky,
    weighted_quantile,
    white_sky,
)
from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    SAMPLE_CLASSES,
    BeamImage,
    _pixel_groups,
    _sample_classes,
    beam_node_diagnostics,
    quadrature_nodes,
    sky_point,
    wraps_horizontally,
)

logger = logging.getLogger(__name__)

STUDY_SCHEMA = "SpECTRE beam neighbor-owner study"
# 2: bin totals and owner counts, closure checks, open-ended footprint bin
STUDY_VERSION = 2
PRODUCTION, NEAREST = "Production", "Nearest"
METHODS = (PRODUCTION, NEAREST)
DEFAULT_NUM_NEIGHBORS = 4
DEFAULT_NEIGHBOR_RADIUS = 1.0
# Largest relative difference of the replayed production flux from
# `render_beams` (the same floating-point operations, so 0 in practice)
CONTROL_TOLERANCE = 1e-12
# Descriptive bins (radians) of the consistency residual. All descriptive
# bins are [e_0, e_1], then (e_i, e_{i+1}], and an 'undefined' bin for NaN
# (`bin_codes`)
RESIDUAL_BINS = (0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, np.inf)
# Descriptive bins of the transported footprint difference (in [0, sqrt 2]
# for positive semidefinite shapes, so the last bin is open-ended)
FOOTPRINT_BINS = (0.0, 0.1, 0.3, 0.6, 0.9, np.inf)
# Relative tolerance of the closure of binned counts and normalized Gaussian
# weights (sums of up to millions of weight fractions)
CLOSURE_TOLERANCE = 1e-12
# Descriptive bins of the weight fraction of a parent without a defined
# consistency residual (the first bin holds the parents where it is zero)
UNDEFINED_WEIGHT_BINS = (0.0, 1e-12, 0.25, 0.5, 0.75, 1.0)
# Outcome of a node whose owner shares its launch position with a sample of
# the opposite visibility (escaped vs captured), in the conservative variant:
# the uncertain-visibility outcome of `BeamValidation`, so `compare_nodes`
# counts it under 'UncertainVisibilityWeight' and the parent is incomplete
UNCERTAIN_OUTCOME = FLAGGED_CROSSING
# Production masks of a parent, as bits of the 'mask codes'
MASK_REASONS = (
    "failed",
    "time_limit_reached",
    "unavailable",
    "missing",
    "needs_subdivision",
)
SUPPORTED_PROJECTIONS = (
    "Perspective(OpeningAngle)",
    "Spherical(AngularExtent)",
)
# Status of the local consistency of an owner
CONSISTENCY_STATUS = (
    "ok",
    "captured_owner",
    "invalid_owner",
    "no_neighbors",
    "no_angular_pairs",
)
# Change of a parent's flux error from A to B
FLUX_CHANGES = (
    "improved",
    "unchanged",
    "worsened",
    "newly_incomplete",
    "newly_complete",
    "incomplete",
)
_ESCAPED_CLASS = SAMPLE_CLASSES.index("escaped")
_CAPTURED_CLASS = SAMPLE_CLASSES.index("captured")
_NUM_WORST = 5


# ---------------------------------------------------------------------------
# Frame index
# ---------------------------------------------------------------------------


def projection_wraps(metadata: Dict) -> bool:
    """Whether the frame is periodic horizontally (a 360-degree spherical
    projection). Raises `ValueError` for projections this study doesn't
    support and for spherical frames that reach a pole, where pixel
    coordinates are singular."""
    projection = str(metadata.get("Projection", ""))
    if projection not in SUPPORTED_PROJECTIONS:
        raise ValueError(
            f"The projection '{projection}' isn't supported by the neighbor"
            f" study (supported: {list(SUPPORTED_PROJECTIONS)})."
        )
    if projection.startswith("Spherical"):
        longitudes = float(metadata.get("ProjectionParameter0", np.nan))
        latitudes = float(metadata.get("ProjectionParameter1", np.nan))
        if not (np.isfinite(longitudes) and np.isfinite(latitudes)):
            raise ValueError(
                "The spherical frame has an unknown angular extent"
                f" ({longitudes}, {latitudes})."
            )
        if latitudes >= 180.0:
            raise ValueError(
                f"The spherical frame spans {latitudes} degrees of latitude"
                " and reaches a pole, where pixel coordinates are singular."
                " The neighbor study doesn't support it."
            )
        if longitudes > 360.0 and not np.isclose(longitudes, 360.0):
            raise ValueError(
                f"The spherical frame spans {longitudes} > 360 degrees of"
                " longitude."
            )
    return bool(wraps_horizontally(metadata))


@dataclass(frozen=True)
class FrameIndex:
    """The saved samples of a complete frame, for spatial searches.

    Attributes:
      rows, footprints: `BeamImage.rows` (sorted by (RayIndex, SampleId)) and
        `BeamImage.footprints`.
      classes: Sample class of each row (`SAMPLE_CLASSES`).
      resolution: (N_x, N_y).
      wrap: Periodic horizontally.
      first, count: First row and number of rows of each pixel.
      column, line: Pixel (x, y) of each row.
      max_offset: max_s |o_s|_inf.
      mask_code: Production mask bits of each pixel (`MASK_REASONS`).
    """

    rows: Dict[str, np.ndarray]
    footprints: Dict[str, np.ndarray]
    classes: np.ndarray
    resolution: Tuple[int, int]
    wrap: bool
    first: np.ndarray
    count: np.ndarray
    column: np.ndarray
    line: np.ndarray
    max_offset: float
    mask_code: np.ndarray


def mask_names(code: int) -> List[str]:
    """The production masks of a mask code."""
    return [name for bit, name in enumerate(MASK_REASONS) if code & (1 << bit)]


def frame_index(image: BeamImage) -> FrameIndex:
    """Index the samples of a rendered frame (any sky or quadrature: the rows,
    footprints and masks don't depend on them). Raises `ValueError` if a
    pixel has no sample or the projection isn't supported."""
    ny, nx = image.pixel_solid_angle.shape
    wrap = projection_wraps(image.metadata)
    rows = image.rows
    classes = _sample_classes(rows, image.footprints)
    pixels, first, counts = _pixel_groups(rows)
    if len(pixels) != nx * ny:
        raise ValueError(
            f"The beams cover {len(pixels)} of the {nx * ny} pixels; the"
            " neighbor study needs the complete frame."
        )
    first_of = np.full(nx * ny, -1, dtype=np.int64)
    count_of = np.zeros(nx * ny, dtype=np.int64)
    first_of[pixels] = first
    count_of[pixels] = counts
    ray_index = rows["RayIndex"]
    offsets = rows["PixelOffset"]
    mask_code = np.zeros(nx * ny, dtype=np.int64)
    for bit, name in enumerate(MASK_REASONS):
        mask_code[np.asarray(image.masks[name]).reshape(-1)] |= 1 << bit
    return FrameIndex(
        rows=rows,
        footprints=image.footprints,
        classes=classes,
        resolution=(nx, ny),
        wrap=wrap,
        first=first_of,
        count=count_of,
        column=ray_index % nx,
        line=ray_index // nx,
        max_offset=float(np.max(np.abs(offsets))) if len(offsets) else 0.0,
        mask_code=mask_code,
    )


def _window_rows(
    index: FrameIndex, column: int, line: int, half_width: int
) -> np.ndarray:
    """Rows of all pixels within Chebyshev distance 'half_width' of the
    pixel (column, line), wrapping horizontally if the frame is periodic."""
    nx, ny = index.resolution
    shifts = np.arange(-half_width, half_width + 1)
    columns = column + shifts
    if index.wrap:
        columns = np.unique(columns % nx)
    else:
        columns = columns[(columns >= 0) & (columns < nx)]
    lines = line + shifts
    lines = lines[(lines >= 0) & (lines < ny)]
    pixels = (lines[:, np.newaxis] * nx + columns[np.newaxis, :]).reshape(-1)
    starts = index.first[pixels]
    counts = index.count[pixels]
    total = int(np.sum(counts))
    if total == 0:
        return np.zeros(0, dtype=np.int64)
    within = np.arange(total) - np.repeat(np.cumsum(counts) - counts, counts)
    return np.repeat(starts, counts) + within


def _displacements(
    index: FrameIndex, local, column: int, line: int, candidates
) -> np.ndarray:
    """x - x_c (k, c, 2) for the points x = X + local (k, 2) of pixel
    (column, line) and the saved positions x_c of the candidate rows:
    (local - o_c) + (X - X_c), with the nearest horizontal periodic image in a
    periodic frame. For a candidate of the same pixel this is bitwise the
    production difference local - o_c."""
    nx = index.resolution[0]
    local = np.asarray(local, dtype=float).reshape(-1, 2)
    base = (
        local[:, np.newaxis, :]
        - index.rows["PixelOffset"][candidates][np.newaxis, :, :]
    )
    shift_x = (column - index.column[candidates]).astype(float)
    shift_y = (line - index.line[candidates]).astype(float)
    dx = base[..., 0] + shift_x[np.newaxis, :]
    if index.wrap:
        for period in (-nx, nx):
            alternative = base[..., 0] + (shift_x + period)[np.newaxis, :]
            dx = np.where(np.abs(alternative) < np.abs(dx), alternative, dx)
    dy = base[..., 1] + shift_y[np.newaxis, :]
    return np.stack([dx, dy], axis=-1)


def _equal_directions(lhs, rhs) -> np.ndarray:
    lhs = np.asarray(lhs, dtype=float)
    rhs = np.asarray(rhs, dtype=float)
    return np.all((lhs == rhs) | (np.isnan(lhs) & np.isnan(rhs)), axis=-1)


# ---------------------------------------------------------------------------
# Owners and predictions (beam geometry only)
# ---------------------------------------------------------------------------


def nearest_owners(
    index: FrameIndex, parents, nodes, bound_distance2=None
) -> Dict[str, np.ndarray]:
    """The saved sample nearest to each node (p, q) of each parent.

    Arguments:
      index: The frame (`frame_index`).
      parents: Target parents P (p,).
      nodes: Node offsets p_q (q, 2).
      bound_distance2: |delta|^2 of a known owner of each node (p, q), e.g.
        production's. The search covers every sample at most that far (see
        the module documentation). None restricts the search to the samples
        of the target parent (the production rule).

    Returns (p, q) arrays: Row, Delta (p, q, 2), Distance2, TieCount (samples
    at exactly the minimal distance), CoincidentCount (other samples at
    exactly the winner's position), TieConflict (a tied sample of another
    class), CoincidentContradiction (a coincident sample of another class or
    direction), CoincidentVisibilityConflict (a coincident sample of the
    opposite visibility: one escaped and one captured).
    """
    rows = index.rows
    ray_index = rows["RayIndex"]
    sample_id = rows["SampleId"]
    directions = rows["SkyDirection"]
    parents = np.asarray(parents, dtype=np.int64).reshape(-1)
    nodes = np.asarray(nodes, dtype=float).reshape(-1, 2)
    num_parents, num_nodes = len(parents), len(nodes)
    nx = index.resolution[0]
    shape = (num_parents, num_nodes)
    result = {
        "Row": np.zeros(shape, dtype=np.int64),
        "Delta": np.zeros(shape + (2,)),
        "Distance2": np.zeros(shape),
        "TieCount": np.zeros(shape, dtype=np.int64),
        "CoincidentCount": np.zeros(shape, dtype=np.int64),
        "TieConflict": np.zeros(shape, dtype=bool),
        "CoincidentContradiction": np.zeros(shape, dtype=bool),
        "CoincidentVisibilityConflict": np.zeros(shape, dtype=bool),
    }
    if num_nodes == 0:
        return result
    node_reach = np.max(np.abs(nodes), axis=1)
    every_node = np.arange(num_nodes)
    for p, target in enumerate(parents):
        target = int(target)
        column, line = target % nx, target // nx
        if bound_distance2 is None:
            start = int(index.first[target])
            candidates = np.arange(start, start + int(index.count[target]))
        else:
            reach = (
                float(np.max(node_reach + np.sqrt(bound_distance2[p])))
                + index.max_offset
            )
            if not np.isfinite(reach):
                raise ValueError(
                    f"The search bound of parent {target} isn't finite."
                )
            # A superset: the parents within the (rounded-up) bound
            candidates = _window_rows(
                index, column, line, int(np.floor(reach + 1e-9))
            )
        if len(candidates) == 0:
            raise ValueError(f"No saved samples near parent {target}.")
        displacement = _displacements(index, nodes, column, line, candidates)
        squared = np.sum(displacement**2, axis=-1)
        order = np.lexsort(
            (
                sample_id[candidates],
                ray_index[candidates],
                ray_index[candidates] != target,
            )
        )
        rank = np.empty(len(candidates), dtype=np.int64)
        rank[order] = np.arange(len(candidates))
        minimum = np.min(squared, axis=1)
        tied = squared == minimum[:, np.newaxis]
        choice = np.argmin(
            np.where(tied, rank[np.newaxis, :], len(candidates)), axis=1
        )
        chosen = candidates[choice]
        chosen_delta = displacement[every_node, choice]
        # Coincidence is a property of the two samples, independent of the
        # node: (o_w - o_c) + (X_w - X_c) = 0, as in `local_consistency`
        same_position = np.zeros((num_nodes, len(candidates)), dtype=bool)
        for winner in np.unique(chosen):
            relative = _displacements(
                index,
                rows["PixelOffset"][winner],
                int(index.column[winner]),
                int(index.line[winner]),
                candidates,
            )[0]
            same_position[chosen == winner] = np.all(relative == 0.0, axis=-1)
        other_class = (
            index.classes[candidates][np.newaxis, :]
            != index.classes[chosen][:, np.newaxis]
        )
        other_direction = ~_equal_directions(
            directions[candidates][np.newaxis, :, :],
            directions[chosen][:, np.newaxis, :],
        )
        result["Row"][p] = chosen
        result["Delta"][p] = chosen_delta
        result["Distance2"][p] = minimum
        result["TieCount"][p] = np.sum(tied, axis=1)
        result["CoincidentCount"][p] = np.sum(same_position, axis=1) - 1
        result["TieConflict"][p] = np.any(tied & other_class, axis=1)
        result["CoincidentContradiction"][p] = np.any(
            same_position & (other_class | other_direction), axis=1
        )
        visibility = _sample_visibility(index, candidates)
        chosen_visibility = visibility[choice]
        opposite = (
            (visibility[np.newaxis, :] >= 0)
            & (chosen_visibility[:, np.newaxis] >= 0)
            & (visibility[np.newaxis, :] != chosen_visibility[:, np.newaxis])
        )
        result["CoincidentVisibilityConflict"][p] = np.any(
            same_position & opposite, axis=1
        )
    return result


def predict_nodes(
    index: FrameIndex, owner, delta
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Forward predictions of owners at displacements: the class, the
    tangent displacement d = T_s delta, D = |d| and n_b (NaN unless the
    owner is a valid escape), with the arithmetic of `render_beams`."""
    owner = np.asarray(owner, dtype=np.int64)
    shape = owner.shape
    flat_owner = owner.reshape(-1)
    flat_delta = np.asarray(delta, dtype=float).reshape(-1, 2)
    node_class = index.classes[flat_owner]
    escaped = node_class == _ESCAPED_CLASS
    displacement = np.full((len(flat_owner), 2), np.nan)
    direction = np.full((len(flat_owner), 3), np.nan)
    if np.any(escaped):
        row = flat_owner[escaped]
        displacement[escaped] = np.einsum(
            "rab,rb->ra", index.footprints["SkyMap"][row], flat_delta[escaped]
        )
        direction[escaped] = sky_point(
            index.rows["SkyDirection"][row],
            index.footprints["Basis"][row],
            displacement[escaped],
        )
    return (
        node_class.reshape(shape),
        displacement.reshape(shape + (2,)),
        np.linalg.norm(displacement, axis=-1).reshape(shape),
        direction.reshape(shape + (3,)),
    )


@dataclass(frozen=True)
class OwnerGeometry:
    """Owners and predictions of one method at the nodes (p, q).

    Attributes: owner row, its RayIndex (the donor parent) and SampleId, its
    offset o_s, delta = x_q - x_s (pixels), |delta|^2, the sample class and
    the outcome code (`OUTCOMES`), d, D = |d|, n_b, the footprint flags of
    the owner, the donor's production mask code, and the tie diagnostics of
    `nearest_owners`, including 'visibility_conflict' (the owner shares its
    launch position with a sample of the opposite visibility).
    """

    owner_row: np.ndarray
    ray_index: np.ndarray
    sample_id: np.ndarray
    owner_offset: np.ndarray
    delta: np.ndarray
    distance2: np.ndarray
    node_class: np.ndarray
    outcome: np.ndarray
    displacement: np.ndarray
    extent: np.ndarray
    direction: np.ndarray
    degenerate: np.ndarray
    unresolved: np.ndarray
    donor_mask: np.ndarray
    tie_count: np.ndarray
    coincident_count: np.ndarray
    tie_conflict: np.ndarray
    coincident_contradiction: np.ndarray
    visibility_conflict: np.ndarray


# ---------------------------------------------------------------------------
# Local consistency (C)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class LocalConsistency:
    """Local consistency of saved samples with their nearest neighbors (see
    the module documentation). Per owner (k,): rows, status
    (`CONSISTENCY_STATUS`), neighbor counts, the min/median/max pair
    residual (NaN unless 'ok'), opposite-visibility counts and the nearest
    opposite-visibility distance (NaN if none). 'pairs' lists every pair."""

    owner_rows: np.ndarray
    status: np.ndarray
    num_neighbors: np.ndarray
    num_angular_pairs: np.ndarray
    residual_min: np.ndarray
    residual_median: np.ndarray
    residual_max: np.ndarray
    num_opposite: np.ndarray
    nearest_opposite: np.ndarray
    num_same_class: np.ndarray
    num_invalid: np.ndarray
    num_unavailable_map: np.ndarray
    num_parity_changes: np.ndarray
    num_coincident: np.ndarray
    num_duplicate_positions: np.ndarray
    pairs: Dict[str, np.ndarray]
    max_neighbors: int
    radius: float

    def position(self, rows) -> np.ndarray:
        """Index of each row in `owner_rows` (they must be present)."""
        rows = np.asarray(rows, dtype=np.int64)
        where = np.searchsorted(self.owner_rows, rows)
        if np.any(where >= len(self.owner_rows)) or np.any(
            self.owner_rows[np.minimum(where, len(self.owner_rows) - 1)] != rows
        ):
            raise ValueError("Rows without a consistency diagnostic.")
        return where


def _sample_visibility(index: FrameIndex, rows) -> np.ndarray:
    """1 for escaped (with or without derivatives), 0 for captured, -1 if
    the visibility is unknown (failed, time limit, outside background)."""
    status = index.rows["RayStatus"][rows]
    return np.where(status == ESCAPED, 1, np.where(status == CAPTURED, 0, -1))


_PAIR_FIELDS = (
    ("OwnerRow", np.int64),
    ("NeighborRow", np.int64),
    ("Distance", float),
    ("EpsilonForward", float),
    ("EpsilonReverse", float),
    ("EpsilonPair", float),
    ("ExtentForward", float),
    ("ExtentReverse", float),
    ("ParityOwner", float),
    ("ParityNeighbor", float),
    ("Angular", bool),
    ("OppositeVisibility", bool),
    ("SameClass", bool),
    ("InvalidNeighbor", bool),
    ("UnavailableMap", bool),
)


def local_consistency(
    index: FrameIndex,
    owner_rows,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    radius: float = DEFAULT_NEIGHBOR_RADIUS,
) -> LocalConsistency:
    """Local consistency of the given samples (C, see the module
    documentation). Neighbors are the nearest distinct saved positions within
    'radius' output pixels that don't coincide with the owner, ties to the
    smaller RayIndex and SampleId; a neighbor at the position of a nearer one
    is a duplicate and skipped."""
    if int(num_neighbors) != num_neighbors or num_neighbors < 1:
        raise ValueError(f"Need at least one neighbor, got {num_neighbors}.")
    if not radius > 0.0:
        raise ValueError(f"The neighbor radius must be positive, got {radius}.")
    num_neighbors = int(num_neighbors)
    rows = index.rows
    ray_index = rows["RayIndex"]
    sample_id = rows["SampleId"]
    offsets = rows["PixelOffset"]
    sky_map = index.footprints["SkyMap"]
    basis = index.footprints["Basis"]
    parity = index.footprints["Parity"]
    n = rows["SkyDirection"]
    owner_rows = np.unique(np.asarray(owner_rows, dtype=np.int64).reshape(-1))
    num_owners = len(owner_rows)
    nan = np.full(num_owners, np.nan)
    counts = {
        name: np.zeros(num_owners, dtype=np.int64)
        for name in (
            "neighbors",
            "angular",
            "opposite",
            "same",
            "invalid",
            "unavailable",
            "parity",
            "coincident",
            "duplicate",
        )
    }
    status = np.zeros(num_owners, dtype=np.int64)
    residual_min = nan.copy()
    residual_median = nan.copy()
    residual_max = nan.copy()
    nearest_opposite = nan.copy()
    pairs = {name: [] for name, _ in _PAIR_FIELDS}
    for k, owner in enumerate(owner_rows):
        column, line = int(index.column[owner]), int(index.line[owner])
        own_offset = offsets[owner]
        half_width = int(
            np.floor(
                radius
                + index.max_offset
                + float(np.max(np.abs(own_offset)))
                + 1e-9
            )
        )
        candidates = _window_rows(index, column, line, half_width)
        candidates = candidates[candidates != owner]
        # x_t - x_s, the exact negative of the displacement from t to s
        delta = -_displacements(
            index, own_offset[np.newaxis], column, line, candidates
        )[0]
        squared = np.sum(delta**2, axis=-1)
        coincident = squared == 0.0
        counts["coincident"][k] = int(np.sum(coincident))
        inside = ~coincident & (squared <= radius**2)
        candidates, delta, squared = (
            candidates[inside],
            delta[inside],
            squared[inside],
        )
        order = np.lexsort(
            (sample_id[candidates], ray_index[candidates], squared)
        )
        candidates, delta, squared = (
            candidates[order],
            delta[order],
            squared[order],
        )
        chosen = []
        seen = set()
        for i in range(len(candidates)):
            key = (float(delta[i, 0]) + 0.0, float(delta[i, 1]) + 0.0)
            if key in seen:
                counts["duplicate"][k] += 1
                continue
            seen.add(key)
            chosen.append(i)
            if len(chosen) == num_neighbors:
                break
        chosen = np.asarray(chosen, dtype=np.int64)
        neighbors, delta, squared = (
            candidates[chosen],
            delta[chosen].reshape(-1, 2),
            squared[chosen],
        )
        num = len(neighbors)
        counts["neighbors"][k] = num
        owner_class = index.classes[owner]
        neighbor_class = index.classes[neighbors]
        owner_visibility = int(_sample_visibility(index, owner))
        neighbor_visibility = _sample_visibility(index, neighbors)
        known = (owner_visibility >= 0) & (neighbor_visibility >= 0)
        opposite = known & (neighbor_visibility != owner_visibility)
        same = known & (neighbor_visibility == owner_visibility)
        invalid = neighbor_visibility < 0
        both_escaped = (owner_visibility == 1) & (neighbor_visibility == 1)
        unavailable = both_escaped & (
            (owner_class != _ESCAPED_CLASS) | (neighbor_class != _ESCAPED_CLASS)
        )
        angular = (owner_class == _ESCAPED_CLASS) & (
            neighbor_class == _ESCAPED_CLASS
        )
        forward = np.full(num, np.nan)
        reverse = np.full(num, np.nan)
        extent_forward = np.full(num, np.nan)
        extent_reverse = np.full(num, np.nan)
        if np.any(angular):
            t = neighbors[angular]
            d_forward = np.einsum("ab,kb->ka", sky_map[owner], delta[angular])
            predicted = sky_point(
                np.broadcast_to(n[owner], (len(t), 3)),
                np.broadcast_to(basis[owner], (len(t), 2, 3)),
                d_forward,
            )
            forward[angular] = angle_between(predicted, n[t])
            extent_forward[angular] = np.linalg.norm(d_forward, axis=-1)
            d_reverse = np.einsum("kab,kb->ka", sky_map[t], -delta[angular])
            predicted = sky_point(n[t], basis[t], d_reverse)
            reverse[angular] = angle_between(
                predicted, np.broadcast_to(n[owner], (len(t), 3))
            )
            extent_reverse[angular] = np.linalg.norm(d_reverse, axis=-1)
        pair = np.maximum(forward, reverse)
        owner_parity = np.full(num, parity[owner])
        neighbor_parity = parity[neighbors]
        parity_change = (
            np.isfinite(owner_parity)
            & np.isfinite(neighbor_parity)
            & (owner_parity != neighbor_parity)
        )
        counts["angular"][k] = int(np.sum(angular))
        counts["opposite"][k] = int(np.sum(opposite))
        counts["same"][k] = int(np.sum(same))
        counts["invalid"][k] = int(np.sum(invalid))
        counts["unavailable"][k] = int(np.sum(unavailable))
        counts["parity"][k] = int(np.sum(parity_change))
        if np.any(opposite):
            nearest_opposite[k] = float(np.sqrt(np.min(squared[opposite])))
        if owner_class == _CAPTURED_CLASS:
            status[k] = CONSISTENCY_STATUS.index("captured_owner")
        elif owner_class != _ESCAPED_CLASS:
            status[k] = CONSISTENCY_STATUS.index("invalid_owner")
        elif num == 0:
            status[k] = CONSISTENCY_STATUS.index("no_neighbors")
        elif not np.any(angular):
            status[k] = CONSISTENCY_STATUS.index("no_angular_pairs")
        else:
            status[k] = CONSISTENCY_STATUS.index("ok")
            values = pair[angular]
            residual_min[k] = float(np.min(values))
            residual_median[k] = float(np.median(values))
            residual_max[k] = float(np.max(values))
        for name, values in (
            ("OwnerRow", np.full(num, owner)),
            ("NeighborRow", neighbors),
            ("Distance", np.sqrt(squared)),
            ("EpsilonForward", forward),
            ("EpsilonReverse", reverse),
            ("EpsilonPair", pair),
            ("ExtentForward", extent_forward),
            ("ExtentReverse", extent_reverse),
            ("ParityOwner", owner_parity),
            ("ParityNeighbor", neighbor_parity),
            ("Angular", angular),
            ("OppositeVisibility", opposite),
            ("SameClass", same),
            ("InvalidNeighbor", invalid),
            ("UnavailableMap", unavailable),
        ):
            pairs[name].append(np.asarray(values))
    pair_arrays = {
        name: (
            np.concatenate(pairs[name]).astype(dtype)
            if pairs[name]
            else np.zeros(0, dtype=dtype)
        )
        for name, dtype in _PAIR_FIELDS
    }
    return LocalConsistency(
        owner_rows=owner_rows,
        status=status,
        num_neighbors=counts["neighbors"],
        num_angular_pairs=counts["angular"],
        residual_min=residual_min,
        residual_median=residual_median,
        residual_max=residual_max,
        num_opposite=counts["opposite"],
        nearest_opposite=nearest_opposite,
        num_same_class=counts["same"],
        num_invalid=counts["invalid"],
        num_unavailable_map=counts["unavailable"],
        num_parity_changes=counts["parity"],
        num_coincident=counts["coincident"],
        num_duplicate_positions=counts["duplicate"],
        pairs=pair_arrays,
        max_neighbors=num_neighbors,
        radius=float(radius),
    )


def check_consistency_residuals(consistency: LocalConsistency) -> None:
    """Raises unless every status is a `CONSISTENCY_STATUS` and the residuals
    (min, median, max) are finite and non-negative exactly for the 'ok'
    owners and NaN for every other status. Negative residuals are rejected
    explicitly: they would fall below the first descriptive bin."""
    status = np.asarray(consistency.status)
    unknown = (status < 0) | (status >= len(CONSISTENCY_STATUS))
    if np.any(unknown):
        raise ValueError(
            f"{int(np.sum(unknown))} owner(s) have an unknown consistency"
            f" status: {np.unique(status[unknown]).tolist()}."
        )
    ok = status == CONSISTENCY_STATUS.index("ok")
    for name in ("residual_min", "residual_median", "residual_max"):
        values = np.asarray(getattr(consistency, name), dtype=float)
        negative = values < 0.0
        if np.any(negative):
            raise ValueError(
                f"{int(np.sum(negative))} owner(s) have a negative {name}"
                f" (smallest {float(np.min(values[negative]))!r}): residuals"
                " are angles in [0, pi]."
            )
        undefined_ok = ok & ~np.isfinite(values)
        defined_other = ~ok & ~np.isnan(values)
        if np.any(undefined_ok) or np.any(defined_other):
            raise ValueError(
                f"The {name} must be finite exactly for the 'ok' owners and"
                f" NaN otherwise: {int(np.sum(undefined_ok))} 'ok' owner(s)"
                f" without and {int(np.sum(defined_other))} other owner(s)"
                " with a value."
            )


# ---------------------------------------------------------------------------
# Geometry of the study (no reference)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class StudyGeometry:
    """A, B and C at the nodes of the target parents of one quadrature, from
    the beams alone. 'checks' holds the production owner check, the nearest
    distance invariant and the C-leaves-B-unchanged check; 'digest' is the
    SHA-256 of every assignment, prediction and diagnostic."""

    quadrature: Tuple[int, int]
    parents: np.ndarray
    nodes: np.ndarray
    weights: np.ndarray
    solid_angle: np.ndarray
    target_mask: np.ndarray
    outside_frame: np.ndarray
    across_seam: np.ndarray
    production: OwnerGeometry
    nearest: OwnerGeometry
    consistency: LocalConsistency
    residual_median: np.ndarray
    residual_max: np.ndarray
    consistency_status: np.ndarray
    checks: Dict
    digest: str


def _digest(arrays: Dict[str, np.ndarray]) -> str:
    digest = hashlib.sha256(b"BeamNeighborGeometry v1\n")
    for name in sorted(arrays):
        values = np.asarray(arrays[name])
        if values.dtype.kind == "f":
            finite = np.isfinite(values)
            digest.update(np.ascontiguousarray(finite).tobytes())
            values = np.where(finite, values, 0.0).astype("<f8") + 0.0
        elif values.dtype.kind == "b":
            values = values.astype("<i1")
        else:
            values = values.astype("<i8")
        digest.update(f"{name} {values.shape}\n".encode())
        digest.update(np.ascontiguousarray(values).tobytes())
    return digest.hexdigest()


def _beam_flux(weights, direction, solid_angle, sky) -> np.ndarray:
    """Omega sum_q w_q I(n_q) / W over the nodes with a direction."""
    values = _evaluate(sky, direction, 3)
    return (
        np.einsum("q,pqc->pc", weights, values)
        / np.sum(weights)
        * np.asarray(solid_angle)[:, np.newaxis]
    )


def _nearest_snapshot(nearest: OwnerGeometry, weights, solid_angle) -> Dict:
    snapshot = {
        name: np.array(getattr(nearest, name), copy=True)
        for name in (
            "owner_row",
            "delta",
            "distance2",
            "node_class",
            "outcome",
            "displacement",
            "direction",
        )
    }
    snapshot["white_flux"] = _beam_flux(
        weights, nearest.direction, solid_angle, white_sky
    )
    return snapshot


def _same_snapshot(lhs: Dict, rhs: Dict) -> bool:
    return all(
        np.array_equal(
            lhs[name], rhs[name], equal_nan=lhs[name].dtype.kind == "f"
        )
        for name in lhs
    )


def study_geometry(
    image: BeamImage,
    index: FrameIndex,
    parents,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
) -> StudyGeometry:
    """A, B and C at the nodes of the image's quadrature for the target
    parents. Uses the beams only: no reference ray can influence it."""
    nx, ny = index.resolution
    parents = np.asarray(parents, dtype=np.int64).reshape(-1)
    num_radial, num_azimuthal, _ = image.quadrature
    diagnostics = beam_node_diagnostics(image, parents)
    nodes, weights = diagnostics.nodes, diagnostics.weights
    if np.any(diagnostics.owner_row < 0):
        raise ValueError("A target parent has no saved sample.")
    rows = index.rows

    # A: production, unchanged; the restricted search must reproduce it
    production_delta = nodes[np.newaxis] - diagnostics.owner_offset
    production_distance2 = np.sum(production_delta**2, axis=-1)
    restricted = nearest_owners(index, parents, nodes)
    owner_mismatches = int(np.sum(restricted["Row"] != diagnostics.owner_row))
    target_mask = index.mask_code[parents]
    production = OwnerGeometry(
        owner_row=diagnostics.owner_row,
        ray_index=np.repeat(parents[:, np.newaxis], len(nodes), axis=1),
        sample_id=diagnostics.sample_id,
        owner_offset=diagnostics.owner_offset,
        delta=production_delta,
        distance2=production_distance2,
        node_class=diagnostics.node_class,
        outcome=beam_outcomes(diagnostics.node_class),
        displacement=diagnostics.displacement,
        extent=diagnostics.extent,
        direction=diagnostics.direction,
        degenerate=diagnostics.degenerate,
        unresolved=diagnostics.unresolved,
        donor_mask=np.repeat(target_mask[:, np.newaxis], len(nodes), axis=1),
        tie_count=restricted["TieCount"],
        coincident_count=restricted["CoincidentCount"],
        tie_conflict=restricted["TieConflict"],
        coincident_contradiction=restricted["CoincidentContradiction"],
        visibility_conflict=restricted["CoincidentVisibilityConflict"],
    )

    # B: nearest saved launch of the frame
    search = nearest_owners(index, parents, nodes, production_distance2)
    owner = search["Row"]
    node_class, displacement, extent, direction = predict_nodes(
        index, owner, search["Delta"]
    )
    nearest = OwnerGeometry(
        owner_row=owner,
        ray_index=rows["RayIndex"][owner],
        sample_id=rows["SampleId"][owner],
        owner_offset=rows["PixelOffset"][owner],
        delta=search["Delta"],
        distance2=search["Distance2"],
        node_class=node_class,
        outcome=beam_outcomes(node_class),
        displacement=displacement,
        extent=extent,
        direction=direction,
        degenerate=index.footprints["Degenerate"][owner],
        unresolved=index.footprints["Unresolved"][owner],
        donor_mask=index.mask_code[rows["RayIndex"][owner]],
        tie_count=search["TieCount"],
        coincident_count=search["CoincidentCount"],
        tie_conflict=search["TieConflict"],
        coincident_contradiction=search["CoincidentContradiction"],
        visibility_conflict=search["CoincidentVisibilityConflict"],
    )
    increase = search["Distance2"] - production_distance2
    unchanged = owner == diagnostics.owner_row
    unchanged_angle = (
        angle_between(direction[unchanged], diagnostics.direction[unchanged])
        if np.any(unchanged)
        else np.zeros(0)
    )
    unchanged_angle = unchanged_angle[np.isfinite(unchanged_angle)]

    # B before and after C: C must leave B (and its flux) exactly unchanged
    snapshot = _nearest_snapshot(nearest, weights, diagnostics.solid_angle)
    consistency = local_consistency(
        index, owner, num_neighbors=num_neighbors, radius=neighbor_radius
    )
    unchanged_by_consistency = _same_snapshot(
        snapshot,
        _nearest_snapshot(nearest, weights, diagnostics.solid_angle),
    )
    check_consistency_residuals(consistency)
    position = consistency.position(owner.reshape(-1)).reshape(owner.shape)
    residual_median = consistency.residual_median[position]
    residual_max = consistency.residual_max[position]
    status = consistency.status[position]

    x = (parents % nx)[:, np.newaxis] + nodes[np.newaxis, :, 0]
    y = (parents // nx)[:, np.newaxis] + nodes[np.newaxis, :, 1]
    outside_x = (x < -0.5) | (x > nx - 0.5)
    outside_y = (y < -0.5) | (y > ny - 0.5)
    outside = outside_y | (outside_x & (not index.wrap))
    across_seam = outside_x & index.wrap

    checks = {
        "ProductionOwnerCheck": {
            "Nodes": int(owner.size),
            "Mismatches": owner_mismatches,
        },
        "DistanceInvariant": {
            "Nodes": int(owner.size),
            "Violations": int(np.sum(increase > 0.0)),
            "MaxIncrease": float(np.max(increase, initial=-np.inf)),
        },
        "UnchangedOwners": {
            "Nodes": int(np.sum(unchanged)),
            "MaxAngleToProduction": float(np.max(unchanged_angle, initial=0.0)),
            "BitwiseEqual": bool(
                np.all(
                    _equal_directions(
                        direction[unchanged], diagnostics.direction[unchanged]
                    )
                )
            ),
        },
        "ConsistencyLeavesNearestUnchanged": unchanged_by_consistency,
    }
    digest = _digest(
        {
            "Parents": parents,
            "ProductionRow": production.owner_row,
            "ProductionDirection": production.direction,
            "NearestRow": nearest.owner_row,
            "NearestDelta": nearest.delta,
            "NearestDirection": nearest.direction,
            "NearestClass": nearest.node_class,
            "NearestVisibilityConflict": nearest.visibility_conflict,
            "ConsistencyOwners": consistency.owner_rows,
            "ConsistencyStatus": consistency.status,
            "ResidualMedian": consistency.residual_median,
            "ResidualMax": consistency.residual_max,
            "PairEpsilon": consistency.pairs["EpsilonPair"],
        }
    )
    return StudyGeometry(
        quadrature=(int(num_radial), int(num_azimuthal)),
        parents=parents,
        nodes=nodes,
        weights=weights,
        solid_angle=diagnostics.solid_angle,
        target_mask=target_mask,
        outside_frame=outside,
        across_seam=across_seam,
        production=production,
        nearest=nearest,
        consistency=consistency,
        residual_median=residual_median,
        residual_max=residual_max,
        consistency_status=status,
        checks=checks,
        digest=digest,
    )


# ---------------------------------------------------------------------------
# Scoring helpers
# ---------------------------------------------------------------------------


def variant_outcomes(owners: OwnerGeometry, variant: str) -> np.ndarray:
    """The outcomes of a method in an analysis variant. Conservative: a node
    whose owner shares its launch position with a sample of the opposite
    visibility is uncertain (`UNCERTAIN_OUTCOME`), like a flagged reference
    crossing. Inclusive: the owner's own outcome (the tie rule decides)."""
    if variant == CONSERVATIVE:
        return np.where(
            owners.visibility_conflict, UNCERTAIN_OUTCOME, owners.outcome
        )
    if variant == INCLUSIVE:
        return owners.outcome
    raise ValueError(f"Unknown analysis variant '{variant}'.")


def visibility_changes(
    weights, production_outcome, nearest_outcome, ray_outcome
):
    """Per parent, on the nodes where A, B and the reference all know the
    visibility: the weight fractions (of W) of those nodes, of the nodes B
    corrects (A wrong, B right), newly misclassifies (A right, B wrong) and
    leaves wrong."""
    weights = np.asarray(weights, dtype=float)
    total = np.sum(weights)
    a = np.asarray(production_outcome)
    b = np.asarray(nearest_outcome)
    r = np.asarray(ray_outcome)
    common = _VISIBILITY_KNOWN[a] & _VISIBILITY_KNOWN[b] & _VISIBILITY_KNOWN[r]
    a_right = _VISIBLE[a] == _VISIBLE[r]
    b_right = _VISIBLE[b] == _VISIBLE[r]

    def fraction(mask):
        return np.sum(np.where(common & mask, weights, 0.0), axis=-1) / total

    return {
        "CommonKnownWeight": fraction(np.ones_like(common)),
        "CorrectedWeight": fraction(~a_right & b_right),
        "NewlyMisclassifiedWeight": fraction(a_right & ~b_right),
        "StillWrongWeight": fraction(~a_right & ~b_right),
    }


def paired_angles(
    weights, production_joint, production_alpha, nearest_joint, nearest_alpha
) -> Dict:
    """Angles of A and B on their common support: the nodes (p, q) where A,
    B and the reference all have trusted directions (each method's
    'JointValid'). Node weights are w_q / W, summed over parents, so A and B
    are normalized by the same common weight. Also the weight B gains and
    loses relative to A's support."""
    a_joint = np.asarray(production_joint, dtype=bool)
    b_joint = np.asarray(nearest_joint, dtype=bool)
    fractions = np.broadcast_to(
        np.asarray(weights, dtype=float) / np.sum(weights), a_joint.shape
    )
    common = a_joint & b_joint

    def stats(alpha):
        result = angular_statistics(
            np.asarray(alpha)[common], fractions[common]
        )
        result.pop("ArgMax")
        return result

    return {
        "Nodes": int(np.sum(common)),
        "WeightFractionSum": float(np.sum(fractions[common])),
        PRODUCTION: stats(production_alpha),
        NEAREST: stats(nearest_alpha),
        "GainedWeightFractionSum": float(np.sum(fractions[b_joint & ~a_joint])),
        "LostWeightFractionSum": float(np.sum(fractions[a_joint & ~b_joint])),
    }


def _error_norm(difference) -> np.ndarray:
    """Per parent: the norm over the channels (NaN if incomplete)."""
    return np.linalg.norm(np.asarray(difference, dtype=float), axis=-1)


def _relative_error(difference, reference) -> Optional[float]:
    """|difference| / |reference| over the channels; None for a zero or
    non-finite reference norm (undefined)."""
    difference = np.asarray(difference, dtype=float)
    reference = np.asarray(reference, dtype=float)
    norm = float(np.linalg.norm(reference))
    if not (np.all(np.isfinite(difference)) and np.isfinite(norm)):
        return None
    if not norm > 0.0:
        return None
    return float(np.linalg.norm(difference) / norm)


def _relative_errors(differences, references) -> np.ndarray:
    """`_relative_error` of each parent, NaN where undefined."""
    result = [
        _relative_error(difference, reference)
        for difference, reference in zip(differences, references)
    ]
    return np.array(
        [np.nan if value is None else value for value in result], dtype=float
    )


def flux_change(complete_a, complete_b, error_a, error_b, same_owners):
    """Change class (`FLUX_CHANGES`) of each parent's flux error from A to
    B. Parents whose nodes all keep their owner are unchanged."""
    result = []
    for a, b, ea, eb, same in zip(
        complete_a, complete_b, error_a, error_b, same_owners
    ):
        if a and b:
            if same or eb == ea:
                result.append("unchanged")
            elif eb < ea:
                result.append("improved")
            else:
                result.append("worsened")
        elif a:
            result.append("newly_incomplete")
        elif b:
            result.append("newly_complete")
        else:
            result.append("incomplete")
    return result


def _weighted_summary(values, weights) -> Dict:
    values = np.asarray(values, dtype=float).reshape(-1)
    weights = np.asarray(weights, dtype=float).reshape(-1)
    finite = np.isfinite(values)
    if not np.any(finite):
        return {"Count": 0, "Median": None, "P95": None, "Max": None}
    return {
        "Count": int(np.sum(finite)),
        "Median": weighted_quantile(values[finite], weights[finite], 0.5),
        "P95": weighted_quantile(values[finite], weights[finite], 0.95),
        "Max": float(np.max(values[finite])),
    }


def bin_codes(values, edges, name: str = "value") -> np.ndarray:
    """The descriptive bin of each value: 0 for edges[0] <= v <= edges[1], i
    for edges[i] < v <= edges[i + 1] (i >= 1), and len(edges) - 1, the
    'undefined' bin, for NaN. Every value is in exactly one bin: a value
    outside [edges[0], edges[-1]] (e.g. a negative residual, or -inf) is
    rejected, and +inf is only accepted if the last edge is +inf. The edges
    must increase strictly from a finite first edge."""
    edges = np.asarray(edges, dtype=float)
    if (
        edges.ndim != 1
        or len(edges) < 2
        or not np.isfinite(edges[0])
        or np.any(np.isnan(edges))
        # Also rejects a repeated +inf (inf - inf is NaN)
        or not np.all(np.diff(edges) > 0.0)
    ):
        raise ValueError(
            "Bin edges must increase strictly from a finite first edge, got"
            f" {edges.tolist()}."
        )
    values = np.asarray(values, dtype=float)
    undefined = np.isnan(values)
    below = ~undefined & (values < edges[0])
    if np.any(below):
        raise ValueError(
            f"{int(np.sum(below))} {name} value(s) below the first bin edge"
            f" {edges[0]!r} (smallest {float(np.min(values[below]))!r})."
        )
    above = ~undefined & (values > edges[-1])
    if np.any(above):
        raise ValueError(
            f"{int(np.sum(above))} {name} value(s) above the last bin edge"
            f" {edges[-1]!r} (largest {float(np.max(values[above]))!r})."
        )
    # side='left': edges[c] < v <= edges[c + 1] for c = index - 1, and
    # v = edges[0] gives -1, which joins the closed first bin
    codes = np.searchsorted(edges, np.where(undefined, edges[0], values)) - 1
    codes = np.maximum(codes, 0)
    return np.where(undefined, len(edges) - 1, codes).astype(np.int64)


def check_bin_closure(
    bins,
    num_values: int,
    total_weight: Optional[float] = None,
    name: str = "value",
    count_key: str = "Nodes",
) -> float:
    """Raises unless the bins hold all 'num_values' values (each once, as
    `bin_codes` guarantees) and, if 'total_weight' is given, their summed
    'WeightFractionSum' equals it within `CLOSURE_TOLERANCE` (relative, or
    absolute below one). Returns the absolute weight closure error."""
    count = sum(int(entry[count_key]) for entry in bins)
    if count != num_values:
        raise ValueError(
            f"The {name} bins hold {count} of {num_values} values."
        )
    if total_weight is None:
        return 0.0
    binned = math.fsum(entry["WeightFractionSum"] for entry in bins)
    error = abs(binned - total_weight)
    if not error <= CLOSURE_TOLERANCE * max(1.0, abs(total_weight)):
        raise ValueError(
            f"The {name} bins hold a weight fraction of {binned!r}, not"
            f" {total_weight!r}."
        )
    return error


def _bin_bounds(edges) -> List[Tuple]:
    """(Low, High) of each bin of `bin_codes`, (None, None) for undefined."""
    return list(zip(edges[:-1], edges[1:])) + [(None, None)]


def _binned(values, edges, statistics, name, count_key, total_weight=None):
    """The shared descriptive binning: `bin_codes`, the bounds and
    'statistics(inside)' of each bin, and `check_bin_closure`."""
    values = np.asarray(values, dtype=float).reshape(-1)
    codes = bin_codes(values, edges, name)
    bins = [
        {"Low": low, "High": high, **statistics(codes == code)}
        for code, (low, high) in enumerate(_bin_bounds(edges))
    ]
    check_bin_closure(bins, len(values), total_weight, name, count_key)
    return bins


def _weight_bin(inside, weight_fractions, owners=None) -> Dict:
    """Node count, summed weight fraction and (with 'owners', one owner row
    per node) the number of distinct owners of the nodes 'inside'."""
    result = {
        "Nodes": int(np.sum(inside)),
        "WeightFractionSum": float(np.sum(weight_fractions[inside])),
    }
    if owners is not None:
        result["Owners"] = int(len(np.unique(owners[inside])))
    return result


def binned_weights(values, weight_fractions, owners, edges, name="value"):
    """`bin_codes` of a per-node quantity with the node count, the summed
    weight fraction and the distinct owners of each bin (no reference)."""
    weight_fractions = np.asarray(weight_fractions, dtype=float).reshape(-1)
    owners = np.asarray(owners).reshape(-1)
    return _binned(
        values,
        edges,
        lambda inside: _weight_bin(inside, weight_fractions, owners),
        name,
        "Nodes",
        math.fsum(weight_fractions),
    )


def weight_totals(num_parents: int, weight_fractions, owners) -> Dict:
    """Node count, distinct owners and total normalized Gaussian weight of
    the nodes of 'num_parents' parents. Every parent's weight fractions add
    up to one, so raises unless the total is 'num_parents' within
    `CLOSURE_TOLERANCE`."""
    weight_fractions = np.asarray(weight_fractions, dtype=float).reshape(-1)
    total = math.fsum(weight_fractions)
    error = abs(total - num_parents)
    if not error <= CLOSURE_TOLERANCE * max(1.0, float(num_parents)):
        raise ValueError(
            f"The normalized Gaussian weights of {num_parents} parents add"
            f" up to {total!r}."
        )
    return {
        "Parents": int(num_parents),
        "Nodes": int(len(weight_fractions)),
        "Owners": int(len(np.unique(np.asarray(owners).reshape(-1)))),
        "WeightFractionSum": total,
        "ClosureError": error,
    }


def _node_bin(
    inside, weight_fractions, alpha, joint, disagree, unknown, owners=None
):
    stats = angular_statistics(
        alpha[inside & joint], weight_fractions[inside & joint]
    )
    stats.pop("ArgMax")
    return {
        **_weight_bin(inside, weight_fractions, owners),
        "JointNodes": int(np.sum(inside & joint)),
        "Angle": stats,
        "DisagreementWeightSum": float(
            np.sum(weight_fractions[inside & disagree])
        ),
        "UnknownVisibilityWeightSum": float(
            np.sum(weight_fractions[inside & unknown])
        ),
    }


def _node_arrays(weight_fractions, alpha, joint, disagree, unknown):
    return (
        np.asarray(weight_fractions, dtype=float).reshape(-1),
        np.asarray(alpha, dtype=float).reshape(-1),
        np.asarray(joint, dtype=bool).reshape(-1),
        np.asarray(disagree, dtype=bool).reshape(-1),
        np.asarray(unknown, dtype=bool).reshape(-1),
    )


def binned_node_errors(
    values,
    weight_fractions,
    alpha,
    joint,
    disagree,
    unknown,
    edges,
    owners=None,
    name="value",
) -> List[Dict]:
    """Descriptive bins (`bin_codes`) of a per-node quantity and an
    'undefined' bin for NaN values: node counts, summed weight fractions,
    distinct owners (with 'owners'), the angles on jointly trusted sky (the
    method and the reference have directions), and the summed weight
    fractions of visibility disagreements and of unknown or uncertain
    visibility. Checks the closure of counts and weights."""
    arrays = _node_arrays(weight_fractions, alpha, joint, disagree, unknown)
    if owners is not None:
        owners = np.asarray(owners).reshape(-1)
    return _binned(
        values,
        edges,
        lambda inside: _node_bin(inside, *arrays, owners),
        name,
        "Nodes",
        math.fsum(arrays[0]),
    )


def categorical_node_errors(
    codes,
    names,
    weight_fractions,
    alpha,
    joint,
    disagree,
    unknown,
    owners=None,
) -> Dict[str, Dict]:
    """The statistics of `binned_node_errors` for each category code (an
    index into 'names'), e.g. the consistency status of the owner. Every
    code must be a category, and the counts and weights must close."""
    codes = np.asarray(codes).reshape(-1)
    unknown_codes = (codes < 0) | (codes >= len(names))
    if np.any(unknown_codes):
        raise ValueError(
            f"{int(np.sum(unknown_codes))} node(s) have a code outside the"
            f" {len(names)} categories: {np.unique(codes[unknown_codes])}."
        )
    arrays = _node_arrays(weight_fractions, alpha, joint, disagree, unknown)
    if owners is not None:
        owners = np.asarray(owners).reshape(-1)
    result = {
        name: _node_bin(codes == code, *arrays, owners)
        for code, name in enumerate(names)
    }
    check_bin_closure(
        result.values(), len(codes), math.fsum(arrays[0]), "category"
    )
    return result


def binned_parent_errors(
    values, disagreement, relative_errors, edges, name="value"
):
    """Descriptive bins (`bin_codes`) of a per-parent quantity: counts, mean
    visibility disagreement and the median and maximum relative flux error
    per sky. Checks that every parent is in one bin."""

    def statistics(inside):
        entry = {
            "Parents": int(np.sum(inside)),
            "MeanDisagreement": _finite_mean(
                np.asarray(disagreement, dtype=float)[inside]
            ),
            "RelativeFluxError": {},
        }
        for sky, errors in relative_errors.items():
            errors = np.asarray(errors, dtype=float)[inside]
            errors = errors[np.isfinite(errors)]
            entry["RelativeFluxError"][sky] = {
                "Parents": int(len(errors)),
                "Median": float(np.median(errors)) if len(errors) else None,
                "Max": float(np.max(errors)) if len(errors) else None,
            }
        return entry

    return _binned(values, edges, statistics, name, "Parents")


def _finite_mean(values) -> Optional[float]:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return float(np.mean(values)) if len(values) else None


def _finite_max(values) -> Optional[float]:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return float(np.max(values)) if len(values) else None


# ---------------------------------------------------------------------------
# Analysis of one quadrature
# ---------------------------------------------------------------------------


def _request_node_table(
    request: ValidationRequest, quadrature_index: int
) -> np.ndarray:
    """The node table (p, q, columns) of one quadrature, checked against the
    production nodes and weights (bitwise) and the parents."""
    quadrature = request.quadratures[quadrature_index]
    parents = request.parents
    nodes, weights = quadrature_nodes(
        quadrature[0], quadrature[1], request.filter_radius
    )
    table = request.node_table(quadrature_index)
    if len(table) != len(parents) * len(nodes):
        raise ValueError("The request's node table is incomplete.")
    table = table.reshape(len(parents), len(nodes), len(NODE_COLUMNS))
    if not np.array_equal(
        table[:, :, 0], np.repeat(parents[:, None], len(nodes), axis=1)
    ) or not np.array_equal(
        table[:, :, 2], np.tile(np.arange(len(nodes)), (len(parents), 1))
    ):
        raise ValueError("The request's node table doesn't match its parents.")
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
    return table


def production_replay_check(
    geometry: StudyGeometry,
    images: Dict[str, BeamImage],
    skies: Dict[str, Callable],
) -> Dict:
    """A's flux from the diagnostics against `render_beams` at the unmasked
    target parents, for each sky."""
    result = {}
    for name, image in images.items():
        nx = image.pixel_solid_angle.shape[1]
        ny = image.pixel_solid_angle.shape[0]
        linear = image.linear.reshape(nx * ny, -1)[geometry.parents]
        masked = image.masks["masked"].reshape(-1)[geometry.parents]
        valid = ~masked & np.all(np.isfinite(linear), axis=1)
        values = _evaluate(
            skies[name], geometry.production.direction, linear.shape[1]
        )
        flux = (
            np.einsum("q,pqc->pc", geometry.weights, values)
            / np.sum(geometry.weights)
            * geometry.solid_angle[:, np.newaxis]
        )
        difference = np.abs(linear - flux)[valid]
        result[name] = {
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
    return result


@dataclass
class QuadratureStudy:
    """The study of one quadrature: per-parent rows, groups, checks, the
    geometry and per-node data."""

    quadrature: Tuple[int, int]
    parent_rows: List[Dict]
    groups: Dict[str, Dict]
    checks: Dict
    geometry: StudyGeometry
    node_data: Dict[str, np.ndarray]


def analyze_quadrature(
    request: ValidationRequest,
    quadrature_index: int,
    beam_set: BeamSet,
    lookup: ReferenceLookup,
    skies: Dict[str, Callable],
    index: Optional[FrameIndex] = None,
    allow_partial: bool = False,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
) -> QuadratureStudy:
    """A, B and C at the nodes of one quadrature of a request, scored against
    the reference rays of the original requested launches.

    The geometry (`study_geometry`) is computed first from the beams alone;
    the reference results are joined afterwards by the request's node
    launches. Raises `ValueError` if the production control fails (A must
    reproduce `render_beams`), if the request doesn't match the production
    nodes, or if reference results are missing without 'allow_partial'.
    """
    quadrature = request.quadratures[quadrature_index]
    nx, ny = request.resolution
    parents = request.parents
    table = _request_node_table(request, quadrature_index)
    skies = dict(skies)
    if not skies:
        raise ValueError("Give at least one sky.")
    images = {
        name: render_production(beam_set, sky, quadrature)
        for name, sky in skies.items()
    }
    # Rows, footprints and masks don't depend on the sky
    white_image = next(iter(images.values()))
    if index is None:
        index = frame_index(white_image)
    geometry = study_geometry(
        white_image,
        index,
        parents,
        num_neighbors=num_neighbors,
        neighbor_radius=neighbor_radius,
    )
    replay = production_replay_check(geometry, images, skies)
    failures = {
        name: check
        for name, check in replay.items()
        if not check["MaxRelDifference"] <= CONTROL_TOLERANCE
    }
    if geometry.checks["ProductionOwnerCheck"]["Mismatches"] != 0:
        failures["owners"] = geometry.checks["ProductionOwnerCheck"]
    if geometry.checks["DistanceInvariant"]["Violations"] != 0:
        failures["distance"] = geometry.checks["DistanceInvariant"]
    if failures:
        raise ValueError(
            "The production control failed at quadrature"
            f" {quadrature[0]} x {quadrature[1]}: {failures}. The"
            " comparative metrics are not interpreted."
        )

    # Only now: the reference rays of the original requested launches
    weights = geometry.weights
    num_nodes = len(weights)
    shape = (len(parents), num_nodes)
    launches = table[:, :, [0, 3, 4]].reshape(-1, 3)
    found, results = lookup.get(launches)
    if not np.all(found) and not allow_partial:
        raise ValueError(
            f"{int(np.sum(~found))} of {len(found)} node launches of quadrature"
            f" {quadrature[0]} x {quadrature[1]} have no reference result."
            " Give the complete reference results, or report the missing"
            " weight with '--allow-partial'. Nothing is traced."
        )
    ray_outcomes = {
        CONSERVATIVE: (
            reference_outcomes(results, found, conservative=True).reshape(shape)
        ),
        INCLUSIVE: reference_outcomes(results, found).reshape(shape),
    }
    ray_direction = results["SkyDirection"].reshape(len(parents), num_nodes, 3)
    methods = {PRODUCTION: geometry.production, NEAREST: geometry.nearest}
    beam_outcome = {
        variant: {
            method: variant_outcomes(owners, variant)
            for method, owners in methods.items()
        }
        for variant in ray_outcomes
    }
    comparisons = {
        variant: {
            method: {
                name: compare_nodes(
                    weights,
                    beam_outcome[variant][method],
                    owners.direction,
                    ray_outcome,
                    ray_direction,
                    geometry.solid_angle,
                    sky=sky,
                )
                for name, sky in skies.items()
            }
            for method, owners in methods.items()
        }
        for variant, ray_outcome in ray_outcomes.items()
    }
    # The visibility and angle results don't depend on the sky
    shapes_only = {
        variant: {
            method: next(iter(comparisons[variant][method].values()))
            for method in methods
        }
        for variant in ray_outcomes
    }
    masked = geometry.target_mask != 0
    labels = request.labels
    x, y = parents % nx, parents // nx
    same_owners = np.all(
        geometry.nearest.owner_row == geometry.production.owner_row, axis=1
    )
    footprints = neighbor_footprint_differences(white_image, parents)
    footprint_max = np.full(len(parents), np.nan)
    parent_position = {int(parent): p for p, parent in enumerate(parents)}
    for entry in footprints:
        p = parent_position[int(entry["RayIndex"])]
        value = entry["Difference"]
        if value is not None and np.isfinite(value):
            footprint_max[p] = np.nanmax([footprint_max[p], value])
    total_weight = float(np.sum(weights))
    weight_fraction = np.broadcast_to(weights / total_weight, shape)

    # Per-parent errors of each method, variant and sky
    errors = {}
    for variant in ray_outcomes:
        errors[variant] = {}
        for method in METHODS:
            errors[variant][method] = {}
            for name in skies:
                comparison = comparisons[variant][method][name]
                errors[variant][method][name] = {
                    "Complete": comparison["Complete"],
                    "Error": _error_norm(comparison["FluxDifference"]),
                    "Relative": _relative_errors(
                        comparison["FluxDifference"], comparison["FluxR"]
                    ),
                }

    def owner_summary(p):
        b = geometry.nearest
        changed = b.owner_row[p] != geometry.production.owner_row[p]
        donor = b.ray_index[p] != parents[p]
        donors = []
        for ray in np.unique(b.ray_index[p][donor]):
            mine = b.ray_index[p] == ray
            code = int(index.mask_code[ray])
            donors.append(
                {
                    "RayIndex": int(ray),
                    "X": int(ray % nx),
                    "Y": int(ray // nx),
                    "WeightFraction": float(
                        np.sum(weights[mine]) / total_weight
                    ),
                    "Masks": mask_names(code),
                }
            )
        donors.sort(key=lambda entry: -entry["WeightFraction"])
        donor_masked = donor & (b.donor_mask[p] != 0)
        result = {
            "OwnerChangeWeight": float(np.sum(weights[changed]) / total_weight),
            "DonorParentWeight": float(np.sum(weights[donor]) / total_weight),
            "DonorMaskedWeight": float(
                np.sum(weights[donor_masked]) / total_weight
            ),
            "DonorMaskedWeightByReason": {
                name: float(
                    np.sum(weights[donor & ((b.donor_mask[p] >> bit) & 1 == 1)])
                    / total_weight
                )
                for bit, name in enumerate(MASK_REASONS)
            },
            "Donors": donors,
            "Ties": {
                "TiedNodes": int(np.sum(b.tie_count[p] > 1)),
                "CoincidentNodes": int(np.sum(b.coincident_count[p] > 0)),
                "ConflictingTies": int(np.sum(b.tie_conflict[p])),
                "CoincidentContradictions": int(
                    np.sum(b.coincident_contradiction[p])
                ),
                "CoincidentVisibilityConflicts": {
                    method: int(np.sum(owners.visibility_conflict[p]))
                    for method, owners in methods.items()
                },
            },
            "OutsideFrameNodes": int(np.sum(geometry.outside_frame[p])),
            "AcrossSeamNodes": int(np.sum(geometry.across_seam[p])),
        }
        for method, owners in methods.items():
            sky_nodes = owners.node_class[p] == _ESCAPED_CLASS
            extent = np.where(sky_nodes, owners.extent[p], np.nan)
            result[method] = {
                "AnchorDistance": _weighted_summary(
                    np.sqrt(owners.distance2[p]), weights
                ),
                "Extent": _weighted_summary(extent, weights),
                "ExtentUndefinedWeight": float(
                    np.sum(weights[~sky_nodes]) / total_weight
                ),
                "WeightAbove2Pi": float(
                    np.sum(weights[sky_nodes & (owners.extent[p] > 2 * np.pi)])
                    / total_weight
                ),
            }
        a_max = result[PRODUCTION]["Extent"]["Max"]
        b_max = result[NEAREST]["Extent"]["Max"]
        result["ExtentChange"] = {
            "MaxExtent": (
                None if a_max is None or b_max is None else b_max - a_max
            ),
            "WeightAbove2Pi": (
                result[NEAREST]["WeightAbove2Pi"]
                - result[PRODUCTION]["WeightAbove2Pi"]
            ),
        }
        status = geometry.consistency_status[p]
        node_ok = status == CONSISTENCY_STATUS.index("ok")
        owners_here = np.unique(b.owner_row[p])
        owner_status = geometry.consistency.status[
            geometry.consistency.position(owners_here)
        ]
        nearest_opposite = geometry.consistency.nearest_opposite[
            geometry.consistency.position(owners_here)
        ]
        result["Consistency"] = {
            "Owners": int(len(owners_here)),
            "OwnerStatus": {
                name: int(np.sum(owner_status == code))
                for code, name in enumerate(CONSISTENCY_STATUS)
            },
            "MaxResidual": _finite_max(geometry.residual_max[p]),
            "WeightedMedianResidual": (
                weighted_quantile(
                    geometry.residual_median[p][node_ok], weights[node_ok], 0.5
                )
                if np.any(node_ok)
                else None
            ),
            "UndefinedWeight": float(np.sum(weights[~node_ok]) / total_weight),
            "OppositeVisibilityOwners": int(
                np.sum(np.isfinite(nearest_opposite))
            ),
            "NearestOppositeDistance": (
                float(np.nanmin(nearest_opposite))
                if np.any(np.isfinite(nearest_opposite))
                else None
            ),
        }
        result["FootprintDifferenceMax"] = (
            float(footprint_max[p]) if np.isfinite(footprint_max[p]) else None
        )
        return result

    def method_metrics(variant, method, p):
        g = shapes_only[variant][method]
        joint = g["JointValid"][p]
        stats = angular_statistics(g["Alpha"][p][joint], weights[joint])
        stats.pop("ArgMax")
        metrics = {
            "Complete": bool(g["Complete"][p]),
            "MissingWeight": float(g["MissingWeight"][p]),
            "Angle": stats,
            "JointWeightFraction": float(np.sum(weights[joint]) / total_weight),
            "FullyCapturedWithVisibleSky": bool(
                g["FB"][p] == 0.0 and g["FR"][p] > 0.0
            ),
            "Flux": {},
        }
        for key in (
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
        ):
            metrics[key] = float(g[key][p])
        for name in skies:
            comparison = comparisons[variant][method][name]
            relative = errors[variant][method][name]["Relative"][p]
            metrics["Flux"][name] = {
                "Flux": comparison["FluxB"][p].tolist(),
                "ReferenceFlux": comparison["FluxR"][p].tolist(),
                "Difference": comparison["FluxDifference"][p].tolist(),
                "CommonSkyTerm": comparison["CommonSkyTerm"][p].tolist(),
                "BeamOnlyTerm": comparison["BeamOnlyTerm"][p].tolist(),
                "RayOnlyTerm": comparison["RayOnlyTerm"][p].tolist(),
                "AbsError": float(errors[variant][method][name]["Error"][p]),
                "RelativeError": (
                    float(relative) if np.isfinite(relative) else None
                ),
            }
        return metrics

    def change_metrics(variant, p):
        a = shapes_only[variant][PRODUCTION]
        b = shapes_only[variant][NEAREST]
        changes = visibility_changes(
            weights,
            beam_outcome[variant][PRODUCTION][p],
            beam_outcome[variant][NEAREST][p],
            ray_outcomes[variant][p],
        )
        paired = paired_angles(
            weights,
            a["JointValid"][p][np.newaxis],
            a["Alpha"][p][np.newaxis],
            b["JointValid"][p][np.newaxis],
            b["Alpha"][p][np.newaxis],
        )
        result = {key: float(value) for key, value in changes.items()}
        result.update(
            {
                "DisagreementChange": float(
                    b["Disagreement"][p] - a["Disagreement"][p]
                ),
                "SignedCoverageChange": float(
                    b["SignedCoverage"][p] - a["SignedCoverage"][p]
                ),
                "PairedAngle": paired,
                "Flux": {},
            }
        )
        for name in skies:
            ea = errors[variant][PRODUCTION][name]
            eb = errors[variant][NEAREST][name]
            change = flux_change(
                [ea["Complete"][p]],
                [eb["Complete"][p]],
                [ea["Error"][p]],
                [eb["Error"][p]],
                [same_owners[p]],
            )[0]
            result["Flux"][name] = {
                "Change": change,
                "ErrorChange": float(eb["Error"][p] - ea["Error"][p]),
            }
        return result

    parent_rows = []
    for p, parent in enumerate(parents):
        row = {
            "RayIndex": int(parent),
            "X": int(x[p]),
            "Y": int(y[p]),
            "Labels": list(labels[p]),
            "Masked": bool(masked[p]),
            "Masks": mask_names(int(geometry.target_mask[p])),
            "Edge": bool(
                _edge_parents([parent], (nx, ny), request.filter_radius)[0]
            ),
            "SolidAngle": float(geometry.solid_angle[p]),
            "SameOwners": bool(same_owners[p]),
            "Geometry": owner_summary(p),
        }
        for variant in (CONSERVATIVE, INCLUSIVE):
            entry = {
                method: method_metrics(variant, method, p) for method in METHODS
            }
            entry["Change"] = change_metrics(variant, p)
            if variant == CONSERVATIVE:
                row.update(entry)
            else:
                row[INCLUSIVE] = entry
        parent_rows.append(row)

    def mirror_key(p):
        return (int(x[p]), int(min(y[p], ny - 1 - y[p])))

    def group_metrics(members, variant):
        a = shapes_only[variant][PRODUCTION]
        b = shapes_only[variant][NEAREST]
        node_members = np.broadcast_to(members[:, np.newaxis], shape)
        summary = {
            "Parents": int(np.sum(members)),
            "Complete": {
                PRODUCTION: int(np.sum(members & a["Complete"])),
                NEAREST: int(np.sum(members & b["Complete"])),
                "Both": int(np.sum(members & a["Complete"] & b["Complete"])),
            },
            "NewlyIncomplete": int(
                np.sum(members & a["Complete"] & ~b["Complete"])
            ),
            "NewlyComplete": int(
                np.sum(members & ~a["Complete"] & b["Complete"])
            ),
            "SameOwnerParents": int(np.sum(members & same_owners)),
        }
        for key in ("Disagreement", "SignedCoverage", "AbsCoverage"):
            summary["Mean" + key] = {
                PRODUCTION: _finite_mean(a[key][members]),
                NEAREST: _finite_mean(b[key][members]),
            }
            # Mean = Sum / Parents over the members with a finite value (the
            # disagreement is always finite, as in P5B; the coverage is NaN
            # where a visibility is unknown), and on the common parents
            finite_a = members & np.isfinite(a[key])
            finite_b = members & np.isfinite(b[key])
            common = finite_a & finite_b
            summary[key + "Denominators"] = {
                PRODUCTION: {
                    "Parents": int(np.sum(finite_a)),
                    "Sum": float(np.sum(a[key][finite_a])),
                },
                NEAREST: {
                    "Parents": int(np.sum(finite_b)),
                    "Sum": float(np.sum(b[key][finite_b])),
                },
                "Common": {
                    "Parents": int(np.sum(common)),
                    PRODUCTION: _finite_mean(a[key][common]),
                    NEAREST: _finite_mean(b[key][common]),
                },
            }
        summary["MeanVisibility"] = {
            method: {
                key: _finite_mean(g[key][members])
                for key in (
                    "BothSky",
                    "BothCaptured",
                    "BeamOnlySky",
                    "RayOnlySky",
                    "VisibilityUnknownWeight",
                    "UncertainVisibilityWeight",
                    "UnknownVisibilityWeight",
                )
            }
            for method, g in ((PRODUCTION, a), (NEAREST, b))
        }
        summary["CoincidentVisibilityConflictWeightFractionSum"] = {
            method: float(
                np.sum(
                    np.where(owners.visibility_conflict[members], weights, 0.0)
                )
                / np.sum(weights)
            )
            for method, owners in methods.items()
        }
        summary["MaxDisagreement"] = {
            PRODUCTION: _finite_max(a["Disagreement"][members]),
            NEAREST: _finite_max(b["Disagreement"][members]),
        }
        summary["FullyCapturedWithVisibleSky"] = {
            method: int(
                np.sum(
                    members
                    & (shapes_only[variant][method]["FB"] == 0.0)
                    & (shapes_only[variant][method]["FR"] > 0.0)
                )
            )
            for method in METHODS
        }
        changes = visibility_changes(
            weights,
            beam_outcome[variant][PRODUCTION],
            beam_outcome[variant][NEAREST],
            ray_outcomes[variant],
        )
        summary["Visibility"] = {
            key: float(np.sum(value[members])) for key, value in changes.items()
        }
        summary["Angle"] = {}
        for method, g in ((PRODUCTION, a), (NEAREST, b)):
            mask = g["JointValid"] & node_members
            stats = angular_statistics(g["Alpha"][mask], weight_fraction[mask])
            stats.pop("ArgMax")
            summary["Angle"][method] = stats
        summary["PairedAngle"] = paired_angles(
            weights,
            a["JointValid"] & node_members,
            a["Alpha"],
            b["JointValid"] & node_members,
            b["Alpha"],
        )
        summary["Flux"] = {}
        for name in skies:
            ca = comparisons[variant][PRODUCTION][name]
            cb = comparisons[variant][NEAREST][name]
            both = members & ca["Complete"] & cb["Complete"]
            ea = errors[variant][PRODUCTION][name]
            eb = errors[variant][NEAREST][name]
            classes = flux_change(
                ea["Complete"][members],
                eb["Complete"][members],
                ea["Error"][members],
                eb["Error"][members],
                same_owners[members],
            )
            entry = {
                "Parents": int(np.sum(both)),
                "RelativeL2": {
                    PRODUCTION: relative_l2(
                        ca["FluxDifference"][both], ca["FluxR"][both]
                    ),
                    NEAREST: relative_l2(
                        cb["FluxDifference"][both], cb["FluxR"][both]
                    ),
                },
                "MeanAbsError": {
                    PRODUCTION: _finite_mean(
                        np.abs(ca["FluxDifference"][both])
                    ),
                    NEAREST: _finite_mean(np.abs(cb["FluxDifference"][both])),
                },
                "MaxAbsError": {
                    PRODUCTION: _finite_max(np.abs(ca["FluxDifference"][both])),
                    NEAREST: _finite_max(np.abs(cb["FluxDifference"][both])),
                },
                "SignedMean": {
                    method: (
                        np.mean(c["FluxDifference"][both], axis=0).tolist()
                        if np.any(both)
                        else None
                    )
                    for method, c in ((PRODUCTION, ca), (NEAREST, cb))
                },
                "Terms": {
                    method: {
                        term: np.sum(c[term][both], axis=0).tolist()
                        for term in (
                            "CommonSkyTerm",
                            "BeamOnlyTerm",
                            "RayOnlyTerm",
                        )
                    }
                    for method, c in ((PRODUCTION, ca), (NEAREST, cb))
                },
                "DecompositionResidual": {
                    method: _finite_max(
                        np.abs(
                            c["CommonSkyTerm"][both]
                            + c["BeamOnlyTerm"][both]
                            + c["RayOnlyTerm"][both]
                            - c["FluxDifference"][both]
                        )
                    )
                    for method, c in ((PRODUCTION, ca), (NEAREST, cb))
                },
                "Changes": {
                    change: int(classes.count(change))
                    for change in FLUX_CHANGES
                },
            }
            # Mirror classes (x, min(y, N_y - 1 - y)) count once
            by_class = {}
            for p in np.nonzero(both)[0]:
                by_class.setdefault(mirror_key(p), []).append(p)
            class_changes = {"improved": 0, "unchanged": 0, "worsened": 0}
            for members_of_class in by_class.values():
                change = float(
                    np.sum(eb["Error"][members_of_class])
                    - np.sum(ea["Error"][members_of_class])
                )
                same = bool(np.all(same_owners[members_of_class]))
                key = (
                    "unchanged"
                    if same or change == 0.0
                    else ("improved" if change < 0.0 else "worsened")
                )
                class_changes[key] += 1
            entry["MirrorClasses"] = {
                "Classes": len(by_class),
                "Changes": class_changes,
            }
            delta = eb["Error"] - ea["Error"]
            order = [p for p in np.argsort(delta) if both[p]]
            entry["WorstGains"] = [
                _worst_entry(p, parents, nx, ea, eb, name)
                for p in order[:_NUM_WORST]
                if delta[p] < 0.0
            ]
            entry["WorstLosses"] = [
                _worst_entry(p, parents, nx, ea, eb, name)
                for p in order[::-1][:_NUM_WORST]
                if delta[p] > 0.0
            ]
            summary["Flux"][name] = entry
        summary["Diagnostic"] = diagnostic_tables(members, variant)
        return summary

    def diagnostic_tables(members, variant):
        b = shapes_only[variant][NEAREST]
        node_members = np.broadcast_to(members[:, np.newaxis], shape)
        nearest_outcome = beam_outcome[variant][NEAREST]
        beam_known = _VISIBILITY_KNOWN[nearest_outcome]
        ray_known = _VISIBILITY_KNOWN[ray_outcomes[variant]]
        known = beam_known & ray_known
        disagree = known & (
            _VISIBLE[nearest_outcome] != _VISIBLE[ray_outcomes[variant]]
        )

        node_owners = geometry.nearest.owner_row[node_members]

        def nodes_by(values, edges, name):
            return binned_node_errors(
                np.asarray(values)[node_members],
                weight_fraction[node_members],
                b["Alpha"][node_members],
                b["JointValid"][node_members],
                disagree[node_members],
                ~known[node_members],
                edges,
                owners=node_owners,
                name=name,
            )

        parent_residual = np.array(
            [
                _finite_max(geometry.residual_max[p])
                for p in range(len(parents))
            ],
            dtype=float,
        )
        relative = {
            name: errors[variant][NEAREST][name]["Relative"][members]
            for name in skies
        }
        undefined_weight = np.sum(
            np.where(np.isfinite(geometry.residual_max), weights, 0.0), axis=1
        )
        undefined_weight = 1.0 - undefined_weight / np.sum(weights)
        nearest_extent = np.where(
            geometry.nearest.node_class == _ESCAPED_CLASS,
            geometry.nearest.extent,
            np.nan,
        )
        return {
            # Every 'Nodes...' table closes to these totals
            "Totals": weight_totals(
                int(np.sum(members)),
                weight_fraction[node_members],
                node_owners,
            ),
            "NodesByResidualMax": nodes_by(
                geometry.residual_max, RESIDUAL_BINS, "consistency residual"
            ),
            "NodesByResidualMedian": nodes_by(
                geometry.residual_median,
                RESIDUAL_BINS,
                "consistency residual",
            ),
            "NodesByExtent": nodes_by(nearest_extent, EXTENT_BINS, "extent"),
            "NodesByAnchorDistance": nodes_by(
                np.sqrt(geometry.nearest.distance2),
                ANCHOR_DISTANCE_BINS,
                "anchor distance",
            ),
            # The undefined bins above split by why no residual exists
            "NodesByConsistencyStatus": categorical_node_errors(
                geometry.consistency_status[node_members],
                CONSISTENCY_STATUS,
                weight_fraction[node_members],
                b["Alpha"][node_members],
                b["JointValid"][node_members],
                disagree[node_members],
                ~known[node_members],
                owners=node_owners,
            ),
            "ParentsByUndefinedResidualWeight": binned_parent_errors(
                undefined_weight[members],
                b["Disagreement"][members],
                relative,
                UNDEFINED_WEIGHT_BINS,
                "undefined residual weight",
            ),
            "ParentsByResidualMax": binned_parent_errors(
                parent_residual[members],
                b["Disagreement"][members],
                relative,
                RESIDUAL_BINS,
                "consistency residual",
            ),
            "ParentsByFootprintDifference": binned_parent_errors(
                footprint_max[members],
                b["Disagreement"][members],
                relative,
                FOOTPRINT_BINS,
                "footprint difference",
            ),
        }

    group_members = {"all": ~masked, "masked": masked.copy()}
    for p, label_list in enumerate(labels):
        for label in label_list:
            group_members.setdefault(label, np.zeros(len(parents), dtype=bool))
            group_members[label][p] = not masked[p]
    groups = {}
    for group, members in group_members.items():
        summary = group_metrics(members, CONSERVATIVE)
        summary[INCLUSIVE] = group_metrics(members, INCLUSIVE)
        summary["Geometry"] = _group_geometry(geometry, members)
        groups[group] = summary

    checks = dict(geometry.checks)
    checks["ProductionReplayCheck"] = replay
    checks["GeometryDigest"] = geometry.digest
    checks["SolidAngleShared"] = True
    checks["VisibilityClosure"] = {
        method: float(
            np.max(
                np.abs(
                    g["BothSky"]
                    + g["BothCaptured"]
                    + g["BeamOnlySky"]
                    + g["RayOnlySky"]
                    + g["VisibilityUnknownWeight"]
                    - 1.0
                ),
                initial=0.0,
            )
        )
        for method, g in shapes_only[CONSERVATIVE].items()
    }
    if "white" in skies:
        checks["WhiteSkyIdentity"] = {}
        for method in METHODS:
            comparison = comparisons[CONSERVATIVE][method]["white"]
            complete = comparison["Complete"]
            identity = np.abs(
                comparison["IbarB"][complete]
                - comparison["FB"][complete][:, np.newaxis]
            )
            checks["WhiteSkyIdentity"][method] = float(
                np.max(identity, initial=0.0)
            )
    checks["ReferenceLaunches"] = {
        "Nodes": int(len(found)),
        "Found": int(np.sum(found)),
    }
    node_data = _node_data(geometry, shapes_only, ray_outcomes, found)
    return QuadratureStudy(
        quadrature=quadrature,
        parent_rows=parent_rows,
        groups=groups,
        checks=checks,
        geometry=geometry,
        node_data=node_data,
    )


def _worst_entry(p, parents, nx, error_a, error_b, sky) -> Dict:
    parent = int(parents[p])
    return {
        "RayIndex": parent,
        "X": parent % nx,
        "Y": parent // nx,
        "Sky": sky,
        "ErrorProduction": float(error_a["Error"][p]),
        "ErrorNearest": float(error_b["Error"][p]),
        "RelativeErrorProduction": _none_if_nan(error_a["Relative"][p]),
        "RelativeErrorNearest": _none_if_nan(error_b["Relative"][p]),
    }


def _none_if_nan(value) -> Optional[float]:
    value = float(value)
    return value if np.isfinite(value) else None


def _group_geometry(geometry: StudyGeometry, members) -> Dict:
    """Geometry of the member parents (no reference)."""
    weights = geometry.weights
    total = float(np.sum(weights))
    members = np.asarray(members, dtype=bool)
    shape = geometry.production.owner_row.shape
    node_members = np.broadcast_to(members[:, np.newaxis], shape)
    node_weights = np.broadcast_to(weights, shape)
    b = geometry.nearest
    a = geometry.production
    changed = b.owner_row != a.owner_row
    donor = b.ray_index != geometry.parents[:, np.newaxis]
    result = {
        "Parents": int(np.sum(members)),
        "OwnerChangeWeightFractionSum": float(
            np.sum(node_weights[node_members & changed]) / total
        ),
        "DonorParentWeightFractionSum": float(
            np.sum(node_weights[node_members & donor]) / total
        ),
        "DonorMaskedWeightFractionSum": float(
            np.sum(node_weights[node_members & donor & (b.donor_mask != 0)])
            / total
        ),
        "TiedNodes": int(np.sum(node_members & (b.tie_count > 1))),
        "ConflictingTies": int(np.sum(node_members & b.tie_conflict)),
        "CoincidentContradictions": int(
            np.sum(node_members & b.coincident_contradiction)
        ),
        "CoincidentVisibilityConflicts": {
            PRODUCTION: int(np.sum(node_members & a.visibility_conflict)),
            NEAREST: int(np.sum(node_members & b.visibility_conflict)),
        },
    }
    for method, owners in ((PRODUCTION, a), (NEAREST, b)):
        sky_nodes = owners.node_class == _ESCAPED_CLASS
        mask = node_members & sky_nodes
        result[method] = {
            "AnchorDistance": _weighted_summary(
                np.sqrt(owners.distance2)[node_members],
                node_weights[node_members],
            ),
            "Extent": _weighted_summary(
                owners.extent[mask], node_weights[mask]
            ),
            "ExtentUndefinedWeightFractionSum": float(
                np.sum(node_weights[node_members & ~sky_nodes]) / total
            ),
            "WeightAbove2PiFractionSum": float(
                np.sum(node_weights[mask & (owners.extent > 2.0 * np.pi)])
                / total
            ),
        }
    status = geometry.consistency_status
    result["Consistency"] = {
        "NodeWeightFractionByStatus": {
            name: float(
                np.sum(node_weights[node_members & (status == code)]) / total
            )
            for code, name in enumerate(CONSISTENCY_STATUS)
        },
        "ResidualMax": _weighted_summary(
            geometry.residual_max[node_members], node_weights[node_members]
        ),
    }
    return result


def _node_data(geometry, shapes_only, ray_outcomes, found) -> Dict:
    a, b = geometry.production, geometry.nearest
    num_parents, num_nodes = a.owner_row.shape
    data = {
        "RayIndex": np.repeat(geometry.parents, num_nodes),
        "Node": np.tile(np.arange(num_nodes), num_parents),
        "Offset": np.tile(geometry.nodes, (num_parents, 1)),
        "Weight": np.tile(geometry.weights, num_parents),
        "OutsideFrame": geometry.outside_frame.reshape(-1),
        "AcrossSeam": geometry.across_seam.reshape(-1),
        "ReferenceFound": np.asarray(found, dtype=bool).reshape(-1),
        "RayOutcome": ray_outcomes[INCLUSIVE].reshape(-1),
        "RayOutcomeConservative": ray_outcomes[CONSERVATIVE].reshape(-1),
        "ResidualMedian": geometry.residual_median.reshape(-1),
        "ResidualMax": geometry.residual_max.reshape(-1),
        "ConsistencyStatus": geometry.consistency_status.reshape(-1),
    }
    for method, owners in ((PRODUCTION, a), (NEAREST, b)):
        for name, values in (
            ("OwnerRayIndex", owners.ray_index),
            ("OwnerSampleId", owners.sample_id),
            ("OwnerOffset", owners.owner_offset),
            ("Delta", owners.delta),
            ("Distance", np.sqrt(owners.distance2)),
            ("Class", owners.node_class),
            ("Outcome", owners.outcome),
            ("Extent", owners.extent),
            ("Direction", owners.direction),
            ("Degenerate", owners.degenerate),
            ("Unresolved", owners.unresolved),
            ("DonorMask", owners.donor_mask),
            ("TieCount", owners.tie_count),
            ("CoincidentCount", owners.coincident_count),
            ("TieConflict", owners.tie_conflict),
            ("CoincidentVisibilityConflict", owners.visibility_conflict),
            ("OutcomeConservative", variant_outcomes(owners, CONSERVATIVE)),
        ):
            values = np.asarray(values)
            data[f"{method}/{name}"] = values.reshape(
                (num_parents * num_nodes,) + values.shape[2:]
            )
        for variant, key in (
            (INCLUSIVE, "Alpha"),
            (CONSERVATIVE, "AlphaConservative"),
        ):
            data[f"{method}/{key}"] = shapes_only[variant][method][
                "Alpha"
            ].reshape(-1)
    return data


# ---------------------------------------------------------------------------
# Frame-wide geometry (no reference)
# ---------------------------------------------------------------------------


def frame_geometry_summary(
    image: BeamImage,
    index: FrameIndex,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
) -> Dict:
    """Geometry-only distributions of A and B over every parent of the frame
    at the image's quadrature: no reference coverage, so no error claims."""
    nx, ny = index.resolution
    parents = np.arange(nx * ny, dtype=np.int64)
    geometry = study_geometry(
        image, index, parents, num_neighbors, neighbor_radius
    )
    weights = geometry.weights
    total = float(np.sum(weights))
    masked = geometry.target_mask != 0
    unmasked = ~masked
    a, b = geometry.production, geometry.nearest
    changed = b.owner_row != a.owner_row
    donor = b.ray_index != parents[:, np.newaxis]
    change_weight = np.sum(np.where(changed, weights, 0.0), axis=1) / total
    donor_weight = np.sum(np.where(donor, weights, 0.0), axis=1) / total

    def quantiles(values):
        values = np.asarray(values, dtype=float)
        if len(values) == 0:
            return None
        return {
            "Mean": float(np.mean(values)),
            "Median": float(np.median(values)),
            "P95": float(np.quantile(values, 0.95)),
            "Max": float(np.max(values)),
        }

    def extent_counts(owners):
        sky_nodes = owners.node_class == _ESCAPED_CLASS
        above = sky_nodes & (owners.extent > 2.0 * np.pi)
        fraction = np.sum(np.where(above, weights, 0.0), axis=1) / total
        return {
            "ParentsAnyAbove2Pi": int(np.sum(unmasked & np.any(above, axis=1))),
            "ParentsWeightAbove2PiOver0.1": int(
                np.sum(unmasked & (fraction > 0.1))
            ),
        }

    def coverage(owners):
        return (
            np.sum(
                np.where(owners.node_class == _ESCAPED_CLASS, weights, 0.0),
                axis=1,
            )
            / total
        )

    coverage_change = np.abs(coverage(b) - coverage(a))[unmasked]
    status = geometry.consistency.status
    # Unmasked nodes, each with its normalized Gaussian weight w_q / sum w
    # and B's owner (whose residual it carries)
    node_residual = geometry.residual_max[unmasked].reshape(-1)
    node_weights = np.broadcast_to(
        weights / total, geometry.residual_max.shape
    )[unmasked].reshape(-1)
    node_owners = b.owner_row[unmasked].reshape(-1)
    totals = weight_totals(int(np.sum(unmasked)), node_weights, node_owners)
    residual_bins = binned_weights(
        node_residual,
        node_weights,
        node_owners,
        RESIDUAL_BINS,
        "consistency residual",
    )
    # The residual is a property of the owner, so each owner is in one bin
    binned_owners = sum(entry["Owners"] for entry in residual_bins)
    if binned_owners != totals["Owners"]:
        raise ValueError(
            f"{binned_owners} binned owners, but {totals['Owners']} distinct"
            " owners: an owner has residuals in several bins."
        )
    totals["BinnedNodes"] = sum(entry["Nodes"] for entry in residual_bins)
    totals["BinnedOwners"] = binned_owners
    totals["BinnedWeightFractionSum"] = math.fsum(
        entry["WeightFractionSum"] for entry in residual_bins
    )
    return {
        "Note": (
            "Geometry only: B's owners, extents and predicted visibility over"
            " the whole frame, without reference rays. Not an error estimate."
        ),
        "Quadrature": list(geometry.quadrature),
        "Parents": int(len(parents)),
        "MaskedParents": int(np.sum(masked)),
        "GeometryDigest": geometry.digest,
        "Checks": geometry.checks,
        "OwnerChange": {
            "ParentsWithChange": int(
                np.sum(unmasked & np.any(changed, axis=1))
            ),
            "WeightFraction": quantiles(change_weight[unmasked]),
            "DonorParentWeightFraction": quantiles(donor_weight[unmasked]),
        },
        "Extent": {PRODUCTION: extent_counts(a), NEAREST: extent_counts(b)},
        "PredictedCoverageChange": {
            "ParentsChanged": int(np.sum(coverage_change > 0.0)),
            "Mean": (
                float(np.mean(coverage_change))
                if len(coverage_change)
                else None
            ),
            "Max": (
                float(np.max(coverage_change)) if len(coverage_change) else None
            ),
        },
        "Consistency": {
            "Owners": int(len(status)),
            "OwnerStatus": {
                name: int(np.sum(status == code))
                for code, name in enumerate(CONSISTENCY_STATUS)
            },
            # Bins of the unmasked nodes, the undefined (NaN) bin last; they
            # close to 'UnmaskedNodeTotals'
            "UnmaskedNodeWeightByResidualMax": residual_bins,
            "UnmaskedNodeTotals": totals,
        },
    }


# ---------------------------------------------------------------------------
# Driver and output
# ---------------------------------------------------------------------------


def compare_neighbors(
    request: ValidationRequest,
    beam_set: BeamSet,
    lookup: ReferenceLookup,
    skies: Dict[str, Callable],
    quadrature_indices: Optional[Sequence[int]] = None,
    allow_partial: bool = False,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
    archived: Sequence[Tuple[str, int, int]] = (),
    frame_quadrature: Optional[Tuple[int, int]] = None,
) -> Tuple[Dict, List[QuadratureStudy]]:
    """Run the study for each requested quadrature (offline, zero
    integrations). Returns (summary, per-quadrature studies)."""
    wall_start = time.perf_counter()
    cpu_start = time.process_time()
    check_beams_for_request(request, beam_set)
    if quadrature_indices is None:
        quadrature_indices = range(len(request.quadratures))
    first = render_production(
        beam_set, white_sky, request.quadratures[quadrature_indices[0]]
    )
    index = frame_index(first)
    studies = [
        analyze_quadrature(
            request,
            q,
            beam_set,
            lookup,
            skies,
            index=index,
            allow_partial=allow_partial,
            num_neighbors=num_neighbors,
            neighbor_radius=neighbor_radius,
        )
        for q in quadrature_indices
    ]
    archived_checks = []
    for path, num_radial, num_azimuthal in archived:
        # The archived images of 'render-black-hole' use the texture sky
        image = render_production(
            beam_set, texture_sky, (num_radial, num_azimuthal)
        )
        entry = compare_archived_image(image, path)
        entry["Quadrature"] = [int(num_radial), int(num_azimuthal)]
        archived_checks.append(entry)
    frame = None
    if frame_quadrature is not None:
        frame_image = render_production(beam_set, white_sky, frame_quadrature)
        frame = frame_geometry_summary(
            frame_image, index, num_neighbors, neighbor_radius
        )
    nx, ny = request.resolution
    criteria = request.selection.get("Criteria", [])
    summary = {
        "Schema": STUDY_SCHEMA,
        "Version": STUDY_VERSION,
        "Request": {
            "RayFingerprint": request.ray_fingerprint,
            "RequestDigest": request.request_digest,
            "Parents": int(len(request.parents)),
            "Launches": int(len(request.launches)),
            "Resolution": [int(nx), int(ny)],
            "PlanningBeams": request.provenance,
            "Pointing": [
                entry for entry in criteria if "PointingOffsetPixels" in entry
            ],
        },
        "AnalysisBeams": beam_provenance(beam_set),
        "SameBeamsAsPlan": (
            beam_provenance(beam_set)["IdentityDigest"]
            == request.provenance.get("IdentityDigest")
        ),
        "ReferenceFiles": lookup.files,
        "ReferenceFilesOfOtherConfigurations": lookup.num_other_fingerprint,
        "DuplicateLaunches": lookup.num_duplicates,
        "Settings": {
            "Skies": list(skies),
            "NumNeighbors": int(num_neighbors),
            "NeighborRadius": float(neighbor_radius),
            "ResidualBins": list(RESIDUAL_BINS),
            "FootprintBins": list(FOOTPRINT_BINS),
            "ControlTolerance": CONTROL_TOLERANCE,
            "Projection": beam_set.metadata.get("Projection"),
            "PeriodicHorizontally": index.wrap,
            "FilterRadius": request.filter_radius,
            "TieRule": (
                "Nearest |delta|^2; exact ties: target parent, then smaller"
                " RayIndex, then smaller SampleId"
            ),
            "AllowPartial": bool(allow_partial),
            "CoincidentVisibilityConflict": (
                "Conservative: uncertain ('flagged_crossing' outcome, counted"
                " in UncertainVisibilityWeight, parent incomplete); Inclusive:"
                " the owner's outcome"
            ),
            "UndefinedWeightBins": list(UNDEFINED_WEIGHT_BINS),
        },
        "Quadratures": {
            f"{s.quadrature[0]}x{s.quadrature[1]}": {
                "Checks": s.checks,
                "Groups": s.groups,
            }
            for s in studies
        },
        "ArchivedImages": archived_checks,
        "FrameGeometry": frame,
        "Integrations": 0,
        "Timing": {
            "WallSeconds": time.perf_counter() - wall_start,
            "CPUSeconds": time.process_time() - cpu_start,
            "PeakMemory": _peak_memory(),
        },
        "Notes": [
            (
                "Targeted selection: statistics describe the selected parents"
                " only, not the full frame. 'FrameGeometry' has no reference"
                " coverage and makes no error claims."
            ),
            (
                "Production (A) and Nearest (B) are computed from the beams"
                " before any reference ray is read ('GeometryDigest'). The"
                " reference rays are matched by the original requested node"
                " launches."
            ),
            (
                "Both methods use the target parent's production solid angle"
                " and keep its production mask; masked targets are in the"
                " group 'masked'."
            ),
            (
                "'FB' and 'FR' are the visible fractions of the method and of"
                " the reference; the flux keys 'Flux' and 'ReferenceFlux'"
                " likewise."
            ),
            (
                "Mirror classes (x, min(y, N_y - 1 - y)) count mirrored parents"
                " once; they matter for up-down symmetric scenes."
            ),
        ],
    }
    return _jsonable(summary), studies


def comparison_table(summary: Dict, studies: Sequence[QuadratureStudy]):
    """Lines of a compact human-readable comparison."""
    lines = [
        "Beam neighbor-owner study: Production (A) vs Nearest saved launch (B)",
        (
            "Conservative variant; 'dis' visibility disagreement, 'ang'"
            " weighted median angle (rad), 'w' and 'tx' relative flux errors"
            " (white, texture), 'own' weight with a changed owner, 'C' max"
            " consistency residual (rad)."
        ),
    ]
    for study in studies:
        name = f"{study.quadrature[0]}x{study.quadrature[1]}"
        lines.append("")
        lines.append(f"Quadrature {name}")
        lines.append(
            f"{'parent':>10} {'M':>1} {'own':>5} {'dis A':>6} {'dis B':>6}"
            f" {'ang A':>8} {'ang B':>8} {'w A':>6} {'w B':>6} {'tx A':>6}"
            f" {'tx B':>6} {'maxD A':>8} {'maxD B':>8} {'C':>8}  labels"
        )

        def number(value, width, digits=3):
            if value is None:
                return f"{'-':>{width}}"
            return f"{value:>{width}.{digits}g}"

        for row in study.parent_rows:
            a, b = row[PRODUCTION], row[NEAREST]

            def relative(metrics, sky):
                entry = metrics["Flux"].get(sky)
                return None if entry is None else entry["RelativeError"]

            geometry = row["Geometry"]
            lines.append(
                f"{'(' + str(row['X']) + ',' + str(row['Y']) + ')':>10}"
                f" {int(row['Masked']):>1}"
                f" {number(geometry['OwnerChangeWeight'], 5, 2)}"
                f" {number(a['Disagreement'], 6)}"
                f" {number(b['Disagreement'], 6)}"
                f" {number(a['Angle']['Median'], 8)}"
                f" {number(b['Angle']['Median'], 8)}"
                f" {number(relative(a, 'white'), 6)}"
                f" {number(relative(b, 'white'), 6)}"
                f" {number(relative(a, 'texture'), 6)}"
                f" {number(relative(b, 'texture'), 6)}"
                f" {number(geometry[PRODUCTION]['Extent']['Max'], 8)}"
                f" {number(geometry[NEAREST]['Extent']['Max'], 8)}"
                f" {number(geometry['Consistency']['MaxResidual'], 8)} "
                f" {', '.join(row['Labels'])}"
            )
        group = study.groups.get("all", {})
        lines.append("")
        lines.append(
            f"All unmasked ({group.get('Parents')}): mean disagreement"
            f" {group.get('MeanDisagreement')}; visibility corrected/newly"
            " misclassified"
            f" {group.get('Visibility', {}).get('CorrectedWeight')} /"
            f" {group.get('Visibility', {}).get('NewlyMisclassifiedWeight')}"
        )
        for sky, flux in group.get("Flux", {}).items():
            lines.append(
                f"  {sky}: relative L2 {flux['RelativeL2']} on"
                f" {flux['Parents']} parents; changes {flux['Changes']};"
                f" mirror classes {flux['MirrorClasses']}"
            )
            for kind, label in (
                ("WorstGains", "gain"),
                ("WorstLosses", "loss"),
            ):
                for entry in flux[kind][:3]:
                    lines.append(
                        f"    {label}: ({entry['X']},{entry['Y']})"
                        f" |dF| {entry['ErrorProduction']:.3g} ->"
                        f" {entry['ErrorNearest']:.3g}"
                    )
    return lines


def write_study(
    output_prefix: str,
    summary: Dict,
    studies: Sequence[QuadratureStudy],
    write_nodes: bool = False,
) -> List[str]:
    """Write '<prefix>_summary.json', '<prefix>_parents.json',
    '<prefix>_table.txt' and, with 'write_nodes', '<prefix>_nodes.h5'.
    Refuses to overwrite any file."""
    paths = [
        output_prefix + "_summary.json",
        output_prefix + "_parents.json",
        output_prefix + "_table.txt",
    ]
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
                "Schema": STUDY_SCHEMA,
                "Version": STUDY_VERSION,
                **{
                    f"{s.quadrature[0]}x{s.quadrature[1]}": s.parent_rows
                    for s in studies
                },
            }
        ),
    )
    with open(paths[2], "x") as open_file:
        open_file.write("\n".join(comparison_table(summary, studies)) + "\n")
    if write_nodes:
        with h5py.File(paths[3], "w-") as h5file:
            h5file.attrs["Schema"] = STUDY_SCHEMA
            h5file.attrs["Version"] = STUDY_VERSION
            h5file.attrs["Outcomes"] = ",".join(OUTCOMES)
            h5file.attrs["Classes"] = ",".join(SAMPLE_CLASSES)
            h5file.attrs["MaskReasons"] = ",".join(MASK_REASONS)
            h5file.attrs["ConsistencyStatus"] = ",".join(CONSISTENCY_STATUS)
            for study in studies:
                num_radial, num_azimuthal = study.quadrature
                group = h5file.create_group(
                    f"Quadrature{num_radial}x{num_azimuthal}"
                )
                for name, values in study.node_data.items():
                    values = np.asarray(values)
                    group.create_dataset(
                        name,
                        data=values,
                        chunks=True if values.size > 0 else None,
                    )
                pairs = group.create_group("ConsistencyPairs")
                for name, values in study.geometry.consistency.pairs.items():
                    pairs.create_dataset(name, data=np.asarray(values))
    return paths


@click.command(name="compare-beam-neighbors")
@click.argument("request_file", type=click.Path(exists=True, dir_okay=False))
@_with(_beam_files)
@click.option(
    "--reference",
    multiple=True,
    required=True,
    type=click.Path(),
    help=(
        "Reference result files or prefixes of the request (repeatable)."
        " Files of other configurations are skipped and counted."
    ),
)
@click.option(
    "--sky",
    type=click.Choice(list(SKIES)),
    multiple=True,
    default=list(SKIES),
    show_default=True,
    help="Skies to evaluate the estimates against.",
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
@click.option(
    "--neighbors",
    type=click.IntRange(min=1),
    default=DEFAULT_NUM_NEIGHBORS,
    show_default=True,
    help="Neighbors of each owner in the consistency diagnostic.",
)
@click.option(
    "--neighbor-radius",
    type=click.FloatRange(min=0.0, min_open=True),
    default=DEFAULT_NEIGHBOR_RADIUS,
    show_default=True,
    help="Radius (output pixels) of the consistency neighborhood.",
)
@click.option(
    "--check-npz",
    type=(click.Path(exists=True, dir_okay=False), int, int),
    multiple=True,
    metavar="FILE NR NPHI",
    help="Compare an archived '_linear.npz' rendered at NR x NPHI.",
)
@click.option(
    "--frame-geometry",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    default=None,
    metavar="NR NPHI",
    help="Also summarize the geometry of every parent (no reference).",
)
@click.option("--output-prefix", "-o", required=True)
@click.option(
    "--write-nodes",
    is_flag=True,
    help="Also write the per-node data '<prefix>_nodes.h5'.",
)
def compare_beam_neighbors_command(
    request_file,
    replay_beams,
    beam_batch,
    reference,
    sky,
    quadrature,
    allow_partial,
    neighbors,
    neighbor_radius,
    check_npz,
    frame_geometry,
    output_prefix,
    write_nodes,
):
    """Compare production beam owners with the nearest saved launch (offline)

    Scores, at the nodes of a 'validate-beams' request, the production
    reconstruction (each node takes the nearest sample of its own pixel)
    against the nearest saved launch anywhere in the frame, with the
    reference rays of the request, and a local-consistency diagnostic of the
    beams. Traces nothing. See 'spectre.Visualization.BeamNeighbors'.
    """
    try:
        request = read_request(request_file)
        beam_set = _load(replay_beams, beam_batch, frame=request.frame)
        lookup = read_reference_files(
            reference, request.ray_fingerprint, strict=False
        )
        if lookup.num_other_fingerprint:
            logger.warning(
                f"Skipped {lookup.num_other_fingerprint} reference files of"
                " other configurations."
            )
        logger.info(
            "Reference files of the request's ray fingerprint"
            f" {request.ray_fingerprint}: {len(lookup.files)}"
        )
        indices = None
        if quadrature:
            requested = [tuple(map(int, q)) for q in request.quadratures]
            missing = [q for q in quadrature if tuple(q) not in requested]
            if missing:
                raise ValueError(
                    f"The request has no quadratures {missing} (it has"
                    f" {requested})."
                )
            indices = [requested.index(tuple(q)) for q in quadrature]
        summary, studies = compare_neighbors(
            request,
            beam_set,
            lookup,
            {name: SKIES[name] for name in sky},
            quadrature_indices=indices,
            allow_partial=allow_partial,
            num_neighbors=neighbors,
            neighbor_radius=neighbor_radius,
            archived=check_npz,
            frame_quadrature=frame_geometry,
        )
        paths = write_study(output_prefix, summary, studies, write_nodes)
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    for name, entry in summary["Quadratures"].items():
        checks = entry["Checks"]
        logger.info(
            f"Quadrature {name}: production replay"
            f" {checks['ProductionReplayCheck']}; owner mismatches"
            f" {checks['ProductionOwnerCheck']['Mismatches']}; distance"
            " invariant violations"
            f" {checks['DistanceInvariant']['Violations']}; unchanged owners"
            f" {checks['UnchangedOwners']}; C leaves B unchanged"
            f" {checks['ConsistencyLeavesNearestUnchanged']}; geometry digest"
            f" {checks['GeometryDigest']}"
        )
        group = entry["Groups"].get("all", {})
        logger.info(
            f"  All unmasked ({group.get('Parents')}): mean disagreement"
            f" {group.get('MeanDisagreement')}; visibility"
            f" {group.get('Visibility')}"
        )
        for method, angle in group.get("Angle", {}).items():
            logger.info(
                f"  {method} angles (own support): RMS {angle['RMS']}, median"
                f" {angle['Median']}, p95 {angle['P95']}, max {angle['Max']}"
            )
        paired = group.get("PairedAngle", {})
        logger.info(
            f"  Paired support ({paired.get('Nodes')} nodes): Production RMS"
            f" {paired.get(PRODUCTION, {}).get('RMS')}, Nearest RMS"
            f" {paired.get(NEAREST, {}).get('RMS')}; gained"
            f" {paired.get('GainedWeightFractionSum')}, lost"
            f" {paired.get('LostWeightFractionSum')}"
        )
        for sky_name, flux in group.get("Flux", {}).items():
            logger.info(
                f"  {sky_name}: relative L2 {flux['RelativeL2']} on"
                f" {flux['Parents']} parents; {flux['Changes']}"
            )
    logger.info(f"Timing: {summary['Timing']}. Integrations: 0.")
    logger.info("Wrote " + ", ".join(paths) + ". Nothing was traced.")
