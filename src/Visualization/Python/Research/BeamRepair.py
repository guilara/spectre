# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Does adding beams repair the image at fixed cost? (opt-in study)

This study places a fixed number of additional beam launches near the target
parents of a `validate-beams` request and measures how much the nearest saved
launch estimate (B, see `BeamNeighbors`) improves against the reference rays
of the original request. Nothing of production changes: the renderer, the
default refinement, the masks, the beam tables and the cache formats are
untouched, and study rows never enter a production batch.

Three explicit stages (see `spectre study-beam-repair --help`):

1. 'plan' (offline, no tracing, no background): renders the saved base frame
   at the screening quadrature (16 x 32), recomputes B and the frozen
   screening rules, places the launches of every arm greedily on a lattice
   and writes an immutable, versioned plan ('<prefix>_plan.json').
2. 'trace' (explicit): checks the live configuration against the saved
   beams, then traces the union of the planned launches that are still
   missing with `trace_beams` (21-state beams) in chunks, and stores them in
   the study's own files ('<prefix>_chunk<k>.h5'). A rerun integrates nothing.
3. 'score' (offline, no tracing): for each arm and budget, B is recomputed on
   the base rows plus exactly the arm's prefix of launches, and compared with
   the reference rays of the request (joined by the original launch).

Definitions
-----------

Pixel coordinates: the continuous launch position of a sample of parent pixel
P = (X, Y) with offset o is X_P + o (the camera's launch, see
`trace_beams`). The node q of parent P sits at z_q = X_P + p_q.

B: the nearest saved launch s of the whole frame to z_q (ties: the target
parent, then the smaller RayIndex, then SampleId), with d = T_s (z_q - x_s),
D = |d| (unreduced) and n_B = n cos D + sinc(D) e_a d_a. A captured winner
contributes zero, a winner of unknown visibility stays unknown and a nearer
failed launch is never skipped. A winner whose beam derivatives are missing
but whose central ray crossed the target sphere (unflagged) is visible
without a direction ('escaped_without_crossing'): a valid central crossing
establishes visibility but can't extrapolate a direction. Conservative and
inclusive analyses, coincident-conflict handling and the base target masks
are those of `BeamNeighbors` and `BeamCalibration`.

Screening (16 x 32, once, on the base frame, before any reference):
lambda_q = w_q / sum w with w = exp(-|p|^2). M flags nodes whose owner has a
median pairwise directed residual r_med > 0.3 (up to 4 neighbors within 1
pixel) and selects parents with sum_q lambda_q [flag] > 0.10. E flags nodes
whose escaped owner has D > 2 pi and selects parents with flagged weight
> 0.001. Comparisons are strict and undefined features never fire.

Placement: candidates lie on the lattice (i / 6, j / 6) within the closed disk
of radius 2 pixels around each selected target ((di)^2 + (dj)^2 <= 144 in
lattice units). Existing launches, duplicates and coincidences with scoring
nodes (8 x 16 and 16 x 32 of every request parent) are removed by
coordinates only: exact lattice conversion for the known thirds of the
production subdivision, otherwise a componentwise tolerance of
32 eps max(1, |x|); off-lattice samples are never snapped. With
b_Pq = |z_q - nearest anchor|^2 (B's squared distance on the base frame),
the gain of a candidate x is sum_Pq a_Pq max(0, b_Pq - |z_q - x|^2), and each
step adds the candidate with the largest gain (exactly rounded sums; ties by
increasing (j, i)) and updates b. Placement stops at the budget or at
saturation (no positive gain); it never pads. The proxy
L = sum_Pq a_Pq b_Pq decreases by each gain.

Arms: U (all cohort parents, a = 1 / N_q), M-area and E-area (the selected
parents, a = 1 / N_q), M-risk and E-risk (a = lambda [flag]) and the
optional M-gauss and E-gauss (a = lambda on the selected parents). Each arm
has nested prefixes for the budgets K (default 0, 26, 52, 104 additional
distinct launches over the cohort); failed or captured launches count
against K. Arms are compared at the same achieved count: when an arm
saturates below K, every arm is also scored at the common truncated count.

Encoding: the launch x = (i / 6, j / 6) is traced as parent
floor(x + 1/2) (clamped to the frame only for bookkeeping) with offset
x - parent, computed as (i - 6 X) / 6. Sample IDs are
max(base SampleId) + 1 + a local code of the offset, so the same launch has
the same identity in every arm and prefix.

Citing: publications that use this code or its data must cite SpECTRE (see
docs/PublicationPolicy.md).
"""

import csv
import hashlib
import json
import logging
import math
import os
import time
from dataclasses import dataclass, field, replace
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import click
import h5py
import numpy as np
from scipy.spatial import cKDTree

from spectre.Visualization.BeamCalibration import (
    PRIMARY,
    RAW,
    Features,
    Rule,
    TrustedClasses,
    _refuse_existing,
    _row_order,
    compute_features,
    decide,
    flagged_weight,
    mirror_weights,
    read_cohort,
    read_frozen,
    trusted_classes,
    variant_scores,
)
from spectre.Visualization.BeamNeighbors import (
    _CAPTURED_CLASS,
    _ESCAPED_CLASS,
    DEFAULT_NEIGHBOR_RADIUS,
    DEFAULT_NUM_NEIGHBORS,
    FrameIndex,
    OwnerGeometry,
    StudyGeometry,
    _request_node_table,
    frame_index,
    nearest_owners,
    predict_nodes,
)
from spectre.Visualization.BeamRefinement import (
    BeamSet,
    _write_json,
    check_live_identity,
    identity_digest,
    identity_table,
    status_counts,
)
from spectre.Visualization.BeamValidation import (
    CONSERVATIVE,
    INCLUSIVE,
    OUTCOMES,
    SKIES,
    SKY,
    ValidationRequest,
    _beam_files,
    _decode,
    _file_sha256,
    _jsonable,
    _load,
    _peak_memory,
    _scene_options,
    _with,
    angular_statistics,
    beam_central_outcomes,
    beam_outcomes,
    beam_provenance,
    check_beams_for_request,
    read_reference_files,
    read_request,
    reference_outcomes,
    relative_l2,
    render_production,
    tracer_options,
    weighted_quantile,
    white_sky,
)
from spectre.Visualization.RenderBeams import (
    merge_beams,
    quadrature_nodes,
    subdivision_grid,
)

logger = logging.getLogger(__name__)

PLAN_SCHEMA = "SpECTRE beam repair plan"
STUDY_SCHEMA = "SpECTRE beam repair study"
TRACE_SCHEMA = "SpECTRE beam repair trace report"
CHUNK_SCHEMA = "SpECTRE beam repair rows"
CHUNK_GROUP = "BeamRepairRows"
VERSION = 1

PERSPECTIVE = "Perspective(OpeningAngle)"
# Lattice spacing 1 / LATTICE pixels and the squared disk radius (2 pixels)
LATTICE = 6
DISK_RADIUS = 12
DISK_RADIUS2 = DISK_RADIUS**2
SCREENING_QUADRATURE = (16, 32)
# Node grids whose positions candidates must not coincide with
SCORING_QUADRATURES = ((8, 16), (16, 32))
DEFAULT_BUDGETS = (0, 26, 52, 104)
COINCIDENCE_ULPS = 32
# A label of the study rows only: they never enter a production batch
STUDY_BATCH = 7002
DEFAULT_CHUNK_SIZE = 64
# Local sample-ID code: offsets (in lattice units) within +-LOCAL_HALF
LOCAL_HALF = DISK_RADIUS + LATTICE // 2
LOCAL_SPAN = 2 * LOCAL_HALF + 1

M_RULE = Rule("residual_median", thresholds=(0.3,), fraction=0.10)
E_RULE = Rule("extent", thresholds=(2.0 * np.pi,), fraction=0.001)
RULES = {"M": M_RULE, "E": E_RULE}


@dataclass(frozen=True)
class Arm:
    """A placement arm: which parents it targets ('all', 'M' or 'E') and its
    node weights ('area' a = 1 / N_q, 'risk' a = lambda [flag], 'gauss'
    a = lambda)."""

    name: str
    targets: str
    weighting: str
    optional: bool = False


ARMS = {
    arm.name: arm
    for arm in (
        Arm("U", "all", "area"),
        Arm("M-area", "M", "area"),
        Arm("E-area", "E", "area"),
        Arm("M-risk", "M", "risk"),
        Arm("E-risk", "E", "risk"),
        Arm("M-gauss", "M", "gauss", optional=True),
        Arm("E-gauss", "E", "gauss", optional=True),
    )
}
DEFAULT_ARMS = tuple(name for name, arm in ARMS.items() if not arm.optional)
OPTIONAL_ARMS = tuple(name for name, arm in ARMS.items() if arm.optional)
GROUPS = ("default", "optional")

ORACLE_SIZES = (2, 4, 6, 13)
TAIL_THRESHOLDS = (0.005, 0.01, 0.05)
NUM_WORST = 5
VARIANTS = (CONSERVATIVE, INCLUSIVE)
VISIBILITY_ONLY = OUTCOMES.index("escaped_without_crossing")


# ---------------------------------------------------------------------------
# Lattice and launch encoding
# ---------------------------------------------------------------------------


def coincidence_tolerance(values) -> np.ndarray:
    """Componentwise tolerance 32 eps max(1, |x|)."""
    values = np.asarray(values, dtype=float)
    return (
        COINCIDENCE_ULPS * np.finfo(float).eps * np.maximum(1.0, np.abs(values))
    )


def disk_offsets() -> np.ndarray:
    """Lattice offsets (di, dj) of the closed disk di^2 + dj^2 <= 144,
    ordered by (dj, di)."""
    span = np.arange(-DISK_RADIUS, DISK_RADIUS + 1)
    dj, di = np.meshgrid(span, span, indexing="ij")
    inside = di**2 + dj**2 <= DISK_RADIUS2
    return np.column_stack([di[inside], dj[inside]]).astype(np.int64)


def canonical_keys(keys) -> np.ndarray:
    """Unique lattice keys (n, 2) sorted by (j, i)."""
    keys = np.asarray(keys, dtype=np.int64).reshape(-1, 2)
    if len(keys) == 0:
        return keys
    keys = np.unique(keys, axis=0)
    return keys[np.lexsort((keys[:, 0], keys[:, 1]))]


def candidate_pool(targets, resolution) -> np.ndarray:
    """Lattice keys of the union of the disks around the target parents,
    sorted by (j, i)."""
    nx = int(resolution[0])
    targets = np.asarray(targets, dtype=np.int64).reshape(-1)
    if len(targets) == 0:
        return np.zeros((0, 2), dtype=np.int64)
    centers = LATTICE * np.column_stack([targets % nx, targets // nx])
    offsets = disk_offsets()
    return canonical_keys(
        (centers[:, np.newaxis, :] + offsets[np.newaxis, :, :]).reshape(-1, 2)
    )


def launch_encoding(keys, resolution) -> Dict[str, np.ndarray]:
    """Parent pixel, offset and launch of lattice keys x = (i, j) / 6.

    The parent is floor(x + 1/2) = floor((i + 3) / 6), clamped to the frame
    for bookkeeping only; the offset is (i - 6 X) / 6, correctly rounded.
    Checks that the camera's launch X + o (as `trace_beams` computes it) is
    x within the coincidence tolerance and maps back to the key. Raises
    `ValueError` otherwise."""
    nx, ny = (int(n) for n in resolution)
    keys = np.asarray(keys, dtype=np.int64).reshape(-1, 2)
    center = (keys + LATTICE // 2) // LATTICE
    column = np.clip(center[:, 0], 0, nx - 1)
    line = np.clip(center[:, 1], 0, ny - 1)
    parent = np.column_stack([column, line])
    local = keys - LATTICE * parent
    if np.any(np.abs(local) > LOCAL_HALF):
        raise ValueError(
            "A launch is farther than the local ID range from its parent:"
            f" {keys[np.any(np.abs(local) > LOCAL_HALF, axis=1)][:5].tolist()}."
        )
    offset = local / float(LATTICE)
    launch = parent.astype(float) + offset
    intended = keys / float(LATTICE)
    if np.any(np.abs(launch - intended) > coincidence_tolerance(intended)):
        raise ValueError("A launch doesn't reproduce its lattice position.")
    if not np.array_equal(np.round(launch * LATTICE).astype(np.int64), keys):
        raise ValueError("A launch doesn't map back to its lattice key.")
    return {
        "RayIndex": (line * nx + column).astype(np.int64),
        "Local": (
            (local[:, 0] + LOCAL_HALF) + LOCAL_SPAN * (local[:, 1] + LOCAL_HALF)
        ),
        "PixelOffset": offset,
        "Clamped": np.any(center != parent, axis=1),
        "Launch": launch,
    }


def existing_lattice_keys(rows: Dict, resolution) -> Tuple[np.ndarray, int]:
    """Lattice keys of the saved launches that coincide with a lattice point,
    and the number of off-lattice launches (never snapped).

    A component equal (bitwise) to a known third of the production
    subdivision converts exactly; any other component is on the lattice if
    it lies within the coincidence tolerance of a lattice point."""
    nx = int(resolution[0])
    ray = np.asarray(rows["RayIndex"]).astype(np.int64).reshape(-1)
    offsets = np.asarray(rows["PixelOffset"], dtype=float).reshape(-1, 2)
    pixel = np.column_stack([ray % nx, ray // nx])
    grid = np.unique(subdivision_grid(3)[:, 0])
    exact_values = {float(grid[0]): -2, 0.0: 0, float(grid[2]): 2}
    keys = np.zeros((len(ray), 2), dtype=np.int64)
    on_lattice = np.ones(len(ray), dtype=bool)
    for axis in range(2):
        value = offsets[:, axis]
        exact = np.zeros(len(ray), dtype=bool)
        exact_key = np.zeros(len(ray), dtype=np.int64)
        for third, units in exact_values.items():
            match = value == third
            exact |= match
            exact_key[match] = units
        position = pixel[:, axis] + value
        nearest = np.round(position * LATTICE)
        close = np.abs(position - nearest / LATTICE) <= coincidence_tolerance(
            np.maximum(np.abs(position), np.abs(nearest / LATTICE))
        )
        keys[:, axis] = np.where(
            exact, LATTICE * pixel[:, axis] + exact_key, nearest
        )
        on_lattice &= exact | close
    return canonical_keys(keys[on_lattice]), int(np.sum(~on_lattice))


def coincident_keys(keys, points) -> np.ndarray:
    """Whether each lattice key coincides with any point (componentwise
    within the coincidence tolerance)."""
    keys = np.asarray(keys, dtype=np.int64).reshape(-1, 2)
    points = np.asarray(points, dtype=float).reshape(-1, 2)
    result = np.zeros(len(keys), dtype=bool)
    if len(keys) == 0 or len(points) == 0:
        return result
    positions = keys / float(LATTICE)
    tree = cKDTree(points)
    radius = float(np.max(coincidence_tolerance(positions))) * 2.0
    for k, nearby in enumerate(
        tree.query_ball_point(positions, r=radius, p=np.inf)
    ):
        if not nearby:
            continue
        difference = np.abs(points[nearby] - positions[k])
        result[k] = bool(
            np.any(
                np.all(
                    difference
                    <= coincidence_tolerance(
                        np.maximum(np.abs(points[nearby]), np.abs(positions[k]))
                    ),
                    axis=1,
                )
            )
        )
    return result


def node_positions(parents, nodes, resolution) -> np.ndarray:
    """z_q = X_P + p_q (p, q, 2)."""
    nx = int(resolution[0])
    parents = np.asarray(parents, dtype=np.int64).reshape(-1)
    centers = np.column_stack([parents % nx, parents // nx]).astype(float)
    return centers[:, np.newaxis, :] + np.asarray(nodes)[np.newaxis, :, :]


# ---------------------------------------------------------------------------
# Greedy placement
# ---------------------------------------------------------------------------


def squared_distances(points, x) -> np.ndarray:
    """|z - x|^2 with the arithmetic of the placement (dx^2 + dy^2)."""
    points = np.asarray(points, dtype=float).reshape(-1, 2)
    dx = points[:, 0] - x[0]
    dy = points[:, 1] - x[1]
    return dx * dx + dy * dy


def dense_gains(candidates, points, a, b) -> np.ndarray:
    """Gains of every candidate by a plain loop over all nodes (an oracle
    for small problems)."""
    candidates = np.asarray(candidates, dtype=np.int64).reshape(-1, 2)
    points = np.asarray(points, dtype=float).reshape(-1, 2)
    a = np.asarray(a, dtype=float).reshape(-1)
    b = np.asarray(b, dtype=float).reshape(-1)
    gains = np.zeros(len(candidates))
    for c, key in enumerate(candidates):
        d2 = squared_distances(points, key / float(LATTICE))
        gains[c] = math.fsum(
            float(a[n] * (b[n] - d2[n]))
            for n in range(len(points))
            if a[n] > 0.0 and d2[n] < b[n]
        )
    return gains


@dataclass
class Placement:
    """Greedy placement of one arm: the launches in order, the gain of each,
    the proxy L before and after each step and whether it saturated."""

    keys: np.ndarray
    gains: List[float]
    proxy: List[float]
    saturated: bool
    num_candidates: int
    num_pairs: int

    def prefix(self, budget: int) -> np.ndarray:
        return self.keys[: min(int(budget), len(self.keys))]

    def achieved(self, budget: int) -> int:
        return min(int(budget), len(self.keys))


def greedy_placement(
    candidates, points, a, b, max_count: int, chunk_size: int = 1024
) -> Placement:
    """Place up to 'max_count' launches greedily (see the module
    documentation). 'candidates' are lattice keys, 'points' the nodes z
    (n, 2), 'a' their weights and 'b' their squared distances to the nearest
    anchor. Only node-candidate pairs with |z - x|^2 < b are kept (sparse),
    built in chunks of candidates; gains are exactly rounded sums, so they
    don't depend on the order of the nodes or the chunks."""
    candidates = canonical_keys(candidates)
    points = np.asarray(points, dtype=float).reshape(-1, 2)
    a = np.asarray(a, dtype=float).reshape(-1).copy()
    b = np.asarray(b, dtype=float).reshape(-1).copy()
    if not (len(points) == len(a) == len(b)):
        raise ValueError("Nodes, weights and distances differ in length.")
    if np.any(a < 0.0) or not np.all(np.isfinite(a)):
        raise ValueError("Node weights must be finite and nonnegative.")
    if np.any(~np.isfinite(b) & (a > 0.0)):
        raise ValueError("A weighted node has no finite anchor distance.")
    weighted = np.nonzero(a > 0.0)[0]
    proxy = [math.fsum(a[weighted] * b[weighted])]
    active = weighted[b[weighted] > 0.0]
    num = len(candidates)
    pair_node, pair_d2, counts = [], [], np.zeros(num, dtype=np.int64)
    if len(active) and num:
        tree = cKDTree(points[active])
        # Inflated so that roundoff in the tree's distances drops no pair
        radius = math.sqrt(float(np.max(b[active]))) * (1.0 + 1e-12)
        positions = candidates / float(LATTICE)
        for start in range(0, num, int(chunk_size)):
            chunk = positions[start : start + int(chunk_size)]
            for c, nearby in enumerate(tree.query_ball_point(chunk, r=radius)):
                nodes = active[np.sort(np.asarray(nearby, dtype=np.int64))]
                d2 = squared_distances(points[nodes], chunk[c])
                keep = d2 < b[nodes]
                pair_node.append(nodes[keep])
                pair_d2.append(d2[keep])
                counts[start + c] = int(np.sum(keep))
    else:
        pair_node = [np.zeros(0, dtype=np.int64)] * num
        pair_d2 = [np.zeros(0)] * num
    pointer = np.concatenate([[0], np.cumsum(counts)])
    nodes_of = np.concatenate(pair_node) if num else np.zeros(0, dtype=np.int64)
    d2_of = np.concatenate(pair_d2) if num else np.zeros(0)
    # Candidates of each node (inverse map)
    order = np.argsort(nodes_of, kind="stable")
    owners = np.repeat(np.arange(num), counts)[order]
    node_pointer = np.searchsorted(nodes_of[order], np.arange(len(points) + 1))

    def gain(c):
        nodes = nodes_of[pointer[c] : pointer[c + 1]]
        d2 = d2_of[pointer[c] : pointer[c + 1]]
        positive = d2 < b[nodes]
        return math.fsum(
            a[nodes[positive]] * (b[nodes[positive]] - d2[positive])
        )

    gains = np.array([gain(c) for c in range(num)], dtype=float)
    chosen, chosen_gains = [], []
    saturated = False
    for _ in range(int(max_count)):
        if num == 0:
            saturated = True
            break
        best = int(np.argmax(gains))
        if not gains[best] > 0.0:
            saturated = True
            break
        chosen.append(best)
        chosen_gains.append(float(gains[best]))
        gains[best] = -np.inf
        nodes = nodes_of[pointer[best] : pointer[best + 1]]
        d2 = d2_of[pointer[best] : pointer[best + 1]]
        closer = d2 < b[nodes]
        changed = nodes[closer]
        b[changed] = d2[closer]
        affected = np.unique(
            np.concatenate(
                [owners[node_pointer[n] : node_pointer[n + 1]] for n in changed]
                + [np.zeros(0, dtype=np.int64)]
            )
        )
        for c in affected:
            if np.isfinite(gains[c]):
                gains[c] = gain(c)
        proxy.append(math.fsum(a[weighted] * b[weighted]))
    if len(chosen) == int(max_count) and num > 0:
        remaining = gains[np.isfinite(gains)]
        saturated = not bool(np.any(remaining > 0.0))
    return Placement(
        keys=candidates[chosen].reshape(-1, 2),
        gains=chosen_gains,
        proxy=proxy,
        saturated=saturated,
        num_candidates=num,
        num_pairs=int(len(nodes_of)),
    )


# ---------------------------------------------------------------------------
# Screening (16 x 32, base frame, no reference)
# ---------------------------------------------------------------------------


@dataclass
class Screening:
    """The base frame at the screening quadrature: the cohort, B, the frozen
    M and E decisions and their digests."""

    index: FrameIndex
    trusted: TrustedClasses
    cohort: np.ndarray
    request_parents: np.ndarray
    request_masks: np.ndarray
    features: Features
    geometry: StudyGeometry
    node_flags: Dict[str, np.ndarray]
    flagged: Dict[str, np.ndarray]
    selected: Dict[str, np.ndarray]
    decision_digest: str


def check_projection(metadata: Dict):
    projection = str(metadata.get("Projection", ""))
    if projection != PERSPECTIVE:
        raise ValueError(
            f"The repair study supports only the projection '{PERSPECTIVE}',"
            f" not '{projection}'."
        )


def check_controls(geometry: StudyGeometry, name: str):
    failures = {}
    for key, field_name in (
        ("ProductionOwnerCheck", "Mismatches"),
        ("DistanceInvariant", "Violations"),
    ):
        if geometry.checks[key][field_name] != 0:
            failures[key] = geometry.checks[key]
    if failures:
        raise ValueError(
            f"The production control failed at quadrature {name}: {failures}."
        )


def select_cohort(request_parents, masks, cohort=None) -> np.ndarray:
    """The unmasked request parents (RayIndex order), or the given cohort
    after checking that it holds only unmasked request parents."""
    request_parents = np.asarray(request_parents, dtype=np.int64)
    unmasked = np.sort(request_parents[np.asarray(masks) == 0])
    if cohort is None:
        return unmasked
    cohort = np.asarray(cohort, dtype=np.int64).reshape(-1)
    if len(np.unique(cohort)) != len(cohort):
        raise ValueError("The cohort repeats parents.")
    outside = np.setdiff1d(cohort, request_parents)
    masked = np.setdiff1d(np.intersect1d(cohort, request_parents), unmasked)
    if len(outside) or len(masked):
        raise ValueError(
            f"The cohort has parents outside the request {outside.tolist()}"
            f" or masked parents {masked.tolist()}."
        )
    missing = np.setdiff1d(unmasked, cohort)
    if len(missing):
        raise ValueError(
            f"Missing unmasked request parents {missing.tolist()}."
        )
    return np.sort(cohort)


def screen(
    beam_set: BeamSet,
    request_parents,
    cohort=None,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
) -> Screening:
    """Recompute B and the frozen decisions on the base frame at 16 x 32."""
    check_projection(beam_set.metadata)
    image = render_production(beam_set, white_sky, SCREENING_QUADRATURE)
    index = frame_index(image)
    trusted = trusted_classes(index, beam_set.arrays)
    request_parents = np.asarray(request_parents, dtype=np.int64).reshape(-1)
    if len(np.unique(request_parents)) != len(request_parents):
        raise ValueError("The request repeats parents.")
    request_masks = index.mask_code[request_parents]
    cohort = select_cohort(request_parents, request_masks, cohort)
    if len(cohort) == 0:
        raise ValueError("The cohort is empty.")
    features, geometry = compute_features(
        image, index, trusted, cohort, num_neighbors, neighbor_radius
    )
    check_controls(geometry, "16x32")
    masks, selected, digest = decide(list(RULES.values()), features)
    node_flags = {name: masks[rule.base] for name, rule in RULES.items()}
    return Screening(
        index=index,
        trusted=trusted,
        cohort=cohort,
        request_parents=request_parents,
        request_masks=request_masks,
        features=features,
        geometry=geometry,
        node_flags=node_flags,
        flagged={
            name: flagged_weight(node_flags[name], features.lam)
            for name in RULES
        },
        selected={name: selected[rule] for name, rule in RULES.items()},
        decision_digest=digest,
    )


def arm_targets(arm: Arm, screening: Screening) -> np.ndarray:
    if arm.targets == "all":
        return np.ones(len(screening.cohort), dtype=bool)
    return screening.selected[arm.targets].copy()


def arm_weights(arm: Arm, screening: Screening) -> np.ndarray:
    """Node weights a (p, q) of an arm."""
    lam = screening.features.lam
    targets = arm_targets(arm, screening)[:, np.newaxis]
    if arm.weighting == "area":
        return np.where(targets, 1.0 / lam.shape[1], 0.0) * np.ones_like(lam)
    if arm.weighting == "risk":
        return np.where(targets & screening.node_flags[arm.targets], lam, 0.0)
    if arm.weighting == "gauss":
        return np.where(targets, lam, 0.0)
    raise ValueError(f"Unknown weighting '{arm.weighting}'.")


# ---------------------------------------------------------------------------
# Plan
# ---------------------------------------------------------------------------


def _sha256_json(content) -> str:
    text = json.dumps(content, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()


def plan_digest(plan: Dict) -> str:
    return _sha256_json({k: v for k, v in plan.items() if k != "PlanDigest"})


def _keys_digest(label: str, keys) -> str:
    keys = np.ascontiguousarray(np.asarray(keys, dtype="<i8").reshape(-1, 2))
    digest = hashlib.sha256(f"BeamRepairKeys v1 {label} {len(keys)}\n".encode())
    digest.update(keys.tobytes())
    return digest.hexdigest()


def chunk_digest(cache_key: str, launches) -> str:
    """Identity of a chunk: the configuration and its launch identities."""
    table = np.asarray(launches, dtype=float).reshape(-1, 4)
    digest = hashlib.sha256(b"BeamRepairChunk v1\n")
    digest.update(cache_key.encode())
    digest.update(identity_digest(table).encode())
    return digest.hexdigest()


def _check_budgets(budgets) -> Tuple[int, ...]:
    budgets = tuple(sorted({int(k) for k in budgets}))
    if not budgets or budgets[0] < 0:
        raise ValueError(f"Budgets must be nonnegative, got {list(budgets)}.")
    if 0 not in budgets:
        budgets = (0,) + budgets
    return budgets


def _check_arms(arms, optional: bool) -> Tuple[str, ...]:
    names = tuple(arms) if arms else DEFAULT_ARMS
    unknown = [name for name in names if name not in ARMS]
    if unknown:
        raise ValueError(f"Unknown arms {unknown} (known: {list(ARMS)}).")
    if optional:
        names = names + tuple(n for n in OPTIONAL_ARMS if n not in names)
    return tuple(name for name in ARMS if name in names)


def exclusion_points(request: ValidationRequest) -> np.ndarray:
    """Scoring node positions of every request parent at the request's
    quadratures and at 8 x 16 and 16 x 32."""
    quadratures = sorted(
        {tuple(int(n) for n in q) for q in request.quadratures}
        | set(SCORING_QUADRATURES)
    )
    points = []
    for quadrature in quadratures:
        nodes, _ = quadrature_nodes(
            quadrature[0], quadrature[1], request.filter_radius
        )
        points.append(
            node_positions(request.parents, nodes, request.resolution).reshape(
                -1, 2
            )
        )
    return np.concatenate(points)


def plan_repair(
    request: ValidationRequest,
    beam_set: BeamSet,
    budgets: Sequence[int] = DEFAULT_BUDGETS,
    arms: Sequence[str] = (),
    optional_arms: bool = False,
    cohort: Optional[Sequence[int]] = None,
    cohort_source: Optional[str] = None,
    frozen: Optional[Sequence[Rule]] = None,
    frozen_source: Optional[Dict] = None,
    chunk_size: int = DEFAULT_CHUNK_SIZE,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
    request_path: Optional[str] = None,
) -> Dict:
    """The immutable placement plan (offline: no tracing, no background)."""
    check_projection(beam_set.metadata)
    check_beams_for_request(request, beam_set)
    budgets = _check_budgets(budgets)
    arm_names = _check_arms(arms, optional_arms)
    if int(chunk_size) < 1:
        raise ValueError("The chunk size must be positive.")
    if frozen is not None:
        missing = [
            rule.label for rule in RULES.values() if rule not in set(frozen)
        ]
        if missing:
            raise ValueError(
                f"The frozen rules lack the screening rules {missing}."
            )
    resolution = tuple(int(n) for n in request.resolution)
    screening = screen(
        beam_set, request.parents, cohort, num_neighbors, neighbor_radius
    )
    geometry = screening.geometry
    cohort = screening.cohort
    points = node_positions(cohort, geometry.nodes, resolution)
    b0 = geometry.nearest.distance2
    existing, off_lattice = existing_lattice_keys(
        screening.index.rows, resolution
    )
    existing_set = {tuple(key) for key in existing.tolist()}
    excluded_points = exclusion_points(request)
    max_budget = max(budgets)

    placements, arm_entries = {}, {}
    for name in arm_names:
        arm = ARMS[name]
        targets = arm_targets(arm, screening)
        a = arm_weights(arm, screening)
        pool = candidate_pool(cohort[targets], resolution)
        is_existing = np.array(
            [tuple(key) in existing_set for key in pool.tolist()], dtype=bool
        ).reshape(-1)
        near_node = coincident_keys(pool, excluded_points)
        available = pool[~is_existing & ~near_node]
        placement = greedy_placement(
            available,
            points.reshape(-1, 2),
            a.reshape(-1),
            b0.reshape(-1),
            max_budget,
        )
        placements[name] = placement
        arm_entries[name] = {
            "Targets": [int(p) for p in cohort[targets]],
            "NumTargets": int(np.sum(targets)),
            "Selection": arm.targets,
            "Weighting": arm.weighting,
            "Optional": arm.optional,
            "Candidates": {
                "Pool": int(len(pool)),
                "ExistingLaunches": int(np.sum(is_existing)),
                "ScoringNodes": int(np.sum(near_node & ~is_existing)),
                "Available": int(len(available)),
            },
            "Pairs": placement.num_pairs,
            "Launches": placement.keys.tolist(),
            "Gains": placement.gains,
            "Proxy": placement.proxy,
            "Saturated": placement.saturated,
            "Prefixes": {
                str(k): {
                    "Achieved": placement.achieved(k),
                    "Digest": _keys_digest(f"{name} {k}", placement.prefix(k)),
                    "ProxyReduction": (
                        placement.proxy[0]
                        - placement.proxy[placement.achieved(k)]
                    ),
                    "PredictedReduction": math.fsum(
                        placement.gains[: placement.achieved(k)]
                    ),
                }
                for k in budgets
            },
        }

    # Union of the launches, with the first budget (level) that needs each
    levels = [k for k in budgets if k > 0]
    union = {}
    for group, optional in zip(GROUPS, (False, True)):
        for name in arm_names:
            if ARMS[name].optional != optional:
                continue
            for position, key in enumerate(placements[name].keys.tolist()):
                level = next(k for k in levels if position < k)
                key = tuple(key)
                if key not in union:
                    union[key] = (GROUPS.index(group), level)
                elif union[key][0] == GROUPS.index(group):
                    union[key] = (union[key][0], min(union[key][1], level))
    keys = canonical_keys(list(union))
    encoding = launch_encoding(keys, resolution)
    if np.any(coincident_keys(keys, excluded_points)) or np.any(
        coincident_keys(
            keys,
            node_positions(
                screening.index.rows["RayIndex"], np.zeros((1, 2)), resolution
            )[:, 0, :]
            + screening.index.rows["PixelOffset"],
        )
    ):
        raise ValueError(
            "Planned launch coincides with a node or saved position."
        )
    max_sample = int(np.max(screening.index.rows["SampleId"]))
    sample_id = max_sample + 1 + encoding["Local"]
    optional_levels = {}
    for name in arm_names:
        if ARMS[name].optional:
            for position, key in enumerate(placements[name].keys.tolist()):
                level = next(k for k in levels if position < k)
                optional_levels[tuple(key)] = min(
                    level, optional_levels.get(tuple(key), level)
                )
    group_of = np.array([union[tuple(k)][0] for k in keys.tolist()], dtype=int)
    level_of = np.array([union[tuple(k)][1] for k in keys.tolist()], dtype=int)
    identities = np.column_stack(
        [encoding["RayIndex"], sample_id, encoding["PixelOffset"]]
    ).reshape(-1, 4)
    if len(np.unique(identities[:, :2], axis=0)) != len(keys):
        raise ValueError("Two planned launches share a sample identity.")
    cache_key = request.cache_key
    launches, chunks = [], []
    for group in range(len(GROUPS)):
        for level in levels:
            members = np.nonzero((group_of == group) & (level_of == level))[0]
            # Split by earliest optional use to preserve the default cost.
            by_level = {}
            for member in members:
                early = min(
                    level, optional_levels.get(tuple(keys[member]), level)
                )
                by_level.setdefault(early, []).append(member)
            for early, part in (
                (early, rows[start : start + chunk_size])
                for early, rows in sorted(by_level.items())
                for start in range(0, len(rows), chunk_size)
            ):
                first = len(launches)
                for k in part:
                    launches.append(
                        [
                            int(keys[k, 0]),
                            int(keys[k, 1]),
                            int(encoding["RayIndex"][k]),
                            int(sample_id[k]),
                            float(encoding["PixelOffset"][k, 0]),
                            float(encoding["PixelOffset"][k, 1]),
                            int(level),
                            int(group),
                            bool(encoding["Clamped"][k]),
                        ]
                    )
                chunks.append(
                    {
                        "Id": len(chunks),
                        "Group": GROUPS[group],
                        "Level": int(level),
                        "CombinedLevel": int(early),
                        "First": first,
                        "Count": len(part),
                        "Digest": chunk_digest(cache_key, identities[part]),
                    }
                )

    def cumulative(group):
        return {
            str(k): int(np.sum((group_of == group) & (level_of <= k)))
            for k in levels
        }

    default_names = [n for n in arm_names if not ARMS[n].optional]
    common = {
        str(k): min(
            (placements[n].achieved(k) for n in default_names), default=0
        )
        for k in budgets
    }
    overlap = {
        str(k): {
            f"{lhs}&{rhs}": int(
                len(
                    {tuple(x) for x in placements[lhs].prefix(k).tolist()}
                    & {tuple(x) for x in placements[rhs].prefix(k).tolist()}
                )
            )
            for i, lhs in enumerate(arm_names)
            for rhs in arm_names[i + 1 :]
        }
        for k in levels
    }
    selected_m, selected_e = screening.selected["M"], screening.selected["E"]
    plan = {
        "Schema": PLAN_SCHEMA,
        "Version": VERSION,
        "Inputs": {
            "Baseline": beam_provenance(beam_set),
            "BeamSettings": _jsonable(beam_set.metadata),
            "CacheKey": cache_key,
            "Frame": int(request.frame),
            "Resolution": list(resolution),
            "Projection": str(beam_set.metadata.get("Projection")),
            "Request": {
                "Path": (
                    None
                    if request_path is None
                    else os.path.abspath(request_path)
                ),
                "RequestDigest": request.request_digest,
                "RayFingerprint": request.ray_fingerprint,
                "Parents": [int(p) for p in request.parents],
                "Quadratures": [list(map(int, q)) for q in request.quadratures],
                "FilterRadius": float(request.filter_radius),
            },
            "Frozen": frozen_source,
        },
        "Settings": {
            "Lattice": LATTICE,
            "DiskRadius2": DISK_RADIUS2,
            "ScreeningQuadrature": list(SCREENING_QUADRATURE),
            "ScoringQuadratures": [list(q) for q in SCORING_QUADRATURES],
            "Budgets": list(budgets),
            "Arms": list(arm_names),
            "ChunkSize": int(chunk_size),
            "CoincidenceUlps": COINCIDENCE_ULPS,
            "StudyBatch": STUDY_BATCH,
            "MaxBaseSampleId": max_sample,
            "LocalHalf": LOCAL_HALF,
            "NumNeighbors": int(num_neighbors),
            "NeighborRadius": float(neighbor_radius),
            "Rules": {
                name: {"Label": rule.label, "Spec": rule.to_json()}
                for name, rule in RULES.items()
            },
        },
        "Cohort": {
            "Parents": [int(p) for p in screening.cohort],
            "Source": cohort_source or "unmasked parents of the request",
            "MaskedRequestParents": [
                int(p)
                for p, m in zip(
                    screening.request_parents, screening.request_masks
                )
                if m != 0
            ],
        },
        "Screening": {
            "FeatureDigest": screening.features.digest,
            "GeometryDigest": screening.geometry.digest,
            "DecisionDigest": screening.decision_digest,
            "FlaggedWeight": {
                name: [float(v) for v in screening.flagged[name]]
                for name in RULES
            },
            "Selected": {
                name: [int(p) for p in cohort[screening.selected[name]]]
                for name in RULES
            },
            "Overlap": {
                "Both": int(np.sum(selected_m & selected_e)),
                "MOnly": int(np.sum(selected_m & ~selected_e)),
                "EOnly": int(np.sum(~selected_m & selected_e)),
                "Neither": int(np.sum(~selected_m & ~selected_e)),
            },
        },
        "ExistingLaunches": {
            "OnLattice": int(len(existing)),
            "OffLattice": off_lattice,
        },
        "Arms": arm_entries,
        "CommonCounts": common,
        "LaunchOverlap": overlap,
        "LaunchColumns": [
            "I",
            "J",
            "RayIndex",
            "SampleId",
            "OffsetRight",
            "OffsetDown",
            "Level",
            "Group",
            "Clamped",
        ],
        "Launches": launches,
        "Chunks": chunks,
        "Integrations": {
            "Default": cumulative(0),
            "Optional": cumulative(1),
            "WithOptional": {
                str(k): sum(
                    c["Count"] for c in chunks if c["CombinedLevel"] <= k
                )
                for k in levels
            },
            "Bound": {str(k): int(len(default_names) * k) for k in levels},
        },
    }
    plan = _jsonable(plan)
    plan["PlanDigest"] = plan_digest(plan)
    return plan


def read_plan(path: str) -> Dict:
    with open(path) as open_file:
        plan = json.load(open_file)
    if plan.get("Schema") != PLAN_SCHEMA or plan.get("Version") != VERSION:
        raise ValueError(f"'{path}' isn't a beam repair plan of version 1.")
    if plan_digest(plan) != plan.get("PlanDigest"):
        raise ValueError(f"The plan '{path}' doesn't match its digest.")
    return plan


def write_plan(plan: Dict, path: str) -> str:
    """Write the plan, or accept an identical existing plan (a deterministic
    restart). Returns 'written' or 'identical'; raises if another plan
    exists under the name."""
    if os.path.exists(path):
        existing = read_plan(path)
        if existing["PlanDigest"] != plan["PlanDigest"]:
            raise ValueError(
                f"The plan '{path}' already exists and differs (digest"
                f" {existing['PlanDigest']}, new {plan['PlanDigest']})."
                " Choose a fresh output prefix."
            )
        return "identical"
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    _write_json(path, plan)
    return "written"


def plan_launches(plan: Dict) -> Dict[str, np.ndarray]:
    table = plan["Launches"]
    columns = plan["LaunchColumns"]

    def column(name, dtype):
        values = [row[columns.index(name)] for row in table]
        return np.asarray(values, dtype=dtype)

    return {
        "Keys": (
            np.column_stack(
                [column("I", np.int64), column("J", np.int64)]
            ).reshape(-1, 2)
        ),
        "RayIndex": column("RayIndex", np.int64),
        "SampleId": column("SampleId", np.int64),
        "PixelOffset": (
            np.column_stack(
                [column("OffsetRight", float), column("OffsetDown", float)]
            ).reshape(-1, 2)
        ),
        "Level": column("Level", np.int64),
        "Group": column("Group", np.int64),
    }


def summarize_plan(plan: Dict) -> List[str]:
    lines = [
        (
            f"Plan {plan['PlanDigest'][:16]}: cohort"
            f" {len(plan['Cohort']['Parents'])} parents, masked request parents"
            f" {plan['Cohort']['MaskedRequestParents']}"
        ),
        f"Selected M {plan['Screening']['Selected']['M']}",
        f"Selected E {plan['Screening']['Selected']['E']}",
        f"Overlap {plan['Screening']['Overlap']}",
        (
            "Existing launches on the lattice"
            f" {plan['ExistingLaunches']['OnLattice']}, off it"
            f" {plan['ExistingLaunches']['OffLattice']}"
        ),
    ]
    for name, entry in plan["Arms"].items():
        prefixes = ", ".join(
            f"K={k}: {p['Achieved']} (L -{p['ProxyReduction']:.4g})"
            for k, p in entry["Prefixes"].items()
        )
        lines.append(
            f"{name}: {entry['NumTargets']} targets, candidates"
            f" {entry['Candidates']}, saturated {entry['Saturated']},"
            f" L0 {entry['Proxy'][0]:.4g}; {prefixes}"
        )
    lines.append(f"Common counts {plan['CommonCounts']}")
    lines.append(
        "Union launches per budget (fresh integrations, cumulative):"
        f" default {plan['Integrations']['Default']}, optional"
        f" {plan['Integrations']['Optional']}, bound"
        f" {plan['Integrations']['Bound']}"
    )
    return lines


# ---------------------------------------------------------------------------
# Trace (explicit)
# ---------------------------------------------------------------------------


def chunk_path(prefix: str, chunk_id: int, partial: bool = False) -> str:
    return f"{prefix}_chunk{int(chunk_id):04d}.h5" + (
        ".partial" if partial else ""
    )


def _chunk_identities(launches: Dict, chunk: Dict) -> np.ndarray:
    rows = slice(chunk["First"], chunk["First"] + chunk["Count"])
    return np.column_stack(
        [
            launches["RayIndex"][rows],
            launches["SampleId"][rows],
            launches["PixelOffset"][rows],
        ]
    ).reshape(-1, 4)


def write_chunk(path: str, arrays: Dict, metadata: Dict, attrs: Dict):
    """Write the rows of a chunk to a partial file, then rename it."""
    import uuid

    from spectre.RayTracer.ReadBeams import ARRAYS

    partial = path + "." + uuid.uuid4().hex + ".partial"
    with h5py.File(partial, "w-") as h5file:
        group = h5file.create_group(CHUNK_GROUP)
        for name in ARRAYS:
            group.create_dataset(name, data=np.asarray(arrays[name]))
        stored = group.create_group("Metadata")
        for key, value in metadata.items():
            if isinstance(value, str):
                stored.attrs[key] = value
            elif isinstance(value, (bool, int, float, np.number)):
                stored.attrs[key] = float(value)
            else:
                stored.attrs[key] = json.dumps(_jsonable(value))
        for key, value in attrs.items():
            group.attrs[key] = value
    os.link(partial, path)
    os.unlink(partial)


def read_chunk(path: str) -> Tuple[Dict, Dict, Dict]:
    """(attributes, arrays, metadata) of a study chunk."""
    from spectre.RayTracer.ReadBeams import ARRAYS

    with h5py.File(path, "r") as h5file:
        if CHUNK_GROUP not in h5file:
            raise ValueError(f"'{path}' isn't a beam repair chunk.")
        group = h5file[CHUNK_GROUP]
        attrs = {key: _decode(value) for key, value in group.attrs.items()}
        arrays = {name: group[name][()] for name in ARRAYS}
        metadata = {
            key: _decode(value)
            for key, value in group["Metadata"].attrs.items()
        }
    for key in ("Batches",):
        if isinstance(metadata.get(key), str):
            metadata[key] = json.loads(metadata[key])
    return attrs, arrays, metadata


def check_rows(arrays: Dict, metadata: Dict, identities, cache_key: str):
    """Check traced rows against their planned identities (bitwise) and the
    configuration, and the beam table invariants."""
    from spectre.RayTracer import ReadBeams

    if ReadBeams.cache_key(metadata) != cache_key:
        from spectre.Visualization.BeamRefinement import diff_cache_keys

        raise ValueError(
            "The study rows belong to another configuration:\n  "
            + "\n  ".join(
                diff_cache_keys(cache_key, ReadBeams.cache_key(metadata))
            )
        )
    expected = identity_table(
        {
            "RayIndex": np.asarray(identities[:, 0]).astype(np.int64),
            "SampleId": np.asarray(identities[:, 1]).astype(np.int64),
            "PixelOffset": identities[:, 2:4],
        }
    )
    actual = identity_table(arrays)
    if expected.shape != actual.shape or not np.array_equal(expected, actual):
        raise ValueError(
            "The study rows don't match their planned launches (RayIndex,"
            " SampleId, PixelOffset)."
        )
    ReadBeams.validate(arrays, metadata)


def _chunk_attrs(plan: Dict, chunk: Dict) -> Dict:
    return {
        "Schema": CHUNK_SCHEMA,
        "Version": VERSION,
        "PlanDigest": plan["PlanDigest"],
        "ChunkId": int(chunk["Id"]),
        "ChunkDigest": chunk["Digest"],
        "CacheKey": plan["Inputs"]["CacheKey"],
    }


def load_chunk(path: str, plan: Dict, chunk: Dict, launches: Dict):
    """Read and validate an existing chunk. Raises `ValueError` if it's stale
    (another plan or chunk) or its rows conflict with the plan."""
    attrs, arrays, metadata = read_chunk(path)
    expected = _chunk_attrs(plan, chunk)
    stale = {
        key: (attrs.get(key), value)
        for key, value in expected.items()
        if attrs.get(key) != value
    }
    if stale:
        raise ValueError(
            f"The chunk '{path}' is stale or belongs to another plan"
            f" ({sorted(stale)}). Choose a fresh trace prefix."
        )
    check_rows(
        arrays,
        metadata,
        _chunk_identities(launches, chunk),
        plan["Inputs"]["CacheKey"],
    )
    return arrays, metadata


def check_baseline(plan: Dict, beam_set: BeamSet):
    if plan_digest(plan) != plan["PlanDigest"]:
        raise ValueError("Plan digest mismatch.")
    saved_files = plan["Inputs"]["Baseline"]["Files"]
    if sorted(f["Sha256"] for f in saved_files) != sorted(
        f["Sha256"] for f in beam_provenance(beam_set)["Files"]
    ):
        raise ValueError("Baseline file content differs from the plan.")
    identity = identity_digest(identity_table(beam_set.arrays))
    expected = plan["Inputs"]["Baseline"]["IdentityDigest"]
    if identity != expected:
        raise ValueError(
            "The beam files differ from the plan's baseline (identity digest"
            f" {identity}, expected {expected})."
        )
    from spectre.RayTracer import ReadBeams

    if ReadBeams.cache_key(beam_set.metadata) != plan["Inputs"]["CacheKey"]:
        raise ValueError("The beam files have another configuration.")


def _selected_chunks(plan, max_budget, include_optional) -> List[Dict]:
    return [
        chunk
        for chunk in plan["Chunks"]
        if (chunk["Group"] == "default" or include_optional)
        and (
            max_budget is None
            or chunk["CombinedLevel" if include_optional else "Level"]
            <= int(max_budget)
        )
    ]


def _arm_costs(plan: Dict, available: set) -> Dict:
    """Logical cost of each arm and budget: achieved launches and how many of
    them are traced."""
    result = {}
    for name, entry in plan["Arms"].items():
        keys = [tuple(k) for k in entry["Launches"]]
        result[name] = {
            k: {
                "Achieved": p["Achieved"],
                "Traced": int(
                    sum(key in available for key in keys[: p["Achieved"]])
                ),
            }
            for k, p in entry["Prefixes"].items()
        }
    return result


def _next_report(prefix: str) -> str:
    run = 0
    while os.path.exists(f"{prefix}_trace_run{run}.json"):
        run += 1
    return f"{prefix}_trace_run{run}.json"


def trace_repair(
    plan: Dict,
    beam_set: BeamSet,
    make_tracer: Callable,
    output_prefix: str,
    max_budget: Optional[int] = None,
    include_optional: bool = False,
    max_launches: Optional[int] = None,
) -> Dict:
    """Trace the planned launches that are still missing (see the module
    documentation). 'make_tracer' is only called if a chunk must be traced,
    and the live configuration is checked before any integration."""
    wall_start = time.perf_counter()
    check_baseline(plan, beam_set)
    inputs = plan["Inputs"]
    if (
        inputs["Resolution"] == [128, 96]
        and len(inputs["Request"]["Parents"]) == 28
    ):
        counts = {
            key: len(ids) for key, ids in plan["Screening"]["Selected"].items()
        }
        if len(plan["Cohort"]["Parents"]) != 27 or counts != {"M": 13, "E": 13}:
            raise ValueError(
                f"Unexpected C cohort or selector counts {counts}. Inspect the"
                " plan before tracing."
            )
    real_baseline = {os.path.realpath(path) for path in beam_set.files}
    launches = plan_launches(plan)
    chunks = _selected_chunks(plan, max_budget, include_optional)
    os.makedirs(os.path.dirname(os.path.abspath(output_prefix)), exist_ok=True)
    reused, pending = [], []
    statuses_cached = []
    for chunk in chunks:
        path = chunk_path(output_prefix, chunk["Id"])
        if os.path.realpath(path) in real_baseline:
            raise ValueError(f"The chunk '{path}' would replace a beam file.")
        if os.path.exists(path):
            arrays, _ = load_chunk(path, plan, chunk, launches)
            reused.append(chunk["Id"])
            statuses_cached.append(arrays)
        else:
            pending.append(chunk)
    tracer = None
    completed, integrated_arrays = [], []
    num_integrated = 0
    stopping = "complete"
    for chunk in pending:
        if max_launches is not None and num_integrated + chunk["Count"] > int(
            max_launches
        ):
            stopping = "max_launches"
            break
        if tracer is None:
            tracer = make_tracer()
            check_live_identity(
                plan["Inputs"]["CacheKey"], tracer.metadata(), logger
            )
        identities = _chunk_identities(launches, chunk)
        arrays, metadata = tracer.trace(
            batch=STUDY_BATCH,
            rank=0,
            num_ranks=1,
            output_file_name=None,
            ray_indices=identities[:, 0].astype(np.uint64),
            pixel_offsets=np.ascontiguousarray(identities[:, 2:4]),
            sample_ids=identities[:, 1].astype(np.uint64),
        )
        num_integrated += len(np.asarray(arrays["RayIndex"]))
        check_rows(arrays, metadata, identities, plan["Inputs"]["CacheKey"])
        write_chunk(
            chunk_path(output_prefix, chunk["Id"]),
            arrays,
            metadata,
            _chunk_attrs(plan, chunk),
        )
        completed.append(chunk["Id"])
        integrated_arrays.append(arrays)
        logger.info(
            f"Traced chunk {chunk['Id']} ({chunk['Group']}, budget"
            f" {chunk['Level']}): {chunk['Count']} launches"
        )
    done = set(reused) | set(completed)
    keys = launches["Keys"]
    available = set()
    for chunk in plan["Chunks"]:
        if chunk["Id"] in done:  # validated rows only
            rows = range(chunk["First"], chunk["First"] + chunk["Count"])
            available.update(tuple(keys[r]) for r in rows)

    def counts(tables):
        if not tables:
            return {}
        merged = {
            name: np.concatenate([np.asarray(t[name]) for t in tables])
            for name in ("RayStatus", "BeamValid")
        }
        return status_counts(merged)

    report = {
        "Schema": TRACE_SCHEMA,
        "Version": VERSION,
        "PlanDigest": plan["PlanDigest"],
        "OutputPrefix": os.path.abspath(output_prefix),
        "MaxBudget": max_budget,
        "IncludeOptional": bool(include_optional),
        "MaxLaunches": max_launches,
        "SelectedChunks": [c["Id"] for c in chunks],
        "ReusedChunks": reused,
        "CompletedChunks": completed,
        "RemainingChunks": [
            c["Id"] for c in pending if c["Id"] not in set(completed)
        ],
        "Integrated": int(num_integrated),
        "CachedRows": int(sum(c["Count"] for c in chunks if c["Id"] in reused)),
        "StatusesIntegrated": counts(integrated_arrays),
        "StatusesCached": counts(statuses_cached),
        "TraceCalls": (
            int(getattr(tracer, "num_trace_calls", len(completed)))
            if tracer is not None
            else 0
        ),
        "TracedSamples": (
            int(getattr(tracer, "num_traced_samples", num_integrated))
            if tracer is not None
            else 0
        ),
        "Probes": (
            int(getattr(tracer, "num_probes", 0)) if tracer is not None else 0
        ),
        "TracerInitialized": tracer is not None,
        "ArmCosts": _arm_costs(plan, available),
        "StoppingReason": stopping,
        "WallSeconds": time.perf_counter() - wall_start,
        "PeakMemory": _peak_memory(),
    }
    report = _jsonable(report)
    path = _next_report(output_prefix)
    _write_json(path, report)
    report["ReportPath"] = path
    return report


# ---------------------------------------------------------------------------
# Study rows (offline)
# ---------------------------------------------------------------------------


@dataclass
class StudyRows:
    """Traced study rows by plan launch index."""

    arrays: Dict[str, np.ndarray]
    metadata: Optional[Dict]
    launch_rows: Dict[int, int]
    files: List[str] = field(default_factory=list)

    @property
    def available(self) -> set:
        return set(self.launch_rows)


def read_study_rows(plan: Dict, prefixes: Sequence[str]) -> StudyRows:
    """The traced chunks of a plan under the given prefixes (validated). A
    chunk found under several prefixes must hold bitwise identical rows."""
    launches = plan_launches(plan)
    tables, metadata, files = {}, None, []
    for prefix in prefixes:
        for chunk in plan["Chunks"]:
            path = chunk_path(prefix, chunk["Id"])
            if not os.path.exists(path):
                continue
            arrays, chunk_metadata = load_chunk(path, plan, chunk, launches)
            order = np.lexsort(
                (
                    np.asarray(arrays["SampleId"]).astype(np.int64),
                    np.asarray(arrays["RayIndex"]).astype(np.int64),
                )
            )
            arrays = {name: np.asarray(v)[order] for name, v in arrays.items()}
            if chunk["Id"] in tables:
                previous = tables[chunk["Id"]]
                same = all(
                    np.array_equal(
                        previous[name],
                        arrays[name],
                        equal_nan=previous[name].dtype.kind == "f",
                    )
                    for name in arrays
                )
                if not same:
                    raise ValueError(
                        f"The chunk {chunk['Id']} differs between prefixes."
                    )
                continue
            tables[chunk["Id"]] = arrays
            metadata = metadata or chunk_metadata
            files.append(os.path.abspath(path))
    launch_rows, parts, offset = {}, [], 0
    for chunk in plan["Chunks"]:
        if chunk["Id"] not in tables:
            continue
        arrays = tables[chunk["Id"]]
        identities = _chunk_identities(launches, chunk)
        position = {
            (int(r), int(s)): row
            for row, (r, s) in enumerate(
                zip(
                    np.asarray(arrays["RayIndex"]).astype(np.int64),
                    np.asarray(arrays["SampleId"]).astype(np.int64),
                )
            )
        }
        for k in range(chunk["Count"]):
            key = (int(identities[k, 0]), int(identities[k, 1]))
            launch_rows[chunk["First"] + k] = offset + position[key]
        parts.append(arrays)
        offset += len(arrays["RayIndex"])
    merged = (
        {name: np.concatenate([p[name] for p in parts]) for name in parts[0]}
        if parts
        else {}
    )
    return StudyRows(merged, metadata, launch_rows, files)


# ---------------------------------------------------------------------------
# Scoring (offline)
# ---------------------------------------------------------------------------


@dataclass
class UnionFrame:
    """The base frame plus a set of study launches."""

    index: FrameIndex
    central: np.ndarray
    central_flagged: np.ndarray


def union_frame(
    beam_set: BeamSet, study: StudyRows, launch_ids, base_mask_code
) -> UnionFrame:
    """Index the base rows plus the given study launches, with the base
    production masks."""
    arrays, metadata = beam_set.arrays, beam_set.metadata
    launch_ids = sorted(int(k) for k in launch_ids)
    if launch_ids:
        rows = np.array([study.launch_rows[k] for k in launch_ids])
        extra = {
            name: (
                np.asarray(study.arrays[name])[rows].astype(
                    np.asarray(beam_set.arrays[name]).dtype
                )
            )
            for name in beam_set.arrays
            if name in study.arrays
        }
        arrays, metadata = merge_beams(
            (beam_set.arrays, beam_set.metadata), (extra, study.metadata)
        )
    image = render_production(BeamSet(arrays, metadata), white_sky, (1, 1))
    index = replace(frame_index(image), mask_code=np.asarray(base_mask_code))
    outcome, flags = beam_central_outcomes(arrays, _row_order(arrays, index))
    return UnionFrame(index, outcome, flags["Union"])


def union_nearest(
    frame: UnionFrame, parents, nodes, bound_distance2
) -> Tuple[OwnerGeometry, np.ndarray]:
    """B at the nodes on a union frame, and where a winner without
    derivatives is visible from its valid central crossing."""
    index = frame.index
    rows = index.rows
    search = nearest_owners(index, parents, nodes, bound_distance2)
    owner = search["Row"]
    node_class, displacement, extent, direction = predict_nodes(
        index, owner, search["Delta"]
    )
    outcome = beam_outcomes(node_class)
    visibility_only = (
        (node_class != _ESCAPED_CLASS)
        & (node_class != _CAPTURED_CLASS)
        & (frame.central[owner] == SKY)
        & ~frame.central_flagged[owner]
    )
    outcome = np.where(visibility_only, VISIBILITY_ONLY, outcome)
    geometry = OwnerGeometry(
        owner_row=owner,
        ray_index=rows["RayIndex"][owner],
        sample_id=rows["SampleId"][owner],
        owner_offset=rows["PixelOffset"][owner],
        delta=search["Delta"],
        distance2=search["Distance2"],
        node_class=node_class,
        outcome=outcome,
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
    return geometry, visibility_only


def _fsum(values) -> float:
    return math.fsum(np.asarray(values, dtype=float).reshape(-1).tolist())


def _part(lam, mask, members) -> float:
    inside = np.asarray(mask, dtype=bool) & np.asarray(members)[:, np.newaxis]
    return _fsum(lam[inside])


def _per_parent(lam, mask) -> np.ndarray:
    return np.array(
        [_fsum(row[m]) for row, m in zip(lam, np.asarray(mask, dtype=bool))]
    )


def _ratio(numerator, denominator) -> Optional[float]:
    if denominator is None or numerator is None or not denominator > 0.0:
        return None
    return float(numerator / denominator)


def _angles(alpha, lam, mask) -> Dict:
    stats = angular_statistics(alpha[mask], lam[mask])
    stats.pop("ArgMax")
    stats["SquaredMass"] = _fsum(lam[mask] * alpha[mask] ** 2)
    return stats


def _loss(base: float, value: float, achieved: int) -> Dict:
    reduction = base - value
    return {
        "Baseline": base,
        "Residual": value,
        "Reduction": reduction,
        "FractionalReduction": _ratio(reduction, base),
        "ReductionPerLaunch": reduction / achieved if achieved else None,
    }


def level_metrics(
    features: Features,
    base,
    scores,
    owners: OwnerGeometry,
    groups: Dict[str, np.ndarray],
    common: Dict[str, np.ndarray],
    achieved: int,
    max_base_sample: int,
    omega: np.ndarray,
    visibility_only: np.ndarray,
) -> Dict:
    """Visibility, angle, flux, loss and donor metrics of one arm and count
    against the base (K = 0) scores of the same variant."""
    lam = features.lam
    parents = features.parents
    known_common = base.known & scores.known
    paired = base.joint & scores.joint
    alpha = np.where(scores.joint, scores.alpha, 0.0)
    base_alpha = np.where(base.joint, base.alpha, 0.0)
    disagreement = _per_parent(lam, scores.y & known_common)
    base_disagreement = _per_parent(lam, base.y & known_common)
    squared = _per_parent(lam * alpha**2, paired)
    base_squared = _per_parent(lam * base_alpha**2, paired)
    result = {"Groups": {}}
    for group, members in groups.items():
        members = np.asarray(members, dtype=bool)
        h = np.where(members, scores.h, np.nan)
        total = _part(lam, scores.y, members)
        unknown = _part(lam, ~scores.known, members)
        visibility = {
            "Parents": int(np.sum(members)),
            "Total": total,
            "Mean": _ratio(total, float(np.sum(members))),
            "BeamCapturedReferenceSky": _part(
                lam, scores.beam_captured_reference_sky, members
            ),
            "BeamSkyReferenceCaptured": _part(
                lam, scores.beam_sky_reference_captured, members
            ),
            "Corrected": _part(lam, base.y & ~scores.y & known_common, members),
            "NewlyWrong": _part(
                lam, ~base.y & scores.y & known_common, members
            ),
            "NewlyUnknown": _part(lam, base.known & ~scores.known, members),
            "Restored": _part(lam, ~base.known & scores.known, members),
            "UnknownWeight": unknown,
            "CompletedBounds": [total, total + unknown],
            "CompleteParents": int(
                np.sum(members & scores.visibility_complete)
            ),
            "MaxH": None if not np.any(np.isfinite(h)) else float(np.nanmax(h)),
            "Tails": {
                f">{t:g}": int(np.sum(np.isfinite(h) & (h > t)))
                for t in TAIL_THRESHOLDS
            },
        }
        visibility["Net"] = visibility["Corrected"] - visibility["NewlyWrong"]
        delta = _fsum((base_disagreement - disagreement)[members])
        if not math.isclose(delta, visibility["Net"], abs_tol=1e-12):
            raise ValueError("Visibility changes fail common-support closure.")
        visibility["CommonKnownWeight"] = _part(lam, known_common, members)
        own = scores.joint & members[:, np.newaxis]
        pair = paired & members[:, np.newaxis]
        angles = {
            "Own": _angles(scores.alpha, lam, own),
            "Paired": _angles(scores.alpha, lam, pair),
            "PairedBase": _angles(base.alpha, lam, pair),
            "GainedWeight": _part(lam, scores.joint & ~base.joint, members),
            "LostWeight": _part(lam, ~scores.joint & base.joint, members),
        }
        flux = {}
        for sky, comparison in scores.comparisons.items():
            fixed = common[sky] & members
            base_comparison = base.comparisons[sky]
            e = scores.flux_error[sky]
            e0 = base.flux_error[sky]
            change = np.where(fixed, e - e0, np.nan)
            worst = [
                {
                    "RayIndex": int(parents[p]),
                    "Base": float(e0[p]),
                    "Arm": float(e[p]),
                    "Change": float(change[p]),
                }
                for p in np.argsort(
                    np.where(np.isfinite(change), -change, np.inf),
                    kind="stable",
                )[:NUM_WORST]
                if np.isfinite(change[p]) and change[p] > 0.0
            ]

            def norm(name, comparison=comparison):
                values = np.asarray(comparison[name])[fixed]
                return float(np.linalg.norm(values)) if len(values) else None

            flux[sky] = {
                "CommonParents": int(np.sum(fixed)),
                "CompleteParents": int(
                    np.sum(members & scores.flux_complete[sky])
                ),
                "RelativeL2Own": relative_l2(
                    comparison["FluxDifference"][members],
                    comparison["FluxR"][members],
                ),
                "IncompleteParents": int(
                    np.sum(members & ~scores.flux_complete[sky])
                ),
                "RelativeL2": relative_l2(
                    comparison["FluxDifference"][fixed],
                    comparison["FluxR"][fixed],
                ),
                "RelativeL2Base": relative_l2(
                    base_comparison["FluxDifference"][fixed],
                    base_comparison["FluxR"][fixed],
                ),
                "ErrorMass": _fsum(e[fixed]),
                "ErrorMassBase": _fsum(e0[fixed]),
                "Terms": {
                    name: norm(name)
                    for name in (
                        "FluxDifference",
                        "CommonSkyTerm",
                        "BeamOnlyTerm",
                        "RayOnlyTerm",
                    )
                },
                "Improved": int(np.sum(fixed & (e < e0))),
                "Tied": int(np.sum(fixed & (e == e0))),
                "Worse": int(np.sum(fixed & (e > e0))),
                "WorstRegressions": worst,
            }
        losses = {
            "Visibility": _loss(
                _fsum(base_disagreement[members]),
                _fsum(disagreement[members]),
                achieved,
            ),
            "SquaredAngle": _loss(
                _fsum(base_squared[members]), _fsum(squared[members]), achieved
            ),
        }
        for sky, entry in flux.items():
            losses[f"Flux[{sky}]"] = _loss(
                entry["ErrorMassBase"], entry["ErrorMass"], achieved
            )
        mirror = omega * members
        mirrored = {
            "Visibility": _loss(
                _fsum(mirror * base_disagreement),
                _fsum(mirror * disagreement),
                achieved,
            ),
            "SquaredAngle": _loss(
                _fsum(mirror * base_squared), _fsum(mirror * squared), achieved
            ),
        }
        for sky in flux:
            fixed = common[sky] & members
            mirrored[f"Flux[{sky}]"] = _loss(
                _fsum((omega * base.flux_error[sky])[fixed]),
                _fsum((omega * scores.flux_error[sky])[fixed]),
                achieved,
            )
        result["Groups"][group] = {
            "Visibility": visibility,
            "Angles": angles,
            "Flux": flux,
            "Losses": {RAW: losses, "Mirror": mirrored},
        }
    new = owners.sample_id > max_base_sample
    every = np.ones(len(parents), dtype=bool)
    donors = {
        (int(r), int(s))
        for r, s in zip(owners.ray_index[new], owners.sample_id[new])
    }
    escaped = owners.node_class == _ESCAPED_CLASS

    def extents(mask):
        values = owners.extent[mask]
        weights = lam[mask]
        if len(values) == 0:
            return {"Nodes": 0}
        return {
            "Nodes": int(len(values)),
            "Weight": _fsum(weights),
            "Median": weighted_quantile(values, weights, 0.5),
            "P95": weighted_quantile(values, weights, 0.95),
            "Max": float(np.max(values)),
        }

    result["Donors"] = {
        "DonorLaunches": len(donors),
        "NeverWinning": int(achieved - len(donors)),
        "NewOwnerWeight": _part(lam, new, every),
        "NewOwnerNodes": int(np.sum(new)),
        "ExtentNewOwners": extents(new & escaped),
        "ExtentBaseOwners": extents(~new & escaped),
        "VisibilityOnlyNodes": int(np.sum(visibility_only)),
        "VisibilityOnlyWeight": _part(lam, visibility_only, every),
    }
    return result


def oracle(features: Features, base, selected: Dict[str, np.ndarray]) -> Dict:
    """Retrospective benchmark of the selection (after scoring): the share
    of each base error that the k worst parents hold, random k / N and each
    selector's share at its own k. Not an upper bound on repair."""
    lam = features.lam
    parents = features.parents
    num = len(parents)
    alpha = np.where(base.joint, base.alpha, 0.0)
    values = {
        "Visibility": _per_parent(lam, base.y),
        "SquaredAngle": _per_parent(lam * alpha**2, base.joint),
    }
    for sky, error in base.flux_error.items():
        values[f"Flux[{sky}]"] = np.where(np.isfinite(error), error, 0.0)
    result = {}
    for name, value in values.items():
        total = _fsum(value)
        order = np.lexsort((parents, -value))
        entry = {
            "Order": parents[order].tolist(),
            "Total": total,
            "Best": {
                str(k): _ratio(_fsum(value[order[:k]]), total)
                for k in ORACLE_SIZES
                if k <= num
            },
            "Random": {str(k): k / num for k in ORACLE_SIZES if k <= num},
            "Selectors": {
                rule: {
                    "K": int(np.sum(mask)),
                    "Fraction": _ratio(_fsum(value[mask]), total),
                    "RandomFraction": float(np.sum(mask)) / num,
                }
                for rule, mask in selected.items()
            },
        }
        if name.startswith("Flux"):
            entry["IncompleteParents"] = int(
                np.sum(~np.isfinite(base.flux_error[name[5:-1]]))
            )
        result[name] = entry
    return result


def _levels(plan: Dict, arm_names: Sequence[str]) -> List[Tuple]:
    """(arm, kind, budget, count) to score: the nominal prefixes and, where
    the arms achieved different counts at a budget (saturation), every arm
    again at the common truncated count."""
    levels = []
    for budget in plan["Settings"]["Budgets"]:
        achieved = {
            n: int(plan["Arms"][n]["Prefixes"][str(budget)]["Achieved"])
            for n in arm_names
        }
        common = min(achieved.values()) if achieved else 0
        differ = len(set(achieved.values())) > 1
        for name in arm_names:
            levels.append((name, "nominal", int(budget), achieved[name]))
            if differ:
                levels.append((name, "common", int(budget), common))
    return levels


def _launch_ids(plan: Dict, arm: str, count: int) -> List[int]:
    keys = plan_launches(plan)["Keys"]
    position = {tuple(k): i for i, k in enumerate(keys.tolist())}
    return [position[tuple(k)] for k in plan["Arms"][arm]["Launches"][:count]]


def check_screening(plan: Dict, screening: Screening):
    expected = plan["Screening"]
    actual = {
        "FeatureDigest": screening.features.digest,
        "GeometryDigest": screening.geometry.digest,
        "DecisionDigest": screening.decision_digest,
    }
    different = [k for k, v in actual.items() if expected[k] != v]
    cohort = [int(p) for p in screening.cohort]
    if different or cohort != plan["Cohort"]["Parents"]:
        raise ValueError(
            f"The screening differs from the plan ({different}, cohort"
            f" {cohort == plan['Cohort']['Parents']}). Nothing is scored."
        )


def score_repair(
    plan: Dict,
    request: ValidationRequest,
    beam_set: BeamSet,
    study: StudyRows,
    read_references: Callable,
    skies: Dict[str, Callable],
    quadrature_indices: Optional[Sequence[int]] = None,
    arms: Sequence[str] = (),
    allow_partial: bool = False,
    node_data: bool = False,
):
    """Score every traced arm and count against the reference rays (offline).
    'read_references()' returns the reference lookup and is only called
    after the screening has been reproduced. Returns (summary, parents,
    csv records, node data)."""
    wall_start = time.perf_counter()
    if request.request_digest != plan["Inputs"]["Request"]["RequestDigest"]:
        raise ValueError("The request differs from the plan's request.")
    check_baseline(plan, beam_set)
    check_beams_for_request(request, beam_set)
    settings = plan["Settings"]
    screening = screen(
        beam_set,
        request.parents,
        plan["Cohort"]["Parents"],
        settings["NumNeighbors"],
        settings["NeighborRadius"],
    )
    check_screening(plan, screening)
    cohort = screening.cohort
    lookup = read_references()
    arm_names = [n for n in arms or plan["Settings"]["Arms"]]
    unknown = [n for n in arm_names if n not in plan["Arms"]]
    if unknown:
        raise ValueError(f"The plan has no arms {unknown}.")
    if quadrature_indices is None:
        quadrature_indices = list(range(len(request.quadratures)))
    max_base_sample = int(settings["MaxBaseSampleId"])
    base_mask_code = screening.index.mask_code
    position = {int(p): i for i, p in enumerate(request.parents)}
    cohort_rows = np.array([position[int(p)] for p in cohort])
    omega = mirror_weights(
        cohort, np.ones(len(cohort), dtype=bool), request.resolution
    )

    # Base per quadrature: features, A and B, references
    bases = {}
    for qi in quadrature_indices:
        quadrature = tuple(int(n) for n in request.quadratures[qi])
        name = f"{quadrature[0]}x{quadrature[1]}"
        table = _request_node_table(request, qi)[cohort_rows]
        image = render_production(beam_set, white_sky, quadrature)
        index = frame_index(image)
        features, geometry = compute_features(
            image,
            index,
            screening.trusted,
            cohort,
            settings["NumNeighbors"],
            settings["NeighborRadius"],
        )
        check_controls(geometry, name)
        launches = table[:, :, [0, 3, 4]].reshape(-1, 3)
        found, results = lookup.get(launches)
        if not np.all(found) and not allow_partial:
            raise ValueError(
                f"{int(np.sum(~found))} of {len(found)} node launches of"
                f" quadrature {name} have no reference result. Give the"
                " complete reference results or '--allow-partial'. Nothing is"
                " traced."
            )
        shape = features.lam.shape
        bases[name] = {
            "Features": features,
            "Geometry": geometry,
            "Found": found.reshape(shape),
            "RayDirection": results["SkyDirection"].reshape(shape + (3,)),
            "RayOutcome": {
                variant: (
                    reference_outcomes(
                        results, found, conservative=variant == CONSERVATIVE
                    ).reshape(shape)
                )
                for variant in VARIANTS
            },
        }

    # Every arm and count, on the union frames (shared by equal launch sets)
    available = study.available
    untraced, scored, cache = [], {}, {}
    for arm, kind, budget, count in _levels(plan, arm_names):
        ids = _launch_ids(plan, arm, count)
        missing = [k for k in ids if k not in available]
        if missing:
            untraced.append(
                {
                    "Arm": arm,
                    "Kind": kind,
                    "Budget": budget,
                    "Count": count,
                    "Missing": len(missing),
                }
            )
            continue
        key = tuple(sorted(ids))
        if key not in cache:
            frame = union_frame(beam_set, study, key, base_mask_code)
            entry = {}
            for name, base in bases.items():
                geometry = base["Geometry"]
                owners, visibility_only = union_nearest(
                    frame,
                    cohort,
                    geometry.nodes,
                    geometry.production.distance2,
                )
                arm_geometry = replace(geometry, nearest=owners)
                entry[name] = {
                    "Owners": owners,
                    "VisibilityOnly": visibility_only,
                    "Scores": {
                        variant: variant_scores(
                            base["Features"],
                            arm_geometry,
                            variant,
                            base["RayOutcome"][variant],
                            base["RayDirection"],
                            base["Found"],
                            skies,
                        )
                        for variant in VARIANTS
                    },
                }
            cache[key] = entry
        scored[(arm, kind, budget, count)] = cache[key]
    if not any(level[3] == 0 for level in scored):
        raise ValueError("The base (K = 0) level couldn't be scored.")
    base_key = ()
    if base_key not in cache:
        raise ValueError("The base level is missing.")

    summary_q, parents_q, records, nodes = {}, {}, [], {}
    for name, base in bases.items():
        features, geometry = base["Features"], base["Geometry"]
        base_entry = cache[base_key][name]
        # Closure: K = 0 reproduces B of the base frame
        owners = base_entry["Owners"]
        same_owner = np.array_equal(
            owners.ray_index, geometry.nearest.ray_index
        ) and np.array_equal(owners.sample_id, geometry.nearest.sample_id)
        same_direction = np.array_equal(
            owners.direction, geometry.nearest.direction, equal_nan=True
        )
        strict = {
            variant: variant_scores(
                features,
                geometry,
                variant,
                base["RayOutcome"][variant],
                base["RayDirection"],
                base["Found"],
                skies,
            )
            for variant in VARIANTS
        }
        every = np.ones(len(cohort), dtype=bool)
        closure = {
            "OwnersEqualB": bool(same_owner),
            "DirectionsEqualB": bool(same_direction),
            "VisibilityOnlyNodes": int(np.sum(base_entry["VisibilityOnly"])),
            "VisibilityOnlyWeight": _part(
                features.lam, base_entry["VisibilityOnly"], every
            ),
            "StrictB": {},
        }
        for variant, s in strict.items():
            total = _part(features.lam, s.y, every)
            closure["StrictB"][variant] = {
                "TotalDisagreement": total,
                "MeanDisagreement": total / len(cohort),
                "RelativeL2NearestComplete": {
                    sky: relative_l2(
                        c["FluxDifference"][c["Complete"]],
                        c["FluxR"][c["Complete"]],
                    )
                    for sky, c in s.comparisons.items()
                },
            }
        if (
            len(cohort) == 27
            and tuple(request.resolution) == (128, 96)
            and name in ("8x16", "16x32")
        ):
            expected = {"8x16": 1.23575, "16x32": 0.858712}[name]
            observed = closure["StrictB"][CONSERVATIVE]["TotalDisagreement"]
            closure["HistoricalTotalDifference"] = observed - expected
            if abs(observed - expected) > 1e-5:
                logger.warning(
                    "K=0 at %s differs from archived B (%g vs %g). Check"
                    " cohort, references and support before interpreting"
                    " gains.",
                    name,
                    observed,
                    expected,
                )
        if not (same_owner and same_direction):
            raise ValueError(
                f"The base level doesn't reproduce B at {name}: {closure}."
            )
        variants_summary, variant_parents = {}, {}
        for variant in VARIANTS:
            base_scores = base_entry["Scores"][variant]
            # Fixed common photometric set: complete at every scored level
            common = {}
            for sky in skies:
                complete = base_scores.flux_complete[sky].copy()
                for entry in scored.values():
                    complete &= entry[name]["Scores"][variant].flux_complete[
                        sky
                    ]
                common[sky] = complete
            arms_summary, arms_parents = {}, {}
            for (arm, kind, budget, count), entry in scored.items():
                targets = np.isin(cohort, plan["Arms"][arm]["Targets"])
                groups = {"All": every, "Selected": targets}
                if not np.all(targets):
                    groups["Unselected"] = ~targets
                scores = entry[name]["Scores"][variant]
                metrics = level_metrics(
                    features,
                    base_scores,
                    scores,
                    entry[name]["Owners"],
                    groups,
                    common,
                    count,
                    max_base_sample,
                    omega,
                    entry[name]["VisibilityOnly"],
                )
                label = f"{kind}:{budget}"
                metrics.update(
                    {"Arm": arm, "Kind": kind, "Budget": budget, "Count": count}
                )
                arms_summary.setdefault(arm, {})[label] = metrics
                alpha = np.where(scores.joint, scores.alpha, 0.0)
                arms_parents.setdefault(arm, {})[label] = {
                    "Count": count,
                    "Disagreement": _per_parent(features.lam, scores.y),
                    "H": scores.h,
                    "SquaredAngle": _per_parent(
                        features.lam * alpha**2, scores.joint
                    ),
                    "FluxError": dict(scores.flux_error),
                    "SolidAngle": geometry.solid_angle,
                    "UnknownWeight": _per_parent(features.lam, ~scores.known),
                    "SignedFlux": {
                        sky: {
                            term: comparison[term]
                            for term in (
                                "FluxB",
                                "FluxR",
                                "FluxDifference",
                                "CommonSkyTerm",
                                "BeamOnlyTerm",
                                "RayOnlyTerm",
                            )
                        }
                        for sky, comparison in scores.comparisons.items()
                    },
                }
                records.append(
                    _record(name, variant, arm, kind, budget, count, metrics)
                )
                if node_data and variant == CONSERVATIVE:
                    owners_level = entry[name]["Owners"]
                    nodes[f"{name}/{arm}/{label}"] = {
                        "OwnerRayIndex": owners_level.ray_index,
                        "OwnerSampleId": owners_level.sample_id,
                        "Outcome": scores.beam_outcome,
                        "Alpha": scores.alpha,
                        "Disagree": scores.y,
                        "Known": scores.known,
                    }
            variants_summary[variant] = {
                "CommonParents": {
                    sky: [int(p) for p in cohort[mask]]
                    for sky, mask in common.items()
                },
                "Arms": arms_summary,
                "Oracle": oracle(
                    features,
                    base_scores,
                    {
                        f"{rule} ({RULES[rule].label})": screening.selected[
                            rule
                        ]
                        for rule in RULES
                    },
                ),
            }
            variant_parents[variant] = arms_parents
        summary_q[name] = {"Closure": closure, "Variants": variants_summary}
        parents_q[name] = variant_parents

    summary = {
        "Schema": STUDY_SCHEMA,
        "Version": VERSION,
        "PlanDigest": plan["PlanDigest"],
        "Request": {
            "RequestDigest": request.request_digest,
            "RayFingerprint": request.ray_fingerprint,
        },
        "Baseline": beam_provenance(beam_set),
        "BeamSettings": _jsonable(beam_set.metadata),
        "StudyRows": {
            "Files": study.files,
            "Launches": len(study.launch_rows),
        },
        "ReferenceFiles": getattr(lookup, "files", []),
        "InputSha256": {
            path: _file_sha256(path)
            for path in study.files + list(getattr(lookup, "files", []))
        },
        "Cohort": [int(p) for p in cohort],
        "Selected": {
            rule: [int(p) for p in cohort[mask]]
            for rule, mask in screening.selected.items()
        },
        "Screening": "reproduced before the references were read",
        "Skies": list(skies),
        "Untraced": untraced,
        "Quadratures": summary_q,
        "Integrations": 0,
        "Timing": {
            "WallSeconds": time.perf_counter() - wall_start,
            "PeakMemory": _peak_memory(),
        },
        "Notes": NOTES,
    }
    parents = {
        "PlanDigest": plan["PlanDigest"],
        "Parents": [int(p) for p in cohort],
        "Quadratures": parents_q,
    }
    return _jsonable(summary), _jsonable(parents), records, nodes


NOTES = [
    (
        "Each arm and count uses exactly the base rows plus that arm's prefix"
        " of launches; B is recomputed at every cohort node with the base"
        " masks, solid angles, quadrature and skies."
    ),
    (
        "References are joined by the original requested launch, after the"
        " screening is reproduced; nothing is traced while scoring."
    ),
    (
        "The oracle is a retrospective benchmark of the selection, not an"
        " upper bound on repair."
    ),
    (
        "A nearer launch can worsen the true error: regressions are reported"
        " with the improvements, on a fixed common set of complete parents."
    ),
]


def _record(quadrature, variant, arm, kind, budget, count, metrics) -> Dict:
    record = {
        "Quadrature": quadrature,
        "Variant": variant,
        "Arm": arm,
        "Kind": kind,
        "Budget": budget,
        "Count": count,
    }
    for group, entry in metrics["Groups"].items():
        visibility = entry["Visibility"]
        record[f"{group}.Disagreement"] = visibility["Total"]
        record[f"{group}.Corrected"] = visibility["Corrected"]
        record[f"{group}.NewlyWrong"] = visibility["NewlyWrong"]
        record[f"{group}.Net"] = visibility["Net"]
        record[f"{group}.NewlyUnknown"] = visibility["NewlyUnknown"]
        record[f"{group}.Restored"] = visibility["Restored"]
        record[f"{group}.UnknownWeight"] = visibility["UnknownWeight"]
        record[f"{group}.AngleRMSOwn"] = entry["Angles"]["Own"]["RMS"]
        record[f"{group}.AngleRMSPaired"] = entry["Angles"]["Paired"]["RMS"]
        record[f"{group}.AngleRMSPairedBase"] = entry["Angles"]["PairedBase"][
            "RMS"
        ]
        record[f"{group}.SquaredAngleReduction"] = entry["Losses"][RAW][
            "SquaredAngle"
        ]["Reduction"]
        for sky, flux in entry["Flux"].items():
            record[f"{group}.{sky}.RelativeL2"] = flux["RelativeL2"]
            record[f"{group}.{sky}.RelativeL2Base"] = flux["RelativeL2Base"]
            record[f"{group}.{sky}.Improved"] = flux["Improved"]
            record[f"{group}.{sky}.Worse"] = flux["Worse"]
    record["DonorLaunches"] = metrics["Donors"]["DonorLaunches"]
    record["NeverWinning"] = metrics["Donors"]["NeverWinning"]
    return record


def _g(value, width=9, digits=4) -> str:
    if value is None:
        return f"{'-':>{width}}"
    return f"{value:>{width}.{digits}g}"


def summary_table(summary: Dict, plan: Dict) -> List[str]:
    """A concise comparison (conservative, all cohort parents): disagreement
    weight, net corrected weight, paired RMS angle against the base, the
    texture relative L2 on the common set against the base, improved/worse
    parents (texture) and the launches that own a node."""
    lines = [f"Plan {plan['PlanDigest'][:16]}"]
    lines.append(f"Selection overlap {plan['Screening']['Overlap']}")
    for name, entry in summary["Quadratures"].items():
        closure = entry["Closure"]
        strict = closure["StrictB"][CONSERVATIVE]
        lines.append(
            f"{name}: K=0 closure owners {closure['OwnersEqualB']}, directions"
            f" {closure['DirectionsEqualB']}, visibility-only nodes"
            f" {closure['VisibilityOnlyNodes']}; strict B total"
            f" {strict['TotalDisagreement']:.6g}, mean"
            f" {strict['MeanDisagreement']:.4g}, relative L2"
            f" {strict['RelativeL2NearestComplete']}"
        )
        variant = entry["Variants"][CONSERVATIVE]
        lines.append(
            f"  {'arm':8} {'level':12} {'n':>4} {'disagree':>9} {'net':>9}"
            f" {'rms pair':>9} {'base':>9} {'tex L2':>8} {'base':>8}"
            f" {'+/-':>7} {'donors':>6}"
        )
        for arm, levels in variant["Arms"].items():
            for label, metrics in levels.items():
                group = metrics["Groups"]["All"]
                texture = group["Flux"].get(
                    "texture", next(iter(group["Flux"].values()), {})
                )
                lines.append(
                    f"  {arm:8} {label:12} {metrics['Count']:>4}"
                    f" {_g(group['Visibility']['Total'])}"
                    f" {_g(group['Visibility']['Net'])}"
                    f" {_g(group['Angles']['Paired']['RMS'])}"
                    f" {_g(group['Angles']['PairedBase']['RMS'])}"
                    f" {_g(texture.get('RelativeL2'), 8)}"
                    f" {_g(texture.get('RelativeL2Base'), 8)}"
                    f" {texture.get('Improved', 0):>3}/"
                    f"{texture.get('Worse', 0):<3}"
                    f" {metrics['Donors']['DonorLaunches']:>6}"
                )
        for loss, entry in variant["Oracle"].items():
            selectors = {
                key: value["Fraction"]
                for key, value in entry["Selectors"].items()
            }
            lines.append(
                f"  oracle {loss}: best {entry['Best']}, random"
                f" {entry['Random']}, selectors {selectors}"
            )
    if summary["Untraced"]:
        lines.append(f"Untraced levels (skipped): {summary['Untraced']}")
    lines.append(
        f"Selected M {summary['Selected']['M']}, E {summary['Selected']['E']}"
    )
    return lines


def write_scores(output_prefix, summary, parents, records, nodes, plan):
    paths = [
        output_prefix + suffix
        for suffix in (
            "_summary.json",
            "_arms.csv",
            "_parents.json",
            "_table.txt",
        )
    ]
    if nodes:
        paths.append(output_prefix + "_nodes.h5")
    _refuse_existing(paths)
    with open(paths[0], "x") as open_file:
        json.dump(summary, open_file, indent=2, sort_keys=True)
        open_file.write("\n")
    keys = []
    for record in records:
        for key in record:
            if key not in keys:
                keys.append(key)
    with open(paths[1], "x", newline="") as open_file:
        writer = csv.DictWriter(open_file, fieldnames=keys)
        writer.writeheader()
        for record in records:
            writer.writerow(
                {
                    key: "" if record.get(key) is None else record.get(key)
                    for key in keys
                }
            )
    with open(paths[2], "x") as open_file:
        json.dump(parents, open_file, indent=1, sort_keys=True)
        open_file.write("\n")
    with open(paths[3], "x") as open_file:
        open_file.write("\n".join(summary_table(summary, plan)) + "\n")
    if nodes:
        with h5py.File(paths[4], "w-") as h5file:
            h5file.attrs["Schema"] = STUDY_SCHEMA
            h5file.attrs["PlanDigest"] = plan["PlanDigest"]
            for group_name, arrays in nodes.items():
                group = h5file.create_group(group_name)
                for key, values in arrays.items():
                    group.create_dataset(key, data=np.asarray(values))
    return paths


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------


@click.group(name="study-beam-repair")
def study_beam_repair_command():
    """Does adding beams repair the image at fixed cost? (opt-in study)

    'plan' (offline: screen the cohort and place launches per arm), 'trace'
    (explicit: integrate the missing launches of a plan, resumable) and
    'score' (offline: B per arm and budget against the reference rays). See
    'spectre.Visualization.BeamRepair'.
    """
    pass


def _quadrature_indices(request, quadrature):
    if not quadrature:
        return None
    requested = [tuple(map(int, q)) for q in request.quadratures]
    missing = [q for q in quadrature if tuple(q) not in requested]
    if missing:
        raise ValueError(
            f"The request has no quadratures {missing} (it has {requested})."
        )
    return [requested.index(tuple(q)) for q in quadrature]


@study_beam_repair_command.command(name="plan")
@click.option(
    "--request",
    "request_file",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="The 'validate-beams' request whose parents are the cohort.",
)
@_with(_beam_files)
@click.option(
    "--budget",
    type=click.IntRange(min=0),
    multiple=True,
    default=list(DEFAULT_BUDGETS),
    show_default=True,
    help="Additional launches per arm over the cohort (repeatable).",
)
@click.option(
    "--arm",
    type=click.Choice(list(ARMS)),
    multiple=True,
    help="Arms to plan (default: the non-optional arms).",
)
@click.option(
    "--optional-arms", is_flag=True, help="Also plan M-gauss and E-gauss."
)
@click.option(
    "--cohort-from",
    type=click.Path(exists=True, dir_okay=False),
    help="Check the cohort against a calibration summary's primary cohort.",
)
@click.option(
    "--cohort-quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    default=None,
    metavar="NR NPHI",
    help="Which quadrature's cohort of '--cohort-from' to use.",
)
@click.option(
    "--frozen",
    type=click.Path(exists=True, dir_okay=False),
    help="Check that M and E are among these frozen rules.",
)
@click.option(
    "--chunk-size",
    type=click.IntRange(min=1),
    default=DEFAULT_CHUNK_SIZE,
    show_default=True,
)
@click.option(
    "--neighbors",
    type=click.IntRange(min=1),
    default=DEFAULT_NUM_NEIGHBORS,
    show_default=True,
)
@click.option(
    "--neighbor-radius",
    type=click.FloatRange(min=0.0, min_open=True),
    default=DEFAULT_NEIGHBOR_RADIUS,
    show_default=True,
)
@click.option(
    "--dry-run", is_flag=True, help="Report the plan without writing it."
)
@click.option("--output-prefix", "-o", required=True)
def plan_command(
    request_file,
    replay_beams,
    beam_batch,
    budget,
    arm,
    optional_arms,
    cohort_from,
    cohort_quadrature,
    frozen,
    chunk_size,
    neighbors,
    neighbor_radius,
    dry_run,
    output_prefix,
):
    """Plan the launches of every arm (offline, no tracing)"""
    try:
        request = read_request(request_file)
        beam_set = _load(replay_beams, beam_batch, frame=request.frame)
        cohort = None
        if cohort_from:
            cohort = read_cohort(cohort_from, PRIMARY, cohort_quadrature)
        frozen_rules, frozen_source = None, None
        if frozen:
            frozen_rules, content = read_frozen(frozen)
            frozen_source = {
                "Path": os.path.abspath(frozen),
                "Digest": content["Digest"],
            }
        plan = plan_repair(
            request,
            beam_set,
            budgets=budget,
            arms=arm,
            optional_arms=optional_arms,
            cohort=cohort,
            cohort_source=(
                None
                if cohort_from is None
                else f"{os.path.abspath(cohort_from)} [{PRIMARY}]"
            ),
            frozen=frozen_rules,
            frozen_source=frozen_source,
            chunk_size=chunk_size,
            num_neighbors=neighbors,
            neighbor_radius=neighbor_radius,
            request_path=request_file,
        )
        for line in summarize_plan(plan):
            logger.info(line)
        if dry_run:
            logger.info("Dry run: nothing was written or traced.")
            return
        path = output_prefix + "_plan.json"
        outcome = write_plan(plan, path)
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    logger.info(
        f"{'Wrote' if outcome == 'written' else 'Kept the identical'} plan"
        f" {path}. Nothing was traced."
    )


@study_beam_repair_command.command(name="trace")
@click.argument("plan_file", type=click.Path(exists=True, dir_okay=False))
@_with(_beam_files)
@click.option(
    "--max-budget",
    type=click.IntRange(min=0),
    default=None,
    help="Trace only the launches needed up to this budget (pilot).",
)
@click.option(
    "--include-optional",
    is_flag=True,
    help="Also trace the launches only the optional arms need.",
)
@click.option(
    "--max-launches",
    type=click.IntRange(min=0),
    default=None,
    help="Stop before a chunk would exceed this many integrations.",
)
@click.option("--output-prefix", "-o", required=True)
@_scene_options
def trace_command(
    plan_file,
    replay_beams,
    beam_batch,
    max_budget,
    include_optional,
    max_launches,
    output_prefix,
    **scene,
):
    """Trace the missing launches of a plan (Kerr-Schild via Python)

    Give the same scene options as the 'render-black-hole --beams' run of the
    base beams. The solver settings, target radius and escape cutoff come
    from the saved beams, and the live configuration is compared with them
    before any integration. Run again with the same prefix to resume or to
    extend to a larger budget.
    """
    from spectre.Visualization.BeamRefinement import AnalyticBeamTracer
    from spectre.Visualization.RenderBlackHole import (
        _require_ray_tracer,
        scene_camera,
    )

    try:
        plan = read_plan(plan_file)
        beam_set = _load(
            replay_beams, beam_batch, frame=plan["Inputs"]["Frame"]
        )
        check_baseline(plan, beam_set)
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    saved = beam_set.metadata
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
        options = tracer_options(saved)
        length_scale = float(saved["LengthScale"])
        return AnalyticBeamTracer(
            background,
            live_camera,
            target_radius=options.pop("target_radius"),
            frame=options.pop("frame"),
            length_scale=length_scale if np.isfinite(length_scale) else None,
            stencil_scale=float(saved["StencilScale"]),
            max_stencil_retries=int(saved["MaxStencilRetries"]),
            **options,
        )

    try:
        report = trace_repair(
            plan,
            beam_set,
            make_tracer,
            output_prefix,
            max_budget=max_budget,
            include_optional=include_optional,
            max_launches=max_launches,
        )
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    logger.info(
        f"Stopped: {report['StoppingReason']}. Integrated"
        f" {report['Integrated']} launches in {report['TraceCalls']}"
        f" 'trace_beams' calls ({report['Probes']} configuration checks),"
        f" wrote chunks {report['CompletedChunks']}, reused"
        f" {len(report['ReusedChunks'])} chunks ({report['CachedRows']} rows),"
        f" remaining {report['RemainingChunks']}, in"
        f" {report['WallSeconds']:.1f} s. Peak memory {report['PeakMemory']}."
        f" Report {report['ReportPath']}."
    )


@study_beam_repair_command.command(name="score")
@click.argument("plan_file", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--request",
    "request_file",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="The request of the plan.",
)
@_with(_beam_files)
@click.option(
    "--rows",
    multiple=True,
    required=True,
    type=click.Path(),
    help="Trace prefixes holding the study rows (repeatable).",
)
@click.option(
    "--reference",
    multiple=True,
    required=True,
    type=click.Path(),
    help="Reference result files or prefixes of the request (repeatable).",
)
@click.option(
    "--sky",
    type=click.Choice(list(SKIES)),
    multiple=True,
    default=list(SKIES),
    show_default=True,
)
@click.option(
    "--quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    multiple=True,
    metavar="NR NPHI",
    help="Score only these requested quadratures (default all).",
)
@click.option(
    "--arm",
    type=click.Choice(list(ARMS)),
    multiple=True,
    help="Score only these arms of the plan (default all).",
)
@click.option(
    "--allow-partial",
    is_flag=True,
    help="Count parents with missing reference rays as incomplete.",
)
@click.option(
    "--write-nodes",
    is_flag=True,
    help="Also write the per-node owners and labels '<prefix>_nodes.h5'.",
)
@click.option("--output-prefix", "-o", required=True)
def score_command(
    plan_file,
    request_file,
    replay_beams,
    beam_batch,
    rows,
    reference,
    sky,
    quadrature,
    arm,
    allow_partial,
    write_nodes,
    output_prefix,
):
    """Score every arm and budget against the reference rays (offline)"""
    try:
        plan = read_plan(plan_file)
        request = read_request(request_file)
        beam_set = _load(replay_beams, beam_batch, frame=request.frame)
        study = read_study_rows(plan, rows)

        def read_references():
            lookup = read_reference_files(
                reference, request.ray_fingerprint, strict=False
            )
            if lookup.num_other_fingerprint:
                logger.warning(
                    f"Skipped {lookup.num_other_fingerprint} reference files"
                    " of other configurations."
                )
            return lookup

        summary, parents, records, nodes = score_repair(
            plan,
            request,
            beam_set,
            study,
            read_references,
            {name: SKIES[name] for name in sky},
            quadrature_indices=_quadrature_indices(request, quadrature),
            arms=arm,
            allow_partial=allow_partial,
            node_data=write_nodes,
        )
        paths = write_scores(
            output_prefix, summary, parents, records, nodes, plan
        )
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    for line in summary_table(summary, plan):
        logger.info(line)
    logger.info("Wrote " + ", ".join(paths) + ". Nothing was traced.")


if __name__ == "__main__":
    study_beam_repair_command(help_option_names=["-h", "--help"])
