# Distributed under the MIT License.
# See LICENSE.txt for details.

"""Which saved-beam indicators find the errors of the nearest-launch
reconstruction? An offline calibration study.

This opt-in study measures detection, not repair. It never integrates a ray,
initializes a background, requests beams or reference rays, subdivides,
changes production output, owners or masks, or rewrites existing files. The
features and the screening decisions are computed from the saved beams and
frozen (digested) before any reference ray is read; the reference rays of a
`validate-beams` request (matched by the original requested node launch,
never by the selected owner) only score them.

Baseline (B, `BeamNeighbors`): each node z = X_P + p_q of the radius-two
production Gaussian disk of a target P takes the nearest saved launch
x_s = X_H + o_s anywhere in the frame (positions in right/down output
pixels; the signed displacement and the periodic horizontal distance of a
360-degree panorama as in `BeamNeighbors`; exact ties to the target parent,
then the smaller RayIndex and SampleId). The target keeps its solid angle and
production mask. Node weights lambda[P, q] = w_q / sum_q' w_q' (every node,
captured and uncertain ones included).

Features (units, validity, owner of the field):

- 'rho' (node, pixels): |z - x_s| to B's owner s. Always defined.
- 'extent' D (node, radians): |T_s (z - x_s)| with T_s = J_s A_s, before
  the exponential map; only for a usable escaped owner (NaN otherwise).
- 'residual_max', 'residual_median' (owner, radians): C's two-way local
  consistency of B's owner (`BeamNeighbors.local_consistency`); NaN with the
  undefined reason of 'consistency_status' (captured, invalid, no neighbors,
  no angular pairs), never zero.
- 'd_cap', 'd_esc' (node, pixels): exact distance to the nearest trusted
  captured / escaped sample of the complete frame (all rows, displaced
  samples included), with its row. Trusted: known central visibility
  ('RayStatus' escaped or captured), not at a position shared with a sample
  of the opposite visibility ('contradictory'), not an untraced launch
  ('BeamReason' DegeneratePole: the camera's tangent basis is undefined and
  nothing was traced), and for escaped samples a valid central target
  crossing (`beam_central_outcomes` gives 'sky': 'CentralValid' and a unit
  'SkyDirection'; without 'CentralValid', 'BeamReason' isn't Missing;
  otherwise 'no_crossing') that isn't flagged ambiguous or grazing
  ('uncertain'). The angular Jacobian is never read: a valid central
  crossing whose derivative is singular or unavailable ('BeamValid' false,
  'BeamReason' Unavailable) stays trusted, since its visibility doesn't
  depend on it. The excluded rows keep their flags; B is
  unchanged. Ties to the target parent,
  then the smaller RayIndex and SampleId. A k-d tree proposes candidates;
  the distances are recomputed exactly with the arithmetic of
  `BeamNeighbors`, so the search isn't bounded by B's window.
- 'gap' = |d_cap - d_esc| and 'eta' = gap / (d_cap + d_esc) (node, pixels and
  dimensionless): NaN with a 'class_status' if a class is missing or the
  denominator is zero. Small values mean competing labels.
- 'd_opp' (node, pixels): distance to the trusted class opposite to the
  central visibility of B's owner; NaN with an 'opposite_status' if the
  owner's visibility is unknown, the owner has a coincident visibility
  conflict, or no opposite sample exists. Nearness to a sampled boundary
  doesn't prove a wrong decision.
- 'footprint_max', 'parity_change' (target parent): the largest transported
  footprint difference and any parity change between the central footprint
  of the target and its four neighbors (`neighbor_footprint_differences`).
- 'shadow_edge' (target parent): the production shadow-edge request
  ('needs_subdivision', the production pending mask), a benchmark.

Rules (`Rule`): a node rule fires where its feature is defined and passes
('>' for residuals, D, rho and the footprint, '<=' for d_opp, gap and eta); a
missing feature never fires, and its nodes stay in every denominator. The
visibility rules are restricted to owners of known central visibility
without a coincident conflict ('known') or to captured owners ('captured').
Combined rules fire on 'residual_max > t1 OR visibility <= t2', united at the
node. A parent is selected if its flagged weight m[P] = sum_q lambda a > t
(strictly). Parent rules select whole parents.

Scoring (conservative outcomes first, inclusive reported apart): y = 1 for a
known B/reference visibility disagreement, 0 for a known agreement; unknown
and uncertain nodes are neither. TP = sum lambda a y, FP = sum lambda a
(1 - y), FN = sum lambda (1 - a) y, TN = sum lambda (1 - a)(1 - y); recall
TP / (TP + FN), precision TP / (TP + FP), undefined (None) for a zero
denominator. Both directional mistakes are scored apart. Angles alpha =
atan2(|n_B x n_ref|, n_B . n_ref) on jointly trusted sky. Parent failures:
h_P = sum_q lambda y on parents with every visibility known, and e_P =
max_channel |F_B - F_ref| / (Omega_P I0) with I0 = `RADIANCE_SCALE` on
complete parents (same linear sky and target solid angle on both paths, no
division by the reference flux). Selecting a parent doesn't prove its
errors would be corrected. Mirror weighting divides each parent's weight by
the size of its class (x, min(y, N_y - 1 - y)) in the cohort.

Budgets: the largest detected disagreement weight among candidates selecting
at most floor(f N) of the N primary parents, then fewer parents, then the
rule name and threshold tuple. The same budgets also name the winners by
detected squared angle and by photometric error mass of each sky
('WinnersByGain'), next to the nondominated fronts of all three objectives:
a rule may win on visibility and detect little angular error. Every winner
is frozen. These pilot sweeps on previously inspected
cohorts are exploratory: freeze the selection ('--freeze-quadrature') before
any secondary comparison ('--frozen'). No universal cutoff follows.
"""

import csv
import hashlib
import json
import logging
import math
import os
import time
from dataclasses import dataclass, fields, replace
from fractions import Fraction
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import click
import h5py
import numpy as np
from scipy.spatial import cKDTree

from spectre.Visualization.BeamNeighbors import (
    _CAPTURED_CLASS,
    _ESCAPED_CLASS,
    CLOSURE_TOLERANCE,
    CONSISTENCY_STATUS,
    CONTROL_TOLERANCE,
    DEFAULT_NEIGHBOR_RADIUS,
    DEFAULT_NUM_NEIGHBORS,
    MASK_REASONS,
    NEAREST,
    PRODUCTION,
    RESIDUAL_BINS,
    FrameIndex,
    StudyGeometry,
    _digest,
    _request_node_table,
    _sample_visibility,
    bin_codes,
    binned_node_errors,
    categorical_node_errors,
    check_bin_closure,
    frame_index,
    mask_names,
    paired_angles,
    production_replay_check,
    study_geometry,
    variant_outcomes,
    weight_totals,
)
from spectre.Visualization.BeamRefinement import _write_json
from spectre.Visualization.BeamValidation import (
    _BEAM_REASON_AMBIGUOUS,
    _BEAM_REASON_DEGENERATE_POLE,
    _BEAM_REASON_GRAZING,
    _UNCERTAIN,
    _VISIBILITY_KNOWN,
    _VISIBLE,
    CONSERVATIVE,
    INCLUSIVE,
    OUTCOMES,
    SKIES,
    SKY,
    ReferenceLookup,
    ValidationRequest,
    _beam_files,
    _jsonable,
    _load,
    _peak_memory,
    _with,
    angular_statistics,
    beam_central_outcomes,
    beam_provenance,
    check_beams_for_request,
    compare_nodes,
    neighbor_footprint_differences,
    read_reference_files,
    read_request,
    reference_outcomes,
    relative_l2,
    render_production,
    white_sky,
)
from spectre.Visualization.RenderBeams import (
    MISSING_BEAM_REASON,
    SAMPLE_CLASSES,
)

logger = logging.getLogger(__name__)

STUDY_SCHEMA = "SpECTRE beam refinement calibration"
STUDY_VERSION = 1
FROZEN_SCHEMA = "SpECTRE beam refinement calibration frozen rules"
FROZEN_VERSION = 1
VARIANTS = (CONSERVATIVE, INCLUSIVE)
RAW, MIRROR = "Raw", "Mirror"
WEIGHTINGS = (RAW, MIRROR)
PRIMARY, MASKED = "Primary", "Masked"
# Fixed radiance scale I0 of the unit sky convention: e_P is the absolute
# flux error per unit solid angle in units of I0
RADIANCE_SCALE = 1.0
# k-d tree candidates within this distance (output pixels) of the tree's
# nearest are compared exactly (far above the rounding of the coordinates)
CANDIDATE_TOLERANCE = 1e-9
NUM_CANDIDATES = 16
DEFAULT_BATCH_SIZE = 512
DEFAULT_NODE_BATCH = 65536
NUM_EXAMPLES = 5
NUM_TOP = 5
# Target crossings of escaped central rays that aren't reliable (a property
# of the crossing, not of the angular Jacobian)
UNRELIABLE_CROSSING_REASONS = (_BEAM_REASON_AMBIGUOUS, _BEAM_REASON_GRAZING)
# Launches that weren't traced (undefined tangent basis of the camera)
UNTRACED_BEAM_REASONS = (_BEAM_REASON_DEGENERATE_POLE,)
CLASS_STATUS = (
    "ok",
    "no_captured",
    "no_escaped",
    "no_classes",
    "zero_denominator",
)
OPPOSITE_STATUS = ("ok", "owner_unknown", "owner_conflict", "no_opposite")
OWNER_GROUPS = ("escaped", "captured", "other")
# Descriptive bins (all closed above, the first also below; `bin_codes`)
DISTANCE_BINS = (0.0, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, np.inf)
ETA_BINS = (0.0, 0.025, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0)
RHO_BINS = (0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, np.inf)
EXTENT_BINS = (0.0, 0.01, 0.1, 0.5, 1.0, np.pi / 2, np.pi, 2 * np.pi, np.inf)
CATEGORIES = (
    "angular",
    "visibility",
    "captured",
    "combined",
    "parent",
    "baseline",
)
_SHADOW_EDGE_BIT = 1 << MASK_REASONS.index("needs_subdivision")


def _g(value) -> str:
    return f"{float(value):.6g}"


def _ratio(numerator, denominator) -> Optional[float]:
    numerator, denominator = float(numerator), float(denominator)
    return numerator / denominator if denominator > 0.0 else None


# ---------------------------------------------------------------------------
# Configuration and rules
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SweepConfig:
    """Thresholds of the pilot sweeps and the scoring: hypotheses to test,
    not validated production tolerances."""

    residual_thresholds: Tuple[float, ...] = (0.01, 0.03, 0.1, 0.3, 1.0, 2.0)
    extent_thresholds: Tuple[float, ...] = (
        0.01,
        0.1,
        0.5,
        1.0,
        np.pi / 2,
        np.pi,
        2 * np.pi,
    )
    rho_thresholds: Tuple[float, ...] = (0.05, 0.1, 0.25, 0.5)
    distance_thresholds: Tuple[float, ...] = (0.025, 0.05, 0.1, 0.25, 0.5, 1.0)
    eta_thresholds: Tuple[float, ...] = (0.025, 0.05, 0.1, 0.25, 0.5, 0.75)
    footprint_thresholds: Tuple[float, ...] = (0.1, 0.3, 0.5, 0.75, 1.0)
    parent_fractions: Tuple[float, ...] = (0.0, 0.001, 0.01, 0.05, 0.10)
    angle_thresholds: Tuple[float, ...] = (0.01, 0.1, 1.0)
    disagreement_failures: Tuple[float, ...] = (0.005, 0.01, 0.05)
    flux_failures: Tuple[float, ...] = (0.01, 0.05, 0.10)
    budgets: Tuple[float, ...] = (0.10, 0.25, 0.50)

    @classmethod
    def from_json(cls, content: Dict) -> "SweepConfig":
        """Override defaults with lists of non-negative finite numbers."""
        names = [item.name for item in fields(cls)]
        unknown = sorted(set(content) - set(names))
        if unknown:
            raise ValueError(
                f"Unknown sweep settings {unknown}; known settings: {names}."
            )
        values = {}
        for name, value in content.items():
            numbers = tuple(float(v) for v in value)
            if not numbers or not all(
                np.isfinite(v) and v >= 0.0 for v in numbers
            ):
                raise ValueError(
                    f"The setting '{name}' needs non-negative finite numbers,"
                    f" got {value}."
                )
            if name == "budgets" and not all(0.0 < v <= 1.0 for v in numbers):
                raise ValueError(f"Budgets are fractions in (0, 1]: {value}.")
            values[name] = numbers
        return cls(**values)

    def to_json(self) -> Dict:
        return {
            item.name: list(getattr(self, item.name)) for item in fields(self)
        }


# kind: (comparison, category) of single-feature node rules
_FEATURE_RULES = {
    "residual_max": (">", "angular"),
    "residual_median": (">", "angular"),
    "extent": (">", "angular"),
    "rho": (">", "angular"),
    "d_opp": ("<=", "visibility"),
    "gap": ("<=", "visibility"),
    "eta": ("<=", "visibility"),
}
# Combined node rules: residual_max > t1 OR <feature> <= t2
_COMBINED_RULES = {
    "residual_max_or_d_opp": "d_opp",
    "residual_max_or_gap": "gap",
    "residual_max_or_eta": "eta",
}
_PARENT_RULES = {
    "footprint": "parent",
    "shadow_edge": "parent",
    "all": "baseline",
    "none": "baseline",
}
_SCOPED = ("d_opp", "gap", "eta") + tuple(_COMBINED_RULES)
SCOPES = ("all", "known", "captured")


@dataclass(frozen=True)
class Rule:
    """A screening rule: a node rule (with the parent fraction t of a parent
    selection, or None for the node rule itself) or a parent rule."""

    kind: str
    scope: str = "all"
    thresholds: Tuple[float, ...] = ()
    fraction: Optional[float] = None

    def __post_init__(self):
        known = (
            set(_FEATURE_RULES)
            | set(_COMBINED_RULES)
            | set(_PARENT_RULES)
            | {"captured_owner"}
        )
        if self.kind not in known:
            raise ValueError(f"Unknown rule kind '{self.kind}'.")
        if self.scope not in SCOPES or (
            (self.kind in _SCOPED) != (self.scope != "all")
        ):
            raise ValueError(
                f"The rule '{self.kind}' can't have the scope '{self.scope}'."
            )
        expected = (
            1
            if self.kind in _FEATURE_RULES or self.kind == "footprint"
            else (2 if self.kind in _COMBINED_RULES else 0)
        )
        if len(self.thresholds) != expected:
            raise ValueError(
                f"The rule '{self.kind}' needs {expected} thresholds, got"
                f" {list(self.thresholds)}."
            )
        if self.kind in _PARENT_RULES and self.fraction is not None:
            raise ValueError(f"The parent rule '{self.kind}' has no fraction.")
        object.__setattr__(
            self, "thresholds", tuple(float(t) for t in self.thresholds)
        )
        if self.fraction is not None:
            object.__setattr__(self, "fraction", float(self.fraction))

    @property
    def level(self) -> str:
        return "parent" if self.kind in _PARENT_RULES else "node"

    @property
    def category(self) -> str:
        if self.kind in _FEATURE_RULES:
            return _FEATURE_RULES[self.kind][1]
        if self.kind in _COMBINED_RULES:
            return "combined"
        if self.kind == "captured_owner":
            return "captured"
        return _PARENT_RULES[self.kind]

    @property
    def name(self) -> str:
        return self.kind + (f"[{self.scope}]" if self.scope != "all" else "")

    @property
    def base(self) -> "Rule":
        return replace(self, fraction=None)

    @property
    def sort_key(self) -> Tuple:
        return (
            self.name,
            self.thresholds,
            () if self.fraction is None else (self.fraction,),
        )

    @property
    def label(self) -> str:
        if self.kind in _FEATURE_RULES:
            text = (
                f"{self.name}{_FEATURE_RULES[self.kind][0]}"
                f"{_g(self.thresholds[0])}"
            )
        elif self.kind in _COMBINED_RULES:
            text = (
                f"residual_max>{_g(self.thresholds[0])}|"
                f"{_COMBINED_RULES[self.kind]}[{self.scope}]<="
                f"{_g(self.thresholds[1])}"
            )
        elif self.kind == "footprint":
            text = f"footprint>{_g(self.thresholds[0])}"
        else:
            text = self.name
        if self.fraction is not None:
            text += f" m>{_g(self.fraction)}"
        return text

    def to_json(self) -> Dict:
        return {
            "Kind": self.kind,
            "Scope": self.scope,
            "Thresholds": list(self.thresholds),
            "Fraction": self.fraction,
        }

    @classmethod
    def from_json(cls, content: Dict) -> "Rule":
        return cls(
            kind=content["Kind"],
            scope=content.get("Scope", "all"),
            thresholds=tuple(content.get("Thresholds", ())),
            fraction=content.get("Fraction"),
        )


BASELINE_RULES = (Rule("all"), Rule("none"), Rule("shadow_edge"))


def sweep_rules(config: SweepConfig) -> List[Rule]:
    """The node rules (without fraction) and parent rules of the sweep."""
    rules = []
    for kind in ("residual_max", "residual_median"):
        rules += [
            Rule(kind, thresholds=(t,)) for t in config.residual_thresholds
        ]
    rules += [Rule("extent", thresholds=(t,)) for t in config.extent_thresholds]
    rules += [Rule("rho", thresholds=(t,)) for t in config.rho_thresholds]
    visibility = {
        "d_opp": config.distance_thresholds,
        "gap": config.distance_thresholds,
        "eta": config.eta_thresholds,
    }
    for scope in ("known", "captured"):
        for kind, thresholds in visibility.items():
            rules += [Rule(kind, scope, (t,)) for t in thresholds]
    rules.append(Rule("captured_owner"))
    for kind, feature in _COMBINED_RULES.items():
        for scope in ("known", "captured"):
            for first in config.residual_thresholds:
                for second in visibility[feature]:
                    rules.append(Rule(kind, scope, (first, second)))
    rules += [
        Rule("footprint", thresholds=(t,)) for t in config.footprint_thresholds
    ]
    rules += list(BASELINE_RULES)
    return rules


def parent_selections(rules: Iterable[Rule], config: SweepConfig) -> List[Rule]:
    """Every node rule at every parent fraction, and the parent rules."""
    result = []
    for rule in rules:
        if rule.level == "parent":
            result.append(rule)
        elif rule.fraction is not None:
            result.append(rule)
        else:
            result += [
                replace(rule, fraction=t) for t in config.parent_fractions
            ]
    return sorted(set(result), key=lambda rule: rule.sort_key)


# ---------------------------------------------------------------------------
# Trusted classes and the exact nearest-class search
# ---------------------------------------------------------------------------


def _row_displacements(index: FrameIndex, local, column, line, rows):
    """x - x_c (k, 2) for points x = (column, line) + local and rows c, one
    per point, with the floating-point operations of
    `BeamNeighbors._displacements` (nearest periodic image if periodic)."""
    nx = index.resolution[0]
    local = np.asarray(local, dtype=float).reshape(-1, 2)
    rows = np.asarray(rows, dtype=np.int64).reshape(-1)
    base = local - index.rows["PixelOffset"][rows]
    shift_x = (np.asarray(column) - index.column[rows]).astype(float)
    shift_y = (np.asarray(line) - index.line[rows]).astype(float)
    dx = base[:, 0] + shift_x
    if index.wrap:
        for period in (-nx, nx):
            alternative = base[:, 0] + (shift_x + period)
            dx = np.where(np.abs(alternative) < np.abs(dx), alternative, dx)
    dy = base[:, 1] + shift_y
    return np.stack([dx, dy], axis=-1)


def _tree_frame(index: FrameIndex):
    """Coordinates of a k-d tree (periodic horizontally if the frame is; the
    vertical period is far larger than the frame, so never used)."""
    nx, ny = index.resolution
    pad = 2.0 * (ny + 4.0)
    box = np.array([float(nx), 4.0 * pad]) if index.wrap else None

    def points(column, line, local):
        local = np.asarray(local, dtype=float).reshape(-1, 2)
        x = np.asarray(column, dtype=float) + local[:, 0]
        y = np.asarray(line, dtype=float) + local[:, 1]
        if box is not None:
            x = np.mod(x, box[0])
            x = np.where(x >= box[0], 0.0, x)
            y = y + pad
        return np.stack([x, y], axis=-1)

    return points, box


def _choose(squared, candidates, targets, rows) -> np.ndarray:
    """Column of the nearest candidate of each point: the smallest squared
    distance, then the target parent, the smaller RayIndex and SampleId."""
    big = np.iinfo(np.int64).max
    ray = rows["RayIndex"][candidates]
    keep = squared == np.min(squared, axis=1, keepdims=True)
    for values in (
        (ray != np.asarray(targets)[:, np.newaxis]).astype(np.int64),
        ray,
        rows["SampleId"][candidates],
    ):
        best = np.min(np.where(keep, values, big), axis=1, keepdims=True)
        keep &= values == best
    return np.argmax(keep, axis=1)


def nearest_class(
    index: FrameIndex,
    parents,
    nodes,
    members,
    batch_size: int = DEFAULT_NODE_BATCH,
    num_candidates: int = NUM_CANDIDATES,
) -> Tuple[np.ndarray, np.ndarray]:
    """The nearest member row of the whole frame to every node z = X_P + p_q
    (exact distances and ties, see the module documentation), in batches of
    nodes. Returns rows (p, q) (-1 without members) and distances (NaN)."""
    parents = np.asarray(parents, dtype=np.int64).reshape(-1)
    nodes = np.asarray(nodes, dtype=float).reshape(-1, 2)
    shape = (len(parents), len(nodes))
    best_row = np.full(shape[0] * shape[1], -1, dtype=np.int64)
    best_squared = np.full(len(best_row), np.nan)
    members = np.nonzero(np.asarray(members, dtype=bool))[0]
    if len(members) == 0 or len(best_row) == 0:
        return best_row.reshape(shape), best_squared.reshape(shape)
    rows = index.rows
    nx = index.resolution[0]
    points, box = _tree_frame(index)
    tree = cKDTree(
        points(
            index.column[members],
            index.line[members],
            rows["PixelOffset"][members],
        ),
        boxsize=box,
    )
    targets = np.repeat(parents, len(nodes))
    local = np.tile(nodes, (len(parents), 1))
    k = min(int(num_candidates), len(members))
    for start in range(0, len(targets), int(batch_size)):
        target = targets[start : start + int(batch_size)]
        here = local[start : start + int(batch_size)]
        column, line = target % nx, target // nx
        query = points(column, line, here)
        distance, position = tree.query(query, k=k)
        distance = np.asarray(distance).reshape(len(target), k)
        position = np.asarray(position).reshape(len(target), k)
        limit = distance[:, 0] + CANDIDATE_TOLERANCE
        candidates = members[position]
        squared = np.full((len(target), k), np.inf)
        for j in range(k):
            delta = _row_displacements(
                index, here, column, line, candidates[:, j]
            )
            squared[:, j] = np.sum(delta**2, axis=-1)
        squared[distance > limit[:, np.newaxis]] = np.inf
        choice = _choose(squared, candidates, target, rows)
        every = np.arange(len(target))
        chosen = candidates[every, choice]
        chosen_squared = squared[every, choice]
        # Points whose k candidates may miss a sample as near as the nearest
        uncertain = (k < len(members)) & (distance[:, -1] <= limit)
        for i in np.nonzero(uncertain)[0]:
            near = members[
                np.asarray(
                    tree.query_ball_point(query[i], limit[i] * (1.0 + 1e-12)),
                    dtype=np.int64,
                )
            ]
            delta = _row_displacements(
                index,
                np.broadcast_to(here[i], (len(near), 2)),
                np.full(len(near), column[i]),
                np.full(len(near), line[i]),
                near,
            )
            near_squared = np.sum(delta**2, axis=-1)[np.newaxis]
            j = _choose(near_squared, near[np.newaxis], target[i : i + 1], rows)
            chosen[i] = near[j[0]]
            chosen_squared[i] = near_squared[0, j[0]]
        best_row[start : start + len(target)] = chosen
        best_squared[start : start + len(target)] = chosen_squared
    return best_row.reshape(shape), np.sqrt(best_squared).reshape(shape)


@dataclass(frozen=True)
class TrustedClasses:
    """Per row: central visibility (1 escaped, 0 captured, -1 unknown), the
    uncertain (unreliable crossing), untraced, no_crossing (escaped without
    a valid central target crossing) and contradictory flags, and the
    trusted captured and escaped sets of the nearest-class search.
    'no_jacobian' (escaped rows without a valid angular Jacobian) is only
    reported: it never excludes a row."""

    visibility: np.ndarray
    uncertain: np.ndarray
    untraced: np.ndarray
    no_crossing: np.ndarray
    contradictory: np.ndarray
    captured: np.ndarray
    escaped: np.ndarray
    no_jacobian: np.ndarray
    flags_available: bool
    crossing_available: bool

    def summary(self) -> Dict:
        return {
            "Rows": int(len(self.visibility)),
            "Escaped": int(np.sum(self.visibility == 1)),
            "Captured": int(np.sum(self.visibility == 0)),
            "UnknownVisibility": int(np.sum(self.visibility < 0)),
            "Uncertain": int(np.sum(self.uncertain)),
            "Untraced": int(np.sum(self.untraced)),
            "EscapedWithoutCrossing": int(np.sum(self.no_crossing)),
            "Contradictory": int(np.sum(self.contradictory)),
            "TrustedEscaped": int(np.sum(self.escaped)),
            "TrustedCaptured": int(np.sum(self.captured)),
            "EscapedWithoutJacobian": int(
                np.sum(self.no_jacobian & (self.visibility == 1))
            ),
            "TrustedEscapedWithoutJacobian": int(
                np.sum(self.no_jacobian & self.escaped)
            ),
            "CrossingFlagsAvailable": bool(self.flags_available),
            "CentralValidAvailable": bool(self.crossing_available),
        }


def _row_order(arrays: Dict, index: FrameIndex) -> np.ndarray:
    ray = np.asarray(arrays["RayIndex"]).reshape(-1).astype(np.int64)
    sample = np.asarray(arrays["SampleId"]).reshape(-1).astype(np.int64)
    order = np.lexsort((sample, ray))
    if not (
        np.array_equal(ray[order], index.rows["RayIndex"])
        and np.array_equal(sample[order], index.rows["SampleId"])
    ):
        raise ValueError("The beam arrays don't match the rendered rows.")
    return order


def coincident_pairs(index: FrameIndex) -> np.ndarray:
    """Pairs of rows (k, 2) at exactly the same launch position,
    (o_a - o_b) + (X_a - X_b) = 0 as in `BeamNeighbors`."""
    num_rows = len(index.rows["RayIndex"])
    if num_rows < 2:
        return np.zeros((0, 2), dtype=np.int64)
    points, box = _tree_frame(index)
    tree = cKDTree(
        points(index.column, index.line, index.rows["PixelOffset"]),
        boxsize=box,
    )
    pairs = np.asarray(
        tree.query_pairs(r=CANDIDATE_TOLERANCE, output_type="ndarray"),
        dtype=np.int64,
    ).reshape(-1, 2)
    if len(pairs) == 0:
        return pairs
    first, second = pairs[:, 0], pairs[:, 1]
    delta = _row_displacements(
        index,
        index.rows["PixelOffset"][first],
        index.column[first],
        index.line[first],
        second,
    )
    return pairs[np.all(delta == 0.0, axis=-1)]


def trusted_classes(
    index: FrameIndex, arrays: Optional[Dict] = None
) -> TrustedClasses:
    """The trusted captured and escaped samples (see the module
    documentation). 'arrays' are the beam arrays (for 'BeamReason'); the
    angular Jacobian isn't used."""
    num_rows = len(index.rows["RayIndex"])
    visibility = _sample_visibility(index, np.arange(num_rows))
    uncertain = np.zeros(num_rows, dtype=bool)
    untraced = np.zeros(num_rows, dtype=bool)
    no_crossing = np.zeros(num_rows, dtype=bool)
    beam_valid = np.asarray(index.rows["BeamValid"], dtype=bool).reshape(-1)
    flags_available = arrays is not None and "BeamReason" in arrays
    crossing_available = flags_available and all(
        name in arrays for name in ("CentralValid", "SkyDirection")
    )
    if flags_available:
        order = _row_order(arrays, index)
        reason = np.asarray(arrays["BeamReason"], dtype=float).reshape(-1)
        reason = np.where(np.isfinite(reason), reason, -1.0)[order]
        reason = reason.astype(np.int64)
        uncertain = (visibility == 1) & np.isin(
            reason, UNRELIABLE_CROSSING_REASONS
        )
        untraced = np.isin(reason, UNTRACED_BEAM_REASONS)
        if crossing_available:
            # The central geodesic crossed the target sphere outward with a
            # unit direction (independent of the angular Jacobian)
            outcome, _ = beam_central_outcomes(arrays, order)
            crossed = outcome == SKY
        else:
            crossed = reason != MISSING_BEAM_REASON
        no_crossing = (visibility == 1) & ~crossed & ~untraced
    contradictory = np.zeros(num_rows, dtype=bool)
    pairs = coincident_pairs(index)
    if len(pairs):
        first, second = visibility[pairs[:, 0]], visibility[pairs[:, 1]]
        opposite = (first >= 0) & (second >= 0) & (first != second)
        contradictory[pairs[opposite].reshape(-1)] = True
    return TrustedClasses(
        visibility=visibility,
        uncertain=uncertain,
        untraced=untraced,
        contradictory=contradictory,
        captured=(visibility == 0) & ~untraced & ~contradictory,
        escaped=(
            (visibility == 1)
            & ~uncertain
            & ~untraced
            & ~no_crossing
            & ~contradictory
        ),
        no_crossing=no_crossing,
        no_jacobian=~beam_valid,
        flags_available=bool(flags_available),
        crossing_available=bool(crossing_available),
    )


def class_competition(d_cap, d_esc) -> Tuple[np.ndarray, ...]:
    """gap = |d_cap - d_esc|, eta = gap / (d_cap + d_esc) and the
    `CLASS_STATUS` codes; gap and eta are NaN unless the status is 'ok'."""
    d_cap = np.asarray(d_cap, dtype=float)
    d_esc = np.asarray(d_esc, dtype=float)
    has_cap, has_esc = np.isfinite(d_cap), np.isfinite(d_esc)
    status = np.zeros(d_cap.shape, dtype=np.int64)
    status[~has_cap & has_esc] = CLASS_STATUS.index("no_captured")
    status[has_cap & ~has_esc] = CLASS_STATUS.index("no_escaped")
    status[~has_cap & ~has_esc] = CLASS_STATUS.index("no_classes")
    both = has_cap & has_esc
    denominator = np.where(both, d_cap + d_esc, np.nan)
    zero = both & (denominator == 0.0)
    status[zero] = CLASS_STATUS.index("zero_denominator")
    ok = status == 0
    gap = np.where(ok, np.abs(np.where(ok, d_cap - d_esc, 0.0)), np.nan)
    eta = np.full(d_cap.shape, np.nan)
    np.divide(gap, denominator, out=eta, where=ok)
    return gap, eta, status


def opposite_distance(
    owner_visibility, owner_conflict, d_cap, d_esc
) -> Tuple[np.ndarray, np.ndarray]:
    """Distance to the trusted class opposite to the central visibility of
    the owner and its `OPPOSITE_STATUS` code (NaN unless 'ok')."""
    visibility = np.asarray(owner_visibility)
    conflict = np.asarray(owner_conflict, dtype=bool)
    d_opp = np.where(
        visibility == 1, d_cap, np.where(visibility == 0, d_esc, np.nan)
    ).astype(float)
    status = np.zeros(visibility.shape, dtype=np.int64)
    status[~np.isfinite(d_opp)] = OPPOSITE_STATUS.index("no_opposite")
    status[visibility < 0] = OPPOSITE_STATUS.index("owner_unknown")
    status[conflict] = OPPOSITE_STATUS.index("owner_conflict")
    return np.where(status == 0, d_opp, np.nan), status


# ---------------------------------------------------------------------------
# Features (beam geometry only)
# ---------------------------------------------------------------------------

_NODE_FEATURES = (
    "owner_row",
    "owner_ray",
    "owner_sample",
    "owner_class",
    "owner_visibility",
    "owner_conflict",
    "rho",
    "extent",
    "residual_max",
    "residual_median",
    "consistency_status",
    "captured_row",
    "d_cap",
    "escaped_row",
    "d_esc",
    "class_status",
    "gap",
    "eta",
    "d_opp",
    "opposite_status",
)
_PARENT_FEATURES = (
    "mask_code",
    "masked",
    "shadow_edge",
    "footprint_max",
    "parity_change",
)


@dataclass(frozen=True)
class Features:
    """The features of B's nodes (p, q) and of the target parents (p,) of
    one quadrature (see the module documentation), and their digest."""

    quadrature: Tuple[int, int]
    resolution: Tuple[int, int]
    parents: np.ndarray
    weights: np.ndarray
    lam: np.ndarray
    mask_code: np.ndarray
    masked: np.ndarray
    shadow_edge: np.ndarray
    footprint_max: np.ndarray
    parity_change: np.ndarray
    owner_row: np.ndarray
    owner_ray: np.ndarray
    owner_sample: np.ndarray
    owner_class: np.ndarray
    owner_visibility: np.ndarray
    owner_conflict: np.ndarray
    rho: np.ndarray
    extent: np.ndarray
    residual_max: np.ndarray
    residual_median: np.ndarray
    consistency_status: np.ndarray
    captured_row: np.ndarray
    d_cap: np.ndarray
    escaped_row: np.ndarray
    d_esc: np.ndarray
    class_status: np.ndarray
    gap: np.ndarray
    eta: np.ndarray
    d_opp: np.ndarray
    opposite_status: np.ndarray
    geometry_digest: str
    digest: str

    @property
    def owner_group(self) -> np.ndarray:
        """`OWNER_GROUPS` code of each node's owner."""
        return np.where(
            self.owner_class == _ESCAPED_CLASS,
            0,
            np.where(self.owner_class == _CAPTURED_CLASS, 1, 2),
        )


def parent_footprints(image, parents) -> Tuple[np.ndarray, np.ndarray]:
    """The largest valid transported footprint difference (NaN if none) and
    any parity change between each target and its four neighbors."""
    parents = np.asarray(parents, dtype=np.int64).reshape(-1)
    position = {int(parent): p for p, parent in enumerate(parents)}
    footprint = np.full(len(parents), np.nan)
    parity = np.zeros(len(parents), dtype=bool)
    for entry in neighbor_footprint_differences(image, np.unique(parents)):
        p = position[int(entry["RayIndex"])]
        value = entry["Difference"]
        if value is not None and np.isfinite(value):
            footprint[p] = np.nanmax([footprint[p], value])
        parity[p] |= bool(entry["ParityChange"])
    return footprint, parity


def compute_features(
    image,
    index: FrameIndex,
    trusted: TrustedClasses,
    parents,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
    node_batch: int = DEFAULT_NODE_BATCH,
    footprints: Optional[Tuple[np.ndarray, np.ndarray]] = None,
) -> Tuple[Features, StudyGeometry]:
    """B, C and the features of the target parents, from the beams only.
    'footprints' are optional precomputed `parent_footprints` of every
    pixel (frame order), to avoid recomputing them per batch."""
    parents = np.asarray(parents, dtype=np.int64).reshape(-1)
    geometry = study_geometry(
        image, index, parents, num_neighbors, neighbor_radius
    )
    b = geometry.nearest
    owner = b.owner_row
    shape = owner.shape
    weights = geometry.weights
    lam = np.broadcast_to(weights / np.sum(weights), shape).copy()
    captured_row, d_cap = nearest_class(
        index, parents, geometry.nodes, trusted.captured, node_batch
    )
    escaped_row, d_esc = nearest_class(
        index, parents, geometry.nodes, trusted.escaped, node_batch
    )
    gap, eta, class_status = class_competition(d_cap, d_esc)
    owner_visibility = trusted.visibility[owner]
    d_opp, opposite_status = opposite_distance(
        owner_visibility, b.visibility_conflict, d_cap, d_esc
    )
    if footprints is None:
        footprint_max, parity_change = parent_footprints(image, parents)
    else:
        footprint_max = np.asarray(footprints[0])[parents]
        parity_change = np.asarray(footprints[1])[parents]
    mask_code = np.asarray(geometry.target_mask, dtype=np.int64)
    arrays = {
        "owner_row": owner,
        "owner_ray": b.ray_index,
        "owner_sample": b.sample_id,
        "owner_class": b.node_class,
        "owner_visibility": owner_visibility,
        "owner_conflict": b.visibility_conflict,
        "rho": np.sqrt(b.distance2),
        "extent": np.where(b.node_class == _ESCAPED_CLASS, b.extent, np.nan),
        "residual_max": geometry.residual_max,
        "residual_median": geometry.residual_median,
        "consistency_status": geometry.consistency_status,
        "captured_row": captured_row,
        "d_cap": d_cap,
        "escaped_row": escaped_row,
        "d_esc": d_esc,
        "class_status": class_status,
        "gap": gap,
        "eta": eta,
        "d_opp": d_opp,
        "opposite_status": opposite_status,
        "mask_code": mask_code,
        "masked": mask_code != 0,
        "shadow_edge": (mask_code & _SHADOW_EDGE_BIT) != 0,
        "footprint_max": footprint_max,
        "parity_change": parity_change,
    }
    digest = hashlib.sha256(b"BeamCalibrationFeatures v1\n")
    digest.update(geometry.digest.encode())
    digest.update(
        _digest({"Parents": parents, "Weights": weights, **arrays}).encode()
    )
    features = Features(
        quadrature=tuple(int(n) for n in geometry.quadrature),
        resolution=tuple(int(n) for n in index.resolution),
        parents=parents,
        weights=weights,
        lam=lam,
        geometry_digest=geometry.digest,
        digest=digest.hexdigest(),
        **arrays,
    )
    return features, geometry


def feature_records(features: Features) -> np.ndarray:
    """Canonical byte records (p, bytes) of the features of each target
    parent: RayIndex, the parent features and the node features in a fixed
    order, as little-endian int64, float64 (NaN and -0 canonicalized) or
    uint8. Hashing the records of the parents in RayIndex order gives the
    same digest for any split of the parents into batches."""
    num_parents = len(features.parents)
    columns = []
    for name in ("parents",) + _PARENT_FEATURES + ("lam",) + _NODE_FEATURES:
        values = np.asarray(getattr(features, name)).reshape(num_parents, -1)
        if values.dtype == bool:
            values = values.astype("<u1")
        elif np.issubdtype(values.dtype, np.integer):
            values = values.astype("<i8")
        else:
            values = values.astype("<f8")
            values = np.where(np.isnan(values), np.nan, values + 0.0)
            values = values.astype("<f8")
        columns.append(
            np.ascontiguousarray(values).view(np.uint8).reshape(num_parents, -1)
        )
    return np.ascontiguousarray(np.concatenate(columns, axis=1))


# ---------------------------------------------------------------------------
# Decisions (frozen before any reference is read)
# ---------------------------------------------------------------------------


def _passes(values, comparison: str, threshold: float) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values)
    with np.errstate(invalid="ignore"):
        if comparison == ">":
            return finite & (values > threshold)
        return finite & (values <= threshold)


def _scope(features: Features, scope: str) -> np.ndarray:
    if scope == "known":
        return (features.owner_visibility >= 0) & ~features.owner_conflict
    if scope == "captured":
        return (features.owner_class == _CAPTURED_CLASS) & (
            ~features.owner_conflict
        )
    return np.ones(features.owner_row.shape, dtype=bool)


def node_mask(rule: Rule, features: Features) -> np.ndarray:
    """Where a node rule fires (p, q). A missing feature never fires."""
    if rule.level != "node":
        raise ValueError(f"'{rule.label}' isn't a node rule.")
    if rule.kind == "captured_owner":
        return features.owner_class == _CAPTURED_CLASS
    if rule.kind in _FEATURE_RULES:
        comparison = _FEATURE_RULES[rule.kind][0]
        return _passes(
            getattr(features, rule.kind), comparison, rule.thresholds[0]
        ) & _scope(features, rule.scope)
    feature = _COMBINED_RULES[rule.kind]
    return _passes(features.residual_max, ">", rule.thresholds[0]) | (
        _passes(getattr(features, feature), "<=", rule.thresholds[1])
        & _scope(features, rule.scope)
    )


def flagged_weight(mask, lam) -> np.ndarray:
    """m[P] = sum_q lambda[P, q] a[P, q] of a node mask (a union of rules is
    united at the node before summing)."""
    return np.sum(np.where(mask, lam, 0.0), axis=1)


def parent_selection(
    rule: Rule, features: Features, masks: Optional[Dict] = None
) -> np.ndarray:
    """Whether each target parent is selected (p,): m[P] > t for node rules,
    the parent feature for parent rules."""
    num = len(features.parents)
    if rule.kind == "all":
        return np.ones(num, dtype=bool)
    if rule.kind == "none":
        return np.zeros(num, dtype=bool)
    if rule.kind == "shadow_edge":
        return features.shadow_edge.copy()
    if rule.kind == "footprint":
        return _passes(features.footprint_max, ">", rule.thresholds[0])
    if rule.fraction is None:
        raise ValueError(f"The node rule '{rule.label}' needs a fraction.")
    mask = (
        masks[rule.base]
        if masks is not None
        else node_mask(rule.base, features)
    )
    return flagged_weight(mask, features.lam) > rule.fraction


def decide(rules: Sequence[Rule], features: Features):
    """Node masks of the base rules, parent selections and their digest."""
    masks = {
        base: node_mask(base, features)
        for base in sorted(
            {rule.base for rule in rules if rule.level == "node"},
            key=lambda rule: rule.sort_key,
        )
    }
    selected = {rule: parent_selection(rule, features, masks) for rule in rules}
    digest = hashlib.sha256(b"BeamCalibrationDecisions v1\n")
    digest.update(features.digest.encode())
    for rule in sorted(selected, key=lambda rule: rule.sort_key):
        digest.update(rule.label.encode() + b"\n")
        digest.update(np.packbits(selected[rule]).tobytes())
    for rule, mask in masks.items():
        digest.update(rule.label.encode() + b"\n")
        digest.update(np.packbits(mask.reshape(-1)).tobytes())
    return masks, selected, digest.hexdigest()


# ---------------------------------------------------------------------------
# Scores (after the reference join)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class VariantScores:
    """B against the reference in one variant: node labels (p, q), parent
    failures (p,) and the per-sky comparisons of B and A."""

    variant: str
    beam_outcome: np.ndarray
    ray_outcome: np.ndarray
    known: np.ndarray
    y: np.ndarray
    beam_captured_reference_sky: np.ndarray
    beam_sky_reference_captured: np.ndarray
    uncertain: np.ndarray
    joint: np.ndarray
    alpha: np.ndarray
    found: np.ndarray
    visibility_complete: np.ndarray
    h: np.ndarray
    flux_complete: Dict[str, np.ndarray]
    flux_error: Dict[str, np.ndarray]
    comparisons: Dict[str, Dict]
    production: Dict[str, Dict]


def flux_errors(comparison: Dict, solid_angle) -> Tuple[np.ndarray, ...]:
    """e_P = max_channel |F_B - F_ref| / (Omega_P I0) where complete."""
    solid_angle = np.asarray(solid_angle, dtype=float)
    complete = np.asarray(comparison["Complete"], dtype=bool) & (
        solid_angle > 0.0
    )
    difference = np.abs(np.asarray(comparison["FluxDifference"], dtype=float))
    error = np.full(len(complete), np.nan)
    if np.any(complete):
        error[complete] = np.max(difference[complete], axis=1) / (
            solid_angle[complete] * RADIANCE_SCALE
        )
    return complete, error


def variant_scores(
    features: Features,
    geometry: StudyGeometry,
    variant: str,
    ray_outcome,
    ray_direction,
    found,
    skies: Dict[str, Callable],
) -> VariantScores:
    beam = variant_outcomes(geometry.nearest, variant)
    production = variant_outcomes(geometry.production, variant)

    def compare(outcome, direction):
        return {
            name: compare_nodes(
                features.weights,
                outcome,
                direction,
                ray_outcome,
                ray_direction,
                geometry.solid_angle,
                sky=sky,
            )
            for name, sky in skies.items()
        }

    comparisons = compare(beam, geometry.nearest.direction)
    known = _VISIBILITY_KNOWN[beam] & _VISIBILITY_KNOWN[ray_outcome]
    beam_visible = _VISIBLE[beam]
    ray_visible = _VISIBLE[ray_outcome]
    first = next(iter(comparisons.values()))
    complete = np.all(known, axis=1)
    y = known & (beam_visible != ray_visible)
    flux = {
        name: flux_errors(c, geometry.solid_angle)
        for name, c in comparisons.items()
    }
    return VariantScores(
        variant=variant,
        beam_outcome=beam,
        ray_outcome=np.asarray(ray_outcome),
        known=known,
        y=y,
        beam_captured_reference_sky=known & ~beam_visible & ray_visible,
        beam_sky_reference_captured=known & beam_visible & ~ray_visible,
        uncertain=~known & (_UNCERTAIN[beam] | _UNCERTAIN[ray_outcome]),
        joint=first["JointValid"],
        alpha=first["Alpha"],
        found=np.asarray(found, dtype=bool),
        visibility_complete=complete,
        h=np.where(complete, flagged_weight(y, features.lam), np.nan),
        flux_complete={name: value[0] for name, value in flux.items()},
        flux_error={name: value[1] for name, value in flux.items()},
        comparisons=comparisons,
        production=compare(production, geometry.production.direction),
    )


def mirror_weights(parents, members, resolution) -> np.ndarray:
    """1 / (size of the mirror class (x, min(y, N_y - 1 - y)) among the
    members) for each member, 0 elsewhere."""
    nx, ny = resolution
    parents = np.asarray(parents, dtype=np.int64)
    members = np.asarray(members, dtype=bool)
    x, y = parents % nx, parents // nx
    keys = list(zip(x.tolist(), np.minimum(y, ny - 1 - y).tolist()))
    sizes = {}
    for key, member in zip(keys, members):
        if member:
            sizes[key] = sizes.get(key, 0) + 1
    return np.array(
        [
            1.0 / sizes[key] if member else 0.0
            for key, member in zip(keys, members)
        ]
    )


def weighted_confusion(weights, selected, positive, evaluable=None) -> Dict:
    """TP, FP, FN and TN as weighted sums over the evaluable entries, with
    recall TP / (TP + FN) and precision TP / (TP + FP) (None for a zero
    denominator)."""
    weights = np.asarray(weights, dtype=float).reshape(-1)
    selected = np.asarray(selected, dtype=bool).reshape(-1)
    positive = np.asarray(positive, dtype=bool).reshape(-1)
    evaluable = (
        np.ones(len(weights), dtype=bool)
        if evaluable is None
        else np.asarray(evaluable, dtype=bool).reshape(-1)
    )

    def total(mask):
        return math.fsum(weights[mask & evaluable])

    tp, fp = total(selected & positive), total(selected & ~positive)
    fn, tn = total(~selected & positive), total(~selected & ~positive)
    return {
        "TP": tp,
        "FP": fp,
        "FN": fn,
        "TN": tn,
        "Recall": _ratio(tp, tp + fn),
        "Precision": _ratio(tp, tp + fp),
    }


@dataclass(frozen=True)
class ParentSums:
    """Per-parent sums of omega lambda over the nodes of a property."""

    omega: np.ndarray
    disagreement: np.ndarray
    beam_captured_reference_sky: np.ndarray
    beam_sky_reference_captured: np.ndarray
    unknown: np.ndarray
    uncertain: np.ndarray
    squared_angle: np.ndarray


def parent_sums(features, scores: VariantScores, omega) -> ParentSums:
    omega = np.asarray(omega, dtype=float)
    lam = features.lam

    def total(mask, values=None):
        terms = lam if values is None else lam * np.where(mask, values, 0.0)
        return omega * np.sum(np.where(mask, terms, 0.0), axis=1)

    return ParentSums(
        omega=omega,
        disagreement=total(scores.y),
        beam_captured_reference_sky=total(scores.beam_captured_reference_sky),
        beam_sky_reference_captured=total(scores.beam_sky_reference_captured),
        unknown=total(~scores.known & ~scores.uncertain),
        uncertain=total(scores.uncertain),
        squared_angle=total(scores.joint, scores.alpha**2),
    )


def node_rule_metrics(
    mask, features, scores: VariantScores, members, omega, config, full=True
) -> Dict:
    """Weighted node confusion of a node rule over the member parents."""
    weights = features.lam * np.asarray(omega, dtype=float)[:, np.newaxis]
    inside = np.broadcast_to(np.asarray(members)[:, np.newaxis], mask.shape)
    w, a = weights[inside], mask[inside]
    known = scores.known[inside]

    def total(selection):
        return float(np.sum(w[selection]))

    result = {
        "FlaggedWeight": total(a),
        "FlaggedKnownWeight": total(a & known),
        "FlaggedUncertainWeight": total(a & scores.uncertain[inside]),
        "FlaggedUnknownWeight": total(a & ~known & ~scores.uncertain[inside]),
        "Visibility": weighted_confusion(w, a, scores.y[inside], known),
    }
    if not full:
        return result
    for key, positive in (
        ("BeamCapturedReferenceSky", scores.beam_captured_reference_sky),
        ("BeamSkyReferenceCaptured", scores.beam_sky_reference_captured),
    ):
        result[key] = weighted_confusion(w, a, positive[inside], known)
    joint = scores.joint[inside]
    alpha = scores.alpha[inside]
    with np.errstate(invalid="ignore"):
        result["Angle"] = {
            _g(t): weighted_confusion(w, a, joint & (alpha > t), joint)
            for t in config.angle_thresholds
        }
    squared = np.where(joint, w * np.where(joint, alpha, 0.0) ** 2, 0.0)
    result["SquaredAngleRecall"] = _ratio(np.sum(squared[a]), np.sum(squared))
    return result


def parent_confusion(
    selected,
    errors,
    evaluable,
    threshold,
    members,
    omega,
    features: Optional[Features] = None,
    worst: int = 0,
) -> Dict:
    """Parent failures 'errors > threshold' (strictly) among the evaluable
    members, weighted by omega, with incomplete parents and the remaining
    unselected error mass apart."""
    errors = np.asarray(errors, dtype=float)
    members = np.asarray(members, dtype=bool)
    selected = np.asarray(selected, dtype=bool) & members
    evaluable = (
        members & np.asarray(evaluable, dtype=bool) & np.isfinite(errors)
    )
    with np.errstate(invalid="ignore"):
        failure = evaluable & (errors > threshold)
    result = weighted_confusion(omega, selected, failure, evaluable)
    incomplete = members & ~evaluable
    mass = np.where(evaluable, omega * np.where(evaluable, errors, 0.0), 0.0)
    result.update(
        MissedFailures=result["FN"],
        IncompleteSelected=float(np.sum(omega[incomplete & selected])),
        IncompleteUnselected=float(np.sum(omega[incomplete & ~selected])),
        RemainingUnselectedErrorMass=_ratio(
            np.sum(mass[~selected]), np.sum(mass)
        ),
    )
    if worst and features is not None:
        missed = np.nonzero(failure & ~selected)[0]
        missed = missed[np.argsort(-errors[missed], kind="stable")][:worst]
        nx = features.resolution[0]
        result["WorstMissed"] = [
            {
                "RayIndex": int(features.parents[p]),
                "X": int(features.parents[p] % nx),
                "Y": int(features.parents[p] // nx),
                "Error": float(errors[p]),
            }
            for p in missed
        ]
    return result


def parent_metrics(
    selected,
    mask,
    features: Features,
    scores: VariantScores,
    sums: ParentSums,
    members,
    config: SweepConfig,
    full: bool = True,
    worst: int = 0,
) -> Dict:
    """What a parent selection detects among the member parents."""
    omega = sums.omega
    members = np.asarray(members, dtype=bool)
    chosen = np.asarray(selected, dtype=bool) & members
    count = float(np.sum(omega[chosen]))
    cohort = float(np.sum(omega[members]))
    result = {
        "SelectedParents": count,
        "CohortParents": cohort,
        "SelectedFraction": _ratio(count, cohort),
        # Every parent's lambda adds up to one
        "SelectedParentWeight": count,
    }
    if mask is not None:
        node_weights = features.lam * omega[:, np.newaxis]
        result["FlaggedNodeWeight"] = float(
            np.sum(np.where(mask & members[:, np.newaxis], node_weights, 0.0))
        )
    for key, values in (
        ("Disagreement", sums.disagreement),
        ("BeamCapturedReferenceSky", sums.beam_captured_reference_sky),
        ("BeamSkyReferenceCaptured", sums.beam_sky_reference_captured),
        ("SquaredAngle", sums.squared_angle),
    ):
        detected = float(np.sum(values[chosen]))
        total = float(np.sum(values[members]))
        result[key] = {
            "Detected": detected,
            "Total": total,
            "Recall": _ratio(detected, total),
        }
    result["SelectedUnknownWeight"] = float(np.sum(sums.unknown[chosen]))
    result["SelectedUncertainWeight"] = float(np.sum(sums.uncertain[chosen]))
    result["VisibilityFailures"] = {
        _g(t): parent_confusion(
            chosen,
            scores.h,
            scores.visibility_complete,
            t,
            members,
            omega,
            features,
            worst,
        )
        for t in config.disagreement_failures
    }
    if not full:
        return result
    result["FluxErrorMass"] = {}
    result["FluxFailures"] = {}
    for sky, errors in scores.flux_error.items():
        evaluable = members & scores.flux_complete[sky] & np.isfinite(errors)
        mass = omega * np.where(evaluable, errors, 0.0)
        detected = float(np.sum(mass[chosen]))
        result["FluxErrorMass"][sky] = {
            "Detected": detected,
            "Total": float(np.sum(mass)),
            "Recall": _ratio(detected, np.sum(mass)),
        }
        result["FluxFailures"][sky] = {
            _g(t): parent_confusion(
                chosen,
                errors,
                scores.flux_complete[sky],
                t,
                members,
                omega,
                features,
                worst,
            )
            for t in config.flux_failures
        }
    return result


# ---------------------------------------------------------------------------
# Distributions, replication and rankings
# ---------------------------------------------------------------------------


def _with_rates(bins, total_disagreement: float):
    """Each bin's conditional disagreement rate (over its known weight) and
    its share of all disagreement weight: different quantities."""
    for entry in bins:
        known = entry["WeightFractionSum"] - entry["UnknownVisibilityWeightSum"]
        entry["KnownWeight"] = known
        entry["ConditionalRate"] = _ratio(entry["DisagreementWeightSum"], known)
        entry["ShareOfError"] = _ratio(
            entry["DisagreementWeightSum"], total_disagreement
        )
    return bins


def distribution_tables(features, scores: VariantScores, members) -> Dict:
    """Node tables of every feature with conditional rates and shares."""
    inside = np.broadcast_to(
        np.asarray(members)[:, np.newaxis], features.lam.shape
    )
    total = float(np.sum(features.lam[inside & scores.y]))

    def arrays(mask):
        return (
            features.lam[mask],
            scores.alpha[mask],
            scores.joint[mask],
            scores.y[mask],
            ~scores.known[mask],
        )

    def table(values, edges, name, subset=None):
        mask = inside if subset is None else inside & subset
        return _with_rates(
            binned_node_errors(
                np.asarray(values)[mask],
                *arrays(mask),
                edges,
                owners=features.owner_row[mask],
                name=name,
            ),
            total,
        )

    def categories(codes, names):
        result = categorical_node_errors(
            np.asarray(codes)[inside],
            names,
            *arrays(inside),
            owners=features.owner_row[inside],
        )
        _with_rates(result.values(), total)
        return result

    group = features.owner_group
    return {
        "TotalDisagreement": total,
        "ResidualMax": table(features.residual_max, RESIDUAL_BINS, "residual"),
        "ResidualMedian": table(
            features.residual_median, RESIDUAL_BINS, "residual"
        ),
        "Extent": table(features.extent, EXTENT_BINS, "extent"),
        "Rho": table(features.rho, RHO_BINS, "rho"),
        "DOpp": table(features.d_opp, DISTANCE_BINS, "d_opp"),
        "Gap": table(features.gap, DISTANCE_BINS, "gap"),
        "Eta": table(features.eta, ETA_BINS, "eta"),
        "ByOwnerClass": {
            name: {
                "DCaptured": table(
                    features.d_cap, DISTANCE_BINS, "d_cap", group == code
                ),
                "DEscaped": table(
                    features.d_esc, DISTANCE_BINS, "d_esc", group == code
                ),
            }
            for code, name in enumerate(OWNER_GROUPS)
        },
        "ConsistencyStatus": categories(
            features.consistency_status, CONSISTENCY_STATUS
        ),
        "ClassStatus": categories(features.class_status, CLASS_STATUS),
        "OppositeStatus": categories(features.opposite_status, OPPOSITE_STATUS),
    }


def coverage(features, scores: VariantScores, members) -> Dict:
    inside = np.broadcast_to(
        np.asarray(members)[:, np.newaxis], features.lam.shape
    )

    def weight(mask):
        return float(np.sum(features.lam[inside & mask]))

    total = weight(np.ones_like(inside))
    return {
        "Weight": total,
        "KnownWeight": weight(scores.known),
        "UncertainWeight": weight(scores.uncertain),
        "UnknownWeight": weight(~scores.known & ~scores.uncertain),
        "KnownFraction": _ratio(weight(scores.known), total),
        "VisibilityCompleteParents": int(
            np.sum(scores.visibility_complete & members)
        ),
        "ReferenceMissingWeight": weight(~scores.found),
        "FluxCompleteParents": {
            sky: int(np.sum(complete & members))
            for sky, complete in scores.flux_complete.items()
        },
    }


def replication(features, scores: VariantScores, members) -> Dict:
    """Quantities to compare with the P7A.0 study (recomputed)."""
    members = np.asarray(members, dtype=bool)
    inside = np.broadcast_to(members[:, np.newaxis], features.lam.shape)
    lam = features.lam

    def weight(mask):
        return float(np.sum(lam[inside & mask]))

    y, known = scores.y, scores.known
    total = weight(y)
    defined = np.isfinite(features.residual_max)
    with np.errstate(invalid="ignore"):
        above = defined & (features.residual_max > 1.0)
    captured = features.consistency_status == CONSISTENCY_STATUS.index(
        "captured_owner"
    )

    def group(mask):
        return {
            "Weight": weight(mask),
            "KnownWeight": weight(mask & known),
            "Disagreement": weight(mask & y),
            "ShareOfAllDisagreement": _ratio(weight(mask & y), total),
            "ConditionalRate": _ratio(weight(mask & y), weight(mask & known)),
        }

    first_sky = next(iter(scores.comparisons))
    first = scores.comparisons[first_sky]
    parents = int(np.sum(members))
    result = {
        "Parents": parents,
        "TotalDisagreementWeight": total,
        "MeanDisagreement": _ratio(total, parents),
        "MeanDisagreementCompareNodes": (
            float(np.mean(first["Disagreement"][members])) if parents else None
        ),
        "DefinedResidual": group(defined),
        "ResidualAboveOneRad": group(above),
        "CapturedOwners": group(captured),
    }
    result["ResidualAboveOneRad"]["ShareOfDefinedResidualDisagreement"] = (
        _ratio(weight(above & y), weight(defined & y))
    )
    joint = scores.joint & inside
    stats = angular_statistics(scores.alpha[joint], lam[joint])
    stats.pop("ArgMax")
    result["AngleNearestOwnSupport"] = stats
    production = scores.production[first_sky]
    result["PairedAngle"] = paired_angles(
        features.weights,
        production["JointValid"] & inside,
        production["Alpha"],
        scores.joint & inside,
        scores.alpha,
    )
    result["RelativeL2"] = {}
    for sky, c in scores.comparisons.items():
        a = scores.production[sky]
        own = members & c["Complete"]
        both = own & a["Complete"]
        result["RelativeL2"][sky] = {
            "NearestComplete": {
                "Parents": int(np.sum(own)),
                NEAREST: relative_l2(c["FluxDifference"][own], c["FluxR"][own]),
            },
            "BothComplete": {
                "Parents": int(np.sum(both)),
                PRODUCTION: relative_l2(
                    a["FluxDifference"][both], a["FluxR"][both]
                ),
                NEAREST: relative_l2(
                    c["FluxDifference"][both], c["FluxR"][both]
                ),
            },
        }
    return result


def _entry(rule: Rule, metrics: Dict) -> Dict:
    """A compact summary of a parent selection for rankings."""
    entry = {
        "Rule": rule.label,
        "Spec": rule.to_json(),
        "Category": rule.category,
        "SelectedParents": metrics["SelectedParents"],
        "DetectedDisagreement": metrics["Disagreement"]["Detected"],
        "DisagreementRecall": metrics["Disagreement"]["Recall"],
        "SquaredAngleRecall": metrics["SquaredAngle"]["Recall"],
        "VisibilityFailureRecall": {
            t: c["Recall"] for t, c in metrics["VisibilityFailures"].items()
        },
    }
    if "FluxErrorMass" in metrics:
        entry["FluxErrorMassRecall"] = {
            sky: value["Recall"]
            for sky, value in metrics["FluxErrorMass"].items()
        }
        entry["FluxFailureRecall"] = {
            sky: {t: c["Recall"] for t, c in by_threshold.items()}
            for sky, by_threshold in metrics["FluxFailures"].items()
        }
    return entry


def budget_limit(budget: float, num_parents: int) -> int:
    """floor(budget N), exactly for decimal budgets."""
    return math.floor(Fraction(str(float(budget))) * int(num_parents))


def angular_gain(metrics: Dict) -> Optional[float]:
    """Detected weighted squared angle (B against the reference)."""
    return metrics["SquaredAngle"]["Detected"]


def photometric_gain(sky: str) -> Callable[[Dict], Optional[float]]:
    """Detected photometric error mass e_P of a sky (None without it)."""

    def gain(metrics: Dict) -> Optional[float]:
        return metrics.get("FluxErrorMass", {}).get(sky, {}).get("Detected")

    return gain


def budget_rankings(
    candidates: Dict[Rule, Dict],
    budgets,
    num_parents: int,
    other_gains: Optional[Dict[str, Callable]] = None,
) -> List[Dict]:
    """Per budget: the candidates selecting at most floor(f N) parents,
    ranked by detected disagreement weight (descending), selected parents,
    then rule name and threshold tuple; the overall and category winners.
    'other_gains' (name: function of the metrics) add the winners of other
    objectives under the same budget and tie rules ('WinnersByGain'), e.g.
    the angular and photometric errors, so a rule that wins on visibility
    but detects little angular error shows next to the one that does."""
    other_gains = dict(other_gains or {})
    result = []
    for budget in budgets:
        limit = budget_limit(budget, num_parents)
        eligible = sorted(
            (
                (rule, metrics)
                for rule, metrics in candidates.items()
                if metrics["SelectedParents"] <= limit
            ),
            key=lambda item: (
                -item[1]["Disagreement"]["Detected"],
                item[1]["SelectedParents"],
                item[0].sort_key,
            ),
        )
        winners = {}
        for rule, metrics in eligible:
            winners.setdefault(rule.category, (rule, metrics))
        by_gain = {}
        for name, gain in other_gains.items():
            ranked = sorted(
                (
                    (rule, metrics)
                    for rule, metrics in eligible
                    if gain(metrics) is not None
                ),
                key=lambda item, gain=gain: (
                    -gain(item[1]),
                    item[1]["SelectedParents"],
                    item[0].sort_key,
                ),
            )
            if ranked:
                by_gain[name] = ranked[0]
        result.append(
            {
                "Budget": float(budget),
                "MaxParents": limit,
                "Winner": _entry(*eligible[0]) if eligible else None,
                "Top": [_entry(*item) for item in eligible[:NUM_TOP]],
                "CategoryWinners": {
                    category: _entry(*winners[category])
                    for category in CATEGORIES
                    if category in winners
                },
                "WinnersByGain": {
                    name: {
                        **_entry(*item),
                        "Gain": other_gains[name](item[1]),
                    }
                    for name, item in by_gain.items()
                },
                "_Rules": (
                    [item[0] for item in eligible[:1]]
                    + [winners[c][0] for c in CATEGORIES if c in winners]
                    + [item[0] for item in by_gain.values()]
                ),
            }
        )
    return result


def nondominated(candidates: Dict[Rule, Dict], gain) -> List[Dict]:
    """The candidates no other beats with at most as many parents and at
    least as much gain (one representative per point, smallest rule key)."""
    ordered = sorted(
        (
            (rule, metrics)
            for rule, metrics in candidates.items()
            if gain(metrics) is not None
        ),
        key=lambda item: (
            item[1]["SelectedParents"],
            -gain(item[1]),
            item[0].sort_key,
        ),
    )
    front, best = [], -np.inf
    for rule, metrics in ordered:
        if gain(metrics) > best:
            front.append({**_entry(rule, metrics), "Gain": gain(metrics)})
            best = gain(metrics)
    return front


def incremental_gains(candidates: Dict[Rule, Dict]) -> List[Dict]:
    """What the visibility branch adds to the same residual rule and
    fraction: detected disagreement weight and extra parents."""
    result = []
    for rule, metrics in candidates.items():
        if rule.kind not in _COMBINED_RULES:
            continue
        partner = Rule("residual_max", thresholds=rule.thresholds[:1])
        partner = replace(partner, fraction=rule.fraction)
        if partner not in candidates:
            continue
        other = candidates[partner]
        result.append(
            {
                "Rule": rule.label,
                "ResidualRule": partner.label,
                "Gain": (
                    metrics["Disagreement"]["Detected"]
                    - other["Disagreement"]["Detected"]
                ),
                "ExtraParents": (
                    metrics["SelectedParents"] - other["SelectedParents"]
                ),
                "Detected": metrics["Disagreement"]["Detected"],
                "ResidualDetected": other["Disagreement"]["Detected"],
                "_Key": (rule.sort_key,),
            }
        )
    result.sort(key=lambda e: (-e["Gain"], e["ExtraParents"], e["_Key"]))
    for entry in result:
        entry.pop("_Key")
    return result


def _sample_key(index_rows: Optional[Dict], row: int):
    """[RayIndex, SampleId] of a row (None for -1 or without rows)."""
    if row < 0 or index_rows is None:
        return None
    return [int(index_rows["RayIndex"][row]), int(index_rows["SampleId"][row])]


def node_example(features, scores, p, q, index_rows=None) -> Dict:
    """A node with its exact owner and nearest-class keys and features."""
    nx = features.resolution[0]
    return {
        "RayIndex": int(features.parents[p]),
        "X": int(features.parents[p] % nx),
        "Y": int(features.parents[p] // nx),
        "Node": int(q),
        "Weight": float(features.lam[p, q]),
        "Owner": [
            int(features.owner_ray[p, q]),
            int(features.owner_sample[p, q]),
        ],
        "OwnerClass": SAMPLE_CLASSES[int(features.owner_class[p, q])],
        "NearestCaptured": _sample_key(
            index_rows, int(features.captured_row[p, q])
        ),
        "NearestEscaped": _sample_key(
            index_rows, int(features.escaped_row[p, q])
        ),
        "BeamOutcome": OUTCOMES[int(scores.beam_outcome[p, q])],
        "ReferenceOutcome": OUTCOMES[int(scores.ray_outcome[p, q])],
        **{
            name: float(getattr(features, key)[p, q])
            for name, key in (
                ("Rho", "rho"),
                ("D", "extent"),
                ("ResidualMax", "residual_max"),
                ("DCap", "d_cap"),
                ("DEsc", "d_esc"),
                ("Gap", "gap"),
                ("Eta", "eta"),
                ("DOpp", "d_opp"),
            )
        },
        "Alpha": float(scores.alpha[p, q]),
        "ConsistencyStatus": CONSISTENCY_STATUS[
            int(features.consistency_status[p, q])
        ],
        "ClassStatus": CLASS_STATUS[int(features.class_status[p, q])],
        "OppositeStatus": OPPOSITE_STATUS[int(features.opposite_status[p, q])],
    }


def selection_examples(
    rule: Rule,
    selected,
    mask,
    features,
    scores,
    members,
    config,
    index_rows=None,
) -> Dict:
    """Concrete false positives and negatives of a selection: parents (at
    the smallest disagreement failure level) and, for node rules, nodes."""
    members = np.asarray(members, dtype=bool)
    threshold = min(config.disagreement_failures)
    h = scores.h
    nx = features.resolution[0]
    evaluable = members & np.isfinite(h)
    with np.errstate(invalid="ignore"):
        failure = evaluable & (h > threshold)
    chosen = np.asarray(selected, dtype=bool) & members

    def parents(indices, key):
        indices = sorted(indices, key=key)[:NUM_EXAMPLES]
        return [
            {
                "RayIndex": int(features.parents[p]),
                "X": int(features.parents[p] % nx),
                "Y": int(features.parents[p] // nx),
                "H": float(h[p]),
            }
            for p in indices
        ]

    result = {
        "FailureLevel": threshold,
        "FalsePositiveParents": parents(
            np.nonzero(chosen & evaluable & ~failure)[0], lambda p: (h[p], p)
        ),
        "FalseNegativeParents": parents(
            np.nonzero(~chosen & failure)[0], lambda p: (-h[p], p)
        ),
    }
    if mask is not None:
        inside = members[:, np.newaxis] & scores.known
        lam = features.lam

        def nodes(selection):
            p, q = np.nonzero(selection)
            order = np.lexsort((q, p, -lam[p, q]))[:NUM_EXAMPLES]
            return [
                node_example(features, scores, p[i], q[i], index_rows)
                for i in order
            ]

        result["FalseNegativeNodes"] = nodes(inside & scores.y & ~mask)
        result["FalsePositiveNodes"] = nodes(inside & ~scores.y & mask)
    return result


# ---------------------------------------------------------------------------
# Study of one quadrature
# ---------------------------------------------------------------------------


@dataclass
class QuadratureCalibration:
    quadrature: Tuple[int, int]
    summary: Dict
    records: List[Dict]
    rule_metrics: List[Dict]
    parent_rows: List[Dict]
    node_data: Dict[str, np.ndarray]
    frozen_candidates: List[Rule]
    features: Features


def _cohorts(features: Features, cohort: Optional[Sequence[int]]) -> Dict:
    masked = features.masked
    if cohort is None:
        primary = ~masked
    else:
        cohort = np.asarray(sorted(set(int(p) for p in cohort)), dtype=np.int64)
        missing = np.setdiff1d(cohort, features.parents)
        if len(missing):
            raise ValueError(
                f"The fixed cohort has parents {missing.tolist()} the request"
                " doesn't select."
            )
        primary = np.isin(features.parents, cohort)
    return {PRIMARY: primary, MASKED: masked & ~primary}


def _cohort_record(features: Features, members) -> Dict:
    members = np.asarray(members, dtype=bool)
    codes = features.mask_code[members]
    nx, ny = features.resolution
    parents = features.parents[members]
    x, y = parents % nx, parents // nx
    return {
        "Parents": [int(p) for p in parents],
        "NumParents": int(np.sum(members)),
        "MaskedNow": int(np.sum(codes != 0)),
        "MaskReasons": {
            name: int(np.sum((codes >> bit) & 1))
            for bit, name in enumerate(MASK_REASONS)
        },
        "MirrorClasses": len(
            set(zip(x.tolist(), np.minimum(y, ny - 1 - y).tolist()))
        ),
    }


def _flat_record(prefix: Dict, rule: Rule, metrics: Dict, node: Dict) -> Dict:
    record = dict(prefix)
    record.update(
        Rule=rule.label,
        Category=rule.category,
        Kind=rule.kind,
        Scope=rule.scope,
        Thresholds=" ".join(_g(t) for t in rule.thresholds),
        Fraction="" if rule.fraction is None else _g(rule.fraction),
        SelectedParents=metrics["SelectedParents"],
        SelectedFraction=metrics["SelectedFraction"],
        FlaggedNodeWeight=metrics.get("FlaggedNodeWeight"),
        DetectedDisagreement=metrics["Disagreement"]["Detected"],
        TotalDisagreement=metrics["Disagreement"]["Total"],
        DisagreementRecall=metrics["Disagreement"]["Recall"],
        CapturedSkyRecall=metrics["BeamCapturedReferenceSky"]["Recall"],
        SkyCapturedRecall=metrics["BeamSkyReferenceCaptured"]["Recall"],
        SquaredAngleRecall=metrics["SquaredAngle"]["Recall"],
    )
    for t, c in metrics["VisibilityFailures"].items():
        record[f"H>{t} Recall"] = c["Recall"]
        record[f"H>{t} Precision"] = c["Precision"]
        record[f"H>{t} Missed"] = c["MissedFailures"]
    for sky, by_threshold in metrics.get("FluxFailures", {}).items():
        record[f"{sky} MassRecall"] = metrics["FluxErrorMass"][sky]["Recall"]
        for t, c in by_threshold.items():
            record[f"{sky} e>{t} Recall"] = c["Recall"]
            record[f"{sky} e>{t} Precision"] = c["Precision"]
    if node:
        record["NodeRecall"] = node["Visibility"]["Recall"]
        record["NodePrecision"] = node["Visibility"]["Precision"]
        if "BeamCapturedReferenceSky" in node:
            record["NodeCapturedSkyRecall"] = node["BeamCapturedReferenceSky"][
                "Recall"
            ]
            record["NodeSkyCapturedRecall"] = node["BeamSkyReferenceCaptured"][
                "Recall"
            ]
    return record


def calibrate_quadrature(
    request: ValidationRequest,
    quadrature_index: int,
    beam_set,
    lookup: ReferenceLookup,
    skies: Dict[str, Callable],
    index: FrameIndex,
    trusted: TrustedClasses,
    rules: Sequence[Rule],
    config: SweepConfig,
    cohort: Optional[Sequence[int]] = None,
    rank: bool = True,
    allow_partial: bool = False,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
) -> QuadratureCalibration:
    """Features, frozen decisions and scores of one requested quadrature."""
    quadrature = tuple(int(n) for n in request.quadratures[quadrature_index])
    name = f"{quadrature[0]}x{quadrature[1]}"
    table = _request_node_table(request, quadrature_index)
    image = render_production(beam_set, white_sky, quadrature)
    features, geometry = compute_features(
        image,
        index,
        trusted,
        request.parents,
        num_neighbors,
        neighbor_radius,
    )
    replay = production_replay_check(
        geometry, {"white": image}, {"white": white_sky}
    )
    failures = {
        sky: check
        for sky, check in replay.items()
        if not check["MaxRelDifference"] <= CONTROL_TOLERANCE
    }
    for key, check, field_name in (
        ("owners", "ProductionOwnerCheck", "Mismatches"),
        ("distance", "DistanceInvariant", "Violations"),
    ):
        if geometry.checks[check][field_name] != 0:
            failures[key] = geometry.checks[check]
    if failures:
        raise ValueError(
            f"The production control failed at quadrature {name}: {failures}."
            " The calibration isn't interpreted."
        )
    members = _cohorts(features, cohort)
    node_totals = weight_totals(
        int(np.sum(members[PRIMARY])),
        features.lam[members[PRIMARY]],
        features.owner_row[members[PRIMARY]],
    )
    # Frozen before any reference is read
    masks, selected, decision_digest = decide(rules, features)

    launches = table[:, :, [0, 3, 4]].reshape(-1, 3)
    found, results = lookup.get(launches)
    if not np.all(found) and not allow_partial:
        raise ValueError(
            f"{int(np.sum(~found))} of {len(found)} node launches of quadrature"
            f" {name} have no reference result. Give the complete reference"
            " results, or report the missing weight with '--allow-partial'."
            " Nothing is traced."
        )
    shape = features.lam.shape
    ray_direction = results["SkyDirection"].reshape(shape + (3,))
    scores = {
        variant: variant_scores(
            features,
            geometry,
            variant,
            reference_outcomes(
                results, found, conservative=variant == CONSERVATIVE
            ).reshape(shape),
            ray_direction,
            found.reshape(shape),
            skies,
        )
        for variant in VARIANTS
    }

    records, rule_metrics, frozen_candidates = [], [], []
    kept = {}
    cohort_summaries = {}
    # The primary, conservative, raw combination comes first: it ranks the
    # candidates whose metrics the other combinations keep
    for cohort_name, cohort_members in members.items():
        cohort_summary = {"Cohort": _cohort_record(features, cohort_members)}
        omegas = {
            RAW: cohort_members.astype(float),
            MIRROR: mirror_weights(
                features.parents, cohort_members, features.resolution
            ),
        }
        for variant in VARIANTS:
            s = scores[variant]
            variant_summary = {
                "Coverage": coverage(features, s, cohort_members),
                "Replication": replication(features, s, cohort_members),
            }
            if cohort_name == PRIMARY and variant == CONSERVATIVE:
                variant_summary["Distributions"] = distribution_tables(
                    features, s, cohort_members
                )
            for weighting, omega in omegas.items():
                detailed = (
                    cohort_name == PRIMARY
                    and variant == CONSERVATIVE
                    and weighting == RAW
                )
                sums = parent_sums(features, s, omega)
                node_metrics = {
                    base: node_rule_metrics(
                        mask,
                        features,
                        s,
                        cohort_members,
                        omega,
                        config,
                        full=detailed,
                    )
                    for base, mask in masks.items()
                }
                metrics = {
                    rule: parent_metrics(
                        selected[rule],
                        masks.get(rule.base) if rule.level == "node" else None,
                        features,
                        s,
                        sums,
                        cohort_members,
                        config,
                        full=cohort_name == PRIMARY,
                        worst=3 if detailed else 0,
                    )
                    for rule in rules
                }
                prefix = {
                    "Quadrature": name,
                    "Cohort": cohort_name,
                    "Variant": variant,
                    "Weighting": weighting,
                }
                for rule in rules:
                    node = (
                        node_metrics[rule.base] if rule.level == "node" else {}
                    )
                    records.append(
                        _flat_record(prefix, rule, metrics[rule], node)
                    )
                if detailed:
                    for rule in rules:
                        rule_metrics.append(
                            {
                                "Quadrature": name,
                                "Rule": rule.label,
                                "Spec": rule.to_json(),
                                "Category": rule.category,
                                "Parent": metrics[rule],
                                "Node": (
                                    node_metrics[rule.base]
                                    if rule.level == "node"
                                    else None
                                ),
                            }
                        )
                if cohort_name == PRIMARY and weighting == RAW:
                    selections = _selection_summary(
                        rules,
                        metrics,
                        rank,
                        config,
                        cohort_members,
                        features,
                        s,
                        masks,
                        selected,
                        detailed,
                        index.rows,
                    )
                    if rank:
                        chosen = [
                            rule
                            for entry in selections["Budgets"]
                            for rule in entry.pop("_Rules")
                        ]
                        if detailed:
                            frozen_candidates = chosen
                    variant_summary["Selections"] = selections
                interest = set(BASELINE_RULES) | set(
                    frozen_candidates if rank else rules
                )
                kept[(cohort_name, variant, weighting)] = {
                    rule: metrics[rule] for rule in interest if rule in metrics
                }
            cohort_summary[variant] = variant_summary
        cohort_summaries[cohort_name] = cohort_summary
    # The selections of interest (the primary budget winners, or the frozen
    # rules, and the baselines) in every cohort, variant and weighting
    for (cohort_name, variant, weighting), metrics in kept.items():
        entries = cohort_summaries[cohort_name][variant].setdefault(
            "CandidateMetrics", {}
        )
        entries[weighting] = {
            rule.label: _entry(rule, metrics[rule])
            for rule in sorted(metrics, key=lambda rule: rule.sort_key)
        }

    summary = {
        "Quadrature": list(quadrature),
        "Checks": {
            **geometry.checks,
            "ProductionReplayCheck": replay,
            "GeometryDigest": geometry.digest,
            "FeatureDigest": features.digest,
            "DecisionDigest": decision_digest,
            "ReferenceLaunches": {
                "Nodes": int(len(found)),
                "Found": int(np.sum(found)),
            },
            "PrimaryNodeTotals": node_totals,
        },
        "Cohorts": cohort_summaries,
    }
    parent_rows = _parent_rows(
        features, scores, members, selected, frozen_candidates, rules, rank
    )
    node_data = _node_data(features, scores)
    return QuadratureCalibration(
        quadrature=quadrature,
        summary=summary,
        records=records,
        rule_metrics=rule_metrics,
        parent_rows=parent_rows,
        node_data=node_data,
        frozen_candidates=frozen_candidates,
        features=features,
    )


def _selection_summary(
    rules,
    metrics,
    rank,
    config,
    members,
    features,
    scores,
    masks,
    selected,
    detailed,
    index_rows=None,
) -> Dict:
    num_parents = int(np.sum(members))
    result = {"PrimaryParents": num_parents}

    def examples(rule):
        return selection_examples(
            rule,
            selected[rule],
            masks.get(rule.base) if rule.level == "node" else None,
            features,
            scores,
            members,
            config,
            index_rows,
        )

    if not rank:
        result["Frozen"] = [_entry(rule, metrics[rule]) for rule in rules]
        # Which frozen rules fit each budget of this cohort (no reselection)
        result["FrozenBudgets"] = [
            {
                "Budget": float(budget),
                "MaxParents": budget_limit(budget, num_parents),
                "Within": [
                    rule.label
                    for rule in rules
                    if metrics[rule]["SelectedParents"]
                    <= budget_limit(budget, num_parents)
                ],
            }
            for budget in config.budgets
        ]
        if detailed:
            result["Examples"] = {rule.label: examples(rule) for rule in rules}
        return result
    gains = {"Angular": angular_gain}
    for sky in scores.flux_error:
        gains[f"Photometric[{sky}]"] = photometric_gain(sky)
    budgets = budget_rankings(metrics, config.budgets, num_parents, gains)
    result["Budgets"] = budgets
    if not detailed:
        return result
    result["NondominatedAngular"] = nondominated(metrics, angular_gain)
    result["NondominatedPhotometric"] = {
        sky: nondominated(metrics, photometric_gain(sky))
        for sky in scores.flux_error
    }
    result["NondominatedVisibility"] = nondominated(
        metrics, lambda m: m["Disagreement"]["Detected"]
    )
    gains = incremental_gains(metrics)
    result["IncrementalGain"] = {
        "Top": gains[:10],
        "Combined": len(gains),
        "Positive": int(sum(1 for g in gains if g["Gain"] > 0.0)),
    }
    result["Examples"] = {}
    for entry in budgets:
        for rule in entry["_Rules"]:
            if rule.label not in result["Examples"]:
                result["Examples"][rule.label] = examples(rule)
    return result


def _parent_rows(
    features, scores, members, selected, frozen_candidates, rules, rank
):
    nx = features.resolution[0]
    interest = frozen_candidates if rank else list(rules)
    rows = []
    for p, parent in enumerate(features.parents):
        lam = features.lam[p]
        defined = np.isfinite(features.residual_max[p])
        captured = features.owner_class[p] == _CAPTURED_CLASS

        def extreme(values, function):
            values = np.asarray(values, dtype=float)
            values = values[np.isfinite(values)]
            return float(function(values)) if len(values) else None

        row = {
            "RayIndex": int(parent),
            "X": int(parent % nx),
            "Y": int(parent // nx),
            "Cohort": next(
                (name for name, m in members.items() if m[p]), "excluded"
            ),
            "Masked": bool(features.masked[p]),
            "Masks": mask_names(int(features.mask_code[p])),
            "ShadowEdgeRequest": bool(features.shadow_edge[p]),
            "Target": {
                "FootprintDifferenceMax": (
                    float(features.footprint_max[p])
                    if np.isfinite(features.footprint_max[p])
                    else None
                ),
                "ParityChange": bool(features.parity_change[p]),
            },
            "Nodes": {
                "MaxResidual": extreme(features.residual_max[p], np.max),
                "UndefinedResidualWeight": float(np.sum(lam[~defined])),
                "CapturedOwnerWeight": float(np.sum(lam[captured])),
                "MaxRho": extreme(features.rho[p], np.max),
                "MaxD": extreme(features.extent[p], np.max),
                "MinDOpp": extreme(features.d_opp[p], np.min),
                "MinGap": extreme(features.gap[p], np.min),
                "MinEta": extreme(features.eta[p], np.min),
                "DistinctOwners": int(len(np.unique(features.owner_row[p]))),
            },
            "SelectedBy": [
                rule.label for rule in interest if selected[rule][p]
            ],
        }
        for variant, s in scores.items():
            row[variant] = {
                "VisibilityComplete": bool(s.visibility_complete[p]),
                "H": float(s.h[p]) if np.isfinite(s.h[p]) else None,
                "BeamCapturedReferenceSky": float(
                    np.sum(lam[s.beam_captured_reference_sky[p]])
                ),
                "BeamSkyReferenceCaptured": float(
                    np.sum(lam[s.beam_sky_reference_captured[p]])
                ),
                "UnknownWeight": float(np.sum(lam[~s.known[p]])),
                "FluxError": {
                    sky: float(errors[p]) if np.isfinite(errors[p]) else None
                    for sky, errors in s.flux_error.items()
                },
            }
        rows.append(row)
    return rows


def _node_data(features: Features, scores) -> Dict[str, np.ndarray]:
    num_parents, num_nodes = features.lam.shape
    data = {
        "RayIndex": np.repeat(features.parents, num_nodes),
        "Node": np.tile(np.arange(num_nodes), num_parents),
        "Lambda": features.lam.reshape(-1),
    }
    for name in _NODE_FEATURES:
        data[f"Features/{name}"] = np.asarray(getattr(features, name)).reshape(
            -1
        )
    for name in _PARENT_FEATURES:
        data[f"ParentFeatures/{name}"] = np.asarray(getattr(features, name))
    for variant, s in scores.items():
        for name in (
            "beam_outcome",
            "ray_outcome",
            "known",
            "y",
            "uncertain",
            "joint",
            "alpha",
        ):
            data[f"{variant}/{name}"] = np.asarray(getattr(s, name)).reshape(-1)
    return data


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------


def frozen_content(rules: Sequence[Rule], context: Dict) -> Dict:
    """The frozen-rule file: the rules, the selection context and the
    digest of the canonical rule list."""
    specs = [rule.to_json() for rule in sorted(set(rules), key=_rule_key)]
    canonical = json.dumps(specs, sort_keys=True)
    return {
        "Schema": FROZEN_SCHEMA,
        "Version": FROZEN_VERSION,
        "Rules": specs,
        "Context": context,
        "Digest": hashlib.sha256(canonical.encode()).hexdigest(),
    }


def _rule_key(rule: Rule):
    return rule.sort_key


def read_frozen(path: str) -> Tuple[List[Rule], Dict]:
    """The rules of a frozen-rule file (checked against its digest)."""
    with open(path) as open_file:
        content = json.load(open_file)
    if content.get("Schema") != FROZEN_SCHEMA:
        raise ValueError(f"'{path}' isn't a frozen calibration rule file.")
    rules = [Rule.from_json(spec) for spec in content["Rules"]]
    check = frozen_content(rules, content.get("Context", {}))
    if check["Digest"] != content.get("Digest"):
        raise ValueError(
            f"The frozen rules of '{path}' don't match the digest."
        )
    return rules, content


def read_cohort(
    path: str,
    group: str = PRIMARY,
    quadrature: Optional[Tuple[int, int]] = None,
) -> List[int]:
    """The parents of a cohort of an earlier calibration summary: of the
    given quadrature, or the cohort all its quadratures share (the masks,
    and so the default cohorts, can differ between quadratures)."""
    with open(path) as open_file:
        content = json.load(open_file)
    if content.get("Schema") != STUDY_SCHEMA:
        raise ValueError(f"'{path}' isn't a calibration summary.")
    cohorts = {
        name: [int(p) for p in entry["Cohorts"][group]["Cohort"]["Parents"]]
        for name, entry in content["Quadratures"].items()
    }
    if not cohorts:
        raise ValueError(f"'{path}' has no quadratures.")
    if quadrature is not None:
        name = f"{int(quadrature[0])}x{int(quadrature[1])}"
        if name not in cohorts:
            raise ValueError(
                f"'{path}' has no quadrature {name} (it has {list(cohorts)})."
            )
        return cohorts[name]
    distinct = {tuple(parents) for parents in cohorts.values()}
    if len(distinct) > 1:
        raise ValueError(
            f"The {group} cohorts of '{path}' differ between the quadratures"
            f" {list(cohorts)}: choose one with '--cohort-quadrature'."
        )
    return next(iter(cohorts.values()))


def calibrate(
    request: ValidationRequest,
    beam_set,
    lookup: ReferenceLookup,
    skies: Dict[str, Callable],
    quadrature_indices: Optional[Sequence[int]] = None,
    config: SweepConfig = SweepConfig(),
    frozen: Optional[Sequence[Rule]] = None,
    frozen_source: Optional[Dict] = None,
    cohort: Optional[Sequence[int]] = None,
    cohort_source: Optional[str] = None,
    freeze_quadrature: Optional[Tuple[int, int]] = None,
    allow_partial: bool = False,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
):
    """Run the calibration for the requested quadratures (zero
    integrations). Returns (summary, studies, frozen file content or None).
    With 'frozen' only those rules and the baselines are evaluated (no
    ranking); 'freeze_quadrature' freezes the conservative raw budget and
    category winners of that quadrature."""
    wall_start = time.perf_counter()
    cpu_start = time.process_time()
    if frozen is not None and freeze_quadrature is not None:
        raise ValueError("Give either frozen rules or a quadrature to freeze.")
    skies = dict(skies)
    if not skies:
        raise ValueError("Give at least one sky.")
    check_beams_for_request(request, beam_set)
    if quadrature_indices is None:
        quadrature_indices = list(range(len(request.quadratures)))
    requested = [tuple(int(n) for n in q) for q in request.quadratures]
    if freeze_quadrature is not None and tuple(freeze_quadrature) not in [
        requested[i] for i in quadrature_indices
    ]:
        raise ValueError(
            f"The quadrature to freeze {tuple(freeze_quadrature)} isn't"
            " analyzed."
        )
    first = render_production(
        beam_set, white_sky, requested[quadrature_indices[0]]
    )
    index = frame_index(first)
    trusted = trusted_classes(index, beam_set.arrays)
    rank = frozen is None
    rules = (
        parent_selections(sweep_rules(config), config)
        if rank
        else sorted(
            set(frozen) | set(BASELINE_RULES), key=lambda rule: rule.sort_key
        )
    )
    studies = [
        calibrate_quadrature(
            request,
            i,
            beam_set,
            lookup,
            skies,
            index,
            trusted,
            rules,
            config,
            cohort=cohort,
            rank=rank,
            allow_partial=allow_partial,
            num_neighbors=num_neighbors,
            neighbor_radius=neighbor_radius,
        )
        for i in quadrature_indices
    ]
    frozen_file = None
    if freeze_quadrature is not None:
        study = next(
            s for s in studies if s.quadrature == tuple(freeze_quadrature)
        )
        partners = [
            replace(
                Rule("residual_max", thresholds=rule.thresholds[:1]),
                fraction=rule.fraction,
            )
            for rule in study.frozen_candidates
            if rule.kind in _COMBINED_RULES
        ]
        frozen_file = frozen_content(
            list(study.frozen_candidates) + partners,
            {
                "RequestDigest": request.request_digest,
                "Quadrature": list(study.quadrature),
                "Variant": CONSERVATIVE,
                "Weighting": RAW,
                "Cohort": PRIMARY,
                "CohortSource": cohort_source,
                "FeatureDigest": study.features.digest,
                "Selection": (
                    "Budget winners (overall and per category) by detected"
                    " disagreement weight, and the budget winners by detected"
                    " squared angle and by photometric error mass of each"
                    " sky, each then fewer parents, then rule name and"
                    " thresholds; and the residual-only partners of combined"
                    " winners"
                ),
                "Config": config.to_json(),
            },
        )
    nx, ny = request.resolution
    criteria = request.selection.get("Criteria", [])
    summary = {
        "Schema": STUDY_SCHEMA,
        "Version": STUDY_VERSION,
        "Mode": "score",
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
        "TrustedClasses": trusted.summary(),
        "Settings": _settings(
            config,
            skies,
            beam_set,
            index,
            request.filter_radius,
            num_neighbors,
            neighbor_radius,
            allow_partial,
        ),
        "CohortSource": cohort_source or "unmasked targets of this run",
        "Frozen": (
            None
            if frozen is None
            else {
                "Source": frozen_source,
                "Rules": [rule.label for rule in frozen],
            }
        ),
        "Quadratures": {
            f"{s.quadrature[0]}x{s.quadrature[1]}": s.summary for s in studies
        },
        "Integrations": 0,
        "Timing": {
            "WallSeconds": time.perf_counter() - wall_start,
            "CPUSeconds": time.process_time() - cpu_start,
            "PeakMemory": _peak_memory(),
        },
        "Notes": NOTES,
    }
    return _jsonable(summary), studies, frozen_file


NOTES = [
    (
        "Detection only: a selected parent isn't proof that its errors would"
        " be corrected; repair needs a later experiment."
    ),
    (
        "Features and decisions are computed from the beams and digested"
        " ('FeatureDigest', 'DecisionDigest') before the reference rays are"
        " read; references are matched by the original requested launch."
    ),
    (
        "Pilot thresholds are hypotheses. The cohorts were inspected before"
        " and overlap, so they can't validate a cutoff; freeze selections on"
        " the primary run before secondary comparisons."
    ),
    (
        "Recall denominators keep every node of the cohort, including nodes"
        " where a feature is undefined; unknown and uncertain visibility are"
        " neither errors nor agreements."
    ),
    (
        "Conditional rates (per bin) and shares of all error are different"
        " quantities."
    ),
    (
        "Mirror weighting divides each parent's weight by its mirror class"
        " size (x, min(y, N_y - 1 - y)); mirrored parents aren't independent."
    ),
]


def _settings(
    config,
    skies,
    beam_set,
    index,
    filter_radius,
    num_neighbors,
    neighbor_radius,
    allow_partial,
) -> Dict:
    return {
        "Sweep": config.to_json(),
        "Skies": list(skies),
        "RadianceScale": RADIANCE_SCALE,
        "NumNeighbors": int(num_neighbors),
        "NeighborRadius": float(neighbor_radius),
        "FilterRadius": float(filter_radius),
        "Projection": beam_set.metadata.get("Projection"),
        "PeriodicHorizontally": index.wrap,
        "AllowPartial": bool(allow_partial),
        "CandidateTolerance": CANDIDATE_TOLERANCE,
        "TieRules": (
            "B and nearest classes: smallest exact |delta|^2, then the target"
            " parent, the smaller RayIndex and SampleId"
        ),
        "Comparisons": (
            "Residuals, D, rho, footprint: '>'; d_opp, gap, eta: '<='; parent"
            " selection m[P] > t; failures h > t and e > t (strict)"
        ),
        "Bins": {
            "Distance": list(DISTANCE_BINS),
            "Eta": list(ETA_BINS),
            "Rho": list(RHO_BINS),
            "Extent": list(EXTENT_BINS),
            "Residual": list(RESIDUAL_BINS),
        },
    }


# ---------------------------------------------------------------------------
# Full-frame geometry (no reference)
# ---------------------------------------------------------------------------


def calibrate_frame(
    beam_set,
    quadrature: Tuple[int, int],
    config: SweepConfig = SweepConfig(),
    frozen: Optional[Sequence[Rule]] = None,
    batch_size: int = DEFAULT_BATCH_SIZE,
    num_neighbors: int = DEFAULT_NUM_NEIGHBORS,
    neighbor_radius: float = DEFAULT_NEIGHBOR_RADIUS,
) -> Dict:
    """Workload proxies of every rule over all parents of the frame, in
    batches of parents: selected parent fraction, flagged node weight and
    distinct owners. No reference: no error or launch-count claims."""
    wall_start = time.perf_counter()
    cpu_start = time.process_time()
    if int(batch_size) < 1:
        raise ValueError("The batch size must be positive.")
    quadrature = tuple(int(n) for n in quadrature)
    image = render_production(beam_set, white_sky, quadrature)
    index = frame_index(image)
    trusted = trusted_classes(index, beam_set.arrays)
    rules = (
        parent_selections(sweep_rules(config), config)
        if frozen is None
        else sorted(
            set(frozen) | set(BASELINE_RULES), key=lambda rule: rule.sort_key
        )
    )
    bases = sorted(
        {rule.base for rule in rules if rule.level == "node"},
        key=lambda rule: rule.sort_key,
    )
    nx, ny = index.resolution
    num_rows = len(index.rows["RayIndex"])
    num_bins = len(RESIDUAL_BINS) - 1
    bin_nodes = np.zeros(num_bins + 1, dtype=np.int64)
    bin_weights = [[] for _ in range(num_bins + 1)]
    owner_code = np.full(num_rows, -1, dtype=np.int64)
    owner_seen = np.zeros(num_rows, dtype=bool)
    weight_parts = []
    num_nodes = 0
    unmasked_parents = masked_parents = 0
    status_weights = {
        "ConsistencyStatus": np.zeros(len(CONSISTENCY_STATUS)),
        "ClassStatus": np.zeros(len(CLASS_STATUS)),
        "OppositeStatus": np.zeros(len(OPPOSITE_STATUS)),
    }
    status_names = {
        "ConsistencyStatus": CONSISTENCY_STATUS,
        "ClassStatus": CLASS_STATUS,
        "OppositeStatus": OPPOSITE_STATUS,
    }
    flagged = {base: 0.0 for base in bases}
    flagged_nodes = {base: 0 for base in bases}
    flagged_owners = {base: np.zeros(num_rows, dtype=bool) for base in bases}
    chosen = {rule: 0 for rule in rules}
    chosen_masked = {rule: 0 for rule in rules}
    records = hashlib.sha256()
    weights = None
    parents = np.arange(nx * ny, dtype=np.int64)
    # Frame-wide target footprints, once (bounded by the pixel count)
    footprints = parent_footprints(image, parents)
    for start in range(0, len(parents), int(batch_size)):
        batch = parents[start : start + int(batch_size)]
        features, _ = compute_features(
            image,
            index,
            trusted,
            batch,
            num_neighbors,
            neighbor_radius,
            footprints=footprints,
        )
        # Parents in RayIndex order: independent of the batch size
        records.update(feature_records(features).tobytes())
        weights = features.weights
        unmasked = ~features.masked
        unmasked_parents += int(np.sum(unmasked))
        masked_parents += int(np.sum(~unmasked))
        inside = np.broadcast_to(unmasked[:, np.newaxis], features.lam.shape)
        lam = features.lam[inside]
        owners = features.owner_row[inside]
        num_nodes += len(lam)
        weight_parts.append(math.fsum(lam))
        owner_seen[owners] = True
        codes = bin_codes(features.residual_max[inside], RESIDUAL_BINS)
        for code in range(num_bins + 1):
            mine = codes == code
            bin_nodes[code] += int(np.sum(mine))
            bin_weights[code].append(math.fsum(lam[mine]))
        previous = owner_code[owners]
        if np.any((previous >= 0) & (previous != codes)):
            raise ValueError("An owner has residuals in several bins.")
        owner_code[owners] = codes
        for key, values in (
            ("ConsistencyStatus", features.consistency_status),
            ("ClassStatus", features.class_status),
            ("OppositeStatus", features.opposite_status),
        ):
            status_weights[key] += np.bincount(
                values[inside],
                weights=lam,
                minlength=len(status_names[key]),
            )
        masks = {base: node_mask(base, features) for base in bases}
        for base, mask in masks.items():
            fired = mask[inside]
            flagged[base] += float(np.sum(lam[fired]))
            flagged_nodes[base] += int(np.sum(fired))
            flagged_owners[base][owners[fired]] = True
        for rule in rules:
            selection = parent_selection(rule, features, masks)
            chosen[rule] += int(np.sum(selection & unmasked))
            chosen_masked[rule] += int(np.sum(selection & ~unmasked))
    total = math.fsum(weight_parts)
    if not abs(total - unmasked_parents) <= CLOSURE_TOLERANCE * max(
        1.0, float(unmasked_parents)
    ):
        raise ValueError(
            f"The normalized weights of {unmasked_parents} parents add up to"
            f" {total!r}."
        )
    bins = []
    for code, (low, high) in enumerate(
        list(zip(RESIDUAL_BINS[:-1], RESIDUAL_BINS[1:])) + [(None, None)]
    ):
        bins.append(
            {
                "Low": low,
                "High": high,
                "Nodes": int(bin_nodes[code]),
                "Owners": int(np.sum(owner_seen & (owner_code == code))),
                "WeightFractionSum": math.fsum(bin_weights[code]),
            }
        )
    closure = check_bin_closure(bins, num_nodes, total, "residual")
    owners_total = int(np.sum(owner_seen))
    if sum(entry["Owners"] for entry in bins) != owners_total:
        raise ValueError("An owner is in several residual bins.")
    with np.errstate(invalid="ignore"):
        above = math.fsum(
            entry["WeightFractionSum"]
            for entry in bins
            if entry["Low"] is not None and entry["Low"] >= 0.1
        )
    rule_entries = []
    for rule in rules:
        entry = {
            "Rule": rule.label,
            "Spec": rule.to_json(),
            "Category": rule.category,
            "SelectedParents": chosen[rule],
            "SelectedFraction": _ratio(chosen[rule], unmasked_parents),
            "SelectedMaskedParents": chosen_masked[rule],
        }
        if rule.level == "node":
            base = rule.base
            entry.update(
                FlaggedNodeWeight=flagged[base],
                FlaggedNodeWeightFraction=_ratio(flagged[base], total),
                FlaggedNodes=flagged_nodes[base],
                DistinctOwners=int(np.sum(flagged_owners[base])),
            )
        rule_entries.append(entry)
    summary = {
        "Schema": STUDY_SCHEMA,
        "Version": STUDY_VERSION,
        "Mode": "frame",
        "Quadrature": list(quadrature),
        "AnalysisBeams": beam_provenance(beam_set),
        "TrustedClasses": trusted.summary(),
        "Settings": _settings(
            config,
            {},
            beam_set,
            index,
            image.quadrature[2],
            num_neighbors,
            neighbor_radius,
            False,
        ),
        "BatchSize": int(batch_size),
        "Frozen": None if frozen is None else [r.label for r in frozen],
        "Parents": int(nx * ny),
        "UnmaskedParents": unmasked_parents,
        "MaskedParents": masked_parents,
        "Nodes": num_nodes,
        "Owners": owners_total,
        "WeightFractionSum": total,
        "ClosureError": abs(total - unmasked_parents),
        "BinClosureError": closure,
        "UnmaskedNodeWeightByResidualMax": bins,
        "Audit": {
            "WeightAboveOneTenthRad": above,
            "UndefinedResidualWeight": bins[-1]["WeightFractionSum"],
        },
        "StatusWeights": {
            key: {
                name: float(value)
                for name, value in zip(status_names[key], values)
            }
            for key, values in status_weights.items()
        },
        "Rules": rule_entries,
        "FeatureDigest": _frame_digest(
            quadrature,
            index.resolution,
            weights,
            num_neighbors,
            neighbor_radius,
            records.hexdigest(),
        ),
        "FeatureDigestScheme": (
            "sha256 of the settings and of the canonical per-parent feature"
            " records ('feature_records') in RayIndex order; independent of"
            " the batch size"
        ),
        "Integrations": 0,
        "Timing": {
            "WallSeconds": time.perf_counter() - wall_start,
            "CPUSeconds": time.process_time() - cpu_start,
            "PeakMemory": _peak_memory(),
        },
        "Notes": [
            "Geometry only: selected parents, flagged node weight and"
            " distinct owners are workload proxies over the unmasked"
            " parents. They aren't launch counts or accuracy estimates."
        ],
    }
    return _jsonable(summary)


def _frame_digest(
    quadrature, resolution, weights, num_neighbors, neighbor_radius, records
) -> str:
    header = {
        "Quadrature": [int(n) for n in quadrature],
        "Resolution": [int(n) for n in resolution],
        "Weights": np.asarray(weights, dtype="<f8").tobytes().hex(),
        "NumNeighbors": int(num_neighbors),
        "NeighborRadius": float(neighbor_radius).hex(),
        "Fields": ["parents", *_PARENT_FEATURES, "lam", *_NODE_FEATURES],
        "Records": records,
    }
    content = (
        b"BeamCalibrationFrame v2\n"
        + json.dumps(header, sort_keys=True).encode()
    )
    return hashlib.sha256(content).hexdigest()


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------


def _refuse_existing(paths: Sequence[str]):
    """Refuse existing outputs, then create their (fresh) directories."""
    for path in paths:
        if os.path.exists(path):
            raise ValueError(
                f"The file '{path}' already exists. Choose a fresh output"
                " prefix."
            )
    for path in paths:
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)


def _write_csv(path: str, records: Sequence[Dict]):
    first = [
        "Quadrature",
        "Cohort",
        "Variant",
        "Weighting",
        "Rule",
        "Category",
        "Kind",
        "Scope",
        "Thresholds",
        "Fraction",
    ]
    keys = []
    for record in records:
        for key in record:
            if key not in keys and key not in first:
                keys.append(key)
    header = [key for key in first if any(key in r for r in records)] + keys
    with open(path, "x", newline="") as open_file:
        writer = csv.DictWriter(open_file, fieldnames=header)
        writer.writeheader()
        for record in records:
            writer.writerow(
                {
                    key: "" if record.get(key) is None else record.get(key)
                    for key in header
                }
            )


def summary_table(summary: Dict) -> List[str]:
    """Lines of a short ranked comparison."""
    lines = [
        (
            "Beam refinement calibration (detection only; B = nearest saved"
            " launch)"
        ),
        "Pilot thresholds; conservative outcomes; raw weighting unless noted.",
    ]
    if summary.get("Mode") == "frame":
        lines.append(
            f"Frame {summary['Quadrature']}: {summary['UnmaskedParents']}"
            f" unmasked parents, {summary['Nodes']} nodes, weight"
            f" {summary['WeightFractionSum']:.8f}; above 0.1 rad"
            f" {summary['Audit']['WeightAboveOneTenthRad']:.5f}, undefined"
            f" {summary['Audit']['UndefinedResidualWeight']:.5f}"
        )
        entries = sorted(
            summary["Rules"],
            key=lambda e: (e["SelectedFraction"] or 0.0, e["Rule"]),
        )
        for entry in entries[:: max(1, len(entries) // 40)]:
            lines.append(
                f"  {entry['Rule']:<48} parents"
                f" {entry['SelectedFraction'] or 0.0:8.4f} owners"
                f" {entry.get('DistinctOwners', '-')}"
            )
        return lines

    def number(value, digits=4):
        return "-" if value is None else f"{value:.{digits}g}"

    for name, quadrature in summary["Quadratures"].items():
        lines.append("")
        lines.append(f"Quadrature {name}")
        primary = quadrature["Cohorts"][PRIMARY]
        for variant in VARIANTS:
            rep = primary[variant]["Replication"]
            above = rep["ResidualAboveOneRad"]
            captured = rep["CapturedOwners"]
            defined_share = above["ShareOfDefinedResidualDisagreement"]
            lines.append(
                f"  {variant}: {rep['Parents']} parents, disagreement"
                f" {number(rep['TotalDisagreementWeight'], 6)} (mean"
                f" {number(rep['MeanDisagreement'])})"
            )
            lines.append(
                f"    residual > 1 rad {number(above['Disagreement'], 6)}"
                f" ({number(defined_share)} of defined,"
                f" {number(above['ShareOfAllDisagreement'])} of all, rate"
                f" {number(above['ConditionalRate'])}); captured owners"
                f" {number(captured['Disagreement'], 6)} (share"
                f" {number(captured['ShareOfAllDisagreement'])}, rate"
                f" {number(captured['ConditionalRate'])})"
            )
            lines.append(
                "    relative L2 (B complete): "
                + ", ".join(
                    f"{sky} {number(v['NearestComplete'][NEAREST])}"
                    for sky, v in rep["RelativeL2"].items()
                )
            )
        selections = primary[CONSERVATIVE]["Selections"]
        inclusive = primary[INCLUSIVE]["Selections"]
        if "Frozen" not in selections:
            for entry, other in zip(
                selections["Budgets"], inclusive.get("Budgets", [])
            ):
                winner = entry["Winner"]
                lines.append(
                    f"  Budget {entry['Budget']:.0%} (<= {entry['MaxParents']}"
                    f" parents): {winner['Rule']} with"
                    f" {winner['SelectedParents']:.0f} parents, disagreement"
                    f" recall {number(winner['DisagreementRecall'])}, h"
                    f" recall {winner['VisibilityFailureRecall']}; inclusive"
                    f" winner {other['Winner']['Rule']}"
                )
                for category, item in entry["CategoryWinners"].items():
                    lines.append(
                        f"    {category:<10} {item['Rule']:<48}"
                        f" {item['SelectedParents']:4.0f} parents, recall"
                        f" {number(item['DisagreementRecall'])}, angle"
                        f" {number(item['SquaredAngleRecall'])}"
                    )
                for name, item in entry.get("WinnersByGain", {}).items():
                    lines.append(
                        f"    best {name:<18} {item['Rule']:<40}"
                        f" {item['SelectedParents']:4.0f} parents, recall"
                        f" {number(item['DisagreementRecall'])}, angle"
                        f" {number(item['SquaredAngleRecall'])}"
                    )
            gains = selections.get("IncrementalGain", {}).get("Top", [])
            for gain in gains[:3]:
                lines.append(
                    f"  Visibility branch: {gain['Rule']} adds"
                    f" {number(gain['Gain'])} over {gain['ResidualRule']}"
                    f" with {gain['ExtraParents']:+.0f} parents"
                )
        else:
            mirror = primary[CONSERVATIVE]["CandidateMetrics"][MIRROR]
            other = primary[INCLUSIVE]["CandidateMetrics"][RAW]
            for entry in selections["Frozen"]:
                lines.append(
                    f"  Frozen {entry['Rule']:<48}"
                    f" {entry['SelectedParents']:4.0f} parents, recall"
                    f" {number(entry['DisagreementRecall'])} (mirror"
                    f" {number(mirror[entry['Rule']]['DisagreementRecall'])},"
                    " inclusive"
                    f" {number(other[entry['Rule']]['DisagreementRecall'])}),"
                    f" h recall {entry['VisibilityFailureRecall']}"
                )
    return lines


def write_calibration(
    output_prefix: str,
    summary: Dict,
    studies: Sequence[QuadratureCalibration],
    frozen_file: Optional[Dict] = None,
    write_nodes: bool = False,
) -> List[str]:
    """Write '<prefix>_summary.json', '_rules.json', '_rules.csv',
    '_parents.json', '_table.txt', and '_frozen.json' (when freezing) and
    '_nodes.h5' (optional). Refuses to overwrite any file."""
    paths = [
        output_prefix + suffix
        for suffix in (
            "_summary.json",
            "_rules.json",
            "_rules.csv",
            "_parents.json",
            "_table.txt",
        )
    ]
    if frozen_file is not None:
        paths.append(output_prefix + "_frozen.json")
    if write_nodes:
        paths.append(output_prefix + "_nodes.h5")
    _refuse_existing(paths)
    _write_json(paths[0], summary)
    header = {"Schema": STUDY_SCHEMA, "Version": STUDY_VERSION}
    _write_json(
        paths[1],
        _jsonable(
            {
                **header,
                "Note": "Primary cohort, conservative, raw weighting",
                "Rules": [m for s in studies for m in s.rule_metrics],
            }
        ),
    )
    _write_csv(paths[2], _jsonable([r for s in studies for r in s.records]))
    _write_json(
        paths[3],
        _jsonable(
            {
                **header,
                **{
                    f"{s.quadrature[0]}x{s.quadrature[1]}": s.parent_rows
                    for s in studies
                },
            }
        ),
    )
    with open(paths[4], "x") as open_file:
        open_file.write("\n".join(summary_table(summary)) + "\n")
    next_path = 5
    if frozen_file is not None:
        _write_json(paths[next_path], frozen_file)
        next_path += 1
    if write_nodes:
        with h5py.File(paths[next_path], "w-") as h5file:
            h5file.attrs["Schema"] = STUDY_SCHEMA
            h5file.attrs["Version"] = STUDY_VERSION
            h5file.attrs["Outcomes"] = ",".join(OUTCOMES)
            h5file.attrs["Classes"] = ",".join(SAMPLE_CLASSES)
            h5file.attrs["ConsistencyStatus"] = ",".join(CONSISTENCY_STATUS)
            h5file.attrs["ClassStatus"] = ",".join(CLASS_STATUS)
            h5file.attrs["OppositeStatus"] = ",".join(OPPOSITE_STATUS)
            for study in studies:
                group = h5file.create_group(
                    f"Quadrature{study.quadrature[0]}x{study.quadrature[1]}"
                )
                for name, values in study.node_data.items():
                    values = np.asarray(values)
                    group.create_dataset(
                        name,
                        data=values,
                        chunks=True if values.size > 0 else None,
                    )
    return paths


def write_frame(output_prefix: str, summary: Dict) -> List[str]:
    """Write '<prefix>_summary.json', '_rules.csv' and '_table.txt'."""
    paths = [
        output_prefix + suffix
        for suffix in ("_summary.json", "_rules.csv", "_table.txt")
    ]
    _refuse_existing(paths)
    _write_json(paths[0], summary)
    _write_csv(
        paths[1],
        [
            {key: value for key, value in entry.items() if key not in ("Spec",)}
            for entry in summary["Rules"]
        ],
    )
    with open(paths[2], "x") as open_file:
        open_file.write("\n".join(summary_table(summary)) + "\n")
    return paths


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------


def _read_config(path: Optional[str]) -> SweepConfig:
    if path is None:
        return SweepConfig()
    with open(path) as open_file:
        return SweepConfig.from_json(json.load(open_file))


@click.group(name="calibrate-beam-refinement")
def calibrate_beam_refinement_command():
    """Calibrate beam refinement indicators offline (no tracing)

    'score' measures which saved-beam features find the visibility, angle
    and flux errors of the nearest saved launch (B) at the nodes of a
    'validate-beams' request, against its reference rays. 'frame' reports
    workload proxies of the same rules over the whole frame. Neither traces
    a ray. See 'spectre.Visualization.BeamCalibration'.
    """
    pass


_common_options = [
    click.option(
        "--config",
        type=click.Path(exists=True, dir_okay=False),
        help="JSON file overriding the pilot thresholds ('SweepConfig').",
    ),
    click.option(
        "--frozen",
        type=click.Path(exists=True, dir_okay=False),
        help="Evaluate only the rules of this '_frozen.json' (no ranking).",
    ),
    click.option(
        "--neighbors",
        type=click.IntRange(min=1),
        default=DEFAULT_NUM_NEIGHBORS,
        show_default=True,
        help="Neighbors of each owner in the consistency diagnostic.",
    ),
    click.option(
        "--neighbor-radius",
        type=click.FloatRange(min=0.0, min_open=True),
        default=DEFAULT_NEIGHBOR_RADIUS,
        show_default=True,
        help="Radius (output pixels) of the consistency neighborhood.",
    ),
    click.option("--output-prefix", "-o", required=True),
]


@calibrate_beam_refinement_command.command(name="score")
@click.argument("request_file", type=click.Path(exists=True, dir_okay=False))
@_with(_beam_files)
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
    help="Skies of the photometric failures.",
)
@click.option(
    "--quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    multiple=True,
    metavar="NR NPHI",
    help="Analyze only these requested quadratures (default all).",
)
@click.option(
    "--freeze-quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    default=None,
    metavar="NR NPHI",
    help="Freeze the budget winners of this quadrature ('_frozen.json').",
)
@click.option(
    "--cohort-from",
    type=click.Path(exists=True, dir_okay=False),
    help="Use a cohort of an earlier calibration summary as the primary one.",
)
@click.option(
    "--cohort-group",
    type=click.Choice([PRIMARY, MASKED]),
    default=PRIMARY,
    show_default=True,
    help="Which cohort of '--cohort-from' to use.",
)
@click.option(
    "--all-targets",
    is_flag=True,
    help=(
        "Use every target of the request as the primary cohort, masked ones"
        " included (e.g. the masked D2 parents)."
    ),
)
@click.option(
    "--cohort-quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    default=None,
    metavar="NR NPHI",
    help=(
        "Which quadrature's cohort of '--cohort-from' to use (needed if"
        " they differ)."
    ),
)
@click.option(
    "--allow-partial",
    is_flag=True,
    help="Count parents with missing reference rays as incomplete.",
)
@click.option(
    "--write-nodes",
    is_flag=True,
    help="Also write the per-node features and labels '<prefix>_nodes.h5'.",
)
@_with(_common_options)
def score_command(
    request_file,
    replay_beams,
    beam_batch,
    reference,
    sky,
    quadrature,
    freeze_quadrature,
    cohort_from,
    cohort_group,
    cohort_quadrature,
    all_targets,
    allow_partial,
    write_nodes,
    config,
    frozen,
    neighbors,
    neighbor_radius,
    output_prefix,
):
    """Score refinement indicators against reference rays (offline)"""
    try:
        if frozen and freeze_quadrature:
            raise ValueError("Give either '--frozen' or '--freeze-quadrature'.")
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
        frozen_rules, frozen_source = None, None
        if frozen:
            frozen_rules, content = read_frozen(frozen)
            frozen_source = {
                "Path": os.path.abspath(frozen),
                "Digest": content["Digest"],
                "Context": content.get("Context"),
            }
        if all_targets and cohort_from:
            raise ValueError("Give either '--all-targets' or '--cohort-from'.")
        cohort = (
            read_cohort(cohort_from, cohort_group, cohort_quadrature)
            if cohort_from
            else None
        )
        if all_targets:
            cohort = [int(p) for p in request.parents]
        summary, studies, frozen_file = calibrate(
            request,
            beam_set,
            lookup,
            {name: SKIES[name] for name in sky},
            quadrature_indices=indices,
            config=_read_config(config),
            frozen=frozen_rules,
            frozen_source=frozen_source,
            cohort=cohort,
            cohort_source=(
                "all targets of the request"
                if all_targets
                else (
                    f"{os.path.abspath(cohort_from)} [{cohort_group}"
                    + (
                        f" {cohort_quadrature[0]}x{cohort_quadrature[1]}]"
                        if cohort_quadrature
                        else "]"
                    )
                    if cohort_from
                    else None
                )
            ),
            freeze_quadrature=freeze_quadrature,
            allow_partial=allow_partial,
            num_neighbors=neighbors,
            neighbor_radius=neighbor_radius,
        )
        paths = write_calibration(
            output_prefix, summary, studies, frozen_file, write_nodes
        )
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    for line in summary_table(summary):
        logger.info(line)
    logger.info(f"Timing: {summary['Timing']}. Integrations: 0.")
    logger.info("Wrote " + ", ".join(paths) + ". Nothing was traced.")


@calibrate_beam_refinement_command.command(name="frame")
@_with(_beam_files)
@click.option(
    "--quadrature",
    type=(click.IntRange(min=1), click.IntRange(min=1)),
    required=True,
    metavar="NR NPHI",
    help="Production quadrature of the frame.",
)
@click.option(
    "--batch-size",
    type=click.IntRange(min=1),
    default=DEFAULT_BATCH_SIZE,
    show_default=True,
    help="Parents per batch (bounds the memory).",
)
@_with(_common_options)
def frame_command(
    replay_beams,
    beam_batch,
    quadrature,
    batch_size,
    config,
    frozen,
    neighbors,
    neighbor_radius,
    output_prefix,
):
    """Workload proxies of refinement indicators over a frame (offline)"""
    try:
        beam_set = _load(replay_beams, beam_batch)
        frozen_rules = read_frozen(frozen)[0] if frozen else None
        summary = calibrate_frame(
            beam_set,
            quadrature,
            config=_read_config(config),
            frozen=frozen_rules,
            batch_size=batch_size,
            num_neighbors=neighbors,
            neighbor_radius=neighbor_radius,
        )
        paths = write_frame(output_prefix, summary)
    except (ValueError, KeyError, OSError) as error:
        raise click.ClickException(str(error))
    for line in summary_table(summary):
        logger.info(line)
    logger.info("Wrote " + ", ".join(paths) + ". Nothing was traced.")
