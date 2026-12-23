# Distributed under the MIT License.
# See LICENSE.txt for details.

import csv
import dataclasses
import json
import math
import os
import shutil
import types
import unittest

import h5py
import numpy as np
import numpy.testing as npt
import Test_BeamNeighbors as fixtures
from click.testing import CliRunner

import spectre.RayTracer as ray_tracer
from spectre.Informer import unit_test_build_path
from spectre.Visualization.BeamCalibration import (
    BASELINE_RULES,
    CLASS_STATUS,
    DISTANCE_BINS,
    ETA_BINS,
    EXTENT_BINS,
    FROZEN_SCHEMA,
    MASKED,
    MIRROR,
    OPPOSITE_STATUS,
    PRIMARY,
    RAW,
    RHO_BINS,
    STUDY_SCHEMA,
    STUDY_VERSION,
    VARIANTS,
    Rule,
    SweepConfig,
    angular_gain,
    budget_limit,
    budget_rankings,
    calibrate,
    calibrate_beam_refinement_command,
    calibrate_frame,
    class_competition,
    coincident_pairs,
    compute_features,
    decide,
    feature_records,
    flagged_weight,
    flux_errors,
    frozen_content,
    incremental_gains,
    mirror_weights,
    nearest_class,
    node_mask,
    node_rule_metrics,
    nondominated,
    opposite_distance,
    parent_confusion,
    parent_selection,
    parent_selections,
    parent_sums,
    photometric_gain,
    read_cohort,
    read_frozen,
    sweep_rules,
    trusted_classes,
    variant_scores,
    weighted_confusion,
    write_calibration,
    write_frame,
)
from spectre.Visualization.BeamNeighbors import (
    _CAPTURED_CLASS,
    CONSISTENCY_STATUS,
    MASK_REASONS,
    bin_codes,
    frame_index,
    study_geometry,
    variant_outcomes,
)
from spectre.Visualization.BeamRefinement import load_beams, trace_and_refine
from spectre.Visualization.BeamValidation import (
    _BEAM_REASON_AMBIGUOUS,
    _BEAM_REASON_DEGENERATE_POLE,
    _BEAM_REASON_GRAZING,
    CAPTURED_OUTCOME,
    CONSERVATIVE,
    INCLUSIVE,
    SKY,
    Selection,
    build_request,
    execute_request,
    read_reference_files,
    smooth_sky,
    white_sky,
    write_request,
)
from spectre.Visualization.RenderBeams import (
    CAPTURED,
    ESCAPED,
    MISSING_BEAM_REASON,
    flat_space_beams,
    quadrature_nodes,
    render_beams,
)

EXTENT = fixtures.EXTENT
ROUNDOFF = fixtures.ROUNDOFF
RESOLUTION = fixtures.RESOLUTION
NUM_NODES = 32
# A small sweep for the runs that don't test the default sweep itself
SMALL = SweepConfig(
    residual_thresholds=(0.01, 1.0),
    extent_thresholds=(0.1,),
    rho_thresholds=(0.25,),
    distance_thresholds=(0.1, 0.5),
    eta_thresholds=(0.1,),
    footprint_thresholds=(0.3,),
    parent_fractions=(0.0, 0.05),
)


def brute_force_class(index, parent, node, members):
    """The nearest member row by a plain loop, with the tie rule (target
    parent, RayIndex, SampleId) and the floating-point operations of
    `BeamNeighbors`; (-1, nan) without members."""
    rows = index.rows
    nx = index.resolution[0]
    column, line = parent % nx, parent // nx
    best = None
    for row in np.nonzero(members)[0]:
        ray = int(rows["RayIndex"][row])
        offset = rows["PixelOffset"][row]
        base_x = node[0] - offset[0]
        base_y = node[1] - offset[1]
        shift_x = float(column - ray % nx)
        dx = base_x + shift_x
        if index.wrap:
            for period in (-nx, nx):
                alternative = base_x + (shift_x + period)
                if abs(alternative) < abs(dx):
                    dx = alternative
        dy = base_y + float(line - ray // nx)
        key = (
            dx * dx + dy * dy,
            ray != parent,
            ray,
            int(rows["SampleId"][row]),
        )
        if best is None or key < best[0]:
            best = (key, int(row))
    if best is None:
        return -1, np.nan
    return best[1], math.sqrt(best[0][0])


def namespace_features(lam, **arrays):
    """A minimal stand-in for `Features` (the decision functions only read
    attributes)."""
    lam = np.asarray(lam, dtype=float)
    shape = lam.shape
    defaults = dict(
        parents=np.arange(shape[0]),
        resolution=(shape[0], 1),
        lam=lam,
        owner_row=np.zeros(shape, dtype=np.int64),
        owner_class=np.zeros(shape, dtype=np.int64),
        owner_visibility=np.ones(shape, dtype=np.int64),
        owner_conflict=np.zeros(shape, dtype=bool),
        residual_max=np.full(shape, np.nan),
        residual_median=np.full(shape, np.nan),
        extent=np.full(shape, np.nan),
        rho=np.zeros(shape),
        d_opp=np.full(shape, np.nan),
        gap=np.full(shape, np.nan),
        eta=np.full(shape, np.nan),
        shadow_edge=np.zeros(shape[0], dtype=bool),
        footprint_max=np.full(shape[0], np.nan),
    )
    defaults.update(arrays)
    return types.SimpleNamespace(**defaults)


def fake_metrics(parents, detected, squared=None, flux=None):
    """The parts of `parent_metrics` the rankings read."""
    metrics = {
        "SelectedParents": float(parents),
        "Disagreement": {"Detected": float(detected), "Recall": None},
        "SquaredAngle": {
            "Detected": float(detected if squared is None else squared),
            "Recall": None,
        },
        "VisibilityFailures": {},
    }
    if flux is not None:
        metrics["FluxErrorMass"] = {
            "white": {"Detected": float(flux), "Recall": None}
        }
        metrics["FluxFailures"] = {"white": {}}
    return metrics


def exact_directions(resolution, parents, nodes):
    """Flat-space directions at every node launch (p, q, 3)."""
    exact, _ = flat_space_beams(
        resolution,
        extent=EXTENT,
        ray_index=np.repeat(parents, len(nodes)),
        pixel_offset=np.tile(nodes, (len(parents), 1)),
    )
    return exact["SkyDirection"].reshape(len(parents), len(nodes), 3)


def node_positions(features, nodes):
    """Continuous pixel coordinates (p, q, 2) of the nodes."""
    nx = features.resolution[0]
    center = np.stack(
        [features.parents % nx + 0.5, features.parents // nx + 0.5], axis=-1
    ).astype(float)
    return center[:, np.newaxis, :] + nodes[np.newaxis, :, :]


class TestBeamCalibration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        ray_tracer.initialize(num_threads=1)

    def setUp(self):
        self.test_dir = os.path.join(
            unit_test_build_path(), "Visualization/BeamCalibration"
        )
        shutil.rmtree(self.test_dir, ignore_errors=True)
        os.makedirs(self.test_dir, exist_ok=True)

    def tearDown(self):
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def path(self, name):
        return os.path.join(self.test_dir, name)

    # 1. Scoring arithmetic
    def test_example_order(self):
        from types import SimpleNamespace

        from spectre.Visualization import BeamCalibration as c

        _, features, _ = self.blob_frame()
        shape = (4, features.lam.shape[1])
        scores = SimpleNamespace(
            h=np.array([0.0, 0.01, 0.75, 1.0]),
            known=np.ones(shape, bool),
            y=np.zeros(shape, bool),
            beam_outcome=np.zeros(shape, int),
            ray_outcome=np.ones(shape, int),
            alpha=np.zeros(shape),
        )
        mask = np.zeros(shape, bool)
        mask[0, 0] = True
        scores.y[0, 1] = True
        features = dataclasses.replace(
            features,
            parents=np.array([4, 5, 6, 7]),
            **{
                field.name: getattr(features, field.name)[:4]
                for field in dataclasses.fields(features)
                if field.name != "parents"
                and isinstance(getattr(features, field.name), np.ndarray)
                and len(getattr(features, field.name)) == len(features.parents)
            },
        )
        scores.known[1:] = False
        result = c.selection_examples(
            None,
            [True, True, False, False],
            mask,
            features,
            scores,
            np.ones(4, bool),
            c.SweepConfig(disagreement_failures=(0.5,)),
        )
        self.assertEqual(
            [row["RayIndex"] for row in result["FalsePositiveParents"]], [4, 5]
        )
        self.assertEqual(
            [row["RayIndex"] for row in result["FalseNegativeParents"]], [7, 6]
        )
        self.assertEqual(result["FalseNegativeNodes"][0]["Node"], 1)
        self.assertEqual(
            result["FalsePositiveNodes"][0]["ReferenceOutcome"], "captured"
        )
        settings = c._settings(
            c.SweepConfig(),
            ["white"],
            SimpleNamespace(metadata={"Projection": "P"}),
            SimpleNamespace(wrap=True),
            2,
            4,
            0.75,
            False,
        )
        self.assertEqual(
            (
                settings["NeighborRadius"],
                settings["NumNeighbors"],
                settings["PeriodicHorizontally"],
            ),
            (0.75, 4, True),
        )
        summary = dict(
            Mode="frame",
            Quadrature="4x8",
            UnmaskedParents=3,
            Nodes=96,
            WeightFractionSum=3,
            Audit=dict(WeightAboveOneTenthRad=1, UndefinedResidualWeight=0),
            Rules=[
                dict(Rule=k, SelectedFraction=f)
                for k, f in [("B", 0.5), ("A", 0.5), ("Z", 0)]
            ],
        )
        self.assertEqual(
            [line.split()[0] for line in c.summary_table(summary)[3:]],
            ["Z", "A", "B"],
        )

    def test_record_bytes(self):
        import struct
        from types import SimpleNamespace

        from spectre.Visualization import BeamCalibration as c

        _, f, _ = self.blob_frame()
        records = c.feature_records(f)
        for i, parent in enumerate(f.parents):
            self.assertEqual(
                records[i, :8].tobytes(), struct.pack("<q", parent)
            )
        npt.assert_equal(f.owner_group, (f.owner_ray == 12).astype(int))
        self.assertEqual(
            c._sample_key(dict(RayIndex=[11], SampleId=[8]), 0), [11, 8]
        )
        bins = [
            dict(
                WeightFractionSum=1,
                UnknownVisibilityWeightSum=0.5,
                DisagreementWeightSum=0.25,
            )
        ]
        c._with_rates(bins, 1.0)
        self.assertEqual(
            (bins[0]["ConditionalRate"], bins[0]["ShareOfError"]), (0.5, 0.25)
        )
        scores = SimpleNamespace(
            known=np.array([[True, False, False]]),
            uncertain=np.array([[False, True, False]]),
            found=np.array([[True, True, False]]),
            visibility_complete=np.array([False]),
            flux_complete={"sky": np.array([False])},
        )
        self.assertEqual(
            c.coverage(
                SimpleNamespace(lam=np.array([[0.5, 0.125, 0.375]])),
                scores,
                np.array([True]),
            ),
            dict(
                Weight=1,
                KnownWeight=0.5,
                UncertainWeight=0.125,
                UnknownWeight=0.375,
                KnownFraction=0.5,
                VisibilityCompleteParents=0,
                ReferenceMissingWeight=0.375,
                FluxCompleteParents={"sky": 0},
            ),
        )
        self.assertEqual(c._g(1 / 3), "0.333333")
        with open(self.path("config.json"), "w") as file:
            file.write('{"budgets":[0.125,1]}')
        config = c._read_config(self.path("config.json"))
        self.assertEqual(config.to_json()["budgets"], [0.125, 1.0])
        with self.assertRaisesRegex(ValueError, "fractions"):
            c.SweepConfig.from_json({"budgets": [1.01]})

    def test_strict_cuts(self):
        from spectre.Visualization import BeamCalibration as calibration

        for cut in (0.3, 2 * np.pi):
            values = [
                [
                    np.nextafter(cut, 0),
                    cut,
                    np.nextafter(cut, np.inf),
                    np.nan,
                    np.inf,
                ]
            ]
            mask = calibration._passes(values, ">", cut)
            npt.assert_equal(mask, [[False, False, True, False, False]])
            self.assertAlmostEqual(
                flagged_weight(mask, np.array([[0.1, 0.1, 0.3, 0.2, 0.3]]))[0],
                0.3,
            )
        self.assertEqual(budget_limit(0.29, 100), 29)

    def test_hand_confusion(self):
        """Weights (4, 3, 2, 1), y = (1, 0, 1, 0) and a = (1, 1, 0, 0)."""
        weights = np.array([4.0, 3.0, 2.0, 1.0])
        lam = (weights / np.sum(weights))[np.newaxis]
        y = np.array([[True, False, True, False]])
        a = np.array([[True, True, False, False]])
        confusion = weighted_confusion(lam, a, y)
        for key, expected in zip(
            ("TP", "FP", "FN", "TN"), (0.4, 0.3, 0.2, 0.1)
        ):
            self.assertAlmostEqual(confusion[key], expected, delta=ROUNDOFF)
        self.assertAlmostEqual(confusion["Recall"], 2.0 / 3.0, delta=ROUNDOFF)
        self.assertAlmostEqual(confusion["Precision"], 4.0 / 7.0)
        # The same through the node metrics of a rule
        features = namespace_features(lam)
        scores = types.SimpleNamespace(
            known=np.ones((1, 4), dtype=bool),
            uncertain=np.zeros((1, 4), dtype=bool),
            y=y,
        )
        metrics = node_rule_metrics(
            a, features, scores, [True], [1.0], SweepConfig(), full=False
        )
        self.assertEqual(metrics["Visibility"], confusion)
        self.assertAlmostEqual(metrics["FlaggedWeight"], 0.7, delta=ROUNDOFF)
        # Unknown nodes are neither errors nor agreements
        partly = weighted_confusion(lam, a, y, [True, True, False, True])
        self.assertEqual(partly["FN"], 0.0)
        self.assertEqual(partly["Recall"], 1.0)
        # Zero denominators: None, not zero
        none = weighted_confusion(lam, np.zeros_like(a), y)
        self.assertIsNone(none["Precision"])
        self.assertEqual(none["Recall"], 0.0)
        clean = weighted_confusion(lam, a, np.zeros_like(y))
        self.assertIsNone(clean["Recall"])
        self.assertEqual(clean["Precision"], 0.0)
        empty = weighted_confusion(lam, a, y, np.zeros(4, dtype=bool))
        self.assertIsNone(empty["Recall"])
        self.assertIsNone(empty["Precision"])

    def test_flux_errors_and_parent_failures(self):
        """e_P = max_channel |F_B - F_ref| / (Omega_P I0): black pixels have
        no error, bright ones scale with I0 = 1, incomplete parents are
        apart, and failures are strict."""
        comparison = {
            "Complete": np.array([True, True, False, True, True]),
            "FluxDifference": np.array(
                [
                    [0.01, -0.03, 0.0],
                    # Black: nothing on either path
                    [0.0, 0.0, 0.0],
                    [1.0, 1.0, 1.0],
                    # Bright
                    [2.0, 0.5, -4.0],
                    [0.05, 0.0, 0.0],
                ]
            ),
        }
        solid_angle = np.array([0.5, 0.5, 0.5, 0.01, 1.0])
        complete, error = flux_errors(comparison, solid_angle)
        npt.assert_array_equal(complete, [True, True, False, True, True])
        npt.assert_allclose(error, [0.06, 0.0, np.nan, 400.0, 0.05], rtol=1e-15)
        # A zero solid angle is incomplete, not infinite
        complete, error = flux_errors(
            {"Complete": [True], "FluxDifference": [[1.0]]}, [0.0]
        )
        self.assertFalse(complete[0])
        self.assertTrue(np.isnan(error[0]))
        # Failures 'e > 0.05': exactly 0.05 isn't one
        errors = np.array([0.06, 0.0, np.nan, 400.0, 0.05])
        members = np.ones(5, dtype=bool)
        omega = np.ones(5)
        selected = np.array([False, True, True, True, False])
        result = parent_confusion(
            selected,
            errors,
            np.isfinite(errors),
            0.05,
            members,
            omega,
            namespace_features(np.full((5, 1), 1.0)),
            worst=3,
        )
        self.assertEqual(result["TP"], 1.0)
        self.assertEqual(result["FN"], 1.0)
        self.assertEqual(result["FP"], 1.0)
        self.assertEqual(result["TN"], 1.0)
        self.assertEqual(result["IncompleteSelected"], 1.0)
        self.assertEqual(result["IncompleteUnselected"], 0.0)
        self.assertEqual(result["MissedFailures"], 1.0)
        self.assertEqual([e["RayIndex"] for e in result["WorstMissed"]], [0])
        self.assertAlmostEqual(
            result["RemainingUnselectedErrorMass"],
            (0.06 + 0.05) / (0.06 + 400.0 + 0.05),
        )
        # Non-members count nowhere
        result = parent_confusion(
            selected, errors, np.isfinite(errors), 0.05, ~members, omega
        )
        self.assertIsNone(result["Recall"])
        self.assertIsNone(result["RemainingUnselectedErrorMass"])

    def test_mirror_weights(self):
        # 3 x 4 frame: (x, min(y, 3 - y)) classes
        parents = np.array([0, 9, 1, 4, 7, 10])
        members = np.array([True, True, True, True, True, False])
        weights = mirror_weights(parents, members, (3, 4))
        # 0 = (0, 0) and 9 = (0, 3): one class; 1 = (1, 0), 4 = (1, 1),
        # 7 = (1, 2) mirrors 4; 10 = (1, 3) mirrors 1 but isn't a member
        npt.assert_array_equal(weights, [0.5, 0.5, 1.0, 0.5, 0.5, 0.0])
        self.assertEqual(np.sum(weights), 3.0)
        npt.assert_array_equal(
            mirror_weights(parents, np.zeros(6, dtype=bool), (3, 4)), 0.0
        )

    # 2. Rules and decisions
    def test_rules(self):
        config = SweepConfig()
        rules = sweep_rules(config)
        visibility = 2 * (
            2 * len(config.distance_thresholds) + len(config.eta_thresholds)
        )
        combined = (
            2
            * len(config.residual_thresholds)
            * (2 * len(config.distance_thresholds) + len(config.eta_thresholds))
        )
        num_node = (
            2 * len(config.residual_thresholds)
            + len(config.extent_thresholds)
            + len(config.rho_thresholds)
            + visibility
            + 1
            + combined
        )
        num_parent = len(config.footprint_thresholds) + len(BASELINE_RULES)
        self.assertEqual(len(rules), num_node + num_parent)
        self.assertEqual(len(set(rules)), len(rules))
        selections = parent_selections(rules, config)
        self.assertEqual(
            len(selections),
            num_node * len(config.parent_fractions) + num_parent,
        )
        # Deterministic order and round trips
        self.assertEqual(selections, parent_selections(reversed(rules), config))
        for rule in selections:
            self.assertEqual(Rule.from_json(rule.to_json()), rule)
        combined_rule = Rule(
            "residual_max_or_eta", "captured", (0.3, 0.1), 0.01
        )
        self.assertEqual(
            combined_rule.label, "residual_max>0.3|eta[captured]<=0.1 m>0.01"
        )
        self.assertEqual(combined_rule.category, "combined")
        self.assertEqual(combined_rule.base.fraction, None)
        for arguments in (
            ("unknown",),
            ("d_opp", "all", (0.1,)),
            ("residual_max", "known", (0.1,)),
            ("residual_max", "all", ()),
            ("residual_max_or_gap", "known", (0.1,)),
            ("all", "all", (), 0.1),
        ):
            with self.assertRaises(ValueError):
                Rule(*arguments)
        with self.assertRaisesRegex(ValueError, "Unknown sweep settings"):
            SweepConfig.from_json({"residuals": [0.1]})
        with self.assertRaisesRegex(ValueError, "non-negative finite"):
            SweepConfig.from_json({"rho_thresholds": [-0.1]})
        with self.assertRaisesRegex(ValueError, "Budgets"):
            SweepConfig.from_json({"budgets": [1.5]})
        self.assertEqual(
            SweepConfig.from_json(SMALL.to_json()).to_json(), SMALL.to_json()
        )

    def test_union_weights_and_parent_threshold(self):
        """Combined rules unite at the node, before summing; a parent is
        selected only if m[P] > t; missing features never fire."""
        weights = np.array([4.0, 3.0, 2.0, 1.0])
        lam = np.tile(weights / np.sum(weights), (2, 1))
        features = namespace_features(
            lam,
            residual_max=np.array([[2.0, 2.0, np.nan, 0.0]] * 2),
            d_opp=np.array([[np.nan, 0.05, 0.05, 3.0]] * 2),
            # The second parent's owners have a coincident conflict
            owner_conflict=np.array([[False] * 4, [True] * 4]),
        )
        residual = Rule("residual_max", thresholds=(1.0,))
        visibility = Rule("d_opp", "known", (0.1,))
        combined = Rule("residual_max_or_d_opp", "known", (1.0, 0.1))
        npt.assert_array_equal(
            node_mask(residual, features)[0], [True, True, False, False]
        )
        npt.assert_array_equal(
            node_mask(visibility, features)[0], [False, True, True, False]
        )
        npt.assert_array_equal(
            node_mask(combined, features),
            node_mask(residual, features) | node_mask(visibility, features),
        )
        # Conflicting owners are out of the visibility scope
        self.assertFalse(np.any(node_mask(visibility, features)[1]))
        m = flagged_weight(node_mask(combined, features), lam)
        npt.assert_allclose(m, [0.9, 0.7], rtol=1e-15)
        self.assertLess(m[0], math.fsum(lam[0, :2]) + math.fsum(lam[0, 1:3]))
        # m[P] == t isn't selected; just below it is
        at = replace_fraction(combined, m[0])
        below = replace_fraction(combined, np.nextafter(m[0], -np.inf))
        self.assertFalse(parent_selection(at, features)[0])
        self.assertTrue(parent_selection(below, features)[0])
        # t = 0 selects any flagged weight
        self.assertTrue(
            np.all(parent_selection(replace_fraction(residual, 0.0), features))
        )
        with self.assertRaisesRegex(ValueError, "needs a fraction"):
            parent_selection(residual, features)
        # A missing feature never fires
        empty = namespace_features(lam)
        for rule in (residual, visibility, combined):
            self.assertFalse(np.any(node_mask(rule, empty)))
        # Parent rules
        features.shadow_edge = np.array([True, False])
        features.footprint_max = np.array([np.nan, 0.5])
        npt.assert_array_equal(
            parent_selection(Rule("shadow_edge"), features), [True, False]
        )
        npt.assert_array_equal(
            parent_selection(Rule("footprint", thresholds=(0.5,)), features),
            [False, False],
        )
        npt.assert_array_equal(
            parent_selection(Rule("footprint", thresholds=(0.4,)), features),
            [False, True],
        )
        npt.assert_array_equal(parent_selection(Rule("all"), features), True)
        npt.assert_array_equal(parent_selection(Rule("none"), features), False)

    def test_budgets(self):
        # floor(f N) exactly: 0.29 * 100 is 28.999... in floating point
        self.assertEqual(budget_limit(0.29, 100), 29)
        self.assertEqual(budget_limit(0.1, 27), 2)
        self.assertEqual(budget_limit(0.25, 27), 6)
        self.assertEqual(budget_limit(0.5, 27), 13)
        self.assertEqual(budget_limit(0.1, 9), 0)
        a = Rule("residual_max", thresholds=(0.1,), fraction=0.0)
        b = Rule("residual_max", thresholds=(0.3,), fraction=0.0)
        c = Rule("rho", thresholds=(0.25,), fraction=0.0)
        d = Rule("gap", "known", (0.1,), 0.0)
        candidates = {
            a: fake_metrics(2, 0.5),
            # Same detection with fewer parents beats a
            b: fake_metrics(1, 0.5),
            # Ties b exactly: the rule name decides ('residual_max' < 'rho')
            c: fake_metrics(1, 0.5),
            # Detects most, but over the budget
            d: fake_metrics(3, 0.9),
            Rule("none"): fake_metrics(0, 0.0),
            Rule("all"): fake_metrics(10, 1.0),
        }
        (ranking,) = budget_rankings(candidates, [0.25], 10)
        self.assertEqual(ranking["MaxParents"], 2)
        self.assertEqual(ranking["Winner"]["Rule"], b.label)
        self.assertEqual(
            [entry["Rule"] for entry in ranking["Top"]],
            [b.label, c.label, a.label, "none"],
        )
        self.assertEqual(
            {k: v["Rule"] for k, v in ranking["CategoryWinners"].items()},
            {"angular": b.label, "baseline": "none"},
        )
        self.assertEqual(ranking["_Rules"], [b, b, Rule("none")])
        # A zero budget still ranks the empty selection
        (zero,) = budget_rankings(candidates, [0.05], 10)
        self.assertEqual(zero["Winner"]["Rule"], "none")
        # Nondominated: one representative per point, dominated ones out
        front = nondominated(
            candidates, lambda m: m["Disagreement"]["Detected"]
        )
        self.assertEqual(
            [entry["Rule"] for entry in front],
            ["none", b.label, d.label, "all"],
        )
        self.assertEqual(
            nondominated(
                {a: fake_metrics(1, 0.0)}, lambda m: m["Disagreement"]["Recall"]
            ),
            [],
        )
        # Winners of the angular and photometric errors under the same
        # budget: the visibility winner detects little angular error here
        e = Rule("extent", thresholds=(0.5,), fraction=0.0)
        tradeoff = {
            b: fake_metrics(1, 0.5, squared=0.01, flux=0.2),
            e: fake_metrics(1, 0.1, squared=0.9, flux=0.1),
            c: fake_metrics(2, 0.0, squared=0.9, flux=0.05),
            Rule("none"): fake_metrics(0, 0.0, squared=0.0),
        }
        gains = {
            "Angular": angular_gain,
            "Photometric[white]": photometric_gain("white"),
        }
        (ranking,) = budget_rankings(tradeoff, [0.5], 4, gains)
        self.assertEqual(ranking["Winner"]["Rule"], b.label)
        by_gain = ranking["WinnersByGain"]
        # Ties in the gain go to fewer parents
        self.assertEqual(by_gain["Angular"]["Rule"], e.label)
        self.assertEqual(by_gain["Angular"]["Gain"], 0.9)
        self.assertEqual(by_gain["Photometric[white]"]["Rule"], b.label)
        self.assertIn(e, ranking["_Rules"])
        self.assertEqual(
            budget_rankings(tradeoff, [0.5], 4)[0]["WinnersByGain"], {}
        )
        # Without photometric metrics (none), the rule isn't ranked there
        self.assertIsNone(photometric_gain("white")(tradeoff[Rule("none")]))
        # The visibility branch's gain over its residual partner
        combined = Rule("residual_max_or_gap", "known", (0.1, 0.1), 0.0)
        gains = incremental_gains(
            {**candidates, combined: fake_metrics(4, 0.8)}
        )
        self.assertEqual(len(gains), 1)
        self.assertEqual(gains[0]["ResidualRule"], a.label)
        self.assertAlmostEqual(gains[0]["Gain"], 0.3)
        self.assertEqual(gains[0]["ExtraParents"], 2.0)

    # 3. Nearest-class search
    def test_nearest_class_brute_force(self):
        rng = np.random.default_rng(11)
        nodes, _ = quadrature_nodes(4, 8, 2.0)
        for projection, extent in (
            ("perspective", EXTENT),
            ("spherical", (360.0, 60.0)),
        ):
            arrays, _, _, index = fixtures.random_frame(
                rng, (9, 7), projection=projection, extent=extent
            )
            self.assertEqual(index.wrap, projection == "spherical")
            trusted = trusted_classes(index, arrays)
            num_rows = len(index.rows["RayIndex"])
            random_members = rng.random(num_rows) < 0.15
            parents = np.array([0, 4, 8, 22, 31, 40, 54, 62])
            for members in (trusted.captured, trusted.escaped, random_members):
                for num_candidates, batch_size in ((16, 65536), (1, 7)):
                    rows, distance = nearest_class(
                        index,
                        parents,
                        nodes,
                        members,
                        batch_size=batch_size,
                        num_candidates=num_candidates,
                    )
                    for p, parent in enumerate(parents):
                        for q, node in enumerate(nodes):
                            row, expected = brute_force_class(
                                index, parent, node, members
                            )
                            label = (projection, num_candidates, parent, q)
                            self.assertEqual(rows[p, q], row, label)
                            npt.assert_equal(
                                distance[p, q], expected, err_msg=str(label)
                            )

    def test_distant_opposite_class(self):
        """The nearest opposite sample far outside B's window."""
        nx, ny = 30, 3
        status = np.full(nx * ny, ESCAPED)
        far = 25 + nx
        status[far] = CAPTURED
        arrays, _, image, index = fixtures.synthetic_frame(
            (nx, ny), np.arange(nx * ny), np.zeros((nx * ny, 2)), status
        )
        trusted = trusted_classes(index, arrays)
        parent = 1 + nx
        features, geometry = compute_features(image, index, trusted, [parent])
        nodes = geometry.nodes
        npt.assert_array_equal(
            index.rows["RayIndex"][features.captured_row], far
        )
        expected = np.hypot(nodes[:, 0] - 24.0, nodes[:, 1])
        npt.assert_allclose(features.d_cap[0], expected, rtol=1e-15)
        self.assertTrue(np.all(features.d_cap > 20.0))
        npt.assert_array_equal(features.d_opp, features.d_cap)
        npt.assert_array_equal(features.opposite_status, 0)
        npt.assert_array_equal(features.class_status, 0)
        npt.assert_allclose(features.d_esc, features.rho, rtol=1e-15)
        # A visibility rule within a pixel doesn't fire; one beyond 20 does
        self.assertFalse(
            np.any(node_mask(Rule("d_opp", "known", (1.0,)), features))
        )
        self.assertTrue(
            np.all(node_mask(Rule("d_opp", "known", (100.0,)), features))
        )
        npt.assert_allclose(
            features.gap, np.abs(features.d_cap - features.d_esc), rtol=0.0
        )

    def test_class_ties(self):
        status = [ESCAPED] * 5
        arrays, _, _, index = fixtures.synthetic_frame(
            (5, 1), np.arange(5), np.zeros((5, 2)), ray_status=status
        )
        members = np.ones(5, dtype=bool)
        nodes = np.array([[0.5, 0.0], [1.5, 0.0], [-0.5, 0.0]])
        for num_candidates in (16, 1):
            rows, distance = nearest_class(
                index, [1], nodes, members, num_candidates=num_candidates
            )
            ray = index.rows["RayIndex"][rows[0]]
            # Target first, then the smaller RayIndex
            npt.assert_array_equal(ray, [1, 2, 1])
            npt.assert_array_equal(distance[0], 0.5)
        # Same parent: the smaller SampleId
        _, _, _, index = fixtures.synthetic_frame(
            (1, 1), [0, 0], [[0.25, 0.0], [-0.25, 0.0]], sample_id=[5, 2]
        )
        for num_candidates in (16, 1):
            rows, _ = nearest_class(
                index,
                [0],
                [[0.0, 0.1]],
                [True, True],
                num_candidates=num_candidates,
            )
            self.assertEqual(index.rows["SampleId"][rows[0, 0]], 2)

    def test_trusted_crossings_and_jacobians(self):
        """Unreliable target crossings (ambiguous, grazing) and untraced
        launches (degenerate camera pole) leave the trusted sets; escaped
        central rays with an unavailable or singular angular Jacobian stay."""
        resolution = (6, 1)
        beam_valid = [True, False, True, True, True, True]
        arrays, metadata = flat_space_beams(
            resolution, extent=EXTENT, beam_valid=beam_valid
        )
        image = render_beams(arrays, metadata, white_sky, 4, 8)
        index = frame_index(image)
        flagged = {name: np.array(values) for name, values in arrays.items()}
        reason = flagged["BeamReason"].copy()
        reason[3] = _BEAM_REASON_AMBIGUOUS
        reason[4] = _BEAM_REASON_GRAZING
        reason[5] = _BEAM_REASON_DEGENERATE_POLE
        flagged["BeamReason"] = reason
        trusted = trusted_classes(index, flagged)
        npt.assert_array_equal(trusted.visibility, 1)
        npt.assert_array_equal(
            trusted.uncertain, [False, False, False, True, True, False]
        )
        npt.assert_array_equal(
            trusted.untraced, [False, False, False, False, False, True]
        )
        npt.assert_array_equal(
            trusted.escaped, [True, True, True, False, False, False]
        )
        npt.assert_array_equal(trusted.no_jacobian, np.logical_not(beam_valid))
        summary = trusted.summary()
        self.assertEqual(summary["EscapedWithoutJacobian"], 1)
        self.assertEqual(summary["TrustedEscapedWithoutJacobian"], 1)
        self.assertEqual(summary["Uncertain"], 2)
        self.assertEqual(summary["Untraced"], 1)
        # A singular angular Jacobian doesn't change the trusted sets
        singular = dict(
            flagged, SkyJacobian=np.zeros_like(arrays["SkyJacobian"])
        )
        again = trusted_classes(index, singular)
        npt.assert_array_equal(again.escaped, trusted.escaped)
        npt.assert_array_equal(again.captured, trusted.captured)
        # The row without a Jacobian is its own nearest escaped sample, and
        # the nearest to pixel 4 is pixel 2, not the flagged ones
        rows, distance = nearest_class(
            index, [1, 4], [[0.0, 0.0]], trusted.escaped
        )
        npt.assert_array_equal(index.rows["RayIndex"][rows[:, 0]], [1, 2])
        npt.assert_array_equal(distance[:, 0], [0.0, 2.0])
        # With 'CentralValid': an escaped row without a valid central target
        # crossing ('Missing') isn't trusted; valid crossings stay trusted
        # whatever their Jacobian (unavailable for row 1, all singular here)
        crossing = dict(
            flagged,
            CentralValid=np.array([False] + [True] * 5),
            SkyJacobian=np.zeros_like(arrays["SkyJacobian"]),
        )
        crossing["BeamReason"] = reason.copy()
        crossing["BeamReason"][0] = MISSING_BEAM_REASON
        strict = trusted_classes(index, crossing)
        self.assertTrue(strict.crossing_available)
        npt.assert_array_equal(
            strict.no_crossing, [True, False, False, False, False, False]
        )
        npt.assert_array_equal(
            strict.escaped, [False, True, True, False, False, False]
        )
        npt.assert_array_equal(strict.visibility, 1)
        self.assertEqual(strict.summary()["EscapedWithoutCrossing"], 1)
        self.assertEqual(strict.summary()["TrustedEscapedWithoutJacobian"], 1)
        rows, distance = nearest_class(index, [0], [[0.0, 0.0]], strict.escaped)
        self.assertEqual(index.rows["RayIndex"][rows[0, 0]], 1)
        self.assertEqual(distance[0, 0], 1.0)
        # 'CentralValid' decides even where 'BeamReason' says Valid
        valid_reason = dict(crossing, BeamReason=flagged["BeamReason"])
        self.assertEqual(int(flagged["BeamReason"][0]), 0)
        self.assertFalse(trusted_classes(index, valid_reason).escaped[0])
        # A crossing without a unit direction isn't valid either
        direction = np.array(arrays["SkyDirection"], dtype=float)
        direction[2] *= 2.0
        bad = dict(crossing, SkyDirection=direction)
        self.assertFalse(trusted_classes(index, bad).escaped[2])
        # Without 'CentralValid' a Missing reason still excludes the row
        fallback = dict(flagged, BeamReason=crossing["BeamReason"])
        fallback_trusted = trusted_classes(index, fallback)
        self.assertFalse(fallback_trusted.crossing_available)
        npt.assert_array_equal(
            fallback_trusted.escaped, [False, True, True, False, False, False]
        )
        # The B owners keep the central visibility (P7A.0)
        npt.assert_array_equal(fallback_trusted.visibility, trusted.visibility)
        # Without the beam reasons nothing is flagged
        plain = trusted_classes(index)
        self.assertFalse(plain.flags_available)
        npt.assert_array_equal(plain.escaped, True)

    def test_coincident_conflict(self):
        """Escaped and captured samples at one position: both are excluded
        from the trusted classes, keep their flags, and B is unchanged."""
        arrays, _, image, index = fixtures.synthetic_frame(
            (3, 1),
            [0, 1, 2],
            [[0.5, 0.0], [-0.5, 0.0], [0.0, 0.0]],
            ray_status=[ESCAPED, CAPTURED, ESCAPED],
        )
        pairs = coincident_pairs(index)
        self.assertEqual(pairs.tolist(), [[0, 1]])
        trusted = trusted_classes(index, arrays)
        npt.assert_array_equal(trusted.visibility, [1, 0, 1])
        npt.assert_array_equal(trusted.contradictory, [True, True, False])
        npt.assert_array_equal(trusted.captured, False)
        npt.assert_array_equal(trusted.escaped, [False, False, True])
        self.assertEqual(trusted.summary()["Contradictory"], 2)
        features, geometry = compute_features(image, index, trusted, [0])
        reference = study_geometry(image, index, [0])
        npt.assert_array_equal(features.owner_row, reference.nearest.owner_row)
        npt.assert_array_equal(geometry.nearest.delta, reference.nearest.delta)
        # No trusted captured sample: d_cap undefined everywhere
        npt.assert_array_equal(features.captured_row, -1)
        self.assertTrue(np.all(np.isnan(features.d_cap)))
        npt.assert_array_equal(
            features.class_status, CLASS_STATUS.index("no_captured")
        )
        conflict = features.owner_conflict
        self.assertTrue(np.any(conflict))
        npt.assert_array_equal(
            features.opposite_status[conflict],
            OPPOSITE_STATUS.index("owner_conflict"),
        )
        self.assertTrue(np.all(np.isnan(features.d_opp)))
        # Escaped distances only to the trusted sample of pixel 2
        npt.assert_array_equal(index.rows["RayIndex"][features.escaped_row], 2)
        npt.assert_allclose(
            features.d_esc[0],
            np.hypot(geometry.nodes[:, 0] - 2.0, geometry.nodes[:, 1]),
            rtol=1e-15,
        )
        # The conflicting owners are out of the visibility scopes
        rule = Rule("d_opp", "known", (100.0,))
        self.assertFalse(np.any(node_mask(rule, features)[conflict]))

    def test_periodic_seam(self):
        nx, ny = 12, 5
        status = np.full(nx * ny, ESCAPED)
        status[2 * nx + 11] = CAPTURED
        nodes = np.array([[-1.2, 0.0], [0.4, 0.0]])
        for projection, extent, expected in (
            ("spherical", (360.0, 60.0), [0.2, 1.4]),
            ("perspective", EXTENT, [12.2, 10.6]),
        ):
            arrays, _, _, index = fixtures.synthetic_frame(
                (nx, ny),
                np.arange(nx * ny),
                np.zeros((nx * ny, 2)),
                ray_status=status,
                projection=projection,
                extent=extent,
            )
            trusted = trusted_classes(index, arrays)
            rows, distance = nearest_class(
                index, [2 * nx], nodes, trusted.captured
            )
            npt.assert_array_equal(index.rows["RayIndex"][rows], 2 * nx + 11)
            npt.assert_allclose(distance[0], expected, rtol=1e-14)
            for q, node in enumerate(nodes):
                row, value = brute_force_class(
                    index, 2 * nx, node, trusted.captured
                )
                self.assertEqual(rows[0, q], row)
                self.assertEqual(distance[0, q], value)

    def test_missing_classes(self):
        """Without captured samples: d_cap, gap, eta and d_opp undefined with
        their statuses; the rules never fire, the nodes stay in every
        denominator."""
        arrays, _, image, index = fixtures.synthetic_frame(
            (5, 4), np.arange(20), np.zeros((20, 2))
        )
        trusted = trusted_classes(index, arrays)
        self.assertEqual(trusted.summary()["TrustedCaptured"], 0)
        features, _ = compute_features(image, index, trusted, [6, 7])
        npt.assert_array_equal(features.captured_row, -1)
        for name in ("d_cap", "gap", "eta", "d_opp"):
            self.assertTrue(np.all(np.isnan(getattr(features, name))), name)
        npt.assert_array_equal(
            features.class_status, CLASS_STATUS.index("no_captured")
        )
        npt.assert_array_equal(
            features.opposite_status, OPPOSITE_STATUS.index("no_opposite")
        )
        for kind in ("d_opp", "gap", "eta"):
            rule = Rule(kind, "known", (10.0,))
            self.assertFalse(np.any(node_mask(rule, features)), kind)
        y = np.zeros(features.lam.shape, dtype=bool)
        y[0, 0] = True
        scores = types.SimpleNamespace(
            known=np.ones_like(y), uncertain=np.zeros_like(y), y=y
        )
        metrics = node_rule_metrics(
            node_mask(Rule("gap", "known", (10.0,)), features),
            features,
            scores,
            [True, True],
            [1.0, 1.0],
            SMALL,
            full=False,
        )["Visibility"]
        self.assertAlmostEqual(
            metrics["TP"] + metrics["FP"] + metrics["FN"] + metrics["TN"],
            2.0,
            delta=ROUNDOFF,
        )
        self.assertEqual(metrics["Recall"], 0.0)
        # The class competition and the opposite distance
        gap, eta, status = class_competition(
            [np.nan, np.nan, 1.0, 0.0, 1.0, 0.0],
            [np.nan, 1.0, np.nan, 0.0, 3.0, 0.5],
        )
        npt.assert_array_equal(
            status,
            [
                CLASS_STATUS.index(name)
                for name in (
                    "no_classes",
                    "no_captured",
                    "no_escaped",
                    "zero_denominator",
                    "ok",
                    "ok",
                )
            ],
        )
        npt.assert_array_equal(gap, [np.nan] * 4 + [2.0, 0.5])
        npt.assert_array_equal(eta, [np.nan] * 4 + [0.5, 1.0])
        d_opp, status = opposite_distance(
            [1, 0, -1, 1, 1],
            [False, False, False, True, False],
            [0.3, 0.3, 0.3, 0.3, np.nan],
            [0.7, 0.7, 0.7, 0.7, 0.7],
        )
        npt.assert_array_equal(d_opp, [0.3, 0.7, np.nan, np.nan, np.nan])
        npt.assert_array_equal(
            status,
            [
                OPPOSITE_STATUS.index(name)
                for name in (
                    "ok",
                    "ok",
                    "owner_unknown",
                    "owner_conflict",
                    "no_opposite",
                )
            ],
        )

    def test_bin_boundaries(self):
        """The feature tables close: edges, zero, inf and NaN land in one
        bin each, eta never exceeds one."""
        for edges in (DISTANCE_BINS, ETA_BINS, RHO_BINS, EXTENT_BINS):
            num_bins = len(edges) - 1
            finite = [edge for edge in edges if np.isfinite(edge)]
            values = finite + [np.nan, 0.0]
            expected = [max(i - 1, 0) for i in range(len(finite))] + [
                num_bins,
                0,
            ]
            if not np.isfinite(edges[-1]):
                values.append(np.inf)
                expected.append(num_bins - 1)
            npt.assert_array_equal(bin_codes(values, edges), expected)
        _, eta, _ = class_competition([0.0, 1.0, 2.0], [1.0, 0.0, 2.0])
        npt.assert_array_equal(eta, [1.0, 1.0, 0.0])
        self.assertEqual(
            bin_codes(eta, ETA_BINS).tolist(), [len(ETA_BINS) - 2] * 2 + [0]
        )

    # 4. Features and labels on a frame with a captured pixel
    def blob_frame(self):
        nx = ny = 5
        status = np.full(nx * ny, ESCAPED)
        status[12] = CAPTURED
        arrays, _, image, index = fixtures.synthetic_frame(
            (nx, ny), np.arange(nx * ny), np.zeros((nx * ny, 2)), status
        )
        trusted = trusted_classes(index, arrays)
        parents = np.array([6, 7, 8, 11, 12, 13, 16, 17, 18])
        features, geometry = compute_features(image, index, trusted, parents)
        return index, features, geometry

    def test_captured_owner_features(self):
        index, features, geometry = self.blob_frame()
        captured = features.owner_class == _CAPTURED_CLASS
        self.assertTrue(np.any(captured))
        npt.assert_array_equal(captured, features.owner_ray == 12)
        npt.assert_array_equal(
            features.consistency_status[captured],
            CONSISTENCY_STATUS.index("captured_owner"),
        )
        for name in ("residual_max", "residual_median", "extent"):
            self.assertTrue(np.all(np.isnan(getattr(features, name)[captured])))
        # An undefined residual never fires; the captured-owner rule does
        residual = node_mask(Rule("residual_max", thresholds=(0.0,)), features)
        self.assertFalse(np.any(residual[captured]))
        npt.assert_array_equal(
            node_mask(Rule("captured_owner"), features), captured
        )
        in_scope = node_mask(Rule("d_opp", "captured", (100.0,)), features)
        npt.assert_array_equal(in_scope, captured)
        # d_opp is the distance to the other trusted class of the owner
        npt.assert_array_equal(
            features.d_opp[captured], features.d_esc[captured]
        )
        npt.assert_array_equal(
            features.d_opp[~captured], features.d_cap[~captured]
        )
        npt.assert_allclose(
            features.d_cap[captured], features.rho[captured], rtol=1e-15
        )
        # Exact distances against the brute force
        trusted = trusted_classes(index)
        for p, parent in enumerate(features.parents):
            for q, node in enumerate(geometry.nodes):
                for members, rows, distance in (
                    (trusted.captured, features.captured_row, features.d_cap),
                    (trusted.escaped, features.escaped_row, features.d_esc),
                ):
                    row, value = brute_force_class(index, parent, node, members)
                    self.assertEqual(rows[p, q], row)
                    self.assertEqual(distance[p, q], value)

    def test_directional_errors(self):
        """Both mistakes against a reference whose captured disk (radius 0.5)
        is shifted right by 0.3 pixels from the captured pixel: B captures
        the left of the pixel (beam captured, reference sky) and misses the
        disk beyond its right edge (beam sky, reference captured)."""
        index, features, geometry = self.blob_frame()
        nodes = geometry.nodes
        position = node_positions(features, nodes)
        inside = np.hypot(position[..., 0] - 2.8, position[..., 1] - 2.5) < 0.5
        ray_outcome = np.where(inside, CAPTURED_OUTCOME, SKY)
        directions = exact_directions(
            features.resolution, features.parents, nodes
        )
        ray_direction = np.where(inside[..., np.newaxis], np.nan, directions)
        found = np.ones(inside.shape, dtype=bool)
        scores = variant_scores(
            features,
            geometry,
            CONSERVATIVE,
            ray_outcome,
            ray_direction,
            found,
            {"white": white_sky, "smooth": smooth_sky},
        )
        captured_sky = scores.beam_captured_reference_sky
        sky_captured = scores.beam_sky_reference_captured
        self.assertTrue(np.any(captured_sky))
        self.assertTrue(np.any(sky_captured))
        self.assertFalse(np.any(captured_sky & sky_captured))
        npt.assert_array_equal(scores.y, captured_sky | sky_captured)
        captured = features.owner_class == _CAPTURED_CLASS
        npt.assert_array_equal(captured_sky, captured & ~inside)
        npt.assert_array_equal(sky_captured, ~captured & inside)
        npt.assert_array_equal(scores.visibility_complete, True)
        npt.assert_allclose(
            scores.h, np.sum(np.where(scores.y, features.lam, 0.0), axis=1)
        )
        # White sky: e_P = |f_B - f_R|, a signed visibility difference
        signed = np.sum(
            np.where(sky_captured, features.lam, 0.0)
            - np.where(captured_sky, features.lam, 0.0),
            axis=1,
        )
        npt.assert_allclose(
            scores.flux_error["white"], np.abs(signed), rtol=1e-12, atol=1e-15
        )
        # The captured-owner rule finds one direction only
        omega = np.ones(len(features.parents))
        metrics = node_rule_metrics(
            node_mask(Rule("captured_owner"), features),
            features,
            scores,
            np.ones(len(omega), dtype=bool),
            omega,
            SMALL,
        )
        self.assertEqual(metrics["BeamCapturedReferenceSky"]["Recall"], 1.0)
        self.assertEqual(metrics["BeamSkyReferenceCaptured"]["Recall"], 0.0)
        self.assertAlmostEqual(
            metrics["BeamCapturedReferenceSky"]["TP"],
            float(np.sum(features.lam[captured_sky])),
            delta=ROUNDOFF,
        )
        visibility = metrics["Visibility"]
        self.assertAlmostEqual(
            visibility["TP"] + visibility["FN"],
            float(np.sum(features.lam[scores.y])),
            delta=ROUNDOFF,
        )
        sums = parent_sums(features, scores, omega)
        npt.assert_allclose(
            sums.disagreement,
            sums.beam_captured_reference_sky + sums.beam_sky_reference_captured,
            rtol=1e-14,
        )
        # Inclusive agrees here (no flagged crossings)
        inclusive = variant_scores(
            features,
            geometry,
            INCLUSIVE,
            ray_outcome,
            ray_direction,
            found,
            {"white": white_sky},
        )
        npt.assert_array_equal(inclusive.y, scores.y)
        npt.assert_array_equal(
            inclusive.beam_outcome,
            variant_outcomes(geometry.nearest, INCLUSIVE),
        )

    # 5. The study against reference rays
    def request_and_rays(self, rounds=1, quadratures=((4, 8),)):
        beam_files = trace_and_refine(
            fixtures.FakeBeamTracer(),
            rounds,
            beam_file_prefix=self.path("Beam_beams"),
        )[1]
        beam_set = load_beams(beam_files)
        selection = Selection()
        for parent, label in (
            (6 + 13 * 4, "blob"),
            (5 + 13 * 4, "shadow"),
            (4 + 13 * 4, "shadow"),
            (7 + 13 * 4, "shadow"),
            (6 + 13 * 3, "shadow"),
            (0, "edge"),
            (10 + 13 * 2, "control"),
        ):
            selection.add(parent, label)
        request = build_request(
            beam_set, selection, quadratures=[tuple(q) for q in quadratures]
        )
        return beam_set, beam_files, request

    def rays(self, request, prefix, **tracer_options):
        execute_request(
            request,
            lambda: fixtures.FakeReferenceTracer(**tracer_options),
            prefix,
        )
        return read_reference_files([prefix], request.ray_fingerprint)

    def test_study(self):
        beam_set, beam_files, request = self.request_and_rays()
        lookup = self.rays(request, self.path("Rays"))
        before = fixtures.file_hashes(beam_files)
        skies = {"white": white_sky, "smooth": smooth_sky}
        with fixtures.no_tracing():
            summary, studies, frozen_file = calibrate(
                request, beam_set, lookup, skies, freeze_quadrature=(4, 8)
            )
        self.assertEqual(fixtures.file_hashes(beam_files), before)
        self.assertEqual(summary["Integrations"], 0)
        self.assertEqual(summary["Schema"], STUDY_SCHEMA)
        # Saved tables have 'CentralValid'; every escaped sample crossed
        self.assertTrue(summary["TrustedClasses"]["CentralValidAvailable"])
        self.assertEqual(summary["TrustedClasses"]["EscapedWithoutCrossing"], 0)
        self.assertEqual(summary["Version"], STUDY_VERSION)
        quadrature = summary["Quadratures"]["4x8"]
        checks = quadrature["Checks"]
        self.assertEqual(checks["ProductionOwnerCheck"]["Mismatches"], 0)
        self.assertEqual(checks["DistanceInvariant"]["Violations"], 0)
        self.assertEqual(
            checks["ReferenceLaunches"]["Found"],
            checks["ReferenceLaunches"]["Nodes"],
        )
        (study,) = studies
        features = study.features
        from spectre.Visualization import BeamCalibration as c

        for index, row in enumerate(study.parent_rows):
            self.assertAlmostEqual(
                row["Nodes"]["MaxRho"], max(features.rho[index])
            )
        table = c.summary_table(summary)
        self.assertIn("Quadrature 4x8", table)
        total = quadrature["Cohorts"][PRIMARY][CONSERVATIVE]["Replication"][
            "TotalDisagreementWeight"
        ]
        self.assertTrue(
            any(f"disagreement {total:.6g} (mean" in s for s in table)
        )
        num_parents = len(request.parents)
        # Cohorts: the unmasked targets, and the masked ones apart
        cohorts = quadrature["Cohorts"]
        primary = cohorts[PRIMARY]["Cohort"]
        masked = cohorts[MASKED]["Cohort"]
        self.assertEqual(primary["NumParents"], int(np.sum(~features.masked)))
        self.assertEqual(primary["MaskedNow"], 0)
        self.assertEqual(
            primary["NumParents"] + masked["NumParents"], num_parents
        )
        # Whether a target is masked depends on the refinement; the cohorts
        # must follow the masks exactly
        self.assertEqual(masked["NumParents"], int(np.sum(features.masked)))
        totals = checks["PrimaryNodeTotals"]
        self.assertEqual(totals["Nodes"], NUM_NODES * primary["NumParents"])
        self.assertLessEqual(totals["ClosureError"], ROUNDOFF * num_parents)
        # Every table closes to the cohort's nodes and weight
        conservative = cohorts[PRIMARY][CONSERVATIVE]
        tables = conservative["Distributions"]
        node_tables = [
            tables[key]
            for key in (
                "ResidualMax",
                "ResidualMedian",
                "Extent",
                "Rho",
                "DOpp",
                "Gap",
                "Eta",
            )
        ] + [
            list(tables[key].values())
            for key in ("ConsistencyStatus", "ClassStatus", "OppositeStatus")
        ]
        for by_class in tables["ByOwnerClass"].values():
            self.assertEqual(
                sum(e["Nodes"] for e in by_class["DCaptured"]),
                sum(e["Nodes"] for e in by_class["DEscaped"]),
            )
        self.assertEqual(
            sum(
                e["Nodes"]
                for by_class in tables["ByOwnerClass"].values()
                for e in by_class["DCaptured"]
            ),
            totals["Nodes"],
        )
        for table in node_tables:
            self.assertEqual(sum(e["Nodes"] for e in table), totals["Nodes"])
            self.assertAlmostEqual(
                math.fsum(e["WeightFractionSum"] for e in table),
                primary["NumParents"],
                delta=ROUNDOFF * num_parents,
            )
            self.assertAlmostEqual(
                math.fsum(e["DisagreementWeightSum"] for e in table),
                tables["TotalDisagreement"],
                delta=ROUNDOFF * num_parents,
            )
        # Replication: the totals of B against the reference
        rep = conservative["Replication"]
        self.assertAlmostEqual(
            rep["TotalDisagreementWeight"], tables["TotalDisagreement"]
        )
        if rep["Parents"]:
            self.assertAlmostEqual(
                rep["MeanDisagreement"],
                rep["MeanDisagreementCompareNodes"],
                delta=ROUNDOFF,
            )
        self.assertLessEqual(
            rep["ResidualAboveOneRad"]["Disagreement"],
            rep["DefinedResidual"]["Disagreement"],
        )
        # Rankings and the frozen rules
        selections = conservative["Selections"]
        self.assertEqual(
            [entry["Budget"] for entry in selections["Budgets"]],
            list(SweepConfig().budgets),
        )
        for entry in selections["Budgets"]:
            self.assertNotIn("_Rules", entry)
            self.assertLessEqual(
                entry["Winner"]["SelectedParents"], entry["MaxParents"]
            )
        self.assertIn("NondominatedAngular", selections)
        self.assertIn("white", selections["NondominatedPhotometric"])
        self.assertIn("IncrementalGain", selections)
        self.assertGreater(len(study.frozen_candidates), 0)
        self.assertEqual(frozen_file["Schema"], FROZEN_SCHEMA)
        self.assertEqual(
            frozen_file["Context"]["FeatureDigest"], checks["FeatureDigest"]
        )
        # The baselines: all and none, in raw and mirror weighting
        candidates = conservative["CandidateMetrics"]
        frontier = selections["NondominatedVisibility"]
        for item in frontier:
            affordable = [
                x["DetectedDisagreement"]
                for x in candidates[RAW].values()
                if x["SelectedParents"] <= item["SelectedParents"]
            ]
            self.assertAlmostEqual(item["Gain"], max(affordable))
        self.assertAlmostEqual(
            frontier[-1]["Gain"], rep["TotalDisagreementWeight"]
        )
        for example in selections["Examples"].values():
            self.assertEqual(
                example["FailureLevel"],
                min(SweepConfig().disagreement_failures),
            )
        self.assertTrue(selections["Examples"])
        self.assertEqual(
            candidates[RAW]["all"]["SelectedParents"], primary["NumParents"]
        )
        self.assertAlmostEqual(
            candidates[MIRROR]["all"]["SelectedParents"],
            primary["MirrorClasses"],
            delta=ROUNDOFF * num_parents,
        )
        self.assertAlmostEqual(
            candidates[RAW]["all"]["DetectedDisagreement"],
            rep["TotalDisagreementWeight"],
            delta=ROUNDOFF * num_parents,
        )
        self.assertEqual(candidates[RAW]["none"]["DetectedDisagreement"], 0.0)
        # The production pending mask only selects masked parents
        self.assertEqual(candidates[RAW]["shadow_edge"]["SelectedParents"], 0)
        shadow = cohorts[MASKED][CONSERVATIVE]["CandidateMetrics"][RAW]
        pending = 1 << MASK_REASONS.index("needs_subdivision")
        self.assertEqual(
            shadow["shadow_edge"]["SelectedParents"],
            int(np.sum((features.mask_code & pending) != 0)),
        )
        for cohort in (PRIMARY, MASKED):
            for variant in VARIANTS:
                self.assertIn("Coverage", cohorts[cohort][variant])
        # Outputs refuse to overwrite
        prefix = self.path("Calibration")
        paths = write_calibration(
            prefix, summary, studies, frozen_file, write_nodes=True
        )
        hashes = fixtures.file_hashes(paths)
        with self.assertRaisesRegex(ValueError, "already exists"):
            write_calibration(
                prefix, summary, studies, frozen_file, write_nodes=True
            )
        self.assertEqual(fixtures.file_hashes(paths), hashes)
        num_rules = len(
            parent_selections(sweep_rules(SweepConfig()), SweepConfig())
        )
        with open(prefix + "_rules.csv", newline="") as open_file:
            records = list(csv.DictReader(open_file))
        self.assertEqual(len(records), num_rules * 2 * 2 * 2)
        with open(prefix + "_rules.json") as open_file:
            self.assertEqual(len(json.load(open_file)["Rules"]), num_rules)
        with h5py.File(prefix + "_nodes.h5", "r") as h5file:
            group = h5file["Quadrature4x8"]
            self.assertEqual(
                len(group["Features/d_cap"]), num_parents * NUM_NODES
            )
            self.assertEqual(len(group["ParentFeatures/masked"]), num_parents)
            self.assertIn(f"{CONSERVATIVE}/y", group)
        with open(prefix + "_parents.json") as open_file:
            parents = json.load(open_file)["4x8"]
        self.assertEqual(len(parents), num_parents)
        self.assertEqual(
            read_cohort(prefix + "_summary.json"), primary["Parents"]
        )
        self.assertEqual(
            read_cohort(prefix + "_summary.json", MASKED), masked["Parents"]
        )

        # Frozen secondary comparisons: the same features, only the frozen
        # rules and the baselines
        frozen_path = prefix + "_frozen.json"
        rules, content = read_frozen(frozen_path)
        self.assertEqual(content["Digest"], frozen_file["Digest"])
        # A fixed cohort of three targets, whatever their masks
        fixed = sorted(int(p) for p in request.parents)[:3]
        with fixtures.no_tracing():
            secondary, secondary_studies, none = calibrate(
                request,
                beam_set,
                lookup,
                {"white": white_sky},
                frozen=rules,
                cohort=fixed,
            )
        self.assertIsNone(none)
        self.assertEqual(secondary["Integrations"], 0)
        secondary_checks = secondary["Quadratures"]["4x8"]["Checks"]
        self.assertEqual(
            secondary_checks["FeatureDigest"], checks["FeatureDigest"]
        )
        selections = secondary["Quadratures"]["4x8"]["Cohorts"][PRIMARY][
            CONSERVATIVE
        ]["Selections"]
        self.assertNotIn("Budgets", selections)
        evaluated = {entry["Rule"] for entry in selections["Frozen"]}
        self.assertEqual(
            evaluated,
            {rule.label for rule in set(rules) | set(BASELINE_RULES)},
        )
        secondary_cohorts = secondary["Quadratures"]["4x8"]["Cohorts"]
        self.assertEqual(
            sorted(secondary_cohorts[PRIMARY]["Cohort"]["Parents"]), fixed
        )
        self.assertEqual(
            secondary_cohorts[MASKED]["Cohort"]["NumParents"],
            int(np.sum(features.masked & ~np.isin(features.parents, fixed))),
        )
        # The frozen selections are the same decisions as in the sweep
        for rule in rules:
            npt.assert_array_equal(
                parent_selection(rule, secondary_studies[0].features),
                parent_selection(rule, features),
            )
        write_calibration(self.path("Secondary"), secondary, secondary_studies)

    def test_frozen_files(self):
        rules = [
            Rule("residual_max", thresholds=(0.3,), fraction=0.01),
            Rule("gap", "known", (0.1,), 0.0),
            Rule("footprint", thresholds=(0.5,)),
        ]
        content = frozen_content(rules, {"Quadrature": [16, 32]})
        self.assertEqual(
            frozen_content(list(reversed(rules)), {})["Digest"],
            content["Digest"],
        )
        path = self.path("Frozen.json")
        with open(path, "w") as open_file:
            json.dump(content, open_file)
        read, again = read_frozen(path)
        self.assertEqual(set(read), set(rules))
        self.assertEqual(again["Context"], {"Quadrature": [16, 32]})
        tampered = dict(content, Rules=content["Rules"][:2])
        with open(self.path("Tampered.json"), "w") as open_file:
            json.dump(tampered, open_file)
        with self.assertRaisesRegex(ValueError, "digest"):
            read_frozen(self.path("Tampered.json"))
        with open(self.path("Other.json"), "w") as open_file:
            json.dump(dict(content, Schema="other"), open_file)
        with self.assertRaisesRegex(ValueError, "frozen calibration"):
            read_frozen(self.path("Other.json"))

    def test_reference_independence(self):
        """Tilted or flagged references leave the features and the decisions
        unchanged; they only change the scores."""
        beam_set, _, request = self.request_and_rays()
        lookups = [
            self.rays(request, self.path("Rays")),
            self.rays(request, self.path("Tilted"), tilt=0.05),
            self.rays(request, self.path("Flagged"), flag_all=True),
        ]
        results = []
        with fixtures.no_tracing():
            for lookup in lookups:
                results.append(
                    calibrate(
                        request,
                        beam_set,
                        lookup,
                        {"white": white_sky},
                        config=SMALL,
                    )
                )
        checks = [r[0]["Quadratures"]["4x8"]["Checks"] for r in results]
        for key in ("GeometryDigest", "FeatureDigest", "DecisionDigest"):
            self.assertEqual(len({c[key] for c in checks}), 1, key)
        features = [r[1][0].features for r in results]
        for item in dataclasses.fields(features[0]):
            values = getattr(features[0], item.name)
            for other in features[1:]:
                npt.assert_array_equal(
                    getattr(other, item.name), values, err_msg=item.name
                )
        replications = [
            r[0]["Quadratures"]["4x8"]["Cohorts"][PRIMARY][CONSERVATIVE][
                "Replication"
            ]
            for r in results
        ]
        rms = [rep["AngleNearestOwnSupport"]["RMS"] for rep in replications]
        self.assertGreater(rms[1], rms[0])
        coverage = [
            r[0]["Quadratures"]["4x8"]["Cohorts"][PRIMARY][CONSERVATIVE][
                "Coverage"
            ]
            for r in results
        ]
        self.assertGreater(coverage[2]["UncertainWeight"], 0.0)
        self.assertEqual(coverage[0]["UncertainWeight"], 0.0)
        # Decisions are digested before the join: a different sweep changes
        # them, the features stay
        with fixtures.no_tracing():
            other, _, _ = calibrate(
                request, beam_set, lookups[0], {"white": white_sky}
            )
        other_checks = other["Quadratures"]["4x8"]["Checks"]
        self.assertEqual(
            other_checks["FeatureDigest"], checks[0]["FeatureDigest"]
        )
        self.assertNotEqual(
            other_checks["DecisionDigest"], checks[0]["DecisionDigest"]
        )

    def test_incomplete_references(self):
        beam_set, _, request = self.request_and_rays(rounds=0)
        lookup = self.rays(request, self.path("Rays"))
        # The first parent's node launches have no reference result
        partial = PartialLookup(lookup, NUM_NODES)
        with fixtures.no_tracing():
            with self.assertRaisesRegex(ValueError, "no reference result"):
                calibrate(
                    request,
                    beam_set,
                    partial,
                    {"white": white_sky},
                    config=SMALL,
                )
            summary, studies, _ = calibrate(
                request,
                beam_set,
                partial,
                {"white": white_sky},
                config=SMALL,
                allow_partial=True,
            )
        self.assertEqual(summary["Integrations"], 0)
        launches = summary["Quadratures"]["4x8"]["Checks"]["ReferenceLaunches"]
        self.assertLess(launches["Found"], launches["Nodes"])
        missing = 0.0
        for cohort in (PRIMARY, MASKED):
            coverage = summary["Quadratures"]["4x8"]["Cohorts"][cohort][
                CONSERVATIVE
            ]["Coverage"]
            missing += coverage["ReferenceMissingWeight"]
            self.assertLessEqual(
                coverage["VisibilityCompleteParents"],
                studies[0].summary["Cohorts"][cohort]["Cohort"]["NumParents"],
            )
        self.assertGreater(missing, 0.0)
        # The missing nodes are unknown, never errors
        node_data = studies[0].node_data
        unknown = ~node_data[f"{CONSERVATIVE}/known"]
        self.assertFalse(np.any(node_data[f"{CONSERVATIVE}/y"][unknown]))

    def test_decisions_before_references(self):
        """decide() needs only the features: the reference lookup is never
        consulted before the decision digest exists."""
        _, features, _ = self.blob_frame()
        rules = parent_selections(sweep_rules(SMALL), SMALL)
        masks, selected, digest = decide(rules, features)
        again = decide(list(reversed(rules)), features)
        self.assertEqual(again[2], digest)
        self.assertEqual(set(selected), set(rules))
        self.assertEqual(
            set(masks), {rule.base for rule in rules if rule.level == "node"}
        )
        # Residuals above every threshold: the residual rules now fire, so
        # the decisions and their digest change
        changed = dataclasses.replace(
            features, residual_max=np.full(features.residual_max.shape, 10.0)
        )
        rule = Rule("residual_max", thresholds=(1.0,))
        self.assertFalse(np.array_equal(masks[rule], node_mask(rule, changed)))
        self.assertNotEqual(decide(rules, changed)[2], digest)

    # 6. Frame mode
    def test_frame(self):
        beam_set, _, _ = self.request_and_rays()
        with fixtures.no_tracing():
            from unittest.mock import patch

            from spectre.Visualization import BeamCalibration as c

            with patch.object(c, "node_mask", wraps=c.node_mask) as masks:
                summary = calibrate_frame(beam_set, (4, 8), config=SMALL)
            keys = [
                (call.args[0].name, call.args[0].thresholds)
                for call in masks.call_args_list
            ]
            self.assertGreater(len(keys), 1)
            self.assertEqual(keys, sorted(set(keys)))
            batched = calibrate_frame(
                beam_set, (4, 8), config=SMALL, batch_size=7
            )
        self.assertEqual(summary["Integrations"], 0)
        self.assertEqual(summary["Parents"], RESOLUTION[0] * RESOLUTION[1])
        unmasked = summary["UnmaskedParents"]
        self.assertEqual(
            unmasked + summary["MaskedParents"], summary["Parents"]
        )
        self.assertEqual(summary["Nodes"], NUM_NODES * unmasked)
        self.assertLessEqual(summary["ClosureError"], ROUNDOFF * unmasked)
        bins = summary["UnmaskedNodeWeightByResidualMax"]
        self.assertEqual(sum(e["Nodes"] for e in bins), summary["Nodes"])
        self.assertEqual(sum(e["Owners"] for e in bins), summary["Owners"])
        self.assertAlmostEqual(
            math.fsum(e["WeightFractionSum"] for e in bins),
            unmasked,
            delta=ROUNDOFF * unmasked,
        )
        audit = summary["Audit"]
        self.assertEqual(
            audit["UndefinedResidualWeight"], bins[-1]["WeightFractionSum"]
        )
        self.assertLessEqual(
            audit["WeightAboveOneTenthRad"] + audit["UndefinedResidualWeight"],
            unmasked + ROUNDOFF * unmasked,
        )
        for statuses in summary["StatusWeights"].values():
            self.assertAlmostEqual(
                math.fsum(statuses.values()),
                unmasked,
                delta=ROUNDOFF * unmasked,
            )
        # Batches don't change the results, nor the feature digest
        self.assertEqual(batched["FeatureDigest"], summary["FeatureDigest"])
        for key in ("Nodes", "Owners", "UnmaskedParents"):
            self.assertEqual(batched[key], summary[key], key)
        for entry, other in zip(summary["Rules"], batched["Rules"]):
            self.assertEqual(entry["Rule"], other["Rule"])
            for key in ("SelectedParents", "SelectedMaskedParents"):
                self.assertEqual(entry[key], other[key], entry["Rule"])
            if "FlaggedNodes" in entry:
                self.assertEqual(entry["FlaggedNodes"], other["FlaggedNodes"])
                self.assertEqual(
                    entry["DistinctOwners"], other["DistinctOwners"]
                )
                self.assertAlmostEqual(
                    entry["FlaggedNodeWeight"],
                    other["FlaggedNodeWeight"],
                    delta=ROUNDOFF * unmasked,
                )
        by_rule = {entry["Rule"]: entry for entry in summary["Rules"]}
        self.assertEqual(by_rule["all"]["SelectedParents"], unmasked)
        self.assertEqual(by_rule["none"]["SelectedParents"], 0)
        self.assertEqual(by_rule["shadow_edge"]["SelectedParents"], 0)
        # Frozen rules only
        frozen = [Rule("residual_max", thresholds=(0.01,), fraction=0.0)]
        with fixtures.no_tracing():
            frozen_summary = calibrate_frame(beam_set, (4, 8), frozen=frozen)
        self.assertEqual(
            {entry["Rule"] for entry in frozen_summary["Rules"]},
            {rule.label for rule in frozen + list(BASELINE_RULES)},
        )
        # A fresh directory is created; existing files are never replaced
        paths = write_frame(self.path("Fresh/Frame"), summary)
        with self.assertRaisesRegex(ValueError, "already exists"):
            write_frame(self.path("Fresh/Frame"), summary)
        self.assertTrue(all(os.path.isfile(path) for path in paths))
        with self.assertRaisesRegex(ValueError, "batch size"):
            calibrate_frame(beam_set, (4, 8), batch_size=0)

    def test_frame_digest_batches(self):
        """The frame FeatureDigest hashes canonical per-parent records in
        RayIndex order, so any batch size gives the same digest."""
        beam_set, _, _ = self.request_and_rays()
        frozen = [Rule("residual_max", thresholds=(0.1,), fraction=0.0)]
        digests = set()
        with fixtures.no_tracing():
            for batch_size in (1, 7, 40, 1000):
                summary = calibrate_frame(
                    beam_set, (4, 8), frozen=frozen, batch_size=batch_size
                )
                digests.add(summary["FeatureDigest"])
                self.assertEqual(
                    [x["Rule"] for x in summary["Rules"]],
                    [
                        x.label
                        for x in sorted(
                            frozen + list(BASELINE_RULES), key=lambda r: r.name
                        )
                    ],
                )
                self.assertEqual(summary["BatchSize"], batch_size)
        self.assertEqual(len(digests), 1)
        # Records of a split equal those of the whole
        _, _, image, index = fixtures.random_frame(
            np.random.default_rng(5), (9, 7)
        )
        trusted = trusted_classes(index)
        parents = np.arange(63)
        whole, _ = compute_features(image, index, trusted, parents)
        first, _ = compute_features(image, index, trusted, parents[:20])
        second, _ = compute_features(image, index, trusted, parents[20:])
        records = feature_records(whole)
        self.assertEqual(records.shape[0], 63)
        self.assertEqual(
            records.tobytes(),
            feature_records(first).tobytes()
            + feature_records(second).tobytes(),
        )
        # NaN payloads and signed zeros are canonical
        changed = dataclasses.replace(
            whole,
            d_cap=np.where(np.isnan(whole.d_cap), -np.nan, whole.d_cap),
            rho=np.where(whole.rho == 0.0, -0.0, whole.rho),
        )
        npt.assert_array_equal(feature_records(changed), records)
        # A different feature value changes the record
        shifted = dataclasses.replace(whole, rho=whole.rho + 1.0)
        self.assertFalse(np.array_equal(feature_records(shifted), records))

    def test_frozen_across_quadratures(self):
        """Rules frozen at one quadrature evaluate unchanged at another,
        independently of the sweep at that quadrature."""
        beam_set, _, request = self.request_and_rays(
            quadratures=[(4, 8), (2, 4)]
        )
        lookup = self.rays(request, self.path("Rays"))
        skies = {"white": white_sky}
        with fixtures.no_tracing():
            ranked, ranked_studies, frozen_file = calibrate(
                request,
                beam_set,
                lookup,
                skies,
                config=SMALL,
                freeze_quadrature=(4, 8),
            )
        self.assertEqual(frozen_file["Context"]["Quadrature"], [4, 8])
        rules = [Rule.from_json(spec) for spec in frozen_file["Rules"]]
        with fixtures.no_tracing():
            frozen, frozen_studies, none = calibrate(
                request,
                beam_set,
                lookup,
                skies,
                config=SMALL,
                frozen=rules,
                quadrature_indices=[1],
            )
        self.assertIsNone(none)
        self.assertEqual(list(frozen["Quadratures"]), ["2x4"])
        self.assertEqual(
            frozen["Quadratures"]["2x4"]["Checks"]["FeatureDigest"],
            ranked["Quadratures"]["2x4"]["Checks"]["FeatureDigest"],
        )
        labels = {rule.label for rule in set(rules) | set(BASELINE_RULES)}

        def records(study):
            return {
                (r["Cohort"], r["Variant"], r["Weighting"], r["Rule"]): r
                for r in study.records
                if r["Rule"] in labels
            }

        ranked_2x4 = records(
            next(s for s in ranked_studies if s.quadrature == (2, 4))
        )
        frozen_2x4 = records(frozen_studies[0])
        entries = frozen_studies[0].summary["Cohorts"][PRIMARY][CONSERVATIVE]
        expected = [
            rule.label
            for rule in sorted(
                set(rules) | set(BASELINE_RULES),
                key=lambda x: (
                    x.name,
                    x.thresholds,
                    () if x.fraction is None else (x.fraction,),
                ),
            )
        ]
        self.assertEqual(list(entries["CandidateMetrics"][RAW]), expected)
        self.assertEqual(
            [x["Rule"] for x in entries["Selections"]["Frozen"]], expected
        )
        self.assertEqual(len(frozen_2x4), len(labels) * 2 * 2 * 2)
        self.assertEqual(set(frozen_2x4), set(ranked_2x4))
        for key, record in frozen_2x4.items():
            self.assertEqual(
                json.dumps(record, sort_keys=True, default=str),
                json.dumps(ranked_2x4[key], sort_keys=True, default=str),
                key,
            )
        # The cohort of a chosen quadrature
        prefix = self.path("Ranked")
        write_calibration(prefix, ranked, ranked_studies, frozen_file)
        path = prefix + "_summary.json"
        cohorts = {
            name: entry["Cohorts"][PRIMARY]["Cohort"]["Parents"]
            for name, entry in ranked["Quadratures"].items()
        }
        self.assertEqual(read_cohort(path, PRIMARY, (2, 4)), cohorts["2x4"])
        self.assertEqual(read_cohort(path, PRIMARY, (4, 8)), cohorts["4x8"])
        if cohorts["2x4"] == cohorts["4x8"]:
            self.assertEqual(read_cohort(path), cohorts["4x8"])
        else:
            with self.assertRaisesRegex(ValueError, "differ"):
                read_cohort(path)
        with self.assertRaisesRegex(ValueError, "no quadrature 8x16"):
            read_cohort(path, PRIMARY, (8, 16))

    # 7. Command line
    def test_cli(self):
        beam_set, beam_files, request = self.request_and_rays()
        self.rays(request, self.path("Rays"))
        request_file = self.path("Request.h5")
        write_request(request, request_file)
        config_file = self.path("Config.json")
        with open(config_file, "w") as open_file:
            json.dump(SMALL.to_json(), open_file)
        inputs = beam_files + [request_file, config_file]
        before = fixtures.file_hashes(inputs)
        runner = CliRunner()
        beam_args = sum((["--replay-beams", f] for f in beam_files), [])
        common = (
            [request_file]
            + beam_args
            + ["--reference", self.path("Rays"), "--sky", "white"]
            + ["--config", config_file]
        )
        primary = common + [
            "--freeze-quadrature",
            "4",
            "8",
            "--write-nodes",
            "-o",
            self.path("Primary"),
        ]
        with fixtures.no_tracing():
            result = runner.invoke(
                calibrate_beam_refinement_command,
                ["score"] + primary,
                catch_exceptions=False,
            )
        self.assertEqual(result.exit_code, 0, result.output)
        outputs = [
            self.path("Primary" + suffix)
            for suffix in (
                "_summary.json",
                "_rules.json",
                "_rules.csv",
                "_parents.json",
                "_table.txt",
                "_frozen.json",
                "_nodes.h5",
            )
        ]
        for path in outputs:
            self.assertTrue(os.path.isfile(path), path)
        hashes = fixtures.file_hashes(outputs)
        # Never overwrites
        with fixtures.no_tracing():
            result = runner.invoke(
                calibrate_beam_refinement_command, ["score"] + primary
            )
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("already exists", result.output)
        self.assertEqual(fixtures.file_hashes(outputs), hashes)
        # Frozen secondary on the masked cohort
        with fixtures.no_tracing():
            result = runner.invoke(
                calibrate_beam_refinement_command,
                ["score"]
                + common
                + ["--frozen", self.path("Primary_frozen.json")]
                + ["--cohort-from", self.path("Primary_summary.json")]
                + ["--cohort-group", "Masked", "--cohort-quadrature", "4", "8"]
                + ["-o", self.path("Secondary")],
                catch_exceptions=False,
            )
        self.assertEqual(result.exit_code, 0, result.output)
        with open(self.path("Secondary_summary.json")) as open_file:
            secondary = json.load(open_file)
        self.assertEqual(secondary["Integrations"], 0)
        self.assertIsNotNone(secondary["Frozen"])
        self.assertIn("[Masked 4x8]", secondary["CohortSource"])
        # Every target of the request, masked ones included
        with fixtures.no_tracing():
            result = runner.invoke(
                calibrate_beam_refinement_command,
                ["score"]
                + common
                + ["--frozen", self.path("Primary_frozen.json")]
                + ["--all-targets", "-o", self.path("AllTargets")],
                catch_exceptions=False,
            )
        self.assertEqual(result.exit_code, 0, result.output)
        with open(self.path("AllTargets_summary.json")) as open_file:
            all_targets = json.load(open_file)
        self.assertEqual(
            all_targets["CohortSource"], "all targets of the request"
        )
        for quadrature in all_targets["Quadratures"].values():
            cohorts = quadrature["Cohorts"]
            self.assertEqual(
                sorted(cohorts[PRIMARY]["Cohort"]["Parents"]),
                sorted(int(p) for p in request.parents),
            )
            self.assertEqual(cohorts[MASKED]["Cohort"]["NumParents"], 0)
        # Contradictory options and missing quadratures
        with fixtures.no_tracing():
            result = runner.invoke(
                calibrate_beam_refinement_command,
                ["score"]
                + common
                + ["--frozen", self.path("Primary_frozen.json")]
                + ["--freeze-quadrature", "4", "8", "-o", self.path("Both")],
            )
            self.assertNotEqual(result.exit_code, 0)
            result = runner.invoke(
                calibrate_beam_refinement_command,
                ["score"]
                + common
                + ["--all-targets", "--cohort-from"]
                + [self.path("Primary_summary.json"), "-o", self.path("Two")],
            )
            self.assertNotEqual(result.exit_code, 0)
            self.assertIn("--all-targets", result.output)
            result = runner.invoke(
                calibrate_beam_refinement_command,
                ["score"]
                + common
                + ["--quadrature", "8", "16", "-o", self.path("Other")],
            )
            self.assertNotEqual(result.exit_code, 0)
            self.assertIn("no quadratures", result.output)
        # Frame mode
        with fixtures.no_tracing():
            result = runner.invoke(
                calibrate_beam_refinement_command,
                ["frame"]
                + beam_args
                + ["--quadrature", "4", "8", "--batch-size", "16"]
                + ["--frozen", self.path("Primary_frozen.json")]
                + ["-o", self.path("Frame")],
                catch_exceptions=False,
            )
        self.assertEqual(result.exit_code, 0, result.output)
        with open(self.path("Frame_summary.json")) as file:
            frame = json.load(file)
        self.assertEqual(frame["BatchSize"], 16)
        self.assertEqual(frame["Parents"], RESOLUTION[0] * RESOLUTION[1])
        self.assertEqual(fixtures.file_hashes(inputs), before)

    def test_parent_footprints(self):
        from unittest.mock import patch

        from spectre.Visualization import BeamCalibration as c

        entries = [
            dict(RayIndex=7, Difference=value, ParityChange=flip)
            for value, flip in [(0.5, False), (None, True), (0.1, False)]
        ]
        with patch.object(
            c, "neighbor_footprint_differences", return_value=entries
        ):
            maximum, parity = c.parent_footprints(None, [7, 2])
        npt.assert_equal(maximum, [0.5, np.nan])
        npt.assert_equal(parity, [True, False])

    def test_frame_identity(self):
        from spectre.Visualization import BeamCalibration as c

        args = ((4, 8), (13, 9), [0.25, 0.75], 4)
        digest = c._frame_digest(*args, 1.0, "first")
        self.assertNotEqual(c._frame_digest(*args, 1.0, "second"), digest)
        self.assertNotEqual(
            c._frame_digest(*args, np.nextafter(1.0, 2.0), "first"), digest
        )
        self.assertEqual(c._frame_digest(*args, 1.0, "first"), digest)

    def test_no_tracing_guard(self):
        """The guard raises on every tracing and initialization entry."""
        with fixtures.no_tracing():
            with self.assertRaises(AssertionError):
                ray_tracer.initialize(num_threads=1)
            from spectre.Visualization import BeamValidation

            with self.assertRaises(AssertionError):
                BeamValidation.execute_request(None, None, None)


def replace_fraction(rule, fraction):
    return dataclasses.replace(rule, fraction=fraction)


class PartialLookup:
    """A reference lookup missing the first 'num_missing' launches."""

    def __init__(self, lookup, num_missing):
        self.lookup = lookup
        self.num_missing = num_missing

    def get(self, launches):
        found, results = self.lookup.get(launches)
        found = np.array(found)
        found[: self.num_missing] = False
        return found, results

    def __getattr__(self, name):
        return getattr(self.lookup, name)


if __name__ == "__main__":
    unittest.main(verbosity=2)
