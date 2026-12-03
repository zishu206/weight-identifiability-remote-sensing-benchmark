# -*- coding: utf-8 -*-
"""Unit and configuration tests for the teacher-review correction layer."""
from pathlib import Path
import json
import sys
import unittest
import numpy as np

HERE = Path(__file__).resolve().parent
BASELINE = HERE.parents[1] / "analysis" / "baseline"
sys.path.insert(0, str(BASELINE))
from experiment_lib import (alignment_metrics, clean_response, make_splits,
                            positive_normalize)
from scipy.special import expit
from teacher_review_experiments import balanced_min_offset

CFG = json.loads((BASELINE / "baseline_config.json").read_text(encoding="utf-8"))


class PositiveNormalizeTests(unittest.TestCase):
    def test_l1_sum(self):
        np.testing.assert_allclose(positive_normalize([1, -2, 3]), [0.25, 0, 0.75])
    def test_zero(self):
        self.assertTrue(np.isnan(positive_normalize([0, 0])).all())
    def test_all_negative(self):
        self.assertTrue(np.isnan(positive_normalize([-1, -2])).all())
    def test_nan_input(self):
        self.assertTrue(np.isnan(positive_normalize([1, np.nan])).all())
    def test_invalid_alignment_not_finite(self):
        result = alignment_metrics(positive_normalize([-1, -2]), np.array([0.5, 0.5]))
        self.assertTrue(np.isnan(result["alignment_rmse"]))
        self.assertTrue(np.isnan(result["alignment_cosine"]))


class BranchBalanceTests(unittest.TestCase):
    def test_tie_free_closest_active_fraction(self):
        differences = np.array([-0.7] * 10 + [-0.68] * 50 + [-0.6] * 40)
        delta = balanced_min_offset(differences, 0.25)
        active_fraction = np.mean(differences < delta)
        self.assertAlmostEqual(active_fraction, 0.10)
        self.assertEqual(np.sum(np.isclose(differences, delta)), 0)


class FrozenConfigurationTests(unittest.TestCase):
    def test_weight_and_power_vectors(self):
        self.assertEqual(len(CFG["true_weights"]), 13)
        self.assertAlmostEqual(sum(CFG["true_weights"]), 1.0)
        self.assertEqual(CFG["additive_powers"], [1.0, 0.5, 1.5, 2.0, 1.0, 0.5, 1.5, 2.0, 1.0, 0.5, 1.5, 2.0, 1.0])
        self.assertEqual(CFG["core"]["spatial_block_tiles"], 4)
        self.assertEqual(CFG["models"]["bp"]["n_iter_no_change"], 25)
        self.assertEqual(CFG["models"]["bp"]["tol"], 1e-5)
        self.assertEqual(CFG["models"]["constrained"]["ftol"], 1e-12)
    def test_response_functions(self):
        rng = np.random.default_rng(7)
        X = rng.uniform(0.05, 0.95, size=(20, 13))
        w = np.asarray(CFG["true_weights"])
        np.testing.assert_allclose(clean_response("linear", X, CFG), X @ w)
        np.testing.assert_allclose(clean_response("monotonic_logistic", X, CFG),
                                   expit((X @ w - 0.64) / 0.05))
        np.testing.assert_allclose(clean_response("nonlinear_additive", X, CFG),
                                   (X ** np.asarray(CFG["additive_powers"])) @ w)
        extra = np.stack([X[:, i] * X[:, j] for i, j in CFG["interaction_columns"]], axis=1)
        np.testing.assert_allclose(clean_response("interaction", X, CFG),
                                   X @ w + extra @ np.asarray(CFG["interaction_coefficients"]))
        np.testing.assert_allclose(clean_response("noncompensatory_min", X, CFG),
                                   0.5 * X @ w + 0.5 * np.minimum(X[:, 0], X[:, 8]))
    def test_spatial_blocks_are_four_by_four(self):
        GR = np.arange(16)
        GC = np.arange(16)
        _, tiles = make_splits(GR, GC, "spatial_block", {"train": 10, "validation": 5, "test": 5}, 11, 4)
        self.assertFalse(tiles["train"] & tiles["test"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
