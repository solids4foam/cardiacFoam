# SPDX-License-Identifier: GPL-3.0-or-later
"""Decision checks for the resident calibration pipeline."""
import unittest
from benchmark_ionic_execution import recommendation


class RecommendationTests(unittest.TestCase):
    def test_consistent_margin_selects_configuration(self):
        result = recommendation({"cpu": [10, 11, 10], "separate": [8, 8, 9], "fused": [5, 5, 6]}, 0.03)
        self.assertEqual(result["provisional_choice"], "fused")
        self.assertFalse(result["solver_confirmed"])

    def test_small_margin_keeps_selection_unresolved(self):
        result = recommendation({"cpu": [1, 1, 1], "separate": [1.01, 1.01, 1.01], "fused": [1.02, 1.02, 1.02]}, 0.03)
        self.assertIsNone(result["provisional_choice"])

    def test_one_candidate_does_not_claim_a_comparison(self):
        result = recommendation({"cuda/1": [1, 1, 1]}, 0.03)
        self.assertIsNone(result["provisional_choice"])

    def test_pair_disagreement_rejects_median_winner(self):
        result = recommendation({"cpu": [10, 10, 10], "separate": [8, 8, 8], "fused": [5, 5, 9]}, 0.03)
        self.assertEqual(result["fastest_measured"], "fused")
        self.assertIsNone(result["provisional_choice"])


if __name__ == "__main__":
    unittest.main()
