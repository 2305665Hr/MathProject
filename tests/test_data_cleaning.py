"""Validate repeated BP readings with the project's chosen method."""
import importlib.util
import math
import unittest
from pathlib import Path
import numpy as np

MODULE = Path(__file__).resolve().parents[1] / "01_data_cleaning.py"
spec = importlib.util.spec_from_file_location("nhanes_step1", MODULE)
step1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(step1)

class BPTests(unittest.TestCase):
    def test_excludes_first_scheduled_reading(self):
        mean, all_mean, n = step1.mean_bp(np.array([148., 138., 136., np.nan]), False)
        self.assertEqual((mean, n), (137., 3))
        self.assertAlmostEqual(all_mean, (148.+138.+136.)/3.)

    def test_missing_first_keeps_later_readings(self):
        mean, _, n = step1.mean_bp(np.array([np.nan, 130., 140., np.nan]), False)
        self.assertEqual((mean, n), (135., 2))

    def test_single_reading(self):
        mean, _, n = step1.mean_bp(np.array([125., np.nan, np.nan, np.nan]), False)
        self.assertEqual((mean, n), (125., 1))

    def test_zero_diastolic_mixed(self):
        mean, _, n = step1.mean_bp(np.array([0., 78., 80., np.nan]), True)
        self.assertEqual((mean, n), (79., 2))

    def test_zero_diastolic_all_zero(self):
        mean, _, n = step1.mean_bp(np.array([0., 0., np.nan, np.nan]), True)
        self.assertEqual((mean, n), (0., 2))

    def test_all_missing(self):
        mean, _, n = step1.mean_bp(np.array([np.nan]*4), False)
        self.assertTrue(math.isnan(mean))
        self.assertEqual(n, 0)

if __name__ == "__main__":
    unittest.main()
