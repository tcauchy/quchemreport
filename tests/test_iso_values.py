"""Iso-values of the 3D pictures (scene_3d.iso_values): one sign only, and the same values as the
former code for two signs.

Moved from tests/test_corrections_revue2.py (code review of 19/11/2026) on 07/12/2026 (audit point E4: test files named after a review
split by feature); the tests are unchanged.
"""
import unittest

import numpy as np

from quchemreport.visualization_engine.scene_3d import iso_values


class CutOffTest(unittest.TestCase):
    def test_single_sign(self):
        # 1s orbital of an atom / sigma_g of H2: no negative values, no negative iso-surface
        x = np.linspace(-3, 3, 30)
        X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
        data = np.exp(-(X**2 + Y**2 + Z**2))
        cut_p, cut_n = iso_values(data, 20)
        self.assertIsNone(cut_n)
        self.assertGreater(cut_p, 0)
        self.assertIsNone(iso_values(-data, 20)[0])

    def test_two_signs_unchanged(self):
        # same values as the former code for the usual case
        data = np.random.default_rng(1).standard_normal(5000) ** 3
        p, n = np.sort(data[data > 0]), np.sort(-data[data < 0])
        cp, cn = np.cumsum(p), np.cumsum(n)
        old = (p[cp / cp[-1] * 100. >= 70.][0], -n[cn / cn[-1] * 100. >= 70.][0])
        self.assertEqual(iso_values(data, 30), old)
