"""Unit tests for Bragg spacing and Scherrer domain-size formulas."""

import math
import unittest

from xrd_core.physics import scherrer, spacing


class PhysicsTests(unittest.TestCase):
    def test_bragg(self):
        self.assertAlmostEqual(spacing(60, 1.5406), 1.5406)
        self.assertAlmostEqual(spacing(90, 1.0), 1 / math.sqrt(2))

    def test_scherrer(self):
        beta, size = scherrer(60, 0.2, 1.5406, 0.9)
        self.assertAlmostEqual(beta, math.pi / 900)
        self.assertAlmostEqual(size, 45.866374, places=5)
        self.assertAlmostEqual(scherrer(60, 0.2, 1.5406, 0.45)[1], size / 2)
