import unittest
from fractions import Fraction as F

import numpy as np

import search
import verify


class Heilbronn(unittest.TestCase):
    def test_exact_area(self):
        square = [(F(0), F(0)), (F(1), F(0)), (F(1), F(1)), (F(0), F(1))]
        self.assertEqual(verify.min_area(square), F(1, 2))

    def test_aligned_points_have_zero_area(self):
        self.assertEqual(verify.min_area([(F(0), F(0)), (F(1, 3), F(1, 3)), (F(1), F(1))]), 0)

    def test_improve_never_loses_and_stays_inside(self):
        rng, t = np.random.default_rng(0), search.triples(8)
        for _ in range(5):
            p = rng.random((8, 2))
            q, value = search.improve(p, t)
            self.assertGreaterEqual(value, np.abs(search.signed_areas(p, t)).min())
            self.assertAlmostEqual(value, np.abs(search.signed_areas(q, t)).min())
            self.assertTrue(((q >= 0) & (q <= 1)).all())

    def test_finds_the_proven_optimum_for_six_points(self):
        rng, t = np.random.default_rng(1), search.triples(6)
        best = max(search.improve(rng.random((6, 2)), t)[1] for _ in range(40))
        self.assertAlmostEqual(best, 1 / 8, places=9)

    def test_annealing_keeps_the_symmetry(self):
        p = np.zeros((8, 2))
        search.load_anneal()(8, 2, 0, 20000, 1, search.target(8), 0.1, 1, p.ctypes.data)
        turned = np.column_stack([1 - p[:, 1], p[:, 0]])
        for q in turned:
            self.assertLess(np.abs(p - q).sum(axis=1).min(), 1e-5)


if __name__ == "__main__":
    unittest.main()
