"""Numerical regression for behavior-preserving kinetic hot-path optimizations."""
import unittest
import numpy as np
from mixture_kinetics import MixtureSlab


class RefactorHotPaths(unittest.TestCase):
    def test_cell_populations_equal_global_property(self):
        rng = np.random.default_rng(7021)
        obj = MixtureSlab.__new__(MixtureSlab)
        obj.P = rng.random((12, 7, 9, 5))
        for z in range(obj.P.shape[0]):
            np.testing.assert_array_equal(obj.P[z].sum(axis=(1, 2)), obj.n[z])

    def test_poisson_stencil_cached_but_density_remains_live(self):
        obj = MixtureSlab.__new__(MixtureSlab)
        obj.cells = 6
        obj.dz = 0.01
        obj.cfg = {'electric_field': {'mode': 'poisson',
                                      'left_potential_V': 0., 'right_potential_V': 0.}}
        obj.bound = {'kind': 'vacuum'}
        obj.charges = np.array([1.])
        obj.P = np.full((6, 1, 1, 1), 1e13)
        obj.F = np.zeros((6, 2, 2))
        before = obj.field_E()
        matrix = obj._poisson_band
        obj.P *= 2
        after = obj.field_E()
        self.assertIs(matrix, obj._poisson_band)
        np.testing.assert_allclose(after, before*2, rtol=1e-12, atol=1e-9)

if __name__ == '__main__':
    unittest.main()
