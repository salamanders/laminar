"""Numerical controls for the linearized duct calculation (NumPy only)."""
import unittest

import numpy as np

from duct3d import Duct, solve, reduction


def at(z, speeds, x):
    return np.array([np.interp(x, z, f) for f in speeds.T])


class DuctTest(unittest.TestCase):
    def test_direct_solve(self):
        # Compare recursive elimination against a fully assembled short duct.
        a, b, c, left, right, rhs = Duct(5).blocks(220, .05)
        zero = np.zeros_like(a)
        matrix = np.block([[left, c, zero, zero, zero], [a, b, c, zero, zero],
                           [zero, a, b, c, zero], [zero, zero, a, b, c],
                           [zero, zero, zero, a, right]])
        reference = np.linalg.solve(matrix, np.vstack([rhs] + [rhs*0]*4))
        result = reduction(a, b, c, left, right, rhs, 2)
        np.testing.assert_allclose(result.reshape(reference.shape), reference, atol=1e-10)

    def test_resistance(self):
        for shape, ref in [('square', 56.91), ('hex', 60.22), ('circle', 64.)]:
            d = Duct(20, shape)
            self.assertLess(abs(d.f_re/ref-1), .02)

    def test_rotating_round_plug(self):
        # First no-slip azimuthal eigenmode in a circular duct convected at
        # constant axial speed; higher modes decay before the sampling window.
        re = 245.
        z, t, _, _, _ = solve(Duct(20, 'circle'), re, 9, plug=True)
        theoretical = (np.sqrt(re**2+4*(2*3.83170597)**2)-re)/2
        measured = np.log(at(z, t, 4)[2]/at(z, t, 10)[2])/6
        self.assertLess(abs(measured/theoretical-1), .05)

    def test_symmetry_and_balance(self):
        z, t, w, err, flux = solve(Duct(14, 'square'), 200.)
        self.assertLess(err, 1e-9)
        self.assertLess(flux, 1e-10)
        np.testing.assert_allclose(t[:, 0], t[:, 1], atol=1e-10)
        np.testing.assert_allclose(w[:, 0], w[:, 1], atol=1e-10)
        self.assertTrue(np.all(at(z, t, 10)[:4] < at(z, t, 2)[:4]))

    def test_staggered_shear_and_pressure(self):
        duct = Duct(12)
        a, b, c, *_ = duct.blocks(240., .05)
        m = duct.count
        np.testing.assert_allclose(b[:-m, -m:], -b[-m:, :-m].T)
        np.testing.assert_allclose(c[:-m, -m:], -a[-m:, :-m].T)
        # Give every free x-face unit transverse velocity on both planes.
        # At each interior cell the lift should be the centred dU/dx.
        u = np.zeros_like(duct.mask, dtype=float)
        u[duct.mask] = duct.base
        valid = np.roll(duct.mask, 1, 1) & np.roll(duct.mask, -1, 1)
        expected = (np.roll(u, -1, 1) - np.roll(u, 1, 1)) * (duct.n/2)
        nx = len(duct.faces[0][0])
        actual = (b+c)[-2*m:-m, :nx].sum(1)
        np.testing.assert_allclose(actual[valid[duct.mask]], expected[valid & duct.mask], atol=1e-12)

    def test_resolution_and_outlet(self):
        duct = Duct(14)
        def gains(level, length):
            z, t, w, _, _ = solve(duct, 250., levels=level, length=length)
            return np.r_[at(z, t, 10), at(z+z[0], w, 10)]
        ref = gains(9, 16)
        np.testing.assert_allclose(gains(10, 32), ref, rtol=.01, atol=.0001)
        np.testing.assert_allclose(gains(10, 16), ref, rtol=.02, atol=.0001)


if __name__ == '__main__':
    unittest.main()
