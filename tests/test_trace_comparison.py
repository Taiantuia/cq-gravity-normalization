"""Finite checks for the trace, calibration and oscillator calculations."""
from fractions import Fraction as Q
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigvalsh
from scipy.optimize import brentq


I = np.eye(2)
Z = np.diag([1., -1.])
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])


def power(matrix, exponent):
    w, u = np.linalg.eigh(matrix)
    assert np.min(w) > 0
    return (u * w**exponent) @ u.conj().T


def defect(effect, gram):
    # Independent generalized eigensolver, with no explicit inverse.
    low, high = eigvalsh(effect, gram)
    assert low > 0
    return (high-low)/(high+low)


class PhysicalTrace(unittest.TestCase):
    def test_noncommuting_pairing_comparison(self):
        D = 2*I + .9*Z + .3*Y
        H = .7*X - .2*Y
        L = .2*Z + .4*X + 1.3*I
        self.assertGreater(np.linalg.norm(D@H-H@D), 1)
        target = np.linalg.norm(D+L-H-np.trace(D+L-H)*I/2, 2)
        errors = []
        for r in (.01, .001, .0001):
            G = I+r*H
            B = I+r*(D+L)+r**1.5*X
            errors.append(abs(defect(B, G)/r-target))
            for scale in (.001, 12.):
                self.assertAlmostEqual(defect(scale*B, G), defect(B, G))
        self.assertLess(errors[-1], .2*errors[0])
        self.assertLess(errors[-1], .005)

    def test_equal_diagonals_do_not_imply_completeness(self):
        # A purely imaginary off-diagonal also evades the real superposition.
        G = I+.08*X
        B = G+.04*Y
        for v in (I[0], I[1], I[0]+I[1]):
            self.assertAlmostEqual(np.vdot(v, (B-G)@v), 0)
        v = I[0]+1j*I[1]
        self.assertAlmostEqual(np.vdot(v, (B-G)@v), .08)
        self.assertGreater(defect(B, G), .039)

    def test_relative_cancellation(self):
        for r in (.01, .001, .0001):
            E = I+r*(.9*Z + .5*X)
            self.assertAlmostEqual(defect(E, I)/r, np.hypot(.9, .5))
            self.assertAlmostEqual(defect(E, E), 0)
            G = I+r*.5*X
            self.assertAlmostEqual(defect(E-r*.9*Z, G), 0)
            # Fixing only the diagonal leaves an O(r) off-diagonal.
            self.assertAlmostEqual(defect(E-r*.9*Z, I)/r, .5)


class Calibration(unittest.TestCase):
    def test_distinct_separators(self):
        # Units c = F = k^2 = 1. Use exact arithmetic at the coefficient level.
        for beta in (Q(-3), Q(0), Q(1, 6), Q(249, 1000)):
            for p, z in ((Q(-7), Q(5)), (Q(0), Q(1)), (Q(2), Q(3))):
                a = (6*beta-1)*p/3 + (1-4*beta)*z/2
                b = 2*(1-4*beta)*(z-p)
                self.assertEqual(6*a + (6*beta-1)*b/(1-4*beta), z)
                self.assertEqual(6*a - Q(3, 2)*b, p)
                self.assertEqual(-12 + 6*Q(3, 2), -3)

    def test_common_and_record_dependent_corrections(self):
        # Simulated leading effects with Delta B = x and Delta Pi = -3.
        # Choosing different rotation axes tests noncommuting square roots.
        x = np.array([-.8, .25, 1.3])
        nu = np.array([.15, .55, .30])
        mean = nu@x
        var = nu@((x-mean)**2)
        kappa = 1.7
        pressure = -.5*X-1.5*Z
        for r in (.01, .001, .0001):
            bare = [I+r*(a*Z+(.4+a*a)*Y+.3*X) for a in x]
            common = power(sum(w*g for w,g in zip(nu, bare)), -.5)
            average = np.zeros((2,2), complex)
            raw = average.copy()
            moment = average.copy()
            for a,w,g in zip(x,nu,bare):
                raw += w*a*(common@g@common)
                goal = I + r*(a-mean)*kappa**2*pressure/var
                amp = power(g,.5) @ power(g,-.5) @ power(goal,.5)
                out = amp.conj().T @ amp
                average += w*out
                moment += w*a*out
            self.assertAlmostEqual(((raw[0,0]-raw[1,1])/r).real, 2*var, delta=.03*r)
            np.testing.assert_allclose(average,I,atol=5e-14)
            np.testing.assert_allclose((moment-mean*I)/(r*kappa**2),pressure,
                                       atol=1e-10,rtol=0)


class StationaryPhasePair(unittest.TestCase):
    def test_one_dimensional_stationary_record(self):
        # Direct integral of the two new phase partners, omega = c = 1.
        z,wz = leggauss(144)
        z,wz = 6*z,6*wz
        s = z*z/2
        stationary = brentq(lambda x: wz@((s-x)*np.exp(-(s-x)**2)), 0, 3)
        mass = wz@np.exp(-(s-stationary)**2)
        y,wy = leggauss(180)
        y,wy = 10*y[:,None],10*wy
        target = (3+7*np.sqrt(6))/8
        errors = []
        for r in (.02,.005,.00125):
            q = y-r**1.5*z
            V = q*q/2
            phi0 = np.exp(-V)/np.pi**.25
            phi2 = (2*q*q-1)*phi0/np.sqrt(2)
            phi4 = (4*q**4-12*q*q+3)*phi0/np.sqrt(24)
            kernel = np.exp(-(s-stationary+r*V)**2+1j*r*s-1j*r*r*V)/mass
            plus,minus = (wy@np.abs((kernel*(phi0+sign*np.sqrt(2)*phi2+phi4)/2)@wz)**2
                          for sign in (1,-1))
            self.assertLess(plus,minus)
            errors.append(abs((minus-plus)/(plus+minus)/r**2-target))
        self.assertLess(errors[-1], .01)
        self.assertLess(errors[-1], .15*errors[0])


if __name__ == "__main__":
    unittest.main()
