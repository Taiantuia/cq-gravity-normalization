"""Oscillator energy readout and three-point reference weights in Section 3."""
import unittest
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.polynomial.legendre import leggauss
from scipy.special import erfc, eval_hermite


def three_records(r, c=1., omega=1., n=2):
    """Reference weights multiply the squared norms of the undivided filters."""
    t = 4*c*r*omega
    b = np.expm1(t*t/(8*c))
    den = 6+4*b+b*b
    p = 2/den
    # cosh(ta) - 1 = (A-1)(A^2+2A+3)/2 with A = 1+b.
    a = 2*np.arcsinh(np.sqrt(b*den/4))/t
    offsets = np.array([-a, 0., a])
    mu = np.array([p/2, 1-p, p/2])*np.exp(2*c*offsets**2)
    return r*(n/2+2)*omega+offsets, mu


def direct_pair(r, order=14):
    """Two oscillators, omega=c=1. Integrate direct prepoint amplitudes in polar z."""
    xi, mu = three_records(r)
    y, wy = hermgauss(order)
    y1, y2 = [w.reshape(-1, 1, 1) for w in np.meshgrid(y, y)]
    s, ws = leggauss(4*order)
    s = 5*(1+s[None, :, None])
    ang = np.arange(order+2)*2*np.pi/(order+2)
    q1 = y1-r**1.5*np.sqrt(2*s)*np.cos(ang)
    q2 = y2-r**1.5*np.sqrt(2*s)*np.sin(ang)
    V = (q1*q1+q2*q2)/2
    even = (1+eval_hermite(4, q1)/np.sqrt(384))/2
    middle = eval_hermite(2, q1)/4
    # Pull out the normalized ground-state factor at the output for Hermite integration.
    common = np.exp((y1*y1+y2*y2)/2-V+1j*(r*s-r*r*V))*5*ws[None, :, None]/ang.size
    traces = np.zeros(2)
    for x, w in zip(xi, mu):
        kernel = common*np.exp(-(s-x+r*V)**2)
        for j, column in enumerate([even+middle, even-middle]):
            amp = np.sum(kernel*column, axis=(1, 2))
            traces[j] += w*np.dot(np.outer(wy, wy).ravel(), abs(amp)**2)/np.pi
    return (traces[1]-traces[0])/traces.sum()/r


def limiting_coefficient():
    a = np.sqrt(3)/2
    xi = np.array([-a, 0., a])
    mu = np.array([1., 4., 1.])*np.exp(2*xi**2)
    mass = np.sqrt(np.pi)*erfc(-xi)/2
    return (1+np.sqrt(6))/2*np.dot(mu, mass*np.exp(-xi**2))/np.dot(mu, mass**2)


class EnergyReadout(unittest.TestCase):
    def test_energy_and_potential(self):
        # Include levels above 4 before forming V^2.
        lower = np.diag(np.sqrt(np.arange(1, 9)), 1)
        V = (lower+lower.T)@(lower+lower.T)/4
        states = np.zeros((9, 2))
        states[[0, 4], :] = .5
        states[2, :] = [1/np.sqrt(2), -1/np.sqrt(2)]
        np.testing.assert_allclose(states.T@states, np.eye(2), atol=1e-14)
        np.testing.assert_allclose(states.T@np.diag(np.arange(9)+.5)@states, 2.5*np.eye(2), atol=1e-14)
        np.testing.assert_array_equal(states[:, 0]**2, states[:, 1]**2)
        for op, target in [(V, (1+np.sqrt(6))/2), (V@V, (3+7*np.sqrt(6))/4)]:
            means = np.diag(states.T@op@states)
            self.assertAlmostEqual(means[0]-means[1], target)

    def test_channel_including_coherences(self):
        for c, omega, n in [(.7, 1.3, 1), (1., 1., 2), (2.1, .4, 5)]:
            for r in [.1, .01, .0001]:
                x, mu = three_records(r, c, omega, n)
                levels = omega*(n/2+np.array([0, 2, 4]))
                diag = np.exp(-c*(x[:, None]-r*levels)**2)
                target = np.exp(-c*r*r*(levels[:, None]-levels)**2/2)
                np.testing.assert_allclose(diag.T@(mu[:, None]*diag), target, rtol=1e-13)

    def test_direct_two_oscillator_integral(self):
        target = limiting_coefficient()
        coarse, fine = direct_pair(.02), direct_pair(.005)
        self.assertLess(abs(fine-target), .4*abs(coarse-target))
        self.assertLess(abs(fine-target), .01)
        self.assertAlmostEqual(fine, direct_pair(.005, 18), places=7)


if __name__ == '__main__':
    unittest.main()
