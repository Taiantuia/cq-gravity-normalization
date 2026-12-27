"""Labelled mixtures, commuting effects and physical trace reconstruction."""
import unittest

import numpy as np


class ReviewClarifications(unittest.TestCase):
    def test_normalizing_labelled_output(self):
        # A diagonal filter with a normalized output for each basis state.
        K = np.diag([1., .5])
        labels = [np.diag(p) for p in ([1., 0.], [0., 1.])]
        blocks = np.array([K @ rho @ K.T / 2 for rho in labels])
        weights = np.trace(blocks, axis1=1, axis2=2)
        joint = blocks / weights.sum()
        separate = blocks / weights[:, None, None] / 2
        np.testing.assert_allclose(joint.sum(axis=0), np.diag([.8, .2]))
        np.testing.assert_allclose(separate.sum(axis=0), np.eye(2)/2)

    def test_commuting_effects_allow_distinct_conditional_outputs(self):
        # A two-outcome measurement resolving a degenerate energy block.
        H = np.diag([0., 0., 2.])
        F = np.array([[.5, .2, 0.], [.2, .5, 0.], [0., 0., .6]])
        states = np.array([[.5, .5, sign/np.sqrt(2)] for sign in (1, -1)])
        for effect in (F, np.eye(3)-F):
            np.testing.assert_allclose(effect@H, H@effect)
            w, V = np.linalg.eigh(effect)
            amplitudes = states @ ((V*np.sqrt(w))@V.T)
            probs = (amplitudes**2).sum(axis=1)
            self.assertAlmostEqual(*probs)
            post = [np.outer(a, a)/p for a, p in zip(amplitudes, probs)]
            self.assertGreater(np.linalg.norm(post[0]-post[1]), .5)

    def test_unit_ratios_certify_equality_without_identifying_gram(self):
        e, f = np.eye(2)
        probes = [e, f, e+f, e+1j*f]
        def readings(M):
            return np.array([np.vdot(v, M@v).real for v in probes])
        def recover(q):
            a, d, x, y = q
            z = (x-a-d + 1j*(a+d-y))/2
            return np.array([[a, z], [z.conjugate(), d]])
        # Distinct Gram matrices, each with B=G, have the same unit ratios.
        for G in (np.eye(2), np.array([[2., .25+.2j], [.25-.2j, 1.]])):
            B = G.copy()
            ratios = readings(B)/readings(G)
            np.testing.assert_allclose(ratios, 1.)
            np.testing.assert_allclose(recover(readings(G)), G)
            np.testing.assert_allclose(recover((ratios-1)*readings(G)), 0.)
            # A purely imaginary off-diagonal changes only the fourth ratio.
            B = B + np.array([[0., .05j], [-.05j, 0.]])
            ratios = readings(B)/readings(G)
            np.testing.assert_allclose(ratios[:3], 1.)
            self.assertLess(ratios[3], 1.)
            np.testing.assert_allclose(recover((ratios-1)*readings(G)), B-G, atol=1e-14)
