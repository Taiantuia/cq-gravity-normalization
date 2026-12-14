"""B189 annular moments and pure spectral-code correction; reduced tests."""
import math
import unittest
import numpy as np
import sympy as sp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import root


class B189(unittest.TestCase):
    def test_annular_moment_extrapolation(self):
        # Central even moments of any one radial packet are arbitrary;
        # five rational annular scales kill all nonconstant moments <=8.
        d = [sp.Rational(1, 3**j) for j in range(5)]
        w = sp.Matrix([[x**(2*p) for x in d] for p in range(5)]).inv()*sp.Matrix([1,0,0,0,0])
        self.assertTrue(all(2*d[j+1] < d[j] for j in range(4)))
        mu = [1, sp.Rational(4,3), sp.Rational(9,4), sp.Rational(16,5), sp.Rational(25,6)]
        for k in range(9):
            q = sp.Rational(7,5)
            val = sum(wj*sum(sp.binomial(k,2*p)*q**(k-2*p)*dj**(2*p)*mu[p]
                             for p in range(k//2+1)) for dj,wj in zip(d,w))
            self.assertEqual(sp.simplify(val-q**k),0)

    def test_pure_code_spectral_correction(self):
        # A real one-dimensional lattice analog with quartic confinement.
        # Grid-aligned disjoint smooth packets and exact sixth differences.
        step = .02
        x = np.arange(-6,6+step/2,step)
        n = len(x)
        diag = np.full(n,2/step**2)
        off = np.full(n-1,-1/step**2)
        def kinetic(v):
            out = diag*v
            out[:-1] += off*v[1:]
            out[1:] += off*v[:-1]
            return out
        def apply(v):
            return np.stack([v,x*x*v,x**4*v,kinetic(v)],axis=1)
        # Equal-amplitude compact, disjoint packets; parity singlets.
        u = np.zeros(n); v = np.zeros(n)
        mass = 32
        for i in range(7):
            xc = .8*(i-3)
            a = (x-xc)/.34
            p = np.zeros(n)
            mask = np.abs(a)<1
            p[mask] = np.exp(-1/(1-a[mask]**2))
            p /= np.linalg.norm(p)
            coef = math.sqrt(math.comb(6,i)/mass)
            if i%2==0:
                u += coef*p
            else:
                v += coef*p
        target = u@apply(u)
        self.assertLess(np.max(np.abs(v@apply(v)-target)),1e-9)
        self.assertLess(np.max(np.abs(u@apply(v))),1e-12)
        # Dual directions for real Hermitian constraints, disjoint at the limit.
        au,av=apply(u),apply(v)
        du=au@np.linalg.inv(au.T@au)
        dv=av@np.linalg.inv(av.T@av)
        self.assertLess(np.max(np.abs(du.T@au-np.eye(4))),1e-10)
        self.assertLess(np.max(np.abs(dv.T@av-np.eye(4))),1e-10)
        self.assertLess(np.max(np.abs(du.T@av)),1e-12)
        gap0 = math.factorial(6)*.8**6/mass
        self.assertAlmostEqual(u@(x**6*u)-v@(x**6*v),gap0,places=9)
        # Project onto the first 100 energy eigenstates, then solve all real
        # compression equations, including each diagonal value and offdiagonal.
        ev,V=eigh_tridiagonal(diag/2 + x*x/2+.03*x**4,off/2,select='i',select_range=(0,99))
        def project(a): return V@(V.T@a)
        up,vp,dup,dvp=map(project,(u,v,du,dv))
        def columns(t):
            return up+dup@t[:4]+dvp@t[8:], vp+dvp@t[4:8]
        def F(t):
            a,b=columns(t)
            return np.r_[a@apply(a)-target,b@apply(b)-target,a@apply(b)]
        sol=root(F,np.zeros(12),tol=1e-11)
        self.assertLess(np.max(np.abs(F(sol.x))),1e-8)
        a,b=columns(sol.x)
        self.assertLess(np.linalg.norm(V@(V.T@a)-a),1e-10)
        self.assertLess(np.linalg.norm(V@(V.T@b)-b),1e-10)
        self.assertGreater(a@(x**6*a)-b@(x**6*b),.9*gap0)
        self.assertGreater(a@((x**6+.03*x**8)*a)-b@((x**6+.03*x**8)*b),.9*gap0)
        self.assertLess(abs(a@b),1e-9)
        self.assertLess(abs(a@a-1),1e-9)
        self.assertLess(abs(b@b-1),1e-9)


if __name__=='__main__':
    unittest.main()
