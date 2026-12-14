"""B188 reduced algebra and finite-cap moment repair checks; not a GR simulation."""
import unittest
import math
import numpy as np
import sympy as sp


class B188(unittest.TestCase):
    def test_affine_high_degree(self):
        # Homogeneous anisotropic affine metric with constant lapse/shift profiles.
        # h=eps**(1/4), t=s*h**4. Work with the scaled orthonormal residual h²R.
        h, A = sp.symbols('h A', real=True)
        R = sp.Rational
        s, H, b, kappa = R(2, 5), R(3, 4), R(1, 3), R(5, 7)
        w = [R(1, 3), -R(1, 2), R(2, 3)]
        B = [R(2), R(-3), R(1)]
        # Four species, arbitrary one-cell jet along a common incoming amplitude.
        q = sp.Matrix([1, -2, 3, 1])*A
        z = sp.Matrix([2, 1, -1, 3])
        g = [A*sp.Matrix(x) for x in ([2, -1, 1, 3], [1, 2, -2, 1], [-1, 3, 1, 2])]
        gz = [sp.Matrix(x) for x in ([1, 0, -2, 1], [0, 2, 1, -1], [3, -1, 0, 1])]
        def coeff(expr, n):
            return sp.expand(expr).coeff(h, n)
        def cut(expr):
            p = sp.Poly(sp.expand(expr), h)
            return sp.expand(sum(v*h**i[0] for i, v in p.terms() if i[0] <= 4))
        def dot(a, b):
            return cut(a.dot(b))
        def potential(v):
            # Generic cubic and quartic species self-terms, plus a mixed quartic.
            return sum((i+1)*x*x/2 + x**3/7 + x**4/5 for i, x in enumerate(v)) + v[0]**2*v[1]**2/9
        invN = 1-h*h*s*b+h**4*s*s*b*b
        invN3 = 1-3*h*h*s*b+6*h**4*s*s*b*b
        K = [cut((H+s*h*h*Bi/2)*invN) for Bi in B]
        dK = [cut((Bi/2-H*b)*invN3) for Bi in B]  # h² normal derivative of K
        Gnn = cut(h*h*sum(K[i]*K[j] for i in range(3) for j in range(i+1,3)))
        Gs = []
        for i in range(3):
            j, l = [j for j in range(3) if j != i]
            Gs.append(cut(-dK[j]-dK[l]-h*h*(K[j]**2+K[l]**2+K[j]*K[l])))
        v = (z-h**3*s*sum((w[i]*g[i] for i in range(3)), sp.zeros(4,1)))*invN
        v = v.applyfunc(cut)  # h times normal velocity
        gf = [(g[i]+s*h**3*gz[i])*(1-H*s*h**4) for i in range(3)]
        X = dot(v,v)
        Y = h*h*sum(x.dot(x) for x in gf)
        Y = cut(Y)
        U = cut(h*h*potential(q+s*h**3*z))
        J = [cut(h*dot(v, x)) for x in gf]
        S = [[cut(h*h*dot(gf[i],gf[j])) for j in range(3)] for i in range(3)]
        normal = cut(Gnn-kappa*((X+Y)/2+U))
        spatial = [[cut((Gs[i] if i==j else 0)-kappa*(S[i][j]+((X-Y)/2-U if i==j else 0))) for j in range(3)] for i in range(3)]
        mixed = [-kappa*j for j in J]
        # Prepoint with identical leading spatial record and normal initial geometry.
        X0 = z.dot(z)
        Y0 = h*h*sum(x.dot(x) for x in g)
        U0 = h*h*potential(q)
        normal0 = 3*H**2*h*h-kappa*((X0+Y0)/2+U0)
        spatial0 = [[(coeff(Gs[i],0) if i==j else 0)-kappa*(h*h*g[i].dot(g[j])+((X0-Y0)/2-U0 if i==j else 0)) for j in range(3)] for i in range(3)]
        mixed0 = [-kappa*h*z.dot(x) for x in g]
        for beta in [R(0),R(1,5),R(-1,2)]:
            def norm(n, p, m):
                return cut(n*n+sum(x*x for row in p for x in row)-2*sum(x*x for x in m)-beta*(-n+sum(p[i][i] for i in range(3)))**2)
            difference = cut((1+h*h*s*b+3*H*s*h**4)*norm(normal,spatial,mixed)-norm(normal0,spatial0,mixed0))
            self.assertEqual(sp.Poly(coeff(difference,2),A).degree(),0)
            self.assertLessEqual(sp.Poly(coeff(difference,3),A).degree(),1)
            self.assertLessEqual(sp.Poly(coeff(difference,4),A).degree(),4)

    def test_fixed_cap_exact_moment_repair(self):
        # A reduced one-dimensional confining spectral comparator. Exact finite
        # Hermitian linear algebra in a large oscillator Galerkin representation.
        n = 40
        a = np.diag(np.sqrt(np.arange(1,n)),1)
        q = (a+a.T)/np.sqrt(2)
        p = (a-a.T)/(1j*np.sqrt(2))
        H = (p@p+q@q)/2 + .05*np.linalg.matrix_power(q,4)
        _, v = np.linalg.eigh(H)
        W = [np.eye(n)] + [np.linalg.matrix_power(q,k) for k in range(1,5)] + [p@p]
        C = [np.linalg.matrix_power(q,6), np.linalg.matrix_power(q,6)+.03*np.linalg.matrix_power(q,8)]
        # Real Hermitian subspace suffices here; construct D0 in full cap.
        W = [x.real for x in W]
        C = [x.real for x in C]
        def remove(x, ws):
            G = np.array([[np.trace(a@b) for b in ws] for a in ws])
            m = np.array([np.trace(x@a) for a in ws])
            return x-sum(t*w for t,w in zip(np.linalg.solve(G,m),ws))
        D0 = np.zeros((n,n))
        for i in range(7):
            alpha = .4*(i-3)/np.sqrt(2)
            psi = np.array([alpha**j/np.sqrt(float(math.factorial(j))) for j in range(n)])
            psi /= np.linalg.norm(psi)
            D0 += (-1)**i*math.comb(6,i)*np.outer(psi,psi)
        D0 = remove(D0,W)
        for x in W:
            self.assertAlmostEqual(np.trace(D0@x),0,places=7)
        for x in C:
            self.assertGreater(np.trace(D0@x),1)
        # Apply a *fixed* smaller cap right inverse to exact moment errors.
        # Work in energy coordinates to implement spectral compression.
        V = v.real
        self.assertLess(np.linalg.norm(v.imag),1e-10)
        We = [V.T@x@V for x in W]
        Ce = [V.T@x@V for x in C]
        De = V.T@D0@V
        L0 = 8
        small = [x[:L0,:L0] for x in We]
        gram = np.array([[np.trace(x@y) for y in small] for x in small])
        self.assertGreater(np.linalg.eigvalsh(gram)[0],1e-6)
        L = 16
        D = De[:L,:L].copy()
        m = np.array([np.trace(D@x[:L,:L]) for x in We])
        D[:L0,:L0] -= sum(t*x for t,x in zip(np.linalg.solve(gram,m),small))
        self.assertLess(max(abs(np.trace(D@x[:L,:L])) for x in We),1e-6)
        self.assertGreater(min(np.trace(D@x[:L,:L]) for x in Ce),0)
        vals, u = np.linalg.eigh(D)
        plus = (u*np.maximum(vals,0))@u.T
        minus = (u*np.maximum(-vals,0))@u.T
        self.assertGreater(np.trace(plus),0)
        self.assertAlmostEqual(np.trace(plus),np.trace(minus),places=7)
        self.assertLess(np.linalg.norm(plus@minus),1e-7)
        for x in We:
            self.assertAlmostEqual(np.trace((plus-minus)@x[:L,:L]),0,places=6)


if __name__ == '__main__':
    unittest.main()
