"""Independent mathematical controls: general finite-data criterion, partial residual.
No simulation of a coupled gravitational constraint or actual apparatus.
"""
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.optimize import linprog, brentq
import sympy as sp


class Tests(unittest.TestCase):
    def test_source_blind_convex_quotient(self):
        # Diagonal finite model, moment = first coordinate q^2 (plus trace).
        # Constraint annihilator has one dimension. Compare LP optimum to
        # dual fixed two-state separator, then an atomic blind counterlaw.
        w = np.array([0., 1., 4.])
        u = np.array([0., 1., 16.])
        # rho+ = (3/4, 0, 1/4), rho- = (0,1,0)
        d = np.array([.75, -1., .25])
        self.assertAlmostEqual(d.sum(), 0.)
        self.assertAlmostEqual(d @ w, 0.)
        self.assertAlmostEqual(d @ u, 3.)
        b = np.stack([2*w + u, -3*w + 2*u, 9*w + .5*u])
        # distance of convex-hull B to span{I,w} in infinity norm
        # variables law[3], scalar, coefficient, t
        upper = np.column_stack([b.T, -np.ones(3), -w, -np.ones(3)])
        lower = np.column_stack([-b.T, np.ones(3), w, -np.ones(3)])
        opt = linprog([0,0,0,0,0,1], A_ub=np.r_[upper, lower], b_ub=np.zeros(6),
                      A_eq=[[1,1,1,0,0,0]], b_eq=[1],
                      bounds=[(0,None)]*3+[(None,None)]*2+[(0,None)],method='highs')
        self.assertTrue(opt.success)
        self.assertAlmostEqual(2*opt.fun, min(b@d), places=10)
        # A law with opposing coefficients cancels exactly in the quotient.
        b1=2*w+u; b2=-3*w-2*u
        self.assertAlmostEqual(d@((2*b1+b2)/3),0.)

    def test_partial_residual_exact_expansion(self):
        r,z,xi,q,c,a,d,e=sp.symbols('r z xi q c a d e', real=True)
        U=q**4+q**2
        R=-c*((xi-a*z*z-r*q*q)**2+d*(z*z/2+r*(U-e))**2)
        L=sp.Poly(R,r).nth(1)
        self.assertEqual(sp.simplify(L-(2*c*(xi-a*z*z)*q*q-c*d*z*z*(U-e))),0)
        def ell(F):
            return sp.expand(F.subs(q,2)-4*F.subs(q,1)+3*F.subs(q,0))
        self.assertEqual(ell(q**2),0)
        self.assertEqual(ell(U),12)
        self.assertEqual(sp.simplify(ell(L)+12*c*d*z*z),0)
        self.assertEqual(ell(L.subs(d,0)),0)
        # exact common even packet smoothing, second/fourth moments arbitrary
        m2,m4=sp.symbols('m2 m4')
        smoothed_U=U+(6*q*q+1)*m2+m4
        self.assertEqual(ell(smoothed_U),12)
        self.assertEqual(ell(q*q+m2),0)

    def test_partial_residual_quadrature_rate(self):
        # Actual one-dimensional rescaled ket on three smooth compact packets.
        # Symmetric supports not needed; same-width signed moment identity exact.
        # Match normal mean energy by plane-wave modulation (energies from grid).
        q=np.linspace(-1,3,1801); dx=q[1]-q[0]
        c,a,d=1.,.8,.7
        def make(center):
            t=(q-center)/.23; p=np.zeros_like(t); mask=abs(t)<1
            p[mask]=np.exp(-1/(1-t[mask]**2)); p/=np.sqrt(dx*np.dot(p,p));return p
        ps=[make(x) for x in (0,1,2)]
        U=q**4+q**2
        Es=[dx*(np.dot(np.gradient(p,dx),np.gradient(p,dx))/2+np.dot(U,p*p)) for p in ps]
        e0=max(Es)+1.
        boosts=[np.sqrt(2*(e0-e)) for e in Es]
        # Convolution via displacement quadrature in outgoing coordinates;
        # exact phase prepoint, direct smooth packet evaluation.
        y=np.linspace(-.6,2.6,2201); dy=y[1]-y[0]
        z=np.linspace(-5,5,701)
        for xi in (-1.1,.1,1.8):
            f=np.exp(-c*((xi-a*z*z)**2+d*z**4/4))
            m0=np.trapezoid(f,z); m=np.trapezoid(z*z*f,z)/m0
            predicted=-6*c*d*m # 2 ell(L)/4
            vals=[]
            for r in (.0005,.00025,.000125):
                qq=y[:,None]-r**1.5*z[None,:]; Uq=qq**4+qq**2
                L=2*c*(xi-a*z*z)*qq**2-c*d*z*z*(Uq-e0)
                L2=-c*(qq**4+d*(Uq-e0)**2)
                kernel=f[None,:]*np.exp(r*L+r*r*L2+1j*(r*z*z/2-r*r*Uq))/m0
                traces=[]
                for p,b in zip(ps,boosts):
                    center=(0,1,2)[len(traces)]
                    t=(qq-center)/.23
                    pin=np.zeros_like(qq); mask=abs(t)<1
                    pin[mask]=np.exp(-1/(1-t[mask]**2))
                    pin*=np.max(p)/np.exp(-1)
                    pin=pin*np.exp(1j*b*qq)
                    out=np.trapezoid(kernel*pin,z,axis=1)
                    traces.append(dy*np.sum(abs(out)**2))
                # Difference positive-sign state minus negative-sign state
                vals.append((.75*traces[0]-traces[1]+.25*traces[2])/r)
            print("xi",xi,"pred",predicted,"actual",vals)
            # Finite-step correction includes chosen high kinetic boost energy;
            # test decreasing error and final relative agreement, not exact limit.
            self.assertLess(abs(vals[-1]-predicted),abs(vals[0]-predicted))
            self.assertLess(abs(vals[-1]-predicted),.13*abs(predicted))

    def test_covariance_crossing_identity(self):
        c,k,K,P,m,v=sp.symbols('c k K P m v', positive=True)
        M=4*c*c*k*k*(v+2*(m-P)**2)-8*c*K*K*k
        D=4*c*c*k*P*(m-P)/3-M/6
        g=P-k*m/(1+k); gp=1-c*k*v/(2*K*K)
        self.assertEqual(sp.simplify(D-4*c*K*K*k/3*(gp+c*(1+k)*(m-P)*g/(K*K))),0)
        # Positive one-dimensional angular-quartic radial mixture, n=28.
        # n,k violate k(n-2)<6. Two positive angular sectors suffice as a control.
        n=28; k0=2.; a=np.array([.9,1.7]); weights=np.array([.3,.7])
        def moments(p):
            tilt=(1+k0)*p/2
            nums=[]
            for j in range(3):
                nums.append(sum(w*quad(lambda z:z**(n/2-1+j)*np.exp(-b*z*z+tilt*z),0,100,epsabs=1e-9)[0] for b,w in zip(a,weights)))
            m=nums[1]/nums[0]; return m,nums[2]/nums[0]-m*m
        def gfun(p): return p-k0*moments(p)[0]/(1+k0)
        root=brentq(gfun,0.,6.)
        for p in (root-.01,root+.01):
            m,var=moments(p); gp=1-k0*var/2
            self.assertGreater(gp+(1+k0)*(m-p)*gfun(p),0.)


if __name__=='__main__': unittest.main()
