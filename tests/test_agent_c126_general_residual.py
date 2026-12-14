"""C126 reduced controls: quadrature of declared ordinary-coordinate kernels.
Not a GR computation, continuum-limit proof, or physical record-law derivation.
"""
import unittest
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import eval_hermite, factorial
from numpy.polynomial.legendre import leggauss

C = 0.7
V = lambda q: q*q/2
X, W = leggauss(240)
Z, W = 7*X, 7*W


def law(xi):
    base = W*np.exp(-C*(xi-Z*Z/2)**2)
    return base/base.sum()


def coefficient(xi, ell, q):
    a = xi-Z*Z/2
    w = law(xi)
    return 2*C*(w@a)*V(q) + ell**2*q*q*((-C*(w@(Z*Z)))+2*C*C*(w@(a*a*Z*Z)))


def hermite(n, q):
    return eval_hermite(n,q)*np.exp(-q*q/2)/np.sqrt(np.sqrt(np.pi)*2**n*factorial(n))


def apply(r, xi, y, psi, ell=0., classical_x=0.):
    # epsilon=r^2, z=(y-q)/epsilon^(3/4)
    z = Z[None,:]
    q = y[:,None]-r**1.5*z
    a = xi-z*z/2
    residual = a-np.sqrt(r)*ell*q*z-r*V(q)
    # factor out the leading mass; use exponent difference to avoid double scaling
    exponent = -C*(residual*residual-a*a)
    phase = r*(1+classical_x)*z*z/2-r*r*(1-classical_x)*V(q)
    return (psi(q)*np.exp(exponent+1j*phase))@law(xi)


def norm2(y, psi):
    return np.trapezoid(abs(psi)**2,y)


def bump(q, a=.65):
    t = q/a
    out = np.zeros_like(t)
    mask = abs(t)<1
    out[mask] = np.exp(-1/(1-t[mask]**2))
    return out


class TestC126(unittest.TestCase):
    def test_odd_linear_exponent_square(self):
        y = np.linspace(-7,7,1801)
        psi = lambda q: hermite(0,q)
        xi, ell = -.35,.55
        target = 2*np.trapezoid(abs(psi(y))**2*coefficient(xi,ell,y),y)
        errors = []
        for r in [.04,.02,.01,.005]:
            measured=(norm2(y,apply(r,xi,y,psi,ell))-1)/r
            errors.append(abs(measured-target))
        self.assertLess(errors[-1],.02)
        self.assertLess(errors[-1],errors[0]/3)
        # Omitting X1^2/2 would give a distinct coefficient.
        z2 = law(xi)@(Z*Z)
        omitted = 2*np.trapezoid(abs(psi(y))**2*(2*C*(law(xi)@(xi-Z*Z/2))*V(y)-C*ell**2*y*y*z2),y)
        self.assertGreater(abs(target-omitted),.05)

    def test_fixed_spectral_pure_code_and_rate(self):
        n=8
        lowering=np.diag(np.sqrt(np.arange(1,n)),1)
        potential=(lowering+lowering.T)@(lowering+lowering.T)/4
        H=np.diag(np.arange(n)+.5)
        code=np.zeros((n,2))
        code[[0,4],0]=1/np.sqrt(2)
        code[[1,3],1]=1/np.sqrt(2)
        np.testing.assert_allclose(code.T@H@code,2.5*np.eye(2),atol=1e-13)
        v=code.T@potential@code
        np.testing.assert_allclose(v,np.diag([1.25,1.25+np.sqrt(6)/4]),atol=1e-13)
        y=np.linspace(-9,9,2001)
        psi1=lambda q:(hermite(0,q)+hermite(4,q))/np.sqrt(2)
        psi2=lambda q:(hermite(1,q)+hermite(3,q))/np.sqrt(2)
        for xi in [-1.,-.3,0.]:
            b=2*C*(law(xi)@(Z*Z/2-xi))
            errors=[]
            for r in [.02,.01,.005]:
                w1=norm2(y,apply(r,xi,y,psi1))
                w2=norm2(y,apply(r,xi,y,psi2))
                observed=(w1-w2)/(w1+w2)/r
                errors.append(abs(observed-b*np.sqrt(6)/4))
            self.assertLess(errors[-1],.04)
            self.assertLess(errors[-1],errors[0]/2)

    def test_unprojected_consistent_history_products(self):
        # Numerical integration over all intermediate grid nodes, with
        # spline interpolation for the off-grid shifts, no code projection.
        y=np.linspace(-5,6,1601)
        d=2.
        f=bump(y)
        scale=1/np.sqrt(norm2(y,f))
        psi0=scale*f*np.exp(1j*d*y)
        psid=scale*bump(y-d)
        theta=.24
        errors=[]
        for r in [.04,.02,.01]:
            n=int(np.floor(theta/r+1e-10))
            fields=[psi0.copy(),psid.copy()]
            acc=0.; x=0.; s=0.
            for j in range(n):
                xi=-.4 if j%2 else -.1
                s+=r*2*C*(law(xi)@(Z*Z/2-xi))
                for i,arr in enumerate(fields):
                    spline=CubicSpline(y,arr,extrapolate=False)
                    func=lambda q:np.nan_to_num(spline(q),nan=0.)
                    fields[i]=apply(r,xi,y,func,classical_x=x)
                # mass M=1, epsilon=r^2
                x+=r*r*acc+0.5*r**3*xi
                acc+=r*xi
            actual=[norm2(y,a) for a in fields]
            predicted=[norm2(y,a*np.exp(-s*V(y))) for a in [psi0,psid]]
            self.assertGreater((actual[0]-actual[1])/sum(actual),.1)
            errors.append(max(abs(np.array(actual)-predicted)))
            self.assertLessEqual(abs(x),.5*theta**2*r+1e-12)
        self.assertLess(errors[-1],.04)
        self.assertLess(errors[-1],errors[0]/2)

    def test_countercontrol_blind_compact_mixture(self):
        coef=lambda xi:2*C*(law(xi)@(xi-Z*Z/2))
        x0,x1=0.,3.
        b0,b1=coef(x0),coef(x1)
        self.assertLess(b0,0)
        self.assertGreater(b1,0)
        w=b1/(b1-b0)
        self.assertAlmostEqual(w*b0+(1-w)*b1,0.)
        y=np.linspace(-8,8,1801)
        p1=lambda q:hermite(0,q)
        p2=lambda q:hermite(2,q)
        vals=[]
        for r in [.04,.02,.01,.005]:
            weights=[w*norm2(y,apply(r,x0,y,p))+(1-w)*norm2(y,apply(r,x1,y,p)) for p in [p1,p2]]
            vals.append(abs(weights[0]-weights[1])/sum(weights)/r)
        self.assertLess(vals[-1],.04)
        self.assertLess(vals[-1],vals[0]/3)


if __name__=='__main__':
    unittest.main()
