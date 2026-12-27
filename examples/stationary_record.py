"""Direct quadrature at the stationary record with c = omega = 1.

Compare the phase pair of Section 3.3 with the earlier v0.1 pair.
The first coefficient reported is the optimal common scalar error
divided by epsilon. The last is the signed v0.1 trace contrast divided
by epsilon, as in the original example.
"""
import numpy as np
from scipy.special import eval_hermite, factorial
from scipy.integrate import simpson
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss


def run():
    c = omega = 1.0
    z, weights = leggauss(240)
    z *= 8
    weights *= 8
    s = z*z/2
    def mass(x):
        return np.dot(weights, np.exp(-c*(s-x)**2))
    def mass_prime(x):
        return np.dot(weights, 2*c*(s-x)*np.exp(-c*(s-x)**2))
    x = brentq(mass_prime, 0, 3)
    m = mass(x)
    y = np.linspace(-10, 10, 2401)
    def phi(n, q):
        return np.pi**(-.25)/np.sqrt(2.**n*factorial(n))*eval_hermite(n,q)*np.exp(-q*q/2)
    target = c*omega**2*(3+7*np.sqrt(6))/8
    earlier_target = -c*omega**2*(18-8*np.sqrt(6))/16
    print("Stationary record", x)
    print("Limits", target, earlier_target)
    print("r             v0.2.1 error/epsilon     v0.1 contrast/epsilon")
    errors = []
    for r in [.04,.02,.01,.005,.0025,.00125]:
        q = y[:,None]-r**1.5*z[None,:]
        V = q*q/2
        K = np.exp(-c*(s[None,:]-x+r*V)**2+1j*r*s[None,:]-1j*r*r*V)*weights[None,:]/m
        # Linearity lets both comparisons use the same five amplitudes.
        amp = [np.sum(K*phi(n,q),axis=1) for n in range(5)]
        def norm_sq(f):
            return simpson(abs(f)**2, x=y)
        even = (amp[0]+amp[4])/np.sqrt(2)
        odd = (amp[1]+amp[3])/np.sqrt(2)
        plus, minus = [norm_sq((even+sign*amp[2])/np.sqrt(2)) for sign in (1,-1)]
        scaled = (minus-plus)/(minus+plus)/r**2
        earlier = (norm_sq(even)-norm_sq(odd))/r**2
        errors.append((abs(scaled-target), abs(earlier-earlier_target)))
        print(f"{r:<12g} {scaled:>20.10f} {earlier:>25.10f}")
    assert np.max(errors[-1]) < .004
    assert np.all(np.diff(errors,axis=0) < 0)


if __name__ == "__main__":
    run()
