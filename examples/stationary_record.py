"""B196 stationary-record scalar oscillator: reduced direct quadrature control.
Requires NumPy and SciPy; not a physical Einstein simulation.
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
    def psi(a,b,q):
        return (phi(a,q)+phi(b,q))/np.sqrt(2)
    target = -c*omega**2*(18-8*np.sqrt(6))/16
    print('stationary xi:', x, 'target:', target)
    errors = []
    for r in [.04,.02,.01,.005,.0025,.00125]:
        q = y[:,None]-r**1.5*z[None,:]
        V = q*q/2
        K = np.exp(-c*(s[None,:]-x+r*V)**2+1j*r*s[None,:]-1j*r*r*V)*weights[None,:]/m
        T = [simpson(abs(np.sum(K*psi(a,b,q),axis=1))**2,x=y) for a,b in [(0,4),(1,3)]]
        coefficient = (T[0]-T[1])/r**2
        errors.append(abs(coefficient-target))
        print(r, *T, coefficient)
    assert errors[-1] < .004
    assert all(a>b for a,b in zip(errors,errors[1:]))

if __name__ == '__main__':
    run()
