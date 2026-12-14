import unittest
import numpy as np
from src.dirb_b87_coordinate_current_endpoint import fourier_galerkin
from src.dirb_b95_subquarter_coordinate_coercivity import full_samples
from src.dirb_b96_flat_subquarter_spatial_effect import *

class TestB96(unittest.TestCase):
    def setUp(self):
        self.L,self.D,self.h=fourier_galerkin(11)

    def test_exact_rescaled_exponent_through_sqrt_epsilon(self):
        rng=np.random.default_rng(96);beta=.2;k=1.2;c=.15;G0=.4
        q=rng.normal(size=(4,3))*.3;z=rng.normal(size=(4,3))*.3;xi=rng.normal(size=len(self.h)*6)*.1
        lead=leading_exponent(xi,z,self.L,self.h,beta,k,c)
        first=gradient_phase_first(xi,z,self.L,self.D,self.h,q,beta,G0,k,c)
        errs=[]
        for eps in (1e-4,1e-6,1e-8):
            v=z/eps**.25
            _,F,W=full_samples(q,v,G0,np.zeros((len(self.h),3,3)),self.L,self.D,self.h,beta,k)
            total=-c*(np.sum((xi-np.sqrt(eps)*F)**2)+eps*W)+1j*np.sqrt(eps)*np.sum(z*z)/2
            errs.append(abs(total-lead-np.sqrt(eps)*first))
        self.assertLess(errs[-1],errs[0]/5000)

    def test_full_species_average_current_identity(self):
        rng=np.random.default_rng(961)
        for _ in range(10):
            p=rng.normal(size=4);g=rng.normal(size=(4,3))
            self.assertAlmostEqual(species_average_current(g,p),np.dot(p,p)*np.sum(g*g)/4,places=11)

    def test_flat_gaussian_shift_derivative_integrates_zero(self):
        from scipy.integrate import quad
        c=.3;z1=.7;z2=2.3
        integrand=lambda x:np.exp(-c*((x-z1)**2+(x-z2)**2))*((x-z1)+(x-z2))
        self.assertAlmostEqual(quad(integrand,-np.inf,np.inf)[0],0.,places=12)

    def test_ordinary_potential_nonconstant_under_positive_weights(self):
        m=np.linspace(.9,1.3,len(self.h));Y=np.zeros_like(m);U=np.ones_like(m)
        for beta in (-.3,0.,.1,.24):
            a=leading_effect_profile(Y,U,.3,self.h,m,beta)
            b=leading_effect_profile(Y,2*U,.3,self.h,m,beta)
            self.assertLess(b,a)

    def test_beta_zero_gradient_cancels_not_potential(self):
        m=np.ones(len(self.h));Y=np.arange(len(self.h));U=np.ones_like(Y)
        a=leading_effect_profile(Y,U,0.,self.h,m,0.)
        self.assertAlmostEqual(a,leading_effect_profile(Y*100,U,0.,self.h,m,0.))
        self.assertLess(leading_effect_profile(Y,2*U,0.,self.h,m,0.),a)

    def test_leading_weight_invariant_under_global_species_rotation(self):
        rng=np.random.default_rng(962)
        z=rng.normal(size=(4,3));O,_=np.linalg.qr(rng.normal(size=(4,4)))
        xi=rng.normal(size=len(self.h)*6)
        self.assertAlmostEqual(leading_exponent(xi,z,self.L,self.h,.2),leading_exponent(xi,O@z,self.L,self.h,.2),places=11)

if __name__=="__main__":unittest.main()
