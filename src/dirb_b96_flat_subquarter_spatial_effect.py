"""B96: full spatial subquarter leading coordinate effect, flat acceleration measure."""
import numpy as np

def d_beta(beta):return (1-4*beta)/(1-3*beta)

def velocity_center(z,L,h,beta,kappa=1.):
    p=L@z.T;X=np.sum(p*p,axis=1)
    ell=1-3*beta
    f=np.zeros((len(h),6))
    f[:,5]=kappa*np.sqrt(h)*(np.sqrt(3*ell)/2+np.sqrt(3/ell)*beta/2)*X
    return f.ravel(),X

def leading_exponent(xi,z,L,h,beta,kappa=1.,c=.1):
    F0,X=velocity_center(z,L,h,beta,kappa)
    return -c*(np.sum((xi-F0)**2)+kappa*kappa*d_beta(beta)*np.dot(h,X**2)/4)

def leading_effect_profile(Y,U,G0,h,m,beta,kappa=1.,c=.1):
    d=d_beta(beta)
    return -2*c*kappa*kappa*np.dot(h*m,d*(U-G0/kappa)+(d-1)*Y/2)

def species_average_current(g,p):
    """Independent signed permutations of four species: exact O(4) quadratic average."""
    import itertools
    out=0.;n=0
    for per in itertools.permutations(range(4)):
        for sign in itertools.product([-1.,1.],repeat=4):
            pp=p[list(per)]*np.array(sign)
            out+=np.sum((pp@g)**2);n+=1
    return out/n

def gradient_phase_first(xi,z,L,D,h,q,beta,G0,kappa=1.,c=.1):
    from src.dirb_b95_subquarter_coordinate_coercivity import full_samples
    zeros=np.zeros((len(h),3,3))
    _,Fg,_=full_samples(q,0*z,G0,zeros,L,D,h,beta,kappa)
    F0,X=velocity_center(z,L,h,beta,kappa)
    val=L@q.T;p=L@z.T;g=np.einsum('xij,sj->xsi',D,q)
    Y=np.sum(g*g,axis=(1,2))
    U=.5*np.sum(val*val,axis=1)+.05*np.sum(val**4,axis=1)+.3*val[:,0]*val[:,1]*val[:,2]-.2*val[:,1]*val[:,2]*val[:,3]
    J=np.einsum('xs,xsi->xi',p,g)
    d=d_beta(beta)
    return 2*c*np.dot(xi-F0,Fg)-c*kappa*kappa*d*np.dot(h,X*(Y/2+U-G0/kappa))+2*c*kappa*kappa*np.dot(h,np.sum(J*J,axis=1))+1j*np.sum(z*z)/2
