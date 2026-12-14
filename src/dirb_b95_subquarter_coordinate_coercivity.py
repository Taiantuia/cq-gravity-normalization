"""B95: coercive ordinary-coordinate prepoint kernel below the trace-degenerate point."""
import numpy as np
from src.dirb_b87_coordinate_current_endpoint import tf_coords,potential

def complete_beta(G0,G,p,g,U,h,beta,kappa=1.):
    ell=1-3*beta
    if ell<=0:raise ValueError("positive spatial precision")
    d=(1-4*beta)/ell
    S=g.T@g;Y=np.trace(S);X=p@p;rho=(X+Y)/2+U
    Ts=S+np.eye(3)*((X-Y)/2-U)
    C0=G0-kappa*rho
    u=np.sqrt(h)*np.r_[tf_coords(G),np.sqrt(ell/3)*np.trace(G)+np.sqrt(3/ell)*beta*G0]
    F=kappa*np.sqrt(h)*np.r_[tf_coords(S),np.sqrt(ell/3)*np.trace(Ts)+np.sqrt(3/ell)*beta*rho]
    W=h*(d*C0*C0-2*kappa*kappa*np.dot(p@g,p@g))
    return u,F,W

def full_samples(q,v,G0,G,L,D,h,beta,kappa=1.):
    val=L@q.T;p=L@v.T;grad=np.einsum('xij,sj->xsi',D,q)
    U=.5*np.sum(val*val,axis=1)+.05*np.sum(val**4,axis=1)+.3*val[:,0]*val[:,1]*val[:,2]-.2*val[:,1]*val[:,2]*val[:,3]
    rows=[complete_beta(G0,G0s,p0,g0,U0,w,beta,kappa) for G0s,p0,g0,U0,w in zip(G,p,grad,U,h)]
    return np.concatenate([r[0] for r in rows]),np.concatenate([r[1] for r in rows]),sum(r[2] for r in rows)

def coercive_constants(beta,kappa,F_bound):
    """Illustrative constants assuming W>=w||v||^4-C, F^2<=F_bound(1+||v||^4)."""
    d=(1-4*beta)/(1-3*beta)
    w=d*kappa*kappa/16
    a=min(1/4,w/(4*F_bound))
    return a,w/2

def dilution(e0,eb,eR,Tb,TR):
    lam=(e0-eb)/(eR-eb)
    return (1-lam)*Tb+lam*TR
