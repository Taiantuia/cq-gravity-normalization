"""B87: original all-cell coordinate prepoint branch, not canonical stress substitution."""
import numpy as np

def tf_coords(S):
    return np.array([(S[0,0]-S[1,1])/np.sqrt(2),
                     (S[0,0]+S[1,1]-2*S[2,2])/np.sqrt(6),
                     np.sqrt(2)*S[0,1],np.sqrt(2)*S[0,2],np.sqrt(2)*S[1,2]])

def fourier_galerkin(nnodes=7):
    x=2*np.pi*np.arange(nnodes)/nnodes
    L=np.stack([np.ones_like(x),np.sqrt(2)*np.cos(x),np.sqrt(2)*np.sin(x)],axis=1)
    dx=np.stack([np.zeros_like(x),-np.sqrt(2)*np.sin(x),np.sqrt(2)*np.cos(x)],axis=1)
    D=np.zeros((nnodes,3,3));D[:,0,:]=dx
    return L,D,np.ones(nnodes)/nnodes

def source(q,v,L,D,h,kappa=1.):
    p=L@v.T
    g=np.einsum('xij,sj->xsi',D,q)
    F=[];W=0.
    for p0,g0,h0 in zip(p,g,h):
        S=g0.T@g0;Y=np.trace(S);X=p0@p0;J=p0@g0
        F.extend(kappa*np.sqrt(h0)*np.r_[tf_coords(S),np.sqrt(3)/2*(X+Y/3)])
        W-=2*kappa*kappa*h0*(J@J)
    return np.array(F),W

def cancellation_aux(eps,h,kappa=1.):
    t=np.zeros((len(h),6));t[:,5]=eps*np.sqrt(h)/(np.sqrt(3)*kappa)
    return t.ravel()

def velocity_phase(q,v,L,D,h,eps,kappa=1.):
    F,W=source(q,v,L,D,h,kappa)
    Fg,_=source(q,np.zeros_like(v),L,D,h,kappa)
    return eps*np.sum(v*v)/2-cancellation_aux(eps,h,kappa)@(F-Fg)

def residual_ordered(q,v,u,L,D,h,kappa=1.):
    F,W=source(q,v,L,D,h,kappa)
    return np.sum((u-F)**2)+W

def auxiliary_overlap(F1,F2,W1,W2,phase1,phase2,eps,c):
    return np.exp(-eps*c*(W1+W2)-eps*c*np.sum((F1-F2)**2)/2+1j*(phase1-phase2))

def small_ball_log_lower(R,eps,c,j0,d,n,ballconst=1.,fint=1.):
    """Log of y-shell-integrand lower bound, excluding fixed Gaussian/lattice constants."""
    return 4*c*j0*R*R/eps-2*d*np.log(R)+d*np.log(ballconst)+2*np.log(fint)-n*np.log(2*np.pi*eps)

def potential(q,L,h):
    phi=L@q.T
    u=.5*np.sum(phi**2,axis=1)+.2/4*np.sum(phi**4,axis=1)
    u+=.3*phi[:,0]*phi[:,1]*phi[:,2]-.2*phi[:,1]*phi[:,2]*phi[:,3]
    return h@u
