import unittest
import numpy as np

class TestB158(unittest.TestCase):
    def test_signed_normal_separator(self):
        # Actual six axial Fourier profiles, arbitrary cellwise coefficients.
        k = 2*np.pi
        x = np.stack(np.meshgrid(*([np.arange(7)/7]*3), indexing='ij'), -1).reshape(-1,3)
        m2 = 1.7
        def U(q):
            return .2 + m2*q*q/2 + .23*q**3 + .4*q**4
        zero = np.zeros(len(x)); grad0 = np.zeros_like(x)
        profiles = [(np.sqrt(2)*np.sin(k*x[:,i]), np.sqrt(2)*k*np.cos(k*x[:,i]),i) for i in range(3)]
        profiles += [(np.sqrt(2)*np.cos(k*x[:,i]),-np.sqrt(2)*k*np.sin(k*x[:,i]),i) for i in range(3)]
        for beta in [-.6,0.,.15,.24]:
            d = (1-4*beta)/(1-3*beta)
            Z = .4 + np.arange(len(x))/len(x)
            P = np.sin(x[:,0]*7)+.27
            TF = np.stack([np.cos(x[:,0]),np.sin(x[:,1]), -np.cos(x[:,0])-np.sin(x[:,1])],-1)
            def parts(q,g):
                Y = np.sum(g*g,axis=1)
                n = Z*((1-d)*Y/2-d*(U(q)-2.1))
                # Use the exact spatial term B_s=2c(P-F0bar) times F_g trace,
                # i.e. 2[P-(1-2beta)Z/(2a)]*[(6beta-1)Y/6-(1-4beta)U].
                s = 2*(P-(1-2*beta)*Z/(2*(1/3-beta)))*((6*beta-1)*Y/6-(1-4*beta)*U(q))
                s += np.sum(TF*g*g,axis=1)
                return np.stack([s,n])
            def Q(q,g):
                f0=parts(zero,grad0)
                D=lambda t:parts(t*q,t*g)+parts(-t*q,-t*g)-2*f0
                return (16*D(1)-D(2))/24
            A=-2*k*k*(6*beta-1)+6*(1-4*beta)*m2
            ell = np.zeros((2,len(x)))
            for q,g,i in profiles:
                v=grad0.copy();v[:,i]=g;ell+=Q(q,v)
            ell -= A/(2*(1-4*beta)*(U(1)-U(0)))*(parts(np.ones_like(zero),grad0)-parts(zero,grad0))
            np.testing.assert_allclose(ell[0],0,atol=2e-10)
            np.testing.assert_allclose(ell[1],k*k*Z,atol=2e-10)

    def test_code_sharp_domain(self):
        H=np.diag([0.,1.,2.,3.,4.,5.]); e0=2.5
        W=np.zeros((6,2)); W[[0,5],0]=1/np.sqrt(2); W[[1,4],1]=1/np.sqrt(2)
        np.testing.assert_allclose(W.T@H@W,e0*np.eye(2))
        V=W.T@(H-e0*np.eye(6))**2@W
        self.assertGreater(np.linalg.eigvalsh(V).min(),0)
        # A sharp projection has no support although every code mean agrees.
        P=np.diag(np.diag(H)==e0)
        np.testing.assert_allclose(W.T@(np.eye(6)-P)@W,np.eye(2))

    def test_unitary_endpoint_gluing(self):
        K=np.array([[1+1j,2],[.3,1j],[.7,-.2j]])
        G=np.diag([.7,2.,3.]); U=np.diag(1/np.sqrt(np.diag(G)))
        np.testing.assert_allclose((U@K).conj().T@G@(U@K),K.conj().T@K)
        self.assertGreater(np.linalg.norm(K.conj().T@G@K-K.conj().T@K),.1)

    def test_first_order_matrix_correction(self):
        B=np.array([[.8,.3],[.3,-.4]])
        D=np.array([[-.8,-.3],[-.3,.4]])
        for r in [.01,.001]:
            A=np.eye(2)+r*B
            self.assertAlmostEqual((A.T@A)[0,0]-(A.T@A)[1,1],2.4*r+.48*r*r)
            # Common positive incoming operator, not a scalar measure.
            C=np.eye(2)+r*D
            E=(A@C).T@(A@C)
            self.assertLess(np.linalg.norm(E-np.eye(2)),3*r*r)

if __name__ == '__main__': unittest.main()
