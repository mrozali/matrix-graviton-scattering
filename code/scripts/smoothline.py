"""A single binary comparison away from the commuting locus (Sec. 5.1).
Use a deliberately charge-independent Gaussian and a filled spin determinant.
Compare their errors with the separately diagonalized 16 fast charges.
"""
from pathlib import Path
import json
import numpy as np
from frozen import backgrounds, colors, charges, norm, gamma, size_comm, spin

# This unadjusted gap check uses only v^t gamma_9 v = 0.
# The all-direction calculation including gamma_9 eigenvectors is in neutraljet.
assert norm(np.diag(spin.T@gamma[-1]@spin))<1.e-13

def power(T,p):
    assert norm(T-T.T)<3.e-13
    d,U=np.linalg.eigh(T)
    assert np.min(d)>0.
    return (U*d**p)@U.T

def section(K):
    c=K.shape[1]
    J=np.kron([[0.,-1.],[1.,0.]],np.eye(c//2))
    H=-J@K
    G=power(np.einsum('iab,ibc->ac',H,H),.5)
    U=np.vstack(H[:8])
    T=np.kron(np.eye(8),G)-U@np.linalg.solve(G,U.T)
    Z=np.vstack([power(T,-.5),-1j*power(T,.5)])/np.sqrt(2.)
    N=sum(np.kron(g,h) for g,h in zip(gamma,H))
    d,V=np.linalg.eigh(N)
    N=(V*np.sign(d))@V.T
    P=(np.eye(16*c)-1j*np.kron(np.eye(16),J)@N)/2
    assert norm(P@P-P)<5.e-13 and norm(P.conj()-np.eye(16*c)+P)<5.e-13
    return P,Z

def flux(A,B,z):
    K=colors(A,B,z)
    w=np.sqrt(1/len(A[0])+1/len(B[0]))
    c=K.shape[1]
    n=8*c
    P,Z=section(K)
    M=charges(K)
    j=np.kron([[0.,1.],[-1.,0.]],np.eye(n))
    f=M@j@M.transpose(0,2,1)
    eig=np.linalg.eigvalsh(1j*f)
    eps=np.sqrt(sum(norm(K0,2)**2 for K0 in K-colors(A,B,0.)))/w
    delta=eps*np.sqrt(8+(1-eps)**(-2))
    assert eps<=1/16+1.e-14
    gap=float(np.min(eig[:,n])/w)
    assert gap>=(1-delta)**2-1.e-13
    err=norm(P@M@Z.conj(),axis=(1,2))
    return float(max(err)),gap,float(eps),float((1-delta)**2)

def unitary(n,rng):
    return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]

def run(a,b):
    rng=np.random.default_rng(20261216+10*a+b)
    A,B=backgrounds(a,b,91+3*a+b)
    def cartan(X):
        n=X.shape[1]
        V=unitary(n,rng)
        return V@(X*np.eye(n))@V.conj().T
    A0,B0=cartan(A),cartan(B)
    ref=flux(A0,B0,1/32)[0]
    assert ref<2.e-13
    ua,ub=unitary(a,rng),unitary(b,rng)
    shifted=flux(ua@A@ua.conj().T,ub@B@ub.conj().T,1/32)[0]
    curve=[flux(A,B,2.**(-i)) for i in range(5,11)]
    assert abs(shifted-curve[0][0])<2.e-13
    exponent=np.log2(curve[-2][0]/curve[-1][0])
    assert abs(exponent-2)<.01
    # A degenerating diagonal gap and fixed noncommuting perturbation
    # in the three-block example, also vary the size of an off-axis term.
    if a==3:
        A0=A0.copy()
        A0=A0*0.+np.diag([.25,.25,-.5])[None]/3
    slopes=[]
    for scale in [1./16,1./256,1./4096]:
        A1,B1=(A0+scale*A)/2,(B0+scale*B)/2
        error,low,ep,limit=flux(A1,B1,1/32)
        f=size_comm(A1,B1)*2.**(-10)
        slopes.append([float(f),error,float(error/f)])
    assert 0<max(s[-1] for s in slopes)<10
    # Wrong comparison by forgetting the tilt in the longitudinal covector.
    K=colors(A0,B0,1/32)
    P,Z=section(K)
    wrong=float(max(norm(P@charges(K,True)@Z.conj(),axis=(1,2))))
    assert wrong>1.e-4
    return dict(ranks=[a,b],cartan=ref,drop_tilt=wrong,frame=abs(shifted-curve[0][0]),
                errors=curve,degree=float(exponent),nearby=slopes)
if __name__=="__main__":
    rows=[run(*ab) for ab in [(2,1),(3,1),(2,2)]]
    payload=json.dumps(rows,indent=2,allow_nan=False)+'\n'
    (Path(__file__).resolve().parents[1]/'data'/'smoothline.json').write_text(payload)
    print(payload,end='')

