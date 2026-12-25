"""Spin transport for coherent two-graviton experiments, Secs. S5.2 and S5.3 of the note.

Build the two actual massive Clifford registers. Form the 44 of Spin(9)
in each and the lift of the charge transformation with its graded signs.
The transported inner product can be tested without fitting a phase.
"""
from pathlib import Path
import json
import numpy as np
import fock
from ward import clifford

DATA=Path(__file__).resolve().parents[1]/'data'
eye=np.eye(10)


class Transport:
    def __init__(self):
        self.g=clifford()
        C,T=fock.generators(self.g)
        Y,c=fock.tensors(T)
        V=Y.astype(complex)/np.sqrt(c)
        V[:8,8]*=1j
        V[8,:8]*=1j
        self.V=V
        self.C=C.astype(complex)
        self.C[8:]*=1j
        # For a graded product, the second Clifford register carries
        # the first parity on its left.
        a=np.arange(256)
        self.src=np.argmax(abs(self.C),axis=2)
        h=self.C[np.arange(16)[:,None],a,self.src]
        self.cross=[np.outer(row*fock.parity[src],row) for row,src in zip(h,self.src)]
        self.G=np.stack([np.kron([[0,1],[1,0]],t) for t in self.g]+[np.kron(np.diag([1,-1]),np.eye(16))])
        for i,j in np.ndindex(10,10):
            assert np.array_equal(self.G[i]@self.G[j]+self.G[j]@self.G[i],2*(i==j)*np.eye(32))

    def relative(self,n):
        # The eight + eigenvectors of gamma(n) have an oriented frame
        # obtained by a spin rotation from the north pole of S^8.
        g=np.einsum('i,iab->ab',n,self.g)
        frame=((np.eye(16)+g@self.g[-1])/np.sqrt(2*(1+n[-1])))[:,:8]
        assert np.linalg.norm(frame.T@frame-np.eye(8))<1.e-12
        U=np.eye(256,dtype=complex)
        for v in frame.T:
            B=np.einsum('i,iab->ab',v,self.C,optimize=True)
            U=U@B
        return U

    def jacobi(self,X,q,grading=True):
        t=np.arccos(q)/4
        # exp(t c_a c_{16+a}); each c has square one.
        c,s=np.cos(t),np.sin(t)
        for a,w in zip(self.src,self.cross):
            if not grading:
                w=w*fock.parity[a,None]
            X=c*X+s*w*X[np.ix_(a,a)]
        return X

    def pair(self,O,e,wrong=False,grading=True):
        q=O[9]
        v=np.sqrt(1-q*q)
        n=O[:9]/v
        # The two light-cone polarization frames are different.
        u=e[:9]-n*v/(1+q)*e[9]
        w=e[:9]+n*v/(1-q)*e[9]
        for z in [u,w]:
            assert abs(z@z)<1.e-12 and abs(z.conj()@z-1)<1.e-12
        if wrong:
            w=u
        def state(z):
            return np.einsum('i,j,ija->a',z,z,self.V)
        X=np.outer(state(u),state(w))
        X=self.jacobi(X,q,grading)
        return X@self.relative(n).T

    def frames(self,O):
        y=(1+O[9])/2
        g=np.einsum('i,iab->ab',O[:9],self.g)/np.sqrt(4*y*(1-y))
        I=np.eye(16)
        R=np.block([[np.sqrt(y)*I,np.sqrt(1-y)*I],[np.sqrt(1-y)*g,-np.sqrt(y)*g]])
        proj=R[:,:16]@R[:,:16].T
        return R,max(np.linalg.norm(proj-(np.eye(32)+np.einsum('i,iab->ab',O,self.G))/2),
                     np.linalg.norm(R.T@R-np.eye(32)))


def vectors(beta):
    return (eye[0]+1j*eye[1])/np.sqrt(2),(eye[2]+1j*(np.cos(beta)*eye[3]+np.sin(beta)*eye[9]))/np.sqrt(2)


def polarization(z,w,O):
    e=z*(w@O)-w*(z@O)
    assert abs(e@O)<1.e-13 and abs(e@e)<1.e-13
    return e/np.linalg.norm(e)


def trial(T,O,P,a,b,control=False):
    u=polarization(*vectors(a),O)
    v=polarization(*vectors(b),P)
    x=T.pair(O,u)
    y=T.pair(P,v)
    ref=(v.conj()@u)**4
    target=np.vdot(y,x)
    R,z=T.frames(O)
    S,h=T.frames(-O)
    error=max(z,h,np.linalg.norm(R-np.roll(S,16,axis=1)))
    out=dict(norm=float(max(abs(np.linalg.norm(x)-1),abs(np.linalg.norm(y)-1))),
             error=float(abs(target-ref)),size=float(abs(ref)),basis=float(error))
    if control:
        out.update(swap=float(np.linalg.norm(T.pair(-O,u)-x)),
                   wrong=float(abs(np.vdot(y,T.pair(O,u,wrong=True))-ref)),
                   ungraded=float(abs(np.vdot(y,T.pair(O,u,grading=False))-ref)))
    return out


def run():
    T=Transport()
    rng=np.random.default_rng(20261218)
    tests=[]
    for i in range(36):
        P,O=rng.normal(size=(2,10))
        O/=np.linalg.norm(O)
        P/=np.linalg.norm(P)
        if i%4==1:
            O[9]=0
            O/=np.linalg.norm(O)
        a,b=rng.uniform(-np.pi/2,np.pi/2,2)
        tests.append(trial(T,O,P,a,b,i%3==0))
    # At fixed common z, rotate the physical momentum within its
    # orthogonal complement, including a reversal of the longitudinal rank.
    e=vectors(0)[0]
    X=None
    shifts=[]
    for N,i in [(6,3),(6,1),(6,2),(6,4),(6,5),(63,1),(127,119)]:
        q=2*i/N-1
        n=rng.normal(size=9)
        n[:2]=0
        O=np.r_[np.sqrt(1-q*q)*n/np.linalg.norm(n),q]
        state=T.pair(O,e)
        if X is None:
            X=state
        shifts.append(float(np.linalg.norm(X-state)))
    maxima={k:max(row.get(k,0) for row in tests) for k in
            ('norm','error','size','basis','swap','wrong','ungraded')}
    print(maxima,max(shifts),flush=True)
    assert max(maxima[k] for k in ('norm','error','basis','swap'))<2.e-12
    assert max(shifts)<2.e-12
    assert min(maxima['wrong'],maxima['ungraded'])>.1
    return dict(samples=tests,maxima=maxima,invariant=shifts)


if __name__=='__main__':
    (DATA/'beamspin.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
