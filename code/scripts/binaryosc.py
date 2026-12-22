"""Leading excited binary coefficient in Sec. 4.2.

Compare the physical one-charge source, including the moving eigenline,
to the independently computed Hamiltonian Yukawa column for every slow
color and spin coefficient. The last test computes the full Clifford Gram
operator. It must reduce to a scalar even for polarized slow data.
"""
from pathlib import Path
import json
import numpy as np
from tripleosc import Edge, norm, gamma, cof, act2, acteven, eins

def colors(n,m):
    size=n+m
    assert n>=1 and m>=1
    def pair(i,j):
        # Keep the same interleaved real and imaginary colors at any rank.
        t=np.zeros((size,size))
        t[i,j]=1/np.sqrt(2.)
        return [t+t.T,1j*(t-t.T)]
    def diag(i,j):
        t=np.zeros(size)
        t[i:j]=1.
        return np.diag(t)
    def part(i,j):
        h=[(diag(i,k)-(k-i)*diag(k,k+1))/np.sqrt((k-i)*(k-i+1))
           for k in range(i+1,j)]
        return h+[s for k in range(i,j) for l in range(i,k) for s in pair(l,k)]
    w=np.sqrt(1/n+1/m)
    g=(diag(0,n)/n-diag(n,size)/m)/w
    q=np.array([g]+part(0,n)+part(n,size))
    p=np.array([s for i in range(n) for j in range(n,size) for s in pair(i,j)])
    y=np.concatenate([q,p])
    assert norm(eins('aij,bji->ab',y,y)-np.eye(size*size-1))<1.e-12
    return w,p,q

def check(n,m):
    w,p,q=colors(n,m)
    edge=Edge(None,None,binary=(w*np.eye(9)[8],p,q))
    L=(-.5j/w)*eins('asm,ist,qab,bin->qtmn',edge.C,gamma[:8],edge.K,edge.T)
    a=L.reshape(len(q)*16,-1)
    gram=a.conj()@a.T
    scalar=gram.trace().real/2
    bad=norm(gram-gram.T)
    assert abs(scalar-8*n*m*(n+m)/w**3)<1.e-10 and bad<1.e-10
    out=[]
    for v in np.eye(16):
        x,y=cof(v)
        U,r=edge.oscillator(x,y)
        D,F,B,H,vac,den=edge.rows(x,y)
        X,Y=act2(L,U)
        T=acteven(D+B,F+H,U)/(2*w)
        out.append([r,norm(vac+den),norm(T+L),norm(X+D+B),norm(Y+F+H),
                    np.hypot(norm(D[1:]),norm(F[1:]))/2,norm(H)/2,norm(B)/2])
    assert np.max(np.array(out)[:,:5])<1.e-11 and np.min(np.array(out)[:,5:])>5.
    return dict(pair=[n,m],norm_squared=scalar,antisymmetric=bad,
                errors=np.max(out,axis=0)[:5].tolist(),
                omission=np.min(out,axis=0)[5:].tolist())

if __name__=='__main__':
    rows=[check(3,1),check(2,2)]
    (Path(__file__).resolve().parents[1]/'data'/'binaryosc.json').write_text(
        json.dumps(rows,indent=2,allow_nan=False)+'\n')
    print(rows)
