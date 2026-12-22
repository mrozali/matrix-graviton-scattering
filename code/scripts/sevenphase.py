"""Spectator dependence of the filled determinant line, Sec. S4.2.

Compare polar-projected Slater frames with the phase of the product
of three projectors. An example saturates the seventh-order bound.
The phase concerns a choice of section, not an observable by itself.
"""
import json
from pathlib import Path
import numpy as np
import sympy as s
import mpmath as mp
from scipy.linalg import block_diag,det
from sevenmatch import E0,gamma,fill,dag,rectangle

DATA=Path(__file__).resolve().parents[1]/'data'
n=np.eye(9)[8]
f=np.eye(9)[7]
e=.6*n+.8*f


def phase(H):
    # Compare two references with a positive mutual determinant.
    v,q=fill(H,n),fill(H,e)
    a=det(dag(v)@q)
    d=H.shape[1]
    g=np.kron(gamma[8],np.eye(d))
    h=np.kron(sum(c*b for c,b in zip(e,gamma)),np.eye(d))
    I=np.eye(16*d)
    P=(I-g)/2
    Q=(I-h)/2
    U=v@dag(v)
    def product(A,B,C):
        return det(I-A+A@B@C@A)
    # Jacobi's identity for complementary minors. Normalize before
    # multiplying, since the determinant magnitude depends on dimension.
    b=product(P,U,Q)
    c=product(I-P,I-U,I-Q)
    assert abs(abs(a)-1)<2.e-12 and abs(b)>1.e-30
    assert abs(c/np.conj(b)-1)<2.e-12 and abs(a-b/abs(b))<2.e-12
    return float(np.angle(a))


def test_rectangles():
    out=[]
    for a,b in [(2,2),(3,2),(4,1),(4,2)]:
        for seed in range(6):
            rng=np.random.default_rng(seed+1906)
            def color(k):
                y=rng.normal(size=(9,k,k))+1j*rng.normal(size=(9,k,k))
                y=(y+dag(y))/2
                return y-np.eye(k)*y.trace(axis1=1,axis2=2)[:,None,None]/k
            A,B=color(a),color(b)
            H=rectangle(np.stack([block_diag(p,q) for p,q in zip(A,B)]),
                        list(range(a)),list(range(a,a+b)))
            H/=np.linalg.norm(H)
            center=n[:,None,None]*np.eye(a*b)
            full=phase(center+.68*H)
            # Leave six generic directions besides the plane of references.
            H[6]=0.
            cut=phase(center+.68*H)
            assert abs(cut)<2.e-13
            if a==b==2:
                assert abs(full)<2.e-13
            out.append(dict(pair=[a,b],seed=seed,full=full,cut=cut))
    return out


def example():
    # Six off-diagonal Hermitian generators and one diagonal generator.
    D=np.zeros((9,4,4),complex)
    for j in (1,2,3):
        D[2*j-2,0,j]=D[2*j-2,j,0]=1
        D[2*j-1,0,j]=-1j
        D[2*j-1,j,0]=1j
    D[6]=np.diag([3,-1,-1,-1])
    S=sum(np.kron(g,Z) for g,Z in zip(gamma,D))
    K=S@np.kron(gamma[7],np.eye(4))
    P=np.kron((np.eye(16)-gamma[8])/2,np.eye(4))
    assert np.array_equal(K,-dag(K)) and np.array_equal(K@P,P@K)
    # Integer Gaussian entries. Check the characteristic spectrum on
    # the reference space with an annihilator and exact trace multiplicities.
    assert np.array_equal(K,K.real.round()+1j*K.imag.round())
    mu=np.linalg.eigvalsh(-1j*dag(np.kron(E0,np.eye(4)))@K@np.kron(E0,np.eye(4)))
    Z=-1j*K
    I=np.eye(Z.shape[0])
    B=(Z+2*I)@(Z+2*I)
    product=(B-13*I)@(B-5*I)@(Z@Z-I)@(Z-3*I)@(Z-5*I)@P
    assert not product.any()
    roots=[(-2-s.sqrt(13),1),(-2-s.sqrt(5),3),(-1,11),(-2+s.sqrt(5),3),
           (1,9),(-2+s.sqrt(13),1),(3,1),(5,3)]
    for j in range(8):
        lhs=np.trace(P@np.linalg.matrix_power(Z,j))
        rhs=s.expand(sum(k*t**j for t,k in roots))
        assert int(rhs)==lhs
    np.testing.assert_allclose(mu,[float(t) for t,k in roots for _ in range(k)],atol=1.e-13)
    moments=[np.trace(P@np.linalg.matrix_power(K,j)) for j in (1,3,5,7)]
    assert moments==[0,0,0,10752j]
    x=s.Symbol('x')
    coeff=s.series(s.atanh(x/(2*(1+s.sqrt(1-x**2)))),x,0,9).coeff(x,7)
    leading=coeff*int(moments[3].imag)
    assert leading==s.Rational(7815,32)
    tests=[]
    for t in (.2,.1,.05,.025):
        actual=phase(n[:,None,None]*np.eye(4)+t*D)
        theory=np.arctan(.5*t*mu/(1+np.sqrt(1+t*t*mu**2))).sum()
        assert abs(actual-theory)<5.e-14
        tests.append(dict(size=t,phase=actual,scaled=actual/t**7,comparison=abs(actual-theory)))
    assert abs(tests[0]['phase'])>.0005 and abs(tests[-1]['scaled']/float(leading)-1)<.05
    with mp.workdps(100):
        t=mp.mpf('1.e-10')
        def theta(u):
            return mp.atan(t*u/(2*(1+mp.sqrt(1+(t*u)**2))))
        value=mp.fsum(k*theta(mp.mpf(str(s.N(v,99)))) for v,k in roots)/t**7
        assert abs(value-mp.mpf(7815)/32)<mp.mpf('1.e-15')
    return dict(leading=str(leading),limit=float(value),examples=tests)


if __name__=='__main__':
    a=example()
    b=test_rectangles()
    print(a)
    output=dict(example=a,rectangles=b)
    (DATA/'sevenphase.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
