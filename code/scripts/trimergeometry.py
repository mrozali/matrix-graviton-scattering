"""Test E_v Phi on a growing SU(3) tuple in the rank-four binary tube.

Specified matrix configurations, no sampling of the trimer ground state.
The short transverse components have size d^(-1/2). The retained dimer
has fixed noncommuting matrices. Test also a commuting array with a repeated
eigenvalue and the two signs of gamma_9 without inverting the charge matrix.
"""
from pathlib import Path
import json
import numpy as np
from frozen import backgrounds, colors, charges, spin, norm, gamma
from smoothline import section


def internal(rng):
    axis=rng.normal(size=9)
    axis/=norm(axis)
    U=backgrounds(2,1,int(rng.integers(1<<24)))[0]
    T=rng.normal(size=(9,2))+1j*rng.normal(size=(9,2))
    T-=axis[:,None]*(axis@T)
    T/=np.sqrt(2.)*norm(T)
    u=np.zeros((9,3,3),complex)
    u[:,:2,:2]=U
    t=np.zeros_like(u)
    t[:,:2,2]=T
    t[:,2,:2]=T.conj()
    return axis[:,None,None]*np.diag([1.,1.,-2.])/np.sqrt(6.),u,t


def evaluate(K,P,Z):
    # Recover the charge coefficients for the 16 real standard basis
    # vectors from the rotated basis in frozen.py. In this basis eight
    # have each axial chirality. The covariance formula also covers
    # the singular phase-space matrices.
    M=np.einsum('ir,rab->iab',spin,charges(K),optimize=True)
    return norm((P@M)@Z.conj(),axis=(1,2))


def exact_trace():
    # C_ij = [Y_i,Y_j] with both entries in the fundamental.
    # Test the complete 16 by 16 real matrix of the leading quadratic
    # form, including mixed planes and all signs, in integer arithmetic.
    rng=np.random.default_rng(2901)
    g=gamma.astype(np.int64)
    Y=rng.integers(-2,3,(9,3,3))
    Y+=Y.transpose(0,2,1)
    Y=3*Y-np.trace(Y,axis1=1,axis2=2)[:,None,None]*np.eye(3,dtype=np.int64)
    C=Y[:,None]@Y[None,:]-Y[None,:]@Y[:,None]
    A=sum(np.kron(g[i]@g[j],C[i,j]) for i in range(8) for j in range(i+1,8))
    B=sum(np.kron(g[i]@g[8],C[i,8]) for i in range(8))
    def form(L):
        X=np.zeros((48,48),dtype=np.int64)
        for j in range(8):
            G=np.kron(g[j],np.eye(3,dtype=np.int64))
            F=A@G+G@L
            X+=F.T@F
        return X.reshape(16,3,16,3).trace(axis1=1,axis2=3)
    target=4*int(np.sum(C*C))*np.eye(16,dtype=np.int64)
    assert np.array_equal(form(B),target)
    # Negative control leaving out all planes containing axis nine.
    assert not np.array_equal(form(np.zeros_like(B)),target)
    return int(target[0,0])


def row_identity(Y,S):
    # Work directly on the complex three-dimensional color space.
    H=Y/S
    H[8]+=np.eye(3)*np.sqrt(4./3.)
    ident=np.eye(16)
    def power(x,p):
        d,U=np.linalg.eigh(x)
        assert min(d)>0.
        return (U*d**p)@U.conj().T
    G=power(sum(x@x for x in H),.5)
    L=sum(np.kron(g,h) for g,h in zip(gamma,H))
    T=np.kron(np.eye(8),G)-np.vstack(H[:8])@np.linalg.solve(G,np.hstack(H[:8]))
    Tm=power(T,-.5)
    absL=power(L@L,.5)
    delta=np.kron(ident,G)-absL
    diff=L@(np.linalg.inv(absL)-np.kron(ident,np.linalg.inv(G)))
    row=[]
    for g,h in zip(gamma[:8],H[:8]):
        row.append(delta@np.kron(g,np.eye(3))+diff@np.kron(ident,h)
                   -np.kron(gamma[8],np.linalg.solve(H[8],h@G-G@h)))
    vals=np.hstack(row).reshape(48,8,16,3).transpose(2,0,1,3).reshape(16,48,24)
    return norm(vals@Tm,axis=(1,2))/np.sqrt(2.)


def sample():
    assert np.allclose(abs(np.diag(gamma[8])),1.)
    rng=np.random.default_rng(710291)
    B=np.zeros((9,1,1),complex)
    K0=colors(np.zeros((9,3,3),complex),B,1.)
    P0,Z0=section(K0)
    vals=[]
    zeros=[]
    rows=[]
    ratios=[]
    for _ in range(5):
        D,U,W=internal(rng)
        assert norm(D@U-U@D)<1.e-13
        for j in (4,6,8,10,12):
            d=2.**j
            Y=d*D+U+W/np.sqrt(d)
            comm=norm(Y[:,None]@Y[None,:]-Y[None,:]@Y[:,None])/np.sqrt(2.)
            for ratio in (1./32,1./64,1./128):
                S=d/ratio
                K=colors(Y,B,1./S)
                P,Z=section(K)
                true=evaluate(K,P,Z)
                rows.append(float(max(abs(true-row_identity(Y,S)))))
                ratios.append(abs(true*S*S/comm-(3./4)**.75)/ratio)
                false=evaluate(K,P0,Z0)
                Kc=colors(D,B,ratio)
                zeros.extend(evaluate(Kc,*section(Kc)))
                vals.append([j,ratio,comm/np.sqrt(d),min(true)*S*S/comm,
                             max(true)*S*S/comm,min(false)*S*S/comm])
    v=np.asarray(vals)
    positive=v[v[:,0]==4,5]
    last=v[v[:,0]==12,5]
    result=dict(configurations=len(v),charges=16,commuting_max=float(max(zeros)),
                comm_range=[float(min(v[:,2])),float(max(v[:,2]))],
                corrected_range=[float(min(v[:,3])),float(max(v[:,4]))],
                frozen_growth=[float(min(last/positive)),float(max(last/positive))])
    result.update(integer=exact_trace(),row_error=max(rows),
                  taylor_quotient=float(np.max(ratios)))
    assert result['row_error']<1.e-12 and result['taylor_quotient']<1.
    assert result['commuting_max']<1.e-12
    assert 0<min(v[:,3]) and max(v[:,4])<10 and min(last/positive)>3000
    return result


if __name__=='__main__':
    result=sample()
    print(result)
    (Path(__file__).resolve().parents[1]/'data'/'trimergeometry.json').write_text(
        json.dumps(result,indent=2,allow_nan=False)+'\n')
