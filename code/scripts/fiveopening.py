"""Nested and common gauge normalizations for the four openings in Fig. 1.

Prescribed noncommuting test tuples only. The gauge rotations are performed
on the actual matrices. The occupied spaces are compared in the limiting
frame, tracking the small change of frame separately.
"""
from pathlib import Path
from itertools import combinations, product
import json
import numpy as np
from scipy.linalg import expm, polar, det, block_diag
from dimer_matching import chart, volume, unit, dag, occupied, one_rectangle, norm
from seams import root_test, rectangle

DATA = Path(__file__).resolve().parents[1]/'data'


def basis(a,b,c):
    N = a+b+c
    assert min(a,b,c)>0
    P = list(range(a+b))
    A, B, C = P[:a], P[a:], list(range(a+b,N))

    def axis(p,q):
        return np.diag(unit(np.array([(j in p)/len(p)-(j in q)/len(q) for j in range(N)])))

    def pair(i,j):
        x = np.zeros((N,N))
        x[i,j] = 1/np.sqrt(2.)
        return [x+x.T, 1j*(x-x.T)]

    slow = [axis(P,C), axis(A,B)]
    for g in (A,B,C):
        slow.extend(axis(g[:i],g[i:i+1]) for i in range(1,len(g)))
        slow.extend(x for i,j in combinations(g,2) for x in pair(i,j))
    edges = list(product(A,B))+list(product(P,C))
    L = np.array(slow+[x for i,j in edges for x in pair(i,j)])
    assert norm(np.einsum('aij,bji->ab',L,L)-np.eye(N*N-1)) < 2.e-14
    axes = np.eye(2)[[1]*(a*b)+[0]*((a+b)*c)]
    gaps = np.array([[x[i,i].real-x[j,j].real for x in slow[:2]] for i,j in edges])
    return (A,B,C), L, len(slow), axes, gaps


def sample(ranks,seed,S):
    a,b,c = ranks
    (A,B,C), L, h, axes, gaps = basis(a,b,c)
    rng = np.random.default_rng(seed)
    Y = rng.normal(size=(24,9))
    Y[0], Y[1] = S*unit(Y[0]), S*.19*unit(Y[1])
    Y[2:h] /= norm(Y[2:h])
    for v,q in zip(Y[h:],axes.repeat(2,axis=0)):
        n = unit(q@Y[:2])
        v -= (v@n)*n
        v *= .44/np.sqrt(S)
    X = np.einsum('ai,ajk->ijk',Y,L)
    r,J,nested = chart(L,h,X,axes,S)
    assert np.sqrt(S)*norm(r)<1.e-12
    ln,err = volume(h,J,nested)
    G = np.eye(5)
    for i in range(7):
        r,K,common = chart(L,h,X,gaps,S)
        if np.sqrt(S)*norm(r)<1.e-12:
            break
        d = np.linalg.solve(K,-r)/S
        U = expm(1j*np.einsum('a,aij->ij',d,L[h:]))
        X = U@X@dag(U)
        G = U@G
    assert np.sqrt(S)*norm(r)<1.e-12
    lc,other = volume(h,K,common)
    assert max(err,other)<2.e-12
    half = (lc-ln)/2
    geometric = -sum(np.log(abs(unit(Y[0])@unit(p@Y[:2]))) for p in gaps[a*b:])
    # In the nested channel the inner oscillators are part of the slow
    # parent seen by the outer rectangle. In the common frame retain only
    # the three center positions. Bosons on the common slice decouple.
    s = 2*a*b
    def slow(state,stop):
        return np.einsum('ai,ajk->ijk',state[0][:stop],L[:stop])
    center = slow(common,2)
    bos = 0.
    for p,q,j,k in [(A,B,0,s), (A,C,s,s+2*a*c), (B,C,s+2*a*c,len(common[2]))]:
        bos += one_rectangle(rectangle(center,p,q),common[1][j],common[2][j:k])
    def color(k):
        return polar(rng.normal(size=(k,k))+1j*rng.normal(size=(k,k)))[0]
    ua,ub,uc = map(color,ranks)
    U = block_diag(ua,ub,uc)
    fermion, overlap, vac = 0., 1., 1.
    raw = 1.
    amp, frozen = -bos+half, -bos+half
    for p,q,j,k,stop in [(A,B,0,s,h), (A+B,C,s,len(nested[2]),h+s)]:
        n = nested[1][j]
        Z = slow(nested,stop)
        H = rectangle(Z,p,q)
        H0 = rectangle(center,p,q)
        Hf = rectangle(slow(nested,2),p,q)
        if j:
            Hf = np.eye(len(p)*len(q))*Hf.trace(axis1=1,axis2=2)[:,None,None]/(len(p)*len(q))
        amp += one_rectangle(H,n,nested[2][j:k])
        frozen += one_rectangle(Hf,n,nested[2][j:k])
        Q = occupied(H,n)
        Q0 = occupied(H0,n)
        fermion = max(fermion,norm(Q0-Q))
        overlap *= det(dag(Q0)@Q)
        # Do the internal gauge rotation in the five-color space before
        # extracting its action on each filled determinant line.
        act = np.kron(U[np.ix_(p,p)],U[np.ix_(q,q)].conj())
        Hg = rectangle(U@Z@dag(U),p,q)
        assert norm(Hg-act@H@dag(act))/S < 4.e-14
        val = det(dag(occupied(Hg,n))@np.kron(np.eye(16),act)@Q)
        raw *= val
        vac *= val/det(act)**8

    return dict(S=S,volume=max(err,other),gauge=norm(G-np.eye(5)),
                shift=norm(common[0][:h]-nested[0][:h]),density=abs(geometric-half),
                line=abs(np.expm1(amp)),frame=fermion,overlap=abs(overlap-1),
                phase=abs(vac-1),undisplaced=abs(np.expm1(frozen)),
                wrong_density=abs(np.expm1(amp-half)),missing_vacuum=abs(raw-1))


def run(ranks):
    rows = []
    for S in (128,1024,8192,65536):
        cases = [sample(ranks,seed,S) for seed in (71,111,904,1043,2712)]
        controls = ('undisplaced','wrong_density','missing_vacuum')
        row = {key:(min if key in controls else max)(c[key] for c in cases) for key in cases[0]}
        print(ranks,S,row,flush=True)
        assert row['volume'] < 2.e-12 and row['phase'] < 1.e-12
        assert row['gauge']*S**1.5 < 2 and row['shift']*S**2 < 4
        assert row['density']*S**2 < 40
        assert max(row['line'],row['frame'])*S < 60 and row['overlap']*S*S < 1500
        assert min(row[k] for k in controls)>1.e-5
        rows.append(row)
    return dict(ranks=ranks,samples=20,rows=rows)


if __name__=='__main__':
    out = dict(reversal=root_test(), openings=[run(t) for t in
               [(3,1,1), (1,1,3), (2,2,1), (2,1,2)]])
    (DATA/'fiveopening.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
