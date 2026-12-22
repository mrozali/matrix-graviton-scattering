"""Normalized rank-two opening, Sec. S1.1 of the technical note.

Re-slice each physical tuple by finite gauge transformations. Independently
build the two Cartesian Jacobians and wave densities. The fermion comparison
uses the common limiting frame, with the small gauge rotation tracked
separately. These are pointwise checks on prescribed matrices, not a model
for the probability distribution of the bound state. The last check strips
the common radius and time integrals from a local constant free solution.
"""
from pathlib import Path
from itertools import combinations
import json
import numpy as np
from scipy.linalg import expm, null_space, polar, det
import sympy as sp
from ward import clifford

DATA = Path(__file__).resolve().parents[1]/'data'
gamma = clifford().astype(float)
norm = np.linalg.norm


def dag(x):
    return x.conj().swapaxes(-1,-2)


def unit(v):
    return v/norm(v)


def basis(m):
    n = m+2
    def pair(i,j):
        v = np.zeros((n,n))
        v[i,j] = 1/np.sqrt(2)
        return [v+v.T,1j*(v-v.T)]
    # z points from the spectator to the pair. Keep U unquotiented.
    slow = [np.diag(unit(np.array([.5,.5]+[-1/m]*m))),
            np.diag([1,-1]+[0]*m)/np.sqrt(2)]
    if m==2:
        slow.extend([np.diag([0,0,1,-1])/np.sqrt(2),*pair(2,3)])
    edges = [(i,j) for i,j in combinations(range(n),2) if i<2]
    B = np.array(slow+[v for i,j in edges for v in pair(i,j)])
    assert norm(np.einsum('aij,bji->ab',B,B)-np.eye(n*n-1))<1.e-13
    gaps = np.array([[b[i,i].real-b[j,j].real for b in slow[:2]] for i,j in edges])
    axes = np.eye(2)[[1]+[0]*(2*m)]
    return B, len(slow), axes, gaps


def chart(B,h,X,axes,S):
    # Differentiate the moving constraints n_e.W_e directly along
    # each orbit. Independently form the full Cartesian tangent matrix.
    y = np.einsum('aij,tji->at',B,X).real
    A = axes.repeat(2,axis=0)
    vectors = A@y[:2]
    lengths = norm(vectors,axis=1)
    n = vectors/lengths[:,None]
    W = y[h:]
    residual = np.einsum('ai,ai->a',n,W)
    Wperp = W-residual[:,None]*n
    orbit = 1j*(B[h:,None]@X-X@B[h:,None])/S
    V = np.einsum('aij,btji->atb',B,orbit).real
    derivative = np.einsum('ai,aib->ab',n,V[h:])
    derivative += np.einsum('ai,aj,jib->ab',Wperp/lengths[:,None],A,V[:2])
    return residual, derivative, (y,n,Wperp,A/lengths[:,None],V)


def volume(h,derivative,state):
    y,n,W,C,V = state
    size = y.size
    T = np.zeros((size,size))
    T[:9*h,:9*h] = np.eye(9*h)
    col = 9*h
    for i,v in enumerate(n):
        row = slice(9*(h+i),9*(h+i+1))
        T[row,col:col+8] = null_space(v[None,:])
        for j in range(2):
            T[row,9*j:9*(j+1)] = -C[i,j]*np.outer(v,W[i])
        col += 8
    T[:,col:] = V.reshape(size,-1)
    logvol = np.log(np.linalg.svd(T,compute_uv=False)).sum()
    err = abs(logvol-np.log(abs(det(derivative))))
    return logvol,err


def one_rectangle(H,n,W):
    # Physical W coordinates, both real colors with unit trace norm.
    e = null_space(n[None,:])
    d = len(H[0])
    r,U = np.linalg.eigh(sum(x@x for x in H))
    G = (U*np.sqrt(r))@dag(U)
    Q = np.einsum('ij,iab->jab',e,H).reshape(8*d,d)
    T = np.kron(np.eye(8),G)-Q@np.linalg.solve(G,dag(Q))
    w = (e.T@(W[0::2]+1j*W[1::2]).T).ravel()
    logbos = .5*(np.log(np.linalg.eigvalsh(T)).sum()-8*d*np.log(np.pi)-np.vdot(w,T@w).real)
    return logbos


def line(B,h,state,m,common=False,frozen=False):
    Y,n,W,_,_ = state
    X = np.einsum('ai,ajk->ijk',Y[:h],B[:h])
    a = np.array([np.trace(x[:2,:2]).real/2 for x in X])
    c = np.array([np.trace(x[2:,2:]).real/m for x in X])
    # The opening root sees the gap in the inner dimer. Other roots
    # may be tilted by a finite angle relative to the parent axis.
    inner = (X[:,0,0]-X[:,1,1]).real
    value = one_rectangle(inner[:,None,None],n[0],W[:2])
    if common:
        for i in (0,1):
            g = X[:,i,i].real-c
            value += one_rectangle(g[:,None,None]*np.eye(m),n[2+i*2*m],
                                   W[2+i*2*m:2+(i+1)*2*m])
        H = np.array([np.kron(np.diag(x.diagonal()[:2]-t),np.eye(m)) for x,t in zip(X,c)])
    else:
        X += np.einsum('ai,ajk->ijk',W[:2],B[h:h+2])
        H = np.array([np.kron(x[:2,:2],np.eye(m))-np.kron(np.eye(2),x[2:,2:].T) for x in X])
        if frozen:
            H = (a-c)[:,None,None]*np.eye(2*m)
        value += one_rectangle(H,n[2],W[2:])
    return value,H


def occupied(H,axis):
    d = len(H[0])
    M = sum(np.kron(g,x) for g,x in zip(gamma,H))
    ev,F = np.linalg.eigh(M)
    assert ev[8*d-1]<0<ev[8*d]
    F = F[:,:8*d]
    reference = np.kron(np.linalg.eigh(np.einsum('i,ijk->jk',axis,gamma))[1][:,:8],np.eye(d))
    return F@polar(dag(F)@reference)[0]


def sample(m,seed,S):
    B,h,axes,gaps = basis(m)
    rng = np.random.default_rng(seed)
    y = rng.normal(size=(len(B),9))
    y[0] = S*unit(y[0])
    y[1] = S*.13*unit(y[1])
    if m==2:
        y[2:h] /= norm(y[2:h])
    for w,a in zip(y[h:],axes.repeat(2,axis=0)):
        n = unit(a@y[:2])
        w -= (w@n)*n
        w *= .58/np.sqrt(S)
    X = np.einsum('ai,ajk->ijk',y,B)
    r,J,first = chart(B,h,X,axes,S)
    assert norm(r)*np.sqrt(S)<2.e-12
    ln,err = volume(h,J,first)
    # Solve n_e(X').W_e(X')=0 for the same tuple on the other section.
    g = np.eye(m+2)
    for iteration in range(6):
        r,K,last = chart(B,h,X,gaps,S)
        if np.sqrt(S)*norm(r)<4.e-13:
            break
        correction = np.linalg.solve(K,-r)/S
        U = expm(1j*np.einsum('a,aij->ij',correction,B[h:]))
        X = U@X@dag(U)
        g = U@g
    assert np.sqrt(S)*norm(r)<4.e-13
    lc,other = volume(h,K,last)
    assert max(err,other)<8.e-13
    nested,H = line(B,h,first,m)
    reference,Hc = line(B,h,last,m,common=True)
    frozen,_ = line(B,h,first,m,frozen=True)
    axis = unit(y[0])
    Q,Qc = occupied(H,axis),occupied(Hc,axis)
    overlap = det(dag(Qc)@Q)
    # The physical amplitude carries inverse orbit half-density.
    logratio = nested-reference+.5*(lc-ln)
    half = .5*(lc-ln)
    # Check the density change independently from the projected gaps.
    cosines = [abs(axis@unit(v@y[:2])) for v in gaps[1:]]
    limit = -sum(np.log(cosines))
    # Mix colors by a general unitary on the spectator, including its
    # central phase. The vacuum character cancels the filled determinant.
    D = polar(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)))[0]
    action = np.kron(np.eye(2),D.conj())
    lifted = np.kron(np.eye(16),action)
    Qa = occupied(action@H@dag(action),axis)
    filled = det(dag(Qa)@lifted@Q)
    spin = filled/det(action)**8
    return dict(S=S, volume=float(max(err,other)), finite_rotation=float(norm(g-np.eye(m+2))),
                block_shift=float(norm(first[0][:h]-last[0][:h])),
                density=float(abs(half-limit)), boson=float(abs(np.expm1(logratio))),
                fermion=float(norm(Q-Qc)), determinant=float(abs(overlap-1)),
                phase=float(abs(spin-1)), missing_vacuum=float(abs(filled-1)),
                doubled_measure=float(abs(np.expm1(logratio-half))),
                undisplaced=float(abs(np.expm1(frozen-reference+half))))


def paired_detector():
    # Local test at constant f. The radial mask has gradient perpendicular
    # to grad chi. In polar t=|y|/|z|, the r^-18 tail norm leaves angular
    # measure t^-10 dt. The ratio strips the same radial integral, angular
    # areas, time factor and spin multiplier (8/9)/2 from both sides.
    t,r,R = sp.symbols('t r R',positive=True)
    a = sp.Rational(1,16)
    def integral(p):
        p = sp.Poly(sp.cancel(p),t)
        return p.integrate().eval(2*a)-p.integrate().eval(a)
    bump = t**10*(t-a)**2*(2*a-t)**2
    q = sp.Poly(bump/integral(bump),t).integrate()
    step = 1+q.eval(a)-q.as_expr()
    assert step.subs(t,a)==1 and step.subs(t,2*a)==0
    direct = integral(t**(-10)*(1+t*t)**2*step.diff(t)**2)
    # Move the free charge to the bra before differentiating. The
    # Cartesian radial operators include the two derivatives of r^-9.
    chi = step.subs(t,r/R)
    inner = chi.diff(r,2)-10*chi.diff(r)/r
    outer = chi.diff(R,2)+8*chi.diff(R)/R
    def moved(op):
        return -integral(t**(-10)*step*(1+t*t)*op.subs({r:t,R:1}))
    assert direct>0 and moved(inner+outer)==direct
    error = abs(moved(inner)/direct-1)
    assert error>sp.Rational(1,1000)
    return dict(ratio=str(moved(inner+outer)/direct), without_outer=float(error))


def tests(m):
    rows = []
    for S in (128,1024,8192,65536):
        cases = [sample(m,s,S) for s in (314,522,871,1967,2048)]
        controls = ('missing_vacuum','doubled_measure','undisplaced')
        row = {k:(min if k in controls else max)(c[k] for c in cases) for k in cases[0]}
        assert max(row['volume'],row['phase'])<5.e-13
        assert min(row[k] for k in controls)>.001
        assert row['finite_rotation']*S**1.5<.3 and row['block_shift']*S**2<1.
        assert row['density']*S**2<.1
        assert max(row['boson'],row['fermion'])*S**(1.5 if m==1 else 1.)<3.5
        rows.append(row)
    return rows


if __name__=='__main__':
    result = dict(cases=40, singleton=tests(1), dimer=tests(2), detector=paired_detector())
    record = json.dumps(result,indent=2,allow_nan=False)+'\n'
    (DATA/'dimer_matching.json').write_text(record)
    print(record,end='')
