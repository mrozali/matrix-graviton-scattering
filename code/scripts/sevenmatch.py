"""Compare both ways of opening the *same* Hermitian tuple, Sec. S4.2.

Use a single ordering of roots A -> B, A -> C, B -> C. At fixed gaps,
compute the two nested gauges independently from the common section. Include
the full orbit half density and compare filled Slater frames in that order.
The final two triples test the elastic changes of spectator.
Finite gauge rotations of slow variables and their spin actions are tracked
separately. Prescribed tuples, not samples of bound states.
"""
from pathlib import Path
from itertools import product
import json
import numpy as np
from scipy.linalg import expm, det, polar, block_diag
from dimer_matching import chart, volume, one_rectangle, gamma, dag, norm, unit
from seams import rectangle, root_test
from fiveopening import basis

DATA = Path(__file__).resolve().parents[1]/'data'
E0 = np.linalg.eigh(gamma[8])[1][:,:8]


def fill(H,n):
    """One Spin(9) convention. Transport from e9 then project to the line."""
    d = H.shape[1]
    assert n[8] > -.999
    gn = np.einsum('i,ijk->jk',n,gamma)
    spin = (np.eye(16)+gn@gamma[8])/np.sqrt(2*(1+n[8]))
    ref = np.kron(spin@E0,np.eye(d))
    op = sum(np.kron(g,z) for g,z in zip(gamma,H))
    vals,V = np.linalg.eigh(op)
    assert vals[8*d-1]<0<vals[8*d]
    V = V[:,:8*d]
    M = dag(V)@ref
    R,positive = polar(M)
    assert np.linalg.eigvalsh(positive)[0]>.48
    return V@R


def section(L,h,X,S,axes):
    """Use the differential of every constraint, including its moving axis."""
    U = np.eye(X.shape[1])
    z = X.copy()
    for _ in range(8):
        f,J,state = chart(L,h,z,axes,S)
        if norm(f)*np.sqrt(S) < 2.e-12:
            break
        v = np.linalg.solve(J,-f)/S
        u = expm(1j*np.einsum('a,aij->ij',v,L[h:]))
        z = u@z@dag(u)
        U = u@U
    assert norm(f)*np.sqrt(S)<2.e-12
    logvol,err = volume(h,J,state)
    return state,logvol,err,norm(U-np.eye(len(U))),J


def gradient(state,J,h,rr,y,z):
    """Derivative of rho/R in the full slice, including retained matrices.

    Compute in units of R. Pull the ambient differential off the gauge
    orbits by solving against the moving constraints.
    """
    Y,n,W,C,V = state
    i,j = unit(y),unit(z)
    assert abs(i@j)<1.e-13
    yi,zj = i@Y[:2],j@Y[:2]
    R = norm(zj)
    rho = np.sqrt(yi@yi+norm(Y[2:h])**2+norm(Y[h+rr])**2)
    naive = np.zeros_like(Y)
    naive[:2] = np.outer(i,yi/rho)-np.outer(j,unit(zj)*rho/R)
    naive[2:h] = Y[2:h]/rho
    naive[h+rr] = Y[h+rr]/rho
    dv = np.einsum('ai,aib->b',naive,V)
    delta = np.linalg.solve(J.T,dv)
    physical = naive.copy()
    physical[h:] -= n*delta[:,None]
    physical[:2] -= np.einsum('a,aj,ai->ji',delta,C,W)
    assert norm(np.einsum('ai,aib->b',physical,V)) < 4.e-13
    inner = np.outer(i,unit(yi))
    asym = inner-np.outer(j,unit(zj)*norm(yi)/R)
    return (norm(physical-naive),np.hypot(norm(physical[:2]-asym),norm(physical[2:])),
            norm(physical[:2]-inner))


def compare(rank,seed,S,shape,power):
    a,b,c = rank
    (A,B,C),L,h,_,gaps = basis(a,b,c)
    N = a+b+c
    rng = np.random.default_rng(seed)
    roots = [(A,B),(A,C),(B,C)]
    edges = [e for left,right in roots for e in product(left,right)]
    d = len(edges)
    assert 2*d+h==N*N-1
    # Two gaps are acute, so both nested gauges are regular. Shrink either
    # pair or use comparable lengths. Each shape stays fixed as S grows.
    e,f = np.linalg.qr(rng.normal(size=(9,2)))[0].T
    t = .43
    g = t*e+np.sqrt(1-t*t)*f
    A0,C0 = S*shape[0]*e, -S*shape[1]*g
    pos = np.array([A0]*a+[np.zeros(9)]*b+[C0]*c)
    pos -= pos.mean(axis=0)
    u = rng.normal(size=(len(L),9))
    u[:2] = np.diagonal(L[:2],axis1=-2,axis2=-1).real@pos
    if power==.75:
        # A growing commuting tuple plus short oscillators of width M^-1/2.
        scale = S**power
        for j in range(2,h):
            u[j] *= .12*(scale if norm(np.diag(L[j]))>.5 else 1/np.sqrt(scale))
        u[2:h] /= np.sqrt(9*(N-3))
    else:
        u[2:h] *= S**power/norm(u[2:h])
    for w,axis in zip(u[h:],gaps.repeat(2,axis=0)):
        z = axis@u[:2]
        n = unit(z)
        w -= (w@n)*n
        w *= .54/np.sqrt(norm(z))
    X = np.einsum('ai,ajk->ijk',u,L)
    def color(k):
        return polar(rng.normal(size=(k,k))+1j*rng.normal(size=(k,k)))[0]
    U = block_diag(*[color(k) for k in rank])
    def center(p):
        return np.diagonal(L[:2],axis1=-2,axis2=-1).real[:,p].mean(axis=1)

    def calculate(parts,common=False,retained=True):
        inds,axes = [],np.zeros_like(gaps)
        for I,J in parts:
            k = [edges.index(e) for e in product(I,J)]
            inds.append(k)
            axes[k] = center(I)-center(J)
        assert sorted(sum(inds,[]))==list(range(d))
        state,ld,err,rotation,moving = section(L,h,X,S,axes)
        Y,n,W = state[:3]
        base = np.einsum('ai,ajk->ijk',Y[:h],L[:h])
        if common and not retained:
            base = np.einsum('ai,ajk->ijk',Y[:2],L[:2])
        spin = np.zeros((16*d,8*d),complex)
        bos,flat = 0.,0.
        phase,uncorrected = 1.,1.
        for (I,J),ix in zip(parts,inds):
            rr = (2*np.array(ix)[:,None]+[0,1]).ravel()
            axis = n[rr[0]]
            H = rectangle(base,I,J)
            H0 = np.eye(len(ix))*H.trace(axis1=1,axis2=2)[:,None,None]/len(ix)
            bos += one_rectangle(H,axis,W[rr])
            flat += one_rectangle(H0,axis,W[rr])
            Q = fill(H,axis)
            rows = (np.arange(16)[:,None]*d+ix).ravel()
            cols = (np.arange(8)[:,None]*d+ix).ravel()
            spin[np.ix_(rows,cols)] = Q
            if not common:
                # Rotate all three retained states, with independent U(1)'s.
                K = np.kron(U[np.ix_(I,I)],U[np.ix_(J,J)].conj())
                HG = rectangle(U@base@dag(U),I,J)
                assert norm(HG-K@H@dag(K))/S<5.e-14
                val = det(dag(fill(HG,axis))@np.kron(np.eye(16),K)@Q)
                phase *= val/det(K)**8
                uncorrected *= val
                # The inner rectangle is part of the parent in the outer line.
                base += np.einsum('ai,ajk->ijk',W[rr],L[h+rr])
        grad = (0.,0.,0.)
        if not common:
            inner = (2*np.array(inds[0])[:,None]+[0,1]).ravel()
            grad = gradient(state,moving,h,inner,axes[inds[0][0]],axes[inds[1][0]])
        return dict(grad=grad,wave=bos-ld/2, bare=bos, flat=flat-ld/2, spin=spin, err=err,
                    rotation=rotation, slow=norm(Y[:h]-u[:h]), phase=abs(phase-1),
                    uncorrected=abs(uncorrected-1))

    common = calculate(roots,True,False)
    corrected = calculate(roots,True,True)
    initial = calculate([(A,B),(A+B,C)])
    final = calculate([(B,C),(A,B+C)])
    charts = [initial,final]
    def diff(k):
        return max(abs(np.expm1(q[k]-common[k])) for q in charts)
    def overlap(i,j):
        return det(dag(i['spin'])@j['spin'])
    fc = [overlap(common,q) for q in charts]
    grad = np.array([q['grad'] for q in charts])
    return dict(S=S, tilt=max(abs(np.expm1(q['wave']-corrected['wave'])) for q in charts),
                normal=max(grad[:,0]), limit=max(grad[:,1]), missing_outer=min(grad[:,2]),
                error=max(q['err'] for q in [common]+charts),
                rotation=max(q['rotation'] for q in charts), slow=max(q['slow'] for q in charts),
                wave=diff('wave'), direct=abs(np.expm1(initial['wave']-final['wave'])),
                filled=max(abs(x-1) for x in fc), cross=abs(1-overlap(initial,final)),
                phase=max(q['phase'] for q in charts),
                no_density=diff('bare'), frozen=diff('flat'),
                no_character=max(q['uncorrected'] for q in charts))


def study(rank,power):
    records=[]
    for S in (256,2048,16384,131072):
        cases = [compare(rank,seed,S,shape,power)
                 for seed in (611,2023) for shape in [(.19,1.),(1.,1.),(1.,.19)]]
        controls = ['no_density','frozen','no_character','missing_outer']
        row={k:(min if k in controls else max)(p[k] for p in cases) for k in cases[0]}
        print(rank,power,row,flush=True)
        assert row['error']<1.e-12 and row['phase']<2.e-12
        assert row['rotation']*S**1.5<80 and row['slow']*S**2<500
        assert row['normal']*S**1.5<2000 and row['limit']*S**(1-power)<200
        if power!=.5:
            assert row['tilt']*S**1.5<3000
        exponent = 1-power
        assert max(row['wave'],row['direct'])*S**exponent<100
        assert max(row['cross'],row['filled'])*S**(2*exponent)<3000
        assert min(row[k] for k in controls)>.001
        records.append(row)
    return dict(rank=rank,power=power,tests=len(records)*len(cases),rows=records)


if __name__=='__main__':
    out = dict(reversal=root_test(),tests=[study(rank,power)
               for rank in [(4,1,2),(3,2,2),(4,1,1),(2,3,1),(1,4,1),(2,3,2)] for power in (0,.5,.75)])
    (DATA/'sevenmatch.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
