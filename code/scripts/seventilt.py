"""Exact slice comparison for displaced noncommuting rectangles, Eq. (E.2).

Numerical checks of the projected Gaussian, its volume and its distance
from the physical oscillator line. This calculation never substitutes a
new fast state in the differentiated physical current.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import block_diag, null_space, det
from dimer_matching import dag,norm
from seams import rectangle
from sevenmatch import fill

DATA = Path(__file__).resolve().parents[1]/'data'


def positive_log(A):
    vals = np.linalg.eigvalsh(A)
    assert min(vals)>0
    return np.log(vals).sum()


def trial(a,b,seed):
    # The long gap sets the unit. Spatial and color components of each
    # internal displacement are independent except for tracelessness.
    rng=np.random.default_rng(seed)
    def retained(q):
        y=rng.normal(size=(9,q,q))+1j*rng.normal(size=(9,q,q))
        y=(y+dag(y))/2
        return y-y.trace(axis1=1,axis2=2)[:,None,None]*np.eye(q)/q
    Y=np.stack([block_diag(u,v) for u,v in zip(retained(a),retained(b))])
    Y/=norm(Y)
    A,B=list(range(a)),list(range(a,a+b))
    delta=rectangle(Y,A,B)
    d=a*b
    eye=np.eye(d)
    vertical=np.eye(9)[8]
    tilted=.6*vertical+.8*np.eye(9)[0]
    natural=vertical[:,None,None]*eye
    z=rng.normal(size=8*d)+1j*rng.normal(size=8*d)
    z/=norm(z)

    def compare(H):
        # H is a 9d by d map from gauge parameters to orbit normals.
        column=np.vstack(H)
        vals,V=np.linalg.eigh(dag(column)@column)
        G=(V*np.sqrt(vals))@dag(V)
        Gi=np.linalg.inv(G)
        U=column@Gi
        P=np.eye(9*d)-U@dag(U)
        D=np.kron(np.eye(9),G)
        T=D-column@Gi@dag(column)
        Tp=P@D@P
        assert norm(Tp@column)+norm(P@T@P-Tp)<3.e-13
        # The exact commutator controls the error in any slice.
        K=np.vstack([G@h-h@G for h in H])
        assert norm(T@U-K@Gi)<2.e-13
        assert norm(T-Tp)<=2*norm(K@Gi)+1.e-13
        def restrict(n):
            e=np.kron(null_space(n[None,:]),eye)
            g=sum(x*y for x,y in zip(H,n))
            L=P@e
            phys=dag(e)@T@e
            ref=dag(e)@Tp@e
            ld=positive_log(g)
            ratio=positive_log(dag(L)@L)-2*(ld-positive_log(G))
            return dict(e=e,H=g,ref=ref,old=phys,density=ld,
                        cov=abs(ratio),error=norm(phys-ref),F=fill(H,n))
        f,j=map(restrict,[vertical,tilted])
        # Change of gauge w -> w - H (n.H)^-1 (n.w).
        n=np.kron(tilted[None,:],eye)
        map01=dag(j['e'])@(f['e']-column@np.linalg.solve(j['H'],n@f['e']))
        assert norm(P@(j['e']@map01-f['e']))<1.e-13
        def log_ratio(key,drop=False):
            def log(u,v):
                k=u[key]
                return .5*(positive_log(k)-np.vdot(v,k@v).real)-(0 if drop else u['density'])
            return abs(log(f,z)-log(j,map01@z))
        projection=norm(f['ref']-dag(map01)@j['ref']@map01)
        old=norm(f['old']-dag(map01)@j['old']@map01)
        angle=abs(det(dag(f['F'])@j['F'])-1)
        test=max(projection,f['cov'],j['cov'],log_ratio('ref'))
        assert test<1.e-12 and log_ratio('ref',True)>.2
        return dict(new=test,unprojected=old,raw=log_ratio('old'),
                    binary=f['error'],tilted=j['error'],phase=angle,
                    without_measure=log_ratio('ref',True))
    # A whole family of commuting displacements, not just the point H=e9.
    diag=np.stack([np.diag(np.diag(y)) for y in delta])
    c=compare(natural+.25*diag)
    assert max(c[k] for k in ('phase','binary','tilted','raw','unprojected'))<1.e-12
    records=[compare(natural+t*delta) for t in (.08,.04,.02,.01,.005)]
    slopes={k:float(np.log2(records[-2][k]/records[-1][k]))
            for k in ('binary','tilted','unprojected')}
    assert abs(slopes['binary']-3)<.05
    assert max(abs(slopes[k]-2) for k in ('tilted','unprojected'))<.05
    return dict(pair=[a,b],seed=seed,commuting=c,checks=records,powers=slopes)


if __name__=='__main__':
    rows=[trial(a,b,seed) for a,b in [(4,1),(4,2),(2,1),(2,2),(3,2)]
          for seed in (772,614,1112,5101)]
    print(len(rows),max(v['new'] for t in rows for v in t['checks']))
    print({k:[f(t['powers'][k] for t in rows) for f in (min,max)] for k in rows[0]['powers']})
    (DATA/'seventilt.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
