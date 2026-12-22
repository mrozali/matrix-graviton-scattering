"""Physical binary recursion of Sec. S2.4. No spectral model.

An entry is S^(-g/2) d^(h/2), with m scaled exterior derivatives
and f relative Majoranas. Adj = True means a square-summable factor
from one of the three internal solutions. All allowed contractions and
all placements of the single new derivative are upper lists.
"""
from pathlib import Path
from typing import NamedTuple
import json


class Term(NamedTuple):
    g: int
    h: int
    m: int
    f: int
    adj: bool=False

    def w(self):
        return 6*self.m+3*self.f


def compose(U,V,stop):
    return {Term(a.g+b.g,a.h+b.h,b.m+n,a.f+b.f-2*j,a.adj or b.adj)
            for a in U for b in V if a.g+b.g<=stop
            for n in range(a.m+1) for j in range(1+min(a.f,b.f))}


def comm_q(V):
    out=set()
    for g,h,m,f,old in V:
        out.add(Term(g+2,h,m,f+1,old))
        if f:
            out.update(Term(g+2,h,m+k,f-1,old) for k in range(2))
    return out


def check(limit):
    stop=2*limit
    # The three entries of the oscillator source in the charge before projection.
    # f counts relative letters only. Internal momentum may also land
    # on a coefficient, improving this bound.
    T=set()
    direct=set()
    for ell in range(1+stop//3):
        for n in range(1+stop//2):
            for base,h,m,t in [(2,0,0,1),(3,1,0,0),(5,0,1,0)]:
                g=base+3*ell+2*n
                if g>stop:
                    continue
                for f in range(ell+t+1):
                    z=Term(g,h+2*n,m,f)
                    T.add(z)
                    if g%2:
                        continue
                    if ell==0 and base==2:
                        if n>=2:
                            direct.add(z._replace(h=z.h-3))
                    else:
                        direct.add(z)
    assert all(z.w()<=z.g+1 and z.h<=z.g-2-3*z.m for z in T)
    # Fast action on the smooth line vanishes on commuting arrays.
    Ephi={Term(2*n-1,2*n-3,0,0) for n in range(2,limit+1)}
    Taylor={Term(2*n,2*n,0,0) for n in range(limit+1)}
    EQ={Term(2*n-1,2*n,0,0) for n in range(1,limit+1)}
    b={Term(0,-9,0,0)}
    # Include parallel normalization, displacement and all perpendicular
    # solutions allowed by the induction. The grade-five parallel term
    # is set to zero. Grade three can have only external m=1 on b.
    H=set()
    for i in (3,4,5):
        for m in (0,1):
            for f in range(4):
                if 2*m+f<=i-2:
                    H.add(Term(2*i,2*i-10,m,f,True))
                if i<5 and f%2==0 and 2*m+f<=2:
                    H.add(Term(2*i,2*i-10,m,f,True))
    # q commuted through Phi H remains in the vacuum. D_b H does too.
    # A projected D_b on QX differentiates the projector only.
    def excited(X):
        db={z._replace(h=z.h+1) for z in X if not (z.g==3 and z.f==1)}
        v=compose(T|Ephi,b|H,stop)|compose(T|EQ,X,stop)|comm_q(X)|db
        return compose(Taylor,v,stop)
    X=set()
    columns=[]
    for g in range(3,13):
        row={z._replace(g=g) for z in excited(X) if z.g==g-1}
        assert row and all(z.w()<=g for z in row)
        assert all(z.h<=g-12-(1 if z.adj else 3*z.m) for z in row)
        if g==4:
            assert all(z.f==z.m==0 for z in row)
        X.update(row)
        columns.append([g,max(z.m for z in row),max(z.f for z in row)])
    # At the highest spin/derivative weight there can be no nonscalar
    # daughter. T^Y, Y powers and D_b are all strict in this count.
    assert all(z.g+1>z.w() for z in T if z.h>0)
    assert all(z.g>z.w() for z in H if z.g>6)
    vac=compose(direct,b|H,stop)|compose(T|Ephi,X,stop)
    vac={z for z in vac if z.g%2==0}
    assert all(z.g>=6 and z.h<=z.g-14-int(z.adj) for z in vac)
    sources=vac|comm_q(H)
    assert all(z.w()<=z.g+1 for z in sources)
    assert all(not z.m and z.f<=1 for z in sources if z.g==6)
    # Three inherited weights. The intact source d^(i-7) costs d^-1
    # after weighting. The inherited one uses the preceding solution.
    for z in sources:
        if z.g<=10:
            assert z.h+12-z.g<=(-2 if not z.adj else 0)
    # The vacuum equation must be solved before estimating the total
    # residual. The first uncanceled degree is six in both rows.
    tail={z for z in excited(X)|sources if z.g>=12}
    assert max(z.m for z in tail)==3
    assert all(z.h<=z.g-(12 if z.adj else 11+3*min(1,z.m)) for z in tail)
    powers=[[m,max(z.h-z.g for z in tail if z.m==m and not z.adj),
             max(z.h-z.g for z in tail if z.m==m and z.adj)] for m in range(4)]
    # Negative controls. A bare, nonzero quadratic fast error without
    # the commuting zero, or omission of the last fast solve, would
    # spoil the required inequality.
    no_zero=compose({Term(13,14,0,0)},b,stop).pop()
    early={z for z in excited({z for z in X if z.g<12}) if z.g==11}
    assert no_zero.h>no_zero.g-11 and any(z.h==0 for z in early)
    return dict(limit=limit,columns=columns,powers=powers,excited=len(X),
                vacuum=len(vac),uncancelled=len(tail),
                controls=[no_zero.h-no_zero.g+11,max(z.h for z in early)])


if __name__=='__main__':
    results=[check(n) for n in (9,12,24)]
    assert all(r['columns']==results[0]['columns'] for r in results)
    path=Path(__file__).resolve().parents[1]/'data'/'trimercharge.json'
    path.write_text(json.dumps(results,indent=2)+'\n')
    print(results[-1])
