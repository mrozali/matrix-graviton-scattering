"""Checks of the partial-column calculation in Section S2.6.

Start with the charge (including density, gauge and line terms). Recover
the spin and color Gram tensor, the response to changing the input packet,
and the rank of the internal commutator algebra. No wave function is sampled.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from binaryosc import colors
from tripleosc import Edge, cof, acteven, act2, norm, eins, bracket


def check(a,b):
    w,fast,slow=colors(a,b)
    edge=Edge(None,None,binary=(w*np.eye(9)[8],fast,slow))
    g=eins('aij,bij->ab',edge.K,edge.K)/(2*w**3)
    kappa=a*b/w
    G=8*a*b*(a+b)/w**3
    d=len(slow)-1
    # A linear functional invariant under every infinitesimal internal
    # rotation must annihilate the span of these commutators.
    rank=0 if d==0 else int(np.linalg.matrix_rank(
        bracket(slow[1:],slow[1:],slow[1:]).reshape(d,d*d),tol=1.e-11))
    assert rank==d==a*a+b*b-2
    fields=[]
    for v in np.eye(16):
        A,B=cof(v)
        U,bad=edge.oscillator(A,B)
        D,F,C,H,gauge,measure=edge.rows(A,B)
        S,T=D+C,F+H
        L=-acteven(S,T,U)/(2*w)
        gram=eins('asmn,btmn->asbt',L.conj(),L)
        wanted=eins('ab,st->asbt',g,np.eye(16))
        G3=eins('asas->',gram)/2
        radial=eins('sat,t->as',gram[0],A[8])
        radial[0]-=kappa*A[8]
        # Stripped coefficient of the radial momentum in T_3 at R=1.
        # Compute the change directly from the charge on the old source.
        phase=-.5j*kappa
        X,Y=act2(phase*L,U)
        residue=np.hypot(norm(X+phase*S),norm(Y+phase*T))/2
        omitted=abs(phase)*np.hypot(norm(S),norm(T))/2
        fields.append([bad,norm(gauge+measure),norm(gram-wanted),abs(G3-G),
                       norm(radial),residue,omitted])
    errors=np.asarray(fields)
    assert errors[:,:6].max()<2.e-11 and errors[:,6].min()>1.
    return dict(channel=[a,b],rank=rank,spins=len(fields),kappa=kappa,
                G3=G,maxima=errors[:,:6].max(axis=0).tolist(),
                missing_change=float(errors[:,6].min()))


def phase_on_line():
    a,t,V,b=sp.symbols('a t V b',positive=True)
    mu=a/(a+1)
    w=sp.sqrt(1+t*t)
    R=sp.sqrt(mu)*b*w
    dot=mu*b*V*t
    uP=a*sp.sqrt(mu)*dot/(2*R**3)
    v0=sp.simplify(-uP*b**2/V)
    # Compare to the transport equation from Appendix B, both terms kept.
    assert sp.simplify(sp.diff(v0,t)-(2*a/w**2/(2*w)-2*a*3/(4*w**5)))==0
    assert sp.limit(v0,t,sp.oo)==sp.limit(v0,t,-sp.oo)==0
    return str(v0)


if __name__=='__main__':
    records=[check(*p) for p in ((1,1),(2,1),(3,1),(2,2))]
    payload=dict(columns=records,phase=phase_on_line())
    data=json.dumps(payload,indent=2,allow_nan=False)+'\n'
    (Path(__file__).resolve().parents[1]/'data'/'column_order.json').write_text(data)
    print(data,end='')
