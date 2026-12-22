"""Classify slow interactions of two composite gravitons, Sec. S4.3.

Count possible color and Clifford degrees, without assuming supersymmetry
eliminates a diagonal interaction. The two fast inputs are the letter
bounds and the commuting zero of the term with one explicit sigma.
"""
from itertools import product
from fractions import Fraction
from pathlib import Path
import json


def rows(j):
    for ell in range(1,(2*j+1)//3+1):
        for F in range(1,ell+1,2):
            for m in range(ell-F+1):
                for e in range(ell-F-m+1):
                    twice = 2*j+1-3*ell-e-3*m
                    if twice>=0 and twice%2==0:
                        yield ell,F,m,e,twice//2


def mixed(j):
    for ell,F,m,e,y in rows(j):
        # Keep the two independent color symmetries, including for equal
        # block sizes. Each internal momentum or bracket is one adjoint.
        for f1,f2,e1,y1 in product(range(F+1),range(F+1),range(e+1),range(y+1)):
            if f1+f2>F:
                continue
            first,second=(f1,e1,y1),(f2,e-e1,y-y1)
            if min(sum(first),sum(second))<2 or first<second:
                continue
            # When ell=1 there is a pure multiplier vanishing for commuting
            # internal tuples. A degree-two invariant in each block is its
            # trace pairing and is detected on commuting tuples.
            killed = ell==1 and sum(first)==sum(second)==2
            odd = bool(f1%2 or f2%2)
            exponent = [Fraction(a[1],2)+a[2] for a in (first,second)]
            yield dict(order=j,ell=ell,external_spin=F-f1-f2,external_momentum=m,
                       factors=[first,second],zero=killed,odd=odd,
                       growth=list(map(float,exponent)))


def test():
    assert [len(list(rows(j))) for j in range(3,6)]==[2,5,6]
    cases = [r for j in (3,4,5) for r in mixed(j)]
    live = [r for r in cases if not r['zero']]
    assert min(r['order'] for r in live)==5
    assert all(r['odd'] and r['external_spin']==r['external_momentum']==0 for r in live)
    # Even before using an internal commutator in the ell=1 term,
    # a single factor carries at most three powers of its radius.
    max_weight=max(max(r['growth']) for r in live)
    assert max_weight==3 and max_weight+1<4.5
    control=[r for r in cases if not r['odd']]
    assert len(control)==1 and control[0]['factors']==[(0,0,2),(0,0,2)]
    # At six the same filters really do allow a diagonal slow term, e.g.
    # a relative fermion and one internal derivative on four color letters.
    beyond=[r for r in mixed(6) if not r['odd'] and not r['zero']]
    assert any(r['ell']==2 and r['external_spin']==1 for r in beyond)
    return dict(cases=cases,weight=max_weight,first_possible=beyond)


if __name__=='__main__':
    result=test()
    print(result['cases'])
    (Path(__file__).resolve().parents[1]/'data'/'sevenfeedback.json').write_text(
        json.dumps(result,indent=2,allow_nan=False)+'\n')
