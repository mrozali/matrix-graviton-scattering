"""Finite checks of the current and momentum shift in Secs. S2.4 and S2.6.

Only inputs are the real Clifford representation and the order constraints
of Secs. S2.4 and S2.6. No profile, wave function, force or amplitude is read.
"""
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from ward import clifford

def rows():
    # In each input column turn on exactly one momentum or one B_ij.
    # Strip the common gamma_9, the color generator and 1/(2 omega).
    g=clifford().astype(np.int64)
    eye=np.eye(16,dtype=np.int64)
    pairs=list(combinations(range(9),2))
    terms=np.zeros((3,45,8,16,16),dtype=np.int64)
    reduced=np.zeros_like(terms[0])
    for I in range(8):
        for j in range(9):
            terms[1,j,I]=-g[I]@g[j]
            terms[2,j,I]=2*(I==j)*eye
            reduced[j,I]=g[j]@g[I]
        for c,(i,j) in enumerate(pairs,9):
            two=g[i]@g[j]
            terms[0,c,I]=-two@g[I] if j<8 else -g[I]@two
            terms[1,c,I]=g[I]@two
            if j<8:
                reduced[c,I]=2*((I==i)*g[j]-(I==j)*g[i])
    total=terms.sum(axis=0)
    assert np.array_equal(total,reduced)
    # Gram for every real spinor by polarization. The momentum and
    # commutator coefficients acting on the state may be complex vectors.
    def gram(row):
        # 8*16 entries per column, each of modulus <= 2.
        m=row.transpose(0,3,1,2).reshape(45*16,128)
        assert abs(m).max()<=2
        a=(m@m.T).reshape(45,16,45,16).transpose(0,2,1,3)
        return a+a.swapaxes(-1,-2)
    diag=[1]*9+[int(j<8) for i,j in pairs]
    expect=16*np.diag(diag)[:,:,None,None]*eye
    assert np.array_equal(gram(total),expect)
    omitted=[int(np.count_nonzero(gram(total-t)-expect)) for t in terms]
    assert min(omitted)>0
    fraction=Fraction(sum(diag)-9,len(pairs))
    assert fraction==Fraction(7,9)
    # There are 8 spatial oscillator rows of squared coefficient one
    # per momentum. Real color trace 2, spin covariance 1/2, Gaussian
    # covariance 1/(2 omega), and the common 1/(4 omega^2).
    assert 8*2*Fraction(1,2)*Fraction(1,2)*Fraction(1,4)==1
    return dict(inputs=len(diag),spins=16,gram_entries=int(expect.size),
                transverse=sum(diag)-9,longitudinal=diag.count(0),
                fraction=str(fraction),omitted_gram_mismatches=omitted)

def orders():
    # g twice the inverse power, f relative Majoranas, m derivatives.
    # A commutator with an external Majorana vanishes for f=0 (even J).
    terms=[(g,f,m) for g,f,m in product(range(13),range(5),range(3))
           if 6*m+3*f<=g]
    one=[(g,f,m) for g,f,m in terms if f and m]
    two=[(g,f,m) for g,f,m in terms if m==2]
    assert two==[(12,0,2)]
    assert min(g for g,f,m in one)==9
    assert [(g,f,m) for g,f,m in one if g<=9]==[(9,1,1)]
    # The full shift of one derivative, multiplied by L^(3/2).
    assert all(3+6-g<=0 for g,f,m in one)
    # A spin-independent term of grade three would grow as L^(3/2)
    # after the prefactor if it survived the commutator.
    assert (6,0,1) in terms and (6,0,1) not in one
    # For the cut at S^(1/3), multiply the cutoff slope and the
    # dimer norm in the S-scaled charge. The weakest other lift
    # remainder is S^(-1/2); choose a shell record strictly above 4.
    cutoff=1-Fraction(1,3)-Fraction(9,2)/3
    record=Fraction(17,4)
    difference=Fraction(9,2)-Fraction(1,2)-record
    assert cutoff<Fraction(-1,2) and difference<0 and record<Fraction(9,2)
    return dict(first=one[0],second=two[0],cutoff=str(cutoff),
                test_difference=str(difference))

if __name__=='__main__':
    result=dict(current=rows(),shift=orders())
    path=Path(__file__).resolve().parents[1]/'data'/'current_review.json'
    output=json.dumps(result,indent=2)+'\n'
    path.write_text(output)
    print(output,end='')
