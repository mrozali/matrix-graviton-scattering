"""Recompute the algebra and rotated-beam table in the scattering paper.

The input is the exchange of two normalized tails, not a BFSS simulation.
Sympy checks the cubic division. Integer arithmetic checks each residue
to the fourth power, with separate sign checks, on all transfers to N=64.
"""
import json
from pathlib import Path
from math import comb
import sympy as sp

def cubic():
    r,y = sp.symbols("r y")
    x=1-2*y
    h=1+r*r-2*r*x
    b=(1+r*r)*x-2*r
    for sign in (1,-1):
        w=((1+sign*x)/2)**4
        dx=-(1+sign*r)**8*(b*b/h-h/9)/(128*(1-r*r)**4)
        rem=sp.Poly(sp.cancel(dx+r*r*w/(2*h)),y)
        assert rem.degree()==3 and rem.nth(3)==r/8
        direct=((1-y)**2 if sign==1 else 0)
        assert sp.Poly(sp.cancel((direct-w)/(4*y)),y).nth(3)==-sp.Rational(1,4)
    p=lambda y: 1+4*y+10*y**2+20*y**3
    assert sp.expand((1-y)**4*p(y)+y**4*p(1-y))==1

def g4(a,b):
    # Fourth power in units of 2 pi^2, labeled daughters.
    return (a+b)*(a*b)**3

def check(a,b,c):
    n=a+b+c
    mass=(a+b)*c*a*(b+c)
    routes=[((a+b)*(b+c),a*c,b,g4(a,b)*g4(b,c),1),
            ((a+b)*a,(b+c)*c,a-c,g4(b+c,a-c)*g4(a-c,c),-1)]
    powers=[]
    for D,R,t,u4,sign in routes:
        assert D>R>0 and D-R==n*t
        assert 2*(D+R)==n*n-sign*(a+b-c)*(a-b-c)
        assert D*R==mass
        # fourth power of (r/d^3) U and the scalar residue in units of 4 pi^4
        powers.append((sign,R**2*D**4*u4,(n*t)**6))
        assert R**4*D**6*u4 == t**6*mass**7
    (s1,x1,z1),(s2,x2,z2)=powers
    assert s1*s2==-1 and x1*z2==x2*z1

def angular():
    # Even Funk-Hecke moments by beta integral.
    x=sp.Symbol("x")
    for j in range(0,18,2):
        p=sp.Poly(sp.gegenbauer(j,4,x),x)
        total=sum(p.nth(2*i)*sp.gamma(i+sp.Rational(1,2))*sp.gamma(sp.Rational(7,2))/
                  sp.gamma(i+4) for i in range(j//2+1))
        assert sp.simplify(total/p.eval(1)/53760 - sp.pi/(172032*comb(j+7,7)))==0

def caps():
    directory = Path(__file__).resolve().parents[1]
    if directory.name == "code":
        directory = directory.parent
    data=json.loads((directory/"data/rotatedcaps.json").read_text())
    assert abs(data[-1]['ref']/3.866976716395e-16-1)<1e-13
    assert max(r['max_change'] for r in data[:-1])<3.e-14
    rows={r['N']:r['ratios'] for r in data[-1]['grid']}
    # Values as printed in Table S1 of the technical note. The first two rows use
    # five or six digits after the decimal point, the others four significant digits.
    # At rank 768 the fourth digit of the first entry depends on the number of nodes.
    table={24: ("0.34117", "0.50623"),
           48: ("-0.003523", "-0.012369"),
           96: ("-1.769e-04", "-5.272e-04"),
           192: ("7.532e-07", "-1.359e-06"),
           384: ("1.929e-08", "-8.148e-08"),
           768: ("-6.53e-11", "-2.469e-10")}
    results={}
    for n, expected in table.items():
        fmt = {24: (".5f",".5f"), 48: (".6f",".6f"), 768: (".2e",".3e")}.get(n, (".3e",".3e"))
        calculated = tuple(format(v-1,f) for v,f in zip(rows[n],fmt))
        assert calculated == expected, (n,calculated,expected)
        results[n] = calculated
    return results

if __name__=="__main__":
    cubic()
    angular()
    count=0
    for n in range(4,65):
        for c in range(1,n//2):
            for j in range(c+1,n//2+1):
                check(n-j,j-c,c)
                count+=1
    assert count==sum(comb(n//2,2) for n in range(4,65))
    print("Exact cubic identity, residues for", count, "changes of partition, even J through 16 passed")
    import sys
    if "--identities" not in sys.argv:
        print(caps())
