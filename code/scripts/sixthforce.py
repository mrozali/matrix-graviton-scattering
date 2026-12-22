"""Vary the quadratic momentum term of X6 in the physical charge square.

Derive the separated contributions, then compute the square of a change
directly with the sixteen fast charges on sparse occupations. The latter
tests the normalization in the neutral oscillator space. See Sec. S4.4.
"""
from collections import defaultdict
from math import sqrt,fsum
from pathlib import Path
import json
import numpy as np
import sympy as s
import binaryosc as osc

DATA=Path(__file__).resolve().parents[1]/'data'


def algebra():
    M,t,r=s.symbols('M t r',real=True)
    w=s.sqrt(1+t*t)
    B,F=-s.sqrt(2)*t/(8*w**3),-1/(4*w**3)
    p=-M*t/(2*w**3)
    u=3/(4*w**5)
    b=16*M
    f=8*M
    norm=b*B**2+f*F**2
    assert s.cancel(p.diff(t)-2*w*norm+2*M*u)==0
    A=2*M*u*(p*p+norm+2*s.sqrt(2)*p*B+4*B*B)
    # Source in one pair and one flip. In the two-pair sectors sum the
    # distinct products first, then restore the Bose factors for equal modes.
    a=B.diff(t)+2*w*B*p
    c=F.diff(t)+2*w*F*p
    single=(14*M*a**2+2*M*(a+s.sqrt(2)*u)**2+f*c**2)/(2*w)
    dbl=2*w*(norm**2-b*B**4-f*F**4)+6*w*b*B**4
    D=s.factor(single+dbl)
    overlap=-((16*M*a+2*M*s.sqrt(2)*u)*B+8*M*c*F)/(2*w)
    def integ(expr):
        # Integrate in x=t/sqrt(1+t^2) after including dt/dx.
        x=s.Symbol('x')
        P=s.cancel(s.cancel(expr*w**11).subs(t,x/s.sqrt(1-x**2))*(1-x*x)**4)
        P=s.Poly(P,x)
        return s.factor(sum(2*a/(m+1) for (m,),a in P.terms() if m%2==0))
    IA,ID=integ(A),integ(D)
    assert IA==s.factor(M*(4*M*M+76*M+2)/105)
    assert s.expand(IA-ID)==-M
    # The force under z -> r z has an unphysical quadratic shift in
    # J*HJ-J*Jq^2. It is removed by the charge error.
    form=A+(r*r-2*r)*D-r*s.diff(overlap,t)
    defect=(r-1)**2*D
    assert s.cancel(form-defect-(A-D)+r*s.diff(overlap,t))==0
    out=dict(first=str(IA),omission=str(ID),one=str(integ(single)),two=str(integ(dbl)),
             M9=[str(z.subs(M,9)) for z in (IA,ID,IA-ID)])
    return out,s.lambdify((M,t),(A,D),'math')


def changes(M,t):
    # Choose the tangent along the first direction at a point where n=e9.
    # Each root has 2 x 8 bosons. From dC^t C the eight spin pairs
    # are (+i,-i) in this signed permutation representation of gamma_1.
    w=sqrt(1+t*t)
    y=3/(4*w**5)
    assert np.array_equal(osc.gamma[0][:8,8:],np.eye(8))
    modes=[]
    for k in range(M):
        for i in range(16):
            a=16*k+i
            modes.append(((a,a),0,-sqrt(2)*t/(8*w**3),sqrt(2)*(2*t*t-1)/(8*w**5),i%8==0))
        for i in range(8):
            modes.append(((),257<<(16*k+i),-1/(4*w**3),3*t/(4*w**5),False))
    z={}
    p=-M*t/(2*w**3)
    A=0.
    for i,(a,b,v,dv,special) in enumerate(modes):
        val=dv+2*w*p*v+(sqrt(2)*y if special else 0)
        z[a,b]=-val/(2*w)
        A+=2*M*y*v*v
        if special:
            A+=y*(p*p+2*sqrt(2)*v*p+4*v*v)
        if not b:
            z[a+a,0]=-sqrt(6)*v*v/2
        for aa,bb,v2,_,_ in modes[:i]:
            # Ordered fermions. Distinct flips in one root are interleaved.
            sign=1
            if b and bb and (b.bit_length()-1)//16==(bb.bit_length()-1)//16:
                sign=-1
            z[aa+a,b|bb]=-sign*v*v2
    return w,z,A


def maps():
    _,p,q=osc.colors(1,1)
    edge=osc.Edge(None,None,binary=(np.eye(9)[-1],p,q))
    maps=[]
    for v in np.eye(16):
        U,bad=edge.oscillator(*osc.cof(v))
        assert bad<1.e-13
        maps.append(([[ (j,U[i,j].conjugate()) for j in np.flatnonzero(U[i])] for i in range(16)],
                     [[ (i,U[i,j]) for i in np.flatnonzero(U[:,j])] for j in range(16)]))
    return maps


def apply(z,ops):
    # Row indices are fermions. Creation/annihilation signs are computed
    # from the occupied slots below each index. Bosons use normalized states.
    f2b,b2f=ops
    out=defaultdict(complex)
    for (a,b),amplitude in z.items():
        for l in set(a):
            c=list(a)
            c.remove(l)
            m=tuple(c)
            for i,U in b2f[l%16]:
                bit=1<<int(l-l%16+i)
                if b&bit:
                    continue
                s=-1 if (b&(bit-1)).bit_count()%2 else 1
                out[m,b|bit]+=s*U*sqrt(a.count(l))*amplitude
        bits=b
        while bits:
            bit=bits&-bits
            bits^=bit
            f=bit.bit_length()-1
            sign=-1 if (b&(bit-1)).bit_count()%2 else 1
            for j,U in f2b[f%16]:
                l=int(f-f%16+j)
                out[tuple(sorted(a+(l,))),b^bit]+=sign*U*sqrt(1+a.count(l))*amplitude
    return out


def run():
    exact,g=algebra()
    print(exact,flush=True)
    rows=[]
    op=maps()
    for M,t in [(1,0.),(1,.51),(2,-1.2),(4,.33),(9,-.4)]:
        w,z,A=changes(M,t)
        norm=w*fsum((len(a)+b.bit_count())*v*v for (a,b),v in z.items())
        expect=g(M,t)
        err=max(abs(A-expect[0]),abs(norm-expect[1]))
        vals=[]
        off=[]
        for o in op:
            E=apply(z,o)
            # Test the recovered vector, including cancellation into
            # sectors outside the two-mode construction.
            if M<=2 or len(vals)==0:
                H=apply(E,o)
                for (a,b),v in z.items():
                    H[a,b]-=(len(a)+b.bit_count())*v
                off.append(sqrt(fsum(abs(v)**2 for v in H.values())))
            vals.append(w*fsum(abs(v)**2 for v in E.values()))
        err=max(err,max(abs(v-expect[1]) for v in vals))
        assert max(err,*off)<5.e-12
        print(M,t,len(z),err,flush=True)
        rows.append(dict(M=M,t=t,states=len(z),error=err,first=A,norm=norm,charges=vals,recovered=off))
    return dict(exact=exact,rows=rows)


if __name__=='__main__':
    (DATA/'sixthforce.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
