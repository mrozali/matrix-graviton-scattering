"""Disjoint fixed-angle beams with pure graviton polarizations, Sec. 7.3 and Appendix D.

Expand in the small, bounded dot product only. Contract the two transverse
spheres first, keeping the rank sums and finite aperture. Independently
integrate in ten dimensions, without any rank decomposition.
"""
from pathlib import Path
from math import comb,factorial,prod
from functools import lru_cache
import json
import numpy as np
from scipy.special import roots_legendre

DATA=Path(__file__).resolve().parents[1]/'data'
R=np.longdouble
pi=np.arccos(R(-1))
u0=1-1/R(288)
cut=10


def df(j):
    return prod(range(1,2*j,2))


def denom(d,j):
    return prod(d+2*i for i in range(j))


def radial(N,k,npts):
    # n_a = a for the beam centred at cos(beta) e_5 + sin(beta) e_10.
    # With no partition decomposition, a is the full polar cosine.
    d=8 if N else 9
    target=R(k)/3
    if N:
        q=2*np.arange(1,N,dtype=R)/N-1
        q=q[abs(q-target)<1/R(12)]
        v=np.sqrt(1-q*q)
        fac=2*v**7/N*35/32
        cs=np.sqrt(1-target**2)
    else:
        q=np.array([0],dtype=R)
        v=np.array([1],dtype=R)
        fac=R(1)
        cs=R(1)
    lo=(u0-q*target)/(cs*v)
    idx=lo<1
    a0=lo[idx][:,None]
    x,w=roots_legendre(npts)
    # Renormalize the Legendre weights on the constant.
    t=(1-x.astype(R))/2
    a=1-(1-a0)*t
    v=v[idx,None]
    q=q[idx,None]
    b=np.maximum(R(0),1-a*a)
    u=cs*v*a+target*q
    # Smooth profile as a function of chordal distance squared.
    g=np.exp(-R('.3')*(1-u)/(u-u0))
    wt=w.astype(R)/np.sum(w.astype(R))*(1-a0)*b**(R(d)/2-1)
    if N:
        wt*=fac[idx,None]
    rho=v**2*b
    norm=sum(comb(4,j)*u**(8-2*j)*rho**j*R(denom(3,j))/denom(d,j) for j in range(5))
    inv=np.sum(wt*g*g*norm)
    assert inv>0
    # For fixed r,m,n,h, the angular average of (u+i v n7)^4 has
    # powers (v a)^(2m) from axial products, rho^(n+h) otherwise.
    # j is the number of pairs longitudinal to the rank direction.
    @lru_cache(None)
    def moment(j,m,s):
        T=(wt*g*q**(2*j)*(v*a)**(2*m)*rho**s)
        return [np.sum(T*((-1)**l*comb(4,2*l)*u**(4-2*l)*rho**l))*df(l)/R(denom(d,s+l))
                for l in range(3)]
    return moment,inv,q.ravel()


def evaluate(N,k,npts):
    A,na,qa=radial(N,0,npts)
    B,nb,qb=radial(N,k,npts)
    if N:
        assert max(abs(qa))<min(qb)
    common=7 if N else 8
    pieces=[]
    for r in range(cut+1):
        part=R(0)
        for j in range(r+1 if N else 1):
            for m in range(r-j+1):
                for n in range(r-j-m+1):
                    h=r-j-m-n
                    x=A(j,m,n+h)
                    y=B(j,n,m+h)
                    # Coefficient of the dot product of the remaining
                    # independent Gaussian vectors in common dimensions.
                    # At the two distinct polarization axes the even
                    # insertions increase the generating exponent.
                    W=sum(a*b*R(denom(common+2*i+2*l,h)) for i,a in enumerate(x) for l,b in enumerate(y))
                    part+=R(factorial(2*r))*W/(R(factorial(2*j))*2**(m+n+h)*factorial(m)*factorial(n)*factorial(h))
        pieces.append(part*2/(53760*np.sqrt(na*nb)))
    return sum(pieces),pieces,[len(qa),len(qb)]


def run():
    vals=[]
    for pts in (96,156,256):
        ref,terms,_=evaluate(0,0,pts)
        print('continuum',pts,ref,flush=True)
        rows=[]
        for N in (18,24,36,48,64,72,96,128,144,192,256,288,384,512,576,768,1024,1536,2048):
            y,t,a=evaluate(N,1,pts)
            z,u,b=evaluate(N,2,pts)
            row=dict(N=N,samples=[a,b],ratios=[float(y/ref),float(z/ref)],gap=float((y-z)/ref),
                     amplitudes=[float(y),float(z)],orders=[float(t[0]/y),float(u[0]/z)])
            if pts==256:
                print(N,*['% .7g'%q for q in [y/ref-1,z/ref-1,(y-z)/ref]],a,b)
            rows.append(row)
        vals.append(dict(nodes=pts,ref=float(ref),series=[float(v) for v in terms],grid=rows))
    for p in vals[:-1]:
        e0=abs(p['ref']/vals[-1]['ref']-1)
        e1=max(abs(y-x) for r,s in zip(p['grid'],vals[-1]['grid']) for y,x in zip(r['ratios'],s['ratios']))
        print('change',e0,e1)
        p.update(delta=e0,max_change=e1)
    return vals


if __name__=='__main__':
    (DATA/'rotatedcaps.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
