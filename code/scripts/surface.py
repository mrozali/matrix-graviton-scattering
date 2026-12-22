"""Direct two-angle transform of a finite 211 aperture.

Keep the angle fixed in position space. Perform the exterior wave and
charge contraction without shrinking the switch or using a point source.
"""
import json
from pathlib import Path
from math import comb
import mpmath as mp
import numpy as np
from scipy.special import eval_gegenbauer,gamma,hyp2f1,roots_jacobi,jv
from scipy.integrate import quad_vec

DATA=Path(__file__).resolve().parents[1]/'data'
G=-16/(3*np.sqrt(6.))

def bessel(l,b):
    C=gamma(4.5)**2*gamma(l-1)/(8*gamma(l+4.5)*gamma(5.5))
    y=hyp2f1(l-1,-4.5,l+4.5,b*b)
    dy=hyp2f1(l,-3.5,l+5.5,b*b)*(l-1)*(-4.5)/(l+4.5)
    return C*b**l*y,C*b**(l-1)*(l*y+2*b*b*dy)

def jacobi(m):
    t,w=roots_jacobi(m,3,3)
    return t,w/w.sum()

def aperture(l,r,a,m):
    d=np.sqrt(1-r*r)
    h=d/(1+r)
    t,w=jacobi(m)
    # Incoming and outgoing outer vectors n and q in units of |x_i|.
    # The two entries are components along and perpendicular to n.
    n=np.zeros((m,2))
    n[:,0]=1
    M=np.stack([t,np.sqrt(1-t*t)],axis=1)
    q=r*n+d*a*M
    y=r*a*M-d*n
    def length(z):
        return np.linalg.norm(z,axis=-1)
    def dot(u,v):
        return (u*v).sum(axis=-1)
    v,b=length(y),length(q)
    u,Q=y/v[:,None],q/b[:,None]
    assert b.max()<1
    x=dot(n,Q)
    j=dot(u,M)
    # Clifford vector in the normalized trace, with the (1+r)^8 stripped.
    V=h*(j[:,None]*u-M/9)-a*((j*j-1/9)[:,None]*n+
           (h*h*j)[:,None]*(dot(n,u)[:,None]*M-t[:,None]*u))
    B,D=bessel(l,b)
    P=eval_gegenbauer(l,3.5,x)/comb(l+6,6)
    T=7*eval_gegenbauer(l-1,4.5,x)/comb(l+6,6)
    gradient=((2*B-b*D)*P)[:,None]*n-(D*P)[:,None]*Q
    gradient+=(B*T)[:,None]*((Q-x[:,None]*n)-(n-x[:,None]*Q)/b[:,None])
    measure=18**2*G*(1+r)**8/(512*a*v**9)
    full=measure*dot(V,gradient)
    omitted=measure*h*dot(j[:,None]*u-M/9,gradient)
    return np.array([w@full,w@omitted])

def point(l,sign,digits):
    """Momentum-space trace with unit-normalized angular averages."""
    with mp.workdps(digits):
        r=sign/mp.sqrt(3)
        coeff=32/(3*mp.sqrt(6))*(1-r*r)**mp.mpf('-5.5')*(1+r)**8/256
        def integrand(x):
            H=1+r*r-2*r*x
            A=(1+r*r)*x-2*r
            P=mp.gegenbauer(l,mp.mpf('3.5'),x)/comb(l+6,6)
            return 35*(1-x*x)**3*(A*A/H-H/9)*P/32
        return float(coeff*mp.quad(integrand,[-1,0,1]))

def radial(l,b,end):
    """Bessel integral and its derivative, no hypergeometric formula."""
    def j(n,z):
        return 2**3.5*gamma(4.5)*jv(n+3.5,z)/z**3.5
    def kernel(R):
        v=j(l,b*R)
        return j(l,R)/R**3*np.array([v,l*v/b-R*j(l+1,b*R)])
    # Integrate in panels so that the oscillatory tail is sampled too.
    value,bound=quad_vec(kernel,0.,end,points=np.arange(4,end,4.),
                         epsrel=2.e-13,epsabs=1.e-26,limit=1500)
    return value,bound

def relative(x,y):
    return float(np.max(abs(x/y-1)))

def coefficient_identity():
    """Compare all powers of the signed Jacobi entry for any degree l>=2."""
    import sympy as sp
    l,j=sp.symbols('l j',integer=True)
    a=sp.Rational(9,2)
    L=l+j
    # Divide the three successive terms of (1-r^2)^2 times the
    # momentum moment by the j-th series coefficient in the Bessel integral.
    D=(l-1)*l*a*(a-1)
    t0=(L-1)*L*(j-a)*(j-a+1)/D
    t1=(L-1)*(j-a)*(L+a-1)*j/D
    t2=(L+a-1)*(L+a-2)*j*(j-1)/D
    y=l+2*j
    target=(8*y*(y-2)+l*(l+7))/(9*l*(l-1))
    residue=sp.factor(t0-2*t1+t2-target)
    assert residue==0
    return str(residue)

def run():
    coefficient=coefficient_identity()
    radial_rows=[]
    for l in (2,3,6,10):
        for b in (.4,.62,.85):
            slow,_=radial(l,b,320)
            integral,bound=radial(l,b,640)
            exact=np.array(bessel(l,b))
            radial_rows.append(dict(l=l,b=b,closed=list(exact),direct=list(integral),
                change=relative(slow,integral),error=relative(integral,exact),bound=bound))
    rows=[]
    for l in range(2,11):
        for sign in (1,-1):
            p=point(l,sign,45)
            assert p==point(l,sign,65)
            for a in (.05,.2,.4):
                r=sign/np.sqrt(3.)
                q=aperture(l,r,a,72)
                lo=aperture(l,r,a,40)
                rows.append(dict(l=l,sign=sign,a=a,point=p,value=q[0],omit_outer=q[1],
                                 error=relative(q[0],p),change=relative(lo[0],q[0])))
    for name,records in [('radial',radial_rows),('angular',rows)]:
        print(name,len(records),max(t['error'] for t in records),
              max(t['change'] for t in records))
    print(rows[2],rows[5])
    (DATA/'surface.json').write_text(json.dumps(dict(residue=coefficient,radial=radial_rows,surface=rows),
                                                  indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    run()
