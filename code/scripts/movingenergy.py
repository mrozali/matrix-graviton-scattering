"""Independent local energy of one moving rectangular color (Sec. S3.2).
Compute the real quadratic form before any integration over the trajectory.
All frequencies are divided by the impact parameter. No scattering data.
"""
from pathlib import Path
import json
import sympy as s
import numpy as np
from scipy.special import roots_legendre

t=s.Symbol("tau",real=True)
e=s.Symbol("eps",real=True)
w=s.sqrt(1+t*t)
D=lambda f:s.diff(f,t)
def coeff(f,j):
    return s.cancel(s.expand(f).coeff(e,j))

def quadratic_limit(n,d):
    n0,n2,n4=[coeff(n,j) for j in [0,2,4]]
    d0,d2,d4=[coeff(d,j) for j in [0,2,4]]
    a=s.factor(n0/d0)
    b=s.factor((n2-a*d2)/d0)
    c=s.factor((n4-a*d4-b*d2)/d0)
    return s.Matrix([a,b,c])

def oscillator(c):
    # |psi> = (u/pi)^.25 exp(-(u+i*y) x^2/2). Solve the Gaussian
    # equation through order 2. The sign of -i d/dtau matters.
    a=s.factor(D(w)/(2*w))
    b=s.factor((a*a-D(a)+c/w**4)/(2*w))
    u=w+e**2*b
    y=e*a
    z=u+s.I*y
    residual=s.I*e*D(z)-z*z+w*w+c*e**2/w**4
    assert all(s.simplify(coeff(residual,j))==0 for j in [0,1,2])
    n=u*u+y*y+w*w+c*e**2/w**4-e*D(y)
    E=quadratic_limit(n,4*u)
    assert s.simplify(E[2]+b*b/(4*w))==0
    # Phase making <instantaneous|psi> positive.
    theta=s.Matrix([0,a/(4*w),-a*b/(8*w**2)-a**3/(48*w**3)])
    return E,theta

def spin():
    # Real moving eigenbasis. Flip the upper vector to fix the sign of h.
    h=1/(2*w*w)
    a=-h/(2*w)
    b=-D(a)/(2*w)
    z=s.I*e*a+e**2*b
    residual=s.I*e*D(z)-2*w*z-s.I*e*h*(1+z*z)
    assert all(s.simplify(coeff(residual,j))==0 for j in [0,1,2])
    m=e**2*a*a+e**4*b*b
    n=w*(m-1)+2*e**2*h*a+e**4*(b*D(a)-a*D(b))
    return quadratic_limit(n,1+m)

def integrated(f):
    n,d=s.fraction(s.factor(f))
    r=s.expand_power_base(d,force=True).as_powers_dict()[1+t*t]
    c=s.simplify(d/w**(2*r))
    assert not c.has(t)
    z=0
    for (i,),a in s.Poly(n,t).terms():
        assert i%2==0
        h=s.Rational(i+1,2)
        assert r>h
        z+=a*s.gamma(h)*s.gamma(r-h)/(s.gamma(r)*c)
    return s.simplify(z)

def main():
    ordinary,theta=oscillator(0)
    moving,phi=oscillator(3)
    doublet=spin()
    raw=14*ordinary+2*moving+8*doublet
    rotation=14*theta+2*phi
    local=[s.factor(f+D(g)) for f,g in zip(raw,rotation)]
    primitive=-t*(23*t*t+33)/(48*w**9)
    assert local[0]==0
    assert s.simplify(local[1]-D(t/(2*w**3)))==0
    assert s.simplify(local[2]-D(primitive)+15/(16*w**7))==0
    for f in [primitive,t/(2*w**3),*rotation]:
        assert all(s.limit(f,t,v)==0 for v in [s.oo,-s.oo])
    moments={name:list(map(str,map(integrated,row[1:]))) for name,row in
             [('ordinary',ordinary),('moving',moving),('doublet',doublet),
              ('polar',local),('omit_constraint',16*ordinary+8*doublet)]}
    assert moments["polar"]==['0','-1'] and moments["omit_constraint"]!=moments["polar"]
    fourier=s.factor(-s.Rational(15,16)*4*s.pi**s.Rational(9,2)/s.gamma(s.Rational(7,2)))
    assert fourier==-2*s.pi**4
    errors=[]
    for n in [64,128]:
        x,g=roots_legendre(n)
        z=np.tan(x*np.pi/2)
        def evaluate(f):
            return float(np.sum(g*np.pi/2*(1+z*z)*s.lambdify(t,f,'numpy')(z)))
        errors.append(max(abs(evaluate(local[1])),abs(1+evaluate(local[2]))))
    assert max(errors)<2.e-13
    return dict(integrals=moments,raw=[str(s.factor(f)) for f in raw],polar=list(map(str,local)),
                gamma=str(s.factor(rotation[2])),derivative=str(primitive),
                numeric=errors,fourier=str(fourier))
if __name__=="__main__":
    payload=json.dumps(main(),indent=2,allow_nan=False)+'\n'
    (Path(__file__).resolve().parents[1]/'data'/'movingenergy.json').write_text(payload)
    print(payload,end='')

