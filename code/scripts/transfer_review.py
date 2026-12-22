"""Independent exact checks for the rank-four example in the technical note.

Only the final equality check reads another calculation. No trajectory,
vertex normalization, angular weight or gravitational coefficient is input.
Quantities C and the reduced transfer coefficient are in units of pi^4.
"""
from pathlib import Path
import json
import sympy as s

data = Path(__file__).resolve().parents[1]/'data'
z, t, y, x = s.symbols('z t y x')
R = s.Rational

def average(a):
    # normalized sphere measure in y=(1-x)/2
    return s.expand(sum(c*840/s.rf(i+4,4) for (i,), c in s.Poly(s.expand(a),y).terms()))

def polynomial():
    D=s.rf(t+8,12)
    P=t*(t-1)*(t-2)*(t-z)*(t-z+1)
    N=s.rf(z,5)/120
    nodes=[-4,-3,-2,-1]
    a=0
    for j in nodes:
        val=s.cancel((D/P).subs(t,j)*N*s.binomial(2-j,3))
        assert s.Poly(val,z).degree()<=3
        a+=val*s.prod((t-i)/(j-i) for i in nodes if i!=j)
    B=s.expand(a*P)
    assert s.degree(B,t)==8
    residues=sum(y**i * B.subs(t,-8-i)*(-1)**i/(s.factorial(i)*s.factorial(11-i)) for i in range(12))
    H=s.cancel(residues/(140*(1-y)**3))
    assert s.Poly(H,y,z).degree_list()==(8,5)
    for j in range(3):
        assert average(H*y**(4+j))==average(H*(1-y)**4*y**j)==0
    for j in range(7):
        assert s.simplify(average(H*y**j)-(s.binomial(6-j,3) if j<=3 else 0)*N)==0
    # Check the two Mellin zeros from the recovered y coefficients.
    poly=s.Poly(s.expand(140*(1-y)**3*H),y)
    for shift in (0,1):
        assert s.cancel(sum(v/(8+i+z-shift) for (i,),v in poly.terms()))==0
    # Beyond the two subtracted powers a transfer-dependent error can survive.
    assert s.cancel((B/D).subs({t:-1,z:1}))==1
    return H

def obstructions():
    # y^4 P_l + (1-y)^4 P_l. At l=2 there is one obstruction, at l=3 none.
    ranks=[]
    for l in (2,3):
        cols=[s.Poly(m*y**j,y) for m in (y**4,(1-y)**4) for j in range(l+1)]
        A=s.Matrix([[c.nth(i) for c in cols] for i in range(l+5)])
        ranks.append(A.rank())
        if l==2:
            assert A.T.nullspace()==[s.Matrix([20,10,4,1,0,0,0])/1]
        else:
            assert abs(A.det())==1
    assert ranks==[6,8]
    # Even scalar constraint on an ordinary mixed trace modulo degree two.
    W=(1+x)**4/16
    U=[s.Poly(W.subs(x,-x)*x**i-W*(-x)**i,x) for i in range(3)]
    A=s.Matrix([[u.nth(i) for u in U] for i in [1,3,5]])
    assert A.det()!=0
    return ranks,A.det()

def assignment():
    # Unit mass-metric spectator vectors on the labelled three-centre cover.
    allcos=[]
    for masses in ((1,1,1),(2,1,1)):
        total=sum(masses)
        axis=s.Matrix([s.sqrt(a) for a in masses])/s.sqrt(total)
        v=[]
        for j,a in enumerate(masses):
            xj=s.eye(3)[:,j]-axis*axis[j]
            v.append(xj/s.sqrt(xj.dot(xj)))
        allcos.append([s.simplify(v[1].dot(v[2])),s.simplify(v[0].dot(v[1]))])
    assert allcos==[[-R(1,2),-R(1,2)],[-R(1,3),-1/s.sqrt(3)]]
    # Resolved cover has 6 choices of retained pair vs. 4*3 and 3 labels.
    A=s.sqrt(R(6,4*3)); B=s.sqrt(R(6,3))
    assert s.simplify(A*B)==1 and 2*A*A==1
    return allcos

def numerators(r):
    h=1+r*r-2*r*x
    a=(1+r*r)*x-2*r
    return tuple(-2*(1+sgn*r)**8*(a*a-h*h/9)/(256*h) for sgn in (1,-1))

def circular():
    # The vector rotation is the product of the two reflections. Compare
    # the 44 character with the square of a circular matrix element
    # averaged over two orthonormal real polarization vectors u,v.
    n=9
    c=2*x**2-1
    trace=7+2*c
    trace2=7+2*(2*c*c-1)
    char=s.expand(((trace**2+trace2)/2-1)/44)
    uu=(trace**2+2*(7+2*c**2))/(n*(n+2))
    uv=(trace**2/n-uu)/(n-1)
    skew=2*(1-c**2)/(n*(n-1))
    assert s.expand((uu+uv)/2-skew-char)==0
    f=R(35,32)*(1-x*x)**3*char/(1-3*x*x/4)
    num,den=s.fraction(s.cancel(f))
    p,r=s.div(num,den,x)
    moment=s.expand(s.integrate(p,(x,-1,1))+
        (r/den).subs(x,0)*4*s.atanh(s.sqrt(3)/2)/s.sqrt(3))
    assert s.simplify(moment-R(1678,2673)+R(595,8019)*s.sqrt(3)*s.atanh(s.sqrt(3)/2))==0
    return dict(character=str(char),mean=str(moment),value=str(moment.evalf(15)))

def checks():
    H=polynomial()
    ranks,det=obstructions()
    cos=assignment()
    # Solve the elastic Ward equations with an arbitrary Jacobi rotation.
    r=s.Symbol('r')
    O,P=numerators(r)
    residual=s.cancel((y**4*O-(1-y)**4*P).subs(x,1-2*y))
    assert s.Poly(residual,y).degree()==5
    assert s.simplify(average(H.subs(z,1)*residual)+r*(1-r*r)**4/8)==0
    assert average(H.subs(z,1)*y**3*(1-y)**2/4)==R(1,4)
    C=[]; G=[]
    for j,a in enumerate((2,3)):
        c=cos[j][0]
        mu=R(a,a+1)
        # Fourier coefficient of r^-7 from 7 times the area of S^8.
        force=s.simplify(-R(15,16)*a*mu**R(3,2)*7*R(32,105))
        C.append(force)
        G.append(s.simplify(2*(1-c*c)**R(3,2)*force/c))
    # Match the two distinct pole residues independently. No elastic input.
    r0=abs(cos[1][1]); d=s.sqrt(1-r0*r0)
    W=(1+x)**4/16
    den=1-3*x*x/4
    trace=sum(numerators(sgn*r0)[0] for sgn in (-1,1))/d**11
    mult=[s.simplify(s.cancel(den*trace/W,extension=True).subs(x,sgn*2/s.sqrt(3))) for sgn in (-1,1)]
    assert mult[0]==mult[1]
    rem=s.cancel(trace-mult[0]*W/den,extension=True)
    assert s.Poly(rem,x).degree()==2
    A2=s.simplify(mult[0]**2*G[0]*G[1]/2)
    ratio=s.simplify(A2/s.prod(C))
    # The three gravity factors in the same convention.
    Ag=s.simplify(-16*4**2 * R(3,4)**R(9,4)/(2*4*s.sqrt(12)*s.sqrt(2)))
    assert s.simplify(A2-Ag**2)==0 and s.simplify(ratio-9*s.sqrt(6)/16)==0
    # Perturb the measured elastic residuals and only the 22 opening.
    d2,d3,b=s.symbols('delta2 delta3 b',real=True)
    shifted=[v*(1+4*u/c) for v,u,c in zip(G,(d2,d3),C)]
    rel=s.simplify(b*b*mult[0]**2*s.prod(shifted)/(2*A2))
    assert s.simplify(rel.subs({b:1,d2:0,d3:0})-1)==0
    # Compare to the existing Gram-matrix construction only now.
    archived=json.loads((data/'elasticward.json').read_text())
    assert all(s.expand(H.coeff(y,i)-s.sympify(val))==0 for i,val in enumerate(archived['H']))
    return dict(degrees=[8,5],angular_ranks=ranks,odd_determinant=str(det),
                mixed_per_product=str(mult[0]),mixed_remainder=str(s.factor(rem/mult[0])),
                C=list(map(str,C)),G=list(map(str,G)),amplitude=str(Ag),
                ratio=str(ratio),perturbed_ratio_factor=str(rel),circular=circular())

if __name__=='__main__':
    output=json.dumps(checks(),indent=2)+'\n'
    print(output,end='')
    (data/'transfer_review.json').write_text(output)
