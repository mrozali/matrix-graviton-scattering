"""Elastic BFSS normalization using only l=3,...,12 (Sec. 3.2 and Section S3.4 of the technical note).
All checks use exact arithmetic. Couplings are solved for, never supplied.
"""
from pathlib import Path
import json
from math import comb, factorial
import sympy as s

DATA = Path(__file__).resolve().parents[1]/'data'
m,y,z,u = s.symbols('m y z u')
w = 140*y**3*(1-y)**3
N = s.prod(z+i for i in range(5))/120


def mean(poly):
    return s.expand(sum(v*s.Rational(840,(n+4)*(n+5)*(n+6)*(n+7))
                        for (n,),v in s.Poly(poly,y).terms()))


def test():
    # Seven moments of K_z in the positive measure (1-y)^2 w dy.
    G = s.Matrix(7,7,lambda i,j: s.Rational(140*factorial(3+i+j)*factorial(5),
                                            factorial(9+i+j)))
    values = [s.cancel(N*comb(6-i,3)/((z+4-i)*(z+3-i))) for i in range(4)]
    K = sum(v*y**i for i,v in enumerate(G.inv()*s.Matrix(values+[0]*3)))
    # Integrate by parts in angle only. z stands for m d/dm at fixed y.
    g = w*y**4*(1-y)**2*K
    for shift in (0,1):
        g = (z+shift)*g+y*s.diff(g,y)
    H = s.cancel(g/(w*y**4))
    assert s.degree(H,y)==8 and s.degree(H,z)==5
    for i in range(3):
        for character in (y**4,(1-y)**4):
            assert mean(H*character*y**i)==0
    for j in range(1,5):
        assert mean(H*y**(4-j))==s.expand(N*comb(j+2,3))
    # Check the z=1 specialization independently with the double zeros of Section S3.4 of the technical note.
    cubic = json.loads((DATA/'traceweights.json').read_text())['polynomial']
    assert s.expand(H.subs(z,1)-sum(s.Rational(t)*y**i for i,t in enumerate(cubic)))==0
    return H


def fixed_transfer(H):
    # Check the actual adjoint weights by pushing forward to u=my.
    # A C^5 compact packet on 1<m<2 suffices for the test polynomial.
    # The high monomial makes both variable integration limits polynomial.
    radial = s.Poly(m**20*(m-1)**6*(2-m)**6,m)
    W = s.Poly(w*y**4*H,y,z)
    def push(b,low,freeze=False):
        ans = {}
        for (n,),c in radial.terms():
            for (j,l),v in W.terms():
                power = n+b-j-1
                assert power>0
                factor = c*v*(1 if freeze else (-n)**l)/power
                ans[j] = ans.get(j,0)+factor*2**power
                other = j+power if low==u else j
                ans[other] = ans.get(other,0)-factor
        return s.Poly(sum(v*u**i for i,v in ans.items()),u)
    for b in (0,1):
        for low in (1,u):
            assert push(b,low).is_zero
            assert not push(b,low,True).is_zero
    # For m^2/u, the force, the weight must give exactly the radial integral.
    moment = 0
    for low in (1,u):
        val = push(2,low)
        for (j,),v in val.terms():
            assert j>0
            moment += v*(1 if low==1 else 2**j-1)/j
    norm = radial.integrate()
    assert moment==norm.eval(2)-norm.eval(1)>0
    return str(moment)


def protected_cubic(g2):
    """Vertex normalization from Herderschee and Maldacena, PDF Eq. (15)."""
    P9,p9 = s.symbols('P9 p9')
    def square(a,b):
        total = a+b
        mu = s.Rational(a*b,total)
        p1 = s.Rational(a,total)*P9+s.sqrt(mu)*p9
        p2 = s.Rational(b,total)*P9-s.sqrt(mu)*p9
        delta = s.expand(b*p1-a*p2)
        assert s.simplify(delta-total*s.sqrt(mu)*p9)==0
        canonical = delta**2*total**2/((a*b)**2*s.sqrt(a*b*total))
        stripped = s.simplify(canonical/p9**2)
        assert s.simplify(stripped-total*mu**(-s.Rational(3,2)))==0
        return stripped**2*mu**s.Rational(9,2)/(1+(a==b))
    ratio = s.simplify(square(2,1)/square(1,1))
    assert ratio==4*s.sqrt(3) and s.simplify(ratio-g2[3]/g2[2])==0
    return ratio


def crossed_poles(a,normalized_tree,ward_ratio):
    """The elastic tree in units of k^2 C, for both traces."""
    x = 1-2*y
    pole = s.solve(s.denom(s.cancel(normalized_tree)),y)
    assert len(pole)==2 and 0 in pole
    star, = set(pole)-{0}
    assert star==s.Rational((a+1)**2,4*a)>1
    assert s.cancel(4*y*(1-y/star)*normalized_tree-1)==0
    r = -s.S.One/a
    d = s.sqrt(1-r*r)
    h = 1+r*r-2*r*x
    b = (1+r*r)*x-2*r
    def residue(expr):
        return s.cancel((y-star)*expr).subs(y,star)
    for sign in (1,-1):
        trace = (1+sign*x)**4*normalized_tree/16
        direct = (1-y)**2/(4*y) if sign==1 else s.S.Zero
        exchange = -2*(1+sign*r)**8*(b*b-h*h/9)/(256*d**11*h)
        ratio = s.simplify(residue(trace)/residue(exchange))
        assert s.simplify(ratio-2*d**3/r)==0
        assert s.simplify(ratio-ward_ratio)==0
        rest = s.cancel(trace-direct-ratio*exchange)
        assert not s.denom(rest).has(y) and s.degree(rest,y)==2
        # A factor-of-two error leaves a pole, which no quadratic can absorb.
        assert s.denom(s.cancel(trace-direct-ratio*exchange/2)).has(y)
    return ratio


def coefficients(H):
    # Unnormalized full-cover T, stripping pi^4 and physical |p|^2.
    h1 = H.subs(z,1)
    x = 1-2*y
    # Verify the cubic identity at arbitrary (negative) Jacobi cosine.
    R = s.Symbol('r')
    def numerator(r):
        h = 1+r*r-2*r*x
        A = (1+r*r)*x-2*r
        return s.cancel(((1+r)**8*y**4-(1-r)**8*(1-y)**4)*(A**2-h**2/9)/h)
    poly = s.Poly(numerator(R),y)
    assert poly.degree()==5
    assert s.factor(mean(h1*poly.as_expr())-16*R*(1-R**2)**4)==0
    # Derive each entry directly from the assignment sum and the color force.
    rows = []
    g2 = {}
    for a,slots in ((2,3),(3,2)):
        mu = s.Rational(a,a+1)
        r = -s.S.One/a
        d = s.sqrt(1-r*r)
        # Trace the Jacobi lift in the occupation basis. Fixing the external
        # occupancy at both ends fixes each inner occupancy by conservation.
        # A mismatch of the two registers contributes one cosine.
        factors = [(-1)**j*a**(8-j) for j in range(9)]
        for inner in range(256):
            diagonal = [factors[(inner^outer).bit_count()] for outer in range(256)]
            assert sum(diagonal)==(a-1)**8
            assert sum((-1)**i.bit_count()*v for i,v in enumerate(diagonal)) == (
                (-1)**inner.bit_count()*(a+1)**8)
        weight = s.Rational(slots*(slots-1),slots)
        C = -a*s.Rational(15,16)*mu**s.Rational(3,2)*s.Rational(32,15)
        direct = s.simplify(C*mean(h1*y**3*(1-y)**2)/4)
        exchange = s.simplify(-2*weight*mean(h1*numerator(r))/(256*d**11))
        assert s.simplify(direct-C/4)==0
        assert s.simplify(exchange+weight*r/(8*d**3))==0
        g2[a] = s.simplify(-direct/exchange)
        assert g2[a].is_positive
        rows.append(dict(channel=[a,1],weight=int(weight),direct=str(direct),
                         per_square=str(exchange),square=str(g2[a])))
    # Combine the two actual exchanges, retaining the two spin traces.
    r = 1/s.sqrt(3)
    d = s.sqrt(1-r*r)
    def one(c):
        h = 1+c*c-2*c*x
        A = (1+c*c)*x-2*c
        return -2*s.sqrt(g2[2]*g2[3])*(1+c)**8*(A*A-h*h/9)/(256*d**11*h)
    both = one(r)+one(-r)
    pole = 1-3*x*x/4
    root = (1-2/s.sqrt(3))/2
    strength = s.simplify(s.cancel(pole*both/(1-y)**4,extension=True).subs(y,root))
    missing = s.cancel(((1-y)**4*strength/pole-both)/strength,extension=True)
    assert s.degree(missing,y)==2 and s.simplify(missing+(9*x*x-888*x+551)/108)==0
    assert s.simplify(strength+3**s.Rational(7,4)/2)==0
    # Omitting a single orientation cannot be repaired by any quadratic.
    assert s.denom(s.cancel((1-y)**4*strength/pole-one(r),extension=True)).has(y)
    # Eliminate both couplings before choosing the two force strengths.
    # The factor 1/2 converts the labeled dimer square back to the full cover.
    response = s.S.One/2 * (r**2/(d**3*(1+r*r)))**2
    for a in (2,3):
        c = -s.S.One/a
        response *= 2*(1-c*c)**s.Rational(3,2)/c
    assert s.simplify(response-9*s.sqrt(6)/16)==0
    # Convert a covariantly normalized tree completely separately.
    # Strip |p|^2, keep pi and the compact circle normalization.
    K = s.Symbol('K',positive=True)  # 8*pi G_11
    def tree(a,b,c,d,S,T,U):
        reduced = s.Rational(a*b*c*d,(a+b)**2)
        return -K*S**3/(T*U)/(2*s.pi)*reduced**s.Rational(9,4)/(
            4*s.sqrt(a*b*c*d)*s.sqrt((1+(a==b))*(1+(c==d))))
    treeforce = []
    crossed = []
    for a in (2,3):
        # On the forward branch t=-mu Q^2. Match the coefficient of 1/Q^2.
        mu = s.Rational(a,a+1)
        Ctree = s.simplify(tree(a,1,a,1,a+1,-mu,-a-1))
        assert s.simplify(Ctree.subs(K,16*s.pi**5)+2*s.pi**4*a*mu**s.Rational(3,2))==0
        treeforce.append(Ctree)
        T = -4*mu*y
        elastic = tree(a,1,a,1,a+1,T,-a-1-T)
        G = (2 if a==2 else 1)*g2[a]*s.pi**4
        crossed.append(crossed_poles(a,elastic/Ctree,G/Ctree.subs(K,16*s.pi**5)))
    print('Protected squared ratio:',protected_cubic(g2),'crossed ratios:',crossed)
    t = -2*(1-s.sqrt(3)*x/2)
    grav = s.simplify(tree(3,1,2,2,4,t,-4-t)*pole)
    assert s.simplify(grav**2/s.prod(treeforce)-response)==0
    assert s.simplify(grav.subs(K,16*s.pi**5)-s.pi**4*strength)==0
    return rows,str(strength),str(s.simplify(response))


if __name__=='__main__':
    H = test()
    norm = fixed_transfer(H)
    rows,transfer,ratio = coefficients(H)
    result = dict(moments=[3,12],radial_order=5,pushed_force=norm,
                  elastic=rows,transfer=transfer,ratio_squared=ratio,
                  H=[str(s.factor(v)) for v in reversed(s.Poly(H,y).all_coeffs())])
    print(rows,transfer,norm)
    (DATA/'elasticward.json').write_text(json.dumps(result,indent=2)+'\n')
