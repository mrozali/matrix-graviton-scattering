"""Checks for the rank-four calculation in the technical note.

Run python3 -B -Werror stretched_review.py with NumPy, SymPy and mpmath.
The script prints JSON. No wave function or coupling file is needed.
The Hamiltonian test compares coefficients. It does not solve for the
normalized three-D0 bound state. The output amplitude is divided by pi^4.
"""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
import sympy as s


def clifford():
    """Real Pauli products for the nine Euclidean gamma matrices."""
    eye=np.eye(2,dtype=np.int64)
    x=np.array([[0,1],[1,0]],dtype=np.int64)
    z=np.diag([1,-1])
    j=x@z
    skew=[(j,eye,eye),(z,j,eye),(z,z,j),(z,x,j),
          (x,eye,j),(x,j,x),(x,j,z)]
    spin=[np.kron(j,np.kron(a,np.kron(b,c))) for a,b,c in skew]
    spin.extend(np.kron(p,np.eye(8,dtype=np.int64)) for p in (x,z))
    for i,g in enumerate(spin):
        assert np.array_equal(g,g.T)
        for k,h in enumerate(spin):
            assert np.array_equal(g@h+h@g,2*int(i==k)*np.eye(16,dtype=np.int64))
    return np.array(spin)


def spring():
    """Quadratic normal energy of a noncommuting 3 by 3 block, Section S2.4."""
    gamma=clifford()
    rng=np.random.default_rng(14031)
    w=2/np.sqrt(3)
    ident=np.eye(3)

    def trial(Y,eps):
        h=eps*Y
        h[8]+=w*ident
        S=sum(u@u for u in h)
        val,rot=np.linalg.eigh(S)
        G=(rot*np.sqrt(val))@rot.conj().T
        col=np.vstack(h[:8])
        tmp=col@np.linalg.inv(G)@col.conj().T
        T=np.kron(np.eye(8),G)-tmp
        metric=np.eye(24)+col@np.linalg.inv(h[8]@h[8])@col.conj().T
        # From |H_i t_j-H_j t_i|^2 and the cross term B_ij . i[W_i,W_j].
        kinetic=np.zeros((24,24),complex)
        for i,j in combinations(range(9),2):
            row=np.zeros((3,24),complex)
            if j<8:
                row[:,3*j:3*j+3]=h[i]
            row[:,3*i:3*i+3]=-h[j]
            kinetic+=row.conj().T@row
        cross=np.block([[a@b-b@a for b in Y[:8]] for a in Y[:8]])
        Hf=sum(np.kron(gi,hi) for gi,hi in zip(gamma,h))
        F=(np.trace(metric@T).real-np.abs(np.linalg.eigvalsh(Hf)).sum()/2)
        return kinetic+eps**2*cross-T@metric@T,F,cross

    worst=0.
    for case in range(5):
        a=rng.normal(size=(9,3,3))+1j*rng.normal(size=(9,3,3))
        Y=a+a.conj().transpose(0,2,1)
        Y-=np.trace(Y,axis1=1,axis2=2)[:,None,None]*ident/3
        Y/=np.linalg.norm(Y)
        if case==0:  # Only commutators with the ninth component.
            Y[1:8]=0
        if case==1:
            Y[0]=np.diag([.25,.25,-.5])
        estimates=[]
        for eps in (.02,.01,.005):
            a,f,cross=trial(Y,eps)
            b,g,_=trial(Y,-eps)
            estimates.append(((a+b)/(2*eps**2),(f+g)/(2*eps**2)))
        # Cancel quartic and sextic contamination by Richardson extrapolation.
        for i in range(2):
            x,y,z=[v[i] for v in estimates]
            value=(x-20*y+64*z)/45
            ref=2*cross if i==0 else 0
            worst=max(worst,float(np.linalg.norm(value-ref)))
        if case:
            assert np.linalg.norm(cross)>.05
    assert worst<4.e-9
    return worst


def hamiltonian():
    """Apply E_v directly to the Hamiltonian source on the filled line.

    The result is 2*omega*r_v for all v, separately for all 45 slow
    coefficients. Only one generator is needed by linearity. Work with
    twice the matrix to stay integral, after factoring out H_a t_I.
    """
    g=clifford()
    eye=np.eye(16,dtype=np.int64)
    spin=g[-1]
    left=np.zeros((45,8,16,16),dtype=np.int64)
    right=np.zeros_like(left)
    for I in range(8):
        # Kinetic variation of the Gaussian with its longitudinal gap.
        left[8,I]=2*g[I]
        # Kinetic variation of the filled line under a transverse rotation.
        for j in range(8):
            M=g[j]@spin
            left[j,I]=-M@g[I]-spin@M@g[I]@spin
        for j in range(9):
            right[j,I]=2*spin@g[j]@g[I]
        for t,(i,j) in enumerate(combinations(range(9),2),9):
            if j==8:
                continue
            # Fast derivative of -2*t_i^T J H_a t_j.  On the filled
            # line an iJ on the real color equals -gamma_9 on spin.
            left[t,I]=-4*spin@((I==j)*g[i]-(I==i)*g[j])
            right[t,I]=4*spin@((I==i)*g[j]-(I==j)*g[i])
    assert np.array_equal(left,right)
    gram=np.einsum('tiab,uiac->tubc',left,left,optimize=True)
    active=[1]*9+[int(j!=8) for i,j in combinations(range(9),2)]
    assert np.array_equal(gram+gram.swapaxes(-2,-1),
                          64*np.diag(active)[:,:,None,None]*eye)
    return dict(components=len(left),active=sum(active),
                matrix_entries=int(left.size),spins=16)


def force():
    """Line integral without the two-derivative correction, and Gaussian evolution."""
    t,a=s.symbols('t a',real=True)
    w=s.sqrt(1+t*t)
    def integral(F):
        # All even densities below are a polynomial divided by w^11.
        m=s.cancel(F*w**11)
        assert s.denom(m).is_number
        terms=s.Poly(m,t).terms()
        assert all(i<=8 and i%2==0 for (i,),v in terms)
        return s.factor(sum(v*s.gamma((i+1)*s.S.Half)*s.gamma(5-i//2)/
                            s.gamma(s.Rational(11,2)) for (i,),v in terms))
    # For J at most linear in momentum, the quartic term of H minus
    # the norm times the free energy has no derivative on J.
    u=3/(4*w**5)
    v0=-a*t/(2*w**3)
    db=s.sqrt(2)*t/(4*w*w)
    ds=1/(2*w*w)
    vb,vs=-db/(2*w),-ds/(2*w)
    nb,ns=16*a,8*a
    ip=v0**2+nb*vb**2+ns*vs**2
    kinetic=2*a*u*(ip+2*s.sqrt(2)*v0*vb+4*vb**2)
    def one(d,v,extra=0):
        return (s.diff(v,t)-v0*d+extra)**2/(2*w)
    # Norm of V from the one-pair, distinct-pair and four-boson components.
    onepair=2*a*one(db,vb,s.sqrt(2)*u)+14*a*one(db,vb)+ns*one(ds,vs)
    distinct=(nb*(nb-1)*2*db**2*vb**2+ns*(ns-1)*2*ds**2*vs**2+
              nb*ns*(db*vs+ds*vb)**2)/(4*w)
    four=nb*6*db**2*vb**2/(4*w)
    squared=s.factor(onepair+distinct+four)
    raw=integral(kinetic)
    gap=integral(squared)
    assert s.expand(raw-gap+a)==0
    assert all(gap.subs(a,N)>0 for N in (1,2,3))
    # A second extraction via the time-dependent oscillator rather than
    # occupations. i*epsilon*Omega' = Omega^2 - w^2 - epsilon^2 c.
    def width(c):
        O=[w]
        for n in range(1,5):
            q=s.I*s.diff(O[-1],t)-sum(O[i]*O[n-i] for i in range(1,n))
            O.append(s.factor((q+(c if n==2 else 0))/(2*w)))
        return O
    # Ratio of excited to ground spinor in the instantaneous frame.
    g=1/(2*w*w)
    z=[s.S.Zero]
    for n in range(1,4):
        z.append(s.factor(s.I*(s.diff(z[-1],t)-
                        g*(int(n==1)+sum(z[i]*z[n-1-i] for i in range(n))))/(2*w)))
    b=width(0)
    bsp=width(3/w**4)
    energy=[s.factor(7*b[n]+bsp[n]-8*s.I*g*z[n-1]) for n in range(1,5)]
    fourth=integral(energy[3])
    assert integral(energy[1])==0
    assert fourth==-1 and s.expand(raw-gap-a*fourth)==0
    # Even with the wrong tilt, solving the diagonalized oscillator would
    # give a perfectly finite phase. Test that the quadratic term notices.
    no_tilt=s.factor(8*b[2]-8*s.I*g*z[1])
    assert integral(no_tilt)!=0
    assert integral(1/w**7)==s.Rational(16,15)
    return dict(before_square=str(raw),square=str(gap),sum=str(s.factor(raw-gap)),
                per_color=str(energy[3]),integral=str(fourth))


def frozen():
    """Check the finite inverse expansion at frozen gaps, Section S3.1."""
    a,d=s.symbols('a d', positive=True)
    # a=sqrt(2 omega R), d=absolute internal charge eigenvalue.
    E=a*s.diag(1,-1)
    B=s.Matrix([[0,d],[d,0]])
    M=E+B
    assert M**2==(a**2+d**2)*s.eye(2)
    T=-E.inv()*B
    for n in (8,9):
        series=sum((T**j for j in range(n)),s.zeros(2))*E.inv()
        res=s.eye(2)-M*series
        assert s.simplify(res.T*res)==(d/a)**(2*n)*s.eye(2)
    # A pair of commuting matrices would have a spurious resonance.
    assert (E+d*s.eye(2)).subs(d,a).det()==0
    assert M.subs(d,a).det()!=0
    return dict(powers=9,last_column_order=6,residual='R^(-6) rho^(1/2)')


def propagation():
    """Section S2.7, retaining both time orderings for the larger source."""
    lam=s.symbols('lambda',real=True)
    # Test on exp(-|tau|) at zero. Its derivative on the ordered half-line
    # has sign sigma. Also integrate over both times via its autocorrelation.
    for sigma in (1,-1):
        wave=1/(1+s.I*sigma*lam)
        ibp=s.I*((sigma-1)*wave-sigma)/(lam-s.I)
        assert s.cancel(ibp-wave)==0
        pair=wave+wave**2
        assert s.limit(lam*pair,lam,s.oo)==-s.I*sigma
        # At R=1/k the squared current grows as 1/k. Losing a half power
        # of the scaled gap leaves a finite self-pairing in this test.
        K=s.symbols('k',positive=True)
        for power,expected in ((s.Rational(3,2),0),(1,1)):
            assert s.limit(s.I*sigma*pair.subs(lam,K**(-power))/K,K,0)==expected
    # Dyadic k=2^(-n). Keep the unbounded outer sum analytically.
    # c_s=min(s,s^(-3/2)), excited cost sqrt(R)*c_s.
    # Test the unweighted two-charge sum and the retarded response bound.
    import mpmath as mp
    with mp.workdps(45):
        worst=mp.mpf(0)
        for n in (2,4,8,16,32,64):
            k=mp.mpf(2)**(-n)
            shells=[mp.mpf(2)**i for i in range(n+1)]
            raw=sum(mp.sqrt(L)*k*L for L in shells)+1/mp.sqrt(k)
            after=sum((k+1/L)*k*L for L in shells)+k*(
                1/(mp.sqrt(8)-1)+1/(mp.sqrt(32)-1))
            assert raw<3/mp.sqrt(k) and after<k*(n+4)
            # A single unsuppressed resonance would fail the decay test.
            assert 2/k>mp.sqrt(k)
            worst=max(worst,raw*after/(mp.sqrt(k)*(n+4)))
    return dict(largest_dyadic_index=n,both_orderings=True,ratio_bound=mp.nstr(worst,9))


def angular_filter():
    """Construct a real measurement from scratch by a 2 by 3 nullspace.

    Use powers of y on the sphere and require orthogonality for both
    traces first. Then impose the two fixed-transfer constraints.
    """
    z,t,y=s.symbols('z t y')
    def moment(power):
        return 840/s.rf(power+4,4)
    rows=[[moment(i+j+4) for i in range(9)] for j in range(3)]
    rows+=[[sum((-1)**k*s.binomial(4,k)*moment(i+j+k) for k in range(5))
            for i in range(9)] for j in range(3)]
    base=s.Matrix.hstack(*s.Matrix(rows).nullspace())
    assert base.shape==(9,3)
    def mellin(z0):
        return s.Matrix(1,9,[moment(z0+4+i) for i in range(9)])
    A=(mellin(z)*base).applyfunc(s.factor)
    B=(mellin(z-1)*base).applyfunc(s.factor)
    raw=(base*A.cross(B).T).applyfunc(s.factor)
    # Normalize the remaining functional by the forward potential.
    pot=s.Matrix(1,9,[moment(i+3)-2*moment(i+4)+moment(i+5) for i in range(9)])
    scale=s.factor((pot*raw)[0])
    G=(raw/scale).applyfunc(s.factor)
    G*=s.rf(z,5)/s.factorial(5)
    G=G.applyfunc(s.cancel)
    assert max(s.degree(v,z) for v in G)==5
    assert all(s.denom(v).is_number for v in G)
    assert (s.Matrix(rows)*G).applyfunc(s.expand).is_zero_matrix
    assert s.cancel((mellin(t)*G.subs(z,t))[0])==0
    assert s.cancel((mellin(t)*G.subs(z,t+1))[0])==0
    assert (pot*G.subs(z,1))[0]==1
    # If degree three is lost, both the transfer constraint and a nonzero
    # response to the force cannot be met with this angular bandwidth.
    extra=[[moment(i+7) for i in range(9)],
           [sum((-1)**k*s.binomial(4,k)*moment(i+3+k) for k in range(5))
            for i in range(9)]]
    wide=s.Matrix(rows+extra)
    assert wide.rank()==8 and not (wide.col_join(mellin(4))).nullspace()
    return list(G.subs(z,1))


def crossing():
    """Keep the two elastic pole strengths independent."""
    y,r,C,L=s.symbols('y r C L')
    x=1-2*y
    star=-(1-r)**2/(4*r)
    d2=1-r**2
    h=1+r**2-2*r*x
    b=(1+r**2)*x-2*r
    poles=C/(4*y)+L/(4*(star-y))
    for sign in (1,-1):
        W=(1+sign*x)**4/16
        direct=C*(1-y)**2/(4*y) if sign==1 else 0
        # Eq. (3.2) times G_a = 2 d^3 L/r from the crossed pole.
        exchange=-L*(1+sign*r)**8*(b**2/h-h/9)/(64*r*d2**4)
        remainder=s.Poly(s.cancel(W*poles-direct-exchange),y)
        assert remainder.degree()==3
        assert s.expand(remainder.nth(3)-(C-L)/4)==0
        assert s.Poly(remainder.as_expr().subs(L,C),y).degree()<=2

    # Gegenbauer harmonics normalized to P_l(1)=1.
    x=s.Symbol('x')
    def P(ell):
        return s.gegenbauer(ell,s.Rational(7,2),x)/s.binomial(ell+6,ell)
    # Supergravity vertex, compared with Eqs. (2.4) and (3.10). Convert from the auxiliary circle
    # and contract with a unit circular polarization before stripping p9^2.
    mass,mu,p9,R9=s.symbols('M mu p9 R9',positive=True)
    lp=(2*s.pi)**(-s.Rational(1,3))
    delta2=mass**2*mu*p9**2
    ab=mass*mu
    circle=(2*s.pi)**3*lp**s.Rational(9,2)/s.sqrt(R9)
    vertex=(s.sqrt(2*s.pi*R9)*circle*mu**s.Rational(9,4)
            *mass**2*delta2/(ab**2*s.sqrt(ab*mass)))
    ghat=s.simplify(vertex/(2*p9**2))
    assert s.simplify(ghat-2*s.pi**2*mass*mu**s.Rational(3,4))==0
    def opening(a,b):
        return s.simplify(ghat.subs({mass:a+b,mu:s.Rational(a*b,a+b)})**2/(1+int(a==b)))
    assert s.simplify(opening(2,1)/opening(1,1))==4*s.sqrt(3)
    assert opening(2,2)==32*s.pi**4

    # Angular tests on p. 6 of the note. Work directly with polynomials and the S^8 measure.
    D=1-3*x**2/4
    W=(1+x)**4/16
    weight=35*(1-x*x)**3/32
    def average(f):
        poly=s.Poly(weight*f,x)
        return sum(2*value/(degree+1) for (degree,),value in poly.terms() if degree%2==0)
    assert average(1)==1
    shift=[average(P(ell)*W) for ell in (3,5,7)]
    assert shift==[s.Rational(1,858),0,0]
    for rho in (-1/s.sqrt(3),1/s.sqrt(3)):
        hr=1+rho**2-2*rho*x
        br=(1+rho**2)*x-2*rho
        raw=s.Poly(s.cancel(D*(br**2/hr-hr/9),extension=s.sqrt(3)),x)
        assert raw.degree()<=3
    rows=[]
    for ell in range(5,11):
        js=(ell-2,ell,ell+2)
        co=[s.cancel(average(D*P(ell)*P(j))/average(P(j)**2)) for j in js]
        assert s.expand(D*P(ell)-sum(c*P(j) for c,j in zip(co,js)))==0
        assert average(W*P(ell))==0
        rows.append(co)
    integers=[[1292*c for c in row] for row in rows[:2]]
    assert integers==[[-76,867,-468],[-90,855,-442]]
    response=s.Matrix([[1292*average(D*P(ell)*W*v) for v in (1,x**2)] for ell in (5,6)])
    assert -1287*response==s.Matrix([[114,88],[9,54]])
    assert response.det()!=0
    # With a common rephasing or rescaling of both routes the tests still vanish.
    # A polynomial of degree <=4 satisfying Bose symmetry is a multiple of W.
    phi=s.symbols('u0:5')
    A=sum(u*x**i for i,u in enumerate(phi))
    eqs=s.Poly(A*W.subs(x,-x)-A.subs(x,-x)*W,x).all_coeffs()
    M,_=s.linear_eq_to_matrix(eqs,phi)
    assert M.rank()==4 and M*s.Matrix([s.binomial(4,i) for i in range(5)])==s.zeros(M.rows,1)
    return dict(cubic=str(s.factor(remainder.nth(3))),moment_shifts_per_A=list(map(str,shift)),
                angular_weights=[[int(v) for v in row] for row in integers],
                regular_response=[[str(v) for v in row] for row in response.tolist()])


def real_angles(order,weights):
    """Recover both couplings and the mixed response using physical angles.

    Neither a pole continuation nor a cubic coefficient enters this test.
    Use a,b,c = initial spectator, final spectator, third mass. The same
    unit vector in spin space can be used for both Jacobi directions.
    """
    import mpmath as mp
    mp.mp.dps=55
    roots,weights_q=mp.gauss_quadrature(order,'legendre')
    def mass(a,b):
        return mp.mpf(a)*b/(a+b)
    def polarization(a,b,c,orient):
        # q_f = r q_i + d xi_i. Overall sign convention fixed on the
        # external momentum of the FINAL spectator by orient.
        d=mp.sqrt(mass(b,c)/mass(b,a+c))
        r=-orient*mp.sqrt(mass(a,b+c)/mass(b,a+c))*b/(b+c)
        assert mp.almosteq(d*d+r*r,1)
        # Trace the induced action on the exterior algebra of two modes.
        # Use both inner occupations for a single mode before taking the eighth power.
        rot=mp.matrix([[r,d],[-d,r]])
        tr=[]
        for parity in (1,-1):
            partial=(1+parity*rot[0,0],rot[1,1]+parity*mp.det(rot))
            assert mp.almosteq(partial[0],parity*partial[1])
            tr.append(partial[0]**8/256)
        def project(x):
            m=mp.sqrt(mass(a,b+c))
            n=orient*mp.sqrt(mass(b,a+c))
            # Explicit constituent momenta p=(p_a,p_b,-p_a-p_b) in the CM.
            p=mp.matrix([m,0])
            q=mp.matrix([x*n,mp.sqrt(1-x*x)*n])
            l=-p-q
            deficit=(1-mp.fdot(p,p)/a-mp.fdot(q,q)/b-mp.fdot(l,l)/c)/2
            v=mp.sqrt(mass(b,c))*(q/b-l/c)
            u=mp.sqrt(mass(a,c))*(p/a-l/c)
            assert mp.almosteq(mp.fdot(u,u),-2*deficit)
            assert mp.almosteq(mp.fdot(v,v),-2*deficit)
            # STF inner product from tensor subtraction in nine dimensions.
            inner=mp.fdot(u,v)**2/(mp.fdot(u,u)*mp.fdot(v,v))-mp.mpf(1)/9
            return [4*deficit*inner*t/d**9 for t in tr]
        return project
    samples=[(x,wt*mp.mpf(35)/32*(1-x*x)**3) for x,wt in zip(roots,weights_q)]
    def moments(a,b,c,orient):
        fn=polarization(a,b,c,orient)
        return [fn(x) for x,_ in samples]
    def functional(row):
        return mp.fsum(wt*mp.polyval(list(reversed(weights)),(1-x)/2)*
                      (((1-x)/2)**4*o-((1+x)/2)**4*p)
                      for (x,wt),(o,p) in zip(samples,row))
    # The quartic potential in the same frame, per unit C, at k=1.
    force=functional([(((1+x)/2)**2/(2*(1-x)),0) for x,_ in samples])
    assert abs(force-mp.mpf(1)/4)<mp.mpf('1e-38')
    # Count distinct initial and final unit spectators on the full cover.
    ratios=[]
    for a in (2,3):
        ex=functional(moments(1,1,a-1,1))
        ratios.append(-force/ex)
    # Two slots for the rank-one spectator in the shared (2,1,1) channel, Section 2.3.
    # The two mixed orientations get unit weight, after exchange projection.
    forward=moments(1,2,1,-1)
    backward=moments(1,2,1,1)
    amps=[]
    ordinary={}
    for ell in range(3,13):
        for i,sign in enumerate((1,-1)):
            num,den=[],[]
            for (x,wt),f,g in zip(samples,forward,backward):
                measure=wt*mp.jacobi(ell,3,3,x)
                num.append(measure*(f[i]+g[i]))
                den.append(measure*((1+sign*x)/2)**4/(1-3*x*x/4))
            if i==0:
                ordinary[ell]=mp.fsum(num)/mp.binomial(ell+3,ell)
            amps.append(mp.fsum(num)/mp.fsum(den))
    # Test the two raw orientations before restoring the missing moments.
    # Derive the three weights again by iterating the Jacobi recurrence
    # x P_j = ((j+7) P_(j+1) + j P_(j-1))/(2j+7), with P_j(1)=1.
    def multiply_x(values):
        return {j: ((j+7)*values[j+1]+j*values[j-1])/(2*j+7)
                for j in range(min(values)+1,max(values))}
    twice=multiply_x(multiply_x(ordinary))
    tests=[ordinary[j]-3*twice[j]/4 for j in range(5,11)]
    assert 1292*max(map(abs,tests))<mp.mpf('1e-40')
    spread=max(abs(a-amps[0]) for a in amps)
    result=amps[0]**2*mp.fprod(ratios)/2
    # Recover the unmeasured low moments directly from symmetry, without
    # fitting an angular law. Work on the normalized sphere measure.
    low=[mp.matrix([mp.jacobi(l,3,3,x) for x,_ in samples]) for l in range(3)]
    O=mp.matrix([f[0]+b[0] for f,b in zip(forward,backward)])
    def product(v,w):
        return mp.fsum(wt*v[j]*w[j] for j,(_,wt) in enumerate(samples))
    high=O-sum((product(O,q)/product(q,q)*q for q in low),mp.zeros(order,1))
    # Odd tests against the Bose relation, in degrees 1,3,5.
    rows=[mp.matrix([x**l*((1-x)/2)**4 for x,_ in samples]) for l in (1,3,5)]
    mat=mp.matrix([[product(q,p) for p in low] for q in rows])
    coeff=mp.lu_solve(mat,mp.matrix([-product(q,high) for q in rows]))
    Ostar=high+sum((v*p for v,p in zip(coeff,low)),mp.zeros(order,1))
    # Strip W by polynomial Bezout and use the SO(9) character.
    def readout(x):
        y=(1-x)/2
        tr=7+2*(2*x*x-1)
        tr2=7+2*(2*(2*x*x-1)**2-1)
        return 2*(1+4*y+10*y**2+20*y**3)*(tr**2+tr2-2)/88
    circular=product(Ostar,[readout(x) for x,_ in samples])/amps[0]
    expected=(mp.mpf(1678)/2673-595*mp.sqrt(3)/8019*mp.atanh(mp.sqrt(3)/2))
    assert abs(circular-expected)<mp.mpf('1.e-20')
    # Last step only: compare with the claimed results.
    target=[-3*mp.sqrt(3)/2,-32*mp.sqrt(2)/9,-3*mp.sqrt(6)/16,9*mp.sqrt(6)/16]
    err=max(abs(a-b) for a,b in zip(ratios+[amps[0],result],target))
    assert max(spread,err)<mp.mpf('1e-16')
    # From the integrated potential (-a) and the Fourier transform of R^-7.
    # Strip pi^4. Use the full-cover multiplicities for the two splittings.
    C=[-2*a*mass(a,1)**mp.mpf('1.5') for a in (2,3)]
    tail=[mp.sqrt(C[0]*ratios[0]/2),mp.sqrt(C[1]*ratios[1])]
    amp=mp.fprod(tail)*amps[0]
    assert abs(amp+mp.power(3,mp.mpf('1.75'))/2)<mp.mpf('1e-35')
    return dict(order=order,amplitude_per_pi4=mp.nstr(amp,18),elastic=[mp.nstr(x,18) for x in ratios],
                orientations=mp.nstr(amps[0],18),ratio=mp.nstr(result,18),
                circular=mp.nstr(circular,21),circular_error=mp.nstr(abs(circular-expected),4),
                max_angular_residual=mp.nstr(max(map(abs,tests)),4),
                spread=mp.nstr(spread,4),error=mp.nstr(err,4))


if __name__=='__main__':
    weights=angular_filter()
    result=dict(hamiltonian=hamiltonian(),spring=round(spring(),11),
                spectrum=frozen(),force=force(),response=propagation(),
                crossing=crossing(),packets=[real_angles(n,weights) for n in (56,96)])
    output=json.dumps(result,indent=2)+'\n'
    print(output,end='')
    folder=Path(__file__).resolve().parent
    if folder.name=='scripts' and (folder.parent/'data').is_dir():
        (folder.parent/'data'/'stretched_review.json').write_text(output)

