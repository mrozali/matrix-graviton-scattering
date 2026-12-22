"""External normalization, graded exchange and the Einstein comparison.

See Secs. 2.3 and 6 of the accompanying paper on graviton scattering in Matrix theory.
All arithmetic is exact. This starts from ordered Yang-Mills diagrams, a
spacelike regulator and normalized creation operators. No amplitude records
are read. Run with the documented Python environment, -B -Werror and one BLAS thread.
"""
from itertools import permutations, product
from pathlib import Path
import json

import sympy as sp

DATA = Path(__file__).resolve().parents[1] / "data"
Q = sp.Rational
x = sp.Symbol("x", real=True)


def ordered_trees():
    # Set total longitudinal momentum and Jacobi magnitude to one.
    # Coordinates (+,-,n,n',h,w), w the outgoing bra polarization.
    # h.h = w.w = 0. Leave all five other spin contractions free.
    A, B, C, D, J = sp.symbols('A B C D J')
    r, z = sp.symbols('r z', positive=True)
    G = sp.Matrix([[0,-1,0,0,0,0],[-1,0,0,0,0,0],[0,0,1,x,A,C],
                   [0,0,x,1,B,D],[0,0,A,B,0,J],[0,0,C,D,J,0]])

    def dot(a,b):
        return (a.T*G*b)[0]

    P, E = [], []
    for j,v in enumerate((r,-1/r,z,-1/z)):
        # v = transverse velocity along the appropriate direction.
        p = sp.zeros(6,1)
        p[0], p[1], p[2+j//2] = 1, v*v/2, v
        p = p*((1 if j<2 else -1)/(1+v*v))
        e = sp.eye(6)[:,4+j//2]
        e[1] = sp.cancel(dot(p,e)/p[0])
        assert all(sp.cancel(t)==0 for t in (dot(p,p),dot(p,e),dot(e,e)))
        P.append(p)
        E.append(e)
    assert all(sp.cancel(t)==0 for t in sum(P,sp.zeros(6,1)))
    s,t,u = [sp.factor(-dot(P[0]+p,P[0]+p)) for p in P[1:]]
    assert s==1 and sp.cancel(s+t+u)==0

    def current(i,j):
        v = dot(E[i],E[j])*(P[i]-P[j]) + 2*(
            dot(E[i],P[j])*E[j]-dot(E[j],P[i])*E[i])
        return v.applyfunc(sp.cancel)

    def diagrams(i,j,k,l):
        q = P[i]+P[j]
        p = P[j]+P[k]
        first = sp.cancel(dot(current(i,j),current(k,l))/sp.cancel(dot(q,q)))
        second = sp.cancel(dot(current(j,k),current(l,i))/sp.cancel(dot(p,p)))
        vertex = 2*dot(E[i],E[k])*dot(E[j],E[l]) - dot(E[i],E[j])*dot(E[k],E[l]) \
                 - dot(E[i],E[l])*dot(E[j],E[k])
        return sp.cancel((first+second+vertex)/2), vertex/2

    a, v = diagrams(0,1,2,3)
    b, w = diagrams(0,1,3,2)
    # Independently reflect the ket first along n, then along n'.
    h = sp.eye(6)[:,4]
    for axis in (2,3):
        n = sp.eye(6)[:,axis]
        h -= 2*dot(h,n)*n
    spin = sp.expand(J*dot(sp.eye(6)[:,5],h))
    assert sp.cancel(u*a+s*spin)==sp.cancel(t*b+s*spin)==0
    assert sp.cancel(u*(a-v)+s*spin)!=0 and sp.cancel(t*(b-w)+s*spin)!=0
    assert sp.cancel(s*a*b - s**4*spin**2/(s*t*u))==0
    # The two separate ordered expressions must have different poles.
    assert sp.cancel(a-b)!=0
    # Test the relative contact sign and longitudinal polarizations
    # without using the spin lift. The cubic current formula requires
    # transversality, which still holds for an on-shell pure gauge.
    for leg in range(4):
        save = E[leg]
        E[leg] = P[leg]
        for order in [(0,1,2,3),(0,1,3,2)]:
            assert diagrams(*order)[0]==0
        E[leg] = save
    return dict(orders=['1234','1243'], spin=str(spin), mass_variables=2,
                missing_vertex_detected=True, ward_zeros=8)


def circle():
    # Coordinates (x^+, x^-), x^- periodic. Invariant mass shell
    # and state residue computed from the inverse tilted metric.
    b, m, q, k, L = sp.symbols('b m q k L',positive=True)
    t = sp.symbols('t',positive=True)  # metric coefficient eps^2
    E = sp.Symbol('E',real=True)
    g = sp.Matrix([[0,-1],[-1,t]])
    assert g.det()==-1
    cov = sp.Matrix([-E,-m])
    shell = (cov.T*g.inv()*cov)[0]+q**2
    energy = q**2/(sp.sqrt(m*m+t*q*q)+m)
    assert sp.simplify(shell.subs(E,energy))==0
    residue = sp.simplify(-shell.diff(E).subs(E,energy))
    assert sp.simplify(residue-2*sp.sqrt(m*m+t*q*q))==0
    mu = m*b/(m+b)
    total = (energy+energy.subs(m,b)).subs(q,sp.sqrt(mu)*k)
    assert sp.simplify(total.subs(t,0)-k*k/2)==0
    assert sp.simplify(total.diff(k).subs(t,0)-k)==0
    # Independent momentum coordinates are P_total and p_Jacobi.
    jac = sp.Matrix([[m/(m+b),sp.sqrt(mu)],[b/(m+b),-sp.sqrt(mu)]]).det()
    assert sp.simplify(jac**2-mu)==0
    # Integrate four unit Fourier waves, or count the two cubic vertices.
    assert sp.simplify(L/(sp.sqrt(L)**4)-(L/sp.sqrt(L)**3)**2)==0
    return dict(residue=str(residue), jacobian_squared=str(sp.factor(jac**2)),
                outgoing_power=8-1, longitudinal_power=-1)


def graded_pairs():
    # Use +/- momentum bins and both parities. B is the map from
    # ordered records to canonical, sorted occupation states, before the
    # 1/sqrt(n!) divisor. The Gram matrix is computed from anticommutation.
    out = []
    for a,b in [(3,1),(2,2),(2,1),(1,1)]:
        words = [((a,d,i),(b,-d,j)) for d,i,j in product((1,-1),(0,1),(0,1))]
        basis = sorted({tuple(sorted(w)) for w in words})
        B = sp.zeros(len(basis),len(words))
        for j,w in enumerate(words):
            u = tuple(sorted(w))
            B[basis.index(u),j] = -1 if u!=w and w[0][2]*w[1][2] else 1
        S = 1+int(a==b)
        assert B*B.T==S*sp.eye(len(basis))
        proj = B.T*B/S
        assert proj*proj==proj
        if a==b:
            X = sp.zeros(len(words))
            for j,(v,w) in enumerate(words):
                X[words.index((w,v)),j] = (-1)**(v[2]*w[2])
            assert proj==(sp.eye(len(words))+X)/2
            # A generic complex detector on a hemisphere, including
            # the fermion-fermion component. Compare coherent amplitudes.
            K = sp.Matrix([2-j+sp.I*(j+1) for j in range(len(basis))])
            H = sp.Matrix([1+sp.I*j if j<4 else 0 for j in range(len(words))])
            full = (H+X*H)/sp.sqrt(2)
            assert (B*full/sp.sqrt(S)).equals(B*H)
            assert (full.H*B.T*K/sp.sqrt(S)).equals(H.H*B.T*K)
            assert (K.H*B*B.T*K/S).equals(K.H*K)
            assert not (full.H*B.T*K).equals(H.H*B.T*K)
            unsigned = X.applyfunc(abs)
            assert not (B*(H+unsigned*H)/2).equals(B*H)
        out.append(dict(ranks=[a,b], factor_squared=str(Q(1,S)), dimension=len(basis)))
    return out


def openings():
    # Enumerate contractions on a cover with a marked inert spectator.
    # A normalized parent wave, normalized split pair and normalized
    # three-center final wave each give their own square-root divisor.
    def perms(t):
        return [p for p in permutations(range(len(t))) if tuple(t[j] for j in p)==t]

    weights = {}
    for parent, spectator, children in [(2,1,(1,1)),(3,1,(2,1)),(2,2,(1,1))]:
        outer = (parent,spectator)
        marked = (spectator,)+children
        final = tuple(sorted(marked,reverse=True))
        assignments = [p for p in permutations(range(3))
                       if tuple(final[j] for j in p)==marked]
        # The outgoing contraction maps the spectator to p[0].
        counts = [sum(p[0]==j for p in assignments for _ in perms(outer)) for j in range(3)]
        normalization = sp.sqrt(len(perms(outer))*len(perms(children))*len(perms(final)))
        weights[outer] = sp.Matrix(counts)/normalization
        assert weights[outer].dot(weights[outer])==len(perms(outer))
    # Independent D0 label count. A trimer path chooses a singleton and
    # then a retained pair. An equal-dimer path picks an unordered pairing.
    from itertools import combinations
    labels = frozenset(range(4))
    pairs = [frozenset(p) for p in combinations(labels,2)]
    paths = [(j,p) for j in labels for p in pairs if j not in p]
    partitions = {frozenset((p,labels-p)) for p in pairs}
    for p in pairs:
        functions = [j for j,r in paths if r==p]
        assert len(functions)==2
        assert sum(p in q for q in partitions)==1
        assert sp.sqrt(Q(len(pairs),len(paths)))==weights[3,1][1]
        assert sp.sqrt(Q(len(pairs),len(partitions)))==weights[2,2][0]

    def crossed(a,b):
        return sp.simplify(sum(a[i]*b[j] for i in range(3) for j in range(3) if i!=j))

    c2,c3 = [crossed(weights[j,1],weights[j,1]) for j in (2,3)]
    raw = crossed(weights[3,1],weights[2,2])
    assert (c2,c3,raw)==(2,1,2)
    return dict(rows={str(a)+str(b):list(map(str,w)) for (a,b),w in weights.items()},
                elastic=[int(c2),int(c3)], preprojection=int(raw),
                orientations=[int(raw/2)]*2)


def normalization():
    # Use the kinematics of all four massless legs. k=1. Coefficients
    # below are in units of pi^4. Compare both propagation directions.
    pi = sp.pi
    G = (2*pi)**8*(1/(2*pi))**3/(16*pi)

    def density(a,b):
        # Fix an unordered partition. Sum over longitudinal assignments
        # of a labelled pair with the Bose 1/2!, then integrate d^9q
        # against the energy delta. Strip 2*pi/(2*pi)^9, k=1.
        q = sp.Symbol('q', positive=True)
        E = q*q/(2*a) + q*q/(2*b)
        q_on, = sp.solve(E-Q(1,2),q)
        radial = (q**8/E.diff(q)).subs(q,q_on)
        n = len(set(permutations((a,b))))
        return sp.simplify(n*radial/(2*4*a*b*2*pi))

    def kernel(a,b,c,d):
        N = a+b
        assert N==c+d
        p = []
        jac = 1
        for u,v in [(a,b),(c,d)]:
            mu = Q(u*v,N)
            det = sp.Matrix([[Q(u,N),sp.sqrt(mu)],[Q(v,N),-sp.sqrt(mu)]]).det()
            jac *= (det**2)**Q(9,4)
            for m,sign in [(u,1),(v,-1)]:
                p.append((m,mu/(2*m),sign*sp.sqrt(mu)))

        def inv(i,j,sgn):
            U,V = p[i],p[j]
            return 2*(U[0]+sgn*V[0])*(U[1]+sgn*V[1])-U[2]**2-V[2]**2 \
                   -2*sgn*U[2]*V[2]*(1 if j==1 else x)

        s,t,u = inv(0,1,1),inv(0,2,-1),inv(0,3,-1)
        assert sp.simplify(s+t+u)==0
        # One conserving delta, four normalized light-front legs.
        L = 2*pi
        fourier = L/sp.sqrt(sp.prod(2*m*L for m,_,_ in p))
        pairs = 1/sp.sqrt((1+int(a==b))*(1+int(c==d)))
        assert sp.simplify((fourier*jac*pairs)**2-density(a,b)*density(c,d))==0
        return sp.simplify(-8*pi*G*s**4/(s*t*u)*fourier*jac*pairs/pi**4)
    F=kernel(3,1,2,2)
    assert sp.simplify(F-kernel(2,2,3,1))==0
    A=sp.simplify((1-3*x*x/4)*F)
    C=[sp.simplify(sp.limit(2*(1-x)*kernel(a,1,a,1),x,1)) for a in (2,3)]
    ratio=sp.simplify(A*A/sp.prod(C))
    assert sp.simplify(A+3**Q(7,4)/2)==0
    assert ratio==9*sp.sqrt(6)/16
    # Constant angular harmonic and radial measure in the worked example on p. 3 of the note.
    omega=2*pi**Q(9,2)/sp.gamma(Q(9,2))
    radial=sp.simplify(-2*pi*A*pi**4*omega/(2*pi)**9)
    assert sp.simplify(radial-3**Q(7,4)/1680)==0
    return dict(A=str(A), C=list(map(str,C)), ratio=str(ratio), radial=str(radial),
                phase_space=[str(density(a,b)) for a,b in [(2,1),(3,1),(2,2)]],
                missing_final_divisor=str(sp.simplify(2*ratio)),
                repeated_divisor=str(sp.simplify(ratio/2)))


if __name__=='__main__':
    data=dict(circle=circle(), graded=graded_pairs(), openings=openings(),
              ordered=ordered_trees(), gravity=normalization())
    record=json.dumps(data,indent=2,allow_nan=False)+'\n'
    (DATA/'external_states.json').write_text(record)
    print(record,end='')
