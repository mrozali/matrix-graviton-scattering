"""Contact and exchange in Sec. 5.2, Eqs. (5.2)-(5.6), and Sec. S1.5.

Inputs are the 44 in the existing Clifford basis and the fixed-aperture
integral of surface.py. The occupation-number rotation below is independent
of fock.cross. All couplings and the external momentum magnitude are one.
"""
from pathlib import Path
from math import comb
import json

import numpy as np
from scipy.special import eval_gegenbauer
import sympy as sp

import fock
import surface
import transfer_review as tr

DATA = Path(__file__).resolve().parents[1]/'data'
ROOTS = (-.5, -1/3, -1/np.sqrt(3), 1/np.sqrt(3))
I = np.arange(256)
PAR = fock.parity
DIM = 256


def transitions():
    """All nonzero exterior minors of eight copies of [[r,-d],[d,r]].

    Each mode admits vacuum, full, two diagonal singles and two hops.
    Reorder all inner modes before all spectator modes on both ends.
    """
    m = np.arange(6**8, dtype=np.int32)
    a, b, c, e, nr, nd, sign = (np.zeros_like(m) for _ in range(7))
    for j in range(8):
        s = m % 6
        m //= 6
        ai, bi = (s==1)|(s==2)|(s==4), (s==1)|(s==3)|(s==5)
        ci, ei = (s==1)|(s==2)|(s==5), (s==1)|(s==3)|(s==4)
        # State 5 hops spectator -> inner. Each occupied inner mode
        # crosses the earlier spectator modes under reordering.
        sign += (s==5) + ai*fock.population[b] + ci*fock.population[e]
        a += ai << j
        b += bi << j
        c += ci << j
        e += ei << j
        nr += (s==2)|(s==3)
        nd += s>=4
    return a, c, e*DIM+b, nr, nd, 1-2*(sign % 2)


def rotation(edges, r):
    a, c, index, nr, nd, sign = edges
    d = np.sqrt(1-r*r)
    weights = sign * (r**np.arange(9))[nr] * (d**np.arange(9))[nd]

    def contract(bra, ket):
        # Entire 256 by 256 external operator.
        z = weights * bra[c].conj() * ket[a]
        x = np.bincount(index, z.real, DIM**2)
        y = np.bincount(index, z.imag, DIM**2)
        return (x + 1j*y).reshape(DIM, DIM)
    return contract


def trace(a):
    b = a.diagonal()
    return np.array([b.sum(), b @ PAR])/DIM


def matrices():
    g = fock.clifford()
    C, T = fock.generators(g)
    Y, norm = fock.tensors(T)
    cubic = fock.charge(g, C, Y)
    Y = Y.astype(complex)/np.sqrt(norm)
    Y[8,:8] *= 1j
    Y[:8,8] *= 1j
    C = C.astype(complex)/np.sqrt(2.)
    C[8:] *= 1j
    edges = transitions()
    unit = np.eye(DIM)
    rows = []
    for i, r in enumerate(ROOTS):
        rot = rotation(edges, r)
        d = np.sqrt(1-r*r)
        for j, angle in enumerate((.81, 2.07)):
            # Non-axis-aligned external directions, two generic real charges.
            rng = np.random.default_rng(4415+2*i+j)
            axes = np.linalg.qr(rng.normal(size=(9, 2)))[0]
            p = axes[:,0]
            pp = np.cos(angle)*p + np.sin(angle)*axes[:,1]
            v = rng.normal(size=16)
            v /= np.linalg.norm(v)

            def q(k):
                return ((k @ (g @ v)) @ C.reshape(16,-1)).reshape(DIM,DIM)

            def tail(k):
                return -2*np.einsum('a,b,abi->i', k, k, Y)/(k@k)

            pi, pf = (pp-r*p)/d, (r*pp-p)/d
            bi, bf = tail(pi), tail(pf)
            di, df = q(pi) @ bi, q(pf) @ bf
            assert np.linalg.norm(di[PAR>0])+np.linalg.norm(df[PAR>0])<1e-14
            # Start from -d_f^* B_i. Keep the projectors until after
            # multiplying by the charge-to-energy Jacobian 2 sqrt(E).
            A = -rot(df, bi)
            s = np.sqrt(.5)
            qi, qf = q(p), q(pp)
            bysign = sum((e*2*s)*((unit+e*qf/s)/2) @ A @ ((unit+e*qi/s)/2)
                         for e in (-1, 1))
            deficit = -.5*(pi@pi)*rot(bf,bi)
            local = rot(df,di)
            den = np.linalg.norm(deficit)+np.linalg.norm(local)
            err = np.linalg.norm(bysign-deficit-local)/den
            switch = -rot(bf,di)
            alt = np.linalg.norm(bysign-qf@switch-switch@qi)/den
            # Strip the common d^{-9} and set k=1 for both predictions.
            x = pp @ p
            b = (1+r*r)*x-2*r
            h = 1+r*r-2*r*x
            signs = np.array([1.,-1.])
            wt = (1+signs*r)**8/256
            contact = -signs * (16/9)*wt*b/d**2
            tail_only = -2*wt*(b*b/h-h/9)/d**2
            ordinary, parity = trace(bysign) - trace(deficit)
            rel = np.max(abs(np.array([ordinary, parity])/contact-1))
            diff = np.max(abs(trace(deficit)-tail_only))
            rows.append(dict(r=float(r), x=float(x), matrix=float(err),
                             other_side=float(alt), trace_relative=float(rel),
                             exchange_absolute=float(diff),
                             missed_contact=float(np.linalg.norm(bysign-deficit)/den)))
            assert max(err, alt, diff)<2.e-13 and rel<5.e-10
            assert rows[-1]['missed_contact']>.05
    return dict(cubic=cubic, transitions=int(edges[0].size), samples=rows)


def finite_cone():
    # For the signed trace use X^-_r(x)=X^+_{-r}(-x). Reversal changes
    # the sign of the odd moment. The position test keeps both gradients.
    rows = []
    for r in ROOTS:
        for sign in (1,-1):
            def moment(m):
                t, w = surface.jacobi(m)
                h = 1+r*r-2*r*t
                b = (1+r*r)*t-2*r
                X = -2*(1+sign*r)**8/(256*(1-r*r)**5.5)*(b*b/h-h/9)
                return w @ (X*eval_gegenbauer(3, 3.5, t)/comb(9,6))
            target = moment(144)
            for width in (.07, .22, .35):
                def conical(m):
                    return sign*surface.aperture(3, sign*r, width, m)/surface.G
                value, wrong = conical(72)
                rel = abs(value/target-1.)
                refinement = max(abs(conical(40)[0]/value-1.), abs(moment(80)/target-1.))
                miss = abs(wrong/target-1.)
                assert max(rel, refinement)<2.e-10 and miss>.001
                rows.append(dict(r=float(r), sign=sign, width=width, moment=float(value),
                                 relative=float(rel), refinement=float(refinement),
                                 missing_gradient=float(miss)))
    return rows


def angular():
    # Test every radial coefficient separately and distinguish an actual
    # cubic. Use the Mellin interpolation of Section S3.4 of the technical note with exact rationals.
    y, z = tr.y, tr.z
    H = tr.polynomial()
    x = 1-2*y
    n = 0
    for j in range(6):
        for w in (y**4,(1-y)**4):
            for a in range(3):
                assert tr.average(H.coeff(z,j)*w*x**a)==0
                n+=1
    # A new cubic takes the Ward polynomial out of P_6. Do the
    # actual packet integrals instead of applying the degree-six rule.
    cubics = [tr.average(H.subs(z,1)*w*y**3) for w in (y**4,-(1-y)**4)]
    assert all(cubics) and sum(cubics)==-1
    # The ordinary and parity contacts are affine for every Jacobi angle.
    r = sp.Symbol('r')
    b = (1+r*r)*x-2*r
    assert sp.degree(b,y)==1
    assert b.subs({r:-r,y:1-y}).expand()==-b.expand()
    h = 1+r*r-2*r*x
    # Strip the common character and d^{-11}. A single charge
    # forces the parity trace at x=1 and the ordinary trace at x=-1.
    ends = []
    for sign in (1,-1):
        point = (1+sign)//2
        nonlocal_part = -2*(b*b/h-h/9)
        contact = -sign*sp.Rational(16,9)*b
        assert sp.cancel(nonlocal_part.subs(y,point))!=0
        assert sp.cancel((nonlocal_part+contact).subs(y,point))==0
        ends.append(-sign)
    return dict(zeros=n, cubics=list(map(str,cubics)), collinear=ends)


if __name__ == '__main__':
    data = dict(spin=matrices(), surface=finite_cone(), angular=angular())
    for rows in (data['spin']['samples'], data['surface']):
        print(len(rows), {k:max(abs(t[k]) for t in rows) for k in rows[0]})
    print(data['angular'])
    (DATA/'surface_contact.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
