"""Checks for the angular Ward identity and the limiting rotation kernel.

No files written. The input is the two-exchange current of Sections 3 and 5.
The angular experiment uses the derived transfer kernel only.
"""
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.special import roots_jacobi


def angular_test():
    """Derive the mixed-channel weight as the dual of the cubic projection on polynomials."""
    y, r = sp.symbols("y r")

    def moment(j):
        # 140 y^3 (1-y)^3 dy, the normalized dot product measure on S^8.
        return sp.Rational(840, (j + 4) * (j + 5) * (j + 6) * (j + 7))

    def average(f):
        return sum(c * moment(i) for (i,), c in sp.Poly(f, y).terms())

    gram = sp.Matrix(7, 7, lambda i, j: moment(i + j))
    coeff = gram.inv() * sp.Matrix([20, 10, 4, 1, 0, 0, 0])
    dual = sum(c * y**i for i, c in enumerate(coeff))
    t = y * (1 - y)
    assert sp.expand(dual + 2574 * (80 - 1575*t + 9520*t**2 - 18088*t**3)) == 0
    for weight in (dual*y**4, -dual*(1-y)**4):
        assert sp.degree(weight, y) == 10
        assert [average(weight*y**j) for j in range(4)] == [0, 0, 0, -sp.S.Half]

    # Rescale both X by d^3 to work with rational functions of r.
    h = (1-r)**2 + 4*r*y
    b = h - 2*(1+r)**2*y
    common = -(b**2 - h**2/9) / (128 * (1-r**2)**4 * h)
    ordinary = common*(1+r)**8
    parity = common*(1-r)**8
    assert sp.cancel(sp.diff(parity, y, 3).subs(y, 0)/6 - r/8) == 0
    ward = sp.cancel(y**4 * ordinary - (1-y)**4 * parity)
    assert sp.degree(ward, y) <= 5
    assert sp.cancel(average(dual*ward) + r/8) == 0
    # A scalar of order k^2 preserves the Ward test but affects measured moments.
    scalar_traces = ((1-y)**4, y**4)
    projections = [average(weight*f) for weight, f in
                   zip((dual*y**4, -dual*(1-y)**4), scalar_traces)]
    assert projections[0] != 0 and sum(projections) == 0
    p3 = sp.gegenbauer(3, sp.Rational(7, 2), 1-2*y) / 84
    assert average(p3 * (1-y)**4) == sp.Rational(1, 858)
    print("Exact mixed weight: degrees 3–10, D(B_r) = -r/(8 d^3).")


def rank_five():
    """Infer the relative coefficient from the two currents, before using gravity."""
    r1, r2 = sp.sqrt(sp.Rational(3, 8)), -sp.sqrt(sp.Rational(1, 6))

    def w(r):
        return r / (1-r*r)**sp.Rational(3, 2)

    ratio = sp.simplify(-w(r1)/w(r2))
    assert sp.simplify(ratio - 4/sp.sqrt(3)) == 0
    # Labeled vertices squared in units pi^4 from the long-range interaction at each rank.
    def elastic(A):
        C = -2*A*sp.Rational(A, A+1)**sp.Rational(3, 2)
        return sp.simplify(2*C/w(-sp.Rational(1, A)))

    G2, G3, G4 = map(elastic, (2, 3, 4))
    G22 = sp.simplify(ratio**2*G4*G2/G3)
    assert G22 == 64 and G4 == 24*sp.sqrt(3)

    # Both spin traces of the inferred answer must agree with the raw exchange
    # up to the undetermined quadratic. Work in units of pi^4 k^2.
    x = sp.symbols("x")
    Z = (3 + 8*sp.sqrt(6)*x)/25
    T = -8*sp.Rational(24, 25)**sp.Rational(7, 4)/(1-Z**2)
    for sign in (1, -1):
        terms = []
        for r, product in [(r1, sp.sqrt(G4*G2)), (r2, sp.sqrt(G22*G3))]:
            h = 1+r*r-2*r*x
            b = (1+r*r)*x-2*r
            pref = sp.radsimp(product*(1+sign*r)**8 / (128*(1-r*r)**sp.Rational(11, 2)))
            terms.append(-pref*(b*b-h*h/9)/h)
        rest = sp.cancel(((1+sign*x)/2)**4*T - sum(terms), extension=True)
        assert sp.degree(rest, x) <= 2
        assert sp.denom(sp.cancel(rest-terms[1]/100, extension=True)).has(x)
    print("Rank five: product ratio =", ratio, "and |g_22|^2/pi^4 =", G22/2)


def adjacent_links():
    """Compare positive kinematic factors to the fourth power after stripping 2 pi^2."""
    a, b = sp.symbols("a b", positive=True)

    def fourth(p, q):
        R = p / ((p+q)*(q+1))  # r^2
        return R**2/(1-R)**6 * (p+q)*(p*q)**3 * (q+1)*q**3

    target = (a*(a+b)*(b+1))**5/(a+b+1)**6
    assert sp.factor(fourth(a, b)-target) == 0
    assert sp.factor(fourth(b+1, a-1)-target) == 0
    count = 0
    for A in range(4, 65):
        for j in range(1, A//2):
            p, q = Fraction(A-j), Fraction(j)
            assert fourth(p, q) == fourth(q+1, p-1)
            count += 1
    assert count == 961
    print(count, "adjacent splits with unequal outgoing ranks through parent rank 64.")


def quadrupoles(N, nodes):
    """Transfer-only Rayleigh quotients divided by the continuum J=2 value.

    Work on the labeled cover. The even functions on S^9 have radial
    coefficients of parity (-1)^ell in q. Omit BOTH unchanged rank entries.
    """
    x, weights = roots_jacobi(nodes, 3, 3)
    harmonics = np.column_stack((np.ones_like(x), x, (9*x*x-1)/8))
    projection = harmonics * (weights / weights.sum())[:, None]
    j = np.arange(1, N)
    q = (2*j-N)/N  # Center the integers first to preserve exchange in floating point.
    v = np.sqrt(1-q*q)
    profiles = np.column_stack((10*q*q-1, q*v, v*v))
    assert np.allclose(profiles[::-1], profiles*[1, -1, 1], atol=2e-15, rtol=0)
    weighted = profiles * (2*v**7/N)[:, None]
    action = np.empty_like(profiles)
    for first in range(0, N-1, 24):
        rows = slice(first, first+24)
        Z = q[rows, None, None]*q[None, :, None] + v[rows, None, None]*v[None, :, None]*x
        block = (1/(1-Z**2)) @ projection
        block[(j[rows, None] == j) | (j[rows, None] + j == N)] = 0
        action[rows] = np.sum(block * weighted, axis=1)
    # The normalized S^8 average leaves a_0 proportional to int (1-q^2)^(5/2) dq.
    return 36 * np.sum(weighted*action, axis=0) / np.sum(weighted*profiles, axis=0) / (5*np.pi/16)


def rotation_test():
    # Independent continuum Funk-Hecke ratio for the zonal quadratic.
    z = sp.symbols("z")
    g = sp.gegenbauer(2, 4, z)
    assert sp.expand(g/g.subs(z, 1)-(10*z*z-1)/9) == 0
    assert (10*sp.Rational(1, 8)-1)/9 == sp.Rational(1, 36)
    previous = None
    for N in (63, 127, 255, 511):
        raw = quadrupoles(N, 180)
        delta = np.max(np.abs(raw - quadrupoles(N, 100)))
        assert delta < 2e-8
        print(f"N={N:3d} ratios {raw}, max quadrature change {delta:.2g}")
        if previous is not None:
            n, old = previous
            estimate = (N*raw - n*old)/(N-n)
            print(f"      first-order extrapolation, max |ratio - 1| {max(abs(estimate-1)):.3g}")
        previous = (N, raw)
    assert max(abs(estimate-1)) < 1e-7


if __name__ == "__main__":
    angular_test()
    rank_five()
    adjacent_links()
    rotation_test()
