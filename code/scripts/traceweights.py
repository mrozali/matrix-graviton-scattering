"""Cubic Ward measurement in Section 3 and Section S3.4 of the technical note at z=1.

The zeros at t=z and z-1 coincide with those at t=1 and 0. We impose
the two double zeros by inserting log(y) in the angular integrals.
The normalized harmonics are C_l(x)/C_l(1), x=1-2y.
"""
import json
from pathlib import Path
from math import comb
import sympy as s

DATA = Path(__file__).resolve().parents[1]/'data'
y = s.Symbol('y')
x = 1-2*y


def moment(i, log=False):
    b = s.Rational(840, (i+4)*(i+5)*(i+6)*(i+7))
    if log:
        b *= -sum(s.Rational(1, i+j) for j in range(4, 8))
    return b


def mean(f, log=False):
    return sum(a*moment(i, log) for (i,), a in s.Poly(f, y).terms())


def harmonics(t):
    # Independent change of basis by polynomial division.
    v = s.Poly(t, y)
    row = [0]*13
    for l in reversed(range(13)):
        c = s.Poly(s.gegenbauer(l, s.Rational(7, 2), x)/comb(l+6, 6), y, domain=s.QQ)
        row[l] = v.nth(l)/c.LC()
        v -= c.mul_ground(row[l])
    assert v.is_zero
    return list(map(str, row))


def find():
    # For f=y^j, the projection in Section S3.4 of the technical note gives 20, 10, 4, 1, 0, 0, 0 for j=0,...,6.
    conditions = [(j, False) for j in range(7)] + [(j, True) for j in (4, 5)]
    A = s.Matrix([[moment(i+j, log) for i in range(9)] for j, log in conditions])
    c = A.inv()*s.Matrix([20, 10, 4, 1, 0, 0, 0, 0, 0])
    H = sum(y**i*u for i, u in enumerate(c))
    ordinary, parity = H*y**4, -H*(1-y)**4
    for weight in (ordinary, parity):
        assert all(mean(weight*y**j) == 0 for j in range(3))
    assert all(mean(ordinary*y**j, True) == 0 for j in (0, 1))
    assert mean(H*y**3*(1-y)**2/4) == s.Rational(1, 4)
    return dict(polynomial=list(map(str, c)),
                ordinary=harmonics(ordinary), parity=harmonics(parity))


if __name__ == '__main__':
    result = find()
    (DATA/'traceweights.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result)
