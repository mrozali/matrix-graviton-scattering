"""Checks with only the Python standard library. No files read or written.

Count marked splittings by enumerating permutations, integrate separate
current projections at real angles, and verify the SO(10) branching.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import permutations
from math import prod


def openings():
    count = 0
    for a in range(1, 13):
        for b in range(1, a+1):
            for m in range(1, 13):
                triple = (a, b, m)
                stabilizer = [p for p in permutations(range(3))
                              if tuple(triple[i] for i in p) == triple]
                marks = {p[2] for p in stabilizer}
                parent = (a+b, m)
                nu = sum(p == parent for p in permutations(parent))
                daughter = sum(p == (a,b) for p in permutations((a,b)))
                w2 = Q(nu*daughter, len(stabilizer))
                norm = sum(w2 for _ in marks)
                assert norm == nu
                assert norm/nu * Q(1,2) * Q(8,9) == Q(4,9)
                count += 1
    print("Marked openings:", count, "local coefficient 4/9")


def dimension(n, highest):
    # Weyl dimension formula, B and D in orthogonal coordinates
    r = n//2
    rho = [Q(n-2*i, 2) for i in range(1, r+1)]
    x = [a+b for a,b in zip(rho, highest+[0]*(r-len(highest)))]
    num = prod((x[i]**2-x[j]**2)/(rho[i]**2-rho[j]**2)
               for j in range(r) for i in range(j))
    if n%2:
        num *= prod(a/b for a,b in zip(x,rho))
    assert num.denominator == 1
    return int(num)


def multiplet():
    parts = [dimension(9,[4,j]) for j in range(5)]
    assert parts == [450,2772,8748,18018,22932]
    assert sum(parts) == dimension(10,[4,4]) == 52920
    print("Spin branching:", parts, "total", sum(parts))


def real_angles():
    # Integrate the two original traces, before removing the poles.
    # For numerical integration use interpolatory weights on 27 real
    # points. Both parity terms are evaluated at each point independently.
    with localcontext() as ctx:
        ctx.prec = 70
        def moment(j):
            return Q(840,prod(range(j+4,j+8)))
        points = [Q(i,28) for i in range(1,28)]
        weights = []
        for y in points:
            coeff = [Q(1)]
            for u in points:
                if u != y:
                    coeff = [(a-u*b)/(y-u) for a,b in zip([0]+coeff,coeff+[0])]
            w = sum(x*moment(j) for j,x in enumerate(coeff))
            weights.append(D(w.numerator)/D(w.denominator))
        def response(r):
            d = (1-r*r).sqrt()
            z = D(0)
            for point, weight in zip(points, weights):
                y = D(point.numerator)/point.denominator
                x = 1-2*y
                t = y*(1-y)
                dual = -2574*(80-1575*t+9520*t*t-18088*t**3)
                h = 1+r*r-2*r*x
                b = (1+r*r)*x-2*r
                coeff = -2*(b*b-h*h/9)/h/d**11/256
                plus, minus = coeff*(1+r)**8, coeff*(1-r)**8
                z += weight*dual*(y**4*plus-(1-y)**4*minus)
            assert abs(z+r/(8*d**3)) < D("1e-47")
            return z
        for a,b,c,target in [(2,1,1,D(1)), (3,1,1,4/D(3).sqrt()), (4,1,2,D(6).sqrt())]:
            v1 = response((D(a*c)/((a+b)*(b+c))).sqrt())
            v2 = response(-(D(c*(b+c))/((a+b)*a)).sqrt())
            assert abs(v1+target*v2) < D("1e-47")
            assert abs((v1-target*v2)/v1-2) < D("1e-47")
            print("Total rank",a+b+c,"U2/U1 from real angles",format(-v1/v2,'.14g'))


if __name__ == "__main__":
    openings()
    real_angles()
    multiplet()
