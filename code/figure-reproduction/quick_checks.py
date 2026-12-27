"""Quick claim checks: numbers printed in the paper and the technical note against closed formulas and stored records.

    python code/figure-reproduction/quick_checks.py

Uses the Python standard library only and takes about a second. The ratios, the dimensions and the rotation parameters
are evaluated here. For the rest it reads data/rotatedcaps.json, data/stretched_review.json
and the force records data/sixthforce.json and data/movingenergy.json, which ./verify.sh core recomputes. Ends with RESULT: PASS or RESULT: FAIL."""
import json
import sys
from decimal import Decimal
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
bad = 0


def load(name):
    return json.loads((ROOT / "data" / (name + ".json")).read_text())


def report(label, paper, observed, ok):
    global bad
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {label}\n       paper    {paper}\n       observed {observed}")


# Equation (2.8) for (a + b, c) -> (a, b + c). The parent splits into a and b.
# The exchanged graviton carries b units and c is the spectator.
def rotation(a, b, c):
    return F(a * c, (a + b) * (b + c)), F(c * (b + c), (a + b) * a)


r1, r2 = rotation(3, 1, 1)
report("(2.8), squares of the rotation cosines for (4,1) -> (3,2)", "3/8 and 1/6", f"{r1} and {r2}", (r1, r2) == (F(3, 8), F(1, 6)))


# Relative weight of the two exchanges, squared, (a,b) -> (a',b'), from the formula in Table 2.
def weight2(a, a1, b1):
    return F(b1, a1) * F(a - b1, a - a1)**3


w = weight2(4, 3, 2)
report("(3.7) and Table 2, ratio of the two coupling products in (4,1) -> (3,2)", "4/sqrt(3) = 2.309401",
       f"sqrt({w}) = {sqrt(w):.6f}", w == F(16, 3))

# Page 4 of the note: the exchange in (3,1) -> (2,2) and the two elastic strengths behind it, from 96 nodes.
s = load("stretched_review")["packets"][-1]
for label, exact, form, got in [
        ("elastic strength at A = 2, G/C", -3 * Decimal(3).sqrt() / 2, "-3 sqrt(3)/2", s["elastic"][0]),
        ("elastic strength at A = 3, G/C", -32 * Decimal(2).sqrt() / 9, "-32 sqrt(2)/9", s["elastic"][1]),
        ("(3,1) -> (2,2), partial waves 3 to 12 against (1.1)", -3 * Decimal(6).sqrt() / 16, "-3 sqrt(6)/16", s["orientations"])]:
    report(f"Note p. 4, {label}", f"{form} = {exact:.15f}", got, abs(Decimal(got) - exact) < Decimal("1e-14"))
report("Note pp. 4 and 7, largest residual of the angular tests, degrees 5 to 10", "0", s["max_angular_residual"],
       Decimal(s["max_angular_residual"]) < Decimal("1e-50"))

# Appendix B: the integrated fourth-order coefficient for M = 3 complex colors, energy minus squared current.
rec = load("sixthforce")["exact"]
# Check the recorded formulas before substituting M = 3.
if (rec["first"], rec["omission"]) != ("2*M*(2*M**2 + 38*M + 1)/105", "M*(4*M**2 + 76*M + 107)/105"):
    sys.exit("Check the two polynomial coefficients against sixthforce.json")
M = F(3)
a = 2*M*(2*M**2 + 38*M + 1)/105
b = M*(4*M**2 + 76*M + 107)/105
report("(B.1) and (S3.6), energy and squared current at a = 3", "38/5 - 53/5 = -3", f"{a} - {b} = {a - b}", (a, b) == (F(38, 5), F(53, 5)))

# In (B.2) the integral of the velocity profile along the straight line is 16/15.
# With x = tau / sqrt(1+tau**2), the integral is that of (1-x**2)**2 from -1 to 1.
profile = 2 * (1 - F(2, 3) + F(1, 5))
energy = F(load("movingenergy")["integrals"]["polar"][1])
report("(B.2) and (S3.12), fourth-order coefficient per connecting string", "-15/16",
       str(energy / profile), energy == -1 and energy / profile == -F(15, 16))

# Section S5.2 of the note: the five SO(9) representations of graviton pairs fill one representation of SO(10).
def dim(rows, n):
    """Weyl dimension of the SO(n) representation with the given highest weight."""
    r = n // 2
    lam = list(rows) + [0] * (r - len(rows))
    rho = [F(n, 2) - i - 1 for i in range(r)]
    m = [a + b for a, b in zip(lam, rho)]
    d = F(1)
    for i in range(r):
        if n % 2:
            d *= m[i] / rho[i]
        for j in range(i + 1, r):
            d *= (m[i]**2 - m[j]**2) / (rho[i]**2 - rho[j]**2)
    return int(d)


parts, whole = [dim([4, j], 9) for j in range(5)], dim([4, 4], 10)
report("Note S5.2, dimensions of (4,j) of SO(9), j = 0 to 4, and of (4,4) of SO(10)", "52920", f"{' + '.join(map(str, parts))} = {sum(parts)}, {whole}",
       sum(parts) == whole == 52920)

# Table S1 of the note. At rank 768 the fourth digit of the first entry depends on the number of nodes.
TABLE = {24: ("0.34117", "0.50623"), 48: ("-0.003523", "-0.012369"), 96: ("-1.769e-04", "-5.272e-04"),
          192: ("7.532e-07", "-1.359e-06"), 384: ("1.929e-08", "-8.148e-08"), 768: ("-6.53e-11", "-2.469e-10")}
last = load("rotatedcaps")[-1]
rows = {r["N"]: r["ratios"] for r in last["grid"]}
for n, paper in TABLE.items():
    fmt = {24: (".5f", ".5f"), 48: (".6f", ".6f"), 768: (".2e", ".3e")}.get(n, (".3e", ".3e"))
    got = tuple(format(v - 1, f) for v, f in zip(rows[n], fmt))
    report(f"Table S1, N = {n}", " and ".join(paper), " and ".join(got), got == paper)
report("(S5.8), continuum integral of the rotated beams", "3.866976716395e-16", f"{last['ref']:.12e}", f"{last['ref']:.12e}" == "3.866976716395e-16")

print("RESULT: PASS" if bad == 0 else f"RESULT: FAIL ({bad})")
sys.exit(bad)
