"""Quick claim checks: the numbers printed in the paper against the stored records and closed formulas.

    python code/figure-reproduction/quick_checks.py

Uses the Python standard library only and takes about a second. It reads data/rotatedcaps.json, data/stretched_review.json
and data/sixthforce.json, which ./verify.sh core recomputes. Ends with RESULT: PASS or RESULT: FAIL."""
import json
import sys
from decimal import Decimal
from fractions import Fraction as F
from math import isclose, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
bad = 0


def load(name):
    return json.loads((ROOT / "data" / (name + ".json")).read_text())


def report(label, paper, observed, ok):
    global bad
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {label}\n       paper    {paper}\n       observed {observed}")


# Table 2, for (4,1) -> (3,2). The splitting is parent -> (a, c) and the exchange carries c units.
def rotation(a, b, c):
    return F(a * c, (a + b) * (b + c)), F(c * (b + c), (a + b) * a)


r1, r2 = rotation(3, 1, 1)
report("Table 2, squares of the rotation parameters", "3/8 and 1/6", f"{r1} and {r2}", (r1, r2) == (F(3, 8), F(1, 6)))


# Relative weight of the two exchanges, squared, (a,b) -> (a',b'), from the formula in Table 3.
def weight2(a, a1, b1):
    return F(b1, a1) * F(a - b1, a - a1)**3


w = weight2(4, 3, 2)
report("(3.7) and Table 3, ratio of the two coupling products in (4,1) -> (3,2)", "4/sqrt(3) = 2.309401",
       f"sqrt({w}) = {sqrt(w):.6f}", w == F(16, 3))

# Table 3: the entry for emission of one D0-brane is the square of the general splitting at (a, b) = (A-1, 1).
general = all(isclose(sqrt(A) * (A - 1)**1.5, (A**0.25 * (A - 1)**0.75)**2, rel_tol=1e-13) for A in range(2, 65))
report("Table 3, emission of one D0-brane against the general splitting, A = 2 to 64", "4 pi^4 sqrt(A) (A-1)^(3/2) from both entries",
       "equal" if general else "different", general)

# (6.3) at rank four.
s = load("stretched_review")
got = s["packets"][-1]["ratio"]
report("(6.3), (3,1) -> (2,2) against the two elastic coefficients", "9 sqrt(6)/16 = 1.377838", got,
       abs(Decimal(got) - 9 * Decimal(6).sqrt() / 16) < Decimal("1e-14"))
report("(6.4), largest residual of the angular tests, degrees 5 to 10", "0", s["packets"][-1]["max_angular_residual"],
       Decimal(s["packets"][-1]["max_angular_residual"]) < Decimal("1e-50"))

# Technical note, force at nine complex colors: the two closed forms of the record at M = 9.
rec = load("sixthforce")["exact"]
a, b = (eval(rec[k].replace("/105", ""), {"__builtins__": {}}, {"M": F(9)}) / 105 for k in ("first", "omission"))
report("force at nine complex colors, the two contributions and their difference (Section 5.4, S4.4 of the note)", "606/7, 669/7, -9",
       f"{a}, {b}, {a - b}", [str(a), str(b), str(a - b)] == rec["M9"] and a - b == -9)


# Section 7: the five SO(9) representations of graviton pairs fill one representation of SO(10).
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
report("Section 7, dimensions of (4,j) of SO(9), j = 0 to 4, and of (4,4) of SO(10)", "52920", f"{' + '.join(map(str, parts))} = {sum(parts)}, {whole}",
       sum(parts) == whole == 52920)

# Table 4.
TABLE4 = {24: ("0.34117", "0.50623"), 48: ("-0.003523", "-0.012369"), 96: ("-1.769e-04", "-5.272e-04"),
          192: ("7.532e-07", "-1.359e-06"), 384: ("1.929e-08", "-8.148e-08"), 768: ("-6.528e-11", "-2.469e-10")}
last = load("rotatedcaps")[-1]
rows = {r["N"]: r["ratios"] for r in last["grid"]}
for n, paper in TABLE4.items():
    fmt = {24: ".5f", 48: ".6f"}.get(n, ".3e")
    got = tuple(format(v - 1, fmt) for v in rows[n])
    report(f"Table 4, N = {n}", " and ".join(paper), " and ".join(got), got == paper)
report("Section 7, continuum integral of the rotated beams", "3.867e-16", f"{last['ref']:.12e}", f"{last['ref']:.3e}" == "3.867e-16")

print("RESULT: PASS" if bad == 0 else f"RESULT: FAIL ({bad})")
sys.exit(bad)
