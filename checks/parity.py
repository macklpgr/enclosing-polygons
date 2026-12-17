"""Exact comparison after breaking all parallel pairs near regular polygons.
Uses the v1 enclosing-polygons interval evaluator. Run from the repository root
with Python 3. Uses only the standard library.
"""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parents[1]
paper = run_path(str(root / "checks" / "verify.py"))
paper["remainder_constants"]()
pi_l, pi_h = paper["PLO"], paper["PHI"]


def interval(q):
    jump = F(4, 3 * q * q) if q % 2 == 0 else F(0)
    return tuple(bound - jump for bound in paper["enclosure"](q))


bounds = {q: interval(q) for q in range(4, 27)}


def check(pairs):
    gaps = [bounds[q][0] - bounds[r][1] for q, r in pairs]
    assert all(x > 0 for x in gaps)
    print(len(gaps), "finite comparisons passed. Smallest margin", float(min(gaps)))


check([(q, q + 2) for q in range(4, 25, 2)])
check([(q, q - 1) for q in range(5, 25, 2)])
even = 4 * F(25 * 26, 27**2) * F(".48") - pi_h**2 / 9 * (1 - F(25, 27) ** 3) - F(12, 25)
odd = (
    pi_l**2 / 6
    - F(".49") * (2 + F(3, 24) + F(1, 24**2))
    - F(6, 25) * (1 + F(25, 24) ** 4)
)
assert even > 1 and odd > F(".08")
print("Asymptotic lower bounds for scaled gaps at q >= 25", float(even), float(odd))
