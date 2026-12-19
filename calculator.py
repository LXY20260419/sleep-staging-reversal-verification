"""Offline audit of *exact*, common-weight agreements in order N AB AX AY BX BY XY.

Example: python3 -B calculator.py 87531 69670 77371 69667 68636 68525 71948
No patient data or network required. Probabilistic feasibility, not integer feasibility.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from sys import argv
from facets import ROWS, derive, dot, interval, solve


@lru_cache(None)
def support():
    # Every side of the six-dimensional marginal polytope contains six
    # affinely independent vertices. Orient and normalize on an interior sum.
    pts = [r[:-1] for r in ROWS]
    total = tuple(map(sum, zip(*pts)))
    forms = set()
    for subset in combinations(pts, 6):
        ans = solve([r+(0,) for r in subset]+[total+(1,)])
        if ans:
            _, c = ans
            if min(dot(c, p) for p in pts) >= 0:
                forms.add(c)
    return tuple(sorted(forms))


@lru_cache(None)
def rule():
    return derive()


def audit(v):
    n, ab, ax, ay, bx, by, xy = v
    if n <= 0 or any(dot(c, v) < 0 for c in support()):
        raise ValueError("Not jointly feasible as exact, common-window agreements. "
                         "Check alignment, rounding and denominators; do not force a result.")
    lo, hi = interval(v, rule())
    x, y = ax-bx, ay-by
    return {"u": (lo, hi), "dX": (x, x), "dY": (y, y), "Delta": (x-y, x-y),
            "residual dX": (x-hi, x-lo), "residual dY": (y+lo, y+hi),
            "residual Delta": (x-y-2*hi, x-y-2*lo)}


if __name__ == "__main__":
    if len(argv) != 8:
        raise SystemExit(__doc__)
    v = tuple(map(Q, argv[1:]))
    print("Exact common-window inputs only; endpoints in % (u) or percentage points.")
    print("At least four possible stages. No integrality or denominator audit implied.")
    for k, (a, b) in audit(v).items():
        status = "positive" if a > 0 else "negative" if b < 0 else "zero" if a == b else "includes zero"
        print(f"{k:16s} [{float(100*a/v[0]):+9.4f}, {float(100*b/v[0]):+9.4f}]  {status}")
