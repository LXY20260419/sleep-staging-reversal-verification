"""Derive the sharp interval for P(A=X != B=Y) from six agreements.

Pure integer elimination on all possible dual bases. No data or LP solver needed.
Inputs to interval() must be jointly realisable on one window and one scale.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, lcm


def partitions(p=(0,)):
    if len(p) == 4:
        yield p
    else:
        for i in range(max(p) + 2):
            yield from partitions(p + (i,))


def feature(p):
    a, b, x, y = p
    return (1, *(int(p[i] == p[j]) for i, j in combinations(range(4), 2)),
            int(a == x != b == y))


ROWS = tuple(map(feature, partitions()))
LABELS = ("mass", "AB", "AX", "AY", "BX", "BY", "XY")


def normal(row):
    t = gcd(*row) or 1
    return [v // t for v in row]


def solve(rows):
    """Fraction-free elimination; return (common positive denominator, numerators)."""
    mat = [list(r) for r in rows]
    for j in range(7):
        i = next((k for k in range(j, 7) if mat[k][j]), None)
        if i is None:
            return None
        mat[i], mat[j] = mat[j], mat[i]
        r = mat[j]
        for k, s in enumerate(mat):
            if j != k and s[j]:
                mat[k] = normal([r[j] * v - s[j] * w for v, w in zip(s, r)])
    d = lcm(*(r[j] for j, r in enumerate(mat)))
    return d, tuple(r[-1] * (d // r[j]) for j, r in enumerate(mat))


def dot(c, values):
    return sum(i * j for i, j in zip(c, values, strict=True))


def derive(net=False):
    rows = ROWS
    if net:
        rows = [r[:-1]+(r[-1] - int(a == y != b == x),)
                for r, (a, b, x, y) in zip(ROWS, partitions(), strict=True)]
    lower, upper, count = set(), set(), 0
    for basis in combinations(rows, 7):
        sol = solve(basis)
        if not sol:
            continue
        count += 1
        d, c = sol
        gaps = [dot(c, r[:-1]) - d * r[-1] for r in rows]
        if max(gaps) <= 0:
            lower.add(sol)
        if min(gaps) >= 0:
            upper.add(sol)
    return count, sorted(lower), sorted(upper)


def interval(values, forms):
    _, lower, upper = forms
    l = max(Q(dot(c, values), d) for d, c in lower)
    h = min(Q(dot(c, values), d) for d, c in upper)
    if h < l:
        raise ValueError("inconsistent agreements")
    return l, h


if __name__ == "__main__":
    bases, low, high = derive()
    print(len(ROWS), bases, len(low), len(high), LABELS)
    for group in (low, high):
        print(*group, sep="\n")
        print()
    print("2007, units of 0.1 pp:", interval((1000, 716, 898, 718, 772, 985, 777),
                                             (bases, low, high)))
