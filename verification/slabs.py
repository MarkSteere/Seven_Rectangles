"""Exact independent recount by vertical slabs for the four fixed examples."""

from fractions import Fraction as F
from itertools import combinations
from collections import Counter
from data import A as FAMILY_A, B as FAMILY_B, SIX, SEVEN


def count(d, rows):
    # Build inequalities a*x+b*y<c with integer coefficients.
    rectangles = []
    for X, Y, t, A, B in rows:
        u, v, w = d * d - t * t, 2 * d * t, d * d + t * t
        rectangles.append(
            [
                (a, b, a * X + b * Y + h * w)
                for a, b, h in ((u, v, A), (-u, -v, A), (-v, u, B), (v, -u, B))
            ]
        )
    lines = sum(rectangles, [])
    cuts = {
        F(c * e - b * f, a * e - b * r)
        for (a, b, c), (r, e, f) in combinations(lines, 2)
        if a * e != b * r
    }
    cuts.update(F(c, a) for a, b, c in lines if b == 0)
    cuts = sorted(cuts)
    samples = (
        [cuts[0] - 1] + [(l + r) / 2 for l, r in zip(cuts, cuts[1:])] + [cuts[-1] + 1]
    )
    found = {}
    for x in samples:
        heights = sorted({(c - a * x) / b for a, b, c in lines if b})
        ys = (
            [heights[0] - 1]
            + [(l + r) / 2 for l, r in zip(heights, heights[1:])]
            + [heights[-1] + 1]
        )
        for y in ys:
            m = sum(
                1 << i
                for i, box in enumerate(rectangles)
                if all(a * x + b * y < c for a, b, c in box)
            )
            if m not in found:
                found[m] = (x, y)
    return found, len(samples)


if __name__ == "__main__":
    for label, family, expected in [
        ("six", SIX, 64),
        ("seven", SEVEN, 117),
        ("A", FAMILY_A, 121),
        ("B", FAMILY_B, 121),
    ]:
        points, num = count(*family)
        h = Counter(m.bit_count() for m in points)
        n = len(family[1])
        print(
            label, num, "slabs", len(points), "patterns", [h[i] for i in range(n + 1)]
        )
        print("Missing masks", sorted(set(range(2**n)) - set(points)))
        if len(points) != expected:
            raise ValueError("Count mismatch")
