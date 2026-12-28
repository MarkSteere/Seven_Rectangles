"""Sevenfold rectangle maxima for every aspect ratio. Python 3.10+, standard library.

The input to the enumeration is the four distances (a,b,c,d) from the rotation
center to the right, bottom, left and top lines, modulo scaling. Line i has
normal angle i*pi/14 and distance h[i mod 4]. Its owner is labeled i mod 7.
Only printed decimals use floating point. Run without -O for all assertions.
"""

from collections import Counter, defaultdict
from functools import cache, cmp_to_key

if not __debug__:
    raise RuntimeError("Run without -O to keep checks enabled.")


# Integer polynomials modulo g^6 - 7g^4 + 14g^2 - 7, with g = 2 cos(pi/14).
# This polynomial is Eisenstein at 7. Its largest real root lies in (1.9,2).
ZERO = (0,) * 6
ONE = (1, 0, 0, 0, 0, 0)
G = (0, 1, 0, 0, 0, 0)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def neg(x):
    return tuple(-a for a in x)


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def scale(x, k):
    return tuple(k * a for a in x)


@cache
def mul(x, y):
    p = [0] * 11
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                p[i + j] += a * b
    for k in range(10, 5, -1):
        p[k - 2] += 7 * p[k]
        p[k - 4] -= 14 * p[k]
        p[k - 6] += 7 * p[k]
    return tuple(p[:6])


# Lower and upper bounds on g^i, scaled by S^5. If any comparison needs
# more precision, the assertion in sign() fails instead of guessing.
S = 1 << 100


def polynomial(t):
    return t**6 - 7 * t**4 * S**2 + 14 * t**2 * S**4 - 7 * S**6


lo, hi = 19 * S // 10, 2 * S
assert polynomial(lo) < 0 < polynomial(hi)
while hi > lo + 1:
    mid = (lo + hi) // 2
    if polynomial(mid) < 0:
        lo = mid
    else:
        hi = mid
lower = [lo**i * S ** (5 - i) for i in range(6)]
upper = [hi**i * S ** (5 - i) for i in range(6)]


@cache
def sign(x):
    if x == ZERO:
        return 0
    if sum((l if a > 0 else h) * a for a, l, h in zip(x, lower, upper)) > 0:
        return 1
    assert sum((h if a > 0 else l) * a for a, l, h in zip(x, lower, upper)) < 0
    return -1


def view(x):
    return sum(a * b for a, b in zip(x, lower)) / S**5


@cache
def twice_cos(i):
    if i < 0:
        return twice_cos(-i)
    if i == 0:
        return add(ONE, ONE)
    if i == 1:
        return G
    return sub(mul(G, twice_cos(i - 1)), twice_cos(i - 2))


def twice_sin(i):
    return twice_cos(7 - i)


def dot(x, y):
    a, b, c, d = (mul(i, j) for i, j in zip(x, y))
    return add(add(a, b), add(c, d))


def vector(values):
    return tuple(scale(ONE, x) for x in values)


def plane(a, b, c):
    # For 0 < b-a < 14 the crossing of lines a,b satisfies inequality c
    # strictly exactly when the dot product with this vector is positive.
    p = [ZERO] * 4
    for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
        p[i % 4] = add(p[i % 4], twice_sin(k - j))
    return tuple(p)


# Full-dimensional cone after reflections and interchanging axes.
# 0 < a < c, 0 < d < b, a+c < b+d. The closed cone has six extreme rays.
planes = list(
    map(
        vector,
        [(1, 0, 0, 0), (-1, 0, 1, 0), (0, 0, 0, 1), (0, 1, 0, -1), (-1, 1, -1, 1)],
    )
)
rays = list(
    map(
        vector,
        [
            (0, 1, 0, 0),
            (0, 1, 0, 1),
            (0, 1, 1, 0),
            (0, 1, 2, 1),
            (1, 2, 1, 0),
            (1, 1, 1, 1),
        ],
    )
)


def literal(f):
    # Return +/-1 for a constant truth value on the open cone. Otherwise
    # use a signed, one-based index into planes. Merge proportional planes.
    signs = {sign(dot(f, v)) for v in rays}
    if -1 not in signs:
        assert 1 in signs
        return 1
    if 1 not in signs:
        return -1
    j = next(j for j, x in enumerate(f) if x != ZERO)
    for i, t in enumerate(planes[5:], 6):
        if t[j] != ZERO and all(mul(t[j], v) == mul(f[j], w) for v, w in zip(f, t)):
            return i * sign(t[j]) * sign(f[j])
    planes.append(f)
    return len(planes)


def orbit_bit(m):
    # A set of orbits is stored as a bitset, one bit per least cyclic mask.
    representative = min(((m | (m << 7)) >> i) & 127 for i in range(7))
    return 1 << representative


def pairs():
    # One pair per orbit, skipping corners and parallel pairs.
    for a in range(4):
        for b in range(a + 1, a + 14):
            if b - a != 7:
                yield a, b


def fixed(h, profile=False):
    # Direct check, independent of subdivision. Require that no third line
    # goes through any tested crossing of two supporting lines.
    seen = orbit_bit(0) | orbit_bit(127)
    v = vector(h)
    for a, b in pairs():
        mask = 127
        for j in range(28):
            if j in (a, b):
                continue
            s = sign(dot(plane(a, b, j), v))
            assert s != 0
            if s < 0:
                mask &= ~(1 << (j % 7))
        A, B = 1 << (a % 7), 1 << (b % 7)
        if mask & A and mask & B:
            for m in (mask, mask ^ A, mask ^ B, mask ^ A ^ B):
                seen |= orbit_bit(m)
    if profile:
        return [i for i in range(128) if not seen & orbit_bit(i)]
    return 2 + 7 * (seen.bit_count() - 2)


def candidates():
    for a, b in pairs():
        required, others = [], []
        for j in range(7):
            q = [i for i in range(j, 28, 7) if i not in (a, b)]
            # Check sides nearer the angular bisector first for faster pruning.
            q.sort(key=lambda i: abs((2 * i - a - b + 28) % 56 - 28))
            tests = [literal(plane(a, b, i)) for i in q]
            if j in (a % 7, b % 7):
                required.extend(tests)
            else:
                others.append((1 << j, tests))
        if -1 in required:
            continue
        required = [t for t in required if t != 1]
        others = [
            (idx, [t for t in tests if t != 1])
            for idx, tests in others
            if -1 not in tests
        ]
        A, B = 1 << (a % 7), 1 << (b % 7)
        choices = [
            orbit_bit(i) | orbit_bit(i | A) | orbit_bit(i | B) | orbit_bit(i | A | B)
            for i in range(128)
        ]
        yield required, others, choices


# Three plane normals give the homogeneous coordinates of a new vertex.
@cache
def det2(a, b, c, d):
    return sub(mul(a, d), mul(b, c))


def det3(x, y, z):
    a, b, c = x
    d, e, f = y
    u, v, w = z
    return add(
        sub(mul(a, det2(e, f, v, w)), mul(b, det2(d, f, u, w))),
        mul(c, det2(d, e, u, v)),
    )


@cache
def kernel(i, j, k):
    T = planes[i], planes[j], planes[k]
    a, b, c, d = (det3(*(p[:l] + p[l + 1 :] for p in T)) for l in range(4))
    v = a, neg(b), c, neg(d)
    if sign(sub(add(a, c), add(b, d))) < 0:
        v = tuple(map(neg, v))
    assert all(sign(t) >= 0 for t in v) and any(t != ZERO for t in v)
    assert all(dot(t, v) == ZERO for t in T)
    return v


@cache
def side(v, k):
    return sign(dot(v, planes[k]))


# V lists the vertices of a closed three-dimensional polytope, normalized
# projectively. Each vertex carries the set of incident constraint planes.
def split(V, k):
    minus, plus, stay = [], [], []
    for v, H in V:
        s = side(v, k)
        if s < 0:
            minus.append((v, H))
        elif s > 0:
            plus.append((v, H))
        else:
            stay.append((v, H | {k}))
    assert minus or plus
    if not minus:
        return None, V
    if not plus:
        return V, None
    for _, A in minus:
        for _, B in plus:
            both = A & B
            if len(both) < 2:
                continue
            # Vertices with two distinct common planes share an edge.
            i, j = sorted(both)[:2]
            w = kernel(*sorted((i, j, k)))
            stay.append((w, both | {k}))
    return minus + stay, plus + stay


@cache
def ratio(v):
    a, b, c, d = v
    return add(b, d), add(a, c)


def compare(x, y):
    # Infinite ratio allowed where denominator is zero.
    a, b = x
    c, d = y
    return sign(sub(mul(a, d), mul(b, c)))


def decimal(x):
    return view(x[0]) / view(x[1]) if x[1] != ZERO else float("inf")


def merge(pairs):
    # Endpoints are open. Intervals that only touch must stay separate.
    L = []
    key = cmp_to_key(compare)
    for x, y in sorted(pairs, key=lambda p: key(p[0])):
        if not L or compare(x, L[-1][1]) >= 0:
            L.append([x, y])
        elif compare(y, L[-1][1]) > 0:
            L[-1][1] = y
    return L


def evaluate(candidate, signs):
    # Return an unsigned plane index when the crossing needs another sign,
    # otherwise return zero and the set of patterns contributed.
    required, others, choices = candidate
    for t in required:
        if -t in signs:
            return 0, 0
        if t not in signs:
            return abs(t), 0
    mask = 0
    for bit, tests in others:
        for t in tests:
            if -t in signs:
                break
            if t not in signs:
                return abs(t), 0
        else:
            mask |= bit
    return 0, choices[mask]


def run(V, signs, start=0, seen=orbit_bit(0) | orbit_bit(127)):
    # Evaluate candidate crossings one by one. When the test needs a new
    # sign, cut the cell on that plane, then replay the current crossing.
    for j in range(start, len(crossings)):
        while True:
            k, extra = evaluate(crossings[j], signs)
            if not k:
                seen |= extra
                break
            A, B = split(V, k - 1)
            if A and B:
                run(A, signs | {-k}, j, seen)
                run(B, signs | {k}, j, seen)
                return
            signs.add(k if B else -k)
    n = 2 + 7 * (seen.bit_count() - 2)
    counts[n] += 1
    if n >= 100:
        R = [ratio(v) for v, _ in V]
        key = cmp_to_key(compare)
        low, high = min(R, key=key), max(R, key=key)
        assert compare(low, high) < 0
        intervals[n].append((low, high))
        if n == 121:
            missed = [m for m in range(128) if not seen & orbit_bit(m)]
            assert len(missed) == 7
            missing[min(missed)].append((low, high))


def check_root(r, bracket, coeff):
    # Verify A*r^6 + B*r^4 + C*r^2 + D = 0, after clearing denominators.
    # Certify uniqueness in a rational interval by bounding the derivative
    # of the cubic in r^2, itself quadratic, by interval arithmetic.
    a, b = r
    x, y = mul(a, a), mul(b, b)
    A, B, C, D = coeff
    ans = add(scale(mul(x, mul(x, x)), A), scale(mul(y, mul(x, x)), B))
    ans = add(ans, scale(mul(x, mul(y, y)), C))
    ans = add(ans, scale(mul(y, mul(y, y)), D))
    assert ans == ZERO
    l, h = bracket, bracket + 1
    s = 1000000
    assert sign(sub(scale(a, s), scale(b, l))) > 0
    assert sign(sub(scale(a, s), scale(b, h))) < 0
    values = [
        3 * A * i**4 + 2 * B * j**2 * s**2 + C * s**4 for i in (l, h) for j in (l, h)
    ]
    assert min(values) > 0 or max(values) < 0


def F(a, b, c, d=1):
    return ((0, a, 0, b, 0, c), scale(ONE, d))


def confirm(runs, expected):
    assert len(runs) == 1
    for actual, target in zip(runs[0], expected, strict=True):
        assert compare(actual, target) == 0


if __name__ == "__main__":
    assert fixed((18, 21, 22, 19)) == 100
    assert fixed((23, 30, 27, 26)) == 121
    print("Fixed square 100, fixed rectangle 121.")
    initial = [(v, frozenset(i for i in range(5) if side(v, i) == 0)) for v in rays]
    crossings = list(candidates())
    print(len(planes) - 5, "variable planes,", len(crossings), "candidate crossings.")
    counts = Counter()
    intervals = defaultdict(list)
    missing = defaultdict(list)
    run(initial, {1})
    print(sum(counts.values()), "cells. Counts and frequencies", sorted(counts.items()))
    assert max(counts) == 121
    ends = []
    for n in (100, 107, 114, 121):
        U = merge([p for k in intervals if k >= n for p in intervals[k]])
        assert len(U) == 1
        x, y = U[0]
        print(f"At least {n} for ratios > 1 in ({decimal(x):.13f}, {decimal(y):.13f})")
        if n == 100:
            assert compare(x, (ONE, ONE)) == 0 and y[1] == ZERO
        else:
            ends.extend([x, y])
    roots = [
        (1005598, (1, -98, 105, -7)),
        (1055370, (343, -14700, 122192, -118336)),
        (1091723, (7, -5845, 11186, -5041)),
        (1177470, (1, -35, 294, -343)),
        (1279048, (7, -56, 112, -64)),
        (1472144, (448, -1568, 1372, -169)),
    ]
    for r, (l, coeff) in zip(sorted(ends, key=cmp_to_key(compare)), roots, strict=True):
        check_root(r, l, coeff)
    print("All six endpoint polynomials and isolating intervals verified.")
    expected = {
        107: (F(-20, 13, -2), F(28, -35, 8, 14)),
        114: (F(-98, 80, -14, 7), F(0, -14, 4, 7)),
        121: (F(-147, 245, -54, 7), F(-7, 2, 0)),
    }
    for n in expected:
        confirm(
            merge([p for k in intervals if k >= n for p in intervals[k]]), expected[n]
        )
    gamma = F(-21, 56, -13, 7)
    profiles = {
        21: (expected[121][0], F(14, -14, 3, 7)),
        23: (gamma, expected[121][1]),
        47: (gamma, F(21, -147, 41, 91)),
    }
    assert set(missing) == set(profiles)
    for m, pair in profiles.items():
        confirm(merge(missing[m]), pair)
        a, b = pair
        print(
            "Missing orbit",
            m,
            "size",
            m.bit_count(),
            f"in ({decimal(a):.13f}, {decimal(b):.13f})",
        )
    for x, m in [(46, 47), (47, 23), (48, 21)]:
        lost = fixed((x, 65, 105 - x, 55), profile=True)
        assert len(lost) == 7 and min(lost) == m and fixed((x, 65, 105 - x, 55)) == 121
        print("Right side at", x, "missing masks", lost)
    print("All exact formulas and the three placements verified.")
