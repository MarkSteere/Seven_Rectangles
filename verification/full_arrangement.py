"""Full arrangement check. t=g^2, g=2cos(pi/14).
E=(w+y,g(x+z),y,g*z), all four projective parameters positive.
"""

if not __debug__:
    raise RuntimeError("Run without -O to retain verification.")
from functools import cache, cmp_to_key
from collections import Counter, defaultdict

Z = (0, 0, 0)
I = (1, 0, 0)
T = (0, 1, 0)


def plus(x, y):
    return x[0] + y[0], x[1] + y[1], x[2] + y[2]


def minus(x, y):
    return x[0] - y[0], x[1] - y[1], x[2] - y[2]


def times(x, y):
    a, b, c = x
    d, e, f = y
    v = c * f
    u = c * e + b * f + 7 * v
    return (
        a * d + 7 * u,
        a * e + b * d - 14 * u + 7 * v,
        a * f + b * e + c * d + 7 * u - 14 * v,
    )


D = 10**25


def f(a):
    return ((a - 7 * D) * a + 14 * D * D) * a - 7 * D**3


L = 38 * D // 10
U = 4 * D
assert f(L) < 0 < f(U)
while U - L > 1:
    m = (L + U) // 2
    if f(m) < 0:
        L = m
    else:
        U = m
D2, L1, L2 = D * D, L * D, L * L


def sign(x):
    if x == Z:
        return 0
    a, b, c = x
    n = a * D2 + b * L1 + c * L2
    if abs(n) <= (abs(b) + 8 * abs(c)) * D:
        raise ArithmeticError("Increase D")
    return 1 if n > 0 else -1


# sin(j*pi/14)/sin(pi/14) equals s[j] for odd j and g*s[j] for even j.
s = [Z, I]
for j in range(2, 29):
    s.append(minus(times(T, s[-1]) if j % 2 else s[-1], s[-2]))
assert s[-1] == Z


def triple(i, j, k):
    h = [Z] * 4
    for u, d in ((i, k - j), (j, i - k), (k, j - i)):
        a = s[d % 28]
        if u % 2 and d % 2 == 0:
            a = times(T, a)
        h[u % 4] = plus(h[u % 4], a)
    a, b, c, d = h
    return a, b, plus(a, c), plus(b, d)


# Remove duplicates by checking exact proportionality.
walls = [tuple(I if j == k else Z for k in range(4)) for j in range(4)]
# One bit per wall, signed according to which half-space the test requires.
# Bit zero is always set, for forms positive on the open parameter simplex.


def register(h):
    j = next(k for k, e in enumerate(h) if e != Z)
    if sign(h[j]) < 0:
        return -register(tuple(minus(Z, e) for e in h))
    if min(map(sign, h)) >= 0:
        return 1
    for i, l in enumerate(walls[4:], 4):
        if l[j] != Z and all(times(x, l[j]) == times(y, h[j]) for x, y in zip(h, l)):
            return 1 << i
    walls.append(h)
    return 1 << (len(walls) - 1)


def orbit(n):
    return min(((n * 129) >> i) & 127 for i in range(7))


rows = []
for i in range(4):
    for j in range(i + 1, i + 14):
        # At each intersection, signs of the other 26 lines give four
        # open sectors of the arrangement of all supporting lines.
        tests = [(k, register(triple(i, j, k))) for k in range(28) if k not in (i, j)]
        checks = []
        for q in range(7):
            a = b = 0
            for k, z in tests:
                if k % 7 != q:
                    continue
                if z > 0:
                    a |= z
                else:
                    b |= -z
            checks.append((a, b))
        x, y = 1 << (i % 7), 1 << (j % 7)
        rows.append(
            (
                checks,
                [
                    sum(
                        1 << m
                        for m in set(map(orbit, (r, r & ~x, r & ~y, r & ~(x | y))))
                    )
                    for r in range(128)
                ],
            )
        )
print("Cutting walls", len(walls) - 4, flush=True)


def count(w):
    out = 1 | (1 << 127)
    for tests, options in rows:
        r = 0
        for i, (a, b) in enumerate(tests):
            if w & a == a and not w & b:
                r |= 1 << i
        out |= options[r]
    return 2 + 7 * (out.bit_count() - 2), out


def dot(p, v):
    a, b, c, d = (times(x, y) for x, y in zip(p, v))
    return plus(plus(a, b), plus(c, d))


def wedge(a, b, c, d):
    return minus(times(a, d), times(b, c))


def det(A, B, C):
    a, b, c = A
    d, e, f = B
    p, q, r = C
    return plus(
        minus(times(a, wedge(e, f, q, r)), times(b, wedge(d, f, p, r))),
        times(c, wedge(d, e, p, q)),
    )


def kernel(i, j, k):
    p = [
        det(*(row[:m] + row[m + 1 :] for row in (walls[i], walls[j], walls[k])))
        for m in range(4)
    ]
    p[1] = minus(Z, p[1])
    p[3] = minus(Z, p[3])
    if sign(next(e for e in p if e != Z)) < 0:
        p = [minus(Z, e) for e in p]
    if min(map(sign, p)) < 0:
        raise ArithmeticError
    assert all(dot(p, walls[m]) == Z for m in (i, j, k))
    return tuple(p)


class Ray:
    __slots__ = ("coords", "sides", "ratio")

    def __init__(self, p):
        self.coords = p
        self.sides = bytearray(len(walls))
        a, b, c, d = p
        self.ratio = (plus(b, plus(d, d)), plus(a, plus(c, c)))

    def side(self, k):
        val = self.sides[k]
        if val == 0:
            val = sign(dot(self.coords, walls[k])) + 2
            self.sides[k] = val
        return val


@cache
def new(i, j, k):
    return Ray(kernel(i, j, k))


counts = Counter()
intervals = defaultdict(list)
profiles = defaultdict(list)


def cmp(p, q):
    return sign(wedge(p[0], p[1], q[0], q[1]))


key = cmp_to_key(cmp)
# The parameter tetrahedron has w+x+y+z=1. In each call v encodes
# vertices with their incident planes. k is the next wall. The bitset
# w here records positive wall signs, not a geometric parameter.


def walk(v, k, w):
    while k < len(walls):
        bit = 1 << k
        pos = []
        neg = []
        both = []
        for item in v:
            r, b = item
            sig = r.side(k)
            if sig == 1:
                neg.append(item)
            elif sig == 3:
                pos.append(item)
            else:
                both.append((r, b | bit))
        if pos and neg:
            for _, a in pos:
                for _, b in neg:
                    u = a & b
                    if u.bit_count() < 2:
                        continue
                    i = u & -u
                    j = (u - i) & -(u - i)
                    ray = new(i.bit_length() - 1, j.bit_length() - 1, k)
                    both.append((ray, u | bit))
            walk(neg + both, k + 1, w)
            v = pos + both
        if pos:
            w |= bit
        elif not neg:
            raise ArithmeticError
        k += 1
    n, out = count(w)
    counts[n] += 1
    if n >= 100:
        vals = [r.ratio for r, b in v]
        low, high = min(vals, key=key), max(vals, key=key)
        assert cmp(low, high) < 0
        intervals[n].append((low, high))
        if n == 121:
            miss = next(m for m in range(128) if not out >> orbit(m) & 1)
            profiles[miss].append((low, high))


def merge(pairs):
    runs = []
    for low, high in sorted(pairs, key=lambda p: key(p[0])):
        if not runs or cmp(low, runs[-1][1]) >= 0:
            runs.append([low, high])
        elif cmp(high, runs[-1][1]) > 0:
            runs[-1][1] = high
    return runs


def dec(p):  # display only
    def val(x):
        return x[0] * D2 + x[1] * L1 + x[2] * L2

    if p[1] == Z:
        return float("inf")
    return (L / D) ** 0.5 * val(p[0]) / val(p[1])


if __name__ == "__main__":
    walk([(Ray(v), 15 ^ (1 << i)) for i, v in enumerate(walls[:4])], 4, 1)
    print("Chambers", sum(counts.values()), sorted(counts.items()), flush=True)
    assert sum(counts.values()) == 120582 and max(counts) == 121
    assert set(profiles) == {21, 23, 29, 47}

    # We store R/g as a pair of cubic-field numbers. Inversion R->1/R
    # acts on the stored pair (a,b) by (b,t*a), with t=g^2.
    def F(a, b, c, d=1):
        return ((a, b, c), (d, 0, 0))

    def reverse(pair):
        return [(y, times(T, x)) for x, y in pair[::-1]]

    def verify(runs, goals):
        assert len(runs) == len(goals)
        for actual, expected in zip(runs, goals):
            assert all(cmp(x, y) == 0 for x, y in zip(actual, expected))
        print([(round(dec(x), 11), round(dec(y), 11)) for x, y in runs])

    expected = {
        107: [F(-20, 13, -2), F(28, -35, 8, 14)],
        114: [F(-98, 80, -14, 7), F(0, -14, 4, 7)],
        121: [F(-147, 245, -54, 7), F(-7, 2, 0)],
    }
    for n in (100, 107, 114, 121):
        result = merge([p for j in intervals if j >= n for p in intervals[j]])
        print("At least", n, end=" ")
        verify(
            result,
            [[(Z, I), (I, Z)]] if n == 100 else [reverse(expected[n]), expected[n]],
        )
    gamma = F(-21, 56, -13, 7)
    for k, endpoints in [
        (3, [expected[121][0], F(14, -14, 3, 7)]),
        (4, [gamma, expected[121][1]]),
        (5, [gamma, F(21, -147, 41, 91)]),
    ]:
        pairs = [
            p for mask, li in profiles.items() if mask.bit_count() == k for p in li
        ]
        print("Missing size", k, end=" ")
        verify(merge(pairs), [reverse(endpoints), endpoints])
    print("All formulas verified in both axis orders.")
