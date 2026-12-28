"""A five-crossing proof throughout the open sevenfold window. Python 3.

The endpoint conjectures and the 50 by 56 example are due to Claude.
The interpolations and five-crossing certificates are due to Astra.
Only integers are used. All side indices below are taken modulo 28.
Side m has outward normal at m*pi/14 and offset eta[m%4]. Its owner
has label m%7. The unrotated rectangle is [-eta2,eta0] x [-eta1,eta3].
"""


# Elements of Z[g] are coefficient tuples in increasing degree,
# where g=2*cos(pi/14), the largest root of x^6-7*x^4+14*x^2-7.
def check(ok):
    if not ok:
        raise ArithmeticError("Certificate failed")


def add(*args):
    return tuple(map(sum, zip(*args)))


def mul(p, q):
    c = [0] * 11
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            c[i + j] += x * y
    for j in range(10, 5, -1):
        c[j - 2] += 7 * c[j]
        c[j - 4] -= 14 * c[j]
        c[j - 6] += 7 * c[j]
    return tuple(c[:6])


def scalar(n, p):
    return tuple(n * x for x in p)


# Isolating interval. The polynomial is strictly increasing on [1.9,2].
D = 10**18
lo = 1949855824363647214
hi = lo + 1


def poly(t):
    return t**6 - 7 * t**4 * D**2 + 14 * t**2 * D**4 - 7 * D**6


check(19 * D < 10 * lo and hi < 2 * D and poly(lo) < 0 < poly(hi))


def sign(p):
    if not any(p):
        return 0
    # Endpoints of a rational enclosure, both scaled by D^5.
    if sum(c * (lo if c > 0 else hi) ** j * D ** (5 - j) for j, c in enumerate(p)) > 0:
        return 1
    check(
        sum(c * (hi if c > 0 else lo) ** j * D ** (5 - j) for j, c in enumerate(p)) < 0
    )
    return -1


def f(a, b=0, c=0):
    return (a, 0, b, 0, c, 0)


def gf(a, b=0, c=0):
    return (0, a, 0, b, 0, c)


# C[j]=2*cos(j*pi/14). Thus s(j)=2*sin(j*pi/14).
C = [f(2), gf(1)]
for i in range(2, 28):
    C.append(add(mul(gf(1), C[-1]), scalar(-1, C[-2])))


def s(j):
    return C[(7 - j) % 28]


# Coordinates are homogeneous. L and R below are each scaled by 7.
L = [f(-126, 210, -46), gf(-322, 504, -110), f(140, -210, 46), gf(28, -14, 2)]
R = [f(-56, 70, -14), gf(0, -14, 4), f(70, -70, 14), gf(-98, 42, -4)]
rho7 = [gf(-147, 245, -54), gf(-49, 14)]
for E, r, k in [(L, rho7[0], 1091723088), (R, rho7[1], 1177470105)]:
    check(add(E[0], E[2]) == f(14) and add(E[1], E[3]) == scalar(2, r))
    check(sign(add(scalar(10**9, r), f(-7 * k))) > 0)
    check(sign(add(scalar(10**9, r), f(-7 * (k + 1)))) < 0)
    check(all(sign(h) > 0 for h in E))


# At the intersection of side lines a,b, multiply the slack of line c
# by 2*sin((b-a)*pi/14), accounting for its sign. The result is linear
# in the offsets. The comparisons are hence valid along an interpolation
# whenever they hold strictly at the included end and weakly at the other.
def signs(E, a, b):
    den = s(b - a)
    sd = sign(den)
    check(sd != 0)
    return [
        sd
        * sign(
            add(mul(E[c % 4], den), mul(E[a % 4], s(c - b)), mul(E[b % 4], s(a - c)))
        )
        for c in range(28)
    ]


# Each row lists the crossing pair, then the indices of violated sides.
common = [
    (0, 2, {26, 27}),
    (0, 5, {1, 2, 3, 4, 6}),
    (0, 25, {24, 26, 27}),
    (0, 26, {2}),
]
extra = [(2, 7, {3, 4, 6}), (2, 3, {4, 6, 7})]
missing = [{0, 2, 4}, {0, 2, 3, 4}]


def shifts(labels):
    return {sum(1 << ((j + i) % 7) for j in labels) for i in range(7)}


def verify(E, inner, branch):
    P = list(map(f, inner))
    found = {0, 127}
    for a, b, negative in common + [extra[branch]]:
        weak, strict = signs(E, a, b), signs(P, a, b)
        for c in range(28):
            want = 0 if c in {a, b} else -1 if c in negative else 1
            check(strict[c] == want and weak[c] in (0, want))
        check(a % 7 != b % 7)
        excluded = {j % 7 for j in negative}
        check(a % 7 not in excluded and b % 7 not in excluded)
        # Four sectors realize four choices for the two crossing owners.
        inside = set(range(7)) - excluded
        for drop in [set(), {a % 7}, {b % 7}, {a % 7, b % 7}]:
            found.update(shifts(inside - drop))
    check(set(range(128)) - found == shifts(missing[branch]))
    return len(found)


if __name__ == "__main__":
    # Normalize by the short half-length before linear interpolation.
    for d, k, P, Q in [
        (50, 56, [54, 60, 46, 52], [55, 60, 45, 52]),
        (100, 113, [108, 121, 92, 105], [109, 121, 91, 105]),
    ]:
        for X in [P, Q]:
            check(X[0] + X[2] == 2 * d and X[1] + X[3] == 2 * k and min(X) > 0)
        print(
            "Left endpoint excluded through %d/%d included:" % (k, d), verify(L, P, 0)
        )
        print(
            "%d/%d included through right endpoint excluded:" % (k, d), verify(R, Q, 1)
        )
