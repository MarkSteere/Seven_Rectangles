"""Exact lower-bound certificate from 28 vertical lines. Run with Python 3."""

from fractions import Fraction

# (X, Y, T, A, B) in the integer coordinates of Section 4.
rows = [
    (3, 1, 10, 24, 27),
    (-2, -1, 17, 24, 27),
    (0, -1, 7, 27, 24),
    (-1, 2, 4, 24, 27),
    (0, 4, 13, 27, 24),
    (4, -2, 23, 27, 24),
    (4, 3, 1, 27, 24),
]
# Ten times the x-coordinates in this scaled plane.
cuts = [
    -305,
    -278,
    -250,
    -240,
    -230,
    -220,
    -215,
    -190,
    -180,
    -150,
    -100,
    -70,
    -50,
    -45,
    -35,
    0,
    40,
    75,
    100,
    160,
    175,
    190,
    200,
    210,
    270,
    290,
    295,
    305,
]
seen = {0}
for t in cuts:
    x = Fraction(t, 10)
    crossings = []
    for i, (X, Y, T, A, B) in enumerate(rows, 1):
        u, v, w = 729 - T * T, 54 * T, 729 + T * T
        # Along x fixed, each of the two side pairs imposes an interval on y.
        h, k = Y - u * (x - X) / v, Y + v * (x - X) / u
        r, s = Fraction(w * A, v), Fraction(w * B, u)
        lo, hi = max(h - r, k - s), min(h + r, k + s)
        if lo == hi:
            raise ValueError("A line passes through an extremal corner")
        if lo < hi:
            crossings.extend([(lo, i), (hi, i)])
    if len(set(y for y, i in crossings)) != len(crossings):
        raise ValueError("Coincident boundary heights")
    labels = [i for y, i in sorted(crossings)]
    print(x, "".join(map(str, labels)))
    mask = 0
    for i in labels:
        mask ^= 1 << (i - 1)
        seen.add(mask)
print(len(seen), "patterns witnessed on the chosen lines.")
print("Missing masks", sorted(set(range(128)) - seen))
if set(range(128)) - seen != {52, 56, 70, 78, 84, 85, 99}:
    raise ValueError("Vertical certificate does not match the paper")
