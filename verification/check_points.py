"""Verify explicit point witnesses for all examples. Python 3.10+, no dependencies.

Each CSV row gives a mask and its witness (x/q,y/q) as mask,x,y,q.
"""

import csv
from collections import Counter
from pathlib import Path
from data import A, B, SIX, SEVEN


def slacks(d, row, x, y, q):
    X, Y, t, a, b = row
    u, v, w = d * d - t * t, 2 * d * t, d * d + t * t
    dx, dy = x - q * X, y - q * Y
    normal, along = u * dx + v * dy, -v * dx + u * dy
    return (
        q * a * w - normal,
        q * a * w + normal,
        q * b * w - along,
        q * b * w + along,
    )


def check(filename, family, wanted):
    d, rows = family
    seen = set()
    with Path(__file__).with_name(filename + ".csv").open() as f:
        records = csv.reader(f)
        next(records)
        for r in records:
            m, x, y, q = map(int, r)
            if not (0 <= m < 2 ** len(rows) and q > 0 and m not in seen):
                raise ValueError((filename, r))
            for i, s in enumerate(rows):
                v = min(slacks(d, s, x, y, q))
                if v == 0 or (v > 0) != bool(m & (1 << i)):
                    raise ValueError((filename, m, i + 1, v))
            seen.add(m)
    if len(seen) != wanted:
        raise ValueError((filename, len(seen)))
    freq = Counter(m.bit_count() for m in seen)
    print(
        filename,
        len(seen),
        "strict witnesses by size",
        [freq[j] for j in range(len(rows) + 1)],
    )
    print("Missing masks", sorted(set(range(2 ** len(rows))) - seen))


if __name__ == "__main__":
    for name, F, n in [
        ("six", SIX, 64),
        ("seven", SEVEN, 117),
        ("A", A, 121),
        ("B", B, 121),
    ]:
        check(name, F, n)
    print("All witness tests passed.")
