"""Local upper bound at Claude's Family C. Python 3.10+, integers only.

Use the table in Section 5, sorted by increasing T, in units where the half-side
is 115. For each rectangle allow a rotation of at most 1/72 radian and require
the center displacement plus the maximum half-side change to be at most 2.
For the proof of the reduction, see Local_117.md. All included cases are
necessary conditions. The search deliberately ignores further constraints.
"""

from itertools import combinations, product

# (X, Y, T), sorted by angle. Original row IDs in order are 7,6,5,1,3,2,4.
ROWS = [
    (15, -31, 34),
    (-14, -51, 36),
    (-13, -20, 57),
    (-1, -21, 66),
    (-4, -28, 76),
    (-29, -7, 97),
    (5, -9, 100),
]


def triples():
    normal, offset, scale = [], [], []
    for quarter in range(4):
        for x, y, t in ROWS:
            u, v, w = 109**2 - t**2, 218 * t, 109**2 + t**2
            for _ in range(quarter):
                u, v = -v, u
            normal.append((u, v))
            offset.append(u * x + v * y + 115 * w)
            scale.append(w)

    def det(i, j):
        return normal[i][0] * normal[j][1] - normal[j][0] * normal[i][1]

    for i in range(28):
        j = (i + 1) % 28
        if 36 * det(i, j) <= scale[i] * scale[j]:
            raise ValueError("insufficient angular separation")
    out = {}
    for i in range(28):
        for a, b in combinations(range(1, 14), 2):
            j, k = (i + a) % 28, (i + b) % 28
            A, B, C = det(j, k), det(i, k), det(i, j)
            if min(A, B, C) <= 0:
                raise ValueError("wrong cyclic order")
            F = A * offset[i] - B * offset[j] + C * offset[k]
            W = A * scale[i] + B * scale[j] + C * scale[k]
            out[i, j, k] = (len(out) + 1, F, W)
    return out


def choices(tab):
    """Yield a mask and the signed triple IDs required by one side choice."""
    for m in range(1, 127):
        inside = [i for i in range(28) if (m >> (i % 7)) & 1]
        excluded = [i for i in range(7) if not ((m >> i) & 1)]
        for outside in product(*(range(i, 28, 7) for i in excluded)):
            if not any(all((j - i) % 28 < 14 for j in outside) for i in outside):
                continue
            signs = []
            for i, j, k in product(inside, outside, inside):
                if (i, j, k) in tab:
                    number, F, W = tab[i, j, k]
                    if F <= -5 * W:
                        break
                    signs.append(number)
            else:
                for i, j, k in product(outside, inside, outside):
                    if (i, j, k) in tab:
                        number, F, W = tab[i, j, k]
                        if F >= 5 * W:
                            break
                        signs.append(-number)
                else:
                    yield m, signs


def indices(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits -= bit


def feasible(cases, target):
    # One row per mask, one bit per choice. Two choices are incompatible
    # if they request opposite strict signs for at least one triple.
    rows, signed = [0] * 128, {}
    for i, (m, signs) in enumerate(cases):
        rows[m] |= 1 << i
        for h in signs:
            signed[h] = signed.get(h, 0) | (1 << i)
    rows = [r for r in rows if r]
    print(len(cases), "choices across", len(rows), "nontrivial masks")
    conflict = []
    for m, signs in cases:
        bits = 0
        for h in signs:
            bits |= signed.get(-h, 0)
        conflict.append(bits)
    calls = 0

    def search(rows, slack):
        # slack is the number of rows we are still allowed to omit.
        nonlocal calls
        calls += 1
        active, single = 0, 0
        for r in rows:
            if not r:
                slack -= 1
                if slack < 0:
                    return False
            else:
                active |= r
                if r.bit_count() == 1:
                    single |= r
        # A row with a conflict-free choice can already be satisfied.
        work = [r for r in rows if r and all(active & conflict[i] for i in indices(r))]
        if not work:
            return True

        # Branch on a singleton with many conflicts, or else a smallest row.
        def priority(r):
            if r.bit_count() > 1:
                return (-r.bit_count(), 0)
            c = conflict[r.bit_length() - 1]
            return ((c & single).bit_count(), (c & active).bit_count())

        r = max(work, key=priority)
        work.remove(r)
        for i in indices(r):
            allow = ~conflict[i]
            if search([s & allow for s in work], slack):
                return True
        return slack > 0 and search(work, slack - 1)

    answer = search(rows, len(rows) - target)
    print(calls, "nodes examined")
    return answer


if __name__ == "__main__":
    data = list(choices(triples()))
    if feasible(data, 116):
        raise ValueError("the test did not establish the bound")
    print("At most 115 nontrivial patterns, hence at most 117 in total.")
