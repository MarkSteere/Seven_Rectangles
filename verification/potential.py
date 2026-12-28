"""Optional check of Section 3. Only the hand proof is needed for the theorem."""

from itertools import permutations, combinations


def phi(state):
    low, b, c, d, high = sorted(state)
    inversions = sum(x > y for x, y in combinations(state, 2))
    bonus = state[0] == high and d == low + 3
    return b + c + d - inversions + int(bonus)


def moves(a):
    # Include all corners, even ones with impossible final spread.
    for i in range(5):
        yield (a[:i] + (a[i] + 7,) + a[i + 1 :], 0)
    # Exchange at rank two, allowing some additional replacements as well.
    for x in range(a[0] + 1, 14):
        if all((x - t) % 7 != 0 for t in a[1:]):
            yield ((x,) + a[1:], 0)
    # Rank three uses the complementary four labels immediately before the swap.
    tail = {x % 7 for x in a[1:]}
    block = any(tail == {(i + j) % 7 for j in range(4)} for i in range(7))
    for i in range(4):
        if a[i] > a[i + 1]:
            yield (a[:i] + (a[i + 1], a[i]) + a[i + 2 :], int(i != 0 or not block))


n = m = 0
# The active normal indices of rectangles span at most 13. We may translate
# both lists by the negative of the old minimum without changing any gain.
for a in permutations(range(14), 5):
    if 0 not in a or len({x % 7 for x in a}) < 5:
        continue
    n += 1
    v = phi(a)
    for b, c in moves(a):
        m += 1
        if phi(b) - v < c:
            raise ValueError((a, b, c))
print(n, "states and", m, "moves verified.")
