"""A rational lower bound for the ESS growth rate via coupled grid games."""

import json
from itertools import permutations

BLOCKS = 411
N = 28 * BLOCKS
MASS = 112 * BLOCKS
INDEX = 4520
MASKS = (0, 1, 4, 4, 5, 7, 13)
# Seven columns of four masses, each column listed from row 0 to row 3.
V = (
    ((0, 0, 0, 16), (0, 0, 4, 12), (0, 0, 16, 0), (0, 8, 8, 0),
     (0, 16, 0, 0), (12, 4, 0, 0), (16, 0, 0, 0)),
    ((0, 0, 0, 16), (0, 0, 4, 12), (0, 0, 16, 0), (0, 12, 4, 0),
     (0, 16, 0, 0), (12, 0, 4, 0), (16, 0, 0, 0)),
)
W = (
    ((0, 0, 0, 16), (0, 0, 4, 12), (0, 0, 16, 0), (0, 8, 8, 0),
     (0, 16, 0, 0), (14, 2, 0, 0), (14, 2, 0, 0)),
    ((0, 0, 0, 16), (0, 0, 4, 12), (0, 0, 16, 0), (0, 9, 7, 0),
     (0, 16, 0, 0), (12, 3, 1, 0), (16, 0, 0, 0)),
    ((0, 0, 0, 16), (0, 0, 4, 12), (0, 0, 16, 0), (0, 12, 4, 0),
     (0, 16, 0, 0), (14, 0, 2, 0), (14, 0, 2, 0)),
)


def payoff(i, j, penalty):
    """Entry of the symmetric integer game on strategies 0 through N-1."""
    def features(index):
        block, cell = divmod(index, 28)
        column, row = divmod(cell, 4)
        out = {(block, column): 16}
        if row < 3:
            out[block, 7 + row] = 28
        if MASKS[column] >> row & 1:
            out[BLOCKS, 0] = 4 * INDEX + 2
        return out

    a, b = features(i), features(j)
    rhs_norm = BLOCKS * (7 * 16**2 + 3 * 28**2) + (4 * INDEX + 2)**2
    gram = (MASS**2 * len(a.keys() & b.keys())
            - MASS * (sum(a.values()) + sum(b.values())) + rhs_norm)
    return MASS**2 * (i == j) - penalty * gram


def verify_shape(columns, size):
    assert all(sum(c) == 16 for c in columns)
    assert all(sum(r) == 28 for r in zip(*columns))
    assert all(x >= 0 for c in columns for x in c)
    assert sum(x > 0 for c in columns for x in c) == size
    # Grow the component of the last row while solving the edge equations.
    rows, cols = {3: 0}, {}
    for _ in range(11):
        for j, c in enumerate(columns):
            for i, x in enumerate(c):
                if x and i in rows:
                    cols[j] = x - rows[i]
                if x and j in cols:
                    rows[i] = x - cols[j]
    assert len(rows) == 4 and len(cols) == 7 and rows[3] == 0
    for j, c in enumerate(columns):
        for i, x in enumerate(c):
            v = rows[i] + cols[j]
            assert (v == x if x else v >= 1)


def catalog(shapes, size, residue, labels=None):
    profiles = set()
    for shape in shapes:
        verify_shape(shape, size)
        for p in permutations(range(4)):
            profiles.add(tuple(sorted(tuple(c[i] for i in p) for c in shape)))

    hist = [0] * 29
    seen = set()
    for profile in profiles:
        for columns in set(permutations(profile)):
            value = sum(x for j, c in enumerate(columns)
                        for i, x in enumerate(c) if MASKS[j] >> i & 1)
            if size == 10:
                assert value % 4 == 0
            if value % 4 != residue:
                continue
            bits = sum(1 << (4 * j + i) for j, c in enumerate(columns)
                       for i, x in enumerate(c) if x)
            assert bits not in seen
            seen.add(bits)
            hist[value // 4] += 1
            if labels is not None:
                labels.setdefault(value // 4, []).append(bits)
    while not hist[-1]:
        hist.pop()
    return hist


def supports(ordinary, exceptional):
    """Lazy enumeration, one 28-bit subset per grid in order."""
    def visit(at, chosen, left, prefix):
        if at == BLOCKS:
            if left == 0:
                yield tuple(prefix)
            return
        buckets = exceptional if at == chosen else ordinary
        for j in sorted(buckets):
            if not 0 <= left - j <= 22 * (BLOCKS - at - 1):
                continue
            for mask in buckets[j]:
                prefix.append(mask)
                yield from visit(at + 1, chosen, left - j, prefix)
                prefix.pop()

    for chosen in range(BLOCKS):
        yield from visit(0, chosen, INDEX, [])


def count(v, w):
    # F = V^(k-1), hence V F' = (k-1) V' F.
    f = [v[0] ** (BLOCKS - 1)]
    for d in range(1, INDEX + 1):
        num = sum((BLOCKS * j - d) * v[j] * f[d - j]
                  for j in range(1, min(d + 1, len(v))))
        x, remainder = divmod(num, d * v[0])
        assert not remainder and x >= 0
        f.append(x)
    return BLOCKS * sum(c * f[INDEX - j] for j, c in enumerate(w))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ordinary, exceptional = {}, {}
    v = catalog(V, 10, 0, ordinary)
    w = catalog(W, 11, 2, exceptional)
    assert sum(v) == 80640 and sum(w) == 53280
    print("V", v)
    print("W", w)
    r = 10 * BLOCKS + 1
    sample = next(supports(ordinary, exceptional))
    assert len(sample) == BLOCKS and sum(m.bit_count() for m in sample) == r
    h = 110 * r
    penalty = 1 + h**2 + 2 * h**3 * MASS
    assert penalty > h**2 and 2 * h * h**2 * MASS < penalty - h**2
    assert payoff(0, N - 1, penalty) == payoff(N - 1, 0, penalty)
    print("dimension", N, "penalty", penalty, "support size", r)
    total = count(v, w)
    assert total > 80640**BLOCKS
    assert total**24 > 15120**N
    print("supports", total)
    lo = 1497106982496
    assert lo**N < total * 10**(12 * N) < (lo + 1)**N
    print(json.dumps({"interval": ["1.497106982496", "1.497106982497"]}))


if __name__ == "__main__":
    main()
