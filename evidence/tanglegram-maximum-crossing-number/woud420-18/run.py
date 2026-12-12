"""Exact crossing minimum on a 32 by 128 grid with three matches per cell."""

import json
import sys
from base64 import b85encode
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import comb
from zlib import compress, decompress

import numpy as np

A, B = 32, 128
N = 3 * A * B
WORDS = (
    "23314114432252521120203021005400",
    "22500132124152023432151221002231",
    "30245003002340450120151124345003",
    "24221125502002103502343114302241",
)
PERMS = tuple(permutations(range(3)))
GENERATORS = {
    16: (63884, 56786, 4740, 26144, 43552),
    32: (660049918, 1584546464, 3152949408),
}


def require(test):
    if not test:
        raise ArithmeticError("certificate mismatch")


def bit(x, i):
    return (x >> i) & 1


def walsh(m, j):
    return sum(((i & j).bit_count() & 1) << i for i in range(m))


def hadamard():
    squares = {x * x % 11 for x in range(1, 11)}
    rows = [[1] * 12] + [
        [1] + [1 if (j - i) % 11 in squares else -1 for j in range(11)]
        for i in range(11)
    ]
    require(
        all(
            sum(a * b for a, b in zip(r, s)) == 12 * (i == j)
            for i, r in enumerate(rows)
            for j, s in enumerate(rows)
        )
    )
    return rows


@cache
def columns(k):
    m, b = 1 << k, N >> (k + 1)
    if m <= 8:
        masks = [(j % (1 << (m - 1))) << 1 for j in range(b)]
    elif m == 64:
        H = hadamard()
        masks = [
            sum(
                ((H[i][j] < 0) ^ bit(walsh(8, t), u)) << (8 * i + u)
                for i in range(8)
                for u in range(8)
            )
            for j in range(12)
            for t in range(8)
        ]
    else:
        *basis, u, v = GENERATORS[m]
        shifts = [0]
        for h in basis:
            shifts += [x ^ h for x in shifts]
        masks = [
            walsh(m, j) ^ h ^ z for h in shifts for z in (0, u, v) for j in range(m)
        ]
    require(len(masks) == b and 0 <= min(masks) <= max(masks) < 1 << m)
    return tuple(masks)


def bottom(depth, bundle, other):
    w = 0
    for k in reversed(range(depth)):
        c = (bundle << (depth - 1 - k)) + w
        row = other >> (depth - k)
        w = 2 * w + (bit(other, depth - 1 - k) ^ bit(columns(k)[c], row))
    return w


def matches():
    left = [[bottom(7, c, j) for j in range(B)] for c in range(3 * A)]
    right = [[bottom(5, c, i) for i in range(A)] for c in range(3 * B)]
    for depth, tables in ((7, left), (5, right)):
        for row in tables:
            for k in range(depth + 1):
                boxes = {(i >> (depth - k), w >> k) for i, w in enumerate(row)}
                require(len(boxes) == 1 << depth)
    partners = [None] * N
    for i in range(A):
        for j in range(B):
            h, t = divmod(j, A)
            perm = PERMS[int(WORDS[h][i ^ t])]
            for c, e in enumerate(perm):
                x, y = 3 * i + c, 3 * j + e
                partners[B * x + left[x][j]] = A * y + right[y][i]
    require(sorted(partners) == list(range(N)))
    return partners


def middle():
    matrices = []
    for p in PERMS:
        h = [0] * 4
        for i in range(3):
            for j in range(i + 1, 3):
                h[2 * i + min(p[i], p[j])] += 1 if p[i] < p[j] else -1
        matrices.append(h)

    def transform(word, r):
        rows = [matrices[int(c)] for c in word]
        return tuple(
            sum((-1) ** ((r & t).bit_count()) * x for t, x in enumerate(col))
            for col in zip(*rows)
        )

    p, q = 46, 22
    weights = ((12, 6), (10, 8), (10, 6), (10, 6))
    s, t = 0, 0
    for w, (u, v) in zip(WORDS, weights, strict=True):
        a, b, c, d = transform(w, 0)
        require((a + c, b + d) == (u, v))
        s += a + b
        t += c + d
    require((s, t) == (p, q))
    for r in range(A):
        x, y, z = p, 0, q
        for w, (u, v) in zip(WORDS, weights):
            a, b, c, d = transform(w, r)
            x -= Fraction(a * a, u) + Fraction(b * b, v)
            y -= Fraction(a * c, u) + Fraction(b * d, v)
            z -= Fraction(c * c, u) + Fraction(d * d, v)
        require(x >= 0 and z >= 0 and x * z >= y * y)
    return A * (p + q)


def exhaustive(m, cols):
    full = (1 << m) - 1
    signed = set(cols) | {x ^ full for x in cols}
    require(len(signed) == 2 * len(cols) and 0 in signed)
    group = {x for x in signed if all(x ^ y in signed for y in signed)}
    free = []
    for i in range(m):
        if any(bit(x, i) for x in group):
            group = {x for x in group if not bit(x, i)}
        else:
            free.append(i)
    require(group == {0} and len(free) == (8 if m == 16 else 25))

    signs = np.array(
        [[1 - 2 * bit(x, i) for x in cols] for i in range(m)], dtype=np.int8
    )
    fixed = [i for i in range(m) if i not in free]

    def partial(ix):
        flags = np.arange(1 << len(ix))[:, None] >> np.arange(len(ix))
        return (1 - 2 * (flags & 1)).astype(np.int8) @ signs[ix]

    mid = len(free) // 2
    lo = partial(free[:mid]) + signs[fixed].sum(axis=0, dtype=np.int8)
    hi = partial(free[mid:])
    best, mask = -1, 0
    for i in range(0, len(lo), 16):
        values = np.abs(lo[i : i + 16, None, :] + hi[None, :, :]).sum(
            axis=2, dtype=np.int16
        )
        if int(values.max()) > best:
            best = int(values.max())
            k, j = map(int, np.unravel_index(values.argmax(), values.shape))
            code = i + k + (j << mid)
            mask = sum(bit(code, b) << r for b, r in enumerate(free))
    return best, mask


def block(k):
    m, cols = 1 << k, columns(k)
    if m <= 8:
        best = max(
            sum(abs(m - 2 * (x ^ y).bit_count()) for y in cols) for x in range(1 << m)
        )
        mask = 0
    elif m == 64:
        best = 8 * len(cols)
        mask = sum(walsh(8, i) << (8 * i) for i in range(8))
    else:
        best, mask = exhaustive(m, cols)
    dots = [m - 2 * (mask ^ y).bit_count() for y in cols]
    require(sum(map(abs, dots)) == best)
    return best, mask, sum((x < 0) << j for j, x in enumerate(dots))


def order(d, e, top, lower):
    def position(x):
        bundle, w = divmod(x, 1 << e)
        i, c = divmod(bundle, 3)
        p, z = 0, 0
        for k in range(d):
            prefix = i >> (d - k)
            p = 2 * p + (bit(i, d - 1 - k) ^ bit(top[k], prefix))
        for k in range(e):
            col = (bundle << k) + (w >> (e - k))
            z = 2 * z + (bit(w, e - 1 - k) ^ bit(lower[e - 1 - k], col))
        return ((3 * p + c) << e) + z

    ranks = list(map(position, range(N)))
    require(sorted(ranks) == list(range(N)))
    return ranks


def crossing_count(partners, top, lower):
    left = order(5, 7, top, lower)
    right = order(7, 5, top, lower)
    seq = [None] * N
    for i, j in enumerate(partners):
        seq[left[i]] = right[j]
    tree = [0] * (N + 1)
    result = 0
    for j in reversed(seq):
        p = j
        while p:
            result += tree[p]
            p -= p & -p
        p = j + 1
        while p <= N:
            tree[p] += 1
            p += p & -p
    return result


def newick(i, n, size):
    if n == 1:
        return str(i)
    h = size if n == 3 * size else n // 2
    return f"({newick(i, h, size)},{newick(i + h, n - h, size)})"


def pack(raw):
    value = compress(raw, 9)
    require(decompress(value) == raw)
    return b85encode(value).decode("ascii")


def main():
    partners = matches()
    center = middle()
    scores, top, lower = zip(*(block(k) for k in range(7)))
    require(scores == (6144, 3072, 2304, 1680, 1224, 936, 768) and center == 2176)
    answer = crossing_count(partners, top, lower)
    require(2 * answer == comb(N, 2) - sum(scores[:5]) - sum(scores) - center)
    left, right = (newick(0, N, s) + ";" for s in (B, A))
    if "--full" in sys.argv:
        data = {"L": left, "R": right, "matching": partners}
    else:
        data = {
            "L85": pack(left.encode()),
            "R85": pack(right.encode()),
            "matching85": pack(b"".join(i.to_bytes(2, "little") for i in partners)),
        }
    print(
        json.dumps(
            {**data, "left_top": scores[:5], "right_top": scores, "middle": center}
        )
    )
    print(json.dumps({"interval": [str(answer)] * 2}))


if __name__ == "__main__":
    main()
