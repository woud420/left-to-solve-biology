"""131072-leaf prefix tanglegram and exact optimum. Proof in README.md."""

import json
import sys
from base64 import b85encode
from itertools import pairwise
from math import comb, isqrt
from zlib import compress, decompress

D = 17
N = 1 << D
SHIFTS = (770395735, 50692187, 3023725196, 1838305650, 204020280, 528196884)
SEEDS = (
    "10000100100110110010111000000101",
    "00011000110010100000001111011001",
    "00011111001101000001011000100001",
    "10001110101010110110000001001000",
)
INFO = (
    (
        5,
        12,
        43,
        7,
        82,
        25,
        101,
        13,
        97,
        108,
        114,
        44,
        24,
        18,
        37,
        8,
        38,
        1,
        84,
        28,
        0,
        93,
        2,
        105,
        89,
        126,
        16,
        15,
        6,
        111,
        9,
    ),
    (
        26,
        98,
        33,
        75,
        49,
        19,
        86,
        61,
        117,
        125,
        66,
        127,
        100,
        60,
        76,
        104,
        35,
        68,
        36,
        91,
        52,
        119,
        42,
        107,
        123,
        72,
        58,
        116,
        62,
        99,
        80,
    ),
    (
        63,
        31,
        121,
        51,
        118,
        73,
        70,
        45,
        113,
        90,
        53,
        57,
        23,
        88,
        78,
        95,
        79,
        120,
        17,
        83,
        41,
        110,
        96,
        29,
        30,
        22,
        71,
        122,
        67,
        54,
        48,
    ),
    (
        40,
        59,
        124,
        3,
        112,
        34,
        64,
        56,
        69,
        47,
        65,
        92,
        102,
        50,
        81,
        55,
        20,
        87,
        74,
        4,
        115,
        27,
        77,
        32,
        39,
        109,
        85,
        103,
        94,
        21,
        46,
    ),
)


def require(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")


def bit(x, i):
    return (x >> i) & 1


def walsh(m, j):
    return sum(((x & j).bit_count() & 1) << x for x in range(m))


def span(basis):
    words = [0]
    for b in basis:
        words += [w ^ b for w in words]
    return words


def dual(rows, m):
    """Reduced binary equations and the nullspace basis for free coordinates."""
    rows = list(rows)
    pivots = []
    free = []
    for i in range(m):
        j = len(pivots)
        h = next((k for k in range(j, len(rows)) if bit(rows[k], i)), None)
        if h is None:
            free.append(i)
            continue
        rows[j], rows[h] = rows[h], rows[j]
        for k in range(len(rows)):
            if k != j and bit(rows[k], i):
                rows[k] ^= rows[j]
        pivots.append(i)
    require(len(pivots) == len(rows))
    vectors = [
        (1 << j) + sum(bit(row, j) << k for row, k in zip(rows, pivots)) for j in free
    ]
    return vectors, free


def transform(A):
    h = 1
    while h < len(A):
        for start in range(0, len(A), 2 * h):
            for i in range(start, start + h):
                x, y = A[i], A[i + h]
                A[i], A[i + h] = x + y, x - y
        h *= 2
    return A


def linear(m, b):
    if m == 16:
        basis, _ = dual([walsh(m, j) for j in (1, 2, 4)], m)
    else:
        require(m == 32)
        basis = [(1 << m) - 1] + [walsh(m, 1 << j) for j in range(5)] + list(SHIFTS)
    checks, free = dual(basis, m)
    C = span(basis)
    columns = [w for w in C if not w & 1]
    full = (1 << m) - 1
    require(len(columns) == b and set(columns + [w ^ full for w in columns]) == set(C))
    fourier = [
        sum(
            (-1) ** i * comb(r, i) * comb(m - r, j) * abs(m - 2 * (i + j))
            for i in range(r + 1)
            for j in range(m - r + 1)
        )
        for r in range(m + 1)
    ]
    spectrum = [fourier[w.bit_count()] for w in span(checks)]
    scores = transform(spectrum)
    value = max(scores)
    j = scores.index(value)
    x = sum(bit(j, k) << i for k, i in enumerate(free))
    best, rem = divmod(value, 2 * len(scores))
    require(rem == 0)
    return columns, best, x


def ternary_check(rows):
    # Four pairwise disjoint sets of 31 coordinates determine a codeword.
    used = set()
    for info in INFO:
        require(len(info) == len(set(info)) == 31 and used.isdisjoint(info))
        used.update(info)
        basis = [row[:] for row in rows[:31]]
        for h, i in enumerate(info):
            j = next(k for k in range(h, 31) if basis[k][i] % 3)
            basis[h], basis[j] = basis[j], basis[h]
            if basis[h][i] % 3 == 2:
                basis[h] = [-x for x in basis[h]]
            for j in range(31):
                if j != h:
                    scale = basis[j][i]
                    basis[j] = [(x - scale * y) % 3 for x, y in zip(basis[j], basis[h])]
        require(
            all(
                all(row[i] % 3 == (k == h) for k, i in enumerate(info))
                for h, row in enumerate(basis)
            )
        )
        vectors = [
            tuple(sum((x % 3 == t) << j for j, x in enumerate(row)) for t in (1, 2))
            for row in basis
        ]

        def extend(start, a, b, count, vectors=vectors):
            for k in range(start, len(vectors)):
                for c, d in (vectors[k], vectors[k][::-1]):
                    u = (a & ~(c | d)) | (c & ~(a | b)) | (b & d)
                    v = (b & ~(c | d)) | (d & ~(a | b)) | (a & c)
                    require((u | v).bit_count() >= 20)
                    if count > 1:
                        extend(k + 1, u, v, count - 1)

        extend(0, 0, 0, 4)


def frame():
    rows = [
        [1 - 2 * int(word[i ^ j]) for word in SEEDS for j in range(32)]
        for i in range(32)
    ]
    require(all(sum(row) == 24 for row in rows))
    require(all(sum(col) == 6 for col in zip(*rows)))
    norms = [transform([1 - 2 * int(x) for x in word]) for word in SEEDS]
    require(max(sum(a * a for a in freq) for freq in zip(*norms)) == 144)
    ternary_check(rows)
    require(rows[0][1] == 1)
    rows[0][1] = -1
    cols = []
    for column in zip(*rows):
        mask = sum(
            (value < 0) << (4 * i + h)
            for i, value in enumerate(column)
            for h in range(4)
        )
        for j in range(4):
            cols.append(mask ^ walsh(128, j))
    return cols, 6128, sum(1 << (4 * i + 3) for i in range(32))


def square(m, b):
    q = isqrt(m)
    require(q * q == m and m in (64, 256))
    row = sum((((i % q) & (i // q)).bit_count() & 1) << i for i in range(m))
    H = [walsh(m, i) for i in range(m)]
    if m == 64:
        return (H + [w ^ 15 for w in H]) * 8, 8 * (2 * m * q - 8 * q), row
    return H, m * q, row


def solve(k):
    m = 1 << k
    b = (N // 2) // m
    if m <= 8:
        cols = [(2 * j) & ((1 << m) - 1) for j in range(b)]
        raw = [
            sum(abs(m - 2 * (x ^ y).bit_count()) for y in cols) for x in range(1 << m)
        ]
        best = max(raw)
        row = raw.index(best)
    elif m <= 32:
        cols, best, row = linear(m, b)
    elif m == 128:
        cols, best, row = frame()
    else:
        cols, best, row = square(m, b)
    require(len(cols) == b and 0 <= row < 1 << m and all(0 <= q < 1 << m for q in cols))
    dots = [m - 2 * (row ^ y).bit_count() for y in cols]
    require(sum(map(abs, dots)) == best)
    return cols, best, bytes(bit(row, i) for i in range(m)), bytes(t < 0 for t in dots)


def match(tables):
    other = []
    for x in range(N):
        y = 0
        for l in range(D):
            k = D - 1 - l
            i = x >> (l + 1)
            h = bit(tables[k][y], i) if k <= l else bit(tables[l][i], y)
            y = y * 2 + (bit(x, l) ^ h)
        other.append(y)
    for k in range(D + 1):
        seen = bytearray(N)
        for i, y in enumerate(other):
            j = ((i >> (D - k)) << (D - k)) + (y >> k)
            require(not seen[j])
            seen[j] = 1
    return other


def position(x, signs):
    y = 0
    for k, row in enumerate(signs):
        i = x >> (D - k)
        y = 2 * y + (bit(x, D - k - 1) ^ row[i])
    return y


def inversions(other, left, right):
    a = [-1] * N
    for i, j in enumerate(other):
        t = position(i, left)
        require(a[t] == -1)
        a[t] = position(j, right)
    require(sorted(a) == list(range(N)))
    tree = [0] * (N + 1)
    count = 0
    for i in reversed(a):
        j = i
        while j:
            count += tree[j]
            j -= j & (-j)
        j = i + 1
        while j <= N:
            tree[j] += 1
            j += j & (-j)
    return count


def packed(data):
    blob = compress(data, 9)
    require(decompress(blob) == data)
    return b85encode(blob).decode("ascii")


def report(other):
    parent = [-1] + [(j - 1) // 2 for j in range(1, 2 * N - 1)]
    if "--full" in sys.argv:
        print(json.dumps({"L": parent, "R": parent, "matching": other}))
        return
    delta = bytes(b - a for a, b in pairwise(parent))
    pairs = b"".join(x.to_bytes(3, "little") for x in other)
    data = packed(delta)
    print(
        json.dumps(
            {
                "format": "zlib then base85",
                "L_deltas": data,
                "R_deltas": data,
                "matching_u24le": packed(pairs),
            }
        )
    )


def main():
    tables, scores, s, t = zip(*(solve(k) for k in range(9)))
    left = s + t[-2::-1]
    right = s[:-1] + t[::-1]
    total = 2 * sum(scores) - scores[-1]
    other = match(tables)
    count = inversions(other, left, right)
    require(2 * count + total == comb(N, 2))
    require(total == 357760 and count == 4294755648)
    print("Block maxima", scores, "signed total", total)
    report(other)
    print(json.dumps({"interval": [str(count), str(count)]}))


if __name__ == "__main__":
    main()
