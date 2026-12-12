"""Exact CTLN obstructions for equal activity, regularity and small orders."""

import json
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, gcd, lcm

# Row i of the missing adjacency has its set bits at the missing sources.
A10 = (960, 792, 210, 101, 897, 23, 658, 554, 108, 300)
A11 = (1824, 1665, 240, 291, 1155, 1794, 147, 553, 86, 92, 332)
B11 = (1856, 1808, 240, 519, 1601, 139, 1410, 27, 60, 228, 300)


def from_masks(masks):
    n = len(masks)
    assert all(0 <= a < 1 << n for a in masks)
    return [[j for j in range(n) if (a >> j) & 1] for a in masks]


def regular49():
    rows = [[] for _ in range(49)]
    sizes = [3, 2, 2]
    v = [0, 1, 3]
    off = [0, 1, 2, 2, 0, 1, 0]
    same = {
        (0, 0): [1, 2, 0],
        (1, 0): [1, 0],
        (2, 0): [2, 0],
        (0, 1): [0, 1, 1],
        (0, 2): [0, 1, 1],
        (1, 2): [1, 0],
        (2, 1): [0, 1],
    }

    def base(p, j):
        return 7 * p + [0, 3, 5][j]

    for p, j in product(range(7), range(3)):
        blank = []
        used = [0] * sizes[j]
        for q, i in product(range(7), range(3)):
            if off[(p + v[j] - q - v[i]) % 7] != j:
                continue
            if p != q:
                blank.append((q, i))
                continue
            for a, b in enumerate(same[i, j]):
                rows[base(q, i) + a].append(base(p, j) + b)
                used[b] += 1
        # For each remaining read the whole target site reads one source.
        for bits in product(range(sizes[j]), repeat=len(blank)):
            if all(
                used[b] + sum(sizes[i] for (_, i), u in zip(blank, bits) if u == b) == 7
                for b in range(sizes[j])
            ):
                break
        else:
            raise AssertionError("cannot balance source")
        for (q, i), b in zip(blank, bits):
            for a in range(sizes[i]):
                rows[base(q, i) + a].append(base(p, j) + b)
    return rows


def check_graph(N, d, regular):
    n = len(N)
    assert d > 0 and all(
        len(row) == len(set(row)) == d
        and i not in row
        and min(row) >= 0
        and max(row) < n
        for i, row in enumerate(N)
    )
    assert all(sum(j in row for row in N) == d for j in range(n)) == regular


def matrix(N):
    n = len(N)
    return [[int(j in row) for j in range(n)] for row in N]


def charpoly(A):
    n = len(A)
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    traces = [0]
    coeff = [1]
    for k in range(1, n + 1):
        columns = list(zip(*U))
        U = [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in A]
        traces.append(sum(U[i][i] for i in range(n)))
        q, r = divmod(-sum(coeff[k - i] * traces[i] for i in range(1, k + 1)), k)
        assert r == 0
        coeff.append(q)
    return coeff


def multiply(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for i, y in enumerate(b):
            out[i + j] += x * y
    return out


def minors(a):
    n = len(a) - 1
    H = [
        [a[j] if 0 <= (j := 2 * k + 1 - i) <= n else 0 for k in range(n)]
        for i in range(n)
    ]
    prev = 1
    pivots = []
    for i in range(n):
        p = H[i][i]
        pivots.append(p)
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                H[j][k], r = divmod(p * H[j][k] - H[j][i] * H[i][k], prev)
                assert not r
        prev = p
    return pivots


def verify(N, eps, t):
    delta = (t - 1) * eps
    assert 0 < eps < delta / (1 + delta)
    n = len(N)
    D = lcm(eps.denominator, delta.denominator)
    A = [
        [
            -D if i == j else -D - int(D * delta) if j in row else -D + int(D * eps)
            for j in range(n)
        ]
        for i, row in enumerate(N)
    ]
    activity = F(-D, sum(A[0]))
    assert activity > 0 and all(sum(row) * activity == -D for row in A)
    p = charpoly(A)
    assert p[0] == 1 and p[1] == D * n and min(minors(p)) > 0
    print(
        "order",
        n,
        "weights",
        eps,
        delta,
        "activity",
        activity,
        "positive Hurwitz minors",
        n,
    )


def hurwitz(a):
    """Routh array with exact positive row rescalings."""
    n = len(a) - 1
    x = a[::2] + [0]
    y = a[1::2] + [0, 0]
    for j in range(n):
        if y[0] <= 0:
            return False
        if j == n - 1:
            return True
        b = [y[0] * x[k] - x[0] * y[k] for k in range(1, 1 + (n - j) // 2)]
        g = gcd(*b)
        if g > 1:
            b = [v // g for v in b]
        x, y = y, b + [0, 0]
    raise AssertionError


def spectra(n, t):
    """Necessary conditions on C(X) = det(X I + N)/(X+d)."""
    m = n - 1
    coeffs = []
    powers = [t**j for j in range(m + 1)]
    shifts = [[comb(m - j, k - j) * powers[j] for j in range(k)] for k in range(m + 1)]
    weights = [
        [comb((m + ((m - k) % 2) - j) // 2, (k - j) // 2) for j in range(k + 1)]
        for k in range(m + 1)
    ]

    def search(k):
        if k > m:
            coeffs.append(tuple(c))
            return
        start = sum(x * y for x, y in zip(shifts[k], c))
        scale = powers[k]
        if k == 2:
            bound = start + scale * d * d
        elif k == 3:
            bound = q[-1] * q[-2] - 1
        else:
            h = (m - k % 2) // 2
            j = k // 2
            bound = (h - j + 1) * (j - 1) * q[-2] ** 2 // ((h - j + 2) * j * q[-4])
        prev = -sum(c[j] * s[k - j] for j in range(1, k))
        for u in range((-start) // scale + 1, (bound - start) // scale + 1):
            a = prev - k * u
            if not 0 <= d**k + (-1) ** k * a <= n * d ** (k - 1):
                continue
            q.append(start + scale * u)
            if hurwitz([x * y for x, y in zip(weights[k], q)]):
                c.append(u)
                s.append(a)
                search(k + 1)
                c.pop()
                s.pop()
            q.pop()

    for d in range(1, (m - 1) // t + 1):
        q = [1, m - t * d]
        c = [1, -d]
        s = [0, d]
        search(2)
    return set(coeffs)


def regular_possible(c):
    # The derivative of det(X I + N) at -d is a sum of n equal integers.
    val = 0
    for v in c:
        val = val * c[1] + v
    return val % len(c) == 0


def full_charpoly(c):
    d = -c[1]
    return multiply([1, -d], [(-1) ** j * v for j, v in enumerate(c)])


def stable(c, t):
    # Positive scaling of the roots by the denominator of t.
    m = len(c) - 1
    a, b = t.numerator, t.denominator
    return hurwitz(
        [
            sum(
                comb(m - j, k - j) * v * a**j * b ** (k - j)
                for j, v in enumerate(c[: k + 1])
            )
            for k in range(m + 1)
        ]
    )


def sharp(options, masks, regular, lower):
    N = from_masks(masks)
    check_graph(N, 4, regular)
    lo, hi = F(lower, 10**8), F(lower + 1, 10**8)
    possible = [c for c in options if stable(c, lo)]
    assert len(possible) == 1
    c = possible[0]
    assert charpoly(matrix(N)) == full_charpoly(c)
    assert not stable(c, hi)
    print("optimal C", c, "threshold in", lo, hi)
    verify(N, F(1, 10), lo)


@cache
def choices(first, r):
    if r < 0:
        return ()
    return tuple(
        sum(1 << j for j in chosen) for chosen in combinations(range(first, 10), r)
    )


def orientations(rows):
    i = len(rows)
    if i == 10:
        yield rows
        return
    p = i - i % 2
    low = sum(1 << j for j in range(p) if not (rows[j] >> i) & 1)
    for v in choices(p + 2, 4 - low.bit_count()):
        if i == 1:
            # Normalize the signatures of future matching pairs.
            pat = [((rows[0] >> j) & 1, (v >> j) & 1) for j in range(2, 10)]
            pairs = list(zip(pat[::2], pat[1::2]))
            if any(x > y for x, y in pairs) or pairs != sorted(pairs):
                continue
        yield from orientations(rows + [low + v])


def exclude10(options):
    assert len(options) == 3
    targets = [full_charpoly(c) for c in options]
    assert all(p[1:4] == [0, 0, -29] for p in targets)
    seen = short = 0
    for a in orientations([]):
        seen += 1
        cols = [1023 ^ row ^ (3 << (j - j % 2)) for j, row in enumerate(a)]
        tr3 = sum(
            (a[j] & cols[i]).bit_count()
            for i in range(10)
            for j in range(10)
            if (a[i] >> j) & 1
        )
        if tr3 != 87:
            continue
        short += 1
        assert charpoly(matrix(from_masks(a))) not in targets
    print("regular orientations", seen, "with trace of cube 87", short)
    assert (seen, short) == (124167, 23374)


def main():
    ten = spectra(10, 2)
    eleven = spectra(11, 2)
    assert len(ten) == 51 and all(c[1] == -4 and c[-1] != 0 for c in ten)
    assert len(eleven) == 474 and all(c[1] == -4 for c in eleven)
    reg10 = set(filter(regular_possible, ten))
    reg11 = set(filter(regular_possible, eleven))
    assert len(reg11) == 34
    print(
        "spectra before graph realization",
        len(ten),
        len(eleven),
        "regular filter",
        len(reg10),
        len(reg11),
    )
    exclude10(reg10)
    sharp(ten, A10, False, 218964505)
    sharp(eleven, A11, False, 243901176)
    sharp(reg11, B11, True, 220705138)
    assert not spectra(16, 3)
    print("equal activity excluded through order 16 for all t >= 3")
    N = regular49()
    check_graph(N, 7, True)
    p = [1, -7] + [0] * 20
    for _ in range(7):
        p = multiply(p, [1, 1, 4, 2, 2])
    assert charpoly(matrix(N)) == p
    verify(N, F(1, 4), F(3))
    verify(N, F(25, 43), F(18, 5))
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
