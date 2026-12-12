"""Exact spectral exclusions for uniform CTLN supports and three cyclic witnesses."""

import json
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, lcm

# Descending coefficients, prime for irreducibility, weights in millionths.
# The quintic used in the search splits as (X^2-X+1)(X^3-X^2+2X-1).
AUX = (
    ((1, 0), 2, 1252984, 1081544),
    ((1, -1, 1), 2, 482216 + 181661, 514586 + 215234),
    ((1, -1, 2, -1), 2, 181661, 215234),
    ((1, -1, 3, -1), 5, 95649, 9235),
    ((1, -1, 3, -1, 1), 2, 68799, 0),
    ((1, -1, 3, -2, 1), 3, 0, 158487),
    ((1, -2, 7, -8, 10, -5, 2), 3, 46223, 0),
    ((1, -2, 7, -8, 11, -6, 2), 7, 68011, 0),
    ((1, -2, 7, -8, 11, -6, 3), 5, 51483, 0),
)
LOG_DEN = 10**12
GRID = 2**24


def irreducible(p, prime):
    assert prime in (2, 3, 5, 7) and p[0] == 1
    for h in range(1, (len(p) - 1) // 2 + 1):
        for middle in product(range(prime), repeat=h):
            rem = list(p)
            for i in range(len(p) - h):
                for j, c in enumerate(middle, 1):
                    rem[i + j] = (rem[i + j] - rem[i] * c) % prime
            if not any(rem[-h:]):
                return False
    return True


def norm_poly(p, x):
    # b^(2d) |p(x+i sqrt(u))|^2 in descending coefficients of u.
    d = len(p) - 1
    a, b = x.numerator, x.denominator
    q = [
        sum(
            v * comb(j, k) * a ** (j - k) * b ** (d - j + k)
            for j, v in enumerate(reversed(p))
            if j >= k
        )
        for k in range(d + 1)
    ]
    norm = [0] * (d + 1)
    for i, u in enumerate(q):
        for j, v in enumerate(q):
            if (i + j) % 2 == 0:
                norm[(i + j) // 2] += (-1) ** ((i - j) % 4 // 2) * u * v
    assert norm[-1] == b ** (2 * d)
    return norm[::-1], b ** (2 * d)


def log_floor(a, b):
    assert b <= a <= 2 * b
    n, d = a - b, a + b
    n2, d2 = n * n, d * d
    total = 0
    for j in range(1, 25, 2):
        total += (2 * LOG_DEN * n) // (j * d)
        n *= n2
        d *= d2
    return total


LOG_TWO = log_floor(2, 1)


def log_upper(a, b):
    assert a > 0 and b > 0
    shift = a.bit_length() - b.bit_length()
    if shift >= 0:
        b <<= shift
    else:
        a <<= -shift
    if a < b:
        a *= 2
        shift -= 1
    return log_floor(a, b) + 13 + shift * (LOG_TWO + (13 if shift > 0 else 0))


def vertical(x, weights, bound):
    data = [(*norm_poly(p, x), w) for p, w in weights]
    target = x * x + bound

    def cover(lo, hi):
        cost = 0
        for poly, b, w in data:
            a = c = poly[0]
            den = 1
            for v in poly[1:]:
                den *= GRID
                a, c = min(a * lo, a * hi) + v * den, max(c * lo, c * hi) + v * den
            cost += w * log_upper(c, b * den)
        if (
            2 * 10**6 * LOG_DEN * (lo * target.denominator - GRID * target.numerator)
            > cost * GRID * target.denominator
        ):
            return 1
        if hi - lo <= 1:
            raise ArithmeticError((x, lo, bound))
        mid = (lo + hi) // 2
        return cover(lo, mid) + cover(mid, hi)

    return cover(0, 64 * GRID)


def auxiliary():
    assert 2 * LOG_DEN * 9 < 25 * 3**25 * 8
    for p, prime, _, _ in AUX:
        assert irreducible(p, prime)
        assert sum(abs(v) for v in p) <= 64
        if len(p) == 5:
            assert not hurwitz(translate(p, F(3)))
        elif p != (1, 0):
            assert -3 * p[1] >= len(p) - 1
    tests = [
        [
            (-3, -1474),
            (-F(7, 3), -1021),
            (-2, -819),
            (-1, -293),
            (-F(2, 3), -140),
            (-F(1, 3), -18),
            (F(1, 3), F(701, 5)),
        ],
        [(-4, -2180), (-F(7, 2), -1748), (F(10, 37), 136)],
    ]
    for i, items in enumerate(tests):
        weights = [(p, w[i]) for p, _, *w in AUX if w[i]]
        assert sum(w for p, w in weights) <= 3 * 10**6
        assert sum((len(p) - 1) * w for p, w in weights) <= 6 * 10**6
        for x, k in items:
            bound = F(k, 100)
            pieces = vertical(F(x), weights, bound)
            print("H", i + 4, "x", x, "strict lower", bound, "pieces", pieces)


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


def translate(c, t):
    a, b = t.numerator, t.denominator
    n = len(c) - 1
    return [
        sum(
            comb(n - j, k - j) * x * a**j * b ** (k - j)
            for j, x in enumerate(c[: k + 1])
        )
        for k in range(n + 1)
    ]


def factors(n, a, max_c2, t):
    """Enumerate monic integer polynomials, including all trailing zeros."""
    found = set()
    u, v = t.numerator, t.denominator
    c = [1, -a]
    q = [1, n * v - u * a]
    powers = [u**j for j in range(n + 1)]
    mul = [
        [comb(n - j, k - j) * powers[j] * v ** (k - j) for j in range(k)]
        for k in range(n + 1)
    ]
    weights = [
        [comb((n + (n - k) % 2 - j) // 2, (k - j) // 2) for j in range(k + 1)]
        for k in range(n + 1)
    ]

    def dfs(k):
        if k > n:
            found.add(tuple(c))
            return
        start = sum(x * y for x, y in zip(c, mul[k]))
        scale = powers[k]
        if k == 2:
            upper = max_c2
        elif k == 3:
            upper = (q[1] * q[2] - 1 - start) // scale
        else:
            h = (n - k % 2) // 2
            j = k // 2
            limit = (
                (h - j + 1) * (j - 1) * q[k - 2] ** 2 // ((h - j + 2) * j * q[k - 4])
            )
            upper = (limit - start) // scale
        for choice in range((-start) // scale + 1, upper + 1):
            q.append(start + choice * scale)
            if hurwitz([x * y for x, y in zip(weights[k], q)]):
                c.append(choice)
                dfs(k + 1)
                c.pop()
            q.pop()

    if q[1] > 0:
        dfs(2)
    print("degree", n, "trace", a, "c2 <=", max_c2, "ratio", t, "survivors", len(found))
    return found


def value(c, x):
    y = 0
    for v in c:
        y = x * y + v
    return y


def norm_obstruction(c):
    # An Eisenstein integer cannot have norm divisible exactly once by
    # a prime congruent to two modulo three.
    for m in range(-3, 4):
        v = value(c, m)
        for p in range(2, 84, 3):
            if any(p % k == 0 for k in range(2, p) if k * k <= p):
                continue
            if v % p == 0 and v % (p * p):
                return True
    return False


F4 = (1, -1, 4, -2, 1)
F12 = (1, -3, 15, -31, 73, -103, 142, -132, 109, -61, 27, -7, 1)
F7 = (1, -2, 8, -10, 14, -9, 5, -1)


def obstructions():
    auxiliary()
    for h, a, b in [(7, 1, 3), (10, 2, 7), (13, 3, 11), (13, 4, 18)]:
        assert not factors(h, a, b, F(3))
    ten = factors(10, 3, 14, F(3))
    assert len(ten) == 104 and all(c[2] >= 13 and norm_obstruction(c) for c in ten)
    assert all(not hurwitz(translate(c, F(16, 5))) for c in ten if c[2] == 13)
    print("all", len(ten), "fail the Eisenstein norm test")
    g = [1]
    for a, b in [(1, 4), (2, 9), (3, 15)]:
        g = multiply(g, F4)
        expected = {tuple(g + [0] * (13 - len(g)))}
        if a == 3:
            expected.add(F12)
        assert factors(12, a, b, F(37, 10)) == expected
    for n in range(29, 35):
        for copies in range(3):
            det = (
                7 ** (n - 29)
                * value(F4, -7) ** (7 - 3 * copies)
                * value(F12, -7) ** copies
            )
            assert det % n
    print(
        "regular divisibility excludes orders 29 to 34 at degree 7 under the factor bound"
    )


M22 = (
    (2, 0, 0, 1, 1, 7, 0),
    (0, 2, 6, 1, 1, 0, 2),
    (1, 0, 4, 1, 0, 6, 1),
    (0, 2, 0, 4, 5, 3, 0),
    (6, 0, 6, 0, 0, 0, 2),
    (0, 7, 1, 0, 0, 0, 5),
    (0, 0, 6, 3, 2, 4, 0),
)
M29 = (
    (50, 1, 1, 65),
    (86, 64, 0, 1),
    (122, 0, 0, 16),
    (16, 14, 0, 12),
)
M35 = (
    (0, 0, 3, 12, 112),
    (44, 18, 64, 1, 0),
    (34, 16, 4, 9, 64),
    (3, 80, 4, 8, 32),
    (0, 18, 5, 8, 96),
)


def graph(masks, p, reads_root, root_reads):
    k = len(masks)
    assert all(len(row) == k and all(0 <= v < 1 << p for v in row) for row in masks)
    N = []
    for a in range(p):
        for i, row in enumerate(masks):
            sources = [
                k * ((a + h) % p) + j
                for j, v in enumerate(row)
                for h in range(p)
                if (v >> h) & 1
            ]
            if i in reads_root:
                sources.append(k * p)
            N.append(sources)
    turn = [(i + k) % (k * p) for i in range(k * p)]
    if root_reads:
        N.append([k * a + j for j in root_reads for a in range(p)])
        turn.append(k * p)
    assert sorted(turn) == list(range(len(N)))
    assert all(set(N[turn[i]]) == {turn[j] for j in row} for i, row in enumerate(N))
    return N


def examples():
    for N, d, p, c, endpoint in [
        (graph(M22, 3, [4], [0, 5]), 6, 3, F7, F(33, 10)),
        (graph(M29, 7, [1, 2, 3], [0]), 7, 7, F4, F(37, 10)),
        (graph(M35, 7, [], []), 7, 7, F4, F(37, 10)),
    ]:
        check_graph(N, d, len(N) == 35)
        assert all(i not in N[j] for i, row in enumerate(N) for j in row)
        expected = [1, -d] + [0] * (len(N) - 1 - p * (len(c) - 1))
        for _ in range(p):
            expected = multiply(expected, [(-1) ** i * u for i, u in enumerate(c)])
        assert charpoly(matrix(N)) == expected
        verify(N, F(1, 4), F(3))
        verify(N, F(1, 4), endpoint)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    obstructions()
    examples()
    print(json.dumps({"interval": ["1", "1"]}))
