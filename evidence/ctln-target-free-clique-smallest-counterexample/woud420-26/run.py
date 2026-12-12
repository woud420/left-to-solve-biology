"""Exact stable CTLN graphs with balanced degrees and checks of proof constants."""

import json
from fractions import Fraction as F
from math import factorial


def constants():
    for h in range(10):
        q = F(43 - 4 * h, 200)
        assert 0 < q < F(1, 4)
        assert F(h + 1, 38) < (1 - q) ** 12
        assert F(2475, 10000) - F(h, 40) - F(12025, 10000) * q < 0
    a = F(8814, 10000)
    assert sum(a**i / factorial(i) for i in range(1, 10, 2)) > 1
    assert 8 * a * a < F(25, 4) * (1 - a * a / (6 * 7**2)) ** 2


def times(A, B):
    return tuple(
        tuple(sum(u * v for u, v in zip(row, col)) for col in zip(*B)) for row in A
    )


H = ((1, 1), (1, -1))
MINUS_H = ((-1, -1), (-1, 1))
EXTRA = ((0, 0), (1, 1))
D = ((-1, 0), (0, -1))
ZERO = ((0, 0), (0, 0))


def graph(m):
    """Each site has two groups of two vertices."""
    assert m >= 5
    g = 2 * m
    sites = g * m
    labels = [(p + (-1) ** j * ((j + 1) // 2)) % g for p in range(g) for j in range(m)]
    by_label = [[] for _ in range(g)]
    for site, v in enumerate(labels):
        by_label[v].append(site)
    # Number shifts within each column group of unused signed blocks.
    free = [0] * (2 * sites)
    rows = [[] for _ in range(4 * sites)]
    for u, v in enumerate(labels):
        p, j = divmod(u, m)
        allowed = [(v - (-1) ** j * i) % g for i in (j, j + 1)]
        for w in allowed:
            for c in by_label[w]:
                if c == u:
                    assert j == 0
                    Q = D
                elif c == u + 1 and j < m - 1:
                    Q = H
                elif c == u - 1 and j:
                    Q = MINUS_H
                elif j == 3 and c == ((p + 1) % g) * m:
                    Q = EXTRA
                else:
                    Q = ZERO
                for r in range(2):
                    for l in range(2):
                        sign = Q[r][l]
                        group = 2 * c + l
                        if sign:
                            sel = (0, 1) if sign == 1 else (1, 0)
                        else:
                            sel = (free[group] % 2,) * 2
                            free[group] += 1
                        for bit, b in enumerate(sel):
                            rows[4 * u + 2 * r + bit].append(2 * group + b)
    assert all(i % 2 == 0 for i in free)
    return rows


def check_graph(rows, m):
    n = 8 * m * m
    d = 4 * m
    assert len(rows) == n
    columns = [0] * n
    for i, row in enumerate(rows):
        assert i not in row and len(set(row)) == len(row) == d
        for j in row:
            assert 0 <= j < n
            columns[j] += 1
    assert all(k == d for k in columns)
    sites = n // 4
    support = []
    g = 2 * m
    # Recover the actual quotient matrices from the parent lists.
    bases = (H, ((2, 0), (0, 2)))
    scalar = ((1, 0), (0, 1))
    back = ((0, 0), (1, 0))
    for u in range(sites):
        j = u % m
        blocks = {}
        for r in range(2):
            for bit in range(2):
                for parent in rows[4 * u + 2 * r + bit]:
                    v, b = divmod(parent, 4)
                    l, s = divmod(b, 2)
                    if v not in blocks:
                        blocks[v] = [[[None, None] for _ in range(2)] for _ in range(2)]
                    assert blocks[v][r][l][bit] is None
                    blocks[v][r][l][bit] = s
        targets = set(blocks)
        assert len(targets) == g
        support.append(targets)
        expected = {}
        if j == 0:
            expected[u] = -1
        if j:
            expected[u - 1] = -1 if j % 2 else -2
        if j < m - 1:
            expected[u + 1] = 1 if j % 2 else 2
        expected = {
            c: tuple(tuple(a * x for x in r) for r in scalar)
            for c, a in expected.items()
        }
        if j == 3:
            expected[((u // m + 1) % g) * m] = back
        assert set(expected) <= targets
        for v, block in blocks.items():
            actual = tuple(tuple(b - a for a, b in row) for row in block)
            assert times(actual, bases[(v % m) % 2]) == times(
                bases[j % 2], expected.get(v, ZERO)
            )
    # Check T squared on its actual nonzero lists, with equal rows cached.
    done = set()
    for row in support:
        key = frozenset(row)
        if key not in done:
            done.add(key)
            counts = [0] * sites
            for v in row:
                for w in support[v]:
                    counts[w] += 1
            assert all(x == 2 for x in counts)


def hurwitz(coeff):
    n = len(coeff) - 1
    assert coeff[0] > 0
    M = [
        [coeff[k] if 0 <= (k := 2 * j - i + 1) <= n else 0 for j in range(n)]
        for i in range(n)
    ]
    prev = 1
    for j in range(n):
        # Fraction-free elimination. Each pivot is the next leading determinant.
        pivot = M[j][j]
        assert pivot > 0
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                M[i][k], rem = divmod(M[i][k] * pivot - M[i][j] * M[j][k], prev)
                assert rem == 0
        prev = pivot


def path(m, t):
    p, q = t.numerator, t.denominator
    a, b = [1], [q, q - p]
    for _ in range(2, m + 1):
        c = [0] * (len(b) + 1)
        for j, x in enumerate(b):
            c[j] += q * x
            c[j + 1] += q * x
        for j, x in enumerate(a):
            c[j + 2] += 2 * p * p * x
        a, b = b, c
    hurwitz(b)
    # Independent characteristic-polynomial check by traces.
    rows = []
    for i in range(m):
        c = 1 if i % 2 else 2
        row = [(i, q - p * (i == 0))]
        if i:
            row.append((i - 1, -p * c))
        if i + 1 < m:
            row.append((i + 1, p * c))
        rows.append(row)
    power = [[int(i == j) for j in range(m)] for i in range(m)]
    expected = [1]
    tr = []
    for j in range(1, m + 1):
        power = [
            [sum(x * power[i][k] for i, x in row) for k in range(m)] for row in rows
        ]
        tr.append(sum(power[i][i] for i in range(m)))
        v, r = divmod(
            sum((-1) ** i * h * expected[-1 - i] for i, h in enumerate(tr)), j
        )
        assert not r
        expected.append(v)
    assert [x * q ** (m - i) for i, x in enumerate(expected)] == b


def verify(m, t, b):
    s = t / b
    epsilon = 1 / (1 + s)
    delta = (t - 1) * epsilon
    assert 0 < epsilon < delta / (1 + delta)
    rows = graph(m)
    check_graph(rows, m)
    path(m, t)
    n = len(rows)
    d = 4 * m
    x = (1 + s) / (1 + d * t + n * s)
    assert x > 0
    total = n * x
    # Each actual equation is verified after counting the missing parents.
    for row in rows:
        assert epsilon * (x + t * len(row) * x + s * total) == 1
    hurwitz([F(1), F(1)])
    hurwitz([F(1), 1 + d * t + n * s])
    assert (4 * m) * m + (4 * m * m - 1) + 1 == n
    print(
        "m", m, "n", n, "degree", d, "epsilon", epsilon, "delta", delta, "activity", x
    )


def main():
    assert __debug__
    constants()
    verify(5, F(12, 5), F(1, 2))
    verify(6, F(3), F(1))
    verify(16, F(7), F(21))
    verify(39, F(16), F(223))
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
