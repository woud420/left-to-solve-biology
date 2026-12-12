"""Balanced regular CTLN examples. Extends the cyclic path checker of woud420-22."""

import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import chain, pairwise


def transpose(M):
    return list(zip(*M))


def multiply(A, B):
    cols = transpose(B)
    return [[sum(x * y for x, y in zip(r, c, strict=True)) for c in cols] for r in A]


def quotient(M):
    return [[a - b for a, b in zip(row[:-1], M[-1][:-1])] for row in M[:-1]]


def cyclic(offsets):
    return [[int((j - i) % 5 in offsets) for j in range(5)] for i in range(5)]


I = cyclic([0])
A = cyclic([0, 1])
B = cyclic([1, 3])
C = cyclic([1, 2, 3, 4])


def labels(b):
    assert b in (10, 20)
    v = [2, 1, 1] * b
    lab = list(chain.from_iterable([j] * (u * b // 2) for j, u in enumerate(v)))
    caps = [(0, 4, 0), (2, 0, 0), (1, 0, 2), (1, 0, 2)] + [(1, 1, 1)] * (b - 4)
    P = [
        [v[i] * caps[(j // 3 - i // 3) % b][j % 3] for j in range(3 * b)]
        for i in range(3 * b)
    ]
    assert len(lab) == 2 * b * b
    return lab, v, P


def arrangement(b):
    lab, v, P = labels(b)
    free = [[] for _ in v]
    for u, i in enumerate(lab):
        free[i].append(u)
    w = [[0] * len(v) for _ in lab]
    paths = []
    blocks = {}
    for i in range(b):
        path = [free[3 * i + 1].pop()]
        for h in range(b // 2):
            phi = (-1) ** h * ((h + 1) // 2)
            path.append(free[3 * ((i + 1 + phi) % b)].pop())
        paths.append(path)
        w[path[0]][lab[path[0]]] = 4
        blocks[path[0], path[0]] = C
        for u, r in pairwise(path):
            assert not w[u][lab[r]] and not w[r][lab[u]]
            w[u][lab[r]] = w[r][lab[u]] = 2
            blocks[u, r] = A
            blocks[r, u] = B
    active = set(chain.from_iterable(paths))
    corrections = defaultdict(list)
    for i in range(b):
        for offset in range(1, 8):
            j = 3 * i + int(offset >= 4)
            u = free[3 * ((i - offset) % b) + (2 if offset < 4 else 1)].pop()
            w[u][j] = 1
            corrections[j].append(u)
    count = Counter()
    for (u, r), M in blocks.items():
        count[r] += sum(M[0])
    for r in active:
        choices = corrections[lab[r]]
        h = (-count[r]) % 5
        assert h <= len(choices)
        for u in choices[:h]:
            blocks[u, r] = I
    for i in range(len(v)):
        rows = [u for u in range(len(lab)) if lab[u] == i]
        left = [a - sum(w[u][j] for u in rows) for j, a in enumerate(P[i])]
        room = {u: 8 - sum(a * t for a, t in zip(w[u], v)) for u in rows}
        assert min(room.values()) >= 0 and min(left) >= 0
        fixed = {(u, j) for u in rows for j in range(len(v)) if w[u][j]}
        for j in sorted(range(len(v)), key=lambda j: (-v[j], -left[j])):
            for _ in range(left[j]):
                u = max(
                    (u for u in rows if (u, j) not in fixed and w[u][j] < 4),
                    key=lambda u: room[u],
                )
                assert room[u] >= v[j], (i, j, room, v[j])
                w[u][j] += 1
                room[u] -= v[j]
        assert not any(room.values())
    return lab, w, blocks, paths


def graph(b):
    lab, w, blocks, paths = arrangement(b)
    sites = len(lab)
    N = [[] for _ in range(5 * sites)]
    for r, j in enumerate(lab):
        h = 0
        for u in range(sites):
            a = w[u][j]
            if not a:
                continue
            if (u, r) in blocks:
                M = blocks[u, r]
                assert sum(M[0]) == a
                for i, row in enumerate(M):
                    N[5 * u + i].extend(5 * r + l for l, v in enumerate(row) if v)
            else:
                cols = [5 * r + ((h + j) % 5) for j in range(a)]
                for i in range(5):
                    N[5 * u + i].extend(cols)
                h += a
        assert h % 5 == 0
    return N, paths


def check_actions(N, paths, b):
    lab, v, P = labels(b)
    m = b // 2 + 1
    d = 4 * b
    assert len(paths) == b and all(len(p) == m for p in paths)
    active = set(chain.from_iterable(paths))
    assert len(active) == b * m
    expected = {}
    for path in paths:
        expected[path[0], path[0]] = C
        for u, r in pairwise(path):
            expected[u, r] = A
            expected[r, u] = B
    agg = [[0] * len(v) for _ in v]
    counts = Counter(lab)
    corr = 0
    for u, i in enumerate(lab):
        rows = defaultdict(lambda: [[0] * 5 for _ in range(5)])
        for a in range(5):
            for j in N[5 * u + a]:
                rows[j // 5][a][j % 5] = 1
        row = {}
        used = Counter()
        for r, M in rows.items():
            j = lab[r]
            c = sum(M[0])
            assert 1 <= c <= 4 and all(sum(vv) == c for vv in M)
            assert row.setdefault(j, c) == c
            used[j] += 1
            if (u, r) in expected:
                assert expected.pop((u, r)) == M
            elif any(a for r0 in quotient(M) for a in r0):
                assert u not in active and r in active and M == I
                corr += 1
        assert sum(v[j] * c for j, c in row.items()) == 8
        for j, c in row.items():
            assert used[j] == counts[j]
            agg[i][j] += c
    assert not expected and agg == P and corr > 0
    assert sum(P[i][i] for i in range(len(v))) == d
    assert all(sum(col) == d for col in transpose(P))
    P2 = multiply(P, P)
    assert multiply(P2, P) == [[d * y for y in row] for row in P2]
    assert multiply(A, B) == multiply(B, A) == C
    X = quotient(I)
    for _ in range(1, m):
        Z = multiply(quotient(B), X)
        Z = [[-a for a in row] for row in Z]
        assert multiply(quotient(A), Z) == X
        X = Z
    return corr


def path_factor(m, Q, t):
    f = [[1], [1, 1]]
    for _ in range(2, m + 1):
        v = f[-1]
        w = [a + b for a, b in zip(v + [0], [0] + v)]
        for j, a in enumerate(f[-2]):
            w[j + 2] += t * t * a
        f.append(w)
    coeff = [0] * (m + 1)
    for i, c in enumerate(Q):
        for j, a in enumerate(f[m - i]):
            coeff[j + i] += c * t**i * a
    return coeff


def trace_check(m, t, factor):
    I = [[int(i == j) for j in range(m)] for i in range(m)]
    M = [
        [
            int(i == j) + t * ((i + 1 == j) - (i == j + 1) - (i == j == 0))
            for j in range(m)
        ]
        for i in range(m)
    ]
    U = I
    traces = [0]
    coeff = [1]
    for i in range(1, m + 1):
        U = multiply(U, M)
        traces.append(sum(U[j][j] for j in range(m)))
        c, r = divmod(
            sum((-1) ** (j - 1) * traces[j] * coeff[i - j] for j in range(1, i + 1)), i
        )
        assert r == 0
        coeff.append(c)
    assert coeff == factor


def hurwitz(a):
    n = len(a) - 1
    b = [
        [a[j] if 0 <= (j := 2 * k + 1 - i) <= n else 0 for k in range(n)]
        for i in range(n)
    ]
    prev = 1
    for i in range(n):
        p = b[i][i]
        if p <= 0:
            return False
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                b[j][k], r = divmod(p * b[j][k] - b[j][i] * b[i][k], prev)
                assert not r
        prev = p
    return True


def product(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for k, v in enumerate(a):
        for j, u in enumerate(b):
            out[j + k] += u * v
    return out


def evaluate(poly, x):
    y = 0
    for v in poly:
        y = y * x + v
    return y


def expand(factors):
    # In the reversed variable, A P' = B P for the product P of the
    # powers. A has one copy of each factor, regardless of multiplicity.
    A, B = [1], []
    for f, count in factors:
        assert f[0] == 1 and count > 0
        derivative = [count * j * f[j] for j in range(1, len(f))]
        u = product(A, derivative)
        v = product(B, f)
        B = [x + y for x, y in zip(u, v)]
        A = product(A, f)
    assert len(B) == len(A) - 1
    degree = sum((len(f) - 1) * count for f, count in factors)
    out = [1]
    for k in range(1, degree + 1):
        total = sum(
            (B[j - 1] - (k - j) * A[j]) * out[k - j]
            for j in range(1, min(k, len(A) - 1) + 1)
        )
        c, r = divmod(total, k)
        assert r == 0
        out.append(c)
    for x in (-2, -1, 0, 1, 3):
        y = 1
        for f, count in factors:
            y *= evaluate(f, x) ** count
        assert evaluate(out, x) == y
    return out


def verify(b, t, s):
    eps, delta = F(1, s + 1), F(t - 1, s + 1)
    assert 0 < eps < delta / (1 + delta)
    N, paths = graph(b)
    n = 10 * b * b
    d = 4 * b
    m = b // 2 + 1
    assert len(N) == n and d > 0
    level = F(1 + s, 1 + t * d + s * n)
    assert level > 0
    outgoing = Counter()
    for i, row in enumerate(N):
        assert (
            len(row) == len(set(row)) == d
            and i not in row
            and 0 <= min(row) <= max(row) < n
        )
        assert (
            level * (1 + (n - 1 - len(row)) * (1 - eps) + len(row) * (1 + delta)) == 1
        )
        outgoing.update(row)
    assert all(outgoing[i] == d for i in range(n))
    count = check_actions(N, paths, b)
    f = path_factor(m, [1, -1], t)
    trace_check(m, t, f)
    factors = [([1, 1 + t * d + s * n], 1), ([1, 1], n - 1 - 4 * b * m), (f, 4 * b)]
    for poly, _ in factors:
        assert hurwitz(poly)
    full = expand(factors)
    assert len(full) == n + 1 and min(full) > 0 and full[1] == (s + 1) * n
    # Rescale the monic polynomial from -(I-W)/eps to -I+W.
    jacobian = [F(c, (1 + s) ** i) for i, c in enumerate(full)]
    assert jacobian[0] == 1 and jacobian[1] == n and min(jacobian) > 0
    assert d > 2 and n - 1 - d > n // 2
    print(
        "classes",
        b,
        "vertices",
        n,
        "missing degrees",
        d,
        "correction blocks",
        count,
        "weights",
        eps,
        delta,
        "activity",
        level,
        "path factor",
        f,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify(10, 3, 3)
    verify(20, 4, 1)
    print(json.dumps({"interval": ["1", "1"]}))
