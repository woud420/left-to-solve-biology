"""Exact constant-row CTLN constructions with cyclic blocks and signed path factors."""

import itertools
import json
from fractions import Fraction as F

import numpy as np


def cyclic(q):
    k = q * q + 1
    shifts = [np.roll(np.eye(k, dtype=np.int64), i, axis=1) for i in range(k)]
    A = sum(shifts[:q])
    B = sum(shifts[q * j + 1] for j in range(q))
    C = np.ones((k, k), dtype=np.int64) - shifts[0]
    for mat in A, B:
        assert mat.min() == 0 and mat.max() == 1 and np.all(mat.sum(axis=1) == q)
    assert np.array_equal(A @ B, C) and np.array_equal(B @ A, C)
    return A, B, C


def complete(row, left, weights):
    # Spend special-label units on the shortfall of a prescribed site.
    budget = 8 - int(row @ weights)
    for j in range(len(left)):
        if budget and weights[j] == 1 and left[j] and not row[j]:
            row[j] = 1
            left[j] -= 1
            budget -= 1
    assert budget == 0


def grid(b):
    assert b in (12, 16)
    m = b // 2
    v = np.tile(np.array([2, 1, 1], dtype=np.int64), b)
    labels = np.repeat(np.arange(3 * b), v * m)
    sites = len(labels)
    assert sites == 2 * b * b
    k = np.ones((b, 3 * b), dtype=np.int64)
    for j in range(b):
        k[j, 3 * j : 3 * j + 3] = [0, 4, 0]
        a = 3 * ((j + 1) % b)
        k[j, a : a + 3] = [2, 0, 0]
    P = k.repeat(3, axis=0) * v[:, None]
    assert np.all(P @ v == 4 * b * v)
    assert np.array_equal(P @ P @ P, 4 * b * (P @ P)) and np.trace(P) == 4 * b
    ids = [np.flatnonzero(labels == j).tolist() for j in range(3 * b)]
    w = np.zeros((sites, 3 * b), dtype=np.int64)
    paths = []
    for j in range(b):
        path = [ids[3 * j + 1].pop()]
        for i in range(1, m):
            phi = (-1) ** i * ((i + 1) // 2)
            path.append(ids[3 * ((j + 2 + phi) % b)].pop())
        w[path[0], labels[path[0]]] = 4
        for x, y in itertools.pairwise(path):
            assert not w[x, labels[y]] and not w[y, labels[x]]
            w[x, labels[y]] = w[y, labels[x]] = 2
        paths.append(path)
    for i in range(3 * b):
        rows = np.flatnonzero(labels == i)
        left = P[i] - w[rows].sum(axis=0)
        assert left.min() >= 0
        for u in rows:
            if w[u].any():
                complete(w[u], left, v)
        for u in ids[i]:
            room = 4
            for j in range(0, 3 * b, 3):
                take = min(left[j], room)
                w[u, j] = take
                left[j] -= take
                room -= take
        assert not left[::3].any()
        for j in sorted(range(3 * b), key=lambda j: -left[j]):
            for _ in range(left[j]):
                u = min((u for u in ids[i] if w[u, j] < 4), key=lambda u: w[u] @ v)
                assert w[u] @ v < 8 and v[j] == 1
                w[u, j] += 1
        assert np.array_equal(w[rows].sum(axis=0), P[i])
    assert w.min() == 0 and w.max() == 4 and np.all(w @ v == 8)
    T = w[:, labels]
    assert np.all(T.sum(axis=1) == 4 * b)
    return T, paths


def quotient(M):
    # Representatives have last coordinate zero. Subtract it again after the action.
    return M[:-1, :-1] - M[-1:, :-1]


def graph_and_actions(b, m):
    A, B, C = cyclic(2)
    T, paths = grid(b)
    sites = len(T)
    blocks = np.broadcast_to(
        (np.arange(5) < T[:, :, None])[:, :, None, :], (sites, sites, 5, 5)
    ).astype(np.int8)
    used = np.zeros((sites, sites), dtype=bool)
    for path in paths:
        u = path[0]
        used[u, u] = True
        blocks[u, u] = C
        for x, y in itertools.pairwise(path):
            used[x, y] = used[y, x] = True
            blocks[x, y], blocks[y, x] = A, B
    N = blocks.transpose(0, 2, 1, 3).reshape(5 * sites, 5 * sites)
    assert N.min() == 0 and N.max() == 1 and not np.diag(N).any()
    assert np.all(N.sum(axis=1, dtype=np.int64) == 4 * b)
    actual = N.reshape(sites, 5, sites, 5).transpose(0, 2, 1, 3)
    assert np.all(actual.sum(axis=3, dtype=np.int64) == T[:, :, None])
    D = actual[:, :, :-1, :-1] - actual[:, :, -1:, :-1]
    assert not D[~used].any()
    X = [np.eye(4, dtype=np.int64)]
    for _ in range(1, m):
        X.append(-quotient(B) @ X[-1])
    assert np.array_equal(quotient(A) @ quotient(B), -X[0])
    assert len(paths) == b and len({v for path in paths for v in path}) == b * m
    for path in paths:
        assert len(path) == m and np.array_equal(D[path[0], path[0]], -X[0])
        for i, (x, y) in enumerate(itertools.pairwise(path)):
            assert np.array_equal(D[x, y] @ X[i + 1], X[i])
            assert np.array_equal(D[y, x] @ X[i], -X[i + 1])
    return N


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


def trace_check(m, Q, t, factor):
    D = np.eye(m, k=1, dtype=object) - np.eye(m, k=-1, dtype=object)
    for j, c in enumerate(Q[1:]):
        D[0, j] += c
    I = np.eye(m, dtype=object)
    M = I + t * D
    assert all(isinstance(x, int) for x in M.flat)
    traces = [0]
    coeff = [1]
    U = I
    for i in range(1, m + 1):
        U = U @ M
        traces.append(sum(U[j, j] for j in range(m)))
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


def boundary_check():
    q, m, t = 3, 12, 6
    A, B, C = cyclic(q)
    P = product([1, F(-1, 2), F(1, 2)], [1, F(-1, 2), F(1, 2)])
    Q = [1, -1] + [int(16 * c) for c in P]
    Q[3] -= 2
    assert Q == [1, -1, 16, -18, 20, -8, 4]
    h = len(Q) - 1
    D = np.eye(m, k=1, dtype=np.int64) - np.eye(m, k=-1, dtype=np.int64)
    D[0, :h] += Q[1:]
    source = []
    reads = [[] for _ in range(h)]
    for i in range(h):
        for j in range(h):
            for _ in range(abs(D[i, j])):
                reads[i].append(
                    (
                        len(source),
                        C if D[i, j] < 0 else np.eye(q * q + 1, dtype=np.int64),
                    )
                )
                source.append(j)
    start = len(source) + 1
    source.extend(range(h - 1, m))
    g = q * q
    count = len(source)
    blocks = np.zeros((count, g, count, g), dtype=np.int64)
    basis = np.zeros((count, g, m, g), dtype=np.int64)
    X = np.eye(g, dtype=np.int64)
    for u, i in enumerate(source):
        if i < h:
            for v, M in reads[i]:
                blocks[u, :, v, :] = quotient(M)
            if i == h - 1:
                blocks[u, :, start, :] = quotient(A)
        else:
            blocks[u, :, u - 1, :] = quotient(B)
            if i + 1 < m:
                blocks[u, :, u + 1, :] = quotient(A)
            X = -quotient(B) @ X
        basis[u, :, i, :] = X
    for u, i in enumerate(source):
        assert np.array_equal(blocks[u], blocks[source.index(i)])
    L = blocks.reshape(count * g, count * g)
    E = basis.reshape(count * g, m * g)
    assert np.array_equal(L @ E, E @ np.kron(D, np.eye(g, dtype=np.int64)))
    f = path_factor(m, Q, t)
    trace_check(m, Q, t, f)
    assert hurwitz(f)
    print("boundary polynomial", Q, "path order", m, "copies including extra", start)


def verify(b, pad):
    eps, delta = F(1, 4), F(1, 2)
    assert 0 < eps < delta / (1 + delta)
    assert 1 / eps - 1 == 1 + delta / eps == 3
    s = t = 3
    m, d = b // 2, 4 * b
    N = graph_and_actions(b, m)
    n = 10 * b * b + pad
    if pad:
        assert pad == 1
        N = np.pad(N, ((0, 1), (0, 1)))
        N[-1] = N[0]
        assert np.array_equal(N[-1], N[0]) and not N[:, -1].any()
    assert N.shape == (n, n) and N.min() == 0 and N.max() == 1
    assert not np.diag(N).any() and d > 0
    level = F(1 + s, 1 + t * d + s * n)
    assert level > 0
    for a in N.sum(axis=1, dtype=np.int64):
        assert int(a) == d
        assert level * (1 + (n - 1 - int(a)) * (1 - eps) + int(a) * (1 + delta)) == 1
    Q = [1, -1]
    f = path_factor(m, Q, t)
    trace_check(m, Q, t, f)
    factors = [([1, 1 + t * d + s * n], 1), ([1, 1], n - 1 - 4 * b * m), (f, 4 * b)]
    for factor, _ in factors:
        assert hurwitz(factor)
    full = expand(factors)
    assert len(full) == n + 1 and min(full) > 0 and full[1] == 4 * n
    print(
        "sites before padding",
        10 * b * b // 5,
        "vertices",
        n,
        "missing per row",
        d,
        "activity",
        level,
        "path factor",
        f,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    boundary_check()
    verify(12, 0)
    verify(16, 0)
    verify(16, 1)
    print(json.dumps({"interval": ["1", "1"]}))
