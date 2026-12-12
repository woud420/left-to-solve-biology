"""Exact CTLN examples from a grid and signed path matrices."""

from fractions import Fraction as F
import json
import numpy as np


def grid(m):
    g = 2 * m
    i, j = np.indices((g, g), dtype=np.int16).reshape(2, -1)
    T = (((i[None, :] - j[:, None]) % g) < 2).astype(np.int16)
    assert np.all(T.sum(axis=1) == 2 * g)
    assert np.all(T @ T == 4)
    paths = []
    for u in range(g):
        fiber = [a * g + (u - a) % g for a in range(g)]
        ends = [k for k in fiber if T[k, k]]
        assert len(ends) == 2
        order = [ends[0]]
        while len(order) < g:
            tail = order[-1]
            options = [k for k in fiber if k not in order and T[tail, k] and T[k, tail]]
            assert len(options) == 1
            order.extend(options)
        assert order[-1] == ends[1]
        paths.extend([order[:m], order[m:][::-1]])
    assert sorted(k for path in paths for k in path) == list(range(g * g))
    return T, paths


H = np.array([[1, 1], [1, -1]], dtype=np.int8)


def signed(T, paths):
    block = np.zeros((len(T), 2, len(T), 2), dtype=np.int8)
    for p in paths:
        block[p[0], :, p[0], :] = -np.eye(2, dtype=np.int8)
        for a, b in zip(p, p[1:]):
            block[a, :, b, :] = H
            block[b, :, a, :] = -H
    T2 = np.kron(T.astype(np.int8), np.ones((2, 2), dtype=np.int8))
    L = block.reshape(T2.shape)
    assert np.all(np.abs(L) <= T2)
    return T2, L


def graph(T2, L, padding):
    k = len(T2)
    positive = L == 1
    negative = L == -1
    unused = (T2 == 1) & (L == 0)
    n = 4 * k + padding
    N = np.zeros((n, n), dtype=np.int8)
    core = N[: 4 * k, : 4 * k]
    for i in range(4):
        for j in range(4):
            arc = positive if (i - j) % 2 == 0 else negative
            if j < 2:
                arc = arc | unused
            core[i::4, j::4] = arc
    N[4 * k :, : 4 * k] = core[0, :]
    return N


def path_polynomial(m, t):
    first, second = [1], [1, 1 - 2 * t]
    for _ in range(2, m + 1):
        nxt = [a + b for a, b in zip(second + [0], [0] + second)]
        for i, v in enumerate(first):
            nxt[i + 2] += 8 * t * t * v
        first, second = second, nxt
    return second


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


def check_actions(N, T2, L, paths, m):
    k = len(T2)
    assert N.shape[0] >= 4 * k
    assert np.array_equal(N[4 * k :], np.broadcast_to(N[0], N[4 * k :].shape))
    core = N[: 4 * k, : 4 * k]
    assert np.all(N[:, 4 * k :] == 0)
    # Splitting by the final binary coordinate isolates the sum and difference actions.
    a, b = core[::2, ::2], core[::2, 1::2]
    assert np.array_equal(core[1::2, 1::2], a)
    assert np.array_equal(core[1::2, ::2], b)
    S = a + b
    assert np.array_equal(S[::2], S[1::2])
    assert np.array_equal(S[::2, ::2] + S[::2, 1::2], 2 * T2)
    D = a - b
    for u in range(2):
        for v in range(2):
            assert np.array_equal(D[u::2, v::2], L)

    # On the doubled grid, the invertible basis blocks alternate between I and H.
    Id = np.eye(2, dtype=np.int8)
    assert np.array_equal(H @ H, 2 * Id)
    for path in paths:
        assert len(path) == m
        for j, node in enumerate(path):
            block = Id if j % 2 == 0 else H
            image = L[:, 2 * node : 2 * node + 2] @ block
            expected = np.zeros_like(image)
            if j == 0:
                expected[2 * node : 2 * node + 2] = -Id
            else:
                prev = 2 * path[j - 1]
                expected[prev : prev + 2] = H @ block
            if j + 1 < m:
                nxt = 2 * path[j + 1]
                expected[nxt : nxt + 2] = -H @ block
            assert np.array_equal(image, expected)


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


def trace_check(m, t, poly):
    # Verify the reduced factor in an integer basis by Newton identities.
    traces, co = [0], [1]
    power = [[int(i == j) for j in range(m)] for i in range(m)]
    for k in range(1, m + 1):
        new = []
        for i, row in enumerate(power):
            u = 2 * t * (2 if i % 2 == 0 else 1)
            new.append(
                [
                    (1 - 2 * t if i == 0 else 1) * v
                    + (u * power[i + 1][j] if i + 1 < m else 0)
                    - (u * power[i - 1][j] if i else 0)
                    for j, v in enumerate(row)
                ]
            )
        power = new
        traces.append(sum(power[i][i] for i in range(m)))
        c, r = divmod(
            sum((-1) ** (j - 1) * traces[j] * co[k - j] for j in range(1, k + 1)), k
        )
        assert not r
        co.append(c)
    assert poly == co


def verify(m, pad):
    assert 1 <= m <= 15 and 0 <= pad <= 1
    eps, delta = F(1, 4), F(1, 2)
    assert 0 < eps < delta / (1 + delta)
    s, t = 1 / eps - 1, 1 + delta / eps
    assert s == t == 3
    s, t = int(s), int(t)
    T, paths = grid(m)
    T2, L = signed(T, paths)
    N = graph(T2, L, pad)
    n = len(N)
    d = 16 * m
    assert n == 32 * m * m + pad
    assert N.min() == 0 and N.max() == 1 and not np.diag(N).any()
    degrees = N.sum(axis=1, dtype=np.int64)
    assert d > 0 and np.all(degrees == d)
    level = F(s + 1, 1 + t * d + s * n)
    assert level > 0
    for count in degrees:
        absent = int(count)
        assert level * (1 + (n - 1 - absent) * (1 - eps) + absent * (1 + delta)) == 1
    check_actions(N, T2, L, paths, m)
    poly = path_polynomial(m, t)
    trace_check(m, t, poly)
    factors = [([1, 1 + t * d + s * n], 1), ([1, 1], n - 1 - 8 * m * m), (poly, 8 * m)]
    for factor, _ in factors:
        assert hurwitz(factor)
    full = expand(factors)
    assert len(full) == n + 1 and min(full) > 0 and full[1] == 4 * n
    print(
        "m",
        m,
        "order",
        n,
        "missing per target",
        d,
        "activity",
        level,
        "degree",
        len(full) - 1,
        "path factor",
        poly,
        flush=True,
    )


def constants():
    # y = 5(1-1/768)/(4 sqrt(2)), so y^2 is rational.
    u = F(25, 32) * F(767, 768) ** 2
    assert u * (1 + u / 6 + u * u / 120) ** 2 > 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    verify(14, 0)
    verify(15, 0)
    verify(15, 1)
    print(json.dumps({"interval": ["1", "1"]}))
