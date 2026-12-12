"""Exact CTLN examples using sibling blocks of a binary tree."""

from fractions import Fraction as F
import json


def solve(matrix, rhs):
    rows = [[F(x) for x in row] + [F(y)] for row, y in zip(matrix, rhs)]
    for j, row in enumerate(rows):
        pivot = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[pivot], rows[j] = rows[j], rows[pivot]
        row = [x / rows[j][j] for x in rows[j]]
        rows[j] = row
        for i in range(len(rows)):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], row)]
    return [row[-1] for row in rows]


def det(M, check=False):
    # With no pivoting the Bareiss pivots are exactly the leading minors.
    a = [list(row) for row in M]
    prev, sign = 1, 1
    for j in range(len(a)):
        if check:
            assert a[j][j] > 0
        if not a[j][j]:
            i = next((i for i in range(j + 1, len(a)) if a[i][j]), None)
            if i is None:
                return 0
            a[j], a[i] = a[i], a[j]
            sign = -sign
        pivot = a[j][j]
        for i in range(j + 1, len(a)):
            for k in range(j + 1, len(a)):
                v, rem = divmod(pivot * a[i][k] - a[i][j] * a[j][k], prev)
                assert rem == 0
                a[i][k] = v
        prev = pivot
    return sign * prev


def hurwitz(coeff):
    # Coefficients in descending order.
    n = len(coeff) - 1
    assert coeff[0] > 0
    H = [[coeff[k] if 0 <= (k := 2 * j - i + 1) <= n else 0
          for j in range(n)] for i in range(n)]
    assert det(H, True) > 0


def factor_check(length, t):
    # det((Y+1)^2 I - t(Y+1)D + t^2 T), coefficients ascending.
    curr, prev = [1 - t + 2*t*t, 2 - t, 1], [1]
    for _ in range(1, length):
        new = [0] * (len(curr) + 2)
        for i, x in enumerate(curr):
            new[i] += (1 + 4*t*t) * x
            new[i + 1] += 2*x
            new[i + 2] += x
        for i, x in enumerate(prev):
            new[i] -= 4 * t**4 * x
        curr, prev = new, curr
    # Check the recurrence at distinct points against the path matrix.
    for y in range(2 * length + 1):
        a = [[0] * length for _ in range(length)]
        for i in range(length):
            a[i][i] = (y+1)**2 + 4*t*t
            if i:
                a[i-1][i] = a[i][i-1] = 2*t*t
        a[0][0] -= t*(y+1) + 2*t*t
        assert det(a) == sum(x * y**i for i, x in enumerate(curr))
    hurwitz(curr[::-1])


def graph(h, M, S):
    q, k = 2**h, 8*h
    m, length = q-4, q//4-1
    assert h >= 4 and M >= q
    c = [2**j for j in range(h)]
    a = c.copy()
    a[-1] += 32
    N = a[-1]
    # Cell order is L, A, T, the individual hubs, the tree levels, sinks.
    sizes = [M, 1, N] + [1]*h + [8*q//v for v in c] + [S]
    cells, cell, rows = [], [], []
    for i, size in enumerate(sizes):
        cells.append(range(len(cell), len(cell)+size))
        cell.extend([i]*size)
    L, A, T = cells[:3]
    hubs = [group.start for group in cells[3:3+h]]
    levels = cells[3+h:-1]
    starts = set(range(1, m+1, length))
    for i in L:
        parents = sorted((starts - {i}) | ({0} if i in starts else set()))
        mask = [0]*8
        if 1 <= i <= m:
            mask[0:2] = [i]*2
            if i not in starts:
                mask[2:4] = [i]*2
                mask[4:6] = [i-1]*2
            if i % length:
                mask[6:8] = [i+1]*2
        for copy, excluded in enumerate(mask):
            for block_size, group in zip(c, levels):
                sibling = (excluded // block_size) ^ 1
                parents.append(group[copy * (q//block_size) + sibling])
        rows.append(tuple(parents))
    rows.append(tuple(L))
    rows.extend([(A.start,)] * N)
    for count in a:
        rows.append(tuple(L) + tuple(T[:count]))
    for j, block_size in enumerate(c):
        for _ in range(8):
            for v in range(0, q, block_size):
                rows.append((hubs[j],) + tuple(range(v, v+block_size)))
    rows.extend([(hubs[0],)] * S)
    assert len(rows) == len(cell)

    g = len(cells)
    Q = [None]*g
    for i, row in enumerate(rows):
        assert i not in row and len(row) == len(set(row)) > 0
        counts = [0]*g
        for vertex in row:
            assert 0 <= vertex < len(cell)
            counts[cell[vertex]] += 1
        group = cell[i]
        if Q[group] is None:
            Q[group] = counts
        assert Q[group] == counts
    assert Q[0] == [4, 0, 0]+[0]*h+[8]*h+[0]
    assert Q[1] == [M]+[0]*(g-1) and Q[2] == [0, 1]+[0]*(g-2)
    assert Q[-1] == [0]*3+[1]+[0]*(g-4)
    for j in range(h):
        assert Q[3+j] == [M, 0, a[j]]+[0]*(g-3)
        assert Q[3+h+j] == [c[j], 0, 0]+[int(i == j) for i in range(h)]+[0]*(h+1)

    # Compute actual two-step counts through tree vertices from each L row.
    for i in L:
        if i > m:
            assert rows[i] == rows[0]
            continue
        assert {v for v in rows[i] if v in L} == (
            (starts - {i}) | ({0} if i in starts else set())
        )
        uv = [0]*q
        for v in rows[i]:
            if v not in L:
                for w in rows[v]:
                    if w in L:
                        assert w < q
                        uv[w] += 1
        expected = [0] + [8]*(q-1)
        if i:
            expected[i] -= 2 if i in starts else 4
            if (i-1) % length:
                expected[i-1] -= 2
            if i % length:
                expected[i+1] -= 2
            expected[0] = 8*(q-1)-sum(expected)
        assert uv == expected
    return Q, sizes


def characteristic(K):
    # Coefficients of det(YI+K) from traces.
    g = len(K)
    cof = [1]
    power = [[int(i == j) for j in range(g)] for i in range(g)]
    traces = []
    for k in range(1, g+1):
        power = [[sum(power[i][l]*K[l][j] for l in range(g))
                  for j in range(g)] for i in range(g)]
        traces.append(sum(power[i][i] for i in range(g)))
        value, rem = divmod(sum((-1)**j * cof[k-1-j] * traces[j] for j in range(k)), k)
        assert rem == 0
        cof.append(value)
    return cof


def add(*terms):
    out = [0]*max(map(len, terms))
    for term in terms:
        for i, v in enumerate(term):
            out[i] += v
    return out


def multiply(x, y):
    out = [0]*(len(x)+len(y)-1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i+j] += a*b
    return out


def verify(t, b, h):
    assert 0 < b < t*(t-2) and (1 << (h-1)) < 5*t + 4 <= (1 << h)
    eps, delta = F(b, b+t), F(b*(t-1), b+t)
    assert 0 < eps < delta/(1+delta)
    k, q = 8*h, 2**h
    M, S = 256*t, 256*t*(k+b)
    Q, sizes = graph(h, M, S)
    g = len(Q)
    n = sum(sizes)
    assert g == 2*h+4
    length = q//4-1
    assert n-g-8*length >= 0
    N, R = q//2+32, 16*(q-1)
    assert n == M+S+N+R+h+1
    d = 8*(q-1)
    D = [1, 4, -d, k*M, 0, M*(d+256)]
    P = [1, -k, k, -d-256, d+256]
    T = [1, 3, M-4-d, d]
    A = [1, 4-M, M*k-d, 0, M*(d+256)]
    E = add(multiply([N+R+S, -q-31, S+k*q+512], T),
            multiply([M, -k*q], P), multiply([h+1], A))
    f = add(multiply([b], D), [0]+E)
    assert characteristic(Q) == D + [0]*(g-5)

    L = [[b*Q[i][j] + sizes[j] for j in range(g)] for i in range(g)]
    assert characteristic(L) == [1]+[v*b**i for i, v in enumerate(f[1:])]+[0]*(g-6)
    hurwitz(f)
    K = [[b*(i == j)+t*L[i][j] for j in range(g)] for i in range(g)]
    hurwitz(characteristic(K))
    x = solve(K, [b+t]*g)
    assert min(x) > 0 and len(set(x)) > 1
    for i in range(g):
        assert sum(K[i][j]*x[j] for j in range(g)) == b+t

    def value(poly):
        return sum(v*t**i for i, v in enumerate(poly))

    p, a, u = value(P), value(A), value(T)
    assert t*u > p and a > N*t*u
    v = [p, a, u]
    v.extend(a - (2**i + 32*(i == h-1))*t*u for i in range(h))
    v.extend((1+t*t*(2**i + 32*(i == h-1)))*u - (2**i)*t*p for i in range(h))
    v.append((1+t*t)*u)
    denom = b*value(D)+t*sum(w*z for w, z in zip(sizes, v))
    assert x == [F((b+t)*z, denom) for z in v]
    factor_check(length, t)
    print("order", n, "epsilon", eps, "delta", delta, "minimum activity", min(x),
          "cells", g, "path degree", 2*length, "residual polynomial", f)


def main():
    assert __debug__
    verify(3, 1, 5)
    verify(12, 4, 6)
    term = total = F(1)
    for i in range(1, 10):
        term *= F(441, 250*i)
        total += term
    assert F(99, 70)**2 > 2 and total > 3 + 2*F(99, 70)
    assert F(99, 70)*F(441, 500)/(1 - F(1, 6*16**2)) < F(5, 4)
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
