"""Sparse exact CTLN examples with distinct levels of equilibrium activity."""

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


def graph(length, q, c, sinks):
    m = 4 * length
    assert length >= 2 and q >= 2 and q * c == m and sinks > 0
    k, M, R = 4 * q, 8 * m, 4 * (q + m)
    sizes = [1, M, R, sinks]
    starts = {1 + i * length for i in range(4)}
    L = range(1, 1 + M)
    H = range(1 + M, 1 + M + R)
    S = range(1 + M + R, sum(sizes))
    # Local L coordinates are 0 (reference), 1..m (paths), then copies.
    rows = [tuple(L)]
    for i in range(M):
        parents = sorted((starts - {i}) | ({0} if i in starts else set()))
        row = [L[j] for j in parents]
        for copy in range(4):
            repl = {}
            if 1 <= i <= m:
                if i not in starts or copy < 2:
                    repl[(i - 1) % q] = i
                j = i - 1 if copy < 2 else i + 1
                if 1 <= j <= m and (j - 1) // length == (i - 1) // length:
                    assert (j - 1) % q not in repl
                    repl[(j - 1) % q] = j
            for h in range(q):
                col = q + repl[h] - 1 if h in repl else h
                row.append(H[copy * (q + m) + col])
        rows.append(tuple(row))
    for _ in range(4):
        for col in range(q + m):
            j = col - q + 1 if col >= q else 0
            h = (j - 1) % q if j else col
            row = [0]
            row.extend(L[0 if v == j else v] for v in range(h + 1, m + 1, q))
            rows.append(tuple(row))
    rows.extend([(0,)] * len(S))
    Q = [[0, M, 0, 0], [0, 4, k, 0], [1, c, 0, 0], [1, 0, 0, 0]]
    cell = [i for i in range(4) for _ in range(sizes[i])]
    assert len(rows) == len(cell)
    for i, row in enumerate(rows):
        assert i not in row and len(set(row)) == len(row) > 0
        counts = [0] * 4
        for v in row:
            assert 0 <= v < len(rows)
            counts[cell[v]] += 1
        assert counts == Q[cell[i]]

    def action(i):
        a = {v - L.start for v in rows[L[i]] if v in L}
        uv = [0] * (m + 1)
        for h in rows[L[i]]:
            if h in H:
                for v in rows[h]:
                    if v in L:
                        assert v - L.start <= m
                        uv[v - L.start] += 1
        return a, uv

    a0, uv0 = action(0)
    assert a0 == starts and uv0 == [0] + [4] * m
    for i in range(1, M):
        if i > m:
            assert rows[L[i]] == rows[L[0]]
            continue
        a, uv = action(i)
        assert a == ((starts - {i}) | ({0} if i in starts else set()))
        T = [0] * (m + 1)
        T[i] = 2 if i in starts else 4
        if (i - 1) % length:
            T[i - 1] = 2
        if i % length:
            T[i + 1] = 2
        assert [uv0[j] - uv[j] for j in range(1, m + 1)] == T[1:]
    return sizes, Q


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


def verify(t, b, length, q, c, sinks):
    assert 0 < b < t * (t - 2)
    s = F(t, b)
    eps, delta = 1 / (s + 1), (t - 1) / (s + 1)
    assert 0 < eps < delta / (1 + delta)
    sizes, Q = graph(length, q, c, sinks)
    n = sum(sizes)
    # On the four constant cells, b times the scaled negative Jacobian.
    K = [[b * ((i == j) + t * Q[i][j]) + t * sizes[j]
          for j in range(4)] for i in range(4)]
    x = solve(K, [b + t] * 4)
    assert min(x) > 0 and len(set(x)) > 1
    for i in range(4):
        assert sum(K[i][j] * x[j] for j in range(4)) == b + t
    # Direct characteristic polynomial of K via Newton's identities.
    cof = [1]
    power = [[int(i == j) for j in range(4)] for i in range(4)]
    traces = []
    for k in range(1, 5):
        power = [[sum(power[i][l] * K[l][j] for l in range(4))
                  for j in range(4)] for i in range(4)]
        traces.append(sum(power[i][i] for i in range(4)))
        value, rem = divmod(sum((-1)**j * cof[k-1-j] * traces[j] for j in range(k)), k)
        assert rem == 0
        cof.append(value)
    hurwitz(cof)
    _, M, R, S = sizes
    d, k = 4*q*c, 4*q
    A = 3*S - (M-4) - M*k - R*(c-3) - b*d
    B = (d-4)*S + k*(M-c) + M*k + R*(M-4) + b*M*k
    C = S*d
    assert n - 4 - 8*length >= 0
    # Equivalent stability on Q + J/b, before adding the positive identity.
    f = [b, n + 4*b, A, B, C]
    for y in range(5):
        h = [[(b*y if i == j else 0) + b*Q[i][j] + sizes[j]
              for j in range(4)] for i in range(4)]
        assert det(h) == b**3 * sum(z*y**(4-i) for i, z in enumerate(f))
    hurwitz(f)
    factor_check(length, t)
    print("t", t, "b", b, "order", n, "epsilon", eps, "delta", delta,
          "activities", *x)


def main():
    assert __debug__
    # A small specialization and two instances at the stated sufficient size.
    verify(3, 1, 3, 2, 6, 600)
    for t, b, j in [(3, 1, 2), (12, 4, 3)]:
        assert 8*j*j >= 5*t
        sinks = 32*j*(8*j+b)*(j+1)
        verify(t, b, 2*j*j, j, 8*j, sinks)
    term = total = F(1)
    for i in range(1, 10):
        term *= F(441, 250*i)
        total += term
    assert F(99, 70)**2 > 2 and total > 3 + 2*F(99, 70)
    assert F(99, 70)*F(441, 500)/(1 - F(1, 6*16**2)) < F(5, 4)
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
