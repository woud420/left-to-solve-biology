"""An 80-vertex regular CTLN with an exact full-matrix stability check."""

import json
from fractions import Fraction as F
from itertools import count
from math import lcm

L = (
    (-1, 1, 1, 1),
    (-1, 0, -1, 1),
    (-1, 1, 0, 0),
    (-1, 0, 0, 0),
)
V = (0, 2, 3, 6)
CHOICES = (
    (0, 1, 2, 3, 6),
    (1, 2, 3, 4, 8),
    (0, 5, 6, 7, 9),
    (4, 5, 7, 8, 9),
)
FIRST = {0, 4, 6, 7, 8}


def graph():
    N = [[] for _ in range(80)]
    for p in range(10):
        for j in range(4):
            # A source site supplies two vertices. A zero sign means that
            # both rows choose the same vertex. Alternate such choices.
            blank = count()
            y = 4 * p + j
            for q in range(10):
                for i in range(4):
                    u = 4 * q + i
                    off = (p + V[j] - q - V[i]) % 10
                    if off not in CHOICES[i] or (off in FIRST) != (j in (0, 3)):
                        continue
                    sign = L[i][j] if p == q else 0
                    bits = (
                        (0, 1)
                        if sign == 1
                        else (1, 0)
                        if sign == -1
                        else (next(blank) % 2,) * 2
                    )
                    for a, b in enumerate(bits):
                        N[2 * u + a].append(2 * y + b)
            assert next(blank) % 2 == 0
    return N


def charpoly(N):
    n = len(N)
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    traces = [0]
    coeff = [1]
    for k in range(1, n + 1):
        U = [[sum(U[h][j] for h in row) for j in range(n)] for row in N]
        traces.append(sum(U[i][i] for i in range(n)))
        q, r = divmod(-sum(coeff[k - i] * traces[i] for i in range(1, k + 1)), k)
        assert not r
        coeff.append(q)
    return coeff


def multiply(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for j, x in enumerate(a):
        for i, y in enumerate(b):
            out[i + j] += x * y
    return out


def substitute(a, h, t):
    # Descending coefficients of det((lambda+h)I + t M) for a = charpoly(M).
    out = [a[0]]
    for k, c in enumerate(a[1:], 1):
        out = multiply(out, [1, h])
        out[-1] += (-t) ** k * c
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


def solve(N, eps, delta, tail):
    assert 0 < eps < delta / (1 + delta)
    h = 1 - eps
    t = 1 + delta / eps
    d = eps + 10 * (eps + delta) + 80 * h
    assert d > 0
    level = 1 / d
    for i, row in enumerate(N):
        assert len(row) == len(set(row)) == 10 and i not in row
        assert level * (1 + len(row) * (1 + delta) + (79 - len(row)) * h) == 1
    jac = multiply([1, d], substitute(tail, eps, eps + delta))
    assert jac[0] == 1 and jac[1] == 80 and len(jac) == 81
    D = lcm(eps.denominator, delta.denominator)
    integer = []
    for i, c in enumerate(jac):
        u = F(c) * D**i
        assert u.denominator == 1
        integer.append(u.numerator)
    dets = minors(integer)
    assert len(dets) == 80 and min(dets) > 0
    print(
        "weights",
        eps,
        delta,
        "t",
        t,
        "activity",
        level,
        "positive Hurwitz minors",
        len(dets),
    )


def analytic_constants():
    # The bound used in the large-ratio step of the analytic argument.
    c = F(29, 100) * F(98, 100)
    assert c == F(2842, 10000) and F(98, 100) > 13 * F(261, 1000) * c
    assert 2 * sum(F(6, 7) ** j / j for j in range(1, 51, 2)) > F(51, 20)
    assert c * F(51, 20) > 1 - c
    assert F(29, 100) * F(52, 100) ** 2 / 2 + F(8, 10**6) < F(4, 100)
    assert (1 - F(23, 100)) ** 4 > F(1, 3)


def main():
    analytic_constants()
    N = graph()
    assert len(N) == 80
    assert all(
        len(row) == len(set(row)) == 10
        and i not in row
        and min(row) >= 0
        and max(row) < 80
        for i, row in enumerate(N)
    )
    assert all(sum(j in row for row in N) == 10 for j in range(80))
    P = charpoly(N)
    factor = [1, 1, 4, 2, 2]
    tail = [1] + [0] * 39
    for _ in range(10):
        tail = multiply(tail, factor)
    assert P == multiply([1, -10], tail)
    assert min(minors(substitute(factor, 5, 18))) > 0
    assert minors(substitute(factor, 25, 91))[2] < 0
    print("80 vertices, missing degrees 10, quartic", factor)
    solve(N, F(1, 4), F(1, 2), tail)
    solve(N, F(25, 43), F(65, 43), tail)
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
