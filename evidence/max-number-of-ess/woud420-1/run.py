"""Three lower bounds on the number of strict local maxima of a simplex quadratic."""

import json
from itertools import combinations
from math import comb


def game(rows, columns):
    cells = [
        (i, j, -1 if j == columns - 1 else 1)
        for j in range(columns)
        for i in range(rows)
    ]
    return [
        [
            (2 + (s == -1)) * (i == a and j == b)
            - 20 * (rows * (j == b) + s * t * (rows * (i == a) - 1))
            for a, b, t in cells
        ]
        for i, j, s in cells
    ]


def certificate(A, s):
    b = s[-1]
    r = s[:-1]
    H = [
        [A[i][b] + A[b][j] - A[b][b] - A[i][j] for j in r] + [A[i][b] - A[b][b]]
        for i in r
    ]
    d = 1
    for k, row in enumerate(H):
        pivot = row[k]
        if pivot <= 0:
            return False
        for a in H[k + 1 :]:
            for j in range(k + 1, len(s)):
                z = pivot * a[j] - a[k] * row[j]
                assert z % d == 0
                a[j] = z // d
        d = pivot
    # Multiply by the last leading minor to keep the stationary point integral.
    x = [0] * len(s)
    for i in reversed(range(len(r))):
        z = H[i][-1] * d - sum(H[i][j] * x[j] for j in range(i + 1, len(r)))
        assert z % H[i][i] == 0
        x[i] = z // H[i][i]
    x[-1] = d - sum(x)
    if min(x) <= 0:
        return False
    pay = [sum(row[j] * u for j, u in zip(s, x)) for row in A]
    assert all(pay[i] == pay[b] for i in s)
    return all(pay[j] < pay[b] for j in range(len(A)) if j not in s)


def supports(A):
    return [s for s in combinations(range(len(A)), 8) if certificate(A, s)]


def main():
    A = game(3, 6)
    B = game(4, 5)
    C = [row[:-1] for row in B[:-1]]
    small = supports(A)
    large = supports(B)
    middle = [s for s in large if 19 not in s]
    assert all(certificate(C, s) for s in middle)
    counts = [len(S) for S in (small, middle, large)]
    assert counts == [1260, 1800, 3000]
    for n, number in enumerate(counts, 18):
        print(n, number)
    print(json.dumps({"interval": [str(len(large)), str(comb(20, 10))]}))


if __name__ == "__main__":
    main()
