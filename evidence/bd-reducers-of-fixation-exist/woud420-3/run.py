"""Exact fixation comparison for a two-class family of weighted complete graphs."""

import json
import sys
from fractions import Fraction as F
from itertools import pairwise
from math import gcd, prod


def weights(b):
    p = b * (b + 1)
    return p, 2 * (p - 1), b * b - 2


def rates(b, i, j):
    p, q, v = weights(b)
    return (
        (2 - i) * (i + j) * q,
        (b - j) * (i * p + j * v),
        i * (b + 2 - i - j) * q,
        j * ((2 - i) * p + (b - j) * v),
    )


def system(b):
    p, q, v = weights(b)
    assert q + b * p == 2 * q + (b - 1) * v
    states = [(i, j) for j in range(b + 1) for i in range(3) if 0 < i + j < b + 2]
    index = {s: k for k, s in enumerate(states)}
    m = len(states)
    matrix = []
    for k, (i, j) in enumerate(states):
        upa, upb, dna, dnb = rates(b, i, j)
        # Count ordered parent-target pairs by the two vertex classes.
        assert upa == (2 - i) * (q * i + q * j)
        assert upb == (b - j) * (p * i + v * j)
        assert dna == i * (q * (2 - i) + q * (b - j))
        assert dnb == j * (p * (2 - i) + v * (b - j))
        row = [(k, dna + dnb, upa + upb)]
        for t, u, w in [
            ((i + 1, j), 0, upa),
            ((i, j + 1), 0, upb),
            ((i - 1, j), dna, 0),
            ((i, j - 1), dnb, 0),
        ]:
            if (u or w) and t != (0, 0):
                col = m if t == (2, b) else index[t]
                row.append((col, -u, -w))
        g = gcd(*(x for _, u, w in row for x in (u, w)))
        matrix.append([(j0, u // g, w // g) for j0, u, w in row])
    sign = (-1) ** m
    initial = [(index[1, 0], sign * 2, 0), (index[0, 1], sign * b, 0)]
    return matrix, initial


def determinant(A, width, offset):
    n = len(A)
    front = {0: 1}
    for k, row in enumerate(A):
        nxt = {}
        must = (1 << max(0, k - offset)) - 1
        for j, u, v in row:
            if j >= n:
                continue
            bit = 1 << j
            for used, value in front.items():
                if used & bit:
                    continue
                chosen = used | bit
                if chosen & must != must:
                    continue
                z = u * value
                if v:
                    z += (v * value) << width
                if (used >> j).bit_count() % 2:
                    z = -z
                nxt[chosen] = nxt.get(chosen, 0) + z
        front = nxt
    value = front[(1 << n) - 1]
    # Center the signed coefficients by adding half a radix in each digit.
    span = width // 8
    half = 1 << (width - 1)
    bias = int.from_bytes((b"\x00" * (span - 1) + b"\x80") * (n + 1), "little")
    raw = (value + bias).to_bytes(span * (n + 1), "little")
    return [
        int.from_bytes(raw[j : j + span], "little") - half
        for j in range(0, len(raw), span)
    ]


def divide(poly):
    out = [0] * (len(poly) - 1)
    carry = 0
    for i in range(len(out), 0, -1):
        carry += poly[i]
        out[i - 1] = carry
    assert poly[0] + carry == 0
    return out


def certify(n):
    b = n - 2
    A, initial = system(b)
    cap = n * prod(sum(abs(x) + abs(y) for _, x, y in row) for row in A)
    width = (cap.bit_length() + 8) // 8 * 8
    assert cap < 1 << (width - 1)
    D = determinant(A, width, 2)
    S = determinant([initial] + A, width, 3)
    assert S[-1] == 0 and sum(D) == sum(S) > 0
    assert all(x >= 0 for x in D + S)
    gap = [0] * (len(D) + n - 1)
    rolling = 0
    for i in range(len(gap)):
        if i < len(D):
            rolling += S[i]
        if i >= n:
            rolling -= S[i - n]
        gap[i] = -rolling
        if i + 1 >= n:
            gap[i] += n * D[i + 1 - n]
    quotient = divide(divide(gap))
    assert all(x >= 0 for x in quotient) and any(quotient)
    return S[:-1], [n * x for x in D]


def solve(rows, n):
    for k in range(n):
        pivot = next(i for i in range(k, len(rows)) if rows[i][k])
        rows[pivot], rows[k] = rows[k], rows[pivot]
        skew = rows[k][k]
        rows[k] = [F(v, skew) for v in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[k]:
                rows[i] = [v - row[k] * w for v, w in zip(row, rows[k])]
    assert all(not any(r) for r in rows[n:])
    return [r[-1] for r in rows[:n]]


def weak(b):
    n = b + 2
    p, q, _ = weights(b)
    h = (
        (b * b + 3 * b - 2)
        * (2 * b**3 + 5 * b * b - 2)
        * (2 * b**5 + 11 * b**4 + 10 * b**3 - 10 * b * b - 8 * b + 4)
    )
    scale = 24 * b * b * n * h
    terms = [(d - k, k) for d in range(1, 4) for k in range(d + 1) if d - k <= 2]

    def basis(i, j):
        return [i**a * j**c for a, c in terms]

    def value(u, i, j):
        return sum(x * y for x, y in zip(u, basis(i, j)))

    def average(u):
        return F(2 * value(u, 1, 0) + b * value(u, 0, 1), scale * n)

    solution = [[F(scale * t, 2 * p + b * q) for t in [p, q, 0, 0, 0, 0, 0, 0]]]
    for order in range(3):
        rows = []
        for i in range(3):
            for j in range(6):
                rate = rates(b, i, j)
                neighbors = [
                    basis(i + 1, j),
                    basis(i, j + 1),
                    basis(i - 1, j),
                    basis(i, j - 1),
                ]
                delta = [[a - c for a, c in zip(v, basis(i, j))] for v in neighbors]
                left = [sum(a * c for a, c in zip(rate, d)) for d in zip(*delta)]
                right = 0
                if order:
                    right = -sum(
                        rate[k] * sum(a * c for a, c in zip(delta[k], solution[-1]))
                        for k in (0, 1)
                    )
                rows.append(left + [right])
        rows.append(basis(2, b) + [scale if not order else 0])
        u = solve(rows, len(terms))
        if order:
            solution.append(u)
        else:
            assert u == solution[0]
    c = b * (b - 1) ** 2 * n * (2 * b - 1) * (b * b + 2 * b - 2)
    assert average(solution[0]) == F(1, n)
    assert average(solution[1]) == F(n - 1, 2 * n)
    assert average(solution[2]) == F((n - 1) * (n - 5), 12 * n) - F(c, 12 * h)
    return [v for block in solution for v in block]


def strong(b):
    def down(i, j):
        a, c, d, e = rates(b, i, j)
        return F(d + e, a + c)

    def pair(i, j):
        a, c, d, e = rates(b, i, j)
        return (d * (ta if i == 2 else tb) + e * (tb if j == 2 else ta)) / (a + c)

    def correction(i, j):
        a, c, _, _ = rates(b, i, j)
        return (a * pair(i + 1, j) + c * pair(i, j + 1)) / (a + c) - down(i, j) ** 2

    ta = down(1, 0)
    tb = down(0, 1)
    assert 2 * ta + b * tb == b + 2
    expected = F(
        2 * (b - 1) ** 2 * (b + 2) ** 2 * (b * b + 2 * b - 2),
        b
        * (b * b + 2 * b + 2)
        * (b**3 + 3 * b * b + 2 * b - 2)
        * (2 * b**3 + 3 * b * b + b - 2),
    )
    assert 2 * correction(1, 0) + b * correction(0, 1) == (b + 2) * expected


def family_check():
    samples = [weak(b) for b in range(6, 31)]
    for coeff in zip(*samples):
        for _ in range(16):
            coeff = [v - u for u, v in pairwise(coeff)]
        assert not any(coeff)
    for b in range(3, 64):
        strong(b)
    print("Neutral and large-fitness identities verified", flush=True)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--polynomials":
        n = int(sys.argv[2])
        assert 4 <= n <= 150
        num, den = certify(n)
        print(json.dumps({"order": n, "numerator": num, "denominator": den}))
        return
    family_check()
    for n in range(4, 151):
        certify(n)
        if n % 10 == 0:
            print("Verified every order from 4 to", n, flush=True)
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
