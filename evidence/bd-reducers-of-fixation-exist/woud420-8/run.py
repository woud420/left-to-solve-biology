"""Exact certificates for the unweighted graphs with three and four arms."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, gcd, lcm

import numpy as np

Q = 1 << 28


def check(condition):
    if not condition:
        raise ArithmeticError("certificate check failed")


def norm(v):
    return max(int(v.max()), -int(v.min()))


class Quotient:
    def __init__(self, sizes):
        self.sizes = sizes
        self.N = N = sum(sizes)
        m = len(sizes) // 2
        a, b = sizes[:2]
        check(list(sizes) == [a, b] * m)
        f = (a + 1) * (b + 1)
        reps = np.array(
            list(combinations_with_replacement(range(f), m)), dtype=np.int64
        )
        n = len(reps) - 2
        check(n == comb(f + m - 1, m) - 2 and n == {40: 73813, 51: 125578}[N])
        step = np.array([f**i for i in range(m)], dtype=np.int64)
        orbit = np.full(f**m, n, dtype=np.int64)
        reps = reps[1:-1]
        orbit[reps @ step] = np.arange(n)
        self.x = x = np.zeros((n, 2 * m), dtype=np.int64)
        x[:, 0::2], x[:, 1::2] = np.divmod(reps, b + 1)
        k = x.sum(axis=1)

        def connected(i, j):
            return i // 2 == j // 2 or (i % 2 == j % 2 == 1)

        deg = [
            sum(s for j, s in enumerate(sizes) if connected(i, j)) - 1
            for i in range(2 * m)
        ]
        scale = lcm(*deg)
        check(deg == [a + b - 1, a + m * b - 1] * m)
        self.degree = deg
        self.scale = scale
        edge = np.array(
            [
                [scale // deg[i] if connected(i, j) else 0 for j in range(2 * m)]
                for i in range(2 * m)
            ],
            dtype=np.int64,
        )
        up = (sizes - x) * (x @ edge)
        down = x * ((sizes - x) @ edge)
        self.A, self.B = up.sum(axis=1), down.sum(axis=1)
        check(np.min(self.A) > 0 and np.min(self.B) > 0)
        check(max(norm(self.A), norm(self.B)) < 8192)
        self.h = self.A * (k == N - 1)
        rates, dest = [], []
        for sign, rate in ((1, up), (-1, down)):
            target = np.zeros_like(rate)
            for i in range(2 * m):
                changed = reps.copy()
                changed[:, i // 2] += sign * (1 if i % 2 else b + 1) * (rate[:, i] > 0)
                changed.sort(axis=1)
                target[:, i] = orbit[changed @ step]
            check(
                np.array_equal(
                    target == n,
                    (rate > 0) & ((k + sign == 0) | (k + sign == N))[:, None],
                )
            )
            rates.append(np.where(target == n, 0, rate))
            dest.append(np.where(target == n, 0, target))
        self.rates, self.dest = rates, dest
        self.w = np.zeros((2, n), dtype=np.int64)
        for i, size in enumerate(sizes):
            self.w[0, (k == 1) & (x[:, i] == 1)] = size * m
            self.w[1, (k == N - 1) & (x[:, i] == size - 1)] = size * m
        check(np.all(self.w.sum(axis=1) == N))

    def apply(self, high, j, v):
        check(v.dtype == np.int64 and norm(v) < (1 << 46))
        diagonal = self.A if high == (j == 0) else self.B
        return diagonal * v - np.einsum("ij,ij->i", self.rates[j], v[self.dest[j]])

    def residual_base(self, high):
        x, sizes, N = self.x, self.sizes, self.N
        m = x.sum(axis=1)
        if high:
            den = self.scale
            p0 = den * np.ones_like(m)
            temp = ([15, 35] if N == 40 else [24, 41]) * (len(sizes) // 2)
            p1 = den - (m == 1) * (x @ temp)
            check(np.array_equal(self.apply(True, 0, p0), self.h * den))
            check(
                np.array_equal(
                    self.apply(True, 1, p0) + self.apply(True, 0, p1), self.h * den
                )
            )
        else:
            if N == 40:
                den, a = 1836, [3060, 1020]
                q = [2160, 2610, 825, 870, 300, 305]
            else:
                den, a = 308672, [403648, 201824]
                q = [249424, 267512, 130662, 133756, 67762, 68425]
            f = len(sizes)
            b = [
                [q[2 * ((i % 2) + (j % 2)) + int(i // 2 != j // 2)] for j in range(f)]
                for i in range(f)
            ]
            p0 = x @ (a * (f // 2))
            p1 = ((x @ b) * (sizes - x)).sum(axis=1) + (2 * m - N - 1) * (p0 // 2)
            check(
                np.array_equal(
                    self.apply(False, 0, p0) + self.apply(False, 1, p0),
                    self.h * N * den,
                )
            )
            z = self.apply(False, 1, p0) + self.apply(False, 0, p1)
            check(
                np.array_equal(z + self.apply(False, 1, p1), self.h * comb(N, 2) * den)
            )
            check(self.w[1] @ p0 == (N - 1) * N * den)
            check(self.w[1] @ p1 == comb(N - 1, 2) * N * den)
        check(self.w[0] @ p0 == N * den and self.w[0] @ p1 == 0)
        return den, self.apply(high, 1, p1)


def rational(model):
    n, k = model.x.shape
    terms = np.zeros((n + 1, 2 * k + 2, 3), dtype=np.int64)
    terms[:n, 0, 0] = np.arange(n)
    terms[:n, 0, 1] = model.B
    terms[:n, 0, 2] = model.A
    for j in range(2):
        cells = terms[:n, 1 + j * k : 1 + (j + 1) * k, :]
        cells[:, :, 0] = model.dest[j]
        cells[:, :, 2 - j] = -model.rates[j]
    terms[:n, -1, 0] = n
    terms[:n, -1, 2] = model.h
    i = np.flatnonzero(model.w[0])
    terms[n, : len(i), 0] = i
    terms[n, : len(i), 1] = -model.w[0, i]
    return model.N, terms


def check_rational(model):
    # At neutrality multiply the bordered matrix by scaled fixation values
    # and a final coordinate equal to minus their common denominator.
    N, terms = rational(model)
    check(N == model.N)
    u = [model.scale // d for d in model.degree]
    den = sum(x * v for x, v in zip(model.sizes, u))
    z = np.append(model.x @ u, -den)
    product = ((terms[:, :, 1] + terms[:, :, 2]) * z[terms[:, :, 0]]).sum(axis=1)
    check(not product[:-1].any() and product[-1] == -den)


def lift(p, d, high, n):
    """Power coefficients after t=(p+u)/d, sharing one integer denominator."""
    a = [1 if high else comb(n - j - 1, 2) for j in range(n - 2)]
    k = len(a) - 1
    return (
        [
            sum(
                a[i] * comb(i, j) * p ** (i - j) * d ** (k - i) for i in range(j, k + 1)
            )
            for j in range(k + 1)
        ],
        d**k,
    )


def bernstein_min(a):
    k = len(a) - 1
    return min(
        sum(
            a[j] * s**j * comb(i, j) * factorial(j) * factorial(k - j)
            for j in range(i + 1)
        )
        for s in (1, -1)
        for i in range(k + 1)
    )


def certify(model, mode, p, d, coeff):
    N = model.N
    high, lower = mode == "high", mode == "mirror"
    check(0 < p < d <= 16 and len(coeff) < N - 2)
    den, base = model.residual_base(high)
    us, ud = lift(p, d, high, N)
    # Divide before scaling to keep the integer arrays within their range.
    q, r = np.divmod(base, den)
    check(max(den, norm(q)) * (d * Q) < 2**58)
    a = (d * Q) * q + ((d * Q) * r) // den
    check(norm(a) < 2**58)

    h = model.h
    margin = np.zeros_like(h)
    prev = 0
    means = []
    for j, numerator in enumerate(us):
        u = (d * Q * numerator) // ud
        check(u >= 0 and u * norm(h) < 2**58)
        if j < len(coeff):
            v = coeff[j]
            check(v.shape == h.shape)
            f0 = model.apply(high, 0, v)
            f1 = model.apply(high, 1, v)
            check(d * norm(f0) < 2**59 and p * norm(f1) < 2**59)
            means.append(int(model.w[int(lower)] @ v))
        else:
            f0 = f1 = 0
            means.append(0)
        z = d * f0 + p * f1 + prev + (a if j == 0 else 0) - u * h
        prev = f1
        check(norm(z) < 2**55)
        if j == 0:
            margin += -z if lower else z
        else:
            margin -= np.abs(z)
        margin -= h + 1
    check(margin.min() > 0)
    gd = 1
    if lower:
        hi, gd = lift(p, d, False, N - 1)
        gap = [v * gd - N * Q * w for v, w in zip(means, hi + [0])]
    else:
        gap = [-v for v in means]
    if N == 40:
        num, denom = (9, 10) if mode == "low" else (1, 42)
    else:
        num, denom = (7, 10) if mode == "low" else (1, 75)
    scale = N * Q * gd * factorial(len(gap) - 1)
    check(denom * bernstein_min(gap) > num * scale)


# Only the proposal step below uses floating point. Failed proposals cannot pass
# the integer checks above for a false inequality.
def propose(model, mode, p, d, degree, bias):
    N = model.N
    high = mode == "high"
    den, base = model.residual_base(high)
    us, ud = lift(p, d, high, N)
    d0, d1 = (model.A, model.B) if high else (model.B, model.A)
    center = p / d
    diag = d0 + center * d1
    rows = np.hstack(model.rates) / diag[:, None]
    rows[:, model.x.shape[1] :] *= center
    idx = np.hstack(model.dest)
    down = model.rates[1].astype(float)

    def apply(x):
        return x - np.einsum("ij,ij->i", rows, x[idx])

    def dot(x, y):
        return np.einsum("i,i->", x, y)

    def small(x):
        return np.max(np.abs(x)) < 1.0e-11

    def bicgstab(b):
        x = np.zeros_like(b)
        for restart in range(4):
            r = b - apply(x) if restart else b
            if small(r):
                break
            shadow = np.ones_like(r)
            if restart:
                shadow += np.random.default_rng(100 + restart).normal(size=len(r))
            direction = r
            rho = dot(r, shadow)
            for _ in range(400):
                v = apply(direction)
                divisor = dot(v, shadow)
                if abs(divisor) < 1.0e-60:
                    break
                alpha = rho / divisor
                residual = r - alpha * v
                if small(residual):
                    x += alpha * direction
                    break
                w = apply(residual)
                omega = dot(w, residual) / dot(w, w)
                x += alpha * direction + omega * residual
                r = residual - omega * w
                if small(r):
                    break
                old, rho = rho, dot(r, shadow)
                if abs(old * omega) < 1.0e-70:
                    break
                direction = r + (rho * alpha / (omega * old)) * (direction - omega * v)
            if np.max(np.abs(b - apply(x))) < 5.0e-10:
                break
        return x

    out = []
    v = np.zeros_like(diag)
    for j in range(degree + 1):
        b = (us[j] / ud) * model.h
        if j == 0:
            b = b - base / den + bias
        else:
            b -= (d1 * v - np.einsum("ij,ij->i", down, v[model.dest[1]])) / d
        v = bicgstab(b / diag)
        out.append(np.rint(v * Q).astype(np.int64))
    return out


def det(A):
    # Fraction-free elimination with row interchanges.
    p, sign = 1, 1
    for k in range(len(A) - 1):
        i = next((i for i in range(k, len(A)) if A[i][k]), None)
        if i is None:
            return 0
        if i != k:
            A[k], A[i] = A[i], A[k]
            sign = -sign
        pivot = A[k][k]
        for i in range(k + 1, len(A)):
            for j in range(k + 1, len(A)):
                A[i][j], r = divmod(A[i][j] * pivot - A[i][k] * A[k][j], p)
                check(r == 0)
        p = pivot
    return sign * A[-1][-1]


def border(m, a, b):
    d, D = a + b - 1, a + m * b - 1
    c, q = a - 1, m * b
    H1 = a * c + a * b * (m + 1) + b * (b - 1)
    H2 = a * c + a * b * (2 * m + 1) + b * (b - 1) * (m + 1)
    G = 2 * a * c * c + c * (5 * c + 4) * q + (3 * c + 2) * q * q - c * b * q * (q - b)
    left = [
        [2 * (D + b * d), 0, -2 * b * d, 0, 0, 0, 1],
        [0, 2 * b * d, 0, -2 * b * d, 0, 0, 1],
        [-c * D, 0, a * D + m * b * d, -(m - 1) * b * d, -(b - 1) * d, 0, 1],
        [0, -a * D, -b * d, a * D + 2 * b * d, 0, -b * d, 1],
        [
            0,
            0,
            -2 * a * D,
            0,
            2 * (a * D + ((m - 1) * b + 1) * d),
            -2 * (m - 1) * b * d,
            1,
        ],
        [0, 0, 0, -2 * a * D, -2 * (b - 1) * d, 2 * (a * D + b * d), 1],
        [
            c * D,
            (m - 1) * a * D,
            b * d - a * D,
            (m - 1) * (b * d - a * D),
            -(b - 1) * d,
            -(m - 1) * b * d,
            0,
        ],
    ]
    check(det(left) == -16 * b * (m - 1) * d * d * H1 * H2 * G)


def tangencies():
    for m in range(2, 15):
        for a in range(2, 15):
            for b in range(2, 15):
                border(m, a, b)
    hits = set()
    for x in (1, 2):
        for y in range(1, 301):
            if gcd(x, y) != 1:
                continue
            for b in range(4, 79):
                den = x * (y * y * b - (x + y) * (2 * x + 3 * y))
                if den <= 0:
                    continue
                g, r = divmod(2 * (x + y) ** 2 + x * y * b * b, den)
                m, t = divmod(g * y, b)
                if not r and not t and m >= 2:
                    hits.add((m, g * x + 1, b))
    check(
        hits
        == {
            (7, 15, 6),
            (3, 9, 8),
            (12, 16, 5),
            (2, 6, 10),
            (35, 21, 4),
            (4, 4, 6),
            (2, 21, 15),
            (5, 15, 7),
        }
    )
    return sorted(hits, key=lambda case: case[0] * (case[1] + case[2]))


def solve(A, b):
    aug = [[F(v) for v in row] + [F(t)] for row, t in zip(A, b)]
    n = len(A[0])
    for j in range(n):
        k = next(i for i in range(j, len(A)) if aug[i][j])
        aug[k], aug[j] = aug[j], aug[k]
        p = aug[j][j]
        aug[j] = [t / p for t in aug[j]]
        for i, row in enumerate(aug):
            if i != j and row[j]:
                aug[i] = [a - row[j] * w for a, w in zip(row, aug[j])]
    check(all(not any(row) for row in aug[n:]))
    return [row[-1] for row in aug[:n]]


def subprofile(atoms):
    pairs = {}
    for j in atoms:
        r, s = pairs.get(j // 2, (0, 0))
        pairs[j // 2] = (r + 1, s) if not j % 2 else (r, s + 1)
    return tuple(sorted(pairs.values()))


def weak(m, a, b):
    n = m * (a + b)
    d, D = a + b - 1, a + m * b - 1
    levels = sorted(
        {
            subprofile(atoms)
            for k in range(1, 4)
            for atoms in combinations_with_replacement(range(2 * min(m, 3)), k)
        }
    )
    ind = {z: i for i, z in enumerate(levels)}

    # Each variable counts mutant subsets of a given nonempty profile.
    def values(x):
        atoms = [j for j, v in enumerate(x) for _ in range(v)]
        vals = [0] * len(levels)
        for k in (1, 2, 3):
            for group in combinations(atoms, k):
                vals[ind[subprofile(group)]] += 1
        return vals

    def total(profile):
        count = factorial(m) // factorial(m - len(profile))
        for r in Counter(profile).values():
            count //= factorial(r)
        for i, j in profile:
            count *= comb(a, i) * comb(b, j)
        return count

    A, U = [], []
    for s in levels:
        x = [e for pair in s for e in pair] + [0] * (2 * (m - len(s)))
        y = [size - v for size, v in zip([a, b] * m, x)]
        baseline = values(x)
        rows = []
        for source, target, move in ((x, y, 1), (y, x, -1)):
            row = [0] * len(levels)
            inner = sum(source[1::2])
            for j, out in enumerate(target):
                hub = inner if j % 2 else source[j + 1]
                weight = out * (D * source[j // 2 * 2] + d * hub)
                if not weight:
                    continue
                neighbor = x.copy()
                neighbor[j] += move
                changed = values(neighbor)
                for i, w in enumerate(changed):
                    row[i] += weight * (w - baseline[i])
            rows.append(row)
        U.append(rows[0])
        A.append([-u - v for u, v in zip(*rows)])
    A.append([total(s) for s in levels])
    f = solve(A, [0] * len(levels) + [1])
    coefficients = []
    for j in range(3):
        p = (a * f[ind[((1, 0),)]] + b * f[ind[((0, 1),)]]) / (a + b)
        coefficients.append(p)
        if j < 2:
            rhs = [sum(w * q for w, q in zip(row, f)) for row in U]
            f = solve(A, rhs + [0])
    check(coefficients[:2] == [F(1, n), F(n - 1, 2 * n)])
    gap = F((n - 1) * (n - 5), 12 * n) - coefficients[2]
    print(n, "weak gap", gap)
    check(gap > 0)


def high(m, a, b):
    u, v = F(1, a + b - 1), F(1, a + b * m - 1)
    t = (a - 1) * u + b * v
    s = a * u + (b * m - 1) * v

    def pair(t, u, s, v):
        return ((t - v) * s + (s - u) * t) / (2 - u - v)

    x, y, z = pair(t, u, t, u), pair(s, v, s, v), pair(t, u, s, v)
    gap = (
        a * ((a - 1) * u * x + b * u * z - t * t)
        + b * (a * v * z + (m * b - 1) * v * y - s * s)
    ) / (a + b)
    print(m * (a + b), "high gap", gap)
    check(gap > 0)


if __name__ == "__main__":
    for case in tangencies():
        weak(*case)
        high(*case)
    for sizes in ([4, 6] * 4, [9, 8] * 3):
        model = Quotient(sizes)
        check_rational(model)
        tests = [("high", 1, 4, 14, 0.005), ("low", 1, 4, 16, 0.07)]
        for mode, sign in (("low", 1), ("mirror", -1)):
            for p, d, degree, mag in (
                (5, 8, 17, 0.022),
                (13, 16, 15, 0.035),
                (15, 16, 22, 0.05),
            ):
                tests.append((mode, p, d, degree, sign * mag))
        for args in tests:
            y = propose(model, *args)
            certify(model, *args[:3], y)
            print("verified", model.N, *args[:4], flush=True)
    print(json.dumps({"interval": ["1", "1"]}))
