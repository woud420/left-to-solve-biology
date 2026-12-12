"""Exact CTLN certificates for a spectral lower bound and balanced examples."""

import itertools
import json
from fractions import Fraction as F

import numpy as np


def grid(m):
    g = 2 * m
    paths = []
    T = np.zeros((m * g, m * g), dtype=np.int16)
    for j in range(m):
        order = [j]
        for i in range(1, m):
            order.extend([(j - i) % g, (j + i) % g])
        order.append((j - m) % g)
        assert sorted(order) == list(range(g))
        for i, x in enumerate(order):
            for y in (order[max(i - 1, 0)], order[min(i + 1, g - 1)]):
                T[j * g + x, y::g] = 1
        nodes = [j * g + x for x in order]
        paths.extend([nodes[:m], nodes[m:][::-1]])
    assert sorted(x for p in paths for x in p) == list(range(m * g))
    assert np.all(T.sum(axis=0) == g) and np.all(T.sum(axis=1) == g)
    assert np.all(T @ T == 2)
    assert sorted(p[0] for p in paths) == np.flatnonzero(np.diag(T)).tolist()
    return T, paths


R = np.array([[-1, 1], [-1, -1]], dtype=np.int8)
I = np.eye(2, dtype=np.int8)
J = np.ones((2, 2), dtype=np.int8)
H = np.array([[1, 1], [1, -1]], dtype=np.int8)
W = np.kron(H, H)
B = np.kron(I, R)


def signed(T, paths):
    block = np.zeros((len(T), 4, len(T), 4), dtype=np.int8)
    for path in paths:
        block[path[0], :, path[0], :] = B
        for x, y in itertools.pairwise(path):
            block[x, :, y, :] = W
            block[y, :, x, :] = -W
    return block.reshape(4 * len(T), 4 * len(T))


def graph(T, L, pad):
    groups = np.kron(T.astype(np.int8), J)
    starts = np.diag(groups) == 1
    k = len(groups)
    N = np.zeros((4 * k + pad, 4 * k + pad), dtype=np.int8)
    for col in range(k):
        unused = []
        for row in np.flatnonzero(groups[:, col]):
            block = L[2 * row : 2 * row + 2, 2 * col : 2 * col + 2]
            if block[0, 0]:
                assert np.all(np.abs(block) == 1)
                for i in range(2):
                    for j in range(2):
                        a, b = 4 * row + 2 * i, 4 * col + 2 * j
                        N[a : a + 2, b : b + 2] = I if block[i, j] == 1 else J - I
            else:
                assert not block.any()
                unused.append(int(row))
        assert len(unused) % 2 == int(starts[col])
        if len(unused) % 2:
            row = next(i for i in unused if not starts[i])
            unused.remove(row)
            N[4 * row : 4 * row + 4, 4 * col : 4 * col + 4] = np.kron(I, J)
        for i, row in enumerate(unused):
            b = 4 * col + 2 * (i % 2)
            N[4 * row : 4 * row + 4, b : b + 2] = 1
    N[4 * k :, :] = N[0, :]
    return N


def path_factor(m, t):
    u, v = [1], [1, 1]
    for i in range(2, m + 1):
        w = [a + b for a, b in zip(v + [0], [0] + v)]
        for j, a in enumerate(u):
            w[j + 2] += 4 * t * t * a
        u, v = v, w
    diff = v[:]
    for j, a in enumerate(u):
        diff[j + 1] -= t * a
    ans = product(diff, diff)
    for j, a in enumerate(product(u, u)):
        ans[j + 2] += t * t * a
    return ans


def transformed(m):
    A = np.zeros((4 * m, 4 * m), dtype=np.int8)
    A[:4, :4] = B
    for i in range(m):
        k = 4 * i
        alpha = 1 if i % 2 else 4
        block = alpha * np.eye(4, dtype=np.int8)
        if i:
            A[k : k + 4, k - 4 : k] = -block
        if i + 1 < m:
            A[k : k + 4, k + 4 : k + 8] = block
    return A


def actions(m, T, paths, L, N):
    n = 16 * m * m
    core = N[:n, :n]
    a, b = core[::2, ::2], core[::2, 1::2]
    assert np.array_equal(a, core[1::2, 1::2])
    assert np.array_equal(b, core[1::2, ::2])
    assert np.array_equal(a - b, L)
    S = a + b
    target = 2 * np.kron(T.astype(np.int8), J)
    for i in range(2):
        assert np.array_equal(S[i::2, 0::2] + S[i::2, 1::2], target)
    D = S[::2] - S[1::2]
    assert np.array_equal(D[:, ::2], -D[:, 1::2])
    starts = np.diag(target) > 0
    assert not np.any(D[starts]) and not np.any(D[:, ::2][:, ~starts])
    # Check the full action after changing the path bases.
    basis = np.zeros((4 * m, 4 * m), dtype=np.int8)
    Id = np.eye(4, dtype=np.int8)
    assert np.array_equal(W @ W, 4 * Id)
    for i in range(m):
        basis[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = W if i % 2 else Id
    reduced = transformed(m)
    for p in paths:
        indices = [4 * i + k for i in p for k in range(4)]
        expected = np.zeros((len(L), 4 * m), dtype=np.int8)
        expected[indices, :] = basis @ reduced
        assert np.array_equal(L[:, indices] @ basis, expected)
    return reduced


def trace_check(reduced, t, poly):
    # Newton identities in the integer path basis.
    n = len(reduced)
    A = reduced.astype(object) * t + np.eye(n, dtype=object)
    assert all(isinstance(v, int) for v in A.flat)
    P = np.eye(n, dtype=object)
    traces, co = [0], [1]
    for i in range(1, n + 1):
        P = P @ A
        traces.append(sum(P[j, j] for j in range(n)))
        c, r = divmod(
            sum((-1) ** (j - 1) * traces[j] * co[i - j] for j in range(1, i + 1)), i
        )
        assert r == 0
        co.append(c)
    assert co == product(poly, poly)


def verify(m, pad):
    assert 2 <= m <= 8 and 0 <= pad <= 1
    eps, delta = F(1, 4), F(1, 2)
    assert 0 < eps < delta / (1 + delta)
    s, t = 1 / eps - 1, 1 + delta / eps
    assert s == t == 3
    s, t = int(s), int(t)
    T, paths = grid(m)
    L = signed(T, paths)
    N = graph(T, L, pad)
    n, d = len(N), 8 * m
    assert n == 16 * m * m + pad
    assert N.min() == 0 and N.max() == 1 and not np.diag(N).any()
    degree = N.sum(axis=1, dtype=np.int64)
    assert d > 0 and np.all(degree == d)
    assert np.all(N[: n - pad, : n - pad].sum(axis=0, dtype=np.int64) == d)
    if pad:
        assert not N[:, -1].any() and np.array_equal(N[-1], N[0])
    level = F(s + 1, 1 + t * d + s * n)
    assert level > 0
    for k in degree:
        a = int(k)
        assert level * (1 + (n - 1 - a) * (1 - eps) + a * (1 + delta)) == 1
    reduced = actions(m, T, paths, L, N)
    f = path_factor(m, t)
    trace_check(reduced, t, f)
    factors = [([1, 1 + t * d + s * n], 1), ([1, 1], n - 1 - 8 * m * m), (f, 4 * m)]
    for factor, _ in factors:
        assert hurwitz(factor)
    full = expand(factors)
    assert len(full) == n + 1 and min(full) > 0 and full[1] == 4 * n
    print(
        "m",
        m,
        "vertices",
        n,
        "missing per row",
        d,
        "activity",
        level,
        "degree",
        len(full) - 1,
        "factor",
        f,
    )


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


AUX = (
    (556697, (1, 0)),
    (512465, (1, -1)),
    (85571, (1, -2)),
    (198102, (1, -3, 1)),
    (19566, (1, -4, 1)),
    (16625, (1, -4, 2)),
    (95378, (1, -5, 6, -1)),
    (10770, (1, -6, 8, -1)),
    (2965, (1, -6, 9, -3)),
    (2450, (1, -6, 9, -1)),
    (28157, (1, -7, 13, -7, 1)),
    (31503, (1, -7, 14, -8, 1)),
    (10581, (1, -9, 26, -29, 11, -1)),
    (5778, (1, -9, 27, -32, 13, -1)),
    (15367, (1, -9, 27, -31, 12, -1)),
    (12294, (1, -9, 28, -35, 15, -1)),
    (63, (1, -10, 33, -40, 12, -1)),
    (144, (1, -10, 33, -40, 16, -1)),
    (1327, (1, -11, 42, -68, 46, -12, 1)),
    (23, (1, -11, 42, -68, 47, -13, 1)),
    (752, (1, -11, 42, -67, 45, -12, 1)),
    (880, (1, -11, 43, -74, 55, -14, 1)),
    (1310, (1, -11, 43, -73, 53, -15, 1)),
    (2436, (1, -11, 43, -72, 51, -14, 1)),
    (2389, (1, -11, 44, -79, 63, -18, 1)),
    (270, (1, -11, 44, -78, 59, -15, 1)),
    (107, (1, -12, 53, -106, 96, -34, 3)),
    (172, (1, -13, 61, -133, 142, -71, 15, -1)),
    (303, (1, -13, 61, -131, 136, -66, 14, -1)),
    (1896, (1, -13, 62, -136, 144, -71, 15, -1)),
    (598, (1, -13, 62, -135, 140, -67, 14, -1)),
    (231, (1, -13, 63, -144, 160, -80, 16, -1)),
    (5395, (1, -13, 63, -143, 157, -78, 16, -1)),
    (4725, (1, -13, 63, -143, 158, -81, 17, -1)),
    (12, (1, -13, 63, -143, 159, -82, 17, -1)),
    (758, (1, -13, 63, -142, 153, -75, 15, -1)),
    (4118, (1, -13, 64, -150, 172, -89, 18, -1)),
)
W_DEN = 10**6
X_DEN = 10**10
# fmt: off
CRITICAL = (
    695504655, 746473134, 762027207, 855233500, 903727671, 939943158, 949771874,
    964197894, 1022618967, 1033971805, 1078658081, 1101045863, 1145396363, 1176414309,
    1189885128, 1203386270, 1209578135, 1217798897, 1250123666, 1288986909, 1350143083,
    1408177331, 1434425043, 1467264275, 1473905348, 1499585347, 1533149325, 1633268935,
    1792906342, 2173908637, 2207780813, 2398865115, 2475901486, 2541801155, 2748052789,
    2812344468, 2861219388, 2901449324, 2932030014, 2973774671, 2993817141, 3041960237,
    3076811686, 3137769718, 3321189432, 3372562919, 3391431715, 4290826871, 4343910705,
    4512134034, 4559631819, 4641414812, 4757056885, 4792548888, 4995508391, 5084761581,
    5120836071, 5233714580, 5361234432, 5540107978, 5702225553, 5792353992, 5945782838,
    6000134161, 6118249105, 6153369698, 6250594562, 6277618287, 6407506339, 6737996379,
    6785040369, 6809494136, 7085139055, 7138708897, 7242939030, 7473522279, 7663341523,
    12052279079, 12564624376, 12612367516, 12695916383, 12886824731, 13219698373,
    13260434653, 13417658928, 13593598549, 13751963539, 13810921312, 14405033641,
    14761849398, 14981630737, 15248285064, 16036926535, 16214989067, 16493066246,
    16772513994, 16885610753, 17212692775, 17318263860, 17656077739, 17681735221,
    17846979689, 17949069745, 17984631681, 18054980530, 18812245433, 18862981383,
    18994925792, 19138355417, 19267306502, 19416276920, 20489359363, 20987928917,
    21151449538, 21313198872, 21326634651, 21507224780, 21678392269, 22370994183,
    22427284996, 22542155667, 22941647894, 23299368846, 23585761012, 24333785135,
    24883330591, 28074034525, 28185395345, 28859022546, 29071915014, 29870376447,
    30040129747, 30333159118, 30465320980, 30532218926, 30668606426, 30760839836,
    31843379147, 33153894506, 33830786588, 34429678734, 34633330475, 35129560759,
    35237606927, 35472945869, 35887852720, 36073704564, 36247377367, 36880525761,
    37019947527, 37901146367, 38170455161, 38269119760, 38289826263, 38865052933,
    40008574163, 40339532134, 40860284014, 41547690321, 41592259386, 41755670564,
    42159822570, 42354967328, 42807741116, 43103962770, 45049199414, 45404802920,
    45746861706, 45930440867, 46024117892, 46596811574, 46749315041, 46898461069,
    47227049567, 47595947529, 48028228916, 48067245201, 48428625158, 49152437891,
    49922914175, 50292505840, 54481700334, 56488475183,
)
# fmt: on


def log_mantissa(a, b):
    # Floor every odd term of the atanh series after scaling by LOG_DEN.
    assert b <= a <= 2 * b
    n, d = a - b, a + b
    n2, d2 = n * n, d * d
    total = 0
    for j in range(1, 25, 2):
        total += (2 * LOG_DEN * n) // (j * d)
        n *= n2
        d *= d2
    return total


LOG_DEN = 10**12
LOG_TWO = log_mantissa(2, 1)


def log_upper(a, b):
    assert a > 0 and b > 0
    shift = a.bit_length() - b.bit_length()
    if shift >= 0:
        b <<= shift
    else:
        a <<= -shift
    if a < b:
        a *= 2
        shift -= 1
    return log_mantissa(a, b) + 13 + shift * (LOG_TWO + (13 if shift > 0 else 0))


def poly_range(poly, u, v):
    assert 0 < u < v
    lo = hi = poly[0]
    den = 1
    for x in poly[1:]:
        den *= X_DEN
        lo = min(lo * u, lo * v) + x * den
        hi = max(hi * u, hi * v) + x * den
    return lo, hi, den


def stationary_numerator():
    # With A the product of the f, accumulate B = A sum(weight * f'/f).
    a, b = [1], [0]
    for weight, f in AUX:
        assert f[0] == 1 and weight > 0
        der = [weight * c * (len(f) - 1 - i) for i, c in enumerate(f[:-1])]
        u, v = product(a, der), product(b, f)
        assert len(v) == len(u) + 1
        b = [x + y for x, y in zip([0] + u, v)]
        a = product(a, f)
    return [W_DEN * x - y for x, y in zip(a, b)]


def scaled_value(poly, x):
    p, d = poly[0], 1
    for c in poly[1:]:
        d *= X_DEN
        p = p * x + d * c
    return p


def auxiliary():
    assert any(f == (1, 0) for _, f in AUX)
    assert 2 * LOG_DEN * 9 < 25 * (3**25) * 8
    poly = stationary_numerator()
    assert len(poly) == len(CRITICAL) + 1 and poly[0] == W_DEN
    last = 0
    minima = []
    for u in CRITICAL:
        v = u + 3
        assert last < u
        last = v
        assert scaled_value(poly, u) * scaled_value(poly, v) < 0
        cost = 0
        for weight, f in AUX:
            lo, hi, den = poly_range(f, u, v)
            cost += weight * log_upper(max(abs(lo), abs(hi)), den)
        minima.append(u * W_DEN * LOG_DEN - X_DEN * cost)
    print(
        "critical intervals",
        len(minima),
        "lower bound",
        F(min(minima), X_DEN * W_DEN * LOG_DEN),
    )
    assert 32 * min(minima) > 57 * X_DEN * W_DEN * LOG_DEN


def constants():
    assert (1 + F(169, 160) + F(169, 80) ** 2 / 24) ** 2 > 5
    assert 29**2 < 13**2 * 5


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    constants()
    auxiliary()
    verify(6, 0)
    verify(8, 0)
    verify(8, 1)
    print(json.dumps({"interval": ["1", "1"]}))
