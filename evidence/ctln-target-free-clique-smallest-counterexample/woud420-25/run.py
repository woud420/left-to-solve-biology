"""Exact CTLN examples with two-step path elimination and additional coordinates."""

import json
from fractions import Fraction as F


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
    H = [
        [coeff[k] if 0 <= (k := 2 * j - i + 1) <= n else 0 for j in range(n)]
        for i in range(n)
    ]
    assert det(H, True) > 0


def factor_check(length, t):
    # det((Y+1)^2 I - t(Y+1)D + t^2 T), coefficients ascending.
    curr, prev = [1 - t + 2 * t * t, 2 - t, 1], [1]
    for _ in range(1, length):
        new = [0] * (len(curr) + 2)
        for i, x in enumerate(curr):
            new[i] += (1 + 4 * t * t) * x
            new[i + 1] += 2 * x
            new[i + 2] += x
        for i, x in enumerate(prev):
            new[i] -= 4 * t**4 * x
        curr, prev = new, curr
    # Check the recurrence at distinct points against the path matrix.
    for y in range(2 * length + 1):
        a = [[0] * length for _ in range(length)]
        for i in range(length):
            a[i][i] = (y + 1) ** 2 + 4 * t * t
            if i:
                a[i - 1][i] = a[i][i - 1] = 2 * t * t
        a[0][0] -= t * (y + 1) + 2 * t * t
        assert det(a) == sum(x * y**i for i, x in enumerate(curr))
    hurwitz(curr[::-1])


def characteristic(K):
    # Coefficients of det(YI+K) from traces.
    g = len(K)
    cof = [1]
    power = [[int(i == j) for j in range(g)] for i in range(g)]
    traces = []
    for k in range(1, g + 1):
        power = [
            [sum(power[i][l] * K[l][j] for l in range(g)) for j in range(g)]
            for i in range(g)
        ]
        traces.append(sum(power[i][i] for i in range(g)))
        value, rem = divmod(
            sum((-1) ** j * cof[k - 1 - j] * traces[j] for j in range(k)), k
        )
        assert rem == 0
        cof.append(value)
    return cof


def add(*terms):
    out = [0] * max(map(len, terms))
    for term in terms:
        for i, v in enumerate(term):
            out[i] += v
    return out


def multiply(x, y):
    out = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i + j] += a * b
    return out


def build(t, b, length, main_count, B, S):
    # Main polynomial Q(w) = w^4 - w^3 + 2w^2 - w + 1.
    assert length >= 3
    M = B * t
    block_size = 1 << (t.bit_length() - 1)
    paths = [
        list(range(1 + i * length, 1 + (i + 1) * length)) for i in range(main_count + 1)
    ]
    aux = paths[-1]
    starts = {p[0] for p in paths}
    m = sum(map(len, paths))
    neg = {p[1]: m + 1 + i for i, p in enumerate(paths[:-1])}
    assert m + len(neg) < M
    L = range(M)
    parents = [set(starts) for _ in L]
    for v in starts:
        parents[v].remove(v)
        parents[v].add(0)
    for path in paths[:-1]:
        parents[path[0]].remove(aux[0])
        parents[path[0]].add(neg[path[1]])

    # Record contributions to the actual U,V blocks before indexing vertices.
    layers = []
    active = list(range(1, m + 1))
    pad = iter(range(m + 1 + len(neg), M))

    def pair_of_trees(universe, extra):
        leaves = [0] + universe
        leaves.extend(next(pad) for _ in range(-len(leaves) % block_size))
        idx = {v: i for i, v in enumerate(leaves)}
        for copy in range(2):
            excluded = [0] * M
            for v in universe:
                excluded[v] = v
            if not extra:
                for src, clone in neg.items():
                    excluded[clone] = src + (1 if copy else -1)
            for d in (1 << k for k in range(block_size.bit_length())):
                blocks = [leaves[j : j + d] for j in range(0, len(leaves), d)]
                if d == block_size:
                    if len(blocks) == 1:
                        continue
                    choices = [
                        list(range(idx[v] // d))
                        + list(range(idx[v] // d + 1, len(blocks)))
                        for v in excluded
                    ]
                else:
                    choices = [[(idx[v] // d) ^ 1] for v in excluded]
                layers.append((d, d, blocks, choices))

    pair_of_trees(active, False)
    pair_of_trees(aux, True)

    # One further negative unit at each main start. Auxiliary starts need
    # only two of the four available losses, so restore two positive units.
    for p in paths[:-1]:
        layers.append((1, 1, [[p[0]], [0]], [[int(v == p[0])] for v in L]))
    positive = [[] for _ in L]
    for p in paths[:-1]:
        positive[p[0]] = [p[1], p[1], p[2]]
        for i, v in enumerate(p[1:], 1):
            positive[v] = [p[i - 1]] + p[i + 1 : i + 2]
        positive[neg[p[1]]] = [p[1], p[1]]
    for i, v in enumerate(aux):
        positive[v] = ([aux[i - 1]] if i else [v]) * 2 + aux[i + 1 : i + 2] * 2
    for j in range(max(map(len, positive))):
        choices = [[lst[j] if j < len(lst) else 0] for lst in positive]
        layers.append((1, 1, [[v] for v in range(m + 1)], choices))
    layers.append((1, 1 + B, [[0]], [[0] for _ in L]))

    labels = sorted({(d, a) for d, a, _, _ in layers})
    assert labels[0] == (1, 1)
    cells = [list(L), [M]]
    T = list(range(M + 1, M + 1 + max(a for _, a in labels)))
    cells.append(T)
    rows = [None] * M + [tuple(L)] + [(M,)] * len(T)
    hubs = []
    for d, a in labels:
        hubs.append(len(rows))
        cells.append([len(rows)])
        rows.append(tuple(L) + tuple(T[:a]))
    for (d, a), hub in zip(labels, hubs):
        cell = []
        for d0, a0, blocks, choices in layers:
            if (d0, a0) != (d, a):
                continue
            offset = len(rows)
            for block in blocks:
                assert len(block) == d
                cell.append(len(rows))
                rows.append(tuple(block) + (hub,))
            for v, lst in enumerate(choices):
                parents[v].update(offset + i for i in lst)
        cells.append(cell)
    for i in L:
        rows[i] = tuple(sorted(parents[i]))
    cells.append(range(len(rows), len(rows) + S))
    rows.extend([(hubs[0],)] * S)
    return rows, cells, labels, paths, neg


def check_graph(rows, cells, labels, paths, neg):
    sizes = list(map(len, cells))
    cell = [i for i, group in enumerate(cells) for _ in group]
    assert len(rows) == sum(sizes) and all(group for group in cells)
    assert [j for group in cells for j in group] == list(range(len(rows)))
    Q = [None] * len(cells)
    for i, row in enumerate(rows):
        assert i not in row and len(row) == len(set(row)) > 0
        counts = [0] * len(cells)
        for j in row:
            assert 0 <= j < len(rows)
            counts[cell[j]] += 1
        if Q[cell[i]] is None:
            Q[cell[i]] = counts
        assert Q[cell[i]] == counts
    M = sizes[0]
    h = len(labels)
    assert Q[0][0] == len(paths)
    assert Q[0][1 : 3 + h] == [0] * (2 + h) and Q[0][-1] == 0
    K = Q[0][3 + h : -1]
    assert min(K) > 0
    assert Q[1] == [M] + [0] * (2 * h + 3)
    assert Q[2] == [0, 1] + [0] * (2 * h + 2)
    for j, (d, a) in enumerate(labels):
        assert Q[3 + j] == [M, 0, a] + [0] * (2 * h + 1)
        assert Q[3 + h + j] == [d, 0, 0] + [int(i == j) for i in range(h)] + [0] * (
            h + 1
        )
    assert Q[-1] == [0] * 3 + [1] + [0] * (2 * h)
    # Each row map for A and UV is tested directly on the original graph.
    # Coordinates beyond paths and copies must be zero as source differences.
    first = None
    for i in cells[0]:
        arow = [0] * M
        crow = [0] * M
        for src in rows[i]:
            if src < M:
                arow[src] += 1
            else:
                assert cell[src] >= 3 + h
                for j in rows[src]:
                    if j < M:
                        crow[j] += 1
        if i == 0:
            first = arow, crow
        a = {j: arow[j] - first[0][j] for j in range(1, M) if arow[j] != first[0][j]}
        c = {j: crow[j] - first[1][j] for j in range(1, M) if crow[j] != first[1][j]}
        expected_a = {}
        expected_c = {}
        for path in paths[:-1]:
            if i == path[0]:
                expected_a = {i: -1, paths[-1][0]: -1, neg[path[1]]: 1}
                expected_c = {i: -3, path[1]: 2, path[2]: 1}
            if i in path[1:]:
                expected_c = {i - 1: 1, i: -2}
                if i != path[-1]:
                    expected_c[i + 1] = 1
            if i == neg[path[1]]:
                expected_c = {path[0]: -1, path[1]: 2, path[2]: -1}
        if i in paths[-1]:
            expected_c = {i: -4}
            if i == paths[-1][0]:
                expected_a, expected_c[i] = {i: -1}, -2
            else:
                expected_c[i - 1] = 2
            if i != paths[-1][-1]:
                expected_c[i + 1] = 2
        assert a == expected_a and c == expected_c
    return Q, sizes, K


def verify(t, b, length, main_count, B, S):
    graph = build(t, b, length, main_count, B, S)
    rows, cells, labels, paths, _neg = graph
    Q, sizes, kvec = check_graph(*graph)
    k = sum(kvec)
    d = sum(c * x for (c, _), x in zip(labels, kvec))
    d1 = sum(a * x for (_, a), x in zip(labels, kvec))
    assert d1 == d + B
    n, g, r = len(rows), len(cells), len(paths)
    assert n - g >= 2 * r * length
    M = sizes[0]
    D = [1, r, -d, k * M, 0, M * d1]
    P = [1, -k, k, -d1, d1]
    T = [1, r - 1, M - r - d, d]
    A = [1, r - M, M * k - d, 0, M * d1]
    R = sizes[3 + len(labels) : -1]
    w = sum(x * c for x, (c, _) in zip(R, labels))
    z = sum(x * a for x, (_, a) in zip(R, labels))
    f = add(
        multiply([b], D),
        [0]
        + add(
            multiply([sizes[2] + sum(R) + S, -sum(a for _, a in labels), S + z], T),
            multiply([M, -w], P),
            multiply([1 + len(labels)], A),
        ),
    )
    assert characteristic(Q) == D + [0] * (g - 5)
    L = [[b * Q[i][j] + sizes[j] for j in range(g)] for i in range(g)]
    assert characteristic(L) == [1] + [v * b**i for i, v in enumerate(f[1:])] + [0] * (
        g - 6
    )
    hurwitz(f)
    K = [[b * (i == j) + t * L[i][j] for j in range(g)] for i in range(g)]
    hurwitz(characteristic(K))
    x = solve(K, [b + t] * g)
    assert min(x) > 0
    for i in range(g):
        assert sum(K[i][j] * x[j] for j in range(g)) == b + t

    # Main path before eliminating its even variables.
    n0 = 2 * length
    main = [
        [int(i == j) + t * (int(j == i + 1) - int(i == j + 1)) for j in range(n0)]
        for i in range(n0)
    ]
    for j, coeff in enumerate((-1, 2, -1, 1)):
        main[0][j] += t * coeff
    p = characteristic(main)
    hurwitz(p)
    factor_check(length, t)
    for y in range(n0 + 1):
        u = y + 1
        after = [[0] * length for _ in range(length)]
        after[0][:3] = [u * u + 3 * t * t - u * t, -2 * t * t - u * t, -t * t]
        for i in range(1, length):
            after[i][i] = u * u + 2 * t * t
            after[i][i - 1] = -t * t
            if i + 1 < length:
                after[i][i + 1] = -t * t
        assert det(after) == sum(v * y ** (n0 - i) for i, v in enumerate(p))
    eps, delta = F(b, b + t), F(b * (t - 1), b + t)
    assert 0 < eps < delta / (1 + delta)
    print(
        "order",
        n,
        "epsilon",
        eps,
        "delta",
        delta,
        "min activity",
        min(x),
        "g",
        g,
        "k",
        k,
        "d",
        d,
        "f",
        f,
    )


# Exact auxiliary inequality from woud420-21, with the same weights and intervals.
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
        u, v = multiply(a, der), multiply(b, f)
        assert len(v) == len(u) + 1
        b = [x + y for x, y in zip([0] + u, v)]
        a = multiply(a, f)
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


def main():
    assert __debug__
    auxiliary()
    verify(3, 1, 6, 3, 128, 20000)
    verify(12, 4, 16, 3, 128, 150000)
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    main()
