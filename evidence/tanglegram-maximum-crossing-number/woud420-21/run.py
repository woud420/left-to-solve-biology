"""Sharp tanglegram results at 60, 64 and 128 leaves.

See README.md for the proof and attribution. Adapted material CC BY-SA 4.0.
"""

import json
from functools import cache
from itertools import permutations, product
from math import comb, gcd, lcm

# Up to seven signs and up to 16 pairs at an attachment split.
SCALE = 256 * lcm(*range(1, 17))
BOUND = 118 * SCALE
I = tuple(range(4))
P4 = tuple(permutations(I))
D4 = tuple(p for p in P4 if p[0] // 2 == p[1] // 2)


def require(test):
    if not test:
        raise ArithmeticError("certificate mismatch")


def signs(n):
    return product((-1, 1), repeat=n)


def absolute(M):
    return max(
        sum(abs(sum(x * y for x, y in zip(r, s))) for r in M) for s in signs(len(M[0]))
    )


def bits(x, y, k, h):
    if 2 * k > h - 1:
        return bits(y, x, h - 1 - k, h)
    if k == 3:
        return (x & y).bit_count() % 2
    if k == 0:
        return 0
    if k == 1:
        return x & y
    return 0 if x == 0 else (y >> (x - 1)) & 1


def witness(h):
    n = 1 << h
    matching = []
    for x in range(n):
        y = 0
        for k in reversed(range(h)):
            z = ((x >> (h - 1 - k)) & 1) ^ bits(x >> (h - k), y, k, h)
            y = 2 * y + z
        matching.append(y)
    require(sorted(matching) == list(range(n)))

    def block(i, k, opposite):
        s = 1 << (h - 1 - k)
        a = 2 * i * s
        labels = matching if opposite else list(range(n))
        return tuple(
            sum(1 << j for j, label in enumerate(labels) if u <= label < u + s)
            for u in (a, a + s)
        )

    out = []
    for k in range(h):
        M = [[] for _ in range(1 << k)]
        for i, row in enumerate(M):
            a, b = block(i, k, False)
            for e in range(h):
                for j in range(1 << e):
                    c, d = block(j, e, True)
                    v = (a & c).bit_count() * (b & d).bit_count() - (
                        a & d
                    ).bit_count() * (b & c).bit_count()
                    if k + e == h - 1:
                        row.append(v)
                    else:
                        require(v == 0)
        out.append(absolute(M if len(M) >= len(M[0]) else tuple(zip(*M))))
    print("Complete trees of depth", h, "matching", matching)
    print("Signed block optima", out)
    if h == 6:
        require(out == [32, 16, 12, 12, 16, 32] and comb(n, 2) - sum(out) == 2 * 948)
    else:
        require(
            out == [64, 32, 24, 20, 24, 32, 64] and comb(n, 2) - sum(out) == 2 * 3934
        )
        require(
            all(
                sum(y // 16 == j for y in matching[i : i + 16]) == 2
                for i in range(0, n, 16)
                for j in range(8)
            )
        )


def choices(n, m):
    if m == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for v in choices(n - i, m - 1):
            yield (i,) + v


BALANCED = ((0, 2, 4), (0, 1, 2), (2, 3, 4))
COMB = ((0, 1, 4), (1, 2, 4), (2, 3, 4))


def automorphisms(T):
    return D4 if T == BALANCED else (I, (0, 1, 3, 2))


def normal(w):
    return tuple(v for i in I for v in sorted(w[2 * i : 2 * i + 2]))


def dets(x, y, T):
    return tuple(sum(x[i:j]) * sum(y[j:k]) - sum(y[i:j]) * sum(x[j:k]) for i, j, k in T)


def nonzero(vals):
    return tuple(sorted(abs(z) for z in vals if z))


@cache
def clip(coefs, k):
    t = [0]
    for r in coefs:
        t = [x + s for x in t for s in (r, -r)]
    require(SCALE % len(t) == 0 and (not k or SCALE % (2 * k * len(t)) == 0))
    if not k:
        return sum(map(abs, t)) * (SCALE // len(t))
    unit = SCALE // (2 * k * len(t))
    return unit * sum(s * s if abs(s) <= k else k * (2 * abs(s) - k) for s in t)


def cost(v):
    return clip(nonzero(v), 0)


def coarsen(w):
    return tuple(i + j for i, j in zip(w[::2], w[1::2]))


def profiles(T):
    @cache
    def attachment(w):
        if sum(w) == 1:
            return 0, 0
        u = v = BOUND
        for a in product(*(range(e + 1) for e in w)):
            if not any(a):
                continue
            b = tuple(i - j for i, j in zip(w, a))
            if a > b:
                continue
            high = dets(coarsen(a), coarsen(b), T)
            low = tuple(a[i] * b[i + 1] - a[i + 1] * b[i] for i in range(0, 8, 2))
            k = sum(i * j for i, j in zip(a, b))
            p, q = attachment(a)
            r, s = attachment(b)
            u = min(u, p + r + clip(nonzero(high + low), k))
            v = min(v, q + s + clip(nonzero(high + (sum(low),)), k))
        return u, v

    F, C, f, c = {}, {}, {}, {}
    for w in choices(8, 8):
        p = normal(w)
        r = coarsen(w)
        a, b = attachment(w)
        if p in F:
            require(a == F[p])
        F[p] = a
        C[p] = min(C.get(p, BOUND), b)
        f[r] = min(f.get(r, BOUND), a)
        c[r] = min(c.get(r, BOUND), b)
    print("Fine profile classes and coarse profiles", len(F), len(f))
    attachment.cache_clear()
    return F, C, f, c


def assign(D):
    return max(
        sum(abs(r[j]) for r, j in zip(D, p)) for p in permutations(range(len(D)))
    )


WEIGHTS = ((1, 0), (0, 1), (1, 1), (3, 1))


def marginal_tables(T, F, C):
    options = {}
    for a in F:
        for b in F:
            if a > b:
                continue
            w = tuple(i + j for i, j in zip(a, b))
            h = cost(dets(a, b, T))
            options.setdefault(w, []).append((a, b, F[a] + F[b], C[a] + C[b] + h))
    bounds = {
        w: tuple(min(r * f + s * c for _, _, f, c in row) for r, s in WEIGHTS)
        for w, row in options.items()
    }
    return options, bounds


def coarse(T, U, rows, cols):
    partial = []
    for j in range(1, 4):
        endpoints = sorted([4] + [b for _, b, _ in T[:j]])
        table = {}
        for w, values in cols.items():
            key = tuple(sum(w[:i]) for i in endpoints)
            table[key] = tuple(map(min, values, table.get(key, values)))
        partial.append((endpoints, table))
    P = [[0] * 5 for _ in range(5)]
    for i in range(5):
        P[i][4] = P[4][i] = 16 * i
    D = [[0] * 3 for _ in range(3)]

    def gen(r):
        if r == 9:
            W = tuple(
                tuple(P[i + 1][j + 1] + P[i][j] - P[i + 1][j] - P[i][j + 1] for j in I)
                for i in I
            )
            yield W, assign(D)
            return
        i, j = divmod(r, 3)
        a, b, c = T[i]
        d, e, f = U[j]

        def count(x, y):
            return P[x][y] + P[a][d] - P[a][y] - P[x][d]

        N, X, Y = count(c, f), count(b, f), count(c, e)
        cap = 118 - max(sum(D[i][:j]), sum(row[j] for row in D[:i]))
        for k in range(max(0, X + Y - N), min(X, Y) + 1):
            h = abs(N * k - X * Y)
            if h > cap:
                continue
            P[b][e] = k + P[b][d] + P[a][e] - P[a][d]
            D[i][j] = h
            if j == 2:
                m = assign(D[: i + 1] + [[0] * 3] * (2 - i))
                if m > 118:
                    continue
                ends, table = partial[i]
                floors = [table[tuple(P[x][y + 1] - P[x][y] for x in ends)] for y in I]
                for x in I:
                    if x + 1 in ends and (x == 0 or x in ends):
                        w = tuple(
                            P[x + 1][y + 1] + P[x][y] - P[x + 1][y] - P[x][y + 1]
                            for y in I
                        )
                        floors.append(rows[w])
                if any(
                    u * m * SCALE + sum(v[t] for v in floors) > (u + v0) * BOUND
                    for t, (u, v0) in enumerate(WEIGHTS)
                ):
                    continue
            yield from gen(r + 1)

    yield from gen(0)


def half_margins(T, U, A, B):
    R, r = B
    C, c = A

    def refine(group, t, u):
        if not group:
            yield ()
            return
        top = group[0]
        rest = group[1:]
        lo = sum((r if i < 4 else c)[w][0] for i, w in rest)
        hi = sum((r if i < 4 else c)[w][1] for i, w in rest)
        i, w = top
        for a, b, x, y in (R if i < 4 else C)[w]:
            if x + lo <= t and y + hi <= u:
                for tail in refine(rest, t - x, u - y):
                    yield ((a, b),) + tail

    def transform(A, i, j):
        return tuple(tuple(sorted(tuple(s[b] for b in j) for s in A[a])) for a in i)

    ans = set()
    count = total = 0
    for W, h in coarse(T, U, r, c):
        total += 1
        for S in refine(tuple(enumerate(W + tuple(zip(*W)))), BOUND - h * SCALE, BOUND):
            count += 1
            P, Q = S[:4], S[4:]
            ans.add(
                min(
                    (transform(A, i, j), transform(B, j, i))
                    for i in automorphisms(T)
                    for j in automorphisms(U)
                    for A, B in (((P, Q), (Q, P)) if T == U else ((P, Q),))
                )
            )
    print(
        "Coarse survivors, half margins before and after symmetry",
        total,
        count,
        len(ans),
    )
    return ans


def top_matrix(W, T, U):
    def segment(i, j):
        return tuple(map(sum, zip(*W[i:j])))

    return tuple(dets(segment(a, b), segment(b, c), U) for a, b, c in T)


def possibilities(P, Q, T1, T2, A1, A2):
    W = tuple(tuple(i + j for i, j in zip(a, b)) for a, b in P)
    T = assign(top_matrix(W, T1, T2)) * SCALE

    def cell(i, j):
        x = P[i][0][j]
        y = Q[j][0][i]
        m = W[i][j]
        items = {}
        for k in range(max(0, x + y - m), min(x, y) + 1):
            items.setdefault(abs(m * k - x * y), []).append(
                (k, x - k, y - k, m - x - y + k)
            )
        return items

    Z = tuple(tuple(cell(i, j) for j in I) for i in I)

    def rows(A, transpose, shape, F, C):
        out = []
        for i in I:
            d = dets(*A[i], shape)
            cells = [Z[j][i] if transpose else Z[i][j] for j in I]
            res = {}
            for magnitudes in product(*cells):
                lists = [z[m] for z, m in zip(cells, magnitudes)]
                pair = ((0, 2), (1, 3)) if transpose else ((0, 1), (2, 3))
                f = c = BOUND
                for entries in product(*lists):
                    a, b = (
                        normal(tuple(t[k] for t in entries for k in indices))
                        for indices in pair
                    )
                    f = min(f, F[a] + F[b])
                    c = min(c, C[a] + C[b])
                res[magnitudes] = (
                    f,
                    c,
                    cost(d),
                    cost(d + magnitudes),
                )
            out.append(res)
        return out

    L = rows(P, False, T2, *A2)
    R = rows(Q, True, T1, *A1)
    for D in product(*L):
        f = g = c = e = t = u = x = y = 0
        for i, key in enumerate(D):
            a, b, h, l = L[i][key]
            f += a
            c += b
            t += h
            x += l
        for i, key in enumerate(zip(*D)):
            a, b, h, l = R[i][key]
            g += a
            e += b
            u += h
            y += l
        if max(f + g + T, c + e + t + u, f + e + x, c + g + y) > BOUND:
            continue
        if f + g + T + SCALE * assign(D) > BOUND:
            continue
        require(T1 == T2 == BALANCED)
        require(all(a == (2, 2, 2, 2) for pair in P + Q for a in pair))
        yield D


def support(D):
    return min(
        tuple(sorted(tuple(r[j] for j in p) for r in A))
        for A in (D, tuple(zip(*D)))
        for p in P4
    )


@cache
def distribution(mode):
    rows = tuple((1,) + s for s in signs(3))
    if mode == 2:
        return rows
    return tuple(r for r in rows if r.count(-1) % 2 == mode) * 2


def coupling(D, a, b):
    # Pair two lists of eight representatives, allowing simultaneous
    # reversal of the four signs on one side for each chosen pair.
    X = distribution(a)
    Y = distribution(b)
    gains = []
    for x in X:
        v = [sum(i * j for i, j in zip(x, col)) for col in zip(*D)]
        gains.append([abs(sum(i * j for i, j in zip(v, y))) for y in Y])
    dp = [0] * 256
    for mask in range(1, 256):
        row = gains[mask.bit_count() - 1]
        dp[mask] = max(
            z + dp[mask ^ (1 << j)] for j, z in enumerate(row) if (mask >> j) & 1
        )
    return dp[-1] * (SCALE // 8)


def last(remaining, F, C):
    scores = {}
    for b in product((0, 1), repeat=4):
        w = normal(tuple(t for i in b for t in (1 - i, 1 + i)))
        k = sum(b)
        val = F[w], C[w]
        require(val == scores.setdefault(k, val))
    require(scores[0][0] == 15 * SCALE // 2)

    count = 0
    checked = 0
    low = 10**18
    for A in sorted(remaining):
        require(all(z in (0, 4) for r in A for z in r))
        B = tuple(zip(*A))
        uniform = conditional = 0
        for r in A + B:
            f, c = scores[4 - r.count(0)]
            uniform += 2 * f
            conditional += 2 * c
        left = sum(not any(r) for r in A) * SCALE
        right = sum(not any(r) for r in B) * SCALE
        for pattern in signs(sum(bool(z) for r in A for z in r)):
            it = iter(pattern)
            D = tuple(tuple(z * next(it) if z else 0 for z in r) for r in A)
            count += 1
            score = conditional + SCALE * absolute(D)
            if score <= BOUND:
                checked += 1
                score = max(
                    uniform
                    + coupling(D, a, b)
                    - (left if b < 2 else 0)
                    - (right if a < 2 else 0)
                    for a, b in product(range(3), repeat=2)
                )
            low = min(low, score)
            require(score > BOUND)
    print(
        "Signed matrices, coupling checks, minimum bound / scale",
        count,
        checked,
        low,
        SCALE,
    )


def sixty():
    top6 = ((0, 1), ((2, 3), (4, 5)))
    top10 = (((0, 1), (2, 3)), ((4, 5), ((6, 7), (8, 9))))
    inside6 = []
    for t in (0, 0, 0, 1, 1, 1, 2, 2, 2, 3):
        a, b, c = [
            (2 * i + ((t >> i) & 1), 2 * i + 1 - ((t >> i) & 1)) for i in range(3)
        ]
        inside6.append((((a[0], b[0]), c[0]), ((a[1], c[1]), b[1])))
    inside10 = (
        ((((9, 0), 4), (6, 3)), (((8, 1), 5), (7, 2))),
        (((9, 0), (7, (4, 2))), ((8, 3), (6, (5, 1)))),
        (((9, 2), (7, (4, 1))), ((8, 3), ((6, 0), 5))),
        (((9, 0), (6, (5, 2))), ((8, (4, 3)), (7, 1))),
        (((9, (5, 2)), (6, 1)), ((8, (4, 3)), (7, 0))),
        (((9, 1), (6, (4, 3))), ((8, (5, 0)), (7, 2))),
    )

    def plug(t, f):
        return f(t) if isinstance(t, int) else tuple(plug(x, f) for x in t)

    def orders(t):
        if isinstance(t, int):
            return [(t,)]
        return [p for x in orders(t[0]) for y in orders(t[1]) for p in (x + y, y + x)]

    def closest(t, rank):
        if isinstance(t, int):
            return (t,), 0
        x, f = closest(t[0], rank)
        y, g = closest(t[1], rank)
        a = sum(rank[i] > rank[j] for i in x for j in y)
        b = len(x) * len(y) - a
        return (x + y if a <= b else y + x), f + g + min(a, b)

    def optimum(top, trees):
        ans = []
        for order in orders(top):
            rank = {x: i for i, x in enumerate(order)}
            perms, fees = zip(*(closest(t, rank) for t in trees))
            ans.append((sum(fees), order, perms))
        return min(ans)

    L = plug(top6, lambda i: plug(inside10[i], lambda j: 10 * i + j))
    R = plug(top10, lambda j: plug(inside6[j], lambda i: 10 * i + j))
    print(json.dumps({"L": L, "R": R, "matching": [[i, i] for i in range(60)]}))
    p, rows, small = optimum(top6, inside6)
    q, cols, large = optimum(top10, inside10)
    x = [10 * i + j for i in rows for j in large[i]]
    y = [10 * i + j for j in cols for i in small[j]]
    require(sorted(x) == sorted(y) == list(range(60)))
    pos = {j: i for i, j in enumerate(y)}
    crossings = sum(pos[i] > pos[j] for k, i in enumerate(x) for j in x[k + 1 :])
    require(
        (p, q) == (47, 102) and crossings == p + q + comb(6, 2) * comb(10, 2) == 824
    )

    D = [0, 0]
    for n in range(2, 11):
        D.append(
            min(D[i] + D[n - i] + cost((1,) * (n - gcd(i, n))) for i in range(1, n))
        )
    require(2 * D[6] == 11 * SCALE and 16 * D[10] == 171 * SCALE)
    print("Six and ten labels, crossings within groups and total", p, q, crossings)
    return crossings


@cache
def lists(w):
    if sum(w) == 1:
        return {()}
    i, j, k, l, m = w
    r = i + 2 * j + m
    s = k + 2 * l + m
    if not r * s:
        return {()}
    out = set()
    for a in product(*(range(x + 1) for x in w)):
        if not any(a):
            continue
        b = tuple(u - v for u, v in zip(w, a))
        if a > b:
            continue
        p, q, u, v, z = a
        d = abs((p + 2 * q + z) * s - (u + 2 * v + z) * r)
        root = (d,) if d else ()
        for f, g in product(lists(a), lists(b)):
            out.add(tuple(sorted(f + g + root)))
    return out


@cache
def fees(i, j):
    if i + j == 1:
        return {0: 0}
    res = {}
    for x in range(i + 1):
        for y in range(j + 1):
            for z in range(j - y + 1):
                l = j - y - z
                if x + y + z == 0 or i - x + l + z == 0:
                    continue
                d = min(cost(k) for k in lists((x, y, i - x, l, z)))
                bad = 0 if not d else z
                for (u, f), (v, g) in product(
                    fees(x + z, y).items(), fees(i - x + z, l).items()
                ):
                    b = bad + u + v
                    res[b] = min(res.get(b, 10**20), d + f + g)
    return res


def twice():
    expected = (30, 44, 40, 42, 36, 39, 38, 39, 36)
    scores = fees(0, 8)
    require(
        {k: 2 * v for k, v in scores.items()}
        == {k: x * SCALE for k, x in enumerate(expected)}
    )
    print("Twice the directional cost by bad cell count", list(expected))
    H = [cost((1,) * k) for k in range(9)]
    require(all(H[d] * 256 >= 70 * d * SCALE for d in range(9)))
    moments = [
        sum(abs(sum(x) * (sum(x) - 2 * sum(x[:d]))) for x in signs(8)) for d in range(9)
    ]
    require(2 * min(moments) == 9 * 256)
    require(64 + 56 * 9 // 2 == 316 and 316 * 2 > 18 * 35)
    print("Pairwise products at distance 0 through 8, times 256", moments)


def main():
    n = sixty()
    witness(6)
    witness(7)
    twice()
    A = {}
    M = {}
    for T in (BALANCED, COMB):
        F, C, f, c = profiles(T)
        A[T] = (F, C)
        M[T] = marginal_tables(T, f, c)
    remaining = set()
    total = 0
    for T, U in ((COMB, COMB), (COMB, BALANCED), (BALANCED, BALANCED)):
        candidates = half_margins(T, U, M[T], M[U])
        for P, Q in sorted(candidates):
            for D in possibilities(P, Q, T, U, A[T], A[U]):
                total += 1
                remaining.add(support(D))
    print(
        "Remaining bottom matrices up to signs, then permutations",
        total,
        len(remaining),
    )
    last(remaining, *A[BALANCED])
    print(json.dumps({"interval": [str(n)] * 2}))


if __name__ == "__main__":
    main()
