"""Exact witnesses at 192 and 288, and extremal classifications at 64 and 128.

See README.md for the proof and attribution. Adapted material CC BY-SA 4.0.
"""

import json
from functools import cache
from itertools import permutations, product
from math import comb, factorial, lcm, prod

# Up to seven signs and up to 16 pairs at an attachment split.
SCALE = 256 * lcm(*range(1, 17))
BOUND = 120 * SCALE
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
    u = y ^ (y >> 1)
    flip = (y & 5).bit_count() % 2
    if k == 3:
        return ((x & u).bit_count() + flip) % 2
    if k == 0 or x == 0:
        return flip
    return flip ^ ((u >> (x - 1)) & 1)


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

    return (comb(n, 2) - sum(out)) // 2


EIGHT = (59, 2, 1, 87, 51, 105, 103, 90, 112, 29, 46, 52)
SIXTEEN = (314, 42, 72, 52, 233, 182, 325, 331, 443, 531, 88, 82, 25, 34, 227, 220)
TWENTY_FOUR = (
    76,
    300,
    229,
    258,
    58,
    43,
    436,
    119,
    85,
    246,
    27,
    34,
    6,
    89,
    97,
    292,
    9,
    248,
    121,
    343,
    538,
    62,
    323,
    315,
)


def perfect(t):
    if len(t) == 1:
        return t[0]
    h = len(t) // 2
    return perfect(t[:h]), perfect(t[h:])


def triples(t):
    return perfect([((x, y), z) for x, y, z in zip(t[::3], t[1::3], t[2::3])])


def prefix(t, index, mask=None):
    if len(t) == 1:
        return t[0]
    h = len(t) // 2
    if mask is None:
        mask = index % (1 << (h - 1))
    return tuple(
        prefix([t[2 * i + ((mask >> i & 1) ^ j)] for i in range(h)], 2 * index + j)
        for j in (0, 1)
    )


def twelve(t, index, codes):
    code = codes[index]
    z = code // 8
    r = []
    b = []
    for i in range(4):
        for j in range(3):
            (r if j == z % 3 else b).append(t[3 * i + j])
        z //= 3
    return prefix(r, index), prefix(b, index, code % 16)


def example192():
    left = triples(
        [prefix([16 * i + j for j in range(16)], i, EIGHT[i]) for i in range(12)]
    )
    right = perfect(
        [twelve([16 * i + j for i in range(12)], j, SIXTEEN) for j in range(16)]
    )
    return left, right


def example288():
    def group(i, right):
        def label(j, v):
            if not right:
                return 24 * i + 2 * j + v
            flip = i * j != 0 and (i - j) % 11 not in (1, 3, 4, 5, 9)
            return 24 * j + 2 * i + (v ^ flip)

        return tuple(
            twelve([label(j, v) for j in range(12)], 2 * i + v, TWENTY_FOUR)
            for v in (0, 1)
        )

    return tuple(
        triples([group(i, right) for i in range(12)]) for right in (False, True)
    )


def splits(tree, n):
    parts = []
    seen = []

    def branch(t):
        if type(t) is int:
            seen.append(t)
            return 1 << t
        a, b = map(branch, t)
        parts.append((a, b))
        return a | b

    branch(tree)
    require(sorted(seen) == list(range(n)))
    return parts


def exact(n, trees):
    L, R = (splits(tree, n) for tree in trees)
    edges = {}
    for i, (a, b) in enumerate(L):
        for j, (c, d) in enumerate(R):
            s = (a & c).bit_count() * (b & d).bit_count() - (a & d).bit_count() * (
                b & c
            ).bit_count()
            if s:
                edges[i, j] = s
    opt = []
    while edges:
        X = {next(iter(edges))[0]}
        while True:
            Y = {j for i, j in edges if i in X}
            bigger = {i for i, j in edges if j in Y}
            if X == bigger:
                break
            X = bigger
        M = [[edges.pop((i, j), 0) for j in Y] for i in X]
        require(min(len(X), len(Y)) <= 12)
        opt.append(absolute(M if len(X) >= len(Y) else list(zip(*M))))
    require((comb(n, 2) - sum(opt)) % 2 == 0)
    score = (comb(n, 2) - sum(opt)) // 2
    print("Shared labels", n, json.dumps(trees, separators=(",", ":")))
    print("Component maxima", sorted(opt), "crossing count", score)
    return score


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
def clip(coefs, k, improved=False):
    t = [0]
    for r in coefs:
        t = [x + s for x in t for s in (r, -r)]
    require(SCALE % len(t) == 0 and (not k or SCALE % (2 * k * len(t)) == 0))
    if not k:
        return sum(map(abs, t)) * (SCALE // len(t))
    if improved:
        # A random matching of repeated-cell edges earns the extra quadratic term.
        require(k <= 4 and SCALE % (24 * k * len(t)) == 0)
        unit = SCALE // (24 * k * len(t))
        return unit * sum(
            (3 * k * k + max(0, 4 * abs(s) - k) ** 2)
            if abs(s) < k
            else 12 * k * (2 * abs(s) - k)
            for s in t
        )
    unit = SCALE // (2 * k * len(t))
    return unit * sum(s * s if abs(s) <= k else k * (2 * abs(s) - k) for s in t)


def cost(v):
    return clip(nonzero(v), 0)


def coarsen(w):
    return tuple(i + j for i, j in zip(w[::2], w[1::2]))


def profiles(T, improved=False):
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
            u = min(u, p + r + clip(nonzero(high + low), k, improved))
            v = min(v, q + s + clip(nonzero(high + (sum(low),)), k, improved))
        return u, v

    F, C, f, c = {}, {}, {}, {}
    if improved:
        for pairs in product(((0, 2), (1, 1), (2, 0)), repeat=4):
            w = tuple(y for x in pairs for y in x)
            p = normal(w)
            a, b = attachment(w)
            if p in F:
                require(F[p] == a)
            F[p] = a
            C[p] = min(C.get(p, BOUND), b)
        return F, C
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
    # Prefix counts. Split boundaries are filled ancestor first on each side.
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
        cap = 120 - max(sum(D[i][:j]), sum(row[j] for row in D[:i]))
        for k in range(max(0, X + Y - N), min(X, Y) + 1):
            h = abs(N * k - X * Y)
            if h > cap:
                continue
            P[b][e] = k + P[b][d] + P[a][e] - P[a][d]
            D[i][j] = h
            if j == 2:
                m = assign(D[: i + 1] + [[0] * 3] * (2 - i))
                if m > 120:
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
        # Keep every filling at a magnitude, including both choices of sign.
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
        if (
            T1 != BALANCED
            or T2 != BALANCED
            or any(a != (2, 2, 2, 2) for pair in P + Q for a in pair)
        ):
            left = tuple(dets(a, b, T2) for a, b in P)
            right = tuple(dets(a, b, T1) for a, b in Q)
            H = tuple(
                i + j
                for i, j in zip(top_matrix(W, T1, T2) + left, tuple(zip(*right)) + D)
            )
            require(f + g + SCALE * assign(H) > BOUND)
            continue
        yield D


def support(D):
    return min(
        tuple(sorted(tuple(r[j] for j in p) for r in A))
        for A in (D, tuple(zip(*D)))
        for p in P4
    )


def coupling(D):
    X = Y = tuple((1,) + s for s in signs(3))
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

    print("Strengthened costs at scale", SCALE, scores)
    signs_used = checked = supports = 0
    require(((0, 0, 0, 0),) * 4 in remaining)
    for A in sorted(remaining):
        if not any(any(r) for r in A):
            continue
        require(all(z in (0, 4) for r in A for z in r))
        B = tuple(zip(*A))

        def side(R):
            vals = [scores[4 - r.count(0)] for r in R]
            return (
                2 * sum(f for f, c in vals),
                2 * sum(c for f, c in vals),
                sum(cost(r) for r in R),
            )

        f, c, x = side(A)
        g, e, y = side(B)
        if max(f + g + SCALE * assign(A), f + e + x, g + c + y) > BOUND:
            continue
        supports += 1
        for pattern in signs(sum(bool(z) for r in A for z in r)):
            it = iter(pattern)
            D = tuple(tuple(z * next(it) if z else 0 for z in r) for r in A)
            signs_used += 1
            if c + e + SCALE * absolute(D) > BOUND:
                continue
            checked += 1
            require(f + g + coupling(D) > BOUND)
    print(
        "Nonzero supports for sign enumeration, matrices, coupled cases",
        supports,
        signs_used,
        checked,
    )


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
def tie_free(v):
    return all(sum(s) != 0 for s in product(*[(r, -r) for r in v]))


@cache
def fees(i, j, strict=False):
    if i + j == 1:
        return {0: 0}
    res = {}
    for x in range(i + 1):
        for y in range(j + 1):
            for z in range(j - y + 1):
                l = j - y - z
                if x + y + z == 0 or i - x + l + z == 0:
                    continue
                values = lists((x, y, i - x, l, z))
                if strict and z:
                    values = [v for v in values if tie_free(v)]
                if not values:
                    continue
                d = min(cost(k) for k in values)
                bad = 0 if not d else z
                for (u, f), (v, g) in product(
                    fees(x + z, y, strict).items(), fees(i - x + z, l, strict).items()
                ):
                    b = bad + u + v
                    res[b] = min(res.get(b, 10**20), d + f + g)
    return res


def twice():
    for size, baseline, increment in [(4, 6, 2), (8, 15, 3)]:
        table = fees(0, size)
        require(table[0] == baseline * SCALE)
        require(min(v for k, v in table.items() if k) >= (baseline + increment) * SCALE)
        require(all(2 * v % SCALE == 0 for v in table.values()))
        print(
            "Group size in colors, doubled bounds",
            size,
            [2 * table[k] // SCALE for k in range(size + 1)],
        )
    strict = fees(0, 8, True)
    require(min(strict.values()) == 19 * SCALE)
    print("No ties at separating vertices, minimum", min(strict.values()) // SCALE)

    def middle(p, q):
        h = max(p * cost((1,) * q), q * cost((1,) * p))
        return min(
            k for k in range(p * q + 1) if k * SCALE >= h and (p * q - k) % 2 == 0
        )

    for n, target in [(4, 12), (8, 20)]:
        survivors = []
        for p, q in product(range(n + 1), range(9)):
            value = 3 * (n - p) + (2 if n == 4 else 3) * (8 - q) + middle(p, q)
            if value <= target:
                survivors.append((p, q))
        print("Left group count and possible free counts", n, survivors)
        require(survivors == ([(0, 8), (4, 8)] if n == 4 else [(8, 8)]))


@cache
def options(groups):
    if not groups:
        return [(0, (), 1)]
    a = groups[0]
    n = a.bit_count()
    b = 0
    v = []
    for i in range(n + 1):
        sub = tuple(t for t in (a ^ b, b) if t)
        for k, r, m in options(groups[1:]):
            v.append((k | b, sub + r, m * comb(n, i)))
        b |= (a ^ b) & -(a ^ b)
    return sorted(v)


def center():
    # Entry i holds 107 plus the score at mask i. Bit seven detects a sum above 20.
    cap = int.from_bytes(bytes([128] * 128), "little")
    start = int.from_bytes(bytes([107] * 128), "little")
    add = [
        int.from_bytes(
            bytes(abs(8 - 2 * (i ^ j).bit_count()) for j in range(128)), "little"
        )
        for i in range(128)
    ]
    levels = [0] * 9
    total = [0] * 9

    def dfs(state, masks, groups, weight):
        d = len(masks)
        levels[d] += 1
        total[d] += weight
        if d == 8:
            require(
                all((x ^ y).bit_count() == 4 for x in masks for y in masks if x != y)
                and len(set(masks)) == 8
            )

            return
        for j, r, m in options(groups):
            s = state + add[j]
            if not s & cap:
                dfs(s, masks + (j,), r, weight * m)

    dfs(start + add[0], (0,), (127,), 1)
    print("Center classes by prefix length", levels)
    print("Weighted center counts", total)
    require(total[8] == 151200)
    return total[8] * (1 << 15)


def mask_count(m, b):
    q = 1 << (m - 1)
    require(b % q == 0)
    return (1 << b) * factorial(b) // factorial(b // q) ** q


def classify():
    counts = []
    blocks = [(1, 32), (2, 16), (4, 8)]
    outer = prod(mask_count(m, b) for m, b in blocks)
    counts.append(outer * outer)
    middle = center()
    outside = prod(mask_count(m, 2 * b) for m, b in blocks)
    counts.append(outside * outside * middle)
    print("Ordered permutation counts at 64 and 128", *counts)


def main():
    require(exact(192, example192()) == 8959)
    n = exact(288, example288())
    require(n == 20334)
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
    last(remaining, *profiles(BALANCED, True))
    classify()
    print(json.dumps({"interval": [str(n)] * 2}))


if __name__ == "__main__":
    main()
