"""Exact 127-leaf tanglegram score and optimum for the two-layer grid."""

import json
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import comb

N = 8
FULL = 255
F = 4
U = ((0, 1), ((2, 3), ((4, 5), (6, 7))))
ROWS = (4, 0, 1, 2, 3, 5, 6, 7)
MASKS = (15, 51, 60, 85, 90, 102, 105)
FIRST = (
    (((7, 0), 3), (((6, 1), 2), 5)),
    ((7, ((4, 1), 2)), (6, ((5, 0), 3))),
    ((7, ((4, 0), 3)), (6, ((5, 1), 2))),
    ((7, ((5, 0), 2)), (6, ((4, 1), 3))),
    ((7, ((4, 0), 2)), (6, ((5, 1), 3))),
    ((7, ((4, 1), 3)), (6, ((5, 0), 2))),
    ((7, ((5, 1), 2)), (6, ((4, 0), 3))),
    ((7, ((5, 1), 3)), (6, ((4, 0), 2))),
    ((7, ((4, 1), 2)), (6, ((5, 0), 3))),
    ((7, ((4, 0), 3)), (6, ((5, 1), 2))),
    ((7, ((5, 0), 2)), (6, ((4, 1), 3))),
    ((7, ((4, 0), 2)), (6, ((5, 1), 3))),
    ((7, ((4, 1), 3)), (((6, 0), 2), 5)),
    ((7, (5, (2, 1))), (((6, 0), 3), 4)),
    ((7, (5, (3, 0))), (((6, 1), 2), 4)),
    ((7, (5, (3, 1))), (((6, 0), 2), 4)),
)
SECOND = (
    FIRST[:12]
    + (
        ((7, ((4, 1), 3)), (6, ((5, 0), 2))),
        ((7, ((5, 1), 2)), (6, ((4, 0), 3))),
    )
    + FIRST[14:]
)


def require(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")


def orders(t):
    if isinstance(t, int):
        return [(t,)]
    return [x for a in orders(t[0]) for b in orders(t[1]) for x in (a + b, b + a)]


def closest(t, rank):
    if isinstance(t, int):
        return (t,), 0
    x, u = closest(t[0], rank)
    y, v = closest(t[1], rank)
    c = sum(rank[i] > rank[j] for i in x for j in y)
    d = len(x) * len(y) - c
    return (x + y if c <= d else y + x), u + v + min(c, d)


def direction(trees, expected):
    require(len(trees) == 16)
    best = {}
    for order in orders(U):
        rank = {i: order.index(i) for i in order}
        z = 7 - 2 * rank[F]
        layouts = []
        score = 0
        for i, t in enumerate(trees):
            u, d = closest(t, rank)
            require(sorted(u) == [j for j in range(8) if i or j != F])
            layouts.append(u)
            score += comb(len(u), 2) - 2 * d
        best[z] = max(best.get(z, (-1,)), (score, order, layouts))
    require([best[z][0] for z in (1, 3, 5, 7)] == expected)
    require(all(best[z][0] == best[-z][0] for z in best))
    return best


def bit(i, j):
    x = ROWS.index(i)
    y = ROWS.index(j)
    return 0 if x == 0 else 1 if y == 0 else (MASKS[y - 1] >> (x - 1)) & 1


def central():
    best = {}
    for a in product((1, -1), repeat=8):
        dots = [
            sum(a[i] * (1 - 2 * bit(i, j)) for i in range(8) if (i, j) != (F, F))
            for j in range(8)
        ]
        for s in (1, -1):
            b = tuple(s if j == F else 1 if d >= 0 else -1 for j, d in enumerate(dots))
            val = sum(d * u for d, u in zip(dots, b))
            k = (a[F], s)
            best[k] = max(best.get(k, (-100,)), (val, a, b))
    require(all(v[0] == 20 + x * y for (x, y), v in best.items()))
    return best


def tree_map(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(tree_map(a, f) for a in t)


def label(i, j, c):
    require((i, j, c) != (F, F, 0))
    key = 16 * i + 2 * j + c
    return key - (key > 18 * F)


def witness():
    # FIRST is compared to the left top order, SECOND to the right.
    X = direction(FIRST, [147, 145, 107, 105])
    Y = direction(SECOND, [149, 147, 101, 99])
    K = central()

    def score(z, w, c, d):
        return X[z][0] + Y[w][0] - 2 * z * w - c * w - d * z + K[c, d][0]

    g, z, w, c, d = max((score(*q), *q) for q in product(X, Y, (1, -1), (1, -1)))
    require(g == 335)
    _, a, b = K[c, d]
    _, left, rt = X[z]
    _, right, lt = Y[w]

    def at(i, h):
        return 2 * ROWS.index(i) + h

    def order(s):
        return (0, 1) if s == 1 else (1, 0)

    lo = [label(i, j, h) for i in left for h in order(a[i]) for j in lt[at(i, h)]]
    ro = [
        label(i, j, h ^ bit(i, j))
        for j in right
        for h in order(b[j])
        for i in rt[at(j, h)]
    ]
    require(sorted(lo) == sorted(ro) == list(range(127)))
    ranks = {x: i for i, x in enumerate(ro)}
    hits = sum(ranks[i] > ranks[j] for i, j in combinations(lo, 2))
    require(hits == 3833 and g + 2 * hits == comb(127, 2))
    L = tree_map(
        U,
        lambda i: tuple(
            tree_map(SECOND[at(i, h)], lambda j, v=h: label(i, j, v)) for h in (0, 1)
        ),
    )
    R = tree_map(
        U,
        lambda j: tuple(
            tree_map(FIRST[at(j, h)], lambda i, v=h: label(i, j, v ^ bit(i, j)))
            for h in (0, 1)
        ),
    )
    print(
        json.dumps(
            {
                "L": str(L).replace(" ", "") + ";",
                "R": str(R).replace(" ", "") + ";",
                "matching": [[i, i] for i in range(127)],
            }
        )
    )
    print("Signed score", g, "attained at", z, w, c, d)
    return hits


# The seven-column exclusion from woud420-13, desk 2784.
def prove_square():
    masks = range(128)
    score = [7 - 2 * x.bit_count() for x in masks]
    dots = [[abs(8 - 2 * (x ^ y).bit_count()) for x in masks] for y in masks]
    states = [0] * 8

    @cache
    def representatives(groups):
        options = [0]
        for group in groups:
            low = [0]
            while group:
                low.append(low[-1] + (group & -group))
                group &= group - 1
            options = [x + y for x in options for y in low]
        return sorted(options)

    def visit(cols, groups, partial):
        states[len(cols)] += 1
        require(len(cols) < 7)
        for y in representatives(groups):
            if cols and y < cols[-1]:
                continue
            row = dots[y]
            if any(partial[z] + row[z] > 17 for z in masks):
                continue
            finer = tuple(a for g in groups for a in (g & y, g & ~y) if a)
            visit(cols + (y,), finer, [a + b for a, b in zip(partial, row)])

    visit((), (127,), score)
    require(states == [1, 8, 79, 1051, 4187, 10689, 4, 0])
    print("Central exclusions", states)


def shapes(n):
    if n == 1:
        yield "*"
        return
    for i in range(1, n // 2 + 1):
        for a in shapes(i):
            for b in shapes(n - i):
                if 2 * i < n or a <= b:
                    yield "(" + a + b + ")"


def read(s):
    chars = iter(s)
    labels = iter(range(N))
    nodes = []

    def subtree():
        if next(chars) == "*":
            return 1 << next(labels)
        a = subtree()
        b = subtree()
        require(next(chars) == ")")
        nodes.append((a, b))
        return a + b

    require(subtree() == FULL and len(nodes) == 7)
    return nodes


def layouts(nodes, marker):
    result = []
    for flips in range(64):
        pos = {1 << i: "!" if i == marker else "*" for i in range(N)}
        for k, (a, b) in enumerate(nodes):
            if flips >> k & 1:
                a, b = b, a
            pos[a + b] = "(" + pos[a] + pos[b] + ")"
        s = pos[FULL]
        z = 7 - 2 * s[: s.index("!")].count("*")
        if z < 0:
            s = s[::-1].translate(str.maketrans("()", ")("))
        result.append((abs(z), s))
    return result


SPECIAL = {
    "(((**)(*(!*)))(*(**)))": 1021,
    "(((**)((!*)*))(*(**)))": 667,
    "((*(**))(((!*)*)(**)))": 750,
    "((((!*)*)(**))(*(**)))": 2500,
    "(((**)((*!)*))(*(**)))": 83,
    "(((**)*)(((!*)*)(**)))": 729,
    "((((!*)*)(**))((**)*))": 2500,
    "(((**)((*!)*))((**)*))": 1750,
    "((**)(((!*)(**))(**)))": 2,
    "((((!*)(**))(**))(**))": 1,
    "((((**)(!*))(**))(**))": 1,
}


def choices(info):
    for k in (1, 3, 5, 7):
        yield [int(z >= k) for z, _ in info]
    for k in (1, 3, 5):
        p = [int(z >= k) for z, _ in info]
        q = [int(z == 7) for z, _ in info]
        a = sum(p)
        b = sum(q)
        yield [3 * x * b + y * a for x, y in zip(p, q)]
    w = [SPECIAL.get(s, 0) for z, s in info]
    if any(w):
        yield w


@cache
def parts(s):
    x = (s - 1) & s
    out = []
    while x > s // 2:
        out.append((x, s - x))
        x = (x - 1) & s
    return out


@cache
def profile(d):
    a = [d[-1]]
    for x in d[:-1]:
        a = [z + x for z in a] + [z - x for z in a]
    return tuple(map(abs, a))


def prepare(nodes):
    table = [[] for _ in range(256)]
    for s in range(1, 256):
        for a, b in parts(s):
            d = tuple(
                (a & x).bit_count() * (b & y).bit_count()
                - (b & x).bit_count() * (a & y).bit_count()
                for x, y in nodes
            )
            table[s].append((a, b, profile(d)))
    return table


def evaluate(table, marker, info, w):
    total = sum(w)
    require(total > 0 and min(w) >= 0)
    weights = [(i, x) for i, x in enumerate(w) if x]

    @cache
    def objective(p):
        return sum(p[i] * x for i, x in weights)

    best = [0] * 256
    for s in range(1, 256):
        if table[s]:
            best[s] = min(best[a] + best[b] + objective(p) for a, b, p in table[s])
    cost = 15 * best[FULL] + best[FULL - (1 << marker)]
    freq = [sum(x for x, (j, _) in zip(w, info) if j == k) for k in (1, 3, 5, 7)]
    return cost, freq, total


def lower(x, y):
    p, u, a = x
    q, v, b = y
    i = j = 0
    r = u[0] * b
    s = v[0] * a
    value = p * b + q * a
    while i < 4 and j < 4:
        f = min(r, s)
        z, w = 2 * i + 1, 2 * j + 1
        value += f * (z + w + 2 * z * w)
        r -= f
        s -= f
        if not r:
            i += 1
            if i < 4:
                r = u[i] * b
        if not s:
            j += 1
            if j < 4:
                s = v[j] * a
    return value, a * b


def grid_maximum():
    catalog = []
    seen = set()
    for t in shapes(8):
        nodes = read(t)
        table = prepare(nodes)
        for f in range(8):
            info = layouts(nodes, f)
            key = min(s for _, s in info)
            if key in seen:
                continue
            seen.add(key)
            catalog.append([evaluate(table, f, info, w) for w in choices(info)])
    require(len(catalog) == 106)
    threshold = 314
    pairs = 0
    for a, b in combinations_with_replacement(catalog, 2):
        pairs += 1
        require(any(p > threshold * q for x in a for y in b for p, q in [lower(x, y)]))
    print("Marked top shapes", len(catalog), "pair exclusions", pairs)


def main():
    answer = witness()
    prove_square()
    grid_maximum()
    print(json.dumps({"interval": [str(answer)] * 2}))


if __name__ == "__main__":
    main()
