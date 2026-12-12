"""Exact 255-leaf tanglegram score and optimum for the four-attachment grid."""

import json
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb

N = 8
FULL = 255
F = 4
U = ((0, 1), ((2, 3), ((4, 5), (6, 7))))
ROWS = (4, 0, 1, 2, 3, 5, 6, 7)
MASKS = (85, 100, 67, 49, 66, 42, 13, 51, 36, 88, 15, 22, 105, 24)
BLOCK = (
    ((7, ((4, 1), 2)), (6, ((5, 0), 3))),
    ((7, ((4, 0), 3)), (6, ((5, 1), 2))),
    ((7, ((5, 0), 2)), (6, ((4, 1), 3))),
    ((7, ((4, 0), 2)), (6, ((5, 1), 3))),
    ((7, ((4, 1), 3)), (6, ((5, 0), 2))),
    ((7, ((5, 1), 2)), (6, ((4, 0), 3))),
    ((7, ((5, 0), 3)), (6, ((4, 1), 2))),
    ((7, ((5, 1), 3)), (6, ((4, 0), 2))),
)
BASE = ((((7, 0), 3), (((6, 1), 2), 5)),) + BLOCK[:6] + BLOCK[7:] + BLOCK * 2
FIRST = BASE + (
    ((7, ((4, 1), 2)), (((6, 0), 3), 5)),
    ((7, ((4, 0), 3)), (((6, 1), 2), 5)),
    ((7, ((5, 0), 2)), (((6, 1), 3), 4)),
    ((7, (4, (2, 0))), (((6, 1), 3), 5)),
    ((7, (4, (3, 1))), (((6, 0), 2), 5)),
    ((7, (5, (2, 1))), (((6, 0), 3), 4)),
    ((7, (5, (3, 0))), (((6, 1), 2), 4)),
    ((7, (5, (3, 1))), (((6, 0), 2), 4)),
)
SECOND = (
    BASE
    + BLOCK[:2]
    + (((7, ((5, 0), 2)), (((6, 1), 3), 4)), ((7, ((4, 0), 2)), (((6, 1), 3), 5)))
    + FIRST[28:]
)


def require(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")


def switch(i, j, h):
    require((i, j) != (F, F))
    if i == F:
        return 0
    mask = h if j == F else MASKS[2 * (ROWS.index(j) - 1) + h]
    return (mask >> (ROWS.index(i) - 1)) & 1


def tree_map(t, f):
    if isinstance(t, int):
        return f(t)
    return tuple(tree_map(a, f) for a in t)


def at(i, p, c):
    return 4 * ROWS.index(i) + 2 * p + c


def partner(i, p, c, j):
    if i == j == F:
        require(p or c)
        return p, c
    q = c ^ switch(j, i, p)
    d = p ^ switch(i, j, q)
    return q, d


def left_label(i, p, c, j):
    require((i, p, c, j) != (F, 0, 0, F))
    key = 32 * i + 4 * j + 2 * p + c
    return key - (key > 36 * F)


def right_label(j, q, d, i):
    p, c = partner(j, q, d, i)
    require(partner(i, p, c, j) == (q, d))
    return left_label(i, p, c, j)


def tree(trees, label):
    def group(i):
        return tuple(
            tuple(
                tree_map(trees[at(i, p, c)], lambda j, p=p, c=c: label(i, p, c, j))
                for c in range(2)
            )
            for p in range(2)
        )

    return tree_map(U, group)


def splits(t, vertices):
    if isinstance(t, int):
        require(0 <= t < 255)
        return 1 << t
    a, b = [splits(child, vertices) for child in t]
    require(not a & b)
    vertices.append((a, b))
    return a | b


def signed_matrix(trees):
    left, right = [], []
    for tree, side in zip(trees, (left, right)):
        require(splits(tree, side) == (1 << 255) - 1 and len(side) == 254)
    entries = []
    for i, (a, b) in enumerate(left):
        for j, (x, y) in enumerate(right, start=len(left)):
            d = (a & x).bit_count() * (b & y).bit_count() - (a & y).bit_count() * (
                b & x
            ).bit_count()
            if d:
                entries.append(((i, j), (d, -d, -d, d)))
    require(len(entries) == 1308)
    return entries


def eliminate(tables):
    total = 0
    history = []
    remaining = set(range(508))
    while remaining:
        active = {v: set() for v in sorted(remaining)}
        for scope, _values in tables:
            for i in scope:
                active[i].update(scope)
        x = min(active, key=lambda v: len(active[v] - {v}))
        remaining.remove(x)
        others = tuple(sorted(active[x] - {x}))
        require(len(others) <= 10)
        joint = (x,) + others
        relevant = []
        for j in reversed(range(len(tables))):
            scope, values = tables[j]
            if x in scope:
                relevant.append((tuple(joint.index(v) for v in scope), values))
                tables.pop(j)

        def value(bits, relevant=relevant):
            return sum(
                vals[sum(((bits >> p) & 1) << h for h, p in enumerate(pos))]
                for pos, vals in relevant
            )

        choices = []
        maxima = []
        for k in range(1 << len(others)):
            a, b = value(2 * k), value(2 * k + 1)
            maxima.append(max(a, b))
            choices.append(int(b > a))
        history.append((x, others, choices))
        if others:
            tables.append((others, maxima))
        else:
            total += maxima[0]
    require(not tables)
    flips = {}
    for x, others, choices in reversed(history):
        flips[x] = choices[sum(flips[v] << h for h, v in enumerate(others))]
    return total, flips


def witness():
    trees = tree(SECOND, left_label), tree(FIRST, right_label)
    g, flips = eliminate(signed_matrix(trees))
    indices = iter(range(508))

    def order(t):
        if isinstance(t, int):
            return [t]
        a, b = [order(child) for child in t]
        return b + a if flips[next(indices)] else a + b

    left, right = map(order, trees)
    ranks = {x: i for i, x in enumerate(right)}
    hits = sum(ranks[i] > ranks[j] for i, j in combinations(left, 2))
    require(g == 711 and hits == 15837 and g + 2 * hits == comb(255, 2))
    print(
        json.dumps(
            {
                "L": str(trees[0]).replace(" ", "") + ";",
                "R": str(trees[1]).replace(" ", "") + ";",
                "matching": [[i, i] for i in range(255)],
            }
        )
    )
    print("Signed score", g, "attaining layout crossings", hits)
    return hits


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
    "(((**)(!(**)))(*(**)))": 11,
    "((*(**))((!(**))(**)))": 11,
    "(((!(**))(**))(*(**)))": 12,
    "(((**)(!(**)))((**)*))": 1,
    "(((**)*)((!(**))(**)))": 1,
    "(((!(**))(**))((**)*))": 12,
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
    cost = 31 * best[FULL] + best[FULL - (1 << marker)]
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
        value += f * (3 * (z + w) + 4 * z * w)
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
    threshold = 640
    pairs = 0
    for a, b in combinations_with_replacement(catalog, 2):
        pairs += 1
        require(any(p > threshold * q for x in a for y in b for p, q in [lower(x, y)]))
    print("Marked top shapes", len(catalog), "pair exclusions", pairs)


def main():
    answer = witness()
    grid_maximum()
    print(json.dumps({"interval": [str(answer)] * 2}))


if __name__ == "__main__":
    main()
