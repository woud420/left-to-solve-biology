"""Sharp crossing count for complete 10 by 10 grids and a uniform-bound check."""

import json
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb

TOP = (((0, 1), (2, 3)), ((4, 5), ((6, 7), (8, 9))))
ATTACH = (
    (((9, 0), (6, (4, 3))), (((8, 1), 5), (7, 2))),
    (((9, 0), (7, (4, 2))), ((8, 3), (6, (5, 1)))),
    (((9, 3), (6, (5, 0))), ((8, (4, 1)), (7, 2))),
    (((9, (4, 2)), (6, 1)), ((8, (5, 3)), (7, 0))),
    (((9, 1), (7, (4, 3))), ((8, 2), (6, (5, 0)))),
    (((9, 3), (7, (5, 1))), (((8, 0), 4), (6, 2))),
    (((9, 1), ((6, 3), 5)), (((8, 2), 4), (7, 0))),
    (((9, 0), (6, (5, 2))), ((8, (4, 3)), (7, 1))),
    (((9, 3), (7, (4, 0))), (((8, 2), 5), (6, 1))),
    (((9, (5, 1)), (7, 2)), ((8, (4, 0)), (6, 3))),
)
N = 10
SIZE = 1 << N
FULL = SIZE - 1
SIGNS = 1 << (N - 2)
CAP = 108
SPECIAL = "(((**)(*(**)))((**)(*(**))))"
WEIGHTS = (22, 0, 19, 24, 4, 22, 0, 5, 0, 0)


def require(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")


def orders(t):
    if isinstance(t, int):
        return [(t,)]
    a, b = map(orders, t)
    return [w for x in a for y in b for w in (x + y, y + x)]


def closest(t, rank):
    if isinstance(t, int):
        return (t,), 0
    x, u = closest(t[0], rank)
    y, v = closest(t[1], rank)
    c = sum(rank[i] > rank[j] for i in x for j in y)
    d = len(x) * len(y) - c
    return (x + y if c <= d else y + x), u + v + min(c, d)


def newick(t, f):
    if isinstance(t, int):
        return f(t)
    return "(" + ",".join(newick(u, f) for u in t) + ")"


def certificate():
    best = None
    for order in orders(TOP):
        rank = {x: i for i, x in enumerate(order)}
        choices, costs = zip(*(closest(t, rank) for t in ATTACH))
        best = (
            min(best, (sum(costs), order, choices))
            if best
            else (sum(costs), order, choices)
        )
    cost, order, choices = best
    require(cost == 170 and N * comb(N, 2) - 2 * cost == 110)
    left = [N * i + j for i in order for j in choices[i]]
    right = [N * i + j for j in order for i in choices[j]]
    require(sorted(left) == sorted(right) == list(range(N * N)))
    pos = {x: i for i, x in enumerate(right)}
    total = sum(pos[i] > pos[j] for i, j in combinations(left, 2))
    require(total == comb(N, 2) ** 2 + 2 * cost == 2365)
    L = newick(TOP, lambda i: newick(ATTACH[i], lambda j: str(N * i + j))) + ";"
    R = newick(TOP, lambda j: newick(ATTACH[j], lambda i: str(N * i + j))) + ";"
    print(json.dumps({"L": L, "R": R, "matching": [[i, i] for i in range(N * N)]}))
    return total


@cache
def shapes(n):
    if n == 1:
        return ("*",)
    return tuple(
        "(" + x + y + ")"
        for i in range(1, n // 2 + 1)
        for x in shapes(i)
        for y in shapes(n - i)
        if i * 2 < n or x <= y
    )


def splits(shape):
    labels = iter(range(N))
    text = iter(shape)
    nodes = []

    def read():
        if next(text) == "*":
            return 1 << next(labels)
        a = read()
        b = read()
        require(next(text) == ")")
        nodes.append((a, b))
        return a | b

    require(read() == FULL and len(nodes) == N - 1)
    return nodes


@cache
def parts(s):
    out = []
    x = (s - 1) & s
    while x > s // 2:
        out.append((x, s - x))
        x = (x - 1) & s
    return out


def determinants(nodes, x, y):
    return tuple(
        (x & a).bit_count() * (y & b).bit_count()
        - (x & b).bit_count() * (y & a).bit_count()
        for a, b in nodes
    )


def profile(d):
    vals = [d[-1]]
    for c in d[:-1]:
        vals = [v + c for v in vals] + [v - c for v in vals]
    return list(map(abs, vals))


@cache
def uniform_cost(sorted_abs):
    return sum(profile(sorted_abs))


def min_average(nodes):
    best = [0] * SIZE
    for s in range(1, SIZE):
        if s & (s - 1) == 0:
            continue
        cap = N * N * SIGNS
        for x, y in parts(s):
            b = best[x] + best[y]
            if b < cap:
                d = determinants(nodes, x, y)
                cap = min(cap, b + uniform_cost(tuple(sorted(map(abs, d)))))
        best[s] = cap
    return best[FULL]


def classes():
    groups = {}
    for x in range(SIGNS):
        u, v = (x >> 2) & 3, (x >> 6) & 3
        key = min(u + 4 * v, (3 - v) + 4 * (3 - u))
        groups.setdefault(key, []).append(x)
    require(len(groups) == 10 and all(len(g) in (16, 32) for g in groups.values()))
    return tuple(groups[k] for k in sorted(groups))


def weight(p):
    return sum(x * y for x, y in zip(p, WEIGHTS))


def survivors(nodes):
    groups = classes()

    @cache
    def projected(d):
        vals = profile(d)
        return tuple(sum(vals[i] for i in g) * (32 // len(g)) for g in groups)

    best = [0] * SIZE
    choices = [[] for _ in range(SIZE)]
    for s in range(1, SIZE):
        for x, y in parts(s):
            p = projected(determinants(nodes, x, y))
            cost = best[x] + best[y] + weight(p)
            choices[s].append((x, y, p, cost))
        if choices[s]:
            best[s] = min(item[-1] for item in choices[s])

    floor = best[FULL]
    spare = CAP * 32 * sum(WEIGHTS) - N * floor
    require((floor, spare) == (33152, 256))

    @cache
    def collect(s, allow):
        if not choices[s]:
            return {(0,) * len(groups)}
        out = set()
        for x, y, p, cost in choices[s]:
            free = best[s] + allow - cost
            if free < 0:
                continue
            for u in collect(x, free):
                for v in collect(y, free):
                    w = tuple(i + j + k for i, j, k in zip(p, u, v))
                    if weight(w) <= best[s] + allow:
                        out.add(w)
        return out

    ps = sorted(collect(FULL, spare))
    require(len(ps) == 23)
    extra = [weight(p) - floor for p in ps]
    suffix = [tuple(map(min, zip(*ps[i:]))) for i in range(len(ps))]
    visits = [0] * (N + 1)

    def search(start, n, left, remaining):
        visits[N - n] += 1
        require(n > 0)
        for i in range(start, len(ps)):
            if extra[i] > left:
                continue
            if any(x + (n - 1) * y > z for x, y, z in zip(ps[i], suffix[i], remaining)):
                continue
            search(
                i,
                n - 1,
                left - extra[i],
                tuple(a - b for a, b in zip(remaining, ps[i])),
            )

    search(0, N, spare, (32 * CAP,) * len(groups))
    require(visits == [1, 10, 54, 229, 737, 2189, 5380, 9782, 9033, 1528, 0])
    print(
        "Weighted minimum", floor, "slack", spare, "profiles", len(ps), "search", visits
    )


def upper_grid():
    vals = sorted((min_average(splits(t)), t) for t in shapes(N))
    require(len(vals) == 98 and vals[0] == (2736, SPECIAL) and vals[1][0] == 2784)
    require([t for val, t in vals if N * val <= SIGNS * CAP] == [SPECIAL])
    print("Shape count", len(vals), "two smallest costs", vals[:2])
    survivors(splits(SPECIAL))


ATTACHMENTS = (
    (9529, (3, ((2, 0), 1))),
    (235, (((3, 0), 1), 2)),
    (236, ((3, (1, 0)), 2)),
)
CHAINS = (
    (3910, "E", ()),
    (85, "BCE", (5, 6)),
    (301, "BE", (5,)),
    (3636, "ABCE", (4, 5, 6)),
    (1778, "ACE", (4, 6)),
    (290, "AE", (3,)),
)
RES = 16


@cache
def absmean(I, J, a):
    def data(p):
        lo, hi = p
        if lo == hi:
            return [(RES * lo, 2 * RES)]
        return [
            (RES * lo + (hi - lo) * i, 2 if 0 < i < RES else 1) for i in range(RES + 1)
        ]

    raw = sum(r * s * abs(8 * x - a * y) for x, r in data(I) for y, s in data(J))
    return Q(raw, (2 * RES) ** 2 * RES * 8 * 8)


def chain_cost(seq, ratios, J):
    u = J[seq[0]]
    val = absmean(u, (0, 0), 0)
    for z, a in zip(seq[1:], ratios):
        v = J[z]
        val = (a * val + (8 - a) * absmean(u, v, 8)) / 8 + absmean(u, v, a)
        u = v
    return val


def uniform_bound():
    require(sum(m for m, t in ATTACHMENTS) == sum(m for m, t, s in CHAINS) == 10000)
    values = []
    for order in orders((0, (1, (2, 3)))):
        rank = {x: i for i, x in enumerate(order)}
        attach = sum(m * (6 - 2 * closest(t, rank)[1]) for m, t in ATTACHMENTS)
        for rest in orders((((4, 3), 2), 1)):
            p = 4 * rank[2]
            J = {}
            for i in rest:
                q = p + (2, 1, 1, 0)[i - 1]
                J["ABCE"[i - 1]] = (8 - q, 8 - p)
                p = q
            middle = sum(m * chain_cost(t, s, J) for m, t, s in CHAINS)
            values.append((Q(attach, 4) + middle) / 10000)
    require(len(values) == 64 and max(values) == Q(443755473, 327680000))
    require(max(values) < Q(1354235, 1000000) < Q(271, 200))
    print("Maximum of 64 rational bounds", max(values))


def main():
    total = certificate()
    upper_grid()
    uniform_bound()
    print(json.dumps({"interval": [str(total)] * 2}))


if __name__ == "__main__":
    main()
