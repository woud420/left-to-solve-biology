"""Fibonacci HSPR pairs, their labelled paths, and the exact diameter on 13 leaves."""

import json
from collections import defaultdict
from functools import cache
from itertools import combinations, permutations, product

import numpy as np


def histories(n):
    # Internal vertex i has index n+i-1, children occupy two parent slots.
    p = [0] * (2 * n - 2)

    def visit(i):
        if i == n:
            yield bytes(p)
            return
        active = [j for j in range(n + i - 1) if not p[j]]
        for a, b in combinations(active, 2):
            p[a] = p[b] = i
            yield from visit(i + 1)
            p[a] = p[b] = 0

    yield from visit(1)


def neighbors(n, s):
    p = bytearray(s)
    for i in range(1, n - 1):
        v = n + i - 1
        for a in range(v):
            if s[a] != i:
                continue
            for b in range(v):
                if s[b] > i:
                    p[a], p[v], p[b] = s[v], s[b], i
                    yield bytes(p)
                    p[a], p[v], p[b] = s[a], s[v], s[b]


def census(n):
    trees = list(histories(n))
    index = {s: i for i, s in enumerate(trees)}
    size = len(trees)
    degree = (n - 1) * (n - 2)
    edges = np.fromiter(
        (index[t] for s in trees for t in neighbors(n, s)), dtype=np.int32
    ).reshape(size, degree)
    assert len(index) == size and (np.diff(np.sort(edges, axis=1), axis=1) > 0).all()
    # Store the suffix of internal parents and the sorted joint leaf parents.
    # Use n-r hereafter, so that contraction does not renumber retained ranks.
    labels = np.array([[n - r for r in s[:n]] for s in trees], dtype=np.uint8)
    shapes = [bytes(n - r for r in s[n:]) for s in trees]
    table = {}
    diameter = 0
    nreps = 0
    for root, s in enumerate(trees):
        if s[:n] != bytes(sorted(s[:n])):
            continue
        nreps += 1
        dist = np.full(size, -1, dtype=np.int32)
        frontier = np.array([root])
        depth = 0
        while frontier.size:
            dist[frontier] = depth
            out = edges[frontier].ravel()
            frontier = np.unique(out[dist[out] < 0])
            depth += 1
        assert dist.min() == 0
        diameter = max(diameter, depth - 1)
        if n == 7:
            pairs = (
                np.sort(labels[root] * 16 + labels, axis=1).view("S7").ravel().tolist()
            )
            for q, m, d in zip(shapes, pairs, dist.tolist()):
                old = table.setdefault((shapes[root], q, m), d)
                assert old == d
    print("Census", n, size, nreps, diameter, flush=True)
    return diameter, table


def extensions(previous, n):
    # n leaves after contraction. The new cherry has code n.
    triples = list(permutations(range(n), 3))
    result = set()
    for p, q, m in previous:
        for i, j, k in triples:
            h, a = divmod(m[i], 16)
            b, c = divmod(m[j], 16)
            d, l = divmod(m[k], 16)
            # Select one of four contractions by sorting each new cherry's
            # other parent codes. Ties may generate the same pair again.
            if a > c or d > b:
                continue
            free = [v for t, v in enumerate(m) if t != i and t != j and t != k]

            def has(x, y, z, p=p, q=q, free=free):
                return (p, q, bytes(sorted(free + [x, y, z]))) in previous

            if not has(m[i], 16 * d + c, 16 * b + l):
                continue
            if not has(16 * h + c, 16 * b + a, m[k]):
                continue
            if not has(16 * h + c, 16 * d + a, 16 * b + l):
                continue
            large = bytes(
                sorted(free + [16 * n + a, 16 * n + c, 16 * b + n, 16 * d + n])
            )
            result.add((bytes([h]) + p, bytes([l]) + q, large))
    return result


def contractions(p, q, m):
    r = len(m) - 1
    h, k = p[0], q[0]
    free = []
    left = []
    right = []
    for v in m:
        x, y = divmod(v, 16)
        if x == r:
            if y != r:
                left.append(y)
        elif y == r:
            right.append(x)
        else:
            free.append(v)

    def join(*extra):
        return bytes(sorted(free + list(extra)))

    if not left:
        yield 0, join(16 * h + k)
    elif len(left) == 1:
        a = left[0]
        b = right[0]
        yield 1, join(16 * h + a, 16 * b + k)
        yield 2, join(16 * h + k, 16 * b + a)
    else:
        choices = list(product(permutations(left), permutations(right)))
        for (a, c), (b, d) in choices:
            yield 2, join(16 * h + a, 16 * b + c, 16 * d + k)
        for j, v in enumerate(free):
            u, w = divmod(v, 16)
            rest = free[:j] + free[j + 1 :]
            for (a, c), (b, d) in choices:
                yield (
                    3,
                    bytes(
                        sorted(rest + [16 * h + a, 16 * u + c, 16 * b + w, 16 * d + k])
                    ),
                )


def upper(table):
    @cache
    def short(p, q, m, budget):
        if len(m) == 7:
            return table[p, q, m] <= budget
        if budget >= 2 * len(m) - 7:
            return True
        if budget < 0:
            return False
        return any(
            short(p[1:], q[1:], z, budget - cost) for cost, z in contractions(p, q, m)
        )

    pairs = {x for x, d in table.items() if d == 7}
    print("Seven-leaf extremal pairs", len(pairs), flush=True)
    for n in range(8, 12):
        large = extensions(pairs, n - 1)
        pairs = {(p, q, m) for p, q, m in large if not short(p, q, m, 2 * n - 8)}
        print("Upper", n, len(large), len(pairs), flush=True)
    assert not pairs
    return 14


def pair(n):
    # Positive numbers denote internal ranks. Leaf j has identifier 1-j.
    order = [n - 1]
    free = {n - 1: 2}
    next_id = n - 2
    p, q = {}, {}
    rounds = []
    while free:
        active = [x for x in order if x in free]
        layer = []
        for left, right in zip(active, active[1:] + active[:1]):
            x = next_id
            next_id -= 1
            layer.append(x)
            order.insert(order.index(left) + 1, x)
            p[x], q[x] = right, left
            # Each active parent receives one child in each tree this round.
            free[left] -= 1
            if not free[left]:
                del free[left]
            if x > 0:
                free[x] = 2
        rounds.append(layer)
    assert next_id == -n and set(order) == set(range(1 - n, n))
    return p, q, {x: i for i, x in enumerate(order)}, rounds


def clusters(n, parents):
    active = {x: 1 << (-x) for x in range(1 - n, 1)}
    assert set(parents) == set(range(1 - n, n - 1))
    masks = []
    for r in range(1, n):
        a, b = [x for x in active if parents[x] == r]
        left, right = active.pop(a), active.pop(b)
        assert not (left & right)
        active[r] = left | right
        masks.append(active[r])
    assert active == {n - 1: (1 << n) - 1}
    return tuple(masks)


def degree(n):
    d, f, g = 2, 2, 3
    while f < n:
        d, f, g = d + 1, g, f + g
    return d


def lower(p, q, pos):
    def score(tree):
        return sum(pos[x] < pos[h] for x, h in tree.items())

    return score(p) - score(q)


def lift(n, p, q, rounds, previous):
    s, t = rounds[-2:]
    (a,) = [x for x in s if p[x] == 1]
    (c,) = [x for x in t if p[x] == 1]
    (b,) = [x for x in t if q[x] == 1]
    (d,) = [x for x in s if q[x] == 1]
    assert p[1] == p[d] or q[1] == q[a]
    assert a != d and (b == c) == (len(t) == 1)
    prefix = [(1, a, d)] if b == c else [(1, a, b), (1, c, d)]
    u = p.copy()
    for r, x, y in prefix:
        assert u[x] == r < u[y]
        u[x], u[r], u[y] = u[r], u[y], r
    assert {x for x in u if u[x] == 1} == {x for x in q if q[x] == 1}
    small_p, small_q, _, _ = pair(n - 1)
    available = defaultdict(list)
    for x in range(1 - n, 2):
        if u[x] != 1:
            available[u[x] - 1, q[x] - 1].append(x)
    image = {}
    for i in range(2 - n, 1):
        image[i] = available[small_p[i], small_q[i]].pop()
    assert not any(available.values())
    for i in range(1, n - 2):
        image[i] = i + 1
        assert u[i + 1] == small_p[i] + 1 and q[i + 1] == small_q[i] + 1
    return prefix + [(r + 1, image[x], image[y]) for r, x, y in previous]


def replay(n, source, target, path, pos):
    p = source.copy()
    for r, x, y in path:
        assert 1 <= r < n - 1 and x < r and y < r
        assert p[x] == r < p[y]
        # x is promoted, its sibling stays under r, and y becomes its replacement.
        p[x], p[r], p[y] = p[r], p[y], r
    assert p == target
    assert lower(source, target, pos) == len(path)


def family():
    for x, y, z in permutations(range(3)):
        assert (x < y) + (y < z) - (x < z) in (0, 1)
    path = []
    for n in range(2, 234):
        p, q, pos, rounds = pair(n)
        s, t = clusters(n, p), clusters(n, q)
        assert len(rounds) == degree(n)
        bound = lower(p, q, pos)
        assert bound == 2 * n - 2 - degree(n)
        if n >= 11:
            assert bound > 3 * (n - 2) // 2
        if n > 2:
            path = lift(n, p, q, rounds, path)
        replay(n, p, q, path, pos)
        if n == 13:
            for tree in (s, t):
                print("Masks", " ".join(f"{x:04x}" for x in tree))
            print("Moves", path)
            result = bound
        if n in (13, 15, 16, 21, 34, 55, 89, 144, 233):
            print("Pair", n, "distance", bound, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    lo = family()
    for n, expected in enumerate((0, 1, 3, 4, 6, 7), 2):
        diameter, table = census(n)
        assert diameter == expected
    hi = upper(table) + 4
    assert lo == hi == 18
    print(json.dumps({"interval": [str(lo), str(hi)]}))
