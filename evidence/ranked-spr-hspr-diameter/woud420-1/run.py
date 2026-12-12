"""Finite certificate of the HSPR diameter on eleven and twelve leaves."""

import json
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


def parents(masks):
    n = len(masks) + 1
    active = {1 << j: j for j in range(n)}
    p = [0] * (2 * n - 2)
    for r, mask in enumerate(masks, 1):
        children = [x for x in active if x & mask]
        assert len(children) == 2 and children[0] | children[1] == mask
        for x in children:
            p[active.pop(x)] = n - r
        active[mask] = n + r - 1
    assert len(active) == 1 and all(p)
    return bytes(p[n:]), p[:n]


def same_rank(m, h):
    r = len(m) - 1
    for i, x in enumerate(m):
        if x >> 4 != r:
            continue
        for j, y in enumerate(m):
            if y >> 4 == r:
                continue
            leaf = bytearray(m)
            leaf[i] = 16 * h + (x & 15)
            leaf[j] = 16 * r + (y & 15)
            yield bytes([y >> 4] + sorted(leaf))


def lower(table, cap):
    p, a = parents(
        [0x003, 0x00C, 0x030, 0x0C0, 0x300, 0x0F0, 0xC00, 0xC0C, 0x303, 0xCFC, 0xFFF]
    )
    q, b = parents(
        [0xC00, 0x0C0, 0x300, 0x030, 0x003, 0x303, 0x00C, 0x0F0, 0x0FC, 0x3FF, 0xFFF]
    )
    starts = {bytes(sorted(16 * x + y for x, y in zip(a, b))): 0}
    for n in range(12, 7, -1):
        buckets = [set() for _ in range(cap + 1)]
        for m, cost in starts.items():
            buckets[cost].add(p[:1] + m)
        seen = set()
        starts = {}
        cherry = 17 * (n - 1)
        for cost, work in enumerate(buckets):
            for state in work:
                if state in seen:
                    continue
                seen.add(state)
                m, h = state[1:], state[0]
                if m.count(cherry) == 2:
                    u = bytes(sorted([x for x in m if x != cherry] + [16 * h + q[0]]))
                    starts.setdefault(u, cost)
                if cost < cap:
                    buckets[cost + 1].update(
                        x for x in same_rank(m, h) if x not in seen
                    )
            work.clear()
        print("Lower", n, len(seen), len(starts), flush=True)
        p, q = p[1:], q[1:]
    return min(cost + table[p, q, m] for m, cost in starts.items())


if __name__ == "__main__":
    for n, expected in enumerate((0, 1, 3, 4, 6, 7), 2):
        distance, table = census(n)
        assert distance == expected
    hi = upper(table) + 2
    lo = lower(table, hi)
    assert lo == hi == 16
    print(json.dumps({"interval": [str(lo), str(hi)]}))
