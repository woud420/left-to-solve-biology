"""Exact RSPR diameters on twelve and thirteen leaves."""

import json
from collections import Counter, deque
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


def six_with_swaps():
    n = 6
    trees = list(histories(n))

    def adjacent(p):
        yield from neighbors(n, p)
        for i in range(1, n - 1):
            v = n + i - 1
            if p[v] != i + 1:
                t = bytearray(i + 1 if x == i else i if x == i + 1 else x for x in p)
                t[v], t[v + 1] = t[v + 1], t[v]
                yield bytes(t)

    edges = {p: list(adjacent(p)) for p in trees}
    diameter = 0
    for s in trees:
        if s[:n] != bytes(sorted(s[:n])):
            continue
        dist = {s: 0}
        queue = deque([s])
        while queue:
            u = queue.popleft()
            for v in edges[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    queue.append(v)
        assert len(dist) == len(trees)
        diameter = max(diameter, max(dist.values()))
    print("Six-leaf RSPR diameter", diameter, flush=True)
    assert diameter == 5


SOURCE = (
    0x0003, 0x000C, 0x001C, 0x003C, 0x007C, 0x007F,
    0x00FF, 0x01FF, 0x03FF, 0x07FF, 0x0FFF, 0x1FFF,
)
TARGET = (
    0x1400, 0x0900, 0x0220, 0x0041, 0x1402, 0x0084,
    0x0908, 0x0230, 0x1443, 0x098C, 0x1673, 0x1FFF,
)
PATH = (
    (13, 0, 10), (13, 1, 12), (14, 2, 8), (14, 3, 11),
    (15, 4, 5), (15, 2, 9), (16, 2, 0), (16, 4, 6),
    (17, 2, 1), (17, 16, 13), (18, 4, 7), (22, 16, 17),
    (21, 20, 17), (21, 15, 16), (20, 19, 15), (20, 3, 14),
    (19, 18, 14), (19, 4, 3),
)
ORDERS = (
    (24, 22, 18, 19, 14, 23, 20, 15, 21, 16, 17, 13),
    (24, 14, 22, 18, 19, 13, 23, 20, 15, 21, 16, 17),
    (24, 14, 22, 23, 20, 15, 21, 16, 17, 18, 19, 13),
)


def parents(masks):
    n = len(masks) + 1
    active = {1 << j: j for j in range(n)}
    p = [None] * (2 * n - 2)
    for v, z in enumerate(masks, n):
        a, b = [x for x in active if x & z]
        assert a | b == z
        p[active.pop(a)] = p[active.pop(b)] = v
        active[z] = v
    assert active == {(1 << n) - 1: 2 * n - 2}
    assert None not in p
    return tuple(p)


def moved(p, r, x, y):
    assert x < r and y < r and p[x] == r < p[y]
    u = list(p)
    u[x], u[r], u[y] = p[r], p[y], r
    return tuple(u)


def replay(source, target, path):
    p, q = parents(source), parents(target)
    u = p
    for r, x, y in path:
        assert len(source) < r < len(u) and min(x, y) >= 0
        u = moved(u, r, x, y)
    assert u == q
    return p, q


def rerankings(p):
    n = len(p) // 2 + 1
    dist = {p: 0}
    queue = deque([p])
    while queue:
        u = queue.popleft()
        for r in range(n, len(p) - 1):
            if u[r] == r + 1:
                continue
            v = [r + 1 if x == r else r if x == r + 1 else x for x in u]
            v[r], v[r + 1] = v[r + 1], v[r]
            assert all(j > i for i, j in enumerate(v))
            t = tuple(v)
            if t not in dist:
                dist[t] = dist[u] + 1
                queue.append(t)
    return dist


def exclude(p, q, limit):
    n, root = 13, len(p)
    assert root == 24
    positions = []
    for order in ORDERS:
        assert sorted(order) == list(range(n, root + 1))
        positions.append({x: i for i, x in enumerate(order)})

    def gap(r, u, z):
        return sum(z[q[x]] < z[u[x]] for x in range(r)) + sum(
            (z[x] < z[u[x]]) - (z[x] < z[q[x]]) for x in range(r, root)
        )

    seen = set()
    counts = Counter()
    queue = deque([(n, p, 0)])
    while queue:
        r, u, cost = queue.popleft()
        if (r, u) in seen:
            continue
        seen.add((r, u))
        assert all(u[x] == q[x] or min(u[x], q[x]) >= r for x in range(r))
        if any(gap(r, u, z) > limit - cost for z in positions):
            continue
        counts[r - n + 1] += 1
        assert r < root, "An affordable path reached the target."
        if all((u[x] == r) == (q[x] == r) for x in range(r)):
            queue.appendleft((r + 1, u, cost))
        if cost == limit:
            continue
        for x in range(r):
            if u[x] == r:
                for y in range(r):
                    if u[y] > r:
                        queue.append((r, moved(u, r, x, y), cost + 1))
    return counts, len(seen)


def lower():
    p, q = replay(SOURCE, TARGET, PATH)
    assert len(PATH) == 18
    rankings = rerankings(p)
    assert sorted(rankings.values()) == list(range(5))
    total = 0
    retained = Counter()
    for u, cost in rankings.items():
        counts, tested = exclude(u, q, len(PATH) - 1 - cost)
        print("Swaps", cost, "tested", tested, "retained", dict(counts))
        retained.update(counts)
        total += tested
    assert total == 5874
    assert retained == {1: 214, 2: 216, 3: 80, 4: 12}
    return len(PATH)


def triangular(n):
    # Internal identifiers are reverse indices, with 1 at the root.
    # Leaves are 0, -1, ..., 1-n.
    size = n - 1
    p = {i: i - 1 for i in range(2, n)}
    q = {}
    z = {}
    previous = {}
    k = 0
    while len(z) < size:
        k += 1
        row = {}
        for t in range(k, 0, -1):
            i = len(z) + 1
            row[t] = i
            z[i] = (t, k)
            if i > 1:
                q[i] = previous[min(t, k - 1)]
            if i == size:
                break
        previous = row
    d = 2 if len(previous) == 1 else 3

    def remaining(parent):
        used = Counter(parent.values())
        return [v for v in sorted(z, key=z.get, reverse=True)
                for _ in range(2 - used[v])]

    left = remaining(p)
    right = remaining(q)
    assert len(left) == len(right) == n
    for j, u in enumerate(left):
        p[-j] = u
        q[-j] = right[(j + d) % n]
        if j < n - d:
            assert z[q[-j]] < z[u]
    for parents_map in (p, q):
        assert set(parents_map) == set(range(1 - n, n)) - {1}
        assert Counter(parents_map.values()) == {i: 2 for i in range(1, n)}
        assert all(parents_map[i] < i for i in range(2, n))

    # Place every leaf just before its source parent, and break ties by label.
    order = sorted(range(1, n), key=z.get)
    before = {v: [] for v in order}
    for j in range(n):
        before[p[-j]].append(-j)
    full = [x for v in order for x in before[v] + [v]]
    pos = {v: i for i, v in enumerate(full)}
    gap = sum((pos[x] < pos[p[x]]) - (pos[x] < pos[q[x]]) for x in p)
    assert gap >= 2 * n - 1 - k - d > 3 * (n - 2) // 2
    if n <= 17 or n == 500:
        print("Caterpillar", n, "rows", k, "gap", gap, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    lo = lower()
    six_with_swaps()
    for size in range(11, 501):
        triangular(size)
    for n, expected in enumerate((0, 1, 3, 4, 6, 7), 2):
        diameter, table = census(n)
        assert diameter == expected
    hi = upper(table) + 4
    assert lo == hi == 18
    print(json.dumps({"interval": [str(lo), str(hi)]}))
