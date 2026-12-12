"""RSPR pairs from three interleaved circular tree constructions."""

import json
from bisect import bisect_left
from collections import defaultdict
from functools import cache
from itertools import combinations, product

import numpy as np


def degree(m):
    d, f, g = 2, 2, 3
    while f < m:
        d, f, g = d + 1, g, f + g
    return d


# A rational circular order, checked directly for every instance used below.
STEP = 4 * 832040
PERIOD = 4 * 1346269


def local_pair(m):
    # Reverse ranks 1 through m-1, followed by leaf identifiers m through 2m-1.
    phase = {1: STEP}
    free = {1: 2}
    p, q, layers = {}, {}, []
    i = 2
    terminal = 0
    while free:
        ring = sorted(free, key=phase.get)
        sites = [phase[x] for x in ring]
        layer = list(range(i, i + len(ring)))
        layers.append(layer)
        if i < m:
            for x in layer:
                phase[x] = STEP * x % PERIOD
        else:
            terminal += 1
            for x, left in zip(layer, ring):
                phase[x] = phase[left] + terminal
        gaps = set()
        for x in layer:
            z = phase[x]
            assert 0 <= z < PERIOD and z not in sites
            k = bisect_left(sites, z) % len(ring)
            assert k not in gaps
            gaps.add(k)
            p[x], q[x] = ring[k], ring[k - 1]
        for v in ring:
            free[v] -= 1
            if free[v] == 0:
                del free[v]
        for x in layer:
            if x < m:
                free[x] = 2
        i += len(ring)
    assert terminal == 2 and i == 2 * m and len(layers) == degree(m)
    assert len(set(phase.values())) == len(phase)
    return p, q, phase, layers


@cache
def component(m):
    p, q, phase, layers = local_pair(m)
    if m == 2:
        assert p == q
        return p, q, phase, []
    v = m - 1
    s, t = layers[-2:]
    (a,) = [x for x in s if p[x] == v]
    (d,) = [x for x in s if q[x] == v]
    (c,) = [x for x in t if p[x] == v]
    (b,) = [x for x in t if q[x] == v]
    assert a != d and (b == c) == (len(t) == 1)
    assert p[v] == p[d] or q[v] == q[a]
    prefix = [(v, a, d)] if b == c else [(v, a, b), (v, c, d)]
    u = p.copy()
    for r, x, y in prefix:
        assert u[x] == r > u[y]
        u[x], u[r], u[y] = u[r], u[y], r
    assert {x for x in u if u[x] == v} == {x for x in q if q[x] == v}
    small_p, small_q, _, path = component(m - 1)
    available = defaultdict(list)
    for x in range(v, 2 * m):
        if u[x] != v:
            available[u[x], q[x]].append(x)
    image = {i: i for i in range(1, v)}
    for i in range(2, v):
        assert (u[i], q[i]) == (small_p[i], small_q[i])
    for i in range(v, 2 * (m - 1)):
        image[i] = available[small_p[i], small_q[i]].pop()
    assert not any(available.values())
    moves = prefix + [(r, image[x], image[y]) for r, x, y in path]
    return p, q, phase, moves


def assemble(n):
    # Global identifiers are positive ranks, and 1-j for leaf j.
    m, b = divmod(n, 3)
    p = {n - 2: n - 1, n - 3: n - 2, n - 4: n - 2, n - 5: n - 1}
    q = p.copy()
    moves = []
    orders = [
        {n - i: (STEP * ((i - s) // 3)) % PERIOD for i in range(1, n)}
        for s in range(3)
    ]
    for t in range(3):
        size = m + (t < b)
        u, v, phase, path = component(size)
        image = {i: n - (3 * i + t) for i in range(1, size)}
        for i in range(size, 2 * size):
            image[i] = -3 * (i - size) - t
        for i in range(2, 2 * size):
            p[image[i]] = image[u[i]]
            q[image[i]] = image[v[i]]
        for s, order in enumerate(orders):
            for i, x in image.items():
                z = (phase[i] - STEP * (t < s)) % PERIOD
                if i < size:
                    assert order[x] == z
                else:
                    order[x] = z
        moves.extend((image[r], image[x], image[y]) for r, x, y in path)
    for r in range(1, n - 1):
        assert sum(z[r] != z[r + 1] for z in orders) == 1
    return p, q, orders, moves


def masks(n, tree):
    assert set(tree) == set(range(1 - n, n - 1))
    children = defaultdict(list)
    for child, parent in tree.items():
        assert max(0, child) < parent < n
        children[parent].append(child)
    active = {i: 1 << -i for i in range(1 - n, 1)}
    seq = []
    for r in range(1, n):
        a, b = children[r]
        x, y = active.pop(a), active.pop(b)
        assert not x & y
        active[r] = x | y
        seq.append(active[r])
    assert active == {n - 1: (1 << n) - 1}
    return seq


def difference(p, q, z):
    def score(t):
        return sum(z[x] < z[y] for x, y in t.items())

    return score(p) - score(q)


def witness(n):
    p, q, orders, moves = assemble(n)
    source, target = masks(n, p), masks(n, q)
    if n == 49:
        for seq in (source, target):
            print("Masks", " ".join(f"{x:x}" for x in seq))
        print("Path", moves)
    gaps = [difference(p, q, z) for z in orders]
    m, b = divmod(n, 3)
    expected = 2 * n - 6 - (3 - b) * degree(m) - b * degree(m + 1)
    assert gaps == [expected] * 3 and sum(gaps) == 3 * len(moves)
    for r, x, y in moves:
        assert 1 <= r < n - 1 and x < r and y < r and p[x] == r < p[y]
        p[x], p[r], p[y] = p[r], p[y], r
    assert p == q
    if n >= 49:
        assert expected > 3 * (n - 2) // 2
    return expected


def histories(n):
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


def neighbors(n, s, swaps):
    # Indices 0,...,n-1 are leaves. Rank r is at index n+r-1.
    p = bytearray(s)
    for r in range(1, n - 1):
        v = n + r - 1
        for x in range(v):
            if s[x] != r:
                continue
            for y in range(v):
                if s[y] > r:
                    p[x], p[v], p[y] = s[v], s[y], r
                    yield bytes(p)
                    p[x], p[v], p[y] = s[x], s[v], s[y]
        if swaps and s[v] != r + 1:
            t = bytearray(s)
            t[v], t[v + 1] = t[v + 1], t[v]
            for i, j in enumerate(t):
                if j == r or j == r + 1:
                    t[i] = 2 * r + 1 - j
            yield bytes(t)


def census(n, swaps):
    trees = list(histories(n))
    index = {s: i for i, s in enumerate(trees)}
    size = len(trees)
    rows = []
    for s in trees:
        ids = [index[t] for t in neighbors(n, s, swaps)]
        assert len(ids) == len(set(ids))
        rows.append(ids)
    width = max(map(len, rows))
    # Pad variable-degree rows with self-loops, which never change distances.
    edges = np.array(
        [r + [i] * (width - len(r)) for i, r in enumerate(rows)], dtype=np.int32
    )
    del rows
    diameter = 0
    for i, s in enumerate(trees):
        if s[:n] != bytes(sorted(s[:n])):
            continue
        depth = 0
        dist = np.full(size, -1, dtype=np.int32)
        frontier = np.array([i])
        while frontier.size:
            dist[frontier] = depth
            out = edges[frontier].ravel()
            frontier = np.unique(out[dist[out] < 0])
            depth += 1
        assert dist.min() == 0
        diameter = max(diameter, depth - 1)
    if n >= 6:
        _, _, orders, _ = assemble(n)
        total = np.zeros(size, dtype=np.int32)
        parents = np.array([list(t) for t in trees])
        for z in orders:
            rank = {x: i for i, x in enumerate(sorted(set(z.values())))}
            values = [rank[z[x]] for x in range(1 - n, n)]
            total += (np.array(values[:-1]) < np.array(values[n - 1 :])[parents]).sum(
                axis=1, dtype=np.int32
            )
        assert np.abs(total[edges] - total[:, None]).max() <= 3
    print("RSPR census" if swaps else "HSPR census", n, size, diameter, flush=True)
    return diameter


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    for x, y, z in product(range(3), repeat=3):
        assert (x < y) + (y < z) - (x < z) in (0, 1)
    for n, expected in enumerate((0, 1, 2, 4, 5, 7), 2):
        assert census(n, False) == 3 * (n - 2) // 2
        assert census(n, True) == expected
    for n in range(6, 401):
        distance = witness(n)
        if n in (49, 63, 165, 267, 400):
            print("RSPR pair", n, distance, flush=True)
        if n == 49:
            result = distance
    print(json.dumps({"interval": [str(result), str(result)]}))
