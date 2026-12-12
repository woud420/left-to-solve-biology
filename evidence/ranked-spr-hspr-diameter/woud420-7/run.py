"""A 1,024-leaf caterpillar pair with exact HSPR and RSPR distance 2,030."""

import hashlib
import json
from collections import Counter
from itertools import permutations
from math import comb


def capacity(m, w):
    return sum(comb(m, j) for j in range(w + 1))


def deficit(n):
    d, a, b = 2, 1, 2
    while b < n:
        d, a, b = d + 1, b, a + b
    return d


def validate(tree, n):
    assert set(tree) == set(range(1 - n, n)) - {1}
    assert all(tree[v] < v for v in range(2, n))
    assert Counter(tree.values()) == {v: 2 for v in range(1, n)}


def score(p, z):
    return sum(z[x] < z[u] for x, u in p.items())


def build(n, m, w):
    assert m >= 1 and w >= 1 and 2 <= n <= capacity(m, w)
    rows = [[] for _ in range(m)]
    parent = {}

    def visit(depth, left_turns, above):
        if depth == m or left_turns == w or len(parent) == n - 1:
            return
        v = len(parent)
        parent[v] = above
        rows[depth].append(v)
        visit(depth + 1, left_turns + 1, v)
        visit(depth + 1, left_turns, v)

    visit(0, 0, None)
    assert len(parent) == n - 1
    # The reverse indices give the source chain, the values give preorder.
    z = dict(enumerate((v for row in rows for v in reversed(row)), 1))
    index = {v: i for i, v in z.items()}
    p = {i: i - 1 for i in range(2, n)}
    q = {i: index[parent[z[i]]] for i in range(2, n)}

    def slots(tree):
        used = Counter(tree.values())
        ordered = sorted(z, key=z.get, reverse=True)
        return [v for v in ordered for _ in range(2 - used[v])]

    left = slots(p)
    right = slots(q)
    assert len(left) == len(right) == n
    d = min(n, w + 1)
    for j, u in enumerate(left):
        p[-j] = u
        q[-j] = right[(j + d) % n]
        if j < n - d:
            assert z[q[-j]] < z[u]

    validate(p, n)
    validate(q, n)
    assert all(p[i] == i - 1 for i in range(2, n))
    before = {i: [] for i in z}
    for i in range(n):
        before[p[-i]].append(-i)
    order = [x for v in sorted(z, key=z.get) for x in before[v] + [v]]
    assert sorted(order) == list(range(1 - n, n))
    pos = {v: i for i, v in enumerate(order)}
    gap = score(p, pos) - score(q, pos)
    assert 2 * n - 2 - m - w <= gap <= 2 * n - 2 - deficit(n)
    return p, q, pos, gap


def choose_path(p, q, z, n, seed):
    # This is just a path finder. Replay below verifies the literal moves.
    active = [(x, p[x], q[x]) for x in range(0, -n, -1)]
    path = []
    for v in range(n - 1, 1, -1):
        free = [t for t in active if v not in t[1:]]
        old = [t for t in active if v in t[1:]]
        left = [t for t in old if t[1] == v != t[2]]
        right = [t for t in old if t[2] == v != t[1]]
        assert len(left) == len(right) <= 2
        local = (z[v] < z[p[v]]) - (z[v] < z[q[v]])
        local += sum(z[b] < z[a] for x, a, b in old)
        choices = []
        for promote in permutations(left):
            for graft in permutations(right):
                h = p[v]
                new, moves = [], []
                for (x, _, b), (y, a, _) in zip(promote, graft):
                    new.append((x, h, b))
                    moves.append((v, x, y))
                    h = a
                new.append((v, h, q[v]))
                if local - sum(z[b] < z[a] for x, a, b in new) == len(moves):
                    choices.append((new, moves))
        if not choices:
            return None
        seed = (1664525 * seed + 1013904223) % (1 << 32)
        new, moves = choices[(seed >> 16) % len(choices)]
        active = free + new
        path.extend(moves)
    return path


def replay(p, q, z, n, path):
    def below(x, v):
        return 1 - n <= x <= 0 or v < x < n

    current = dict(p)
    for v, x, y in path:
        assert 1 < v < n and below(x, v) and below(y, v)
        assert current[x] == v and current[y] < v
        h, k = current[v], current[y]
        assert h < v
        old = (z[x] < z[v]) + (z[v] < z[h]) + (z[y] < z[k])
        current[x], current[v], current[y] = h, k, v
        new = (z[x] < z[h]) + (z[v] < z[k]) + (z[y] < z[v])
        assert old - new == 1
    assert current == q


def protected(t, count=1):
    assert count in (1, 2) and t >= 4 + count
    a, m = 1, 1
    for _ in range(t - 2):
        a, m = m, a + m
    n = m + count
    order = [1]
    free = {1: 2}
    p, q = {}, {}
    ranges = {}
    for _ in range(t - 3):
        active = [x for x in order if free[x]]
        new = {}
        start = len(free) + 1
        for left, right in zip(active, active[1:] + active[:1]):
            v = len(free) + 1
            new[left] = v
            p[v], q[v] = right, left
            free[v] = 2
            free[left] -= 1
        stop = len(free)
        for x in range(start, stop + 1):
            ranges[x] = stop
        order = [y for x in order for y in ([x, new[x]] if x in new else [x])]
    assert len(order) == m - 1
    slots = [x for x in order for _ in range(free[x])]
    assert len(slots) == m
    parents = [x for x in order if free[x] == 1][:count]
    assert len(parents) == count
    for r, h in enumerate(parents, m):
        p[r] = q[r] = h
        order.insert(order.index(h) + 1, r)
        j = slots.index(h)
        slots[j:j + 1] = [r, r]
    before = {x: [] for x in order}
    for i, v in enumerate(slots):
        p[-i], q[-i] = v, slots[i - 2]
        before[p[v] if v >= m else v].append(-i)
    full = [x for v in order for x in before[v] + [v]]
    z = {v: i for i, v in enumerate(full)}
    assert sorted(full) == list(range(1 - n, n))
    validate(p, n)
    validate(q, n)
    for r in range(m, n):
        assert z[r] == z[p[r]] + 1
        assert all(p[x] != r or q[x] != r for x in p)
    lower = score(p, z) - score(q, z) + count
    assert lower == 2 * n - 1 - t

    u = dict(p)
    length = 0

    def move(v, x, y):
        nonlocal length
        assert x <= 0 or x > v
        assert y <= 0 or y > v
        assert u[x] == v and u[y] < v
        u[x], u[v], u[y] = u[v], u[y], v
        length += 1

    for r in range(n - 1, m - 1, -1):
        pool = {}
        for x in u:
            if (x <= 0 or x > r) and u[x] <= r:
                pool.setdefault((u[x], q[x]), []).append(x)
        labels = [pool[v, slots[i - 2]].pop() for i, v in enumerate(slots)]
        assert not any(pool.values())
        j = slots.index(r)
        move(r, labels[j], labels[(j + 2) % len(slots)])
        move(r, labels[j + 1], labels[(j + 3) % len(slots)])
        slots[j:j + 2] = [p[r]]
    # Continue using the final two leaf rounds for each smaller pair.
    for v in range(m - 1, 1, -1):
        end = ranges[v]
        stock = Counter(p[x] for x in range(2, end + 1))
        assert stock == Counter(q[x] for x in range(2, end + 1))
        pool = {}
        for x in u:
            if (x <= 0 or x > v) and u[x] <= v:
                pool.setdefault((u[x], q[x]), []).append(x)

        def layer(used):
            opens = [x for x in order if x <= v and stock[x] <= used]
            return [pool[right, left].pop()
                    for left, right in zip(opens, opens[1:] + opens[:1])]

        for x in range(v + 1, end + 1):
            pool[p[x], q[x]].pop()
        earlier, last = layer(1), layer(0)
        assert not any(pool.values())
        a, = [x for x in earlier if u[x] == v]
        d, = [x for x in earlier if q[x] == v]
        b, = [x for x in last if q[x] == v]
        c, = [x for x in last if u[x] == v]
        if b == c:
            move(v, a, d)
        else:
            move(v, a, b)
            move(v, c, d)
    assert u == q and length == lower
    print("Protected pair", n, "HSPR distance", length)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    for m in range(1, 13):
        for w in range(1, m + 1):
            full = capacity(m, w)
            for size in sorted({2, max(2, full // 2), full}):
                build(size, m, w)
    for t in range(5, 17):
        protected(t)
        if t >= 6:
            protected(t, 2)
    n = 1024
    assert capacity(11, 5) == n and deficit(n) == 16
    p, q, z, lo = build(n, 11, 5)
    path = choose_path(p, q, z, n, seed=4)
    assert path is not None
    replay(p, q, z, n, path)
    hi = len(path)
    assert lo == hi == 2030
    witness = json.dumps(
        {"source": p, "target": q, "order": sorted(z, key=z.get), "moves": path},
        sort_keys=True, separators=(",", ":")
    )
    print(witness)
    print("Leaves", n, "scores", score(p, z), score(q, z), "path length", hi)
    print("Witness SHA256", hashlib.sha256(witness.encode()).hexdigest())
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
