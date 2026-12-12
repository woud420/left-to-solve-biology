"""Check the large caterpillar pair and the local HSPR alignment blocks."""

import hashlib
import json
import sys
from collections import Counter
from itertools import permutations
from math import comb


def capacity(m, w):
    return sum(comb(m, j) for j in range(w + 1))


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
    assert 2 * n - 2 - m - w <= gap
    return p, q, pos, gap


def choose_path(p, q, z, n):
    # This is just a path finder. Replay below verifies the literal moves.
    active = {}

    def add(rec):
        x, a, b = rec
        for parent in {a, b}:
            active.setdefault(parent, {})[x] = rec

    for x in range(0, -n, -1):
        add((x, p[x], q[x]))
    path = []
    seed = 0
    for v in range(n - 1, 1, -1):
        if v == 90:
            seed = 825
        old = list(active[v].values())
        for x, a, b in old:
            for parent in {a, b}:
                del active[parent][x]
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
        assert choices
        seed = (1664525 * seed + 1013904223) % (1 << 32)
        new, moves = choices[(seed >> 16) % len(choices)]
        for rec in new:
            add(rec)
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


def check_local_blocks():
    # A record name refers to the leaf identity. Letters in its tuple
    # refer to parent positions. r is the cherry and h,k are its parents.
    def check(records, moves, expected):
        current = {x: u for x, (u, v) in records.items()}
        target = {x: v for x, (u, v) in records.items()}
        current["r"] = "h"
        target["r"] = "k"
        for x, y in moves:
            assert current[x] == "r" and current[y] != "r"
            current[x], current["r"], current[y] = current["r"], current[y], "r"
        assert {x for x in current if current[x] == "r"} == {
            x for x in target if target[x] == "r"
        }
        assert Counter(
            current[x] + target[x] for x in current if current[x] != "r"
        ) == Counter(expected)

    disjoint = {"x": "rd", "t": "ra", "y": "br", "v": "er"}
    shared = {"l": "rr", "x": "ra", "y": "br"}
    check(disjoint, ["xy", "tv"], ["hd", "ba", "ek"])
    check(shared, ["xy"], ["ha", "bk"])
    check(shared, ["ly", "xl"], ["hk", "ba"])
    check({"l": "rr", "x": "rr"}, [], ["hk"])
    disjoint["z"] = shared["z"] = "uw"
    check(disjoint, ["xz", "ty", "zv"], ["hd", "ua", "bw", "ek"])
    check(shared, ["lz", "xy", "zl"], ["hk", "ua", "bw"])
    check(shared, ["xz", "ly", "zl"], ["ha", "uk", "bw"])
    check(shared, ["lz", "xl", "zy"], ["hw", "ua", "bk"])
    print("Eight local HSPR alignment blocks checked")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    check_local_blocks()
    m, w = 19, 9
    n = capacity(m, w)
    assert n == 262144
    p, q, z, lo = build(n, m, w)
    path = choose_path(p, q, z, n)
    replay(p, q, z, n, path)
    hi = len(path)
    assert lo == hi == 524258
    witness = json.dumps(
        {"source": p, "target": q, "order": sorted(z, key=z.get), "moves": path},
        sort_keys=True, separators=(",", ":")
    )
    if "--witness" in sys.argv:
        print(witness)
    print("Leaves", n, "scores", score(p, z), score(q, z), "path length", hi)
    print("Witness SHA256", hashlib.sha256(witness.encode()).hexdigest())
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
