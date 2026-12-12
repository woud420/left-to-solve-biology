"""Exact certificate for an integer partnership game on 1,764 strategies."""

import json
from itertools import combinations, permutations

K = 63
N = 28 * K
L = 112 * K
TARGET = 377
R = 10 * K + 1
H = 110 * R
Q_BOUND = 12
PENALTY = 1 + H**2 * Q_BOUND + 2 * (2 * H + 1) * H**2 * Q_BOUND**2 * L
MARK = tuple(int(e // 4 < 3 and e % 4 < 2) for e in range(28))


def q_entry(e, f):
    if e // 4 != f // 4:
        return 0
    d = 4 if e // 4 < 3 else 5
    return (7 + d) * (e == f) - d * (e % 4 < 2 and f % 4 < 2)


def game(i, j):
    """Any entry of the integer payoff matrix, indexed from zero."""
    def constraints(index):
        block, e = divmod(index, 28)
        col, row = divmod(e, 4)
        result = {10 * block + col: 16}
        if row < 3:
            result[10 * block + 7 + row] = 28
        if MARK[e]:
            result[R - 1] = 4 * TARGET + 2
        return result

    a, b = constraints(i), constraints(j)
    rhs_norm = K * (7 * 16**2 + 3 * 28**2) + (4 * TARGET + 2)**2
    gram = (L**2 * len(a.keys() & b.keys())
            - L * (sum(a.values()) + sum(b.values())) + rhs_norm)
    q = q_entry(i % 28, j % 28) if i // 28 == j // 28 else 0
    return L**2 * q - PENALTY * gram


def margins(x):
    cols = tuple(sum(x[j:j + 4]) for j in range(0, 28, 4))
    rows = tuple(sum(x[i::4]) for i in range(4))
    return cols + rows


def charge(x):
    return sum(a * b for a, b in zip(x, MARK))


def trees():
    """Choose an undirected tree on the four rows, then three marked columns."""
    def component(root, edges):
        seen = {root}
        for _ in range(3):
            for i, j in edges:
                if i in seen or j in seen:
                    seen.update((i, j))
        return seen

    for edges in combinations(combinations(range(4), 2), 3):
        if len(component(0, edges)) != 4:
            continue
        columns = [[16 * (i == j) for i in range(4)] for j in range(4)]
        for edge in edges:
            i, j = edge
            size = len(component(i, set(edges) - {edge}))
            col = [0] * 4
            col[i], col[j] = 4 * (4 - size), 4 * size
            columns.append(col)
        for first in combinations(range(7), 3):
            order = first + tuple(j for j in range(7) if j not in first)
            yield tuple(x for j in order for x in columns[j])


def directions(v):
    """One signed cycle per absent cell, positive at that cell."""
    adj = [[] for _ in range(11)]
    for e, x in enumerate(v):
        if x:
            i, j = e % 4, 4 + e // 4
            adj[i].append((j, e))
            adj[j].append((i, e))
    for e, x in enumerate(v):
        if x:
            continue
        source, goal = e % 4, 4 + e // 4
        paths = {source: ()}
        todo = [source]
        while todo:
            i = todo.pop()
            for j, edge in adj[i]:
                if j not in paths:
                    paths[j] = paths[i] + (edge,)
                    todo.append(j)
        assert len(paths) == 11
        d = [(e, 1)]
        d.extend((f, -1 if i % 2 == 0 else 1)
                 for i, f in enumerate(paths[goal]))
        vector = [0] * 28
        for f, sign in d:
            vector[f] = sign
        assert margins(vector) == (0,) * 11
        yield d, charge(vector)


def gaps(x, cycles):
    """The inactive gaps are a + s*mu/2 for shared multiplier mu/2."""
    pay = []
    for e in range(28):
        j = 4 * (e // 4)
        pay.append(sum(q_entry(e, f) * x[f] for f in range(j, j + 4)))
    return [(-sum(sign * pay[f] for f, sign in d), s) for d, s in cycles]


def labels(x):
    cols = [sum(1 << i for i in range(4) if x[4 * j + i]) for j in range(7)]
    for first in permutations(cols[:3]):
        for last in permutations(cols[3:]):
            yield sum(bits << (4 * j) for j, bits in enumerate(first + last))


def verify(x, size, residue):
    assert margins(x) == (16,) * 7 + (28,) * 4
    assert min(x) >= 0 and sum(a > 0 for a in x) == size
    assert charge(x) % 4 == residue


def catalog():
    ordinary, exceptional = [], {}
    seen = set()
    for v in trees():
        verify(v, 10, 0)
        cycles = list(directions(v))
        assert len(cycles) == 18
        masks = list(labels(v))
        assert seen.isdisjoint(masks)
        seen.update(masks)
        ordinary.append((charge(v) // 4, gaps(v, cycles), masks))
        for j, (d, s) in enumerate(cycles):
            if s <= 0:
                continue
            assert s in (1, 2)
            length = min(v[f] for f, sign in d if sign < 0)
            # The unique orientation with positive charge slope.
            for delta in range(2, length * s, 4):
                assert delta % s == 0
                y = list(v)
                for f, sign in d:
                    y[f] += sign * (delta // s)
                verify(y, 11, 2)
                g = gaps(y, cycles)
                mu = -2 * g[j][0] // s
                slack = [2 * a + b * mu for a, b in g]
                assert slack[j] == 0
                if min(slack[:j] + slack[j + 1:]) <= 0:
                    continue
                level = charge(y) // 4
                exceptional.setdefault(mu, {}).setdefault(level, set()).update(labels(y))
    assert len(ordinary) == 560 and len(seen) == 80640
    # Given the local support and charge, the exceptional solution and mu are unique.
    seen = set()
    for groups in exceptional.values():
        for level, masks in groups.items():
            for mask in masks:
                assert (level, mask) not in seen
                seen.add((level, mask))
    assert len(exceptional) == 26 and len(seen) == 176256
    return ordinary, exceptional


def ordinary_at(catalog_v, mu):
    groups = {}
    for level, g, masks in catalog_v:
        if all(2 * a + s * mu > 0 for a, s in g):
            groups.setdefault(level, []).extend(masks)
    return groups


def supports(catalog_v, catalog_w):
    """The support list, lazily yielding ordered tuples of 28-bit masks."""
    def visit(at, chosen, left, prefix):
        if at == K:
            if left == 0:
                yield tuple(prefix)
            return
        groups = w if at == chosen else v
        for j in sorted(groups):
            if left - j not in suffix[at + 1]:
                continue
            for mask in groups[j]:
                prefix.append(mask)
                yield from visit(at + 1, chosen, left - j, prefix)
                prefix.pop()

    for mu in sorted(catalog_w, key=abs):
        v, w = ordinary_at(catalog_v, mu), catalog_w[mu]
        for chosen in range(K):
            suffix = [set() for _ in range(K + 1)]
            suffix[K] = {0}
            for at in reversed(range(K)):
                levels = w if at == chosen else v
                suffix[at] = {i + j for i in levels for j in suffix[at + 1]
                              if i + j <= TARGET}
            yield from visit(0, chosen, TARGET, [])


def histogram(groups):
    return [len(groups.get(j, ())) for j in range(13)]


def count(v, w):
    # Coefficients above TARGET cannot contribute.
    f = w
    for _ in range(K - 1):
        g = [0] * min(TARGET + 1, len(f) + 12)
        for j, b in enumerate(v):
            if b:
                for i in range(min(len(f), len(g) - j)):
                    g[i + j] += f[i] * b
        f = g
    return K * f[TARGET]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert max(sum(abs(q_entry(i, j)) for j in range(28))
               for i in range(28)) <= Q_BOUND
    assert all(q_entry(i, j) == q_entry(j, i) for i in range(28) for j in range(28))
    assert game(0, N - 1) == game(N - 1, 0)
    a = PENALTY - H**2 * Q_BOUND
    assert a > 2 * (2 * H + 1) * H**2 * Q_BOUND**2 * L
    print("dimension", N, "support size", R, "penalty", PENALTY)
    catalog_v, catalog_w = catalog()
    sample = next(supports(catalog_v, catalog_w))
    assert len(sample) == K and sum(m.bit_count() for m in sample) == R
    total = 0
    main_choices = 0
    for mu, groups in sorted(catalog_w.items()):
        v = histogram(ordinary_at(catalog_v, mu))
        w = histogram(groups)
        if mu in (4, 12, 20, 28):
            assert sum(v) == 80640
            main_choices += sum(w)
        term = count(v, w)
        if term:
            print("mu", mu, "V", v, "W", w)
            total += term
    assert main_choices == 103680
    assert 164399 * 80640**K < 100000 * total < 164400 * 80640**K
    assert total**24 > 15120**N
    print("supports", total)
    lo = 1497463824199
    assert lo**N < total * 10**(12 * N) < (lo + 1)**N
    print(json.dumps({"interval": ["1.497463824199", "1.497463824200"]}))


if __name__ == "__main__":
    main()
