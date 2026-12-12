"""Exact maximum crossing number at 24 leaves. See README.md for proof.

The projected-tree calculations build on PRs 305, 310 and 313.
This version generates only the shapes within the necessary budget
and tests for a forced four by six grid. CC BY-SA 4.0.
"""

import json
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import comb

N = 24
SCALE = 1 << N
LEAF = ()
CHERRY = (LEAF, LEAF)
LIMIT = 38 * SCALE


def require(test):
    if not test:
        raise ArithmeticError("unexpected census or inequality")


@cache
def splits(t):
    if isinstance(t, int):
        return frozenset([t]), ()
    (a, A), (b, B) = map(splits, t)
    require(a.isdisjoint(b))
    return a | b, A + B + ((a, b),)


def matrix(t, u):
    left, A = splits(t)
    right, B = splits(u)
    require(left == right)
    return tuple(
        tuple(len(a & c) * len(b & d) - len(a & d) * len(b & c) for c, d in B)
        for a, b in A
    )


def vectors(rows):
    choices = [(0,) * len(rows[0])]
    for row in rows:
        choices = [
            tuple(i + s * j for i, j in zip(v, row)) for v in choices for s in (1, -1)
        ]
    return choices


def witness():
    left = (
        ((((0, 2), 4), ((1, 3), 5)), (((6, 9), 10), ((7, 8), 11))),
        ((((12, 17), 14), ((13, 16), 15)), (((18, 23), 21), ((19, 22), 20))),
    )
    right = (
        (((0, 12), (6, 18)), ((1, 19), (7, 13))),
        (
            (((2, 14), (8, 20)), ((3, 21), (9, 15))),
            (((4, 16), (10, 22)), ((5, 23), (11, 17))),
        ),
    )
    labels, L = splits(left)
    _, R = splits(right)
    require(labels == frozenset(range(N)))
    M = matrix(left, right)

    def top(pair, n):
        return len(pair[0]) + len(pair[1]) > n

    require(
        all(
            x == 0
            for row, l in zip(M, L)
            for x, r in zip(row, R)
            if top(l, 6) == top(r, 4)
        )
    )

    def value(matrix, selected, s):
        rows = [row for row, pair in zip(matrix, selected) if top(pair, s)]
        return max(sum(map(abs, v)) for v in vectors(rows))

    a = value(M, L, 6)
    b = value(list(zip(*M)), R, 4)
    require((a, b) == (18, 22))
    print("Match equal leaf labels")
    print("L =", str(left).replace(" ", "") + ";")
    print("R =", str(right).replace(" ", "") + ";")
    print("Block scores", a, b)
    return (comb(N, 2) - a - b) // 2


@cache
def size(t):
    return sum(map(size, t)) if t else 1


@cache
def cherries(t):
    return 1 if t == CHERRY else sum(map(cherries, t))


@lru_cache(maxsize=16384)
def curve(A):
    """Scaled expectations of the absolute shifted signed sum."""
    counts = {0: 1}
    for d in A:
        after = defaultdict(int)
        for s, k in counts.items():
            after[s + d] += k
            after[s - d] += k
        counts = after
    # For integer shifts the first difference changes by twice the
    # mass of the signed sum at the negated shift.
    values = [sum(abs(s) * k for s, k in counts.items())]
    delta = counts.get(0, 0)
    for t in range(sum(A)):
        values.append(values[-1] + delta)
        delta += 2 * counts.get(-t - 1, 0)
    return tuple(x << (N - len(A)) for x in values)


@lru_cache(maxsize=120000)
def mean(A):
    if not A:
        return 0
    if 2 * A[0] >= sum(A):
        return A[0] * SCALE
    return curve(A[1:])[A[0]]


def retain(values):
    if len(values) == 1:
        return tuple(values)
    kept = []
    for b in sorted(values, key=lambda v: (sum(v), v)):
        if not any(all(x <= y for x, y in zip(curve(a), curve(b))) for a in kept):
            kept.append(b)
    return tuple(kept)


def merge(A, B, d):
    return tuple(sorted(A + B + ((d,) if d else ()), reverse=True))


def totals(types):
    r, rr, b, bb, rb = types
    return r + 2 * rr + rb, b + 2 * bb + rb


@cache
def free(types):
    """Profiles from arbitrary trees on contracted color types."""
    red, blue = totals(types)
    if red * blue == 0 or sum(types) == 1:
        return ((),)
    out = set()
    for u in product(*(range(x + 1) for x in types)):
        if not any(u):
            continue
        v = tuple(a - b for a, b in zip(types, u))
        if u > v:
            continue
        r, b = totals(u)
        d = abs(r * blue - b * red)
        out.update(merge(A, B, d) for A, B in product(free(u), free(v)))
    return retain(out)


@cache
def fees(r, b, i, j):
    a = r - 2 * i
    c = b - 2 * j
    return tuple(
        z * SCALE + min(map(mean, free((a - z, i, c - z, j, z))))
        for z in range(1 + min(a, c))
    )


@cache
def first(t):
    if not t:
        return (0,)
    if t == CHERRY:
        return (SCALE, SCALE)
    a, b = t
    table = [1000 * SCALE] * (1 + size(t) // 2)
    for i, x in enumerate(first(a)):
        for j, y in enumerate(first(b)):
            for z, fee in enumerate(fees(size(a), size(b), i, j)):
                k = i + j + z
                table[k] = min(table[k], x + y + fee)
    return tuple(table)


@lru_cache(maxsize=50000)
def root_profiles(t, r):
    """One fully colored tree. Group by numbers of red and blue cherries."""
    if not t:
        return {(0, 0): ((),)}
    if t == CHERRY:
        return {(int(r == 2), int(r == 0)): ((),)}
    a, b = t
    out = defaultdict(set)
    for x in range(max(0, r - size(b)), min(r, size(a)) + 1):
        d = abs(x * size(t) - r * size(a))
        U, V = root_profiles(a, x), root_profiles(b, r - x)
        for ((i, j), As), ((k, l), Bs) in product(U.items(), V.items()):
            out[i + k, j + l].update(merge(A, B, d) for A, B in product(As, Bs))
    return {key: retain(vals) for key, vals in out.items()}


@lru_cache(maxsize=24000)
def root_fees(t, r):
    if t == CHERRY:
        require(r == 1)
        return {(0, 0): SCALE}
    a, b = t
    out = {}
    for x in range(max(0, r - size(b)), min(r, size(a)) + 1):
        d = abs(x * size(t) - r * size(a))
        U, V = root_profiles(a, x), root_profiles(b, r - x)
        for ((i, j), As), ((k, l), Bs) in product(U.items(), V.items()):
            key = i + k, j + l
            z = cherries(t) - sum(key)
            cost = z * SCALE + min(mean(merge(A, B, d)) for A, B in product(As, Bs))
            if key not in out or cost < out[key]:
                out[key] = cost
    return out


def subtree_fees(t):
    a, b = t
    return {
        (i, j): x + y for i, x in enumerate(first(a)) for j, y in enumerate(first(b))
    }


def root_bound(t, u):
    values = subtree_fees(u)
    return min(values[k] + fee for k, fee in root_fees(t, size(u[0])).items())


@cache
def states(n):
    # Each entry records the least possible cost and all child transitions.
    if n == 1:
        return {(0, 0): (0, ())}
    if n == 2:
        return {(1, 0): (SCALE, ()), (1, 1): (SCALE, ())}
    out = defaultdict(list)
    for a in range(1, n // 2 + 1):
        b = n - a
        for (p, i), (x, _) in states(a).items():
            for (q, j), (y, _) in states(b).items():
                if a == b and (p, i) > (q, j):
                    continue
                for z, fee in enumerate(fees(a, b, i, j)):
                    out[p + q, i + j + z].append(
                        (x + y + fee, (a, p, i), (b, q, j), fee)
                    )
    return {key: (min(options)[0], sorted(options)) for key, options in out.items()}


@cache
def fill(n, p, k, limit):
    value, options = states(n)[p, k]
    if value > limit:
        return ()
    if n <= 2:
        return ((LEAF if n == 1 else CHERRY, value),)
    out = {}
    for cost, u, v, fee in options:
        if cost > limit:
            break
        left = fill(*u, limit - fee - states(v[0])[v[1:]][0])
        right = fill(*v, limit - fee - states(u[0])[u[1:]][0])
        for (a, x), (b, y) in product(left, right):
            total = x + y + fee
            if total > limit:
                continue
            t = (a, b) if u[0] < v[0] or a <= b else (b, a)
            if t not in out or total < out[t]:
                out[t] = total
    return tuple(out.items())


def root_screen():
    values = states(N)
    groups = {}
    for (p, k), (base, _) in values.items():
        if base <= LIMIT and (k, p) in values and values[k, p][0] <= LIMIT:
            groups[p, k] = [t for t, _ in fill(N, p, k, LIMIT)]
    print("Eligible pairs of cherry counts", sum(p <= k for p, k in groups), flush=True)
    passed = []
    count = 0
    for (p, k), left in sorted(groups.items()):
        if p > k:
            continue
        pairs = (
            combinations_with_replacement(left, 2)
            if p == k
            else product(left, groups[k, p])
        )
        for t, u in pairs:
            count += 1
            if root_bound(t, u) <= LIMIT and root_bound(u, t) <= LIMIT:
                passed.append((t, u))
    print("Shape pairs before and after root test", count, len(passed), flush=True)
    require((count, len(passed)) == (394995, 200))
    for f in (free, root_profiles, root_fees, fill, states):
        f.cache_clear()
    return passed


# Projected tree IDs 0,1,2 represent empty, singleton and original cherry.
# The unmarked tree (1,1) has a different ID from a surviving original cherry.
children = [(), (), (1, 1)]
weight = [0, 1, 2]
marked = [0, 0, 1]


@cache
def join(i, j):
    if i > j:
        return join(j, i)
    if not i:
        return j
    children.append((i, j))
    weight.append(weight[i] + weight[j])
    marked.append(marked[i] + marked[j])
    return len(children) - 1


@cache
def project(t):
    if not t:
        return 1
    if t == CHERRY:
        return 2
    return join(*map(project, t))


@lru_cache(maxsize=500)
def colors(t, r, k=0, h=0):
    """Both projected children, coefficients and a possible block violation."""
    here = weight[t] == k and r != h
    if t == 1:
        return ((r, 1 - r, (), here),)
    if t == 2:
        return ((r, 2 - r, (), here),)
    a, b = children[t]
    out = defaultdict(set)
    for x in range(max(0, r - weight[b]), min(r, weight[a]) + 1):
        d = abs(x * weight[t] - r * weight[a])
        for (i, j, A, p), (l, m, B, q) in product(
            colors(a, x, k, h), colors(b, r - x, k, h)
        ):
            out[join(i, l), join(j, m), here or p or q].add(merge(A, B, d))
    return tuple(
        (i, j, A, bad) for (i, j, bad), values in out.items() for A in retain(values)
    )


def charge(t, i, j, A):
    return (marked[t] - marked[i] - marked[j]) * SCALE + mean(A)


@lru_cache(maxsize=1024)
def choices(t, r):
    groups = defaultdict(dict)
    for i, j, A, _ in colors(t, r):
        row = groups[marked[i], marked[j]]
        cost = charge(t, i, j, A)
        if (i, j) not in row or cost < row[i, j]:
            row[i, j] = cost
    return tuple(
        (k, l, sorted((cost, i, j) for (i, j), cost in values.items()))
        for (k, l), values in groups.items()
    )


@cache
def directional(t, u):
    require(weight[t] == size(u))
    if weight[t] <= 2:
        return (weight[t] - 1) * SCALE
    a, b = u
    A, B = first(a), first(b)
    best = 1000 * SCALE
    for k, l, values in choices(t, size(a)):
        base = A[k] + B[l]
        for fee, i, j in values:
            if fee + base >= best:
                break
            x = directional(i, a)
            if fee + x + B[l] < best:
                best = min(best, fee + x + directional(j, b))
    return best


def possible(t, u, limit):
    a, b = u
    A, B = first(a), first(b)
    for k, l, values in choices(project(t), size(a)):
        base = A[k] + B[l]
        for fee, i, j in values:
            if fee + base > limit:
                break
            x = directional(i, a)
            if fee + x + B[l] <= limit and fee + x + directional(j, b) <= limit:
                return True
    return False


def projected_screen(pairs, limit):
    for _ in range(2):
        pairs.sort(key=lambda q: (q[0], size(q[1][0])))
        pairs = [(u, t) for t, u in pairs if possible(t, u, limit)]
        print("Pairs after directional test", len(pairs), flush=True)
    return pairs


@cache
def aligned(t, s):
    if size(t) <= s:
        return size(t) == s
    return all(aligned(v, s) for v in t)


@cache
def violation(t, u, s):
    if size(u) == s:
        return 1000 * SCALE
    a, b = u
    k, h = weight[t] // s, size(a) // s
    require(weight[t] == size(u) == s * k and size(a) == s * h and 0 < h < k)
    best = 1000 * SCALE
    for i, j, A, bad in colors(t, size(a), k, h):
        x, y = directional(i, a), directional(j, b)
        if bad:
            cost = x + y
        else:
            cost = min(violation(i, a, s) + y, violation(j, b, s) + x)
        best = min(best, charge(t, i, j, A) + cost)
    return best


def grids(pairs):
    values = []
    for t, u in pairs:
        if not aligned(t, 6):
            t, u = u, t
        require(aligned(t, 6) and aligned(u, 4))
        a, b = violation(project(t), u, 4), violation(project(u), t, 6)
        require(max(a, b) > LIMIT)
        require(a % (SCALE // 256) == b % (SCALE // 256) == 0)
        values.append((a // (SCALE // 256), b // (SCALE // 256)))
    print("Least costs allowing a grid failure, times 256", sorted(values))


def averages():
    vals = [min(x for (_, k), (x, _) in states(n).items() if k == 0) for n in (4, 6)]
    require(vals == [3 * SCALE, 11 * (SCALE // 2)])
    floor = 6 * vals[0] + 4 * vals[1]
    require(floor > LIMIT)
    print("Grid lower bound", floor // SCALE)


def cross_check():
    def label(t, indices):
        return tuple(label(c, indices) for c in t) if t else next(indices)

    def direct(left, right):
        rows = matrix(left, right)
        keep = [
            row for row, (a, b) in zip(rows, splits(left)[1]) if len(a) + len(b) > 2
        ]
        independent = len(rows) - len(keep)
        if not keep:
            return independent * SCALE
        values = vectors(keep)
        return independent * SCALE + sum(sum(map(abs, v)) for v in values) * (
            SCALE // len(values)
        )

    cases = matches = 0
    trees = [[], [LEAF]]
    for n in range(2, 7):
        trees.append(
            [
                (a, b)
                for k in range(1, n // 2 + 1)
                for a, b in product(trees[k], trees[n - k])
                if 2 * k < n or a <= b
            ]
        )
        for (p, k), (cost, _) in states(n).items():
            expected = {t: first(t)[k] for t in trees[n] if cherries(t) == p}
            require(cost == min(expected.values()))
            for limit in (cost, comb(n, 2) * SCALE):
                require(
                    dict(fill(n, p, k, limit))
                    == {t: x for t, x in expected.items() if x <= limit}
                )
        for t, u in product(trees[n], repeat=2):
            left = label(t, iter(range(n)))
            costs = [direct(left, label(u, iter(q))) for q in permutations(range(n))]
            optimum = min(costs)
            require(first(u)[cherries(t)] <= root_bound(t, u) <= optimum)
            require(directional(project(t), u) == optimum)
            cases += 1
            matches += len(costs)
    print("Small shape pairs and matchings cross-checked", cases, matches)
    require(cases == 51)


def main():
    answer = witness()
    require(answer == 118 and comb(N, 2) - 2 * (answer + 1) == LIMIT // SCALE)
    cross_check()
    averages()
    pairs = projected_screen(root_screen(), LIMIT)
    require(len(pairs) == 7)
    grids(pairs)
    print(json.dumps({"interval": [str(answer)] * 2}))


if __name__ == "__main__":
    main()
