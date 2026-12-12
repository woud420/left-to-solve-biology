"""The unrestricted maximum at 32 leaves. Proof and sources in README.md.

This builds on the 24-leaf calculation of woud420-19 with two root
colorings, conditioned costs, and signed bounds on a grid with two
matches per cell. Adapted code is shared under CC BY-SA 4.0.
"""

import json
from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement, product
from math import comb

N = 32
SCALE = 1 << N
LIMIT = 54 * SCALE
INF = 1000 * SCALE
LEAF = ()
CHERRY = (LEAF, LEAF)


def require(ok):
    if not ok:
        raise ArithmeticError("certificate mismatch")


@cache
def size(t):
    return 1 if not t else sum(map(size, t))


@cache
def full(t):
    return (1 << size(t)) - 1


@cache
def splits(t):
    if not t:
        return ()
    a, b = t
    h = size(a)
    return (
        splits(a)
        + tuple((i << h, j << h) for i, j in splits(b))
        + ((full(a), full(b) << h),)
    )


def witness():
    tree = LEAF
    for _ in range(5):
        tree = (tree, tree)
    matching = []
    for x in range(N):
        y = 0
        for k in reversed(range(5)):
            p = x >> (5 - k)
            y = 2 * y + (((x >> (4 - k)) ^ (p & y).bit_count()) & 1)
        matching.append(y)
    require(sorted(matching) == list(range(N)))

    def preimage(mask):
        return sum(((mask >> y) & 1) << x for x, y in enumerate(matching))

    out = []
    for k in range(5):
        sub = []
        for a, b in splits(tree):
            if (a | b).bit_count() != N >> k:
                continue
            row = []
            for i, j in splits(tree):
                c, d = preimage(i), preimage(j)
                z = (a & c).bit_count() * (b & d).bit_count() - (a & d).bit_count() * (
                    b & c
                ).bit_count()
                if (i | j).bit_count() == 2 << k:
                    row.append(z)
                else:
                    require(z == 0)
            sub.append(row)
        if len(sub) > len(sub[0]):
            sub = list(zip(*sub))
        out.append(
            max(
                sum(abs(sum(s * x for s, x in zip(signs, col))) for col in zip(*sub))
                for signs in product((1, -1), repeat=len(sub))
            )
        )
    print("Complete binary trees, matching", matching)
    print("Signed maxima", out)
    require(out == [16, 8, 8, 8, 16])
    return (comb(N, 2) - sum(out)) // 2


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


def cheaper(a, b):
    u, v = 0, 0
    for i, x in enumerate(a):
        if i == len(b):
            return True
        u += x
        v += b[i]
        if u > v:
            break
    else:
        return True
    return all(x <= y for x, y in zip(curve(a), curve(b)))


def retain(values):
    if len(values) == 1:
        return tuple(values)
    kept = []
    for b in sorted(values, key=lambda v: (sum(v), v)):
        if not any(cheaper(a, b) for a in kept):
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
    r, rr, b, bb, rb = types
    if (r, rr) > (b, bb):
        return free((b, bb, r, rr, rb))
    red, blue = totals(types)
    if red * blue == 0 or sum(types) == 1:
        return ((),)
    out = set()
    best = comb(N, 2) + 1
    for u in product(*(range(x + 1) for x in types)):
        if not any(u):
            continue
        v = tuple(a - b for a, b in zip(types, u))
        if u > v:
            continue
        r, b = totals(u)
        d = abs(r * blue - b * red)
        if d >= best:
            continue
        for A, B in product(free(u), free(v)):
            if (A and A[0] >= best) or (B and B[0] >= best):
                continue
            c = merge(A, B, d)
            out.add(c)
            best = min(best, sum(c))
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


# A state is (size, own cherries, whole opposite cherries).
LOW = {(1, 0, 0): 0, (2, 1, 0): SCALE, (2, 1, 1): SCALE}
MOVES = defaultdict(list)
BUDGET = {}
ROOT = {}


def transitions(m, levels):
    for h in range(1, m // 2 + 1):
        for a, b in product(levels[h], levels[m - h]):
            if a > b:
                continue
            for z, f in enumerate(fees(h, m - h, a[2], b[2])):
                w = m, a[1] + b[1], a[2] + b[2] + z
                yield w, a, b, z, f, LOW[a] + LOW[b] + f


def budgets():
    levels = defaultdict(list)
    for w in LOW:
        levels[w[0]].append(w)
    for m in range(3, N + 1):
        for w, _, _, _, _, value in transitions(m, levels):
            if w not in LOW:
                levels[m].append(w)
            LOW[w] = min(LOW.get(w, INF), value)
    for w in levels[N]:
        _, p, k = w
        if LOW[w] <= LIMIT and LOW.get((N, k, p), INF) <= LIMIT:
            BUDGET[w] = LIMIT
    for m in range(N, 2, -1):
        for w, a, b, z, f, value in transitions(m, levels):
            if value > BUDGET.get(w, -1):
                continue
            MOVES[w].append((a, b, z))
            for u, v in ((a, b), (b, a)):
                BUDGET[u] = max(BUDGET.get(u, -1), BUDGET[w] - f - LOW[v])
            if m == N:
                cap = LIMIT - LOW[a] - LOW[b] - z * SCALE
                for key in product(range(a[2] + 1), range(b[2] + 1), range(z + 1)):
                    ROOT[key] = max(ROOT.get(key, -1), cap)
    print("States with budgets", len(BUDGET), flush=True)


def allocations(m, i, x):
    return range(max(0, i - (m - x) // 2), min(i, x // 2) + 1)


@cache
def conditioned(a, b, i, j, z, x, y):
    """Least column fee keeping the opposite root split."""
    if x + y in (0, a + b):
        return fees(a, b, i, j)[z]
    d = abs(x * b - y * a)
    best = INF
    for l, h in product(allocations(a, i, x), allocations(b, j, y)):
        lo = max(0, z - (a - x) + 2 * (i - l), z - (b - y) + 2 * (j - h))
        hi = min(z, x - 2 * l, y - 2 * h)
        for t in range(lo, hi + 1):
            red = (x - 2 * l - t, l, y - 2 * h - t, h, t)
            blue = (
                a - x - 2 * (i - l) - z + t,
                i - l,
                b - y - 2 * (j - h) - z + t,
                j - h,
                z - t,
            )
            for P, Q in product(free(red), free(blue)):
                best = min(best, z * SCALE + mean(merge(P, Q, d)))
    return best


def refinements(w, r):
    _, p, _ = w
    cap = BUDGET[w]
    for a, b, z in MOVES[w]:
        for x in range(max(0, r - b[0]), min(a[0], r) + 1):
            y = r - x
            d = abs(x * b[0] - y * a[0])
            if d * SCALE > ROOT[0, 0, 0]:
                continue
            U, V = profiles(a, x), profiles(b, y)
            if not U or not V:
                continue
            fee = conditioned(a[0], b[0], a[2], b[2], z, x, y)
            if fee + U[0][0] + V[0][0] > cap:
                continue
            for left in U:
                c, (l, h, P) = left
                if fee + c + V[0][0] > cap:
                    break
                for right in V:
                    f, (i, j, Q) = right
                    if fee + c + f > cap:
                        break
                    pr, pb = l + i, h + j
                    budget = ROOT.get((pr, pb, p - pr - pb), -1)
                    if d * SCALE > budget:
                        continue
                    A = merge(P, Q, d)
                    if mean(A) <= budget:
                        yield (pr, pb, A), fee, a, b, x, left, right


@cache
def profiles(w, r):
    m, p, k = w
    if r == 0:
        return ((LOW[w], (0, p, ())),)
    if r == m:
        return ((LOW[w], (p, 0, ())),)
    if m == 2:
        return () if k else ((SCALE, (0, 0, ())),)
    out = {}
    for key, fee, _, _, _, left, right in refinements(w, r):
        out[key] = min(out.get(key, INF), fee + left[0] + right[0])
    return tuple(sorted((c, key) for key, c in out.items()))


def anchors():
    top = defaultdict(list)
    for w in BUDGET:
        if w[0] != N:
            continue
        _, p, k = w
        for r in range(1, N // 2 + 1):
            for (l, h, A), _, a, b, x, L, R in refinements(w, r):
                key = (p, k, a[0], r, x, a[2], b[2], l, h)
                charge = mean(A) + (p - l - h) * SCALE
                top[key].append((charge, L[0] + R[0], a, b, x, r - x, L, R))
    count = 0
    for key, options in top.items():
        p, k, s, r, x, i, j, l, h = key
        opp = k, p, r, s, x, l, h, i, j
        if key > opp or opp not in top:
            continue
        pairs = (
            combinations_with_replacement(options, 2)
            if key == opp
            else product(options, top[opp])
        )
        for U, V in pairs:
            if U[0] + V[1] <= LIMIT and V[0] + U[1] <= LIMIT:
                count += 1
                yield U, V
    print("Compatible root records", count, flush=True)


def combine(p, q):
    (a, i), (b, j) = p, q
    return ((a, b), i + (j << size(a)))


@cache
def restore(w, r, key, limit):
    if w[0] <= 2:
        require((LOW[w], key) in profiles(w, r) and LOW[w] <= limit)
        return (((LEAF if w[0] == 1 else CHERRY, (1 << r) - 1), LOW[w]),)
    out = {}
    for signature, f, a, b, x, L, R in refinements(w, r):
        if key != signature or f + L[0] + R[0] > limit:
            continue
        left = restore(a, x, L[1], limit - f - R[0])
        right = restore(b, r - x, R[1], limit - f - L[0])
        for (p, c), (q, d) in product(left, right):
            v = f + c + d
            if v > limit:
                continue
            t = combine(p, q) if a[0] < b[0] or p <= q else combine(q, p)
            out[t] = min(out.get(t, INF), v)
    return tuple(out.items())


@cache
def materialize(record, limit):
    _, _, a, b, x, y, L, R = record
    left = restore(a, x, L[1], limit - R[0])
    right = restore(b, y, R[1], limit - L[0])
    return tuple(
        combine(p, q) for (p, c), (q, d) in product(left, right) if c + d <= limit
    )


def root_pairs():
    budgets()
    out = set()
    for U, V in anchors():
        left, right = materialize(U, LIMIT - V[0]), materialize(V, LIMIT - U[0])
        for p, q in product(left, right):
            t = (p, U[0])
            u = (q, V[0])
            out.add((t, u) if t <= u else (u, t))
    print("Pairs with root colors", len(out), flush=True)
    for f in (profiles, restore, materialize, conditioned, free):
        f.cache_clear()
    MOVES.clear()
    return out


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
def project(t, mask):
    if size(t) <= 2:
        return mask.bit_count()
    a, b = t
    return join(project(a, mask & full(a)), project(b, mask >> size(a)))


@cache
def contains(t, k):
    return k > 0 and (weight[t] == k or any(contains(c, k) for c in children[t]))


@cache
def colorings(t, r):
    if t == 1:
        return {(0, 0): ((),)}
    if t == 2:
        return {(int(r == 2), int(r == 0)): ((),)}
    i, j = children[t]
    vals = defaultdict(set)
    for x in range(max(0, r - weight[j]), min(weight[i], r) + 1):
        y = r - x
        if i == j and y < x:
            continue
        d = abs(x * weight[t] - weight[i] * r)
        for ((l, h), L), ((o, s), S) in product(
            colorings(i, x).items(), colorings(j, y).items()
        ):
            U = vals[l + o, h + s]
            for a, b in product(L, S):
                U.add(merge(a, b, d))
    return {k: retain(v) for k, v in vals.items()}


@lru_cache(maxsize=30000)
def paint(t, r, i, j, ext, L, k, h):
    if r == 0:
        return ((0, t, (), contains(t, k)),)
    if r == weight[t]:
        return ((t, 0, (), contains(t, k)),)
    if t == 2:
        return ((1, 1, (), k == 2 and h != 1),)
    bad = weight[t] == k and r != h
    u, v = children[t]
    out = defaultdict(set)
    for a in range(max(0, r - weight[v]), min(weight[u], r) + 1):
        b = r - a
        if u == v and a > b:
            continue
        d = abs(a * weight[t] - weight[u] * r)
        E = merge(ext, (), d)
        if mean(E) > L:
            continue
        for (l, m), P in colorings(u, a).items():
            X, Y = i - l, j - m
            Q = colorings(v, b).get((X, Y), ())
            for A, B in product(P, Q):
                if mean(merge(E, merge(A, B, 0), 0)) > L:
                    continue
                s = paint(u, a, l, m, merge(E, B, 0), L, k, h)
                t2 = paint(v, b, X, Y, merge(E, A, 0), L, k, h)
                for (c, o, H, u1), (p, q, K, u2) in product(s, t2):
                    R = merge(H, K, d)
                    if mean(merge(ext, R, 0)) <= L:
                        out[join(c, p), join(o, q), bad or u1 or u2].add(R)
    return tuple(
        (a, b, c, z) for (a, b, z), values in out.items() for c in retain(values)
    )


def lower(t, u):
    require(weight[t] == size(u))
    return first(u)[marked[t]]


def join_cost(x, y, a, b, limit, P=0, Q=0):
    left = cost(x, a, limit - lower(y, b), P, Q)
    if left > limit:
        return INF
    return left + cost(y, b, limit - left)


@lru_cache(maxsize=200000)
def cost(t, u, limit, P=0, Q=0):
    """Minimum up to limit. With P,Q nonzero require a failed distribution."""
    if lower(t, u) > limit or size(u) == Q:
        return INF
    if weight[t] <= 2:
        require(P == Q == 0)
        return (weight[t] - 1) * SCALE
    a, b = u
    r = size(a)
    k = weight[t] * P // N
    h = r * P // N
    if Q:
        require(size(u) % Q == r % Q == 0 and 0 < h < k)
    best = INF
    for (i, j), A in colorings(t, r).items():
        z = (marked[t] - i - j) * SCALE
        bound = min(limit, best - 1) - z - first(a)[i] - first(b)[j]
        if min(map(mean, A)) > bound:
            continue
        for x, y, F, bad in paint(t, r, i, j, (), bound, k, h):
            charge = z + mean(F)
            budget = min(limit, best - 1) - charge
            if not Q or bad:
                v = join_cost(x, y, a, b, budget)
            else:
                v = min(
                    join_cost(x, y, a, b, budget, P, Q),
                    join_cost(y, x, b, a, budget, P, Q),
                )
            if v <= budget:
                best = charge + v
    return best


def possible(pair, P=0, Q=0):
    ((t, m), fee), ((u, _), _) = pair
    x, y = project(t, m), project(t, m ^ full(t))
    a, b = u
    limit = LIMIT - fee
    if join_cost(x, y, a, b, limit, P, Q) <= limit:
        return True
    return bool(Q and join_cost(y, x, b, a, limit, P, Q) <= limit)


@cache
def aligned(t, s):
    if size(t) <= s:
        return size(t) == s
    return all(aligned(v, s) for v in t)


def uniform(pair, P):
    ((t, m), _), ((u, _), _) = pair
    if not aligned(t, P):
        return False
    return all(
        ((m >> i) & ((1 << P) - 1)).bit_count() * N == P * size(u[0])
        for i in range(0, N, P)
    )


def forced(pair, P, Q):
    rev = pair[::-1]
    return (
        uniform(pair, P)
        and uniform(rev, Q)
        and (not possible(pair, P, Q) or not possible(rev, Q, P))
    )


def projected(rows):
    kept = []
    grids = 0
    for pair in rows:
        if not possible(pair) or not possible(pair[::-1]):
            continue
        if forced(pair, 4, 8) or forced(pair, 8, 4):
            grids += 1
            continue
        require(forced(pair, 8, 8))
        kept.append(pair)
    print("Full grids and double grids", grids, len(kept), flush=True)
    require((grids, len(kept)) == (10965, 720))


@cache
def attachment(top, w):
    if sum(w) == 1:
        return ((True, 0),)
    out = {}
    for x in product(*(range(a + 1) for a in w)):
        y = tuple(a - b for a, b in zip(w, x))
        if not any(x) or x > y:
            continue

        def total(v, mask):
            return sum(z for i, z in enumerate(v) if mask >> i & 1)

        values = [
            abs(total(x, i) * total(y, j) - total(x, j) * total(y, i))
            for i, j in splits(top)
        ]
        charge = mean(tuple(sorted((a for a in values if a), reverse=True)))
        flexible = not any(values) or not any(a * b for a, b in zip(x, y))
        for (p, a), (q, b) in product(attachment(top, x), attachment(top, y)):
            key = p and q and flexible
            out[key] = min(out.get(key, INF), a + b + charge)
    return tuple(out.items())


def corner(p, q):
    if not p or not q:
        return 0
    if p > q:
        return corner(q, p)
    columns = tuple((1,) + c for c in product((-1, 1), repeat=p - 1))
    signs = tuple(product((-1, 1), repeat=p))
    return min(
        max(
            sum(abs(sum(x * y for x, y in zip(s, col))) for col in matrix)
            for s in signs
        )
        for matrix in combinations_with_replacement(columns, q)
    )


def grid_bounds():
    caterpillar = (LEAF, (LEAF, CHERRY))
    balanced = (CHERRY, CHERRY)
    for t, a, b in ((caterpillar, 10, 7), (balanced, 8, 6)):
        require(
            dict(attachment(t, (2, 2, 2, 2))) == {False: a * SCALE, True: b * SCALE}
        )
    bound = min(64 - 2 * (p + q) + corner(p, q) for p, q in product(range(5), repeat=2))
    require(bound == 56)
    print("Two matches per cell, signed lower bound", bound)


def main():
    answer = witness()
    require(answer == 220 and comb(N, 2) - 2 * (answer + 1) == LIMIT // SCALE)
    grid_bounds()
    pairs = root_pairs()
    require(len(pairs) == 123269)
    projected(pairs)
    print(json.dumps({"interval": [str(answer)] * 2}))


if __name__ == "__main__":
    main()
