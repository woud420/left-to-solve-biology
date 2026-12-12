"""Conflict-graph proof through ten, plus two order-eleven cases for and-nets."""

import json
import os
import time
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, factorial, gcd, prod

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

LIMIT = 10
WIDE = 8
BITS = np.arange(1 << (LIMIT + 1), dtype=np.uint16)
POP = np.bitwise_count(BITS)
MEMBER = (BITS[None, :] >> np.arange(LIMIT + 1, dtype=np.uint16)[:, None]) & 1


def partitions(n, low=1):
    if n == 0:
        yield ()
    for i in range(low, n + 1):
        for tail in partitions(n - i, i):
            yield (i,) + tail


def class_counts(n, previous):
    """Burnside on the edges, followed by unique decomposition into components."""
    total = disconnected = 0
    for parts in partitions(n):
        counts = Counter(parts)
        denom = prod(k**m * factorial(m) for k, m in counts.items())
        orbits = sum(k // 2 for k in parts) + sum(
            gcd(x, y) for x, y in combinations(parts, 2)
        )
        total += (factorial(n) // denom) << orbits
        if len(parts) > 1:
            disconnected += prod(
                comb(previous[k] + m - 1, m) for k, m in counts.items()
            )
    all_graphs, rem = divmod(total, factorial(n))
    assert not rem
    return all_graphs, all_graphs - disconnected


def extensions(parent):
    """Generate every way to add a vertex of minimum degree."""
    n = len(parent)
    degree = POP[parent]
    minimum = degree.min(axis=0)
    required = np.sum(
        (degree == minimum) * (2 ** np.arange(n))[:, None], axis=0, dtype=np.uint16
    )
    for k in range(int(minimum.max()) + 2):
        subsets = BITS[: 1 << n][POP[: 1 << n] == k]
        selected = minimum >= k - 1
        base = parent[:, selected]
        req = np.where(minimum[selected] == k - 1, required[selected], 0).astype(
            np.uint16
        )
        step = max(1, 65536 // len(subsets))
        for j in range(0, len(req), step):
            needed = req[None, j : j + step]
            s, ix = np.nonzero((subsets[:, None] & needed) == needed)
            if len(s):
                new = subsets[s]
                old = base[:, j + ix] + (MEMBER[:n, new] << n)
                yield np.ascontiguousarray(np.vstack([old, new]))


def signature(g, color):
    """Degree or previous color, followed by neighbor-color multiplicities."""
    h = color.astype(np.uint64) << 36
    weights = np.uint64(11) ** color.astype(np.uint64)
    for j in range(len(g)):
        h += ((g >> j) & 1) * weights[j]
    return h


def refine(g, h):
    rank = sum((h[j] < h).astype(np.uint8) for j in range(len(g)))
    return signature(g, rank)


def encode(g, h, old=None):
    """Return a relabelled lower triangle. Split unresolved color classes as needed."""
    n, m = g.shape
    code = np.zeros(m, np.uint64)
    p = np.argsort(h, axis=0, kind="stable").astype(np.uint16)
    perm = np.take_along_axis(g, p, axis=0)
    colors = np.take_along_axis(h, p, axis=0)
    for i in range(n):
        for j in range(i):
            code = 2 * code + ((perm[i] >> p[j]) & 1)

    equal = colors[1:] == colors[:-1]
    closed = perm | (np.uint16(1) << p)
    twin = (perm[1:] == perm[:-1]) | (closed[1:] == closed[:-1])
    bad = equal & ~twin
    left = np.flatnonzero(bad.any(axis=0))
    if not left.size:
        return code
    g, h = g[:, left], h[:, left]
    splits = (~equal[:, left]).sum(axis=0)
    if old is None:
        code[left] = encode(g, refine(g, h), splits)
        return code
    progress = splits != old[left]
    if progress.any():
        a, b = g[:, progress], h[:, progress]
        code[left[progress]] = encode(a, refine(a, b), splits[progress])
    if not progress.all():
        stable = ~progress
        x = left[stable]
        choice = colors[bad[:, x].argmax(axis=0), x]
        a, b = g[:, stable], h[:, stable]
        vertex, graph = np.nonzero(b == choice)
        individualized = 2 * b[:, graph]
        individualized[vertex, np.arange(len(vertex))] += 1
        best = np.full(len(x), 2**63, np.uint64)
        for j in range(0, len(vertex), 65536):
            ix = graph[j : j + 65536]
            cells = a[:, ix]
            values = encode(
                cells,
                refine(cells, individualized[:, j : j + 65536]),
                splits[stable][ix],
            )
            np.minimum.at(best, ix, values)
        assert (best < 1 << 45).all()
        code[x] = best
    return code


def canonical(parent):
    out = []
    for g in extensions(parent):
        h = signature(g, POP[g])
        keep = h[-1] == h.min(axis=0)
        if keep.any():
            a, b = g[:, keep], h[:, keep]
            out.append(encode(a, refine(a, b)))
    return np.unique(np.concatenate(out))


def unpack(n, labels):
    bit = n * (n - 1) // 2
    g = np.zeros((n, len(labels)), np.uint16)
    for i in range(n):
        for j in range(i):
            bit -= 1
            edge = ((labels >> bit) & 1).astype(np.uint16)
            g[i] |= edge << j
            g[j] |= edge << i
    return g


def bits(mask):
    while mask:
        least = mask & -mask
        yield least.bit_length() - 1
        mask ^= least


def five():
    for backwards in product(range(2), repeat=5):
        edges = [1 << ((i + 1) % 5) | backwards[i] << ((i - 1) % 5) for i in range(5)]
        # Against the cyclic distance-two direction a chord closes a triangle.
        for chords in range(32):
            e = [
                row | (((chords >> i) & 1) << ((i + 2) % 5))
                for i, row in enumerate(edges)
            ]
            if any(
                e[k] >> i & 1 for i in range(5) for j in bits(e[i]) for k in bits(e[j])
            ):
                continue
            rotation = e
            for _ in range(4):
                rotation = [
                    (a >> 1) | ((a & 1) << 4) for a in rotation[1:] + rotation[:1]
                ]
                if rotation < e:
                    break
            else:
                yield e


def six():
    for e in five():
        for out in range(32):
            ban = 0
            for i in bits(out):
                ban |= e[i]
            for incoming in range(32):
                if incoming & ban:
                    continue
                yield [t | (((incoming >> i) & 1) << 5) for i, t in enumerate(e)] + [
                    out
                ]


def templates(n):
    # Every unlabelled digraph has a copy with sorted outdegrees.
    vertices = range(n)
    choices = [[t for t in range(1 << n) if not t & (1 << i)] for i in vertices]
    actions = []
    for p in permutations(vertices):
        renumber = [
            sum(1 << k for k in vertices if row & (1 << p[k])) for row in range(1 << n)
        ]
        actions.append((p, renumber))
    seen = set()
    for e in product(*choices):
        if any(e[i].bit_count() > e[i + 1].bit_count() for i in range(n - 1)):
            continue
        if e in seen:
            continue
        if any(e[k] >> i & 1 for i in vertices for j in bits(e[i]) for k in bits(e[j])):
            continue
        for p, rename in actions:
            seen.add(tuple(rename[e[h]] for h in p))
        yield e


def arcs(e):
    n = len(e)
    forward = [0] * (1 << n)
    for s in range(1, 1 << n):
        forward[s] = forward[s & (s - 1)] | e[(s & -s).bit_length() - 1]
    return forward


def has_odd(e, a, arcs_table):
    for start in bits(a):
        v = 1 << start
        for length in range(1, len(e) + 1):
            v = arcs_table[v] & a
            if length % 2 and (v >> start) & 1:
                return True
    return False


def directions(a, b, forward):
    pos, neg = b & ~a, a & ~b
    while True:
        x = pos | (a & forward[neg])
        y = neg | (a & forward[pos])
        if x == pos and y == neg:
            return x, y
        pos, neg = x, y


def selector(e):
    n = len(e)
    reach = arcs(e)
    active = [a for a in range(1 << n) if not has_odd(e, a, reach)]
    options = {a: [k for k in range(a + 1) if k == a & ~reach[k]] for a in active}
    order = sorted(active, key=lambda a: len(options[a]))
    rules = {(a, b): directions(a, b, reach) for a in active for b in active}
    pick = {}

    def search(i):
        if i == len(order):
            return True
        a = order[i]
        for k in options[a]:
            for b, h in pick.items():
                u, v = rules[a, b]
                w, t = rules[b, a]
                if (h & ~k & ~(u & t)) | (k & ~h & ~(v & w)):
                    break
            else:
                pick[a] = k
                if search(i + 1):
                    return True
                del pick[a]
        return False

    if not search(0):
        raise ArithmeticError("no selector")

    # Check every ordered pair using signed reachability from scratch.
    for a in active:
        if pick[a] != a & ~reach[pick[a]]:
            raise ArithmeticError("wrong kernel")
        for b in active:
            plus, minus = b & ~a, a & ~b
            for _ in range(2 * n):
                old = plus, minus
                for i in bits(old[0]):
                    minus |= a & e[i]
                for i in bits(old[1]):
                    plus |= a & e[i]
                if old == (plus, minus):
                    break
            if (pick[b] & ~pick[a] & ~plus) | (pick[a] & ~pick[b] & ~minus):
                raise ArithmeticError("selector trace failed")
    return len(active) ** 2


def verify_selectors():
    for n in range(1, 6):
        gs = pairs = 0
        for e in templates(n):
            gs += 1
            pairs += selector(e)
        print("selector", n, gs, pairs, flush=True)

    pairs = 0
    for i, e in enumerate(six(), 1):
        pairs += selector(e)
    print("selector", 6, i, pairs, flush=True)


def ruet_upper_bound():
    """Definition-level check of the twelve-vertex double expansion."""
    n = 12
    positive = [0] * n
    negative = [0] * n
    for i in range(4):
        first, second = 4 + 2 * i, 5 + 2 * i
        positive[first] = (1 << i) | (1 << second)
        positive[second] = 1 << i
        negative[(i + 1) % 4] |= 1 << first
        negative[(i + 2) % 4] |= (1 << i) | (1 << second)

    values = []
    for x in range(1 << n):
        value = sum(
            1 << i
            for i, (p, q) in enumerate(zip(positive, negative))
            if x & p == p and x & q == 0
        )
        if value == x:
            raise ArithmeticError(f"the upper-bound net has a fixed point at {x}")
        values.append(value)

    for x, fx in enumerate(values):
        adjacency = [[] for _ in range(n)]
        for source in range(n):
            difference = fx ^ values[x ^ (1 << source)]
            for target in bits(difference):
                flips_sign = ((fx >> target) ^ (x >> source)) & 1
                adjacency[source].append((target, flips_sign))
        for start in range(n):
            # Reachability on two copies of the local digraph tracks parity.
            seen = 1 << (2 * start)
            stack = [(start, 0)]
            while stack:
                node, parity = stack.pop()
                for target, flips_sign in adjacency[node]:
                    next_parity = parity ^ flips_sign
                    if target == start and next_parity:
                        raise ArithmeticError(f"negative local cycle at state {x}")
                    flag = 1 << (2 * target + next_parity)
                    if not seen & flag:
                        seen |= flag
                        stack.append((target, next_parity))
    return n


def finish(N, D, A, stats, elements, flags, V):
    n = len(N)
    threshold = WIDE if n == 11 else 6
    seq = range(n)
    parents = [0] * n
    uppers = [0] * n
    covers = [0] * n
    chosen = [i for i in seq if A[i]]

    remaining = [0] * (len(chosen) + 1)
    for j in range(len(chosen) - 1, -1, -1):
        remaining[j] = remaining[j + 1] | A[chosen[j]]

    def assignments(j, sources):
        nonlocal sources_actual, primitive
        if (remaining[j] | sources).bit_count() < threshold:
            return
        if j == len(chosen):
            if sources.bit_count() < threshold:
                return
            stats[2] += 1
            out = [0] * n
            incoming = [0] * n
            for i in seq:
                if not N[i] & ~D[i]:
                    return
                if not parents[i] and (N[i] & ~D[i]).bit_count() < 2:
                    return
                for k in elements[D[i]]:
                    low = N[i] & parents[k]
                    if low & ~D[i]:
                        return
                    if not low:
                        out[i] |= flags[k]
                        incoming[k] |= flags[i]
            for i in seq:
                uppers[i] = covers[i] = 0
            for i in chosen:
                prev = parents[i]
                for p in elements[parents[i]]:
                    prev &= ~parents[p]
                    uppers[p] |= flags[i]
                for p in elements[prev]:
                    covers[p] |= flags[i]
            prim = [0] * n
            for i in seq:
                available = N[i]
                for p in elements[parents[i]]:
                    available &= ~N[p]
                for k in elements[available]:
                    if not N[i] & parents[k]:
                        prim[i] |= flags[k]
                if not uppers[i] and not prim[i]:
                    return
            primitive = prim
            sources_actual = sources
            raw(out, incoming)
            return
        x = chosen[j]
        allowed = A[x]
        sub = allowed
        while True:
            for i in chosen[:j]:
                if (sub & flags[i] and parents[i] & ~sub) or (
                    parents[i] & flags[x] and sub & ~parents[i]
                ):
                    break
            else:
                parents[x] = sub
                assignments(j + 1, sources | sub)
            if not sub:
                break
            sub = (sub - 1) & allowed
        parents[x] = 0

    # Giving each row all remaining side literals can only hide cycles.
    guards = [N[i] & ~D[i] for i in seq]

    def local(start, x, used, pos, neg, parity, out):
        for y in elements[(out[x] | covers[x]) & ~(used | (flags[start] - 1))]:
            p = pos | (parents[y] & ~flags[x])
            q = neg | (guards[y] & ~flags[x])
            if p & q:
                continue
            odd = parity ^ bool(out[x] & flags[y])
            if y == start:
                if odd:
                    return True
            elif local(start, y, used | flags[y], p, q, odd, out):
                return True
        return False

    def raw(out, inc):
        stats[3] += 1
        for x in seq:
            if inc[x] & D[x]:
                return
            if local(x, x, 0, 0, 0, False, out):
                return
        for x in seq:
            s = parents[x] | flags[x]
            if not sources_actual & ~s:
                return
            # A(v) cannot counter all attacks.
            possible = N[x]
            for i in elements[N[x]]:
                if inc[i] & s or any(inc[p] & s for p in elements[parents[i]]):
                    possible ^= flags[i]
            if not possible:
                return

        def arc(i, j):
            if flags[i] & D[j]:
                return
            out[i] |= flags[j]
            inc[j] |= flags[i]
            raw(out, inc)
            out[i] ^= flags[j]
            inc[j] ^= flags[i]

        for i in seq:
            for j in elements[primitive[i] & ~(out[i] | inc[i])]:
                arc(i, j)
                arc(j, i)
                return
        for x in seq:
            if not out[x]:
                for j in elements[N[x]]:
                    arc(x, j)
                return
            if (not parents[x] or not uppers[x]) and (
                parents[x] | inc[x]
            ).bit_count() < 2:
                for j in elements[guards[x] & ~inc[x]]:
                    arc(j, x)
                return
        original = guards.copy()
        # A tentative arc that forces a negative cycle even with all
        # permitted guards cannot be a side condition in any completion.
        while True:
            changed = False
            for y in seq:
                for z in elements[guards[y] & ~inc[y]]:
                    out[z] |= flags[y]
                    if any(local(i, i, 0, 0, 0, False, out) for i in seq):
                        guards[y] ^= flags[z]
                        changed = True
                    out[z] ^= flags[y]
            if not changed:
                raise Survivor(N, D, parents, out)
            if any(local(i, i, 0, 0, 0, False, out) for i in seq):
                guards[:] = original
                return

    primitive = None
    sources_actual = 0
    assignments(0, 0)


def screen(N, stats, elements, flags, V):
    n = len(N)
    threshold = WIDE if n == 11 else 6
    seq = range(n)
    poss = [0] * n
    potential = []
    sources = 0
    for i in seq:
        if N[i].bit_count() < 2:
            return
        for p in elements[V & ~(N[i] | flags[i])]:
            if not (N[p] & ~N[i]) and (p < i or N[p] != N[i]):
                poss[i] |= flags[p]
        if poss[i]:
            potential.append(i)
            sources |= poss[i]
    if sources.bit_count() < threshold or len(potential) < 2:
        return

    maximal = []

    def collect(s, p, e):
        if not p:
            if not e:
                maximal.append(s)
            return
        i = elements[p | e][0]
        for j in elements[p & (N[i] | flags[i])]:
            keep = ~(N[j] | flags[j])
            collect(s | flags[j], p & keep, e & keep)
            p ^= flags[j]
            e |= flags[j]

    collect(0, V, 0)
    m = len(maximal)
    if m < (V ^ sources).bit_count():
        return
    groups = [
        (s, elements[V ^ s]) for s in sorted(maximal, key=int.bit_count, reverse=True)
    ]
    stats[4] += 1

    def odd(first, i, used, blocked, D, H):
        if used & blocked:
            return False
        if D[i] & flags[first] and used.bit_count() & 1:
            return True
        for y in elements[D[i] & ~(used | (flags[first] - 1) | blocked)]:
            if odd(first, y, used | flags[y], blocked | H[y], D, H):
                return True
        return False

    # D[i] records forced directions on conflicts, before choosing positive arcs.
    def search(D):
        stats[0] += 1
        while True:
            I = [0] * n
            for v in seq:
                for y in elements[D[v]]:
                    I[y] |= flags[v]
            A = poss.copy()
            sources = count = 0
            # A guard needs a possible ancestor with an uncommitted conflict.
            H = [0] * n
            for x in potential:
                z = A[x]
                for p in elements[z]:
                    if N[p] & D[x] or D[p] & I[x]:
                        z ^= flags[p]
                    else:
                        H[x] |= N[p]
                if z:
                    sources |= z
                    count += 1
                    H[x] &= ~(D[x] | I[x])
                A[x] = z
            if count < 2 or sources.bit_count() < threshold:
                return
            sinks = V ^ sources
            if sinks.bit_count() > m:
                return
            changed = False
            forbid = I.copy()
            for x in seq:
                d = D[x]
                if d & (I[x]) or d == N[x]:
                    return
                if (not A[x] or flags[x] & sinks) and (
                    A[x] | (N[x] & ~d)
                ).bit_count() < 2:
                    return
                reach = 0
                for y in elements[d]:
                    reach |= D[y]
                if reach & I[x]:
                    return
                for y in elements[reach & N[x] & ~d]:
                    forbid[y] |= flags[x]
                    if not A[x] & N[y] and not A[y] & N[x]:
                        D[x] |= flags[y]
                        changed = True
            if not changed:
                break
        used = repeated = 0
        where = [0] * n
        best = n + 1
        for s, options in groups:
            choices = forced = 0
            for x in options:
                if forbid[x] & s:
                    continue
                if (not A[x] or flags[x] & sinks) and (
                    (A[x] & s) | (N[x] & ~(D[x] | s))
                ).bit_count() < 2:
                    continue
                choices |= flags[x]
                if not s & N[x] & ~D[x]:
                    forced |= flags[x]
            if not choices:
                return
            unq = 0 if forced & (forced - 1) else (forced or choices)
            repeated |= used & unq
            used |= unq
            for i in elements[unq & sinks]:
                where[i] = s
            if not forced and choices.bit_count() < best:
                best = choices.bit_count()
                target = s
                cand = choices
        if sinks & ~used:
            return
        for x in elements[sinks & ~repeated]:
            if where[x] & N[x] & ~D[x]:
                target = where[x]
                cand = flags[x]
                best = 1
                break
        for x in seq:
            if I[x] and D[x] and odd(x, x, flags[x], H[x], D, H):
                return
        if best > n:
            stats[1] += 1
            finish(N, D, A, stats, elements, flags, V)
            return
        for x in elements[cand]:
            d = D.copy()
            d[x] |= target & N[x]
            search(d)

    search([0] * n)


class Survivor(ArithmeticError):
    pass


def parameters(n):
    return (
        [[i for i in range(n) if v >> i & 1] for v in range(1 << n)],
        [1 << i for i in range(n)],
        (1 << n) - 1,
    )


def control():
    # Conflict graph of the upper-bound example with the four triples ordered by layer.
    N = [3140, 2440, 785, 1570, 3140, 2440, 785, 1570, 3686, 3532, 2969, 1843]
    try:
        screen(N, [0] * 5, *parameters(12))
    except Survivor:
        return
    raise ArithmeticError("positive control unexpectedly excluded")


def viable(g, send=6, mindeg=2):
    n = len(g)
    good = (POP[g] >= mindeg).all(axis=0)
    count = np.zeros(g.shape[1], np.uint8)
    for i in range(n):
        take = np.zeros(g.shape[1], bool)
        for j in range(n):
            if j == i:
                continue
            mask = (g[i] & ~g[j]) == 0
            if i > j:
                mask &= g[i] != g[j]
            take |= mask
        count += take
    return g[:, good & (count >= send)]


def deleted(g):
    degree = POP[g]
    weights = np.uint64(1) << (degree.astype(np.uint64) * 4)
    code = np.zeros_like(weights)
    for j in range(len(g)):
        code += ((g >> j) & 1) * weights[j]
    select = ((degree > degree[-1]) | (code <= code[-1])).all(axis=0)
    return g[:, select]


def wide_search(graphs):
    counts = [0] * 5
    params = parameters(11)
    parents = []
    for block in range(0, graphs.shape[1], 32768):
        parents.append(viable(graphs[:, block : block + 32768], WIDE - 1, 1))
    parents = np.concatenate(parents, axis=1)
    print("selected parents", parents.shape[1], flush=True)
    for ext in extensions(parents):
        if POP[ext[-1, 0]] < 2:
            continue
        for N in deleted(viable(ext, WIDE)).T.tolist():
            screen(N, counts, *params)
    return counts


def main():
    if not __debug__:
        raise ArithmeticError("run with assertions enabled")
    verify_selectors()
    upper = ruet_upper_bound()
    control()
    start = time.monotonic()
    component = {}
    graphs = np.zeros((1, 1), np.uint16)
    print("n graphs screened branches covers orders arc_searches seconds", flush=True)
    for n in range(1, LIMIT + 1):
        if n > 1:
            labels = canonical(graphs)
            graphs = unpack(n, labels)
        expected, component[n] = class_counts(n, component)
        if expected != graphs.shape[1]:
            raise ArithmeticError("unexpected count of conflict graphs")
        counts = [0] * 5
        params = parameters(n)
        for block in range(0, graphs.shape[1], 16384):
            for N in viable(graphs[:, block : block + 16384]).T.tolist():
                screen(N, counts, *params)
        print(
            n,
            graphs.shape[1],
            counts[4],
            *counts[:4],
            round(time.monotonic() - start, 2),
            flush=True,
        )
    counts = wide_search(graphs)
    print(
        "wide",
        WIDE,
        counts[4],
        *counts[:4],
        round(time.monotonic() - start, 2),
        flush=True,
    )
    print(json.dumps({"interval": [str(LIMIT + 1), str(upper)]}))


if __name__ == "__main__":
    main()
