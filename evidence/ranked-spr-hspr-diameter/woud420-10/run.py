"""Integer certificate for a caterpillar source on 2^20 leaves."""

import json
import sys
from array import array
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb


def fill(size, value=0):
    return array("i", [value]) * size


def validate(p, n):
    assert len(p) == 2 * n - 1 and p[1] == 0
    counts = bytearray(n)
    for x in range(1 - n, n):
        if x == 1:
            continue
        v = p[x]
        assert 0 < v < n and (x <= 0 or v < x)
        counts[v] += 1
    assert all(counts[v] == 2 for v in range(1, n))


def score(p, z, n):
    return sum(z[x] < z[p[x]] for x in range(1 - n, n) if x != 1)


def build(m, w):
    n = sum(comb(m, j) for j in range(w + 1))
    # Each depth row lists its vertices in global preorder.
    rows = [array("i") for _ in range(m)]
    above = array("i")

    def visit(depth, left, parent):
        if depth >= m or left >= w:
            return
        v = len(above)
        above.append(parent)
        rows[depth].append(v)
        visit(depth + 1, left + 1, v)
        visit(depth + 1, left, v)

    visit(0, 0, -1)
    assert len(above) == n - 1
    idx = fill(n - 1)
    r = 1
    for row in rows:
        for v in reversed(row):
            idx[v] = r
            r += 1
    p = fill(2 * n - 1)
    q = fill(2 * n - 1)
    used = bytearray(n)
    for v in range(1, n - 1):
        i = idx[v]
        p[i] = i - 1
        q[i] = idx[above[v]]
        used[q[i]] += 1
    # Reverse preorder slots, with repetitions.
    source = array("i", (v for v in reversed(idx) for _ in range(1 + (v == n - 1))))
    target = array("i", (v for v in reversed(idx) for _ in range(2 - used[v])))
    assert len(source) == len(target) == n
    z = fill(2 * n - 1, -1)
    pos = 2 * n - 2
    j = 0
    for v in reversed(idx):
        z[v] = pos
        pos -= 1
        for _ in range(1 + (v == n - 1)):
            assert source[j] == v
            p[-j] = v
            q[-j] = target[(j + w + 1) % n]
            z[-j] = pos
            pos -= 1
            j += 1
    assert j == n and pos == -1
    seen = bytearray(len(z))
    for rank in z:
        assert 0 <= rank < len(z) and not seen[rank]
        seen[rank] = 1
    validate(p, n)
    validate(q, n)
    assert all(p[x] == x - 1 for x in range(2, n))
    return n, p, q, z


def start(n, p, q):
    # Keep two live child identifiers per parent on each side.
    A = fill(2 * n, n)
    B = fill(2 * n, n)
    for x in range(0, -n, -1):
        i, j = 2 * p[x], 2 * q[x]
        A[i + (A[i] != n)] = x
        B[j + (B[j] != n)] = x
    return A, B, p[:]


def stage(n, p, q, z, state, highest, lowest, seed):
    A, B, cur = state
    path = array("i")

    def add(L, t, x):
        slot = 2 * t + (L[2 * t] != n)
        assert L[slot] == n
        L[slot] = x

    def remove(L, t, x):
        slot = 2 * t
        if L[slot] == x:
            L[slot] = L[slot + 1]
        else:
            assert L[slot + 1] == x
        L[slot + 1] = n

    for v in range(highest, lowest - 1, -1):
        a, b = A[2 * v], A[2 * v + 1]
        c, d = B[2 * v], B[2 * v + 1]
        assert n not in (a, b, c, d)
        left = [x for x in (a, b) if q[x] != v]
        right = [x for x in (c, d) if cur[x] != v]
        assert len(left) == len(right)
        local = (z[v] < z[p[v]]) - (z[v] < z[q[v]])
        for x in left + right:
            local += z[q[x]] < z[cur[x]]
            if cur[x] != v:
                remove(A, cur[x], x)
            if q[x] != v:
                remove(B, q[x], x)
        choices = []
        for P in permutations(left):
            for Q in permutations(right):
                h = p[v]
                cost = len(P)
                for x, y in zip(P, Q):
                    cost += z[q[x]] < z[h]
                    h = cur[y]
                cost += z[q[v]] < z[h]
                if cost == local:
                    choices.append((P, Q))
        if not choices:
            return v
        seed = (1664525 * seed + 1013904223) % (1 << 32)
        P, Q = choices[(seed >> 16) % len(choices)]
        for x, y in zip(P, Q):
            cur[x], cur[v], cur[y] = cur[v], cur[y], v
            path.extend((v, x, y))
            add(A, cur[x], x)
            add(B, q[x], x)
        add(A, cur[v], v)
        add(B, q[v], v)
    return path


def replay(n, p, q, z, path):
    u = p[:]
    assert len(path) % 3 == 0
    for t in range(0, len(path), 3):
        v, x, y = path[t : t + 3]
        assert 1 < v < n
        assert (1 - n <= x <= 0 or v < x < n) and (1 - n <= y <= 0 or v < y < n)
        h, k = u[v], u[y]
        assert u[x] == v and h < v and k < v
        before = (z[x] < z[v]) + (z[v] < z[h]) + (z[y] < z[k])
        u[x], u[v], u[y] = h, k, v
        after = (z[x] < z[h]) + (z[v] < z[k]) + (z[y] < z[v])
        assert before - after == 1
    assert u == q


def swap(p, pair):
    a, b = pair
    w = list(p)
    w[a], w[b] = w[b], w[a]
    return tuple(w)


def verify_schedule(h, word, roots, levels):
    identity = tuple(range(h))
    trans = {swap(identity, e): e for e in combinations(range(h), 2)}

    def marks(w, U):
        P = {identity}
        edges, marked = set(), set()
        for i, e in enumerate(w):
            P |= {swap(p, e) for p in P}
            for p in P:
                if p in trans and trans[p] not in edges and U.intersection(trans[p]):
                    edges.add(trans[p])
                    marked.add(i)
        return edges, marked

    R, _ = marks(word, roots)
    Q = roots | {v for e in R for v in e}

    def verify(w, U, j):
        edges, marked = marks(w, U)
        assert all(Q.issuperset(e) for e in edges)
        rev, back = marks(w[::-1], U)
        assert rev == edges
        marked.update(len(w) - 1 - i for i in back)
        assert len(marked) <= len(Q) * (len(Q) - 1)
        if not j or not w:
            return [w]
        leaves = []
        a = 0
        for b in sorted(marked) + [len(w)]:
            if b > a:
                child = w[a:b]
                links, _ = marks(child, U)
                new = U | {v for e in links for v in e}
                leaves.extend(verify(child, new, j - 1))
            a = b + 1
        for leaf in leaves:
            for u in U:
                hit = {u}
                for _ in range(1 << j):
                    new = {v for e in leaf if hit.intersection(e) for v in e}
                    if new <= hit:
                        break
                    hit |= new
                assert all(tuple(sorted((u, v))) in edges for v in hit - {u})
        return leaves

    verify(word, roots, levels)


def check_roots():
    count = 0
    for h, length in [(3, 7), (4, 5)]:
        pairs = tuple(combinations(range(h), 2))
        for word in product(pairs, repeat=length):
            verify_schedule(h, word, {0}, 2)
            count += 1
    seed = 17
    for h in (4, 5, 6):
        pairs = tuple(combinations(range(h), 2))
        for _ in range(80):
            word = []
            for _ in range(65):
                seed = (1664525 * seed + 1013904223) % (1 << 32)
                word.append(pairs[(seed >> 16) % len(pairs)])
            verify_schedule(h, word, {0, 1}, 3)
            count += 1
    print("Rooted schedule checks", count)


def report(n, p, q, z, path):
    # Canonical little-endian signed 32-bit arrays, in the order p,q,z,path.
    digest = sha256()
    for values in (p, q, z, path):
        assert values.itemsize == 4
        block = values[:]
        if sys.byteorder == "big":
            block.byteswap()
        digest.update(block)
    print("Witness SHA256", digest.hexdigest())
    if "--witness" in sys.argv:
        for x in range(1 - n, n):
            print("vertex", x, p[x], q[x], z[x])
        for i in range(0, len(path), 3):
            print("move", *path[i : i + 3])


def shapes(size):
    if size == 1:
        yield (-1,)
        return
    for p in shapes(size - 1):
        yield (-1, 0, *(v + 1 for v in p[1:]))
    for n in range(1, size - 1):
        for p in shapes(n):
            for q in shapes(size - 1 - n):
                yield (-1, 0, *(v + 1 for v in p[1:]), 0, *(v + n + 1 for v in q[1:]))


def check_weights():
    count = 0
    for n in range(1, 8):
        powers = [(1, 0)]
        for _ in range(3 * n):
            x, y = powers[-1]
            powers.append((y, x - y))
        for parents in shapes(n):
            degree = [parents.count(i) for i in range(n)]
            for order in permutations(range(n)):
                pos = [0] * n
                for j, v in enumerate(order):
                    pos[v] = j
                height = [0] * n
                running = 0
                for v in range(1, n):
                    forward = pos[parents[v]] < pos[v]
                    height[v] = height[parents[v]] + forward
                    running += not forward
                # 1 minus the weight sum, in the basis (1,1/phi)
                u, w = 1, 0
                for v in order:
                    if degree[v] == 0:
                        e = running + height[v]
                        assert e >= 0
                        x, y = powers[e]
                        u -= x
                        w -= y
                    running += degree[v] - 1
                # Twice the difference is (2u-w)+w*sqrt(5).
                s = 2 * u - w
                if s >= 0:
                    assert w >= 0 or s * s >= 5 * w * w
                else:
                    assert w > 0 and 5 * w * w >= s * s
                count += 1
    print("Ordered-tree weights checked", count)


def capacity(m, w):
    return sum(comb(m, i) for i in range(w + 1))


def check_hybrid(M):
    q = next(j - 1 for j in range(2, M + 1) if capacity(M, j - 2) > comb(M, j))
    m, w = M + 1, q + 1
    t = m + w
    n = capacity(m, w - 1) + capacity(m - 1, w - 1)
    assert n > max(capacity(s, t - s) for s in range(1, t))
    levels = [[] for _ in range(m)]
    parent = []

    def subtree(level, left, up):
        if level >= m or left == w - 1:
            return
        u = len(parent)
        parent.append(up)
        levels[level].append(u)
        subtree(level + 1, left + 1, u)
        subtree(level + 1, left, u)

    subtree(0, 0, None)
    root = len(parent)
    parent[0] = root
    parent.append(None)
    levels[0].append(root)
    subtree(1, 0, root)
    assert len(parent) == n - 1
    numbering = [x for row in levels for x in reversed(row)]
    assert numbering[0] == root
    idx = {x: i + 1 for i, x in enumerate(numbering)}
    used = [0] * n
    pos = [0] * n
    target = [0] * n
    for i, x in enumerate(numbering, 1):
        pos[i] = x
        if i > 1:
            target[i] = idx[parent[x]]
            assert target[i] < i
            used[target[i]] += 1
    P = []
    Q = []
    for x in reversed(range(n - 1)):
        i = idx[x]
        P.extend([i] * (1 + (i == n - 1)))
        Q.extend([i] * (2 - used[i]))
    assert len(P) == len(Q) == n
    loss = sum(pos[i] > pos[i - 1] for i in range(2, n))
    loss += sum(pos[i] < pos[target[i]] for i in range(2, n))
    loss += sum(pos[P[j]] <= pos[Q[(j + w) % n]] for j in range(n))
    assert loss <= t
    print("Two subtrees", n, "leaves, deficit", loss)


def longest(m, w, b):
    """Longest accepted path for the given level, pressure and edge bounds."""

    @lru_cache(None)
    def visit(F, B, c, r):
        best = 0 if not F and not B and c == b and r else None
        f = 1 + b + len(F) - len(B) - r
        if not 1 <= f <= w:
            return best
        for level in range(1, m + 1):
            parents = set()
            if not r:
                parents.add((F, c, 1))
            if c < b:
                parents.add((F, c + 1, r))
            for i, old in enumerate(F):
                if old < level:
                    parents.add((F[:i] + F[i + 1 :], c, r))

            eligible = [i for i, z in enumerate(B) if z >= level]
            for x in range(3):
                for indices in combinations(eligible, x):
                    bag = tuple(v for i, v in enumerate(B) if i not in indices)
                    for G, nc, nr in parents:
                        D = tuple(sorted((*bag, level))) if nc > c else bag
                        for y in range(1 if level == m else 3 - x):
                            if f + x + y - 1 > w:
                                continue
                            H = tuple(sorted(G + (level,) * y))
                            tail = visit(H, D, nc, nr)
                            if tail is not None and (best is None or tail + 1 > best):
                                best = tail + 1
        return best

    result = visit((), (), 0, 0)
    visit.cache_clear()
    return result


def exact_capacity(t):
    return 1 + max(
        n
        for m in range(1, t)
        for b in range(t - m)
        if (n := longest(m, t - m, b)) is not None
    )


def exhaustive(n):
    """Enumerate all reverse-index parent maps and rotated internal orders."""
    N = n - 1
    target = [0] * n
    slots = [2] * n

    def maps(i):
        if i == n:
            yield tuple(target), tuple(v for v in range(1, n) for _ in range(slots[v]))
            return
        for parent in range(1, i):
            if slots[parent]:
                target[i] = parent
                slots[parent] -= 1
                yield from maps(i + 1)
                slots[parent] += 1

    best, count = 2 * n, 0
    source_positions = (0, *range(N))
    for parent, leaves in maps(2):
        for rest in permutations(range(1, N)):
            pos = [0] * n
            for j, v in enumerate(rest, 1):
                pos[v] = j
            targets = sorted(pos[v] for v in leaves)
            hits = 0
            for z in source_positions:
                if targets[hits] < z:
                    hits += 1
            loss = n - hits
            for v in range(2, n):
                loss += (pos[v - 1] < pos[v]) + (pos[v] < pos[parent[v]])
            best = min(best, loss)
            count += 1
    return best, count


def check_capacity():
    values = {t: exact_capacity(t) for t in range(2, 11)}
    assert list(values.values()) == [2, 3, 5, 8, 12, 19, 30, 46, 72]
    total = 0
    for n in range(2, 9):
        deficit, count = exhaustive(n)
        assert deficit == min(t for t in values if values[t] >= n)
        total += count
    print("Exact capacities", list(values.values()), "map and order checks", total)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertion checks.")
    check_roots()
    check_weights()
    for M in (5, 7, 11, 13, 17, 19):
        check_hybrid(M)
    check_capacity()
    n, p, q, z = build(21, 10)
    assert n == 1048576
    src, dst = score(p, z, n), score(q, z, n)
    lo = src - dst
    state = start(n, p, q)
    path = stage(n, p, q, z, state, n - 1, 91, 0)
    assert not isinstance(path, int)
    rest = stage(n, p, q, z, state, 90, 2, 10355)
    assert not isinstance(rest, int)
    path.extend(rest)
    replay(n, p, q, z, path)
    hi = len(path) // 3
    assert lo == hi == 2097119
    print("Leaves", n, "scores", src, dst, "moves", hi)
    report(n, p, q, z, path)
    print(json.dumps({"interval": [str(lo), str(hi)]}))


if __name__ == "__main__":
    main()
