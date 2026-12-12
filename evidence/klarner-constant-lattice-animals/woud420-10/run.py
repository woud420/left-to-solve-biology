"""A weighted transfer on overlapping strips. See README.md for the proof."""

from fractions import Fraction as F
from math import prod

import numpy as np


def need(ok):
    if not ok:
        raise ArithmeticError("uncertified bound")


W = 16
M = W - 2
UPPER = "4.169"


def groupings(n):
    if n == 0:
        return [()]

    def walk(stem, links):
        i = len(stem)
        if i == n:
            yield stem
            return
        yield from walk(stem + (i,), links + (i,))
        for j, a in enumerate(links):
            yield from walk(stem + (a,), links[: j + 1])

    return list(walk((), ()))


def initial():
    # Propose layer-0 partitions. The transition check proves closure.
    grouped = [[] for _ in range((W + 1) // 2 + 1)]
    for bits in range(1 << W):
        values = []
        labels = []
        for j in range(W):
            if (bits >> j) & 1:
                if not j or not ((bits >> (j - 1)) & 1):
                    values.append(0)
                    labels.append(max(1, j))
                values[-1] += 1 << (4 * j)
        grouped[len(values)].append(values + labels)
    pieces = [np.zeros(1, np.uint64)]
    for n in range(1, len(grouped)):
        S = np.array(grouped[n], np.uint64)
        for assignment in groupings(n):
            val = sum(S[:, j] * S[:, n + assignment[j]] for j in range(n))
            pieces.append(val)
    out = np.concatenate(pieces)
    out.sort()
    need((out[1:] > out[:-1]).all())
    return out


reject = np.uint64(2**64 - 1)
end = np.uint64(2**64 - 2)
unit = np.uint64(0x1111111111111111)


def same(w, a):
    v = w ^ (a * unit)
    v |= v >> 2
    return (~(v | (v >> 1))) & unit


def first(m):
    z = m & (-m)
    # The low set bit lies at a nibble start. Its residue identifies the row.
    lut = np.zeros(67, np.uint64)
    for i in range(W):
        lut[(1 << (4 * i)) % 67] = i
    need(all(int(lut[(1 << (4 * i)) % 67]) == i for i in range(W)))
    return lut[z % 67]


def delete(labels, was, j, new=0):
    # Labels whose first representative changes are replaced throughout that block.
    mask = was == max(j, 1)
    ix = np.flatnonzero(mask)
    rem = same(labels[ix], np.uint64(max(j, 1)))
    q = labels.copy()
    q[ix] = np.where(
        rem != 0,
        labels[ix] ^ (rem * (first(rem) ^ max(j, 1))),
        np.where((labels[ix] == 0) & (new == 0), end, reject),
    )
    return q


def advance(w, j, s):
    # Basic updates except for rows 0 and 1.
    a = (w >> (4 * j)) & 15
    if not s:
        return delete(w & ~np.uint64(15 << (4 * j)), a, j)
    b = (w >> (4 * (j - 1))) & 15
    q = w.copy()
    z = a == 0
    q[z] |= np.where(b[z], b[z], j) << (4 * j)
    k = np.flatnonzero((a != 0) & (b != 0) & (a != b))
    q[k] ^= same(q[k], np.maximum(a[k], b[k])) * (a[k] ^ b[k])
    return q


def change(w, j, q):
    # A nonempty label is the lowest row in its block, with 0 and 1
    # sharing code 1. They belong to one block if both are occupied.
    s, p = q % 2, q // 2
    if j == 0:
        new = s + 16 * p
        old = w & 255
        reuse = (old & new) != 0
        t = delete(w & ~np.uint64(255), ((old != 0) & ~reuse).astype(np.uint64), 0, new)
        t |= np.uint64(new)
        return t
    if j != M - 1:
        return advance(w, j + 1, s)
    t = advance(w, W - 2, p)
    good = t < end
    t[good] = advance(t[good], W - 1, s)
    if s:
        t[~good] = reject
    if not q and w[0] == 0:
        t[0] = reject
    return t


def shift(w, j):
    # Reconstruct each layer's labels from actual images and check that the
    # last layer returns to the proposed first one.
    count = 4 if j in (0, M - 1) else 2
    tree = np.empty((count, len(w)), np.uint64)
    for q in range(count):
        for i in range(0, len(w), 145000):
            part = slice(i, i + 145000)
            tree[q, part] = change(w[part], j, q)
    v = initial() if j == M - 1 else np.unique(tree)
    if v[-1] >= end:
        v = v[: np.searchsorted(v, end)].copy()
    need(len(v) < 1 << 27)
    inv = []
    for words in tree:
        arr = np.empty(len(words), np.int32)
        for i in range(0, len(words), 400000):
            part = words[i : i + 400000]
            it = np.searchsorted(v, part).astype(np.int32)
            it[part == end] = -1
            it[part == reject] = -2
            md = it >= 0
            need((it[md] < len(v)).all())
            need((v[it[md]] == part[md]).all())
            arr[i : i + 400000] = it
        inv.append(arr)
    return v, inv


class Domain:
    def __init__(self, w):
        self.b = ((w & 15) != 0).astype(np.uint8)
        self.t = ((w >> (4 * (W - 1))) != 0).astype(np.uint8)
        self.c = (3 - self.b) * (3 - self.t)
        self.n = int(self.c.sum())
        need(self.n < 1 << 26)
        self.base = np.cumsum(self.c, dtype=np.int32) - self.c

    def encoding(self, w, bottom):
        own = self.b if bottom else self.t
        other = self.t if bottom else self.b
        bit = 4 if bottom else (W - 2) * 4
        p = (((w >> bit) & 15) != 0).astype(np.uint8)
        sig = 4 * own + 2 * other + p
        back = np.repeat(self.base, self.c)
        rank = (np.arange(self.n, dtype=np.int32) - back).astype(np.uint8)
        return np.repeat(sig, self.c) * 16 + rank


def buildtable(bottom):
    # At a seam the histories are long gap, gap of one, gap of two (codes
    # 0..2 for a vacant site) or length one, length at least two (codes 3,4).
    # rank is the location in a product of two history sets, top varying fastest.
    dest = np.zeros((4, 128), np.int8)
    price = np.zeros((4, 128), np.uint8)
    mark = np.zeros(128, np.uint8)
    force = np.zeros(128, np.int8)
    for old in [0, 1]:
        for other in [0, 1]:
            for prior in [0, 1]:
                for rank in range((3 - old) * (3 - other)):
                    key = (4 * old + 2 * other + prior) * 16 + rank
                    if bottom:
                        f, d = divmod(rank, 3 - other)
                    else:
                        d, f = divmod(rank, 3 - old)
                    mark[key] = 3 + f if old else f
                    if bottom:
                        force[key] = d - rank
                    for q in range(4):
                        s, p = q % 2, q // 2
                        if s:
                            r = old
                            k = 2 + f if old else (1, 4, 5)[f]
                        else:
                            r = 1 if old else 2 if f == 1 else 0
                            bits = prior + 2 * p
                            k = 8 + bits if not old and f == 2 and bits else 0
                        dest[q, key] = (
                            r * (3 - other) + d if bottom else d * (3 - s) + r
                        ) - rank
                        price[q, key] = W + 2 * k + p
    return dest, price, mark, force


class Kernel:
    def __init__(self, L, H, w, j, edges):
        self.active = L.b * (3 - L.t)
        self.m = L.n
        self.n = H.n
        self.c = L.c
        self.j = j
        self.controls = j in (0, M - 1)
        if self.controls:
            self.code = L.encoding(w, j == 0)
            self.add, self.price, self.mark, self.force = buildtable(j == 0)
        self.delta = []
        for r in edges:
            # Nine terminal slots and nine rejection slots are padded after each layer.
            goal = np.where(r >= 0, H.base[r], self.n - 9 * (r + 1))
            self.delta.append(goal - L.base)

    def parts(self, q, force=False):
        a = 0
        for i in range(0, len(self.c), 200000):
            r = slice(i, i + 200000)
            idx = np.repeat(self.delta[q][r], self.c[r])
            b = a + len(idx)
            span = slice(a, b)
            idx += np.arange(a, b, dtype=np.int32)
            if self.controls:
                code = self.code[span]
                idx += (self.force if force else self.add[q])[code]
                tag = self.price[q][code]
            else:
                tag = self.j + 1 if q else 0
            yield span, idx, tag
            a = b


def build():
    w = initial()
    G = []
    L = Domain(w)
    for j in range(M):
        v, edges = shift(w, j)
        H = Domain(v)
        G.append(Kernel(L, H, w, j, edges))

        del edges
        w = v
        L = H
    print("Total expanded states", sum(op.m for op in G))
    return G


weighted = tuple(
    F(x) / 1000000 for x in [213100, 233800, 240500, 243700, 245300, 245900, 246200]
)
b = F(266450, 1000000)
z = (F(1),) + weighted + weighted[::-1] + (F(1),)
need(len(z) == W)
a, g, e, p1, p2, u1, u2, b1, b2, bb = (
    F(x) / 1000000
    for x in [
        1414000,
        333000,
        382000,
        757000,
        779000,
        836000,
        836000,
        888000,
        946000,
        836000,
    ]
)
pr = (F(1), p1, p2, b1, b2, bb)
un = (F(1), u1, u2, b1, b2, bb)
h = (F(1), a, g, e, a * p1 * u1, a * p2 * u2, a, a, a, b1**2, b2**2, bb**2)
weights = z + tuple(r * s for r in h for s in z[:2])
mult = np.array(weights, dtype=float)


def fp(op, x, y, fwd):
    y.fill(0.0)
    if not fwd:
        x[op.n : op.n + 9] = 1
    for q in range(len(op.delta)):
        for span, idx, tag in op.parts(q):
            if fwd:
                np.add.at(y, idx, x[span] * mult[tag])
            else:
                y[span] += x[idx] * mult[tag]
    if fwd:
        y[op.n :] = 0
    return y


def mem(graph):
    n = max(op.m for op in graph) + 18
    return np.zeros(n)


def envelope(graph, fwd, x, y, N):
    # Float proposals only. The full transfer is checked again by solution().
    x.fill(0.0)
    last = 0.0
    old = 0.0
    size = graph[0].m if fwd else graph[0].n
    for k in range(N):
        if k == N - 1:
            prev = x[:size].copy()
        for j in range(M):
            fp(graph[j if fwd else -j], x, y, fwd)
            x, y = y, x
        need(M % 2 == 0)
        x[:size] *= 1.00008
        x[:size] += 1.5e-9 if fwd else 2.0e-10
        if fwd:
            x[0] += 1.0
        mass = x[:size].sum()
        if k == N - 1:
            ratio = (mass - last) / (last - old)
            prev -= x[:size]
            prev *= ratio / (1 - ratio)
            x[:size] -= prev
            del prev

        old, last = last, mass
    return x[:size]


B = 25
U = 1 << 43


def up(v):
    need(isinstance(v, F) and F(0) <= v <= F(2))
    return -((-v.numerator << B) // v.denominator)


integers = np.array([up(v) for v in weights], np.int64)


def cm(v, w):
    return (v >> B) * w + (((v & ((1 << B) - 1)) * w + (1 << B) - 1) >> B)


def rounded(v):
    # Storage compression. Only the integer read-back inequality is used.
    out = np.nextafter(v.astype(np.float32), np.float32(np.inf))
    need((out.astype(np.int64) >= v).all())
    return out


def cert(x, fwd):
    # Bound the total incoming mass before each scatter, including rejected paths.
    span = 500000
    cap = 0
    for i in range(0, len(x), span):
        v = x[i : i + span]
        need(v.min() >= 0 and v.max() < 1 << 58)
        if fwd:
            cap += int((v >> 24).sum())
    if fwd:
        need((cap + len(x)) << 27 < 1 << 63)


def step(op, x, y, fwd, forced=None):
    y.fill(0)
    if not fwd:
        x[op.n : op.n + 9] = U
    cert(x, fwd)
    for q in range(len(op.delta)) if forced is None else forced:
        for h, idx, tag in op.parts(q):
            if fwd:
                np.add.at(y, idx, cm(x[h], integers[tag]))
            else:
                y[h] += cm(x[idx], integers[tag])
    if fwd:
        y[op.n :] = 0


def solution(graph, x, y, fwd):
    envelope(graph, fwd, x, y, 38)
    x = x.view(np.int64)
    y = y.view(np.int64)
    v = x.view(np.float64)
    n = graph[0].m if fwd else graph[0].n
    for i in range(0, len(x), 500000):
        t = slice(i, i + 500000)
        x[t] = np.ceil(v[t] * U).astype(np.int64)
    saved = x[:n].copy()
    for j in range(M):
        step(graph[j if fwd else -j], x, y, fwd)
        x, y = y, x
    if fwd:
        need(0 <= x[0] < 1 << 62)
        x[0] += U
    slack = min(
        int(np.min(saved[i : i + 500000] - x[i : min(n, i + 500000)]))
        for i in range(0, n, 500000)
    )
    print(
        "Prefix" if fwd else "Suffix",
        "minimum slack in integer units",
        slack,
        flush=True,
    )
    need(slack >= 0)
    x[:n] = saved
    x[n:] = 0
    return x, y


def active_indices(counts, active):
    old = np.cumsum(counts, dtype=np.int32) - counts
    new = np.cumsum(active, dtype=np.int32) - active
    return np.arange(int(active.sum()), dtype=np.int32) + np.repeat(old - new, active)


def mark_prefix(op, x, reverse, sel, out):
    # Select a marked start. Only the previous run receives a short-gap factor.
    cert(x, True)
    for p in range(2):
        for h, idx, tag in op.parts(1 + 2 * p, True):
            f = op.mark[op.code[h]]
            goal = reverse[idx]
            need(((goal >= 0) | (idx >= op.n + 9)).all())
            good = (f < sel) & (goal >= 0)
            weight = np.array(
                [up(z[p] * w) for w in [F(1), p1, p2, F(1), F(1)]], np.int64
            )
            np.add.at(
                out,
                (f[good].astype(np.int32), goal[good]),
                cm(x[h][good], weight[f[good]]),
            )


def heads(graph, x, y):
    ids = active_indices(graph[1].c, graph[1].active)
    nr = len(ids)
    print("States after a marked bottom pair", nr)
    reverse = np.full(graph[1].m + 18, -1, np.int32)
    reverse[ids] = np.arange(nr, dtype=np.int32)
    del ids
    prices = np.empty((6, nr), np.float32)
    raw = np.zeros((3, nr), np.int64)
    mark_prefix(graph[0], x, reverse, 3, raw)
    prices[0] = rounded(raw.sum(axis=0))
    prices[3] = rounded(raw[0] + raw[2])
    prices[4] = rounded(raw[0] + raw[1])
    prices[5] = rounded(raw[0])
    del raw
    # In the wide-gap case, condition the interior bit two or three columns
    # back to be vacant. A new empty prefix covers starts too early to look back.
    for k in range(3):
        for j, op in enumerate(graph):
            force = ((0,) if k == 0 else (0, 2)) if j == 0 else None
            step(op, x, y, True, force)
            x, y = y, x
        need(0 <= x[0] < 1 << 62)
        x[0] += U
        if k:
            val = np.zeros((1, nr), np.int64)
            mark_prefix(graph[0], x, reverse, 1, val)
            prices[k] = rounded(val[0])
            del val

    return prices


def allows(c, d):
    if c in (1, 2):
        return d not in (1, 2) and not (d > 2 and (d - 2) & c)
    return not (c > 2 and d in (1, 2) and (c - 2) & d)


def tail(graph, Q, x, y, c):
    op = graph[0]
    ok = np.array([allows(c, d) for d in range(6)], bool)
    for d in [2, 1, 0]:
        if d < 2:
            cert(x, False)
        y.fill(0)
        for q in range(4):
            p = q // 2
            if q % 2 and (not d or not ok[d]):
                continue
            for h, idx, tag in op.parts(q):
                f = op.mark[op.code[h]]
                valid = f == (d if d else 3)
                if q % 2:
                    y[h] += cm(Q[idx], up(z[p] * a * pr[d])) * valid
                elif d == 2:
                    m = (tag.astype(np.int32) - W) // 2
                    v = np.where(m == 0, 0, m - 6)
                    v[~valid] = 0
                    need(v.min() >= 0 and v.max() < 6)
                    y[h] += cm(Q[idx], up(z[p])) * valid * ok[v]
                else:
                    y[h] += cm(x[idx], up(z[p])) * valid
        x, y = y, x
        for j in reversed(range(1, M)):
            step(graph[j], x, y, False)
            x, y = y, x
        x[op.n : op.n + 9] = U
    return x


def collect(graph):
    x = mem(graph)
    y = mem(graph)
    P, Y = solution(graph, x, y, True)
    prices = heads(graph, P, Y)
    del P, Y
    Q, Y = solution(graph, x, y, False)
    saved = Q[: graph[0].n + 18].copy()
    saved[graph[0].n : graph[0].n + 9] = U
    cert(saved, False)
    ids = active_indices(graph[1].c, graph[1].active)
    tails = []
    for r in range(6):
        data = tail(graph, saved, Q, Y, r)
        tails.append(rounded(data[ids]))

    return prices, tails


def restrict(graph):
    # Reindex on the states with an active bottom run at its first length.
    # Keep this dummy flag unchanged during all marked continuations.
    for j, op in enumerate(graph):
        old = op.c
        new = op.active
        occupied = new > 0
        dst = graph[(j + 1) % M]
        if j == 0:
            firstC = op.c
            firstA = op.active
        c, a = (dst.c, dst.active) if j + 1 < M else (firstC, firstA)
        start = (np.cumsum(old, dtype=np.int32) - old)[occupied]
        target = np.cumsum(c, dtype=np.int32) - c
        to = np.cumsum(a, dtype=np.int32) - a
        op.n = int(a.sum())
        op.m = int(new.sum())
        op.c = new[occupied]
        origin = np.cumsum(op.c, dtype=np.int32) - op.c
        if j == 0:
            op.delta = [op.delta[1], op.delta[3]]
        for h, k in enumerate(op.delta):
            goal = k[occupied] + start
            valid = goal < int(c.sum())
            need(((goal >= int(c.sum()) + 9) | valid).all())
            ix = np.searchsorted(target, goal[valid])
            need((target[ix] == goal[valid]).all() and (a[ix] > 0).all())
            native = np.full(len(goal), op.n + 9, np.int32)
            native[valid] = to[ix]
            op.delta[h] = native - origin
        if j == 0:
            op.controls = False
            del op.code
        if j == M - 1:
            ids = active_indices(old, new)
            op.code = op.code[ids]
        del op.active


def advance_q(graph, x, y):
    op = graph[0]
    y.fill(0)
    cert(x, False)
    for p in range(2):
        for h, idx, tag in op.parts(p):
            y[h] += cm(x[idx], up(z[p] * b / e))
    x, y = y, x
    for j in reversed(range(1, M)):
        step(graph[j], x, y, False)
        x, y = y, x
    return x


def dots(A, q):
    out = [0] * 6
    cert(q, False)
    need(len(q) < 1 << 24)
    for k in range(0, len(q), 250000):
        v = A[:, k : k + 250000].astype(np.int64)
        y = q[k : k + 250000]
        need(v.min() >= 0 and v.max() < 1 << 59)
        for i in range(3):
            X = (v >> (20 * i)) & 1048575
            for j in range(3):
                Y = (y >> (20 * j)) & 1048575
                for r, t in enumerate(X @ Y):
                    out[r] += int(t) << (20 * (i + j))
    return out


def check(graph, prices, tails):
    restrict(graph)

    out = []
    for c in range(6):
        x = mem(graph).view(np.int64)
        y = mem(graph).view(np.int64)
        n = len(tails[c])
        x[:n] = tails[c]
        sums = []
        for length in range(1, 23):
            sums.append(dots(prices, x[:n]))
            prev = x[:n].copy()
            advance_q(graph, x, y)
            if length >= 2 and (x[:n] <= prev).all():
                break
        else:
            raise ArithmeticError("tail certificate failed")
        print("Class", c, "tail from length", length, flush=True)
        out.append(sums)
    need(un[1] == un[2] == un[5])
    m = max(len(rows) for rows in out)
    best = 0
    for length in range(m):
        H = np.array([r[min(length, len(r) - 1)] for r in out], object)
        scale = a if not length else a * g / e
        ratio = max(
            b * (H[i, j] + H[j, i]) / (2 * U * U * scale * pr[i] * un[j])
            for i in range(6)
            for j in [0, 3, 4, 5]
        )
        best = max(best, ratio)
    print("Largest ratio", best)
    need(best < 1)
    need(z == z[::-1] and b * prod(z) * F(UPPER) ** (W - 1) > 1)
    print('{"interval": ["4.00253", "' + UPPER + '"]}')


def run():
    G = build()
    prices, tails = collect(G)
    check(G, prices, tails)


if __name__ == "__main__":
    run()
