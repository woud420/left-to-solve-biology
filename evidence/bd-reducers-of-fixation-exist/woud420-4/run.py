"""Exhaustive unweighted Bd non-reducer certificate through order ten."""

import json
import os
from collections import Counter
from itertools import combinations
from math import comb, factorial, gcd, prod

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


LIMIT = 10
L = 2520
BITS = np.arange(1 << LIMIT, dtype=np.uint16)
POP = np.bitwise_count(BITS)
MEMBER = (BITS[None, :] >> np.arange(LIMIT, dtype=np.uint16)[:, None]) & 1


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
        orbits = sum(k // 2 for k in parts) + sum(gcd(x, y) for x, y in combinations(parts, 2))
        total += (factorial(n) // denom) << orbits
        if len(parts) > 1:
            disconnected += prod(comb(previous[k] + m - 1, m) for k, m in counts.items())
    all_graphs, rem = divmod(total, factorial(n))
    assert not rem
    return all_graphs, all_graphs - disconnected


def extensions(parent):
    """Generate every way to add a vertex of minimum degree."""
    n = len(parent)
    degree = POP[parent]
    minimum = degree.min(axis=0)
    required = np.sum((degree == minimum) * (2**np.arange(n))[:, None],
                      axis=0, dtype=np.uint16)
    for k in range(int(minimum.max()) + 2):
        subsets = BITS[:1 << n][POP[:1 << n] == k]
        selected = minimum >= k - 1
        base = parent[:, selected]
        req = np.where(minimum[selected] == k - 1, required[selected], 0).astype(np.uint16)
        step = max(1, 65536 // len(subsets))
        for j in range(0, len(req), step):
            needed = req[None, j:j + step]
            s, ix = np.nonzero((subsets[:, None] & needed) == needed)
            if len(s):
                new = subsets[s]
                old = base[:, j + ix] + (MEMBER[:n, new] << n)
                yield np.ascontiguousarray(np.vstack([old, new]))


def signature(g, color):
    """Degree or previous color, followed by neighbor-color multiplicities."""
    h = color.astype(np.uint64) << 36
    weights = np.uint64(11)**color.astype(np.uint64)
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
            ix = graph[j:j + 65536]
            cells = a[:, ix]
            values = encode(cells, refine(cells, individualized[:, j:j + 65536]),
                            splits[stable][ix])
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


def connected(g):
    n, m = g.shape
    seen = np.ones(m, dtype=np.uint16)
    for _ in range(n - 1):
        seen |= np.bitwise_or.reduce(np.where(MEMBER[:n, seen], g, 0), axis=0)
    return seen == (1 << n) - 1


def high_fitness(g):
    """True when an integer upper bound for the scaled gap coefficient is negative."""
    n = len(g)
    d = POP[g].astype(np.int64)
    u = L // d
    temp = sum(((g >> j) & 1) * u[j] for j in range(n))
    upper = -((temp * temp).sum(axis=0))
    for i, j in combinations(range(n), 2):
        edge = (g[i] >> j) & 1
        s = d[i] + d[j]
        den = 2 * d[i] * d[j] - s
        num = s * (2 * temp[i] * temp[j] - temp[i] * u[i] - temp[j] * u[j])
        # A nonedge between two leaves can have denominator zero.
        upper += edge * (1 + num // np.maximum(1, den))
    return upper < 0


def system(g):
    """Construct the neutral equations on unordered pairs of distinct vertices."""
    n, m = g.shape
    x, y = np.triu_indices(n, 1)
    p = len(x)
    u = L // POP[g].astype(np.int64)
    temp = sum(((g >> j) & 1) * u[j] for j in range(n))
    c = ((g[x] >> y[:, None]) & 1) * u[x] * u[y]
    code = np.full((n, n), p)
    code[x, y] = code[y, x] = np.arange(p)
    # Column p collects collisions. Those pairs have disagreement zero.
    mat = np.zeros((p, p + 1, m), dtype=np.int64)
    mat[np.arange(p), np.arange(p)] = temp[x] + temp[y]
    for j in range(n):
        mat[np.arange(p), code[j, y]] -= ((g[x] >> j) & 1) * u[j]
        mat[np.arange(p), code[j, x]] -= ((g[y] >> j) & 1) * u[j]
    return mat[:, :p].transpose(2, 0, 1).copy(), c.T, (n - 1) * u.sum(axis=0)


def exact(mat, c, base):
    """Sign by exact elimination on the bordered matrix."""
    a = mat.tolist()
    p = len(a)
    for row in a:
        row.append(1)
    a.append([4 * int(z) for z in c] + [int(base)])
    prev = 1
    for i in range(p):
        h = a[i][i]
        assert h > 0
        for j in range(i + 1, p + 1):
            for k in range(i + 1, p + 1):
                a[j][k], r = divmod(a[j][k] * h - a[i][k] * a[j][i], prev)
                assert not r
        prev = h
    assert a[-1][-1]
    return 1 if a[-1][-1] < 0 else -1


def neutral(g):
    mat, c, base = system(g)
    m, p = c.shape
    scale = 2**35
    # A numerical solve only proposes integer vectors. The inequalities below
    # are checked afresh in exact arithmetic, including every residual entry.
    proposal = np.rint(np.linalg.solve(mat, np.full((m, p, 1), float(scale))))
    assert np.isfinite(proposal).all() and proposal.min() > 0 and proposal.max() <= 2**32
    w = proposal.astype(np.int64)
    err = np.abs((mat @ w)[:, :, 0] - scale).max(axis=1)
    err = np.minimum(err, scale)
    value = 4 * np.sum(c * w[:, :, 0], axis=1)
    gap = value - base * scale
    sign = np.sign(gap) * ((err < scale) & (np.abs(gap) > err * base))
    for ix in np.flatnonzero(sign == 0):
        sign[ix] = exact(mat[ix], c[ix], base[ix])
    return sign


def certify(n, labels, expected):
    count = regular = high = below = above = 0
    for h in range(0, len(labels), 65536):
        g = unpack(n, labels[h:h + 65536])
        g = np.ascontiguousarray(g[:, connected(g)])
        count += g.shape[1]
        degree = POP[g]
        common = degree.min(axis=0) == degree.max(axis=0)
        regular += int(common.sum())
        g = np.ascontiguousarray(g[:, ~common])
        if not g.shape[1]:
            continue
        done = high_fitness(g)
        high += int(done.sum())
        hard = np.ascontiguousarray(g[:, ~done])
        for j in range(0, hard.shape[1], 2048):
            sign = neutral(hard[:, j:j + 2048])
            below += int((sign < 0).sum())
            above += int((sign > 0).sum())
    assert count == expected == regular + high + below + above
    print(n, len(labels), count, regular, high, below, above, flush=True)


def main():
    connected_count = {1: 1}
    parent = np.zeros((1, 1), np.uint16)
    print("n all connected regular high below above", flush=True)
    for n in range(2, LIMIT + 1):
        total, connected_count[n] = class_counts(n, connected_count)
        labels = canonical(parent)
        assert len(labels) == total
        certify(n, labels, connected_count[n])
        if n < LIMIT:
            parent = unpack(n, labels)
    print(json.dumps({"interval": [str(LIMIT), str(LIMIT)]}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
