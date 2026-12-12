"""Integer super-solution for a periodic moving front with a second paired layer."""

import itertools
import json
import os
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

H = 11
S = 10**12
GAP, ONE, MANY = range(3)
BASE = (4, 5, 6)
# A set of lags is stored as a bit mask.
MASK = ((0, 16, 8, 4, 7, 15), (0, 8, 4, 2, 6, 3, 7), (0, 8, 4, 2, 1, 3))
start = time.monotonic()


def log(*args):
    print(round(time.monotonic() - start, 2), *args, flush=True)


def pieces(n, sz=180000):
    for i in range(0, n, sz):
        yield slice(i, min(i + sz, n))


def letters(q, f):
    b = BASE[f]
    if f != MANY:
        head = b + q // (b ** (H - 1))
    else:
        head = np.full_like(q, 5)
    return [head] + [q // b**j % b for j in range(H - 1)]


def variants(q, f):
    b = BASE[f]
    d = letters(q, f)
    tail = sum(d[j] * b ** (H - 1 - j) for j in range(1, H))
    if f != MANY:
        yield q
        yield tail + (d[0] - b) * b ** (H - 1)
    else:
        for y in (q, tail):
            x = 6 * y + 5
            for _ in range(H):
                yield np.where(x % 6 == 5, x // 6, 6 ** (H - 1))
                x = x // 6 + (x % 6) * 6 ** (H - 1)


def admissible(d, f):
    if f == GAP:
        return np.ones(len(d[0]), bool)
    # A non-anchor run needs a backing site. Boundary runs touch the anchor.
    bare = BASE[f] - 2
    seen_gap = np.zeros(len(d[0]), bool)
    need = seen_gap.copy()
    ok = need.copy()
    bad = need.copy()
    for x in d[1:]:
        ok |= x >= bare
        bad |= need & (x < bare)
        need = (x == bare) & (seen_gap | need)
        seen_gap = x < bare
    return ok & ~bad


def catalog(f, first):
    size = BASE[f] ** (H - 1) * (2 if f != MANY else 1)
    index = np.full(size + 1, -1, np.int32)
    blocks = []
    for sl in pieces(size):
        q = np.arange(sl.start, sl.stop, dtype=np.int32)
        q = q[index[q] < 0]
        q = q[admissible(letters(q, f), f)]
        if not len(q):
            continue
        smallest = q.copy()
        for y in variants(q, f):
            np.minimum(smallest, y, out=smallest)
        q = q[q == smallest]
        for y in variants(q, f):
            index[y] = 0
        blocks.append(q)
    q = np.concatenate(blocks)
    del blocks
    ranks = np.empty(len(q), np.int8)
    for sl in pieces(len(q)):
        ranks[sl] = sum(letters(q[sl], f))
    order = np.argsort(ranks, kind="stable")
    q = q[order]
    cuts = np.r_[0, np.flatnonzero(np.diff(ranks[order])) + 1, len(q)]
    del order, ranks
    index.fill(-1)
    for sl in pieces(len(q)):
        ids = np.arange(first + sl.start, first + sl.stop, dtype=np.int32)
        for y in variants(q[sl], f):
            assert np.all((y == size) | (index[y] < 0) | (index[y] == ids))
            index[y] = ids
    log("phase", f, "orbits", len(q), "ranks", len(cuts) - 1)
    return q, cuts, index


def local(f):
    masks = MASK[f]
    # Slots 0..6 are within-phase edits, 7..8 enter ONE, 9..10 enter MANY.
    table = np.zeros((len(masks),) * 3 + (11,), np.int8)
    for l, left in enumerate(masks):
        for c, here in enumerate(masks):
            for r, right in enumerate(masks):
                for k in range(5):
                    bit = 1 << k
                    if bit & here:
                        continue
                    rate = sum(
                        bool(bit & x) for x in (left, right, here * 2, here // 2)
                    )
                    if not rate:
                        continue
                    z = here | bit
                    lead = z & -z
                    if lead == 1:
                        if f == ONE and here & 1:
                            dest = masks.index(z & 7)
                        elif f == GAP and here & 1:
                            dest = masks.index(z & 15)
                        elif f != MANY:
                            dest = 9 + int(bool(z & 2))
                        else:
                            dest = masks.index(z & 3)
                    elif lead == 2 and f != MANY:
                        dest = (7 if f == GAP else 3) + int(bool(z & 4))
                    else:
                        dest = masks.index(lead)
                    if c != dest:
                        assert dest > c
                        table[l, c, r, dest] += rate
    return table


def pack(src, dst, weight, n):
    rows = np.concatenate(src)
    mult = np.concatenate(weight)
    order = rows.argsort(kind="stable")
    a = np.repeat(np.concatenate(dst)[order], mult[order])
    deg = np.bincount(np.repeat(rows, mult), minlength=n).astype(np.int32)
    assert int(deg.sum()) == len(a)
    return a, deg


def addresses(d, b):
    return sum(z * b**k for k, z in enumerate(d))


def advances(d, f, index):
    n = len(d[0])
    if f != MANY:
        if f == GAP:
            after = [np.maximum(x - 1, 0) for x in d[1:]]
        else:
            after = [np.minimum(x, 3) for x in d[1:]]
        tail = addresses(after, 4)
        triple = (d[0] == 6) if f == ONE else np.ones(n, np.int32)
        tail += triple * 4 ** (H - 1)
        return index[GAP][tail], np.ones(n, np.int32)
    shifted = addresses([np.maximum(x - 1, 0) for x in d], 5)
    src = []
    dst = []
    weights = []
    for j, x in enumerate(d):
        rows = np.flatnonzero(x >= 4).astype(np.int32)
        y = shifted[rows]
        rot = (y // 5**j) + (y % 5**j) * 5 ** (H - j)
        code = rot // 5 + (rot % 5 - 3) * 5 ** (H - 1)
        src.append(rows)
        dst.append(index[ONE][code])
        weights.append(np.ones_like(rows, dtype=np.int8))
    return pack(src, dst, weights, n)


def internal(q, d, f, index, tab):
    if f != MANY:
        clipped = [
            np.maximum(x - 1, 0) if f == GAP else np.minimum(x, 3) for x in d[1:]
        ]
        many = addresses(clipped, 6)
        if f == GAP:
            one = addresses(clipped, 5) + 5 ** (H - 1)
    src = []
    dst = []
    weights = []
    for j in range(H):
        if j == 0 and f == MANY:
            continue
        rates = tab[d[j - 1], d[j], d[(j + 1) % H]]
        row, a = np.nonzero(rates)
        row = row.astype(np.int32)
        a = a.astype(np.int32)
        y = np.empty_like(row)
        k = (j - 1) % H
        same = a < 7
        u = row[same]
        z = q[u] + (a[same] - d[j][u]) * BASE[f] ** k
        y[same] = index[f][z]
        if f != MANY and j:
            hit = a >= 9
            u = row[hit]
            z = many[u] + (a[hit] - 5 - clipped[k][u]) * 6**k
            y[hit] = index[MANY][z]
            if f == GAP:
                hit = (a == 7) | (a == 8)
                u = row[hit]
                z = one[u] + (a[hit] - 4 - clipped[k][u]) * 5**k
                y[hit] = index[ONE][z]
        src.append(row)
        dst.append(y)
        weights.append(rates[row, a])
    return pack(src, dst, weights, len(q))


def build():
    index = []
    catalogs = []
    n = 0
    for f in range(3):
        q, cuts, ids = catalog(f, n)
        catalogs.append((q, cuts, n))
        index.append(ids)
        n += len(q)
    levels = []
    events = forward = 0
    for f, (words, cuts, offset) in enumerate(catalogs):
        tab = local(f)
        for left, right in itertools.pairwise(cuts):
            for sl in pieces(right - left, 115000):
                lo = offset + left + sl.start
                hi = offset + left + sl.stop
                q = words[left + sl.start : left + sl.stop]
                d = letters(q, f)
                a, na = advances(d, f, index)
                b, nb = internal(q, d, f, index, tab)
                assert (a >= 0).all() and (na > 0).all() and (b >= offset + right).all()
                deg = na + nb
                assert (deg <= 12 * H).all()
                ia = None if f != MANY else na.cumsum(dtype=np.int32) - na
                live = nb > 0
                ib = (nb.cumsum(dtype=np.int32) - nb)[live]
                levels.append((lo, hi, a, ia, b, ib, live, deg))
                events += len(a) + len(b)
                forward += len(a)
        log("completed", f, "arrows", events, "advances", forward)
    return n, levels


def rhs(v, w, level):
    _lo, _hi, a, ia, b, ib, live, _deg = level
    t = v[a] if ia is None else np.add.reduceat(v[a], ia)
    t += S
    if len(b):
        t[live] += np.add.reduceat(w[b], ib)
    return t


def solve(n, levels, steps=60):
    v = np.zeros(n, np.int64)
    for i in range(steps):
        assert -10 * S <= v.min() and v.max() <= 10 * S
        w = np.empty_like(v)
        for level in reversed(levels):
            lo, hi, *_, deg = level
            w[lo:hi] = (rhs(v, w, level) + deg - 1) // deg
        upper = int(np.max(w - v))
        if (i + 1) % 6 == 0:
            log("sweep", i + 1, upper)
        if i + 1 < steps:
            v = w - w[0]
    assert -10 * S <= w.min() and w.max() <= 10 * S
    max_slack = 0
    for level in levels:
        lo, hi, *_, deg = level
        slack = w[lo:hi] * deg - rhs(v, w, level)
        assert (slack >= 0).all() and (slack < deg).all()
        max_slack = max(max_slack, int(slack.max()))
    log("checked", n, "max slack", max_slack, "bound", upper)
    return upper


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    bound = solve(*build())
    print(json.dumps({"interval": ["0.30", str(bound) + "/" + str(S)]}))
