"""Uniform random words over four symbols. See README.md for the counting proof.

Floating point proposes a finite cover and test vector only. The verifier
checks all labels, their projection witnesses and the row inequalities.
"""

import itertools
import json
import sys
import time
from fractions import Fraction

import numpy as np

H, K = 9, 3
F = 1 << H
U = np.uint32
L = np.uint64
T = time.monotonic()


def log(*parts):
    print(f"{time.monotonic() - T:.2f}", *parts, file=sys.stderr, flush=True)


def check(condition):
    if not condition:
        raise ValueError("certificate error")


def encode(chars):
    x = 1
    for c in reversed(chars):
        x = x * 4 + c
    return x


def shape(chars):
    tags = {}
    return tuple(tags.setdefault(c, len(tags)) for c in chars)


def study():
    global shapeid, freq, features
    forms = {}
    freq = []
    shapeid = np.empty(4 ** (K + 1), np.uint8)
    for word in itertools.product(range(4), repeat=K + 1):
        kind = shape(word)
        if kind not in forms:
            forms[kind] = len(forms)
            freq.append(0)
        code = encode(word) % len(shapeid)
        shapeid[code] = forms[kind]
        freq[forms[kind]] += 1
    freq = np.array(freq, dtype=np.int64)
    features = list(forms)
    check(len(freq) ** 2 + len(freq) <= 255)


def build():
    global cross, prefix, length, pm, transform, order, fuse, common, tail
    # cross[d,e] contains the new drops and a top bit signaling a gain.
    d, e = np.indices((F, F), dtype=U)
    cross = np.zeros_like(d)
    gain = 0
    for j in range(H - 1, -1, -1):
        drop = (d >> j) & 1
        value = drop | gain | ((e >> j) & 1)
        cross |= (value - gain) << j
        gain = value - drop
    cross |= gain << H
    # Maps for permuting both words, including a terminating marker.
    perms = list(itertools.permutations(range(4)))
    seq = [p for j in range(5) for p in itertools.permutations(range(4), j)]

    def compact(p):
        return seq.index(tuple(dict.fromkeys(p)))

    fuse = np.array(
        [
            [perms.index(tuple(dict.fromkeys(a + b + perms[0]))) for b in seq]
            for a in seq
        ],
        np.uint8,
    )
    push = np.array([[compact((c,) + a) for a in seq] for c in range(4)], np.uint8)
    names = np.array([[p.index(c) for c in range(4)] for p in perms], U)
    bound = 2 << (2 * H)
    transform = np.zeros((24, bound), U)
    transform[:, 1] = 1
    order = np.zeros(bound, np.uint8)
    length = np.zeros(bound, U)
    pm = np.zeros((4, bound), U)
    for j in range(1, H + 1):
        v = np.arange(4**j, 2 * 4**j, dtype=U)
        length[v] = j
        order[v] = push[v & 3, order[v >> 2]]
        for c in range(4):
            pm[c, v] = 2 * pm[c, v >> 2] + ((v & 3) == c)
        for p in range(24):
            transform[p, v] = (transform[p, v >> 2] << 2) | names[p, v & 3]
    prefix = np.zeros(bound * 4, np.uint8)
    prefix[:bound] = np.array([sum(2**j for j in s) for s in seq], np.uint8)[order]
    v = np.arange(4 ** (H + 1), 2 * 4 ** (H + 1), dtype=U)
    prefix[v] = prefix[v >> 2] | (1 << (v & 3))
    # Identify the run of free letters at the newest end, and choose cuts.
    common = np.zeros((H + 2, 2 * F), U)
    tail = np.zeros((H + 2, 2 * F), U)
    for n in range(K, H + 2):
        for i in range(2 * F):
            m = (i & -i).bit_length() - 1 if i else n
            common[n, i] = 4**m
            j = min(n, H)
            while j > K and i & (1 << (j - 1)):
                j -= 1
            tail[n, i] = j


def key(x, d, y, e):
    t = fuse[order[x], order[y]]
    a = (transform[t, x] << H) | d
    b = (transform[t, y] << H) | e
    return (a.astype(L) << 32) | b


def split(k):
    x, y = (k >> 32).astype(U), k.astype(U)
    return x >> H, x & (F - 1), y >> H, y & (F - 1)


def occupied(x, d, a):
    m = common[a, d]
    return prefix[(x & (m - 1)) | m]


def restrict(x, d, a):
    m = 1 << (2 * a)
    return (x & (m - 1)) | m, d & ((1 << a) - 1)


def seed():
    # Include just those boundary states that could be needed by a cut.
    chars = np.arange(4**K, 2 * 4**K, dtype=U)
    bits = np.arange(2**K, dtype=U)
    k = np.unique(key(*np.ix_(chars, bits, chars, bits)))
    x, d, y, e = split(k)
    ok = ((d & e & 1) == 0) | ((x & 3) == (y & 3))
    ok &= (occupied(x, d, K) | occupied(y, e, K)) != 15
    return k[ok]


def outgoing(states):
    x, d, y, e = split(states)
    a, b = length[x], length[y]
    for c in range(4):
        i, j = (x << 2) | c, (y << 2) | c
        p, q = cross[d, pm[c, x]], cross[e, pm[c, y]]
        u, v = shapeid[i % (4 ** (K + 1))], shapeid[j % (4 ** (K + 1))]
        for op in range(3):
            if op == 0:
                live = (q < F) & ((q & 1) != 0)
                X, D, Y, E = i, d << 1, y, q
                cat = u
            elif op == 1:
                live = p < F
                X, D, Y, E = x, p, j, e << 1
                cat = v
            else:
                live = (p | q) < F
                X, D, Y, E = i, 2 * p + 1, j, 2 * q + 1
                cat = len(freq) * (1 + u) + v
            A, B = a + (op != 1), b + (op != 0)
            if op != 2:
                live &= (occupied(X, D, A) | occupied(Y, E, B)) != 15
            r = np.flatnonzero(live)
            yield c * 3 + op, r, cat[r], (X[r], D[r], A[r], Y[r], E[r], B[r])


def primary(raw):
    x, d, a, y, e, b = raw
    return key(*restrict(x, d, tail[a, d]), *restrict(y, e, tail[b, e]))


class Table:
    def __init__(self, keys):
        n = self.n = len(keys)
        self.array = np.r_[keys, L(0)]
        size = 2 ** (3 * n).bit_length()
        self.power = 65 - size.bit_length()
        self.mask = size - 1
        self.slots = s = np.full(size, n, np.int32)
        ids = np.arange(n, dtype=np.int32)
        idx = self.hash(keys)
        while len(ids):
            elig = s[idx] == n
            s[idx[elig]] = ids[elig]
            pending = s[idx] != ids
            idx, ids = (idx[pending] + 1) & self.mask, ids[pending]

    def hash(self, k):
        return ((k * L(0x9E3779B97F4A7C15)) >> self.power).astype(np.int32)

    def find(self, k):
        idx = self.hash(k)
        r = self.slots[idx]
        m = np.flatnonzero((r != self.n) & (self.array[r] != k))
        idx = idx[m]
        while len(m):
            idx = (idx + 1) & self.mask
            v = self.slots[idx]
            r[m] = v
            keep = (v != self.n) & (self.array[v] != k[m])
            idx, m = idx[keep], m[keep]
        return r


def reduce(keys, table):
    t = table.find(keys)
    z = np.flatnonzero(t == table.n)
    while len(z):
        x, d, y, e = split(keys[z])
        a, b = length[x], length[y]
        check(np.all((a > K) | (b > K)))
        take = (b <= K) | (
            (a > K) & (a + 2 * np.bitwise_count(d) >= b + 2 * np.bitwise_count(e))
        )
        k = key(
            *restrict(x, d, tail[a - take, d]), *restrict(y, e, tail[b - (~take), e])
        )
        t[z] = res = table.find(k)
        keep = res == table.n
        z = z[keep]
        if len(z):
            keys[z] = k[keep]
    return t


def make(keys):
    n = len(keys)
    table = Table(keys)
    dest = np.full((n, 12), n, np.int32)
    mark = np.full((n, 12), 255, np.uint8)
    missed = np.zeros((n, 12), L)
    for i in range(0, n, 24576):
        for col, r, cat, raw in outgoing(keys[i : i + 24576]):
            k = primary(raw)
            dest[i + r, col] = t = reduce(k.copy(), table)
            mark[i + r, col] = cat
            missed[i + r, col] = np.where(table.array[t] == k, 0, k)
    return dest, mark, missed


def coeff(cost, alpha):
    p = np.zeros(256)
    l = len(cost)
    p[:l] = cost
    p[l : l + l * l] = (np.outer(cost, cost) * alpha).ravel()
    return p


def power(dest, mark, weights, steps, dual=True, index=0):
    n = len(dest)
    m = weights[mark]
    v = np.ones(n + 1)
    v[n] = 0
    u = np.zeros(n + 1)
    u[index] = 1
    for _ in range(steps):
        w = np.empty(n)
        for i in range(0, n, 120000):
            sl = slice(i, i + 120000)
            w[sl] = np.einsum("ij,ij->i", v[dest[sl]], m[sl])
        tailv = v[:-1].copy()
        v[:-1] = w
        if dual:
            u = np.bincount(dest.ravel(), (m * u[:-1, None]).ravel(), minlength=n + 1)
    ratios = w / tailv
    log(len(dest), np.round([ratios.min(), ratios.mean(), ratios.max()], 10))
    return u, v


def search(limit, weights):
    keys = seed()
    root = key(np.array([4**K], U), 2**K - 1, np.array([4**K], U), 2**K - 1)[0]
    index = np.flatnonzero(keys == root)[0]
    while len(keys) < limit:
        dest, mark, missed = make(keys)
        u, v = power(dest, mark, weights, 24, index=index)
        keys = enlarge(
            keys, dest, mark, missed, weights, u, v, min(limit - len(keys), len(keys))
        )
        del dest, mark, missed, u, v
    return keys, index


def alternatives(k, db, v):
    # Enumerate all cuts that can leave a nonredundant tail.
    a, d, b, e = split(k)
    x, y = length[a], length[b]
    best = np.full(len(k), db.n, np.int32)
    rows = np.arange(len(k))
    while len(rows):
        rid = np.arange(len(rows))
        z, r = y, rows
        while len(rid):
            j = db.find(
                key(*restrict(a[rid], d[rid], x[rid]), *restrict(b[rid], e[rid], z))
            )
            ok = v[j] < v[best[r]]
            best[r[ok]] = j[ok]
            live = z > K
            rid, r = rid[live], r[live]
            z = tail[z[live] - 1, e[rid]]
        live = x > K
        a, d, b, e, x, y, rows = (vec[live] for vec in (a, d, b, e, x, y, rows))
        x = tail[x - 1, d]
    return best


def improve(keys, dest, miss, v, holes):
    db = Table(keys)
    count = 0
    v[-1] = np.inf
    for i in range(0, len(keys), 8192):
        r = miss[i : i + 8192].ravel()
        d = dest[i : i + 8192].ravel()
        j = np.flatnonzero(r)
        p = alternatives(r[j], db, v)
        ok = v[p] < v[d[j]]
        d[j[ok]] = p[ok]
        holes[i : i + 8192].ravel()[j[ok]] = 0
        count += ok.sum()
    v[-1] = 0
    log("cuts", count)


def options(keys, dest, miss, v, holes):
    db = Table(keys)
    v[-1] = np.inf
    count = 0
    for i in range(0, len(miss), 4096):
        r = miss[i : i + 4096].ravel()
        d = dest[i : i + 4096].ravel()
        jj = np.flatnonzero(r)
        x, a, y, b = split(r[jj])
        w = d[jj]
        src = w.copy()
        witness = holes[i : i + 4096].ravel()[jj]
        for h in [0, 1]:
            m = length[x]
            for j in range(K, H - 1):
                ok = np.flatnonzero((m > j + 1) & ((a & (1 << j)) == 0))
                if not len(ok):
                    continue
                z = (x[ok] % (4**j)) | ((x[ok] >> (2 * j + 2)) << (2 * j))
                q = (a[ok] % (2**j)) | ((a[ok] >> (j + 1)) << j)
                y0, b0, slots = y[ok], b[ok], ok
                while len(slots):
                    sub = db.find(key(z, q, y0, b0) if h == 0 else key(y0, b0, z, q))
                    keep = v[sub] < v[w[slots]]
                    w[slots[keep]] = sub[keep]
                    witness[slots[keep]] = j + h * H
                    n = length[y0]
                    take = n > K
                    if not np.any(take):
                        break
                    slots, q, z = slots[take], q[take], z[take]
                    y0, b0 = restrict(y0[take], b0[take], tail[n[take] - 1, b0[take]])
            x, a, y, b = y, b, x, a
        count += np.count_nonzero(w != src)
        d[jj] = w
        holes[i : i + 4096].ravel()[jj] = witness
    v[-1] = 0
    log("options", count)


def price(x, d, y, e, ad):
    a, b = length[x], length[y]
    c = (x >> (2 * (a - 1))) & 3
    r = (
        ad * np.bitwise_count(d)
        + 0.25 * a
        + 0.25 * (np.bitwise_count(pm[c, x]).astype(float) - 1)
        + 0.45 * ((occupied(y, e, b) >> c) & 1)
    )
    r[a == K] = 0
    return r


def penalty(k):
    x, d, y, e = split(k)
    p = price(x, d, y, e, 1.4)
    q = price(y, e, x, d, 1.26)
    return np.exp(-np.maximum(p, q) - 0.25 * np.minimum(p, q))


def enlarge(keys, dest, mark, missed, weights, u, v, want):
    n = len(keys)
    group = np.empty(missed.size, np.uint8)
    r = missed.ravel()
    chunks = 8 if n > 550000 else 2 if n > 130000 else 1
    for j in range(0, len(r), 500000):
        k = r[j : j + 500000]
        group[j : j + 500000] = np.where(
            k == 0, 255, (k * L(0x9E3779B97F4A7C15) >> 57) % chunks
        )
    ranked = []
    gains = []
    for b in range(chunks):
        idx = np.flatnonzero(group == b)
        k = r[idx]
        f = u[idx // 12] * weights[mark.ravel()[idx]] * v[dest.ravel()[idx]]
        order = k.argsort(kind="stable")
        k = k[order]
        cuts = np.r_[0, 1 + np.flatnonzero(k[:-1] != k[1:])]
        gain = np.add.reduceat(f[order], cuts)
        k = k[cuts]
        del idx, f, order, cuts
        for j in range(0, len(k), 250000):
            sl = slice(j, j + 250000)
            gain[sl] *= penalty(k[sl])
        t = min(len(gain), 2 * want // chunks)
        ix = np.argpartition(-gain, t - 1)[:t]
        ranked.append(k[ix])
        gains.append(gain[ix])
        del k, gain, ix
    ks, scores = np.concatenate(ranked), np.concatenate(gains)
    add = min(want, np.count_nonzero(scores))
    return np.r_[keys, ks[np.argpartition(-scores, add - 1)[:add]]]


def cover(size, w):
    keys, index = search(size, w)
    d, m, miss = make(keys)
    holes = np.zeros_like(m)
    _, v = power(d, m, w, 26, False)
    improve(keys, d, miss, v, holes)
    _, v = power(d, m, w, 22, False)
    options(keys, d, miss, v, holes)
    _, v = power(d, m, w, 24, False)
    # Also consider cheaper certified projections of an existing key.
    mapping = np.arange(size + 1, dtype=np.int32)
    sub = mapping[:size, None]
    trace = np.zeros(size + 1, np.uint8)
    improve(keys, sub, keys[:, None], v, trace[:size, None])
    options(keys, sub, keys[:, None], v, trace[:size, None])
    for i in range(0, size, 100000):
        sl = slice(i, i + 100000)
        target = d[sl]
        gap = holes[sl]
        next_gap = trace[target]
        apply = (gap == 0) | (next_gap == 0)
        gap[apply] = np.maximum(next_gap[apply], gap[apply])
        target[apply] = mapping[target[apply]]
    improve(keys, d, miss, v, holes)
    return keys, index, d, m, holes


def local_checks():
    """Verify the covering rules on the finite domain of the induction."""
    # At a true corner normalize the northwest value to zero.
    for north, west, same in itertools.product((0, 1), repeat=3):
        now = max(north, west, same)
        if now == west:  # move back in Y
            step = 1
        elif now == north:
            check(now - west == 1)
            step = 0
        else:
            check(north == west == 0 and now == same == 1)
            step = 2
        # A single-side extension with no actual gain cannot have
        # positive estimated gain. A required true drop is preserved.
        for gain, drop in itertools.product((0, 1), repeat=2):
            if step != 2 and gain <= 0:
                check(gain == 0)
                if step == 0 and now - drop <= west:
                    check(drop == 1)
        if step == 2:
            check(now - north == now - west == 1)
    # A future M label cannot occur for free before a retained cut:
    # the competing single extension would have gain at least one.
    for p, q, c in itertools.product(range(16), range(16), range(4)):
        permitted = not ((p | q) & (1 << c))
        if permitted:
            check(p | q != 15)
        if (p | q) == 15:
            check((p >> c) & 1 or (q >> c) & 1)
    # Recompute all 512^2 crossings by absolute scores, not bitwise gains.
    d, e = np.indices((F, F), dtype=np.int32)
    scores = [np.zeros_like(d)]
    for j in range(H):
        scores.append(scores[-1] - ((d >> j) & 1))
    child = scores[-1]
    rebuilt = np.zeros_like(d)
    for j in range(H - 1, -1, -1):
        cur = np.maximum(np.maximum(scores[j], child), scores[j + 1] + ((e >> j) & 1))
        bit = cur - child
        check(np.all((bit == 0) | (bit == 1)))
        rebuilt += bit * (1 << j)
        child = cur
    check(np.all((child == 0) | (child == 1)))
    check(np.array_equal(cross, rebuilt + F * child))
    # Monotone update, and change of relative origin on an M step.
    for delta, gain, same in itertools.product((0, 1), repeat=3):
        v = max(delta, gain, same)
        for inc in range(3):
            args = [delta, gain, same]
            args[inc] += 1
            check(max(args) >= v)
        check(v - delta in (0, 1) and v - gain in (0, 1))
    for n in range(K, H + 2):
        for mask in range(1 << n):
            free = 0
            while free < n and ((mask >> free) & 1) == 0:
                free += 1
            check(common[n, mask] == 4**free)
            # Skipping a zero drop preserves the score before every kept
            # position, including a possible new outer boundary.
            for gap in range(K, n):
                if mask & (1 << gap):
                    continue
                kept = [j for j in range(n) if j != gap]
                cut = mask % (1 << gap) + ((mask >> (gap + 1)) << gap)
                check(
                    all(
                        ((1 << (i + 1)) - 1 & cut).bit_count()
                        == ((1 << (j + 1)) - 1 & mask).bit_count()
                        for i, j in enumerate(kept)
                    )
                )
    perms = list(itertools.permutations(range(4)))
    check(np.all(fuse < 24))
    for n in range(H + 2):
        ii = np.arange(4**n, 2 * 4**n, dtype=U)
        present = np.zeros(len(ii), U)
        for c in range(4):
            equal = np.zeros(len(ii), U)
            for j in range(n):
                equal += (((ii >> (2 * j)) & 3) == c).astype(U) << j
            present += (equal > 0).astype(U) << c
            if n <= H:
                check(np.array_equal(pm[c, ii], equal))
        check(np.array_equal(prefix[ii], present))
        if n > H:
            continue
        check(np.all(length[ii] == n))
        for i, p in enumerate(perms):
            # Check a genuine simultaneous permutation on all words.
            action = np.array([p.index(t) for t in range(4)], U)
            check(sorted(action) == [0, 1, 2, 3])
            expected = np.full(len(ii), 4**n, U)
            for j in range(n):
                expected |= action[(ii >> (2 * j)) & 3] << (2 * j)
            check(np.array_equal(transform[i, ii], expected))
    # The charge table must use exactly the equality patterns of
    # four consecutive letters in newest-to-oldest order.
    recovered = np.zeros(len(freq), np.int64)
    for chars in itertools.product(range(4), repeat=4):
        a, b, c, d = chars
        f = shapeid[a + 4 * b + 16 * c + 64 * d]
        pattern = features[f]
        for i, j in itertools.product(range(4), repeat=2):
            check((chars[i] == chars[j]) == (pattern[i] == pattern[j]))
        recovered[f] += 1
    check(np.array_equal(freq, recovered))
    check(len(freq) == 15 and sum(freq) == 256)
    log("checked local rules")


def omit(x, d, a, gap, side):
    """Apply one witnessed deletion outside the three true letters."""
    use = (gap != 0) & (gap // H == side)
    if np.any(use):
        j = (gap[use] % H).astype(U)
        check(np.all((j >= K) & (j < a[use]) & (((d[use] >> j) & 1) == 0)))
        p = 1 << j
        lo = x[use] & (p * p - 1)
        hi = (x[use] >> (2 * j + 2)) * (p * p)
        x[use] = lo | hi
        d[use] = (d[use] & (p - 1)) | ((d[use] >> (j + 1)) * p)
        a[use] -= 1


def verify_cover(keys, index, dest, marks, holes):
    n = len(keys)
    check(0 <= index < n and dest.shape == marks.shape == holes.shape == (n, 12))
    check(holes.max() < 2 * H and dest.min() >= 0 and dest.max() <= n)
    seed = 4**K
    check(tuple(int(t) for t in split(keys[index])) == (seed, 2**K - 1, seed, 2**K - 1))
    # Reject any malformed input to the finite tables.
    for i in range(0, n, 65536):
        k = keys[i : i + 65536]
        x, d, y, e = split(k)
        for word, bits in [(x, d), (y, e)]:
            a = length[word]
            check(
                np.all(
                    (a >= K)
                    & (a <= H)
                    & (word >= 4**a)
                    & (word < 2 * (4**a))
                    & (bits < 1 << a)
                )
            )
        check(np.array_equal(k, key(x, d, y, e)))
    for i in range(0, n, 32768):
        sl = slice(i, i + 32768)
        expected = np.full_like(marks[sl], 255)
        seen = set()
        # Re-enumerate every source and every one of the 12 labels.
        for col, ix, cat, raw in outgoing(keys[sl]):
            check(col not in seen)
            seen.add(col)
            expected[ix, col] = cat
            t = dest[i + ix, col]
            check(np.all(t < n))
            gap = holes[i + ix, col]
            x, d, a, y, e, b = raw
            omit(x, d, a, gap, 0)
            omit(y, e, b, gap, 1)
            target = keys[t]
            tx, _, ty, _ = split(target)
            r, s = length[tx], length[ty]
            check(np.all((r <= a) & (s <= b)))
            # Both markers, the newest drops and the one shared renaming
            # must match the proposed endpoint. No search table is used.
            actual = key(*restrict(x, d, r), *restrict(y, e, s))
            check(np.array_equal(actual, target))
        check(seen == set(range(12)))
        check(np.array_equal(marks[sl], expected))
        check(np.array_equal(dest[sl] == n, expected == 255))
    log(
        "checked cover",
        n,
        "rows",
        np.count_nonzero(dest != n),
        "edges",
        np.count_nonzero(holes),
        "marked skips",
    )


def certify(d, m, v, cost, alpha, bound):
    check(alpha > 1 and max(cost) * 4 <= 1 and min(cost) > 0)
    scale = 10**9
    values = cost + [x * y * alpha for x in cost for y in cost]
    ceil = [-(-x.numerator * scale // x.denominator) for x in values]
    cap = 2**31
    check(12 * max(ceil) * cap < 2**63 and cap * scale < 2**63)
    price = np.zeros(256, np.int64)
    price[: len(ceil)] = ceil
    vec = np.rint(cap * v / v.max()).astype(np.int64)
    check(vec[-1] == 0 and 0 < vec[:-1].min() and vec.max() <= cap)
    slack = 2**63
    n = len(d)
    for i in range(0, n, 65536):
        sl = slice(i, min(i + 65536, n))
        rhs = (price[m[sl]] * vec[d[sl]]).sum(axis=1)
        slack = min(slack, int((vec[sl] * scale - rhs).min()))
    log("minimum integer slack", slack, "min vector", vec[:-1].min())
    check(slack > 0)
    # Integer powers implement the Jensen endpoint comparison after
    # division of the exponents by four.
    product = Fraction(1)
    for count, t in zip(freq, cost):
        check(count % 4 == 0)
        product *= (4 * t) ** (int(count) // 4)
    p, q = bound.numerator, bound.denominator
    # Cross-multiply directly to avoid computing a multi-million-bit gcd.
    check(
        alpha.numerator ** (32 * p) * product.numerator**q
        > alpha.denominator ** (32 * p) * product.denominator**q
    )
    print(json.dumps({"interval": ["0", str(bound)]}))


def main():
    study()
    build()
    local_checks()
    guide = np.array(
        [
            0.185,
            0.177,
            0.171,
            0.166,
            0.166,
            0.161,
            0.158,
            0.156,
            0.152,
            0.148,
            0.148,
            0.153,
            0.147,
            0.148,
            0.148,
        ]
    )
    keys, root, d, m, holes = cover(4250000, coeff(guide, 4.05))
    verify_cover(keys, root, d, m, holes)
    del keys, holes
    alpha = Fraction(3607, 1000)
    cost = [
        Fraction(x, 10**6)
        for x in [
            192246,
            183704,
            178171,
            172473,
            172716,
            168007,
            164708,
            162877,
            158568,
            153605,
            153977,
            160168,
            153597,
            153871,
            154511,
        ]
    ]
    _, v = power(d, m, coeff(np.array(cost, float), float(alpha)), 70, False)
    certify(d, m, v, cost, alpha, Fraction(6743, 10000))


if __name__ == "__main__":
    main()
