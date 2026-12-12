"""Exact HSPR distance by nondecreasing move ranks and parent multiplicities."""

import json

import numpy as np

SOURCE = (
    0x003,
    0x00C,
    0x030,
    0x043,
    0x180,
    0x600,
    0x643,
    0x1800,
    0x180C,
    0x1B0,
    0x1E4F,
    0x1FFF,
)
TARGET = (
    0x044,
    0x600,
    0x1800,
    0x180,
    0x030,
    0x003,
    0x1B0,
    0x04C,
    0x603,
    0x184C,
    0x19FC,
    0x1FFF,
)
PATH = (
    (1, 0x002, 0x004),
    (1, 0x004, 0x040),
    (2, 0x008, 0x400),
    (2, 0x400, 0x200),
    (3, 0x020, 0x1000),
    (3, 0x1000, 0x800),
    (4, 0x044, 0x100),
    (4, 0x100, 0x080),
    (5, 0x180, 0x008),
    (5, 0x008, 0x010),
    (5, 0x010, 0x020),
    (6, 0x600, 0x030),
    (6, 0x030, 0x001),
    (6, 0x001, 0x002),
    (11, 0x1B0, 0x04C),
    (8, 0x1800, 0x044),
    (8, 0x044, 0x008),
)


S14 = (
    0x003,
    0x00C,
    0x030,
    0x0C0,
    0x300,
    0xC00,
    0xCC0,
    0x3000,
    0x303,
    0xCCC,
    0x3303,
    0x3FCF,
    0x3FFF,
)
T14 = (
    0x3000,
    0xC00,
    0x300,
    0x00C,
    0x003,
    0x0C0,
    0x303,
    0x030,
    0x3030,
    0xCC0,
    0xCCC,
    0x3333,
    0x3FFF,
)
PATH14 = (
    (1, 0x002, 0x2000),
    (1, 0x2000, 0x1000),
    (2, 0x008, 0x800),
    (2, 0x800, 0x400),
    (3, 0x020, 0x200),
    (3, 0x200, 0x100),
    (4, 0x080, 0x004),
    (4, 0x004, 0x008),
    (5, 0x020, 0x001),
    (5, 0x001, 0x002),
    (6, 0xC00, 0x040),
    (6, 0x040, 0x080),
    (7, 0x00C, 0x300),
    (7, 0x300, 0x003),
    (12, 0x332F, 0x010),
    (11, 0x02C, 0xCC0),
    (9, 0x020, 0x010),
    (8, 0x3000, 0x020),
    (8, 0x020, 0x010),
)


def parents(masks):
    n = len(masks) + 1
    active = {1 << i: i for i in range(n)}
    p = [0] * (2 * n - 2)
    for r, z in enumerate(masks, 1):
        a, b = [x for x in active if x & z]
        assert a | b == z
        p[active.pop(a)] = p[active.pop(b)] = r
        active[z] = n + r - 1
    assert len(active) == 1 and all(p)
    return p


def replay(s, t, path):
    n = len(s) + 1
    p = parents(s)
    for r, cut, dest in path:
        masks = [1 << i for i in range(n)]
        for k in range(1, n):
            a, b = [j for j, x in enumerate(p) if x == k]
            assert a < len(masks) and b < len(masks) and not (masks[a] & masks[b])
            masks.append(masks[a] | masks[b])
        v = n + r - 1
        a = masks.index(cut)
        b = masks.index(dest)
        assert 1 <= r < n - 1 and a < v and b < v and p[a] == r and p[b] > r
        (other,) = [j for j, x in enumerate(p) if x == r and j != a]
        p[other], p[v], p[b] = p[v], p[b], r
    assert p == parents(t)


def digit(x, k):
    return (x >> (4 * k)) & 15


def order(x, mask):
    # Disjoint pairs of digits, each with a spare upper nibble for comparison.
    if not mask:
        return x
    lo = x & mask
    hi = (x >> 4) & mask
    guard = (mask // 15) << 4
    keep = ((hi + guard) - lo) & guard
    delta = (lo ^ hi) & (mask - (keep >> 4) * 15)
    return x ^ delta ^ (delta << 4)


def chunks(y, size=220000):
    for j in range(0, len(y), size):
        yield y[j : j + size]


def generate(x, m, r, mask):
    h = digit(x, m)
    for i in range(m):
        ok = digit(x, i) == r
        if i and digit(mask, i - 1):
            ok &= digit(x, i - 1) != r
        if not ok.any():
            continue
        a = x[ok]
        t = h[ok]
        base = a ^ ((t ^ r) << (4 * i)) ^ (t << (4 * m))
        for j in range(m):
            if i == j:
                continue
            w = digit(a, j)
            take = w != r
            if j and digit(mask, j - 1):
                take &= digit(a, j - 1) != w
            b = base[take]
            y = w[take]
            yield order(b ^ (y << (4 * m)) ^ ((r ^ y) << (4 * j)), mask)


def plausible(x, q, head, fixed, left):
    m = len(q)
    inc = np.zeros(len(x), np.int8)
    dec = np.zeros_like(inc)
    for j, v in enumerate(q):
        a = digit(x, j)
        inc += a < v
        dec += a > v
    mismatch = inc + dec + fixed + (digit(x, m) != head)
    return x[(inc <= left) & (dec <= left) & (mismatch <= 3 * left)]


def lower(s, t, cap):
    n = len(s) + 1
    assert n <= 14
    p = parents(s)
    goal = parents(t)
    pairs = sorted(zip(goal[:n], p[:n]))
    q = [a for a, b in pairs]
    initial = sum(b << (4 * i) for i, (a, b) in enumerate(pairs))
    empty = np.array([], np.uint64)
    starts = {0: np.array([initial], np.uint64)}
    for r in range(1, n - 1):
        m = len(q)
        assert q[:2] == [r, r]
        h = p[n + r - 1]
        head = goal[n + r - 1]
        fixed = sum(a != b for a, b in zip(p[n + r :], goal[n + r :]))
        mask = sum(15 << (4 * i) for i in range(m - 1) if q[i] == q[i + 1])
        after = sorted(q[2:] + [head])
        slot = after.index(head)
        pos = (1 << (4 * slot)) - 1
        mask2 = sum(15 << (4 * i) for i in range(m - 2) if after[i] == after[i + 1])
        seen = empty
        follow = {}
        batches = []
        for cost in range(min(starts), cap + 1):
            if cost in starts:
                batches.append(starts[cost] | (h << (4 * m)))
            if not batches:
                continue
            x = np.unique(np.concatenate(batches))
            batches = []
            if len(seen):
                k = np.searchsorted(seen, x)
                x = x[(k == len(seen)) | (seen[np.minimum(k, len(seen) - 1)] != x)]
                del k
            x = plausible(x, q, head, fixed, cap - cost)
            if not len(x):
                continue
            seen = np.sort(np.concatenate((seen, x)))
            ready = x[(x & 255) == 17 * r]
            if len(ready):
                if m == 3:
                    return cost
                tail = (ready >> 8) & ((1 << (4 * (m - 2))) - 1)
                y = (
                    (tail & pos)
                    | ((tail - (tail & pos)) << 4)
                    | (digit(ready, m) << (4 * slot))
                )
                follow[cost] = np.unique(order(y, mask2))
            if cost < cap:
                for a in chunks(x):
                    y = np.unique(np.concatenate(list(generate(a, m, r, mask))))
                    y = plausible(y, q, head, fixed, cap - cost - 1)
                    if len(y):
                        batches.append(y)
        print(
            "Active leaves",
            m,
            "visited",
            len(seen),
            "matches",
            sum(map(len, follow.values())),
            flush=True,
        )
        if not follow:
            return cap + 1
        starts = follow
        q = after
    raise AssertionError


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    replay(SOURCE, TARGET, PATH)
    d = lower(SOURCE, TARGET, len(PATH) - 1)
    assert d == len(PATH) and d > 3 * (len(SOURCE) - 1) // 2
    print("Verified thirteen leaves", d, flush=True)
    replay(S14, T14, PATH14)
    d = lower(S14, T14, len(PATH14) - 1)
    assert d == len(PATH14) == 19 and d > 3 * (len(S14) - 1) // 2
    print(json.dumps({"interval": [str(d), str(d)]}))
