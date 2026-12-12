"""Upper bound via overlapping strips of fourteen rows. See README.md."""

from array import array
from collections import deque
from fractions import Fraction as F
from math import prod

import numpy as np


def need(ok):
    if not ok:
        raise ArithmeticError("check failed")


UPPER = "4.177"
W = 14
M = W - 2
weighted = tuple(
    F(x) / 1000000 for x in [214500, 234600, 241100, 244100, 245400, 245800]
)
b = F(265960, 1000000)
z = (F(1),) + weighted + weighted[::-1] + (F(1),)
a, g, e, p1, p2, u1, u2, b1, b2, bb = (
    F(x) / 1000000
    for x in [
        1350000,
        332400,
        381000,
        764000,
        787000,
        840000,
        840000,
        891000,
        947000,
        840000,
    ]
)
pr = (F(1), p1, p2, b1, b2, bb)
un = (F(1), u1, u2, b1, b2, bb)
h = (F(1), a, g, e, a * p1 * u1, a * p2 * u2, a * b1, a * b2, a * bb, b1, b2, bb)
weights = z + tuple(r * s for r in h for s in z[:2])
mult = np.array(weights, dtype=float)
B = 25
U = 1 << 44


def up(v):
    need(isinstance(v, F) and 0 <= v <= 2)
    return -((-v.numerator << B) // v.denominator)


integers = np.array([up(v) for v in weights], dtype=np.int64)


def shape_change(row, j, option):
    s, p = option % 2, option // 2
    if not any(row) and j == M - 1 and option == 0:
        return False
    cells = (
        [(0, s), (1, p)]
        if j == 0
        else [(W - 2, p), (W - 1, s)]
        if j == M - 1
        else [(j + 1, s)]
    )
    # Zero means empty. Positive labels are connected components of the processed part.
    labels = list(row)
    for ix, (k, y) in enumerate(cells):
        old = labels[k]
        if not y:
            labels[k] = 0
            if old and old not in labels:
                if any(labels) or any(value for i, value in cells[ix + 1 :]):
                    return False
                return None
        else:
            below = labels[k - 1] if k else 0
            if below and old and below != old:
                labels = [below if c == old else c for c in labels]
            labels[k] = below or old or max(labels) + 1
    names = {0: 0}
    return bytes(names.setdefault(c, len(names)) for c in labels)


def geometry():
    states = [{} for j in range(M)]
    need(array("i").itemsize == 4)
    rows = [array("i") for j in range(M)]
    meta = [bytearray() for j in range(M)]
    todo = deque()

    def add(j, row):
        if row not in states[j]:
            states[j][row] = len(states[j])
            todo.append((j, row))

            def status(s, p):
                return 3 if s else 2 if p else 1

            meta[j].append(
                status(row[0], row[1]) + 4 * status(row[-1], row[-2]) if any(row) else 0
            )
        return states[j][row]

    add(0, bytes(W))
    # In each layer, the FIFO order is the order of insertion into its state table.
    while todo:
        j, row = todo.popleft()
        k = (j + 1) % M
        opts = 4 if j in (0, M - 1) else 2
        hits = []
        for opt in range(opts):
            new = shape_change(row, j, opt)
            hits.append(-2 if new is False else -1 if new is None else add(k, new))
        need(states[j][row] * opts == len(rows[j]))
        rows[j].extend(hits)
    return meta, rows


def tags(f, s, p):
    # Return the next flag and an index in h. The caller also charges z[1] when p=1.
    # Active flags 14,15 denote run lengths 1 and >=2. After a run, flags 8,9
    # remember one vacant seam site and 10..13 remember two. All other vacancy
    # flags encode the last three bits of the neighboring row, newest bit low.
    if s:
        if f >= 14:
            return 15, 2 if f == 14 else 3
        if f >= 10:
            return 14, 5
        if f >= 8:
            return 14, 4
        return 14, 5 + f // 2 if f // 2 else 1
    if f >= 14:
        return 8 + p, 0
    if f >= 10:
        q = f % 2 + 2 * p
        return (f - 10) * 2 + p, 8 + q if q else 0
    if f >= 8:
        return (f - 8) * 2 + 10 + p, 0
    return (2 * f + p) % 8, 0


def flags(s, p):
    p = int(bool(p))
    return [14, 15] if s else [p, p + 2, p + 4, p + 6, p + 8, p + 10, p + 12]


def flagtable():
    transition = np.empty((4, 16, 2), np.int32)
    for q in range(4):
        s, p = q % 2, q // 2
        for f in range(16):
            r, k = tags(f, s, p)
            transition[q, f] = (flags(s, p).index(r), W + 2 * k + p)
    return transition


def codesig():
    lookup = [[0], flags(0, 0), flags(0, 1), flags(1, 0)]
    fr = np.zeros((16, 49), np.uint8)
    tr = fr.copy()
    tc = np.zeros(16, np.int32)
    widths = np.zeros(16, np.int32)
    for h in range(16):
        f, g = lookup[h % 4], lookup[h // 4]
        n = len(f) * len(g)
        fr[h, :n] = [a for a in f for _ in g]
        tr[h, :n] = [b for _ in f for b in g]
        tc[h] = len(g)
        widths[h] = n
    return fr, tr, tc, widths


class Domain:
    def __init__(self, geom):
        fr, tr, tc, widths = codesig()
        sig = np.frombuffer(geom, np.uint8)
        cnt = widths[sig]
        need(0 < int(cnt.sum(dtype=np.int64)) < 1 << 28)
        self.ptr = np.r_[np.zeros(1, np.int32), np.cumsum(cnt, dtype=np.int32)]
        self.n = int(self.ptr[-1])
        self.tr = tc[sig]
        self.i = np.repeat(np.arange(len(cnt), dtype=np.int32), cnt)
        self.d = np.arange(self.n, dtype=np.int32) - self.ptr[self.i]
        ext = sig[self.i]
        self.f = fr[ext, self.d]
        self.b = tr[ext, self.d]


class Packed:
    def __init__(self, j, L, H, rows):
        # Interior transfers leave both seam histories alone. Store the offsets as bytes.
        self.count = np.diff(L.ptr)
        self.paths = []
        for q, dst in enumerate(rows):
            ok = dst >= 0
            need(
                (
                    (np.diff(H.ptr)[dst[ok]] == self.count[ok]) | (self.count[ok] == 1)
                ).all()
            )
            base = np.where(ok, H.ptr[dst], H.n - dst - 1)
            offset = np.where(ok[L.i], L.d, 0).astype(np.uint8)
            self.paths.append((base, offset, 0 if not q else j + 1))

    def __iter__(self):
        for base, offset, tag in self.paths:
            idx = np.repeat(base, self.count)
            idx += offset
            yield idx, tag


class Kernel:
    def __init__(self, j, edges, L, H):
        self.src = L.n
        self.dst = H.n
        self.steps = []
        self.f = L.f
        self.force = []
        table = flagtable()
        rows = np.frombuffer(edges, np.int32).reshape(len(L.tr), -1).T
        if j and j != M - 1:
            self.steps = Packed(j, L, H, rows)
            return
        for q, r in enumerate(rows):
            dst = r[L.i]
            if j == 0:
                nr, c = table[q, L.f].T
                offset = L.d % L.tr[L.i]
                out = H.ptr[dst] + nr * H.tr[dst] + offset
                if q % 2:
                    need((dst != -1).all())
                    # The distinguished run always writes the active flag 14, first in its block.
                    self.force.append(np.where(dst >= 0, H.ptr[dst] + offset, H.n + 1))
            else:
                nr, c = table[q, L.b].T
                out = H.ptr[dst] + L.d // L.tr[L.i] * H.tr[dst] + nr
            out[dst == -1] = H.n
            out[dst == -2] = H.n + 1
            need((out >= 0).all() and (out <= H.n + 1).all())
            need((c >= 0).all() and (c < len(weights)).all() and len(weights) <= 256)
            self.steps.append((out, c.astype(np.uint8)))


def build():
    shapes, edges = geometry()
    print("Frontier partitions", sum(map(len, shapes)))
    graph = []
    L = Domain(shapes[0])
    for j in range(M):
        H = Domain(shapes[(j + 1) % M])
        graph.append(Kernel(j, edges[j], L, H))
        L = H
    print("States including seam histories", sum(op.src for op in graph))
    return graph


def fp_update(graph, data, forward):
    x = data
    for q in range(M):
        op = graph[q if forward else -q]
        if forward:
            y = np.zeros(op.dst + 2, dtype=np.float64)
            for idx, tag in op.steps:
                y += np.bincount(idx, weights=x * mult[tag], minlength=op.dst + 2)
            x = y[: op.dst]
        else:
            tail = np.r_[x, 1.0, 0.0]
            x = sum(tail[idx] * mult[tag] for idx, tag in op.steps)
    if forward:
        x[0] += 1
    return x


def ceilmul(v, w):
    # Split the scaled value before multiplying, avoiding a double-width product.
    return (v >> B) * w + (((v & ((1 << B) - 1)) * w + (1 << B) - 1) >> B)


def addto(out, indices, v):
    size = out.size
    cnt = np.bincount(indices, minlength=size + 2)[:size]
    need(int(np.max(out)) + int(np.max(v)) * int(np.max(cnt)) < 2**63)
    good = indices < size
    np.add.at(out, indices[good], v[good])


def checksize(x):
    need(x.dtype == np.int64 and x.min() >= 0 and x.max() < 1 << 58)


def backward(op, x, terminal):
    checksize(x)
    y = np.r_[x, terminal, 0]
    return sum(ceilmul(y[idx], integers[tag]) for idx, tag in op.steps)


def update(graph, v, forward):
    x = v
    for j in range(M):
        op = graph[j if forward else -j]
        if forward:
            checksize(x)
            y = np.zeros(op.dst, np.int64)
            for idx, c in op.steps:
                addto(y, idx, ceilmul(x, integers[c]))
            x = y
        else:
            x = backward(op, x, U)
    if forward:
        checksize(x)
        x[0] += U
    return x


def envelope(graph, forward):
    # Only a proposal until the componentwise integer test below.
    x = np.zeros(graph[0].src if forward else graph[0].dst)
    prev = 0.0
    for i in range(51):
        y = fp_update(graph, x, forward) * 1.000020 + 1.0e-10
        d = y - x
        if i == 50:
            y = y + d * d.sum() / (prev - d.sum())
        prev = d.sum()
        x = y
    v = np.ceil(y * U).astype(np.int64)
    nextv = update(graph, v, forward)
    need((v >= nextv).all())
    print(
        "Prefix" if forward else "Suffix",
        "minimum slack in integer units",
        int((v - nextv).min()),
    )
    return v


def starts(graph, P):
    op = graph[0]
    ii = np.flatnonzero(graph[1].f == 14)
    rev = np.full(op.dst + 2, len(ii) + 1, np.int32)
    rev[ii] = np.arange(len(ii), dtype=np.int32)
    output = np.zeros((6, len(ii)), np.int64)
    checksize(P)
    for p, idx in enumerate(op.force):
        k = (op.steps[2 * p + 1][1].astype(np.int32) - W) // 2
        u = np.where(k == 1, 0, k - 3)
        valid = op.f < 14
        need(((idx == op.dst + 1) | (rev[idx] < len(ii))).all())
        for i in range(6):
            mask = (u == i) & valid
            cost = up(z[p] * (pr[i] if i in (1, 2) else F(1)))
            addto(output[i], rev[idx[mask]], ceilmul(P[mask], cost))
    return output


def allows(c, d, prior):
    if c in (1, 2):
        return d not in (1, 2) and not (prior and d > 2 and (d - 2) & c)
    return not (c > 2 and d in (1, 2) and (c - 2) & d)


def suffix(graph, Q, c):
    op = graph[0]
    checksize(Q)
    y = np.r_[Q, U, 0]
    # Unwind the first right gap backwards. Its class is known by the third column.
    incoming = None
    for d in (2, 1, 0):
        raw = np.zeros(op.src, np.int64)
        valid = (
            (op.f >= 10) & (op.f < 14)
            if d == 2
            else (op.f >= 8) & (op.f < 10)
            if d == 1
            else op.f == 14
        )
        for q, (idx, tag) in enumerate(op.steps):
            p = q // 2
            if q % 2:
                if d and allows(c, d, False):
                    raw += ceilmul(y[idx], up(z[p] * a * pr[d]))
            elif d == 2:
                k = (tag.astype(np.int32) - W) // 2
                gate = np.where(k == 0, 0, k - 6)
                app = np.array([allows(c, u, False) for u in range(6)], bool)
                gate[~valid] = 0
                need(gate.min() >= 0 and gate.max() < 6)
                raw += ceilmul(y[idx], up(z[p])) * app[gate]
            else:
                need(incoming is not None)
                raw += ceilmul(incoming[idx], up(z[p]))
        raw[~valid] = 0
        for j in reversed(range(1, M)):
            raw = backward(graph[j], raw, U)
        checksize(raw)
        incoming = np.r_[raw, U, 0]
    return raw


def restrict(graph):
    # The interior of a marked run needs only states whose bottom flag is 14.
    result = []
    for j, op in enumerate(graph):
        ids = np.flatnonzero(op.f == 14)
        tt = np.flatnonzero(graph[(j + 1) % M].f == 14)
        inv = np.full(op.dst + 2, len(tt) + 1, np.int32)
        inv[tt] = np.arange(len(tt), dtype=np.int32)
        sub = Kernel.__new__(Kernel)
        if j == 0:
            sub.steps = [(inv[idx[ids]], None) for idx in op.force]
        else:
            sub.steps = []
            for idx, tag in op.steps:
                selected = idx[ids]
                converted = inv[selected]
                need(((converted < len(tt)) | (selected == op.dst + 1)).all())
                sub.steps.append((converted, tag if isinstance(tag, int) else tag[ids]))
        result.append(sub)
    return result


def extend(chain, q):
    checksize(q)
    v = np.r_[q, 0, 0]
    x = sum(
        ceilmul(v[idx], up(z[p] * b / e)) for p, (idx, _) in enumerate(chain[0].steps)
    )
    for j in reversed(range(1, M)):
        x = backward(chain[j], x, 0)
    return x


def digits(y):
    checksize(y)
    return [(y >> (20 * i)) & ((1 << 20) - 1) for i in range(3)]


def dot_all(Pdigits, q):
    need(len(q) < 1 << 22)
    out = [0] * 6
    for i, V in enumerate(Pdigits):
        for j, L in enumerate(digits(q)):
            for t, k in enumerate(V @ L):
                out[t] += int(k) << (20 * (i + j))
    return out


def run():
    need(max(integers) < (2 << B) and all(0 < r <= 2 for r in weights))
    graph = build()
    P = envelope(graph, True)
    Q = envelope(graph, False)
    ids = np.flatnonzero(graph[1].f == 14)
    for r in (2, 5):
        need(
            un[r] == un[1]
            and all(allows(r, d, False) == allows(1, d, False) for d in range(6))
        )
    tails = {r: suffix(graph, Q, r)[ids] for r in (0, 1, 3, 4)}
    prices = digits(starts(graph, P))
    chain = restrict(graph)
    del graph, P, Q
    for r, q in tails.items():
        best = 0
        for length in range(1, 101):
            sums = dot_all(prices, q)
            scale = a if length == 1 else a * g / e
            for left in range(6):
                amount = sum(sums[u] for u in range(6) if allows(left, u, True))
                ratio = b * amount / (U * U * scale * pr[left] * un[r])
                best = max(best, ratio)
            more = extend(chain, q)
            if length >= 2 and (more <= q).all():
                break
            q = more
        else:
            raise ArithmeticError("tail")
        need(best < 1)
        print("Right class", r, "tail from length", length, "largest ratio", best)
    need(len(z) == W and z == z[::-1] and z[0] == 1)
    need(b * prod(z) * F(UPPER) ** (W - 1) > 1)
    print('{"interval": ["4.00253", "' + UPPER + '"]}')


if __name__ == "__main__":
    run()
