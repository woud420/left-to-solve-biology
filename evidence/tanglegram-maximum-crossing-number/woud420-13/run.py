"""Exact maximum after deleting one match from a 128-leaf prefix tanglegram."""

import json
from functools import cache
from itertools import combinations, product
from math import comb

D = 7
N = 1 << D
LABELS = tuple(range(1, N))
DEPTHS = range(D)
MINIMA = (63, 31, 23, 19, 23, 31, 63)


def require(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")


def sign(x, i):
    return 1 - 2 * ((x >> i) & 1)


def prove_square():
    """Exclude conditional score <= 17 for an 8 by 8 block with one zero."""
    masks = range(128)
    score = [7 - 2 * x.bit_count() for x in masks]
    dots = [[abs(8 - 2 * (x ^ y).bit_count()) for x in masks] for y in masks]
    states = [0] * 8

    @cache
    def representatives(groups):
        options = [0]
        for group in groups:
            low = [0]
            while group:
                low.append(low[-1] + (group & -group))
                group &= group - 1
            options = [x + y for x in options for y in low]
        return sorted(options)

    def visit(cols, groups, partial):
        states[len(cols)] += 1
        require(len(cols) < 7)
        for y in representatives(groups):
            if cols and y < cols[-1]:
                continue
            row = dots[y]
            if any(partial[z] + row[z] > 17 for z in masks):
                continue
            finer = tuple(a for g in groups for a in (g & y, g & ~y) if a)
            visit(cols + (y,), finer, [a + b for a, b in zip(partial, row)])

    visit((), (127,), score)
    require(states == [1, 8, 79, 1051, 4187, 10689, 4, 0])
    print("Exclusion counts", states)


def entry(k, i, j):
    # Tables use shorter prefixes as row indices.
    if k > D - 1 - k:
        return entry(D - 1 - k, j, i)
    if i == 0:
        return 0
    if j == 0:
        return 1
    mask = (15, 51, 60, 85, 90, 102, 105)[j - 1] if k == 3 else j // 2
    return (mask >> (i - 1)) & 1


def matching():
    p = []
    for x in range(N):
        y = 0
        for t in DEPTHS:
            k = D - 1 - t
            h = entry(k, x >> (t + 1), y)
            y = 2 * y + (((x >> t) & 1) ^ h)
        p.append(y)
    require(p[0] == 0)
    for k in range(D + 1):
        boxes = {(x >> (D - k), y >> k) for x, y in enumerate(p)}
        require(len(boxes) == N)
    return p


def lca(i, j):
    return (N + i) >> (i ^ j).bit_length()


def coefficients(p):
    A = [[0] * N for _ in range(N)]
    for i, j in combinations(LABELS, 2):
        A[lca(i, j)][lca(p[i], p[j])] += 1 if p[i] < p[j] else -1
    for i, j in product(LABELS, repeat=2):
        k = i.bit_length() - 1
        t = j.bit_length() - 1
        corner = i == 1 << k and j == 1 << t
        if k + t == D - 1:
            expected = 0 if corner else 1 - 2 * entry(k, i - (1 << k), j - (1 << t))
        elif k + t < D - 1 and corner:
            expected = -(1 << (D - 2 - k - t))
        else:
            expected = 0
        require(A[i][j] == expected)
    return A


def conditional(A, k, sigma):
    t = D - 1 - k
    rows = range(1 << k, 2 << k)
    cols = range(1 << t, 2 << t)
    if k > t:
        rows, cols = cols, rows
    best = -N
    for mask in range(1 << (len(rows) - 1)):
        x = [sign(2 * mask, i) for i in range(len(rows))]
        dots = [
            sum(s * (A[j][i] if k > t else A[i][j]) for i, s in zip(rows, x))
            for j in cols
        ]
        val = sigma * dots[0] + sum(abs(a) for a in dots[1:])
        if val > best:
            best = val
            y = [sigma] + [1 if a >= 0 else -1 for a in dots[1:]]
            pair = (y, x) if k > t else (x, y)
    return best, pair


def maximize(A):
    choices = {(k, s): conditional(A, k, s) for k in DEPTHS for s in (-1, 1)}
    require(tuple(choices[k, -1][0] for k in DEPTHS) == MINIMA)
    print(
        "Conditioned block maxima",
        [(choices[k, -1][0], choices[k, 1][0]) for k in DEPTHS],
    )

    def score(x, y):
        outer = sum(
            A[1 << k][1 << t] * sign(x, k) * sign(y, t)
            for k in DEPTHS
            for t in range(D - 1 - k)
        )
        return outer + sum(
            choices[k, sign(x, k) * sign(y, D - 1 - k)][0] for k in DEPTHS
        )

    best, x, y = max((score(x, y), x, y) for x, y in product(range(N), repeat=2))
    require(best == N - 1 - D + sum(MINIMA) == 373)
    left, right = [0] * N, [0] * N
    for k in DEPTHS:
        t = D - 1 - k
        a, b = choices[k, sign(x, k) * sign(y, t)][1]
        scale = sign(x, k) * a[0]
        left[1 << k : 2 << k] = [scale * z for z in a]
        right[1 << t : 2 << t] = [scale * z for z in b]
    require(
        sum(left[i] * A[i][j] * right[j] for i, j in product(LABELS, repeat=2)) == best
    )
    return best, left, right


def walk(signs, node=1):
    if node >= N:
        return [node - N] if node > N else []
    first, second = 2 * node, 2 * node + 1
    if signs[node] < 0:
        first, second = second, first
    return walk(signs, first) + walk(signs, second)


def newick(node=1):
    if node >= N:
        return str(node - N) if node > N else ""
    children = list(filter(None, (newick(2 * node), newick(2 * node + 1))))
    return children[0] if len(children) == 1 else "(" + ",".join(children) + ")"


def main():
    prove_square()
    p = matching()
    best, left, right = maximize(coefficients(p))
    pos = {v: i for i, v in enumerate(walk(right))}
    hits = sum(pos[p[i]] > pos[p[j]] for i, j in combinations(walk(left), 2))
    require(2 * hits + best == comb(N - 1, 2) and hits == 3814)
    tree = newick() + ";"
    print(json.dumps({"L": tree, "R": tree, "matching": [[i, p[i]] for i in LABELS]}))
    print(json.dumps({"interval": [str(hits)] * 2}))


if __name__ == "__main__":
    main()
