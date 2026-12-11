"""Exact CTLN graph cover with a one-variable shifted stability test."""

import json
from collections import Counter, deque
from fractions import Fraction
from functools import cache
from itertools import combinations, pairwise, permutations
from math import comb, lcm

import numpy as np

BITS = np.arange(256, dtype=np.uint16)
COUNTS = np.array([int(x).bit_count() for x in BITS], dtype=np.uint8)
BATCH = 16384
REVERSE = np.array([int(f"{v:08b}"[::-1], 2) for v in range(256)], np.uint8)


class Enumeration:
    def __init__(self, n):
        self.n = n
        self.cap = comb(n, 2) - 1
        self.shifts = 8 * np.arange(n, dtype=np.uint64)
        candidates = BITS[: 1 << n]
        self.rows = [
            [
                candidates[((candidates >> i) & 1 == 0) & (COUNTS[candidates] == d)]
                for d in range(n)
            ]
            for i in range(n)
        ]
        a, b = candidates[:, None], candidates[None, :]
        self.compatible = {}
        for h in range(n):
            for j in range(h + 1, n):
                mask = (1 << n) - 1 - (1 << h) - (1 << j)
                a_b = (a >> j) & 1 != 0
                b_a = (b >> h) & 1 != 0
                dominates = (a_b & ~b_a & (b & mask & ~a == 0)) | (
                    b_a & ~a_b & (a & mask & ~b == 0)
                )
                self.compatible[h, j] = ~dominates

        self.totals = Counter()
        self.buffer = []
        self.length = 0
        self.survivors = []
        self.matrix_rows = ((BITS[:, None] >> np.arange(n)) & 1).astype(np.float32)
        self.eye = np.eye(n, dtype=np.float32)
        self.transform = np.array(
            [
                [comb(k, j) * 2 ** (k - j) if j <= k else 0 for j in range(n)]
                for k in range(n)
            ],
            dtype=np.int32,
        )
        self.ordinary = np.array(
            [
                [comb(n - j, k - j) * 2**j if j <= k else 0 for k in range(n + 1)]
                for j in range(n + 1)
            ],
            dtype=np.int32,
        )
        self.update = np.array(
            [
                [
                    comb(n - j - 1, k - j - 1) * 2**j if j < k else 0
                    for k in range(n + 1)
                ]
                for j in range(n)
            ],
            dtype=np.int32,
        )

    def evaluate(self):
        if not self.length:
            return
        codes = np.concatenate(self.buffer)
        self.buffer.clear()
        self.length = 0
        self.totals["covered"] += len(codes)
        masks = (
            codes.astype("<u8", copy=False).view(np.uint8).reshape(-1, 8)[:, : self.n]
        )
        self.screen(masks)

    def sequences(self, prefix, max_degree, budget, first=None):
        if len(prefix) == self.n:
            if prefix[0] and prefix[0] < sum(x > 0 for x in prefix):
                yield prefix, budget
            return
        choices = range(max_degree + 1) if first is None else [first]
        for d in choices:
            if d <= budget:
                yield from self.sequences((*prefix, d), d, budget - d)

    def prefix_order_flags(self, prefixes, depth, earlier):
        """Order the affected rows before and after a transposition of tied vertices."""
        packed_column = (prefixes >> np.uint64(depth)) & np.uint64(0x0101010101010101)
        destination = REVERSE[
            ((packed_column * np.uint64(0x0102040810204080)) >> np.uint64(56)).astype(
                np.uint8
            )
        ]
        result = []
        for j in earlier:
            source_packed = (prefixes >> np.uint64(j)) & np.uint64(0x0101010101010101)
            source = REVERSE[
                (
                    (source_packed * np.uint64(0x0102040810204080)) >> np.uint64(56)
                ).astype(np.uint8)
            ]
            before = 256 - (1 << (8 - j))
            after = (1 << (7 - j)) - 1
            prefix_larger = (destination & before) > (source & before)
            prefix_equal = (destination & before) == (source & before)
            suffix_good = (destination & after) >= (source & after)
            result.append((j, prefix_larger, prefix_equal, suffix_good))
        return result

    def prepare_options(self, degrees, active, options):
        """One bit per choice of incoming mask for a row of fixed degree."""
        self.option_filters = []
        for depth, raw_options in enumerate(options):
            masks = np.array(raw_options, dtype=np.uint8)
            keys = np.uint64(1) << np.arange(len(masks), dtype=np.uint64)

            def pack(conditions, keys=keys):
                return (conditions * keys).sum(axis=1, dtype=np.uint64)

            links = ((1 << (active - 1)) - 1) & ~((1 << (depth + 1)) - 1)
            descents = masks & ~(masks >> 1) & links
            cuts = pack((BITS[:, None] & descents) == descents)
            good = [pack(self.compatible[j, depth][:, masks]) for j in range(depth)]
            root = None
            if depth and degrees[0] == degrees[depth]:
                root = pack(self.profile[:, None] >= self.profile[masks])
            comparisons = {}
            for j in range(depth):
                if degrees[j] != degrees[depth]:
                    continue
                toggled = ((masks >> j) & 1) * ((1 << depth) | (1 << j))
                flipped = masks ^ toggled
                comparisons[j] = (
                    pack(BITS[:, None] > flipped),
                    pack(BITS[:, None] >= flipped),
                )
            self.option_filters.append((keys, cuts, good, root, comparisons))

    def search(self, degrees, active, options, depth, prefixes, cuts):
        if depth == active:
            self.buffer.append(prefixes)
            self.length += len(prefixes)
            if self.length >= BATCH:
                self.evaluate()
            return
        columns = prefixes.astype("<u8", copy=False).view(np.uint8).reshape(-1, 8).T
        before = [np.ascontiguousarray(columns[j]) for j in range(depth)]
        keys, cut_ok, pair_ok, root_ok, comparisons = self.option_filters[depth]
        allowed = cut_ok[cuts]
        if root_ok is not None:
            allowed &= root_ok[before[0]]
        for j, previous in enumerate(before):
            allowed &= pair_ok[j][previous]
        if not np.any(allowed):
            return

        for j, earlier_worse, earlier_equal, later_allowed in self.prefix_order_flags(
            prefixes, depth, comparisons
        ):
            strict, inclusive = comparisons[j]
            acceptable = np.where(
                later_allowed, inclusive[before[j]], strict[before[j]]
            )
            # If the earlier comparison is already larger, all options survive.
            allowed &= np.where(
                earlier_worse, keys.sum(), np.where(earlier_equal, acceptable, 0)
            )
        if not np.any(allowed):
            return

        batches, refinements = [], []
        count = 0
        for option, key in zip(options[depth], keys):
            mask = int(option)
            keep = (allowed & key) != 0
            if not np.any(keep):
                continue
            sliced = prefixes[keep] | (np.uint64(mask) << self.shifts[depth])
            batches.append(sliced)
            refinements.append(cuts[keep] | (mask ^ (mask >> 1)))
            count += len(sliced)
            if count >= BATCH:
                self.search(
                    degrees,
                    active,
                    options,
                    depth + 1,
                    np.concatenate(batches),
                    np.concatenate(refinements),
                )
                batches, refinements, count = [], [], 0
        if count:
            self.search(
                degrees,
                active,
                options,
                depth + 1,
                np.concatenate(batches),
                np.concatenate(refinements),
            )

    def process(self, max_degree):
        for degrees, _ in self.sequences((), max_degree, self.cap, max_degree):
            active = sum(x > 0 for x in degrees)
            options = [
                [mask for mask in self.rows[j][degrees[j]] if mask < 1 << active]
                for j in range(active)
            ]
            group_masks = [
                sum(1 << i for i, d in enumerate(degrees) if d == group)
                for group in sorted(set(degrees), reverse=True)
            ]
            self.profile = sum(
                COUNTS[BITS & group].astype(np.uint32) << (4 * i)
                for i, group in enumerate(group_masks)
            )
            cuts = sum(
                1 << j for j in range(active - 1) if degrees[j] != degrees[j + 1]
            )

            self.prepare_options(degrees, active, options)
            self.search(
                degrees,
                active,
                options,
                0,
                np.zeros(1, dtype=np.uint64),
                np.full(1, cuts, dtype=np.uint8),
            )
        self.evaluate()

    def screen(self, masks):
        """Faddeev coefficient matrices, Cramer signs and shifted stability."""

        n = self.n
        A = self.matrix_rows[masks]
        krows = len(A)
        det = np.ones((krows, n + 1), np.int32)
        adj = np.ones((krows, n, n), np.int32)
        # These are integer products. The minor bound in README keeps them below 2**24.
        C = A
        for k in range(1, n + 1):
            if k > 1:
                C = A @ C
            tr = np.trace(C, axis1=1, axis2=2).astype(np.int32)
            c = tr // k
            if np.any(c * k != tr):
                raise ArithmeticError("inexact Faddeev step")
            det[:, k] = c
            if k < n:
                C = c.astype(np.float32)[:, None, None] * self.eye - C
                adj[:, :, k] = C.sum(axis=2)
        shifted = adj @ self.transform
        valid = ~(shifted.max(axis=2) <= 0).any(axis=1)
        self.totals["cramer"] += int(valid.sum())
        if not np.any(valid):
            return
        a = det[valid] @ self.ordinary
        b = adj[valid].sum(axis=1, dtype=np.int32) @ self.update
        ok = ~((a <= 0) & (b <= 0)).any(axis=1)
        self.totals["char"] += int(ok.sum())
        if not ok.any():
            return
        a = a[ok].astype(np.int64)
        b = b[ok].astype(np.int64)
        if max(abs(a).max(), abs(b).max()) > 15000:
            raise ArithmeticError("coefficient exceeds arithmetic bound")
        rows = masks[valid][ok]
        lo = np.zeros(len(a), dtype=np.int64)
        ld = lo + 1
        hi = ld.copy()
        hd = lo.copy()
        for i in range(2, n + 1):
            x, y = a[:, i], b[:, i]
            new = (y > 0) & (-x * ld > lo * y)
            lo[new] = -x[new]
            ld[new] = y[new]
            new = (y < 0) & (x * hd < -y * hi)
            hi[new] = x[new]
            hd[new] = -y[new]
        ix = lo * hd < hi * ld
        if not ix.any():
            return
        # Homogenize the common open interval of coefficient positivity.
        U = (a[ix] * ld[ix, None] + b[ix] * lo[ix, None]).T
        V = (a[ix] * hd[ix, None] + b[ix] * hi[ix, None]).T
        if np.any(U < 0) or np.any(V < 0):
            raise ArithmeticError("coefficient interval is inconsistent")
        rows = rows[ix]
        self.totals["interval"] += len(rows)
        keep = np.ones(len(rows), dtype=bool)
        if n == 7:
            for i in (2, 3, 4, 5):
                keep &= (
                    (U[i] ** 2 > 3 * U[i - 2] * U[i + 2])
                    | (V[i] ** 2 > 3 * V[i - 2] * V[i + 2])
                    | (
                        2 * U[i] * V[i]
                        > 3 * (U[i - 2] * V[i + 2] + V[i - 2] * U[i + 2])
                    )
                )
            keep &= (
                (U[1] * U[2] > U[0] * U[3])
                | (V[1] * V[2] > V[0] * V[3])
                | (U[1] * V[2] + V[1] * U[2] > U[0] * V[3] + V[0] * U[3])
            )
        self.totals["newton"] += int(keep.sum())
        for row, u, v in zip(
            rows[keep].tolist(), U[:, keep].T.tolist(), V[:, keep].T.tolist()
        ):
            if viable(tuple(u), tuple(v)):
                self.survivors.append(tuple(row))
                self.totals["stability"] += 1


def determinant_forms(u, v):
    n = len(u) - 1
    H = [(a, b) for a, b in zip(u, v)]

    @cache
    def det(rows, cols):
        if not rows:
            return (1,)
        i = rows[-1]
        val = [0] * (1 + len(rows))
        for j, c in enumerate(cols):
            k = 2 * c + 1 - i
            if not 0 <= k <= n:
                continue
            a, b = H[k]
            if (j + len(rows)) % 2 == 0:
                a, b = -a, -b
            for r, m in enumerate(det(rows[:-1], cols[:j] + cols[j + 1 :])):
                val[r] += a * m
                val[r + 1] += b * m
        return tuple(val)

    for k in range(2, n):
        yield det(tuple(range(k)), tuple(range(k)))


def univariate_bernstein(poly):
    k = len(poly) - 1
    scale = lcm(*(comb(k, i) for i in range(k + 1)))
    return tuple(x * (scale // comb(k, i)) for i, x in enumerate(poly))


def halves(form):
    k = len(form)
    row = list(form)
    left = []
    right = []
    for j in range(k - 1, -1, -1):
        left.append(row[0] << j)
        right.append(row[-1] << j)
        row = [a + b for a, b in pairwise(row)]
    return tuple(left), tuple(reversed(right))


def decide(forms, depth=0):
    if any(max(f) <= 0 for f in forms):
        return 0
    rest = [f for f in forms if min(f) < 0]
    if not rest:
        return 1
    if depth >= 40:
        return -1
    left, right = zip(*(halves(f) for f in rest))
    a = decide(left, depth + 1)
    if a == 1:
        return a
    b = decide(right, depth + 1)
    return b if b else a


@cache
def viable(u, v):
    conditions = []
    for det in determinant_forms(u, v):
        if max(det) <= 0:
            return False
        if min(det) < 0:
            conditions.append(univariate_bernstein(det))
    return decide(conditions) != 0


def canonical(rows):
    n = len(rows)
    keys = [
        (row.bit_count(), sum((r >> i) & 1 for r in rows)) for i, row in enumerate(rows)
    ]
    order = sorted(range(n), key=keys.__getitem__)
    ties = [[v for v in order if keys[v] == keys[i]] for i in range(n)]
    distinct = []
    for i in order:
        if ties[i] not in distinct:
            distinct.append(ties[i])

    def visit(group, prefix):
        if group < len(distinct):
            return min(
                visit(group + 1, prefix + suffix)
                for suffix in permutations(distinct[group])
            )
        return tuple(
            sum(((rows[i] >> j) & 1) << k for k, j in enumerate(prefix)) for i in prefix
        )

    return visit(0, ())


def halve(coefficients):
    width = len(coefficients)
    left, right = [0] * width, [0] * width
    layer = list(coefficients)
    for level in range(width):
        shift = width - level - 1
        left[level] = layer[0] << shift
        right[shift] = layer[-1] << shift
        layer = [a + b for a, b in pairwise(layer)]
    return left, right


def shift_by_two(values):
    return [
        sum(values[k] * comb(k, j) * 2 ** (k - j) for k in range(j, len(values)))
        for j in range(len(values))
    ]


def characteristic(rows):
    """Build the coefficients of w det(z I + K), with w=beta-2 and r=w*tau-1."""
    n = len(rows)
    integer_N = np.array(
        [[(row >> j) & 1 for j in range(n)] for row in rows], dtype=np.int64
    )
    identity = np.eye(n, dtype=np.int64)
    C = identity.copy()
    determinant = [1]
    actions = [[1] * n]
    for k in range(1, n + 1):
        product = integer_N @ C
        diagonal = int(np.trace(product))
        if diagonal % k:
            raise ArithmeticError("nonintegral characteristic coefficient")
        C = product - (diagonal // k) * identity
        sign = (-1) ** k
        determinant.append(-sign * (diagonal // k))
        if k < n:
            actions.append([sign * int(value) for value in C.sum(axis=1)])

    coefficients = [{(1, 0): 1}]
    for k in range(1, n + 1):
        ordinary = shift_by_two(
            [determinant[j] * comb(n - j, k - j) for j in range(k + 1)]
        )
        update = shift_by_two(
            [sum(actions[j]) * comb(n - 1 - j, k - 1 - j) for j in range(k)]
        )
        result = {}
        for i, value in enumerate(ordinary):
            if value:
                result[i + 1, 0] = value
        for i, value in enumerate(update):
            if value:
                result[i, 0] = result.get((i, 0), 0) + value
                result[i, 1] = value
        coefficients.append(
            {degree: value for degree, value in result.items() if value}
        )
    permission = [
        {(i, 0): value for i, value in enumerate(shift_by_two(col)) if value}
        for col in zip(*actions)
    ]
    return coefficients, permission


def linear_combination(*terms):
    out = {}
    for scale, poly in terms:
        for deg, value in poly.items():
            out[deg] = out.get(deg, 0) + scale * value
    return {deg: value for deg, value in out.items() if value}


def product(*terms):
    result = {(0, 0): 1}
    for term in terms:
        out = {}
        for (i, j), value in result.items():
            for (k, l), other in term.items():
                out[i + k, j + l] = out.get((i + k, j + l), 0) + value * other
        result = {deg: value for deg, value in out.items() if value}
    return result


def leading_hurwitz(P, order):
    H = [
        [P[2 * j - i + 1] if 0 <= 2 * j - i + 1 < len(P) else {} for j in range(order)]
        for i in range(order)
    ]
    terms = []
    for perm in permutations(range(order)):
        factors = [H[i][j] for i, j in enumerate(perm)]
        if all(factors):
            inversions = sum(a > b for a, b in combinations(perm, 2))
            terms.append(((-1) ** inversions, product(*factors)))
    return linear_combination(*terms)


def bernstein(form):
    if not form:
        return [[0]]
    least_x = min(i for i, j in form)
    least_y = min(j for i, j in form)
    dx, dy = max(i for i, j in form) - least_x, max(j for i, j in form) - least_y
    scale_x = lcm(*(comb(dx, i) for i in range(dx + 1)))
    scale_y = lcm(*(comb(dy, j) for j in range(dy + 1)))
    return [
        [
            form.get((i + least_x, j + least_y), 0)
            * (scale_x // comb(dx, i))
            * (scale_y // comb(dy, j))
            for j in range(dy + 1)
        ]
        for i in range(dx + 1)
    ]


def split(form, axis):
    if len(form) == len(form[0]) == 1:
        return form, form
    if axis == 0:
        left, right = zip(*(halve(column) for column in zip(*form)))
        return list(zip(*left)), list(zip(*right))
    left, right = zip(*(halve(row) for row in form))
    return left, right


def exclude(forms, level_limit=40):
    queue = deque([(forms, 0)])
    visits = 0
    while queue:
        box, level = queue.popleft()
        visits += 1
        if any(max(map(max, coeffs)) <= 0 for coeffs in box):
            continue
        if level >= level_limit or visits > 3000:
            return False
        queue.extend(
            (child, level + 1)
            for child in zip(*(split(coeffs, level % 2) for coeffs in box))
        )
    return True


def hermite_biehler(P):
    if len(P) < 6:
        return []
    odd_discriminant = linear_combination(
        (1, product(P[3], P[3])), (-4, product(P[1], P[5]))
    )
    if len(P) == 6:
        return [odd_discriminant]
    a, b, c, d = P[0], P[2], P[4], P[6]
    return [
        odd_discriminant,
        linear_combination((1, product(b, b)), (-3, product(a, c))),
        linear_combination((1, product(c, c)), (-3, product(b, d))),
        linear_combination(
            (1, product(b, b, c, c)),
            (-4, product(a, c, c, c)),
            (-4, product(b, b, b, d)),
            (-27, product(a, a, d, d)),
            (18, product(a, b, c, d)),
        ),
    ]


def stable_positive_at(rows, epsilon, delta):
    w = delta / epsilon - 1
    tau = 1 / epsilon - 1
    r = w * tau - 1
    if w <= 0 or r <= 0:
        raise ArithmeticError("illegal parameters")
    P, permission = characteristic(rows)

    def evaluate(coeffs):
        return sum(value * w**i * r**j for (i, j), value in coeffs.items())

    if not all(evaluate(poly) > 0 for poly in permission + P[1:]):
        raise ArithmeticError("nonpositive coefficient or permission numerator")
    if not all(evaluate(leading_hurwitz(P, k)) > 0 for k in range(2, len(P) - 1)):
        raise ArithmeticError("nonpositive Hurwitz minor")
    for size in range(1, len(rows) + 1):
        for support in combinations(range(len(rows)), size):
            induced = tuple(
                sum(((rows[i] >> j) & 1) << a for a, j in enumerate(support))
                for i in support
            )
            sub_P, sub_permission = characteristic(induced)
            if any(evaluate(poly) == 0 for poly in sub_permission + [sub_P[-1]]):
                raise ArithmeticError("degenerate witness")


WITNESSES = {
    (8, 8, 24, 48, 33, 22): (Fraction(1, 41), Fraction(16, 615)),
    (8, 8, 24, 48, 34, 22): (Fraction(1, 41), Fraction(16, 615)),
    (8, 12, 24, 48, 33, 21): (Fraction(15, 511), Fraction(480, 15841)),
}


def cubic(a, b, c, d):
    return [
        linear_combination((1, product(b, b)), (-3, product(a, c))),
        linear_combination((1, product(c, c)), (-3, product(b, d))),
        linear_combination(
            (1, product(b, b, c, c)),
            (-4, product(a, c, c, c)),
            (-4, product(b, b, b, d)),
            (-27, product(a, a, d, d)),
            (18, product(a, b, c, d)),
        ),
    ]


def classify(forms, level_limit=48, maxvisits=12000):
    queue = deque([(forms, 0, 0, 0)])
    visits = 0
    while queue:
        box, level, i, j = queue.popleft()
        visits += 1
        if any(max(map(max, f)) <= 0 for f in box):
            continue
        rest = [f for f in box if min(map(min, f)) < 0]
        if not rest:
            a, b = 1 << (1 + (level + 1) // 2), 1 << (1 + level // 2)
            w = Fraction(2 * i + 1, a - 2 * i - 1)
            r = Fraction(2 * j + 1, b - 2 * j - 1)
            eps = w / (w + r + 1)
            return ["works", visits, str(eps), str(eps * (w + 1))]
        if level >= level_limit or visits > maxvisits:
            return ["unknown", visits, i, j, level]
        for side, child in enumerate(zip(*(split(f, level % 2) for f in rest))):
            x, y = (i, 2 * j + side) if level % 2 else (2 * i + side, j)
            queue.append((child, level + 1, x, y))
    return ["excluded", visits]


def classify_graph(rows):
    P, Q = characteristic(rows)
    basic = [bernstein(f) for f in Q + P[1:]]
    if any(max(map(max, f)) <= 0 for f in basic):
        return ["direct"]
    if classify(basic, 8, 300)[0] == "excluded":
        return ["initial"]
    H = [leading_hurwitz(P, j) for j in range(2, len(rows))]
    full = basic + [bernstein(f) for f in H]
    val = classify(full, 28, 800)
    if val[0] == "unknown":
        rest = cubic(*P[::2]) + cubic(*P[1::2])
        val = classify(full + [bernstein(f) for f in rest], 80)
    if val[0] == "works":
        eps, delta = map(Fraction, val[2:])
        stable_positive_at(rows, eps, delta)
    return val


def offset(poly, p, q):
    m = max([i for i, j in poly] or [0])
    out = {}
    for (i, j), x in poly.items():
        for k in range(i + 1):
            out[k, j] = out.get((k, j), 0) + x * comb(i, k) * p ** (i - k) * q ** (
                m - i + k
            )
    return {k: v for k, v in out.items() if v}


def cubic_factor(poly):
    a = [poly.get((i, 0), 0) for i in range(7)]
    b = [1, -2, -3, -1]
    t = [0] * 4
    for i in range(4):
        t[i] = a[i]
        for j in range(4):
            a[i + j] -= b[j] * t[i]
    return t if not any(a) and all(x >= 0 for x in t) else None


SEVEN = (8, 21, 24, 48, 33, 6, 8)
EIGHT = (224, 145, 67, 17, 5, 4, 8, 8)


def stretch(poly, a, b):
    degree = max(i for i, j in poly)
    out = {}
    for (i, j), v in poly.items():
        for u in range(i + 1):
            c = v * comb(i, u) * a ** (i - u) * b**u
            for k in range(degree - i + 1):
                key = (k + u, j)
                out[key] = out.get(key, 0) + c * comb(degree - i, k)
    scale = lcm(*(x.denominator for x in out.values()))
    return {k: int(v * scale) for k, v in out.items() if v}


def check_positive(box, depth=0):
    if min(map(min, box)) > 0:
        return 1
    if depth > 24 or max(map(max, box)) <= 0:
        raise ArithmeticError("interval not proved")
    return sum(check_positive(h, depth + 1) for h in split(box, depth % 2))


def certify_strip(rows, a, b, r):
    P, Q = characteristic(rows)
    if len(rows) == 7 and Q.pop(2) != {
        (0, 0): 5,
        (1, 0): -6,
        (2, 0): -22,
        (3, 0): -19,
        (4, 0): -7,
        (5, 0): -1,
    }:
        raise ArithmeticError("incorrect cubic factorization")
    pieces = []
    for poly in Q + P[1:] + [leading_hurwitz(P, j) for j in range(2, len(rows))]:
        form = stretch(poly, a, b)
        if a > 0 and (
            min(i for i, j in form) != 0
            or max(i for i, j in form) != max(i for i, j in poly)
        ):
            raise ArithmeticError("boundary requires a separate test")
        if a == 0 and max(i for i, j in form) != max(i for i, j in poly):
            raise ArithmeticError("upper boundary requires a separate test")
        if r is not None:
            swapped = {(j, i): v for (i, j), v in form.items()}
            second = stretch(swapped, *map(Fraction, r))
            if min(i for i, j in second) != 0 or max(i for i, j in second) != max(
                i for i, j in swapped
            ):
                raise ArithmeticError("r-boundary requires a separate test")
            form = {(j, i): v for (i, j), v in second.items()}
            if min(i for i, j in form) != 0 or max(i for i, j in form) != max(
                i for i, j in poly
            ):
                raise ArithmeticError("w-boundary requires a separate test")
        pieces.append(check_positive(bernstein(form)))
    return sum(pieces)


def prove_threshold(rows):
    P, Q = characteristic(rows)
    if len(rows) == 7 and any(cubic_factor(f) for f in Q):
        return "cubic"
    bound = (1, 6) if len(rows) == 6 else (3247, 10000)
    forms = []
    for poly in Q + P[1:] + [leading_hurwitz(P, j) for j in range(2, len(rows))]:
        form = bernstein(offset(poly, *bound))
        if max(map(max, form)) <= 0:
            return "fixed sign"
        if min(map(min, form)) < 0:
            forms.append(form)
    if not exclude(forms, level_limit=60):
        raise ArithmeticError(f"unproved upper exclusion {rows}")
    return "subdivision"


def check_small(rows):
    if rows in WITNESSES:
        eps, delta = WITNESSES[rows]
        stable_positive_at(rows, eps, delta)
        return ["works", 0, str(eps), str(delta)]
    P, Q = characteristic(rows)
    forms = [
        bernstein(f)
        for f in Q
        + P[1:]
        + [leading_hurwitz(P, k) for k in range(2, len(rows))]
        + hermite_biehler(P)
    ]
    if not exclude(forms, level_limit=48):
        raise ArithmeticError(f"unresolved small graph {rows}")
    return ["excluded"]


def census(n, representatives):
    result = []
    reasons = Counter()
    for rows in representatives:
        outcome = classify_graph(rows) if n == 7 else check_small(rows)
        if outcome[0] == "unknown":
            raise ArithmeticError(f"unresolved graph {rows}")
        if outcome[0] != "works":
            continue
        if n < 6:
            raise ArithmeticError("smaller witness")
        reasons[prove_threshold(rows)] += 1
        result.append((rows, *outcome[2:]))
    print(
        json.dumps(
            {
                "n": n,
                "orbits_after_filter": len(representatives),
                "permitted_and_stable_orbits": len(result),
                "upper_exclusions": reasons,
                "witnesses": result,
            }
        ),
        flush=True,
    )
    return result


def phase_boundary():
    cubic = lambda w: 1 - 2 * w - 3 * w * w - w**3
    low, high = Fraction(".32471795724474"), Fraction(".32471795724475")
    if not cubic(low) > 0 > cubic(high):
        raise ArithmeticError("cubic isolator failed")
    for rows, a, b, r in [
        (SEVEN, 0, ".32472", None),
        (EIGHT, ".3247", ".703", None),
        (EIGHT, ".703", ".75", (".18", ".25")),
    ]:
        pieces = certify_strip(rows, Fraction(a), Fraction(b), r)
        print(
            json.dumps(
                {"order": len(rows), "w_test": [a, b], "r_test": r, "pieces": pieces}
            )
        )


def main():
    sizes = {}
    for n in range(2, 8):
        work = Enumeration(n)
        for top in range(1, n):
            work.process(top)
        print(json.dumps({"order": n, "counts": work.totals}), flush=True)
        survivors = sorted({canonical(r) for r in work.survivors})
        sizes[n] = census(n, survivors)
    if len(sizes[7]) != 124:
        raise ArithmeticError("seven-neuron census mismatch")
    if {x[0] for x in sizes[6]} != set(WITNESSES) or canonical(SEVEN) not in {
        x[0] for x in sizes[7]
    }:
        raise ArithmeticError("missing control graph")
    phase_boundary()
    minimum = min(n for n in sizes if sizes[n])
    print(json.dumps({"interval": [str(minimum)] * 2}))


if __name__ == "__main__":
    main()
