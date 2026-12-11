"""Exact crossing counts for a new 64-leaf tanglegram and 13- and 15-leaf witnesses."""
import json
from math import comb

# The 13-leaf witness was found by rotations and permutation-search.
WITNESS_13 = ([[[0, [[1, 2], 3]], [4, [5, [6, [7, 8]]]]], [[[9, 10], 11], 12]], [[[0, 1], 2], [[[3, 4], 5], [[[[6, 7], 8], 9], [10, [11, 12]]]]], [11, 7, 2, 5, 8, 12, 3, 9, 0, 6, 1, 4, 10])


# Jeremy Fo's 32-leaf witness from Left to Solve biology PR #16.
MATCH_32 = (
    30, 6, 11, 19, 12, 23, 3, 24, 28, 5, 20, 15, 8, 17, 1, 27,
    14, 25, 7, 18, 21, 2, 9, 29, 4, 16, 13, 26, 0, 22, 10, 31,
)


WITNESS_15 = ([[[5, [11, 4]], [12, [13, 14]]], [[3, [7, 6]], [[0, [2, 10]], [9, [8, 1]]]]], [[[[0, 1], [4, [12, 10]]], [[7, 3], [[11, 6], 8]]], [[13, 2], [[14, 5], 9]]], [9, 8, 1, 7, 13, 10, 2, 4, 5, 12, 6, 11, 3, 0, 14])


def balanced(start, end):
    if end - start == 1:
        return start
    middle = (start + end) // 2
    return balanced(start, middle), balanced(middle, end)


def pairs_by_ancestor(tree):
    """Return the baseline-order sign and LCA index for each ordered pair."""
    index = {}
    ids = {}

    def visit(node, path):
        if isinstance(node, int):
            return [node]
        ids[path] = len(ids)
        left = visit(node[0], path + (0,))
        right = visit(node[1], path + (1,))
        for a in left:
            for b in right:
                index[a, b] = ids[path], 1
                index[b, a] = ids[path], -1
        return left + right

    return visit(tree, ()), index, ids


def crossing_matrix(left, right, matching):
    n = len(matching)
    left_leaves, lpairs, lids = pairs_by_ancestor(left)
    right_leaves, rpairs, rids = pairs_by_ancestor(right)
    if any(sorted(group) != list(range(n)) for group in (left_leaves, right_leaves, matching)):
        raise ValueError("expected two binary trees on the same number of matched leaves")
    if len(lids) != n-1 or len(rids) != n-1:
        raise ValueError("expected full binary trees")
    matrix = [[0] * (n-1) for _ in range(n-1)]
    for i in range(n):
        for j in range(i+1, n):
            a, x = lpairs[i, j]
            b, y = rpairs[matching[i], matching[j]]
            matrix[a][b] += x*y
    return matrix, lids, rids


def max_signed_sum(matrix):
    """Maximize x^T M y exactly, restoring a sign for every eliminated vertex."""
    matrix = [row[:] for row in matrix]
    rows = list(range(len(matrix)))
    columns = rows[:]
    eliminated = []
    forced = 0
    while True:
        old_size = len(rows) + len(columns)
        for i in rows[:]:
            entries = [(j, matrix[i][j]) for j in columns if matrix[i][j]]
            if len(entries) <= 1:
                j, score = entries[0] if entries else (-1, 0)
                eliminated.append((0, i, j, score))
                rows.remove(i)
                forced += abs(score)
        for j in columns[:]:
            entries = [(i, matrix[i][j]) for i in rows if matrix[i][j]]
            if len(entries) <= 1:
                i, score = entries[0] if entries else (-1, 0)
                eliminated.append((1, j, i, score))
                columns.remove(j)
                forced += abs(score)
        if old_size == len(rows) + len(columns):
            break

    left, right = [1] * len(matrix), [1] * len(matrix)
    best = 0
    if rows:
        reduced = [[matrix[i][j] for j in columns] for i in rows]
        values = [sum(col) for col in zip(*reduced)]
        directions = [1] * len(rows)
        best = -1
        for step in range(1 << (len(rows)-1)):
            if step:
                changed = (step & -step).bit_length()
                directions[changed] *= -1
                shift = 2 * directions[changed]
                values = [value + shift * element for value, element in zip(values, reduced[changed])]
            score = sum(map(abs, values))
            if score > best:
                best = score
                for i, sign in zip(rows, directions):
                    left[i] = sign
                for j, value in zip(columns, values):
                    right[j] = 1 if value >= 0 else -1

    signs = left, right
    for axis, i, j, coefficient in reversed(eliminated):
        signs[axis][i] = 1 if not coefficient else (1 if coefficient > 0 else -1) * signs[1-axis][j]
    return forced + best, left, right


def leaf_layout(tree, signs, ids, path=()):
    if isinstance(tree, int):
        return [tree]
    a = leaf_layout(tree[0], signs, ids, path + (0,))
    b = leaf_layout(tree[1], signs, ids, path + (1,))
    return a+b if signs[ids[path]] > 0 else b+a


def count_crossings(left, right, matching):
    position = {leaf:i for i, leaf in enumerate(right)}
    order = [position[matching[i]] for i in left]
    return sum(x > y for j, y in enumerate(order) for x in order[:j])


def exact_crossing(tanglegram):
    left, right, matching = tanglegram
    matrix, left_ids, right_ids = crossing_matrix(left, right, matching)
    norm, ls, rs = max_signed_sum(matrix)
    numerator = comb(len(matching),2) - norm
    if numerator < 0 or numerator % 2:
        raise ArithmeticError("inconsistent signed crossing count")
    best_left = leaf_layout(left, ls, left_ids)
    best_right = leaf_layout(right, rs, right_ids)
    value = numerator//2
    if count_crossings(best_left, best_right, matching) != value:
        raise ArithmeticError("direct crossing count disagrees with the signed optimum")
    return value, best_left, best_right


def substitute(tree, on_leaf):
    if isinstance(tree, int):
        return on_leaf(tree)
    return tuple(substitute(child, on_leaf) for child in tree)


def crossed_substitution(a, b):
    """Left tree ordered by A then B, right tree by B then A."""
    al, ar, am = a
    bl, br, bm = b
    r, m = len(am), len(bm)
    left = substitute(al, lambda x: substitute(bl, lambda y: x*m+y))
    right = substitute(br, lambda y: substitute(ar, lambda x: y*r+x))
    matching = [bm[y]*r + am[x] for x in range(r) for y in range(m)]
    return left, right, matching


def leaf_paths(tree, path=()):
    if isinstance(tree, int):
        return {tree: path}
    return leaf_paths(tree[0], path + (0,)) | leaf_paths(tree[1], path + (1,))


def verify_product_matrix(a, b, product):
    a_matrix, a_left_ids, a_right_ids = crossing_matrix(*a)
    b_matrix, b_left_ids, b_right_ids = crossing_matrix(*b)
    actual, product_left_ids, product_right_ids = crossing_matrix(*product)
    expected = [[0] * len(actual) for _ in actual]
    for prefix in leaf_paths(b[1]).values():
        for left_path, i in a_left_ids.items():
            for right_path, j in a_right_ids.items():
                expected[product_left_ids[left_path]][product_right_ids[prefix+right_path]] = a_matrix[i][j]
    for prefix in leaf_paths(a[0]).values():
        for left_path, i in b_left_ids.items():
            for right_path, j in b_right_ids.items():
                expected[product_left_ids[prefix+left_path]][product_right_ids[right_path]] = b_matrix[i][j]
    if actual != expected:
        raise ArithmeticError("the explicit product does not have the factor crossing matrices")


def certify():
    small = ((0,1),(0,1),(0,1))
    full = balanced(0,32)
    base = full, full, MATCH_32
    ca, al, ar = exact_crossing(small)
    cb, bl, br = exact_crossing(base)
    if (ca, cb) != (0, 220):
        raise ArithmeticError("the previously reported base optimum did not reproduce")

    left, right, matching = crossed_substitution(small, base)
    verify_product_matrix(small, base, (left, right, matching))
    r, m = len(al), len(bl)
    # The partition identity in the README gives a lower bound for every
    # layout; choosing both optimal factor layouts gives equality.
    value = r*cb + m*ca + comb(r,2)*comb(m,2)
    attaining_left = [x*m+y for x in al for y in bl]
    attaining_right = [y*r+x for y in br for x in ar]
    if count_crossings(attaining_left, attaining_right, matching) != value:
        raise ArithmeticError("the explicitly composed layout did not attain the lower bound")
    independent = exact_crossing(WITNESS_13)[0]
    order15 = exact_crossing(WITNESS_15)[0]
    if order15 != 39:
        raise ArithmeticError("the fifteen-leaf witness did not reproduce")
    if independent < 27:
        raise ArithmeticError("the smaller witness did not improve the open contribution")
    print(json.dumps({"order": 64, "left": left, "right": right, "matching": matching}))
    print("This 64-leaf tanglegram has exactly", value, "crossings in its optimal layout.")
    print("The separate 13-leaf witness has exactly", independent, "crossings.")
    print("The separate 15-leaf witness has exactly", order15, "crossings.")
    print(json.dumps({"interval": [str(value), str(value)]}))


if __name__ == "__main__":
    certify()
