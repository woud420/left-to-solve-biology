"""Exact verification of three small tanglegrams."""

import json

WITNESSES = {
    13: (
        [[[0, [[1, 2], 3]], [4, [5, [6, [7, 8]]]]], [[[9, 10], 11], 12]],
        [[[0, 1], 2], [[[3, 4], 5], [[[[6, 7], 8], 9], [10, [11, 12]]]]],
        [11, 7, 2, 5, 8, 12, 3, 9, 0, 6, 1, 4, 10],
    ),
    15: (
        [[[5, [11, 4]], [12, [13, 14]]], [[3, [7, 6]], [[0, [2, 10]], [9, [8, 1]]]]],
        [[[[0, 1], [4, [12, 10]]], [[7, 3], [[11, 6], 8]]], [[13, 2], [[14, 5], 9]]],
        [9, 8, 1, 7, 13, 10, 2, 4, 5, 12, 6, 11, 3, 0, 14],
    ),
    17: (
        [[[[[0, 1], 2], [3, [4, [5, 9]]]], [12, [8, 10]]], [[[6, 11], 7], [13, [[14, 15], 16]]]],
        [[[0, 1], [[2, 3], 4]], [[[5, 6], [[7, 8], [[9, 10], 11]]], [[[12, 13], 14], [15, 16]]]],
        [1, 14, 7, 11, 15, 6, 3, 16, 2, 4, 10, 8, 12, 9, 5, 0, 13],
    ),
}
EXPECTED = {13: 27, 15: 39, 17: 52}


def leaves(tree):
    if isinstance(tree, int):
        return (tree,)
    a, b = tree
    return leaves(a) + leaves(b)


def layouts(tree):
    if isinstance(tree, int):
        yield (tree,)
        return
    a, b = tree
    for left in layouts(a):
        for right in layouts(b):
            yield left + right
            yield right + left


def splits(tree):
    if isinstance(tree, int):
        return ()
    a, b = tree
    pairs = [(i,j) for i in leaves(a) for j in leaves(b)]
    return (pairs,) + splits(a) + splits(b)


def sublayout(tree, rank):
    if isinstance(tree, int):
        return (tree,)
    a, b = tree
    left, right = sublayout(a, rank), sublayout(b, rank)
    crossings = sum(rank[i]>rank[j] for i in left for j in right)
    return left + right if 2*crossings<=len(left)*len(right) else right + left


def minimum(left, right):
    blocks = splits(right)
    n = len(leaves(left))
    best = n*(n-1)//2+1
    chosen = ()
    count = 0
    for order in layouts(left):
        count += 1
        rank = {leaf:i for i,leaf in enumerate(order)}
        total = 0
        for pairs in blocks:
            forwards = sum(rank[i]>rank[j] for i,j in pairs)
            total += min(forwards, len(pairs)-forwards)
        if total < best:
            best, chosen = total, order
    if count != 1 << (n-1) or not chosen:
        raise ArithmeticError("the complete layout space was not covered")
    rank = {leaf:i for i,leaf in enumerate(sublayout(right,{leaf:i for i,leaf in enumerate(chosen)}))}
    direct = sum(rank[a]>rank[b] for i,a in enumerate(chosen) for b in chosen[i+1:])
    if direct != best:
        raise ArithmeticError("the minimizing layout did not realize the certified value")
    return best


def relabel(tree, inverse):
    if isinstance(tree,int):
        return inverse[tree]
    return tuple(relabel(t,inverse) for t in tree)


def main():
    exact = {}
    for n, (left,right,matching) in WITNESSES.items():
        if any(sorted(items)!=list(range(n)) for items in (leaves(left),leaves(right),matching)):
            raise ValueError(f"expected two {n}-leaf trees and a perfect matching")
        right = relabel(right,{value:i for i,value in enumerate(matching)})
        exact[n] = minimum(left,right)
        if exact[n] != EXPECTED[n] or minimum(right,left) != exact[n]:
            raise ArithmeticError("the two complete layout traversals did not reproduce the claim")
        print(f"{n} leaves: {exact[n]} minimum crossings")
    print(json.dumps({"interval":[str(exact[17]),str(exact[17])]}))


if __name__ == "__main__":
    main()
