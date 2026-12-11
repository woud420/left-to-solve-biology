"""Construct and check an explicit 1,024-leaf tanglegram."""
from functools import cache
from math import comb
import json

LEVELS = 10
LEAVES = 1 << LEVELS
TWISTS = {8: (0, 2, 4, 6, 8, 10, 12, 14), 16: (0, 6)}


@cache
def sign_columns(short_depth, long_depth):
    rows, cols = 1 << short_depth, 1 << long_depth
    if short_depth <= 2:
        return tuple((j % (1 << (rows-1))) << 1 for j in range(cols))
    walsh = tuple(sum(((i & j).bit_count() % 2) << i for i in range(rows))
                  for j in range(rows))
    columns = tuple(mask ^ column for mask in TWISTS[rows] for column in walsh)
    assert len(columns) == cols
    return columns


def switch(p, depth_p, q, depth_q):
    if depth_p > depth_q:
        p, q, depth_p, depth_q = q, p, depth_q, depth_p
    return (sign_columns(depth_p, depth_q)[q] >> p) & 1


def matching():
    partners = []
    for x in range(LEAVES):
        q = 0
        for depth_q in range(LEVELS):
            depth_p = LEVELS-1-depth_q
            p = x >> (LEVELS-depth_p)
            bit = ((x >> depth_q) & 1) ^ switch(p, depth_p, q, depth_q)
            q = (q << 1) | bit
        partners.append(q)
    assert sorted(partners) == list(range(LEAVES))
    return partners


def verify_blocks(partners):
    entries = {}
    for i in range(LEAVES):
        r = partners[i]
        for j in range(i+1, LEAVES):
            s = partners[j]
            shift_left = (i ^ j).bit_length()
            shift_right = (r ^ s).bit_length()
            key = (LEVELS-shift_left, LEVELS-shift_right, i >> shift_left, r >> shift_right)
            entries[key] = entries.get(key, 0) + (1 if r < s else -1)
    nonzero = 0
    for (depth_p, depth_q, p, q),actual in entries.items():
        if depth_p+depth_q != LEVELS-1:
            assert actual == 0
            continue
        assert actual == 1-2*switch(p, depth_p, q, depth_q)
        nonzero += 1
    assert nonzero == LEVELS*(LEAVES//2)


def block_maximum(a, b):
    columns = sign_columns(a, b)
    rows = 1 << a
    # A simultaneous inversion of all row signs does not change the optimum.
    return max(sum(abs(rows-2*(signs ^ col).bit_count()) for col in columns)
               for signs in range(0, 1 << rows, 2))


def main():
    verify_blocks(matching())
    values = []
    for k in range(LEVELS):
        t = LEVELS-1-k
        values.append(block_maximum(min(k,t), max(k,t)))
    remaining = comb(LEAVES,2)-sum(values)
    assert remaining >= 0 and remaining % 2 == 0
    crossings = remaining//2
    assert crossings == 260672
    print(json.dumps({"leaves":LEAVES, "signed_block_maxima":values}))
    print(json.dumps({"interval":[str(crossings),str(crossings)]}))


if __name__ == "__main__":
    main()
