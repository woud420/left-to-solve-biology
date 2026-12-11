"""Exact minimum crossing number of a digital tanglegram on 4,096 leaves."""
from functools import cache
from math import comb
import json

import numpy as np

LEVELS = 12
LEAVES = 1 << LEVELS


def walsh_column(rows, col):
    return sum(((row & col).bit_count() % 2) << row for row in range(rows))


BASE_COLUMNS = tuple(walsh_column(16, col) ^ shift
                     for shift in (0, 6) for col in range(16))
MIDDLE_SHIFTS = (0, 14904, 14912, 120, 13652, 3948, 3860, 13612)


@cache
def sign_columns(short_depth, long_depth):
    rows, cols = 1 << short_depth, 1 << long_depth
    if rows <= 8:
        return tuple((j % (1 << (rows - 1))) << 1 for j in range(cols))
    if rows == 16:
        assert cols == 128
        return tuple(walsh_column(rows, col) ^ shift
                     for shift in MIDDLE_SHIFTS for col in range(rows))
    assert rows == 32 and cols == 64
    columns = []
    for col in BASE_COLUMNS:
        repeated = sum(3 << (2*row) for row in range(16) if col & (1 << row))
        columns.extend((repeated, repeated ^ 0xAAAAAAAA))
    return tuple(columns)


def switch(p, depth_p, q, depth_q):
    if depth_p > depth_q:
        p, q, depth_p, depth_q = q, p, depth_q, depth_p
    return (sign_columns(depth_p, depth_q)[q] >> p) & 1


def matching():
    partners = []
    for x in range(LEAVES):
        q = 0
        for t in range(LEVELS):
            k = LEVELS - 1 - t
            p = x >> (LEVELS - k)
            value = ((x >> t) & 1) ^ switch(p, k, q, t)
            q = (q << 1) | value
        partners.append(q)
    return partners


def check_prefix_boxes(partners):
    for k in range(LEVELS + 1):
        t = LEVELS - k
        boxes = {(x >> t, y >> k) for x, y in enumerate(partners)}
        assert len(boxes) == LEAVES
    for k in range(LEVELS):
        t = LEVELS - 1 - k
        boxes = {}
        for x, y in enumerate(partners):
            p, q = x >> (t+1), y >> (k+1)
            corner = 2*((x >> t) & 1) + ((y >> k) & 1)
            boxes[p,q] = boxes.get((p,q),0) | (1 << corner)
        assert len(boxes) == LEAVES//2
        for (p, q), corners in boxes.items():
            assert corners == (0b0110 if switch(p,k,q,t) else 0b1001)


def direct_maximum(rows, columns):
    return max(sum(abs(rows-2*(signs ^ col).bit_count()) for col in columns)
               for signs in range(0,1 << rows,2))


def ternary_scores(columns, rows, start, width):
    values = np.array([[1-2*((col >> i) & 1) for col in columns]
                       for i in range(start,start+width)], dtype=np.int8)
    scores = [values[:1] * 0]
    for mask in range(1,1 << width):
        bit = mask & -mask
        row = values[bit.bit_length()-1]
        smaller = scores[mask ^ bit]
        scores.append(np.concatenate((smaller + row, smaller - row)))
    assert len(scores) == 1 << width and start + width <= rows
    return scores


def tensor_maximum(columns, rows):
    half = rows//2
    low = ternary_scores(columns, rows, 0, half)
    high = ternary_scores(columns, rows, half, half)
    maxima = np.empty((len(low),len(high)), dtype=np.int16)
    for i, lower in enumerate(low):
        for j, upper in enumerate(high):
            scores = lower[:,None,:] + upper[None,:,:]
            maxima[i,j] = np.abs(scores).sum(axis=2, dtype=np.int16).max()
    complement = maxima[::-1,::-1]
    return 2*int((maxima + complement).max())


def perfect_newick(start, n):
    if n == 1:
        return str(start)
    half = n//2
    return f"({perfect_newick(start,half)},{perfect_newick(start+half,half)})"


def main():
    assert tensor_maximum((0,2),2) == direct_maximum(4,(0,10,12,6))
    partners = matching()
    check_prefix_boxes(partners)
    maxima = []
    for d in range(LEVELS//2):
        columns = sign_columns(d, LEVELS-1-d)
        if d == 5:
            value = tensor_maximum(BASE_COLUMNS, 16)
        else:
            value = direct_maximum(1 << d, columns)
        maxima.append(value)
    remaining = comb(LEAVES,2)-2*sum(maxima)
    assert remaining > 0 and remaining % 2 == 0
    answer = remaining//2
    assert maxima == [2048, 1024, 768, 560, 424, 320] and answer == 4188136
    tree = perfect_newick(0, LEAVES) + ";"
    print(json.dumps({"L":tree, "R":tree, "matching":partners,
                      "leaves":LEAVES, "one_side_block_maxima":maxima}))
    print(json.dumps({"interval":[str(answer),str(answer)]}))


if __name__ == "__main__":
    main()
