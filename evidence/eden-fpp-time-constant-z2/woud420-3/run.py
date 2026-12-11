"""Exact bounds for axial first-passage time on the square lattice."""
from fractions import Fraction
from itertools import product
from math import comb, factorial
import json
import sys
import time

import numpy as np


LENGTH = 15
RADIUS = LENGTH // 2 - 1
X = Fraction(269, 100)
THETA = Fraction(3026027, 1000000)
# The packing is injective on all relative displacements seen in a window.
STEP = np.array([1, -1, 64, -64], dtype=np.int16)


def geometry(codes, length):
    shifts = np.arange(2 * (length - 1), -1, -2, dtype=np.uint64)
    directions = ((codes[:, None] >> shifts) & 3).astype(np.int8)
    vertices = np.zeros((len(codes), length + 1), dtype=np.int16)
    np.cumsum(STEP[directions], axis=1, dtype=np.int16, out=vertices[:, 1:])
    return directions, vertices


def extend(codes, length):
    """Enumerate canonical self-avoiding words in increasing code order."""
    pieces = []
    for start in range(0, len(codes), 32768):
        block = codes[start:start + 32768]
        directions, vertices = geometry(block, length)
        straight_horizontal = (directions < 2).all(axis=1)
        ends = vertices[:, -1]
        legal = np.column_stack([
            ~np.any(vertices == (ends + step)[:, None], axis=1) for step in STEP
        ])
        # Vertical reflection selects the representative whose first vertical step is north.
        legal[straight_horizontal, 3] = False
        children = (block[:, None] << 2) + np.arange(4, dtype=np.uint64)
        pieces.append(children[legal])
    return np.concatenate(pieces)


def eligible(d, p, k):
    opposite = p[:, k] + STEP[d[:, k + 1]]
    turn = (d[:, k] >> 1) != (d[:, k + 1] >> 1)
    nearby = np.any(p[:, k + 2 - RADIUS:k + RADIUS + 1] == opposite[:, None], axis=1)
    return turn & ~nearby


def make_graph():
    codes = np.array([0, 1, 2], dtype=np.uint64)
    for length in range(1, LENGTH):
        codes = extend(codes, length)
    n = len(codes)
    links = np.full((3, n), n, dtype=np.int32)
    features = np.zeros((n, 8), dtype=np.int8)
    mid = LENGTH // 2
    for start in range(0, n, 32768):
        end = min(start + 32768, n)
        word = codes[start:end]
        d, p = geometry(word, LENGTH)
        ks = range(mid-3, mid+3)
        possible = [eligible(d, p, k) for k in ks]
        opposites = [p[:, k] + STEP[d[:, k+1]] for k in ks]
        merge = [possible[k] & possible[k+2] & (opposites[k] == opposites[k+2])
                 for k in range(4)]
        older, newer = possible[2:4]
        merge_in, merge_out = merge[1:3]
        older_end = merge[0] ^ merge_out
        newer_end = merge_in ^ merge[3]
        count = np.zeros(len(word), dtype=np.int16)
        for i in range(mid + 1):
            for j in range(mid + 1, LENGTH + 1):
                span = j - i
                if span < 3 or span % 2 == 0:
                    continue
                distance = np.abs(p[:, i] - p[:, j])
                direct = (distance == 1) | (distance == 64)
                if span > RADIUS:
                    if mid < i + 2:
                        direct &= (p[:, i] + STEP[d[:, i + 1]] != p[:, j])
                    if mid >= j - 2:
                        direct &= (p[:, j] - STEP[d[:, j - 2]] != p[:, i])
                count += direct
        assert count.max() <= 120
        features[start:end] = np.column_stack([
            (d[:, mid] == 0).astype(np.int8) - (d[:, mid] == 1),
            count + older.astype(np.int16) + newer,
            older, newer, merge_in, merge_out, older_end, newer_end,
        ])
        suffix = word & ((1 << (2 * (LENGTH - 1))) - 1)
        # Flip the low bit of each vertical direction to reflect the suffix.
        flip = suffix ^ ((suffix >> 1) & 0x5555555555555555)
        slot = np.zeros(len(word), dtype=np.int8)
        for direction, step in enumerate(STEP):
            rows = np.flatnonzero(~np.any(p == (p[:, -1] + step)[:, None], axis=1))
            child = np.minimum((suffix[rows] << 2) + direction,
                               (flip[rows] << 2) + (direction ^ (direction >> 1)))
            ids = np.searchsorted(codes, child)
            assert np.array_equal(codes[ids], child)
            links[slot[rows], start + rows] = ids
            slot[rows] += 1
    assert n == 3_208_299
    for start in range(0, n, 262144):
        stop = min(n, start + 262144)
        for row in links[:, start:stop]:
            valid = row < n
            next_features = features[row[valid]]
            current = features[start:stop][valid]
            assert np.array_equal(next_features[:, 2], current[:, 3])
            assert np.array_equal(next_features[:, 4], current[:, 5])
            assert np.array_equal(next_features[:, 6], current[:, 7])
    return features, links

N_STATES = 9
ONE, TIME, ONE_MINUS_EXP, EXP = range(4)


def moment(a, b, rate):
    terms = (a, b)
    times = terms.count(TIME)
    shifted = terms.count(EXP)
    differences = terms.count(ONE_MINUS_EXP)
    return sum((-1)**j * comb(differences, j) * factorial(times)
               / (rate + shifted + j)**(times+1) for j in range(differences+1))


def options(old, status, active, endpoint):
    if not active:
        return [(0, ONE)] if status == 0 else []
    if status == 2:
        return [(1, ONE_MINUS_EXP)] if old and endpoint else []
    if status == 1:
        return [(1, ONE)]
    if not endpoint:
        return [(0, ONE), (1, TIME)]
    if old:
        return [(0, ONE)]
    return [(0, ONE), (1, ONE_MINUS_EXP), (2, EXP)]


def matrix(dx, penalty, old, new, merge_in, merge_out, old_end, new_end):
    rate = 1 + THETA + penalty
    tilted = X ** dx
    moments = [[tilted*moment(a,b,rate) for b in range(4)] for a in range(4)]
    table = [[Fraction(0) for _ in range(N_STATES)] for _ in range(N_STATES)]
    for row in range(N_STATES):
        previous, current = row % 3, row // 3
        if current and not merge_in:
            continue
        older = options(True, previous, old, old_end)
        newer = options(False, current, new, new_end)
        for (next_old, a), (next_new, b) in product(older, newer):
            col = next_new + (3*next_old if merge_out else 0)
            table[row][col] += moments[a][b]
    return table


def tables(features):
    dx, penalty, *flags = features.T.astype(np.int16)
    keys = penalty*3 + (dx+1)
    for flag in reversed(flags):
        keys = 2*keys + flag
    types, inverse = np.unique(keys, return_inverse=True)
    coeff = []
    for item in map(int, types):
        flags = [(item >> j) & 1 for j in range(6)]
        dx = (item >> 6) % 3 - 1
        penalty = (item >> 6) // 3
        coeff.append(matrix(dx, penalty, *flags))
    return inverse.astype(np.uint16), coeff


def propose(keys, coeff, links, max_iterations, state=None):
    weights = np.asarray(coeff, dtype=np.float64)
    n = len(keys)
    if state is None:
        v = np.ones((n+1, N_STATES))
        v[n] = 0
    else:
        v = state
    out = np.empty_like(v)
    out[n] = 0
    ratio = float("inf")
    for it in range(1, max_iterations+1):
        assess = (it % 8 == 0 or it == max_iterations)
        if assess:
            ratio = 0.0
        for start in range(0, n, 65536):
            stop = min(start+65536, n)
            ids = links[:, start:stop]
            source = v[ids[0]] + v[ids[1]] + v[ids[2]]
            block = np.einsum("nrc,nc->nr", weights[keys[start:stop]], source)
            out[start:stop] = block
            if assess:
                ratio = max(ratio, np.max(block/v[start:stop]))
        if assess and (it % 32 == 0 or ratio < .999999 or it == max_iterations):
            print(f"iteration {it}, maximum ratio {ratio:.9f}", file=sys.stderr, flush=True)
        if assess and ratio < .999999:
            break
        maximum = out.max()
        v, out = out, v
        v[:n] /= maximum
        v[:n] += 1e-8
    return v, ratio


def check(keys, coeff, links, vectors):
    scale = 1 << 24

    def ceiling(q):
        return -((-q.numerator*scale)//q.denominator)

    upper = np.asarray([[[ceiling(q) for q in col] for col in row] for row in coeff],
                       dtype=np.int64)
    maximum = int(vectors.max())
    assert (3*N_STATES) * maximum * int(upper.max()) < 2**63 and maximum*scale < 2**63
    assert np.all(vectors[-1] == 0) and vectors[:-1].min() > 0
    margin = 2**63 - 1
    for start in range(0, len(keys), 65536):
        stop = min(start+65536, len(keys))
        ids = links[:, start:stop]
        source = vectors[ids[0]] + vectors[ids[1]] + vectors[ids[2]]
        weighted = np.einsum("nrc,nc->nr", upper[keys[start:stop]], source)
        margin = min(margin, int((scale*vectors[start:stop] - weighted).min()))
    if margin <= 0:
        raise ArithmeticError("the proposed vector failed the integer certificate")
    print(f"{N_STATES*len(keys)} strict inequalities, minimum integer slack {margin}",
          file=sys.stderr, flush=True)


Q = Fraction


class Strip:
    def __init__(self, widths, threshold):
        assert sum(widths)<31 and all(2<=w<=10 and w%2==widths[-1]%2 for w in widths)
        assert all(a+2<=b for a,b in zip(widths,widths[1:]))
        assert threshold>=1
        self.threshold = threshold
        self.widths = widths
        self.depth = len(widths)
        self.left = tuple((10-w)//2 for w in widths)
        self.shifts = tuple(sum(widths[:i]) for i in range(len(widths)))
        self.bits = sum(widths)
        self.low = tuple((1<<w)-1 for w in widths)
        self.footprint = tuple(m<<y for m,y in zip(self.low,self.left))
        self.reverse = tuple(np.array([int(format(m,f"0{w}b")[::-1],2)
                                       for m in range(1<<w)],dtype=np.int32) for w in widths)

    def canonical(self, keys):
        reflection = np.zeros_like(keys)
        for table, shift, mask in zip(self.reverse,self.shifts,self.low):
            reflection |= table[(keys>>shift)&mask]<<shift
        return np.minimum(keys,reflection)

    def transitions(self, keys):
        """Yield source row indexes, packed destination keys, and edge rates."""
        columns = [((keys>>shift)&low)<<left for shift,low,left
                   in zip(self.shifts,self.low,self.left)]
        bases = {}
        for move in (-1,0,1):
            base = np.zeros_like(keys)
            for c in range(self.depth-1):
                shifted = (columns[c+1]>>1) if move==1 else (columns[c+1]<<1) if move==-1 else columns[c+1]
                base |= ((shifted&self.footprint[c])>>self.left[c])<<self.shifts[c]
            bases[move] = base
        front = self.depth-1
        for y in range(self.left[front],self.left[front]+self.widths[front]):
            bit = 1<<y
            rows = np.flatnonzero(columns[front]&bit).astype(np.int32)
            if rows.size:
                position = 2*(y-self.left[front])-self.widths[front]+1
                move = int(position>self.threshold)-int(position<-self.threshold)
                next_bit = 1<<(y-move-self.left[front])
                assert next_bit<=self.low[front]
                out = bases[move][rows] | (next_bit<<self.shifts[front])
                yield rows, self.canonical(out), None

        for c,col in enumerate(columns):
            seen = [col<<1,col>>1]
            if c:
                seen.append(columns[c-1])
            if c<front:
                seen.append(columns[c+1])
            candidates = np.bitwise_or.reduce(seen,axis=0)&~col
            for y in range(self.left[c],self.left[c]+self.widths[c]):
                bit = 1<<y
                rows = np.flatnonzero(candidates&bit).astype(np.int32)
                if rows.size:
                    rates = sum(((neighbor[rows]&bit)!=0).astype(np.uint8) for neighbor in seen)
                    out = keys[rows] | ((bit>>self.left[c])<<self.shifts[c])
                    yield rows, self.canonical(out), rates

    def reachable(self):
        occupied = np.zeros(1<<(self.bits-5),dtype=np.uint32)
        seed = (1<<(self.widths[-1]//2))<<self.shifts[-1]
        seed = int(self.canonical(np.array([seed],dtype=np.int32))[0])
        occupied[seed>>5] |= np.uint32(1<<(seed&31))
        blocks = [np.array([seed],dtype=np.int32)]
        wave = blocks
        count = 1
        while wave:
            following = []
            for block in wave:
                for start in range(0,len(block),200_000):
                    cohort = block[start:start+200_000]
                    for _, destinations, _ in self.transitions(cohort):
                        words = destinations >> 5
                        bits = (destinations & 31).astype(np.uint32)
                        novel = np.unique(destinations[((occupied[words] >> bits)&1)==0])
                        if len(novel):
                            np.bitwise_or.at(occupied,novel>>5,
                                            np.left_shift(np.uint32(1),(novel&31).astype(np.uint32)))
                            count += len(novel)
                            following.append(novel)
            blocks.extend(following)
            wave = [np.concatenate(following)] if following else []
        keys = np.concatenate(blocks)
        keys.sort()
        if len(keys)!=count:
            raise ArithmeticError("state indexing does not cover the reachable set")
        rank = np.empty(len(occupied)+1,dtype=np.int32)
        rank[0] = 0
        np.cumsum(np.bitwise_count(occupied),dtype=np.int32,out=rank[1:])
        if int(rank[-1])!=count:
            raise ArithmeticError("state bitmap count disagrees with traversal")
        return keys,occupied,rank

    def generator(self):
        start = time.monotonic()
        keys,occupied,rank = self.reachable()
        n = len(keys)
        print(f"reachable {n} after {time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
        counts = np.zeros(n,dtype=np.int32)
        drift = np.zeros(n,dtype=np.uint8)
        totals = np.zeros_like(drift)
        chunk_size = 180_000
        for first in range(0,n,chunk_size):
            for row,_,rate in self.transitions(keys[first:first+chunk_size]):
                row += first
                counts[row] += 1
                if rate is None:
                    drift[row] += 1
                    totals[row] += 1
                else:
                    totals[row] += rate
        total_edges = int(np.sum(counts,dtype=np.int64))
        if n>=1<<28 or total_edges>=1<<31 or not np.all(drift>0):
            raise ArithmeticError("state or offset encoding limit exceeded")
        offsets = np.empty(n+1,dtype=np.int32)
        offsets[0] = 0
        np.cumsum(counts,dtype=np.int32,out=offsets[1:])
        del counts
        cursor = offsets[:-1].copy()
        packed = np.empty(total_edges,dtype=np.int32)
        for first in range(0,n,chunk_size):
            for src,encoded,rate in self.transitions(keys[first:first+chunk_size]):
                src += first
                pos = cursor[src]
                words = encoded>>5
                bit = np.left_shift(np.uint32(1),(encoded&31).astype(np.uint32))
                contents = occupied[words]
                if np.any((contents&bit)==0):
                    raise ArithmeticError("neighbor missing from the state set")
                delta = rank[words]+np.bitwise_count(contents&(bit-1)).astype(np.int32)
                packed[pos] = (delta<<3) | (1 if rate is None else rate)
                cursor[src] += 1
        if not np.array_equal(cursor,offsets[1:]):
            raise ArithmeticError("transition counts do not reproduce the destinations")
        print(f"generator {n} states {total_edges} transitions after {time.monotonic()-start:.1f}s",
              file=sys.stderr,flush=True)
        return offsets,packed,drift,totals


def exact_gain(v,regions,totals,drift,front_width):
    scale = 10**9
    if not np.all(np.isfinite(v)) or np.max(np.abs(v))>=1024:
        raise ArithmeticError("unbounded or nonfinite proposed potential")
    exact = np.rint(v.astype(np.float64)*scale).astype(np.int64)
    radius = int(np.max(np.abs(exact)))
    if 2*radius*int(np.max(totals))+front_width*scale >= 1<<62:
        raise ArithmeticError("integer generator accumulation could overflow")
    minimum = 1<<62
    maximum = -minimum
    for rows,arcs,head in regions:
        sums = np.add.reduceat(exact[arcs>>3]*(arcs&7),head,dtype=np.int64)
        gain = drift[rows].astype(np.int64)*scale+sums-totals[rows]*exact[rows]
        minimum = min(minimum,int(np.min(gain)))
        maximum = max(maximum,int(np.max(gain)))
    return minimum, maximum


def verify_strip(widths=(4,6,8,10), threshold=3, target=Q(462021,1000000)):
    start = time.monotonic()
    offsets,packed,drift,totals = Strip(widths,threshold).generator()
    n = len(drift)
    regions = []
    for left in range(0,n,300_000):
        right = min(n,left+300_000)
        a,b = offsets[left],offsets[right]
        regions.append((slice(left,right),packed[a:b],offsets[left:right]-a))
    del offsets
    reward = drift.astype(np.float32)
    loss = totals.astype(np.float32)
    inv = np.float32(1.0/np.max(totals))
    v = np.zeros(n,dtype=np.float32)
    w = np.empty_like(v)
    for iteration in range(1,510):
        for rows,arcs,head in regions:
            sums = np.add.reduceat(v[arcs>>3]*(arcs&7).astype(np.float32),head)
            w[rows] = v[rows]+inv*(reward[rows]+sums-loss[rows]*v[rows])
        if iteration%12==0:
            minimum = float(np.min(w-v))/float(inv)
            print(f"step {iteration}, approximate lower drift {minimum:.7f}, "
                  f"{time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
            if minimum>float(1/target):
                certified,maximum=exact_gain(w,regions,totals,drift,widths[-1])
                if certified>0 and Q(10**9,certified)<=target:
                    print(f"checked {n} exact generator inequalities: min numerator {certified}; "
                          f"max {maximum}; {time.monotonic()-start:.1f}s",
                          file=sys.stderr,flush=True)
                    return Q(10**9,certified)
        w -= w[0]
        v,w = w,v
    minimum,maximum = exact_gain(v,regions,totals,drift,widths[-1])
    if minimum<=0 or Q(10**9,minimum)>target:
        raise ArithmeticError(f"strip inequality missed target (exact gain {minimum}, maximum {maximum})")
    print(f"checked {n} exact generator inequalities: min numerator {minimum}; max {maximum}; "
          f"{time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
    return Q(10**9,minimum)


def verify_lower():
    features, links = make_graph()
    keys, coeff = tables(features)
    state, _ = propose(keys, coeff, links, 96)
    vectors = np.rint(state * (1 << 33)).astype(np.int64)
    check(keys, coeff, links, vectors)
    t = (X-1)/(X+1)
    return sum(2*t**(2*j+1)/(2*j+1) for j in range(48)) / THETA


def main():
    lower_text, upper_text = "0.327010", "0.462021"
    lower = verify_lower()
    upper = verify_strip()
    if not Q(lower_text) <= lower < upper <= Q(upper_text):
        raise ArithmeticError("certified endpoints are outside the claimed interval")
    print(json.dumps({"interval": [lower_text, upper_text]}))


if __name__ == "__main__":
    main()
