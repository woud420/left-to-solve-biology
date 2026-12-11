"""Axial exponential FPP with an exponential envelope on selected detours."""
from fractions import Fraction
from itertools import product
from math import comb, factorial
from functools import lru_cache
import json
import sys
import time

import numpy as np


LENGTH = 15
RADIUS = LENGTH // 2 - 1
X = Fraction(269, 100)
THETA = Fraction(6029,2000)
ENVELOPE = Fraction(607,500)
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


def extra_detours(vertices, mid):
    """Count two-spoke detours between consecutive, non-turn contacts."""
    original = np.zeros(len(vertices), dtype=np.int16)
    enveloped = np.zeros_like(original)
    fee = np.zeros_like(original)
    for i in range(mid+1):
        start = vertices[:, i]
        for step in STEP:
            center = start + step
            rows = np.flatnonzero(~np.any(vertices == center[:, None], axis=1))
            window = vertices[rows]
            distances = np.abs(window[:, i+1:] - center[rows, None])
            contact = (distances == 1) | (distances == 64)
            first = np.argmax(contact, axis=1)
            j = i + 1 + first
            valid = contact[np.arange(len(rows)), first] & (j > mid) & (j-i >= 4)
            enhanced = valid & (j-i<=12)
            original[rows[valid & ~enhanced]] += 1
            enveloped[rows[enhanced]] += 1
            begin = (i==mid) | (j==LENGTH)
            fee[rows[enhanced & begin]] += 1
    return original,enveloped,fee


def make_graph():
    codes = np.array([0, 1, 2], dtype=np.uint64)
    for length in range(1, LENGTH):
        codes = extend(codes, length)
    n = len(codes)
    links = np.full((3, n), n, dtype=np.int32)
    features = np.zeros((n, 11), dtype=np.int8)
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
            older, newer, merge_in, merge_out, older_end, newer_end, *extra_detours(p, mid),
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


@lru_cache(maxsize=None)
def moment(a, b, rate, extra):
    terms = (a, b)
    times = terms.count(TIME)
    shifted = terms.count(EXP)
    differences = terms.count(ONE_MINUS_EXP)
    # Each extra center contributes exp(-t) * (1+t) at this step.
    return sum((-1)**j * comb(differences, j) * comb(extra, k) * factorial(times+k)
               / (rate + extra + shifted + j)**(times+k+1)
               for j in range(differences+1) for k in range(extra+1))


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


def matrix(dx, penalty, old, new, merge_in, merge_out, old_end, new_end, extra, half, fee):
    rate = 1 + THETA + penalty + Fraction(half,2)
    tilted = X ** dx * ENVELOPE ** fee
    moments = [[tilted*moment(a,b,rate,extra) for b in range(4)] for a in range(4)]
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
    dx, penalty, *rest = features.T.astype(np.int32)
    flags = rest[:6]
    extra,half,fee = rest[6:]
    for counts in (extra,half,fee):
        assert np.all((counts >= 0) & (counts < 32))
    keys = (((penalty*3 + (dx+1))*32+extra)*32+half)*32+fee
    for flag in reversed(flags):
        keys = 2*keys + flag
    types, inverse = np.unique(keys, return_inverse=True)
    coeff = []
    for item in map(int, types):
        flags = [(item >> j) & 1 for j in range(6)]
        fee = (item >> 6) % 32
        half = (item >> 11) % 32
        extra = (item >> 16) % 32
        dx = (item >> 21) % 3 - 1
        penalty = (item >> 21) // 3
        coeff.append(matrix(dx, penalty, *flags, extra,half,fee))
    assert len(types) < 2**16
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
        assert threshold>=1 and 4*sum(widths)+widths[-1]<256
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

    def transitions(self, keys, choices=False):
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
                default = self.canonical(out)
                if choices:
                    alternatives = []
                    for other in (-1,0,1):
                        vertex = y-other-self.left[front]
                        if other != move and 0 <= vertex < self.widths[front]:
                            shifted = bases[other][rows] | ((1 << vertex) << self.shifts[front])
                            alternatives.append(self.canonical(shifted))
                    while len(alternatives) < 2:
                        alternatives.append(default)
                    yield rows, default, None, alternatives
                else:
                    yield rows, default, None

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
                    if choices:
                        yield rows, self.canonical(out), rates, None
                    else:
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
        if n >= 1<<24:
            raise ArithmeticError("advance destinations exceed 24 bits")
        counts = np.zeros(n,dtype=np.int32)
        drift = np.zeros(n,dtype=np.uint8)
        totals = np.zeros_like(drift)
        batch = 180_000
        for first in range(0,n,batch):
            for row,_,rate in self.transitions(keys[first:first+batch]):
                row += first
                if rate is None:
                    drift[row] += 1
                    totals[row] += 1
                else:
                    counts[row] += 1
                    totals[row] += rate
        offsets = prefix(counts)
        forwards = prefix(drift)
        del counts
        internal = np.empty(int(offsets[-1]),dtype=np.int32)
        advance = np.empty((3,int(forwards[-1]),3),dtype=np.uint8)
        print(f"{n} states, {len(internal)} internal jumps, {advance.shape[1]} advances",
              file=sys.stderr,flush=True)
        for first in range(0,n,batch):
            last = min(n,first+batch)
            ic = offsets[first:last].copy()
            ac = forwards[first:last].copy()
            for src,encoded,rate,extra in self.transitions(keys[first:last],True):
                delta,exists = lookup(encoded,occupied,rank)
                if not np.all(exists):
                    raise ArithmeticError("required destination outside the original reachable set")
                if rate is not None:
                    internal[ic[src]] = (delta<<3) | rate
                    ic[src] += 1
                    continue
                pos = ac[src]
                write24(advance[0],pos,delta)
                for j,other in enumerate(extra,1):
                    alt,valid = lookup(other,occupied,rank)
                    write24(advance[j],pos,np.where(valid,alt,delta))
                ac[src] += 1
            if not np.array_equal(ic,offsets[first+1:last+1]) or not np.array_equal(ac,forwards[first+1:last+1]):
                raise ArithmeticError("row event counts changed while packing")
        print(f"packed complete generator after {time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
        return offsets,internal,forwards,advance,drift,totals


def lookup(encoded, occupied, rank):
    block = encoded >> 5
    bit = np.left_shift(np.uint32(1),(encoded&31).astype(np.uint32))
    bitmap = occupied[block]
    return rank[block]+np.bitwise_count(bitmap&(bit-1)).astype(np.int32),(bitmap&bit)!=0


def prefix(counts):
    result = np.empty(len(counts)+1,dtype=np.int32)
    result[0] = 0
    if np.sum(counts,dtype=np.int64) >= 1<<31:
        raise ArithmeticError("packed row offsets exceed int32")
    np.cumsum(counts,dtype=np.int32,out=result[1:])
    return result


def write24(table, rows, values):
    for i in range(3):
        table[rows,i] = (values >> (8*i)) & 255


def read24(table):
    return (table[:,0].astype(np.uint32) | (table[:,1].astype(np.uint32)<<8) |
            (table[:,2].astype(np.uint32)<<16))


def partitions(offsets, internal, forwards, advance, n):
    result = []
    for first in range(0,n,160_000):
        last = min(n,first+160_000)
        a,b = offsets[first],offsets[last]
        c,d = forwards[first],forwards[last]
        counts = offsets[first+1:last+1]-offsets[first:last]
        nonempty = None if counts.min()>0 else np.flatnonzero(counts).astype(np.int32)
        head = offsets[first:last]-a
        if nonempty is not None:
            head=head[nonempty]
        result.append((slice(first,last), internal[a:b],head,nonempty,
                       advance[:,c:d],forwards[first:last]-c))
    return result


def action(values, internal, head, nonempty, advances, advance_head):
    best = values[read24(advances[0])]
    for k in (1,2):
        np.maximum(best,values[read24(advances[k])],out=best)
    result = np.add.reduceat(best,advance_head,dtype=values.dtype)
    if len(head):
        inside=np.add.reduceat(values[internal>>3]*(internal&7).astype(values.dtype),
                               head,dtype=values.dtype)
        if nonempty is None:
            result += inside
        else:
            result[nonempty] += inside
    return result


def certifies(values, regions, totals, drift):
    scale=10**9
    if not np.all(np.isfinite(values)) or np.max(np.abs(values))>=1024:
        raise ArithmeticError("nonfinite or excessive potential")
    exact=np.rint(values.astype(np.float64)*scale).astype(np.int64)
    worst=(2*int(np.max(np.abs(exact)))+scale)*int(totals.max())
    if worst>=1<<62:
        raise ArithmeticError("exact arithmetic might overflow")
    lo=1<<62
    hi=-lo
    for rows,*segment in regions:
        gain=scale*drift[rows].astype(np.int64)+action(exact,*segment)-totals[rows]*exact[rows]
        lo,hi=min(lo,int(gain.min())),max(hi,int(gain.max()))
    return lo,hi


def verify_policy(widths,threshold,iterations,target,guess):
    start=time.monotonic()
    offsets,internal,forwards,advance,drift,totals=Strip(widths,threshold).generator()
    n=len(drift)
    regions=partitions(offsets,internal,forwards,advance,n)
    del offsets,forwards
    v=np.zeros(n,dtype=np.float32)
    w=np.empty_like(v)
    rate=np.float32(0.95)
    proposed_gain=np.float32(guess)
    for i in range(1,iterations+1):
        for rows,*segment in regions:
            s=action(v,*segment)
            difference=drift[rows]+s-totals[rows]*v[rows]-proposed_gain
            w[rows]=v[rows]+rate*(difference/totals[rows])
        w-=w[0]
        if i%16==0 or i==iterations:
            lo,hi=certifies(w,regions,totals,drift)
            endpoint=Q(10**9,lo) if lo>0 else Q(10**9)
            print(f"{i}: exact drift [{lo},{hi}]/1e9 gives upper {float(endpoint):.10g}; "
                  f"{time.monotonic()-start:.1f}s",file=sys.stderr,flush=True)
            if lo>0 and hi-lo < 70_000_000:
                proposed_gain=np.float32((lo+hi)/2e9)
            if endpoint<=target:
                return endpoint
        v,w=w,v
    return endpoint



def verify_envelope_lower():
    # (1+s)exp(-s/2) has its maximum 2exp(-1/2) at s=1.
    bound=sum(Fraction(1,2)**j/factorial(j) for j in range(8))
    if not bound*ENVELOPE > 2:
        raise ArithmeticError("invalid rational envelope ceiling")
    features, links = make_graph()
    keys, coeff = tables(features)
    state, _ = propose(keys, coeff, links, 112)
    vectors = np.rint(state * (1 << 33)).astype(np.int64)
    check(keys, coeff, links, vectors)
    t = (X-1)/(X+1)
    return sum(2*t**(2*j+1)/(2*j+1) for j in range(48)) / THETA


def main():
    lower_text,upper_text="0.328260","0.458225"
    lower=verify_envelope_lower()
    upper=verify_policy((4,6,8,10),3,176,Q(upper_text),2.18245)
    if not Q(lower_text)<=lower<upper<=Q(upper_text):
        raise ArithmeticError("certified endpoints are outside the claim")
    print(json.dumps({"interval":[lower_text,upper_text]}))


if __name__=="__main__":
    main()
