"""Finite-prefix correction for Bui's 17 polyomino inequalities."""
from fractions import Fraction
from hashlib import sha256
import json

import numpy as np
from itertools import product

# Section 4, rows from top to bottom. # is required and x is forbidden.
SHAPES = {
    'C': ('x.x','x#x','xxx'),
    'D': ('x..','x#x','xxx'),
    'E': ('x#x','xxx'),
    'F': ('.#.','xxx'),
    'G': ('x#.','xxx'),
    'H': ('x..','x#.','xxx'),
    'P': ('##.','xxx'),
    'Q': ('x##','xxx'),
    'R': ('x...','x##.','xxxx'),
    'S': ('x..','x##','xxx'),
    'T': ('x##.','xxxx'),
    'U': ('.##.','xxxx'),
    'V': ('x###','xxxx'),
    'W': ('x...','x###','xxxx'),
    'X': ('x##x','xxxx'),
    'Y': ('x...','x##x','xxxx'),
    'Z': ('x..x','x##x','xxxx'),
}

# Each pair is a power of the counting variable and a product of state series.
RULES = {
    'C': ((1,''),(1,'E')),
    'D': ((1,''),(1,'G')),
    'E': ((1,''),(1,'F')),
    'F': ((0,'G'),(0,'P')),
    'G': ((0,'E'),(0,'Q')),
    'H': ((0,'D'),(0,'S')),
    'P': ((0,'EH'),(0,'QD'),(0,'XR'),(0,'VY'),(0,'UYZ')),
    'Q': ((1,'G'),(1,'GE'),(2,'U'),(2,'TG'),(2,'RU')),
    'R': ((0,'Y'),(0,'W')),
    'S': ((1,'G'),(1,'EE'),(2,'T'),(2,'XG'),(2,'YU')),
    'T': ((0,'X'),(0,'V')),
    'U': ((0,'DH'),(0,'SD'),(0,'YR'),(0,'WY'),(0,'UZZ')),
    'V': ((1,'S'),(2,'GG'),(2,'TE'),(2,'RT')),
    'W': ((1,'S'),(2,'EG'),(2,'XE'),(2,'YT')),
    'X': ((1,'D'),(2,'G'),(2,'U')),
    'Y': ((1,'C'),(2,'G'),(2,'T')),
    'Z': ((1,'C'),(2,'E'),(2,'X')),
}


def prefix_counts(limit):
    width = 2*limit+5
    origin = 3*width+limit+2
    words = ((origin+(limit-1)*width+(limit-1))//64)+1
    row_bytes = 8*words
    batch_length = 4096*row_bytes

    def bit(x,y):
        return 1 << (origin+y*width+x)

    allowed = sum(bit(x,y) for y in range(limit) for x in range(-limit+1,limit)
                  if y or x>=0)
    masks = {}
    identities = {"G": ("E","Q"), "H": ("D","S"), "T": ("V","X"), "R": ("W","Y"), "F": ("G","P")}
    for label,rows in SHAPES.items():
        if label in identities:
            continue
        coords = [(x,-y,mark) for y,row in enumerate(rows)
                  for x,mark in enumerate(row) if mark != '.']
        ax,ay,_ = next(item for item in coords if item[2]=='#')
        req = [(y-ay)*width+x-ax for x,y,m in coords if m=='#']
        forbid = [(y-ay)*width+x-ax for x,y,m in coords if m=='x']
        masks[label] = req[1:],forbid
    offsets = tuple(sorted({offset for parts in masks.values() for part in parts for offset in part}))
    totals = [0]*(limit+1)
    data = {key:[0]*(limit+1) for key in masks}
    batches = [bytearray() for _ in range(limit+1)]
    leaf_frontiers = bytearray()

    def align(raw):
        padded = np.pad(raw,((0,0),(2,2)))
        aligned = {0:raw}
        for offset in offsets:
            shift,bits = divmod(offset,64)
            start = 2+shift
            if not bits:
                aligned[offset] = padded[:,start:start+words]
                continue
            value = padded[:,start:start+words] >> bits
            value |= padded[:,start+1:start+words+1] << (64-bits)
            aligned[offset] = value
        return aligned

    def flush(n):
        packed = batches[n]
        batches[n] = bytearray()
        if not packed:
            return
        raw = np.frombuffer(packed,dtype='<u8').reshape(-1,words)
        totals[n] += len(raw)
        values = align(raw)
        leaf = n == limit-1
        if leaf:
            candidate = np.frombuffer(leaf_frontiers,dtype='<u8').reshape(-1,words)
            additions = np.bitwise_count(candidate).sum(axis=1,dtype=np.uint64)
            next_values = align(candidate)
            totals[n+1] += int(additions.sum(dtype=np.uint64))
        for label,(need,excluded) in masks.items():
            clear = np.full(raw.shape,2**64-1,dtype=np.uint64)
            for offset in excluded:
                clear &= ~values[offset]
            eligible = clear & raw
            for offset in need:
                eligible &= values[offset]
            counts = np.bitwise_count(eligible)
            data[label][n] += int(counts.sum(dtype=np.uint64))
            if not leaf:
                continue
            fixed = counts.sum(axis=1,dtype=np.int64)
            added = int((fixed*additions.astype(np.int64)).sum(dtype=np.int64))
            for offset in excluded:
                added -= int(np.bitwise_count(eligible & next_values[offset]).sum(dtype=np.uint64))
            requirements = (0,*need)
            for nmissing,missing in enumerate(requirements):
                born = clear & next_values[missing]
                for index,needed in enumerate(requirements):
                    if index!=nmissing:
                        born &= values[needed]
                added += int(np.bitwise_count(born).sum(dtype=np.uint64))
            data[label][n+1] += added
        if leaf:
            del next_values, candidate
            leaf_frontiers.clear()

    def explore(shape,open_cells,seen,n):
        batches[n].extend(shape.to_bytes(row_bytes, 'little'))
        if n == limit-1:
            leaf_frontiers.extend(open_cells.to_bytes(row_bytes, 'little'))
        if len(batches[n]) == batch_length:
            flush(n)
        if n == limit-1:
            return
        while open_cells:
            next_cell=open_cells & -open_cells
            open_cells ^= next_cell
            new_neighbors = (next_cell<<1|next_cell>>1|next_cell<<width|next_cell>>width)
            unseen = new_neighbors & allowed & ~seen
            explore(shape|next_cell,open_cells|unseen,seen|unseen,n+1)

    seed=bit(0,0)
    fringe=(seed<<1 | seed<<width)&allowed
    explore(seed,fringe,seed|fringe,1)
    for n in range(1,limit+1):
        flush(n)
        print('size',n,'fixed animals',totals[n],flush=True)
    for key,(left,right) in identities.items():
        data[key] = [a+b for a,b in zip(data[left],data[right])]
    return data


def truncated(degree, counts):
    out = {name:[0]*(degree+1) for name in RULES}
    for name, terms in RULES.items():
        for shift, factors in terms:
            for powers in product(range(1,degree+1),repeat=len(factors)):
                idx=shift+sum(powers)
                if idx<=degree:
                    mult=1
                    for f,k in zip(factors,powers):
                        mult*=counts[f][k]
                    out[name][idx]+=mult
    return out


def evaluate(z, v, terms):
    total = 0
    for exponent, factors in terms:
        term = z**exponent
        for f in factors:
            term *= v[f]
        total += term
    return total


def peval(z, seq):
    total = 0
    for number in reversed(seq):
        total = total * z + number
    return total


DEPTH = 17
LOWER = "4.00253"
UPPER = "450091/100000"
EXPECTED_COUNT_DIGEST = "7745b976a8c600f0126fe7234d514c480df16e62f3dff0010b863a413ff55b2b"
CERTIFICATE = {
    "C": Fraction("34803095961237/100000000000000"),
    "D": Fraction("21423776793637/50000000000000"),
    "E": Fraction("28350260880587/50000000000000"),
    "F": Fraction("39055337616943/25000000000000"),
    "G": Fraction("46629353089533/50000000000000"),
    "H": Fraction("72997665613339/100000000000000"),
    "P": Fraction("31481322139353/50000000000000"),
    "Q": Fraction("9139546101973/25000000000000"),
    "R": Fraction("23514355038379/100000000000000"),
    "S": Fraction("6030022403213/20000000000000"),
    "T": Fraction("28487691693433/100000000000000"),
    "U": Fraction("49075742830563/100000000000000"),
    "V": Fraction("12002753176169/100000000000000"),
    "W": Fraction("9861097743109/100000000000000"),
    "X": Fraction("3296987701453/20000000000000"),
    "Y": Fraction("1365325728527/10000000000000"),
    "Z": Fraction("5629989503459/50000000000000"),
}


def main():
    counts = prefix_counts(DEPTH)
    normalized = json.dumps(counts, sort_keys=True, separators=(',', ':')).encode()
    if sha256(normalized).hexdigest() != EXPECTED_COUNT_DIGEST:
        raise ArithmeticError("the exact prefix table differs from the certificate")

    cutoff = truncated(DEPTH, counts)
    z = 1/Fraction(UPPER)
    for name, terms in RULES.items():
        front = peval(z, counts[name])
        discarded = peval(z, cutoff[name])
        residual = evaluate(z, CERTIFICATE, terms) - discarded
        tail = CERTIFICATE[name] - front
        if not 0 <= residual < tail:
            raise ArithmeticError(f"the exact supersolution fails for {name}")

    print("All 17 tail inequalities passed with positive rational slack.")
    print(json.dumps({"interval": [LOWER, UPPER]}))


if __name__ == '__main__':
    main()
