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
    for label,rows in SHAPES.items():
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

    def flush(n):
        packed = batches[n]
        batches[n] = bytearray()
        if not packed:
            return
        raw = np.frombuffer(packed,dtype='<u8').reshape(-1,words)
        totals[n] += len(raw)
        pad = np.pad(raw,((0,0),(2,2)))
        values = {}
        for offset in offsets:
            shift,bits=divmod(offset,64)
            start=2+shift
            if not bits:
                values[offset] = pad[:,start:start+words]
                continue
            value=pad[:,start:start+words]>>bits
            value |= pad[:,start+1:start+words+1] << (64-bits)
            values[offset] = value
        for label,(need,excluded) in masks.items():
            eligible=raw.copy()
            for offset in need:
                eligible &= values[offset]
            for offset in excluded:
                eligible &= ~values[offset]
            data[label][n] += int(np.bitwise_count(eligible).sum(dtype=np.uint64))

    def explore(shape,open_cells,seen,n):
        batches[n].extend(shape.to_bytes(row_bytes,'little'))
        if len(batches[n])==batch_length:
            flush(n)
        if n==limit:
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


DEPTH = 16
LOWER = "4.00253"
UPPER = "28149/6250"
EXPECTED_COUNT_DIGEST = "fc06e1f72e772d0c062278e11a5b5f6d40aed8234b0f1ee903148af6536fd5ac"
CERTIFICATE = {
    "C": Fraction("4350142836651/12500000000000"),
    "D": Fraction("21435391725159/50000000000000"),
    "E": Fraction("11356937333941/20000000000000"),
    "F": Fraction("9790965240539/6250000000000"),
    "G": Fraction("46723228592121/50000000000000"),
    "H": Fraction("2923797043689/4000000000000"),
    "P": Fraction("31604493327191/50000000000000"),
    "Q": Fraction("36661770504537/100000000000000"),
    "R": Fraction("2355341746739/10000000000000"),
    "S": Fraction("30224142631907/100000000000000"),
    "T": Fraction("28545395539517/100000000000000"),
    "U": Fraction("3076991907863/6250000000000"),
    "V": Fraction("6023141454807/50000000000000"),
    "W": Fraction("2473223910441/25000000000000"),
    "X": Fraction("16499112619903/100000000000000"),
    "Y": Fraction("6830260907813/50000000000000"),
    "Z": Fraction("2815303034969/25000000000000"),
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
