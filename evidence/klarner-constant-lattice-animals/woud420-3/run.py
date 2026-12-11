"""Finite-prefix correction for Bui's 17 polyomino inequalities."""
from fractions import Fraction
from hashlib import sha256
import json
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
    cols = 2*limit+5
    origin = 3*cols+limit+2

    def bit(x,y):
        return 1 << (origin + y*cols + x)

    allowed = sum(bit(x,y) for y in range(limit) for x in range(-limit+1,limit)
                  if y or x>=0)
    masks = {}
    for label, rows in SHAPES.items():
        coords = [(x,-y,mark) for y,row in enumerate(rows)
                  for x,mark in enumerate(row) if mark!='.']
        ax,ay,_ = next(item for item in coords if item[2]=='#')
        required = tuple((y-ay)*cols+x-ax for x,y,m in coords if m=='#')
        forbidden = tuple((y-ay)*cols+x-ax for x,y,m in coords if m=='x')
        masks[label] = required[1:],forbidden

    def at_shift(shape,delta):
        if delta >= 0:
            return shape >> delta
        return shape << -delta

    offsets = tuple(sorted({offset for parts in masks.values() for part in parts for offset in part}))
    idx = {offset:i for i,offset in enumerate(offsets)}
    tests = [(tuple(idx[k] for k in need),tuple(idx[k] for k in excluded))
             for need,excluded in masks.values()]
    totals = [0]*(limit+1)
    data = [[0]*(limit+1) for _ in masks]

    def explore(shape, open_cells, seen, n):
        totals[n] += 1
        shifted = [at_shift(shape,offset) for offset in offsets]
        for (need,excluded),row in zip(tests,data):
            anchors = shape
            for k in excluded:
                anchors &= ~shifted[k]
            for k in need:
                anchors &= shifted[k]
            row[n] += anchors.bit_count()
        if n == limit:
            return
        while open_cells:
            new = open_cells & -open_cells
            open_cells ^= new
            neighbors = (new<<1 | new>>1 | new<<cols | new>>cols)
            novel = neighbors & allowed & ~seen
            explore(shape|new, open_cells|novel, seen|novel, n+1)

    seed = bit(0,0)
    fringe = (seed<<1 | seed<<cols) & allowed
    explore(seed,fringe,seed|fringe,1)
    for n in range(1,limit+1):
        print('size',n,'fixed animals',totals[n],flush=True)
    counts = dict(zip(masks,data))
    return counts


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


DEPTH = 15
LOWER = "4.00253"
UPPER = "450673/100000"
EXPECTED_COUNT_DIGEST = "2c05f13873cb9b63855c1aaf89a6112636bdd4cb4501eb257ef0f3075716b993"
CERTIFICATE = {
    "C": Fraction("6962611677163/20000000000000"),
    "D": Fraction("858463299937/2000000000000"),
    "E": Fraction("284651054799/500000000000"),
    "F": Fraction("157362240612991/100000000000000"),
    "G": Fraction("46881533440883/50000000000000"),
    "H": Fraction("73270489325397/100000000000000"),
    "P": Fraction("31799586860613/50000000000000"),
    "Q": Fraction("18416427955983/50000000000000"),
    "R": Fraction("2362336886413/10000000000000"),
    "S": Fraction("7586831079637/25000000000000"),
    "T": Fraction("7161617506323/25000000000000"),
    "U": Fraction("9896915176821/20000000000000"),
    "V": Fraction("1514415210463/12500000000000"),
    "W": Fraction("9943528598663/100000000000000"),
    "X": Fraction("16531148331587/100000000000000"),
    "Y": Fraction("13679840255467/100000000000000"),
    "Z": Fraction("1126993714101/10000000000000"),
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
