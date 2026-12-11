"""Vectorized, degree-ordered enumeration for fixed-parameter CTLNs."""
import math
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import sys
import time

import json
import numpy as np

BITS = np.arange(256, dtype=np.uint16)
COUNTS = np.array([int(x).bit_count() for x in BITS], dtype=np.uint8)
BATCH = 32768
REVERSE = np.array([int(f"{v:08b}"[::-1],2) for v in range(256)],np.uint8)
SOURCES = np.zeros((256,8),dtype=np.uint8)
for mask in range(256):
    positions = [i for i in range(8) if mask >> i & 1]
    SOURCES[mask,:len(positions)] = positions


def determinant(matrix):
    """Bareiss determinant over Python integers, with row pivoting."""
    matrix = [list(map(int, row)) for row in matrix]
    n = len(matrix)
    previous = sign = 1
    for j in range(n-1):
        i = next((i for i in range(j,n) if matrix[i][j]),None)
        if i is None:
            return 0
        if i != j:
            matrix[i], matrix[j] = matrix[j], matrix[i]
            sign = -sign
        pivot = matrix[j][j]
        for i in range(j+1,n):
            for k in range(j+1,n):
                value = pivot*matrix[i][k] - matrix[i][j]*matrix[j][k]
                matrix[i][k], residue = divmod(value, previous)
                if residue:
                    raise ArithmeticError("inexact Bareiss reduction")
            matrix[i][j] = 0
        previous = pivot
    return sign*matrix[-1][-1]


def is_hurwitz(coefficients):
    n = len(coefficients)-1
    for h in range(1, n+1):
        if determinant([[coefficients[k] if 0 <= (k := 2*j+1-i) <= n else 0
                         for j in range(h)] for i in range(h)]) <= 0:
            return False
    return True


def permitted(matrix):
    for j in range(len(matrix)):
        replaced = [[int(entry) for entry in row] for row in matrix]
        for row in replaced:
            row[j] = 1
        if determinant(replaced) <= 0:
            return False
    return True


def routh_bounds(coefficients):
    """Classify rest by an interval Routh table, with exact fallback on zero pivots."""
    n = coefficients.shape[1]-1
    pad = np.pad(coefficients.astype(np.float64), ((0,0),(0,n%2==0)))
    head, following = pad[:,::2], pad[:,1::2]
    upper = lower = head
    next_lo = next_hi = following
    alive = np.arange(len(coefficients))
    unresolved = []
    for _ in range(n-1):
        a, b = next_lo[:,:1], next_hi[:,:1]
        c, d = lower[:,:1], upper[:,:1]
        e, f = lower[:,1:], upper[:,1:]
        g, h = next_lo[:,1:], next_hi[:,1:]
        if not np.all((a > 0) & (c > 0)):
            raise ArithmeticError("a Routh row has an uncertified leading entry")
        # The two scale factors are positive, but the entries can have either sign.
        first_lo = np.nextafter(np.minimum(a*e, b*e), -np.inf)
        first_hi = np.nextafter(np.maximum(a*f, b*f), np.inf)
        second_lo = np.nextafter(np.minimum(c*g, d*g), -np.inf)
        second_hi = np.nextafter(np.maximum(c*h, d*h), np.inf)
        row_lo = np.nextafter(first_lo - second_hi, -np.inf)
        row_hi = np.nextafter(first_hi - second_lo, np.inf)
        unknown = ~(np.isfinite(row_lo).all(axis=1) & np.isfinite(row_hi).all(axis=1))
        unknown |= (row_lo[:,0] <= 0) & (row_hi[:,0] >= 0)
        if np.any(unknown):
            unresolved.append(alive[unknown])
        keep = (row_lo[:,0] > 0) & ~unknown
        alive = alive[keep]
        if not len(alive):
            break
        lower, upper = next_lo[keep], next_hi[keep]
        next_lo = np.pad(row_lo[keep], ((0,0),(0,1)))
        next_hi = np.pad(row_hi[keep], ((0,0),(0,1)))
    if unresolved:
        easy = list(map(int, alive))
        for i in np.concatenate(unresolved):
            if is_hurwitz(coefficients[i]):
                easy.append(int(i))
        return np.array(easy, dtype=np.int64)
    return alive


def trace_product(a, b):
    # All factors are nonnegative integer powers of A. At n <= 8 their
    # products and sums are <= 8*46**8 < 2**53 and binary64 is exact.
    return np.einsum("mij,mji->m", a, b, dtype=np.float64).astype(np.int64)


def positivity_filter(masks, degrees):
    # For t>=3 a used source satisfies y<1/t. A degree-one used row
    # forces its missing source above (t-1)/t**2.
    used = np.bitwise_or.reduce(masks, axis=1)
    big = np.zeros(len(masks), dtype=np.uint8)
    for i, degree in enumerate(degrees):
        if degree == 1:
            big |= np.where((used >> i) & 1, masks[:,i], np.uint8(0))
    big_per_row = COUNTS[masks & big[:,None]]
    keep = np.all(big_per_row <= 1, axis=1)
    # A big source forces every other source in its row below 1/t**2.
    small = np.bitwise_or.reduce(
        np.where(big_per_row == 1, masks & ~big[:,None], np.uint8(0)), axis=1
    )
    # A used row of degree at most two needs a source above 1/t**2.
    for i, degree in enumerate(degrees):
        if 1 <= degree <= 2:
            keep &= ~(((used >> i) & 1 != 0) & (masks[:,i] & ~small == 0))
    return keep


def early_coefficients(codes, masks, mutual, walks, t3n, degrees, n, pole_table, walk_table):
    path2 = walks.astype(np.int64)
    edges = sum(degrees)
    t2n = 2*mutual.astype(np.int64)
    c0 = np.ones(len(codes), np.int64)
    c1 = 4*n*c0
    c2 = 7*(n*(n-1)//2) - 9*(edges+mutual.astype(np.int64))
    # B=J+N. Since J^2=nJ and trace(J N^k) counts all walks of length k,
    # trace(B^3)=n^3 + 3 n edges + 3 path2 + trace(N^3).
    t2b = n*n + 2*edges + t2n
    t3b = n**3 + 3*n*edges + 3*path2 + t3n
    t3 = 10*n + 27*(t2b+t3b)
    t2 = c1*c1 - 2*c2
    c3 = (c2*c1-c1*t2+t3)//3
    keep = (c3>0) & (c1*c2>c3)
    if n >= 4:
        # Repeated missing-arc rows imply independent left eigenvectors
        # with eigenvalue one. Repeated zero columns give a second bound.
        used = np.bitwise_or.reduce(masks,axis=1)
        by_columns = np.maximum(0,n-1-COUNTS[used].astype(np.int16))
        ordered = np.sort(masks,axis=1)
        by_rows = (ordered[:,1:]==ordered[:,:-1]).sum(axis=1)
        units = np.maximum(by_rows,by_columns)
        trace = c1-units
        second = c2-units*c1+units*(units+1)//2
        perron_cap = trace-1
        keep &= second>0
        keep &= ((3*n*perron_cap**2 + 9*edges*perron_cap + 27*path2)
                 < perron_cap**3)
    else:
        units = np.zeros(len(codes),dtype=np.int64)
    if n < 4:
        return keep, [c0[keep],c1[keep],c2[keep],c3[keep]], [c1[keep],t2[keep],t3[keep]]
    core_masks = masks[keep]
    packed = ((codes[keep,None] >> np.arange(n,dtype=np.uint64))
              & np.uint64(0x0101010101010101))
    core_columns = ((packed * np.uint64(0x0102040810204080)) >> np.uint64(56)).astype(np.uint8)
    # Compute path3 directly from N^2 times the degree weights instead of forming N^3.
    path3 = (COUNTS[core_columns]*walk_table[core_masks]).sum(axis=1,dtype=np.int64)
    perron_cap = 4*n-1-units[keep]
    required = (3*n*perron_cap**3 + 9*edges*perron_cap**2
                + 27*path2[keep]*perron_cap + 81*path3) < perron_cap**4
    # Removing the Perron root r from det(sI+A) leaves a positive c2,
    # which forces c2(A) >= r*(trace(A)-r). Test the resulting lower bound.
    pole = pole_table[units[keep],second[keep]]
    q = 64
    denominator = pole - max(degrees)*q
    upper_numerator = ((n*q*pole**2 + edges*q*q*pole + path2[keep]*q**3)
                       * denominator + path3*q**4)
    required &= (denominator <= 0) | (upper_numerator >= denominator*pole**3)
    # The walk and Perron tests precede the wider two-step adjacency array.
    active = np.flatnonzero(keep)[required]
    short_masks = core_masks[required]
    short_columns = core_columns[required]
    n2 = COUNTS[short_masks[:,:,None] & short_columns[:,None,:]]
    # trace(B^4) groups the words with two J into adjacent and alternating pairs.
    t4n = (n2*n2.swapaxes(1,2)).sum(axis=(1,2)).astype(np.int64)
    t4b = (n**4 + 4*n*n*edges + 4*n*path2[active] + 2*edges**2 +
           4*path3[required] + t4n)
    t4 = 13*n + 54*t2b[active] + 108*t3b[active] + 81*t4b
    c4 = (c3[active]*c1[active] - c2[active]*t2[active] + c1[active]*t3[active] - t4)//4
    positive_fourth = c4 > 0
    result = np.zeros(len(codes), dtype=bool)
    result[active[positive_fourth]] = True
    coefficients = [a[result] for a in (c0,c1,c2,c3)] + [c4[positive_fourth]]
    traces = [c1[result],t2[result],t3[result],t4[positive_fourth]]
    return result, coefficients, traces


def coefficients_for_batch(codes, mutual, walks, cyclic_triples, degrees, n, shifts, row_table, pole_table, walk_table):
    masks = (codes[:,None] >> shifts).astype(np.uint8)
    positive_possible = positivity_filter(masks, degrees)
    masks, mutual, codes, walks, cyclic_triples = (a[positive_possible] for a in (masks,mutual,codes,walks,cyclic_triples))
    if n == 2:
        matrix = row_table[np.arange(n), masks]
        first = np.full(len(codes), 8, np.int64)
        second = 7 - 9*(sum(degrees)+mutual.astype(np.int64))
        return codes, matrix, np.column_stack((np.ones_like(first),first,second))

    keep, coefficients, traces = early_coefficients(codes,masks,mutual,walks,3*cyclic_triples,degrees,n,pole_table,walk_table)
    matrix, codes = row_table[np.arange(n),masks[keep]], codes[keep]
    square = matrix @ matrix
    for k in range(5,n+1):
        if not len(matrix):
            break
        if k == 5:
            cube = matrix @ square
            traces.append(trace_product(square,cube))
        if k == 6:
            traces.append(trace_product(cube,cube))
        if k == 7:
            fourth = square @ square
            traces.append(trace_product(cube,fourth))
        if k == 8:
            traces.append(trace_product(fourth,fourth))
        value = sum(
            coefficients[k-j] * traces[j-1] * (1 if j%2 else -1)
            for j in range(1,k+1)
        )
        coefficient = value//k
        keep = coefficient > 0
        coefficients.append(coefficient)
        if k == 5:
            _, c1, c2, c3, c4, c5 = coefficients
            keep &= (c1*c2 - c3)*c3 > c1*(c1*c4-c5)
        if k == 7:
            _, c1, c2, c3, c4, c5, c6, c7 = coefficients
            delta2 = c1*c2 - c3
            delta4 = delta2*(c3*c4 - c5*c2 + c1*c6 - c7) - (c1*c4 - c5)**2
            keep &= delta4 > 0
        if not np.all(keep):
            matrix, square, codes = matrix[keep], square[keep], codes[keep]
            if k >= 5:
                cube = cube[keep]
            if k >= 7:
                fourth = fourth[keep]
            traces = [t[keep] for t in traces]
            coefficients = [c[keep] for c in coefficients]
    return codes, matrix, np.column_stack(coefficients)


class Enumeration:
    def __init__(self, n):
        self.n = n
        self.cap = (7*n*(n-1)//2-1)//9
        self.shifts = 8*np.arange(n, dtype=np.uint64)
        candidates = BITS[:1 << n]
        self.rows = [[candidates[((candidates >> i) & 1 == 0) & (COUNTS[candidates] == d)]
                      for d in range(n)] for i in range(n)]
        a, b = candidates[:,None], candidates[None,:]
        self.compatible = {}
        for h in range(n):
            for j in range(h+1, n):
                mask = (1 << n)-1 - (1 << h) - (1 << j)
                a_b = (a >> j) & 1 != 0
                b_a = (b >> h) & 1 != 0
                dominates = (a_b & ~b_a & (b & mask & ~a == 0)) | (b_a & ~a_b & (a & mask & ~b == 0))
                self.compatible[h,j] = ~dominates
        self.pole_table = np.array([
            [(64*(4*n-r-2) + math.isqrt(64*64*((4*n-r)**2 - 4*min(c2,(4*n-r)**2//4))))//6
             for c2 in range(7*n*(n-1)//2 + 1)]
            for r in range(n)
        ], dtype=np.int64)
        self.row_table = 3 * (1 + ((BITS[:,None] >> np.arange(n)) & 1)).astype(np.float32)
        self.row_table = self.row_table[None,:,:] + np.eye(n, dtype=np.float32)[:,None,:]
        self.seen = self.survivors = self.stable = 0
        self.witnesses = []

    def sequences(self, prefix, max_degree, budget, first=None):
        if len(prefix) == self.n:
            if prefix[0] and prefix[0] < sum(x > 0 for x in prefix):
                yield prefix, budget
            return
        choices = range(max_degree+1) if first is None else [first]
        for d in choices:
            if d <= budget:
                yield from self.sequences((*prefix, d), d, budget-d)

    def prefix_order_flags(self,prefixes,depth,earlier):
        packed_column = (prefixes >> np.uint64(depth)) & np.uint64(0x0101010101010101)
        destination = REVERSE[((packed_column*np.uint64(0x0102040810204080)) >> np.uint64(56)).astype(np.uint8)]
        result = []
        for j in earlier:
            source_packed = (prefixes >> np.uint64(j)) & np.uint64(0x0101010101010101)
            source = REVERSE[((source_packed*np.uint64(0x0102040810204080)) >> np.uint64(56)).astype(np.uint8)]
            before = 256 - (1 << (8-j))
            after = (1 << (7-j))-1
            prefix_larger = (destination & before) > (source & before)
            prefix_equal = (destination & before) == (source & before)
            suffix_good = (destination & after) >= (source & after)
            result.append((j,prefix_larger,prefix_equal,suffix_good))
        return result

    def prepare_options(self, degrees, active, options):
        self.option_filters = []
        for depth, raw_options in enumerate(options):
            masks = np.array(raw_options, dtype=np.uint8)
            keys = np.uint64(1) << np.arange(len(masks), dtype=np.uint64)

            def pack(conditions):
                return (conditions * keys).sum(axis=1, dtype=np.uint64)

            links = ((1 << (active-1))-1) & ~((1 << (depth+1))-1)
            descents = masks & ~(masks >> 1) & links
            cuts = pack((BITS[:,None] & descents) == descents)
            good = [pack(self.compatible[j,depth][:,masks]) for j in range(depth)]
            root = None
            if depth and degrees[0] == degrees[depth]:
                root = pack(self.profile[:,None] >= self.profile[masks])
            comparisons = {}
            for j in range(depth):
                if degrees[j] != degrees[depth]:
                    continue
                toggled = ((masks >> j)&1) * ((1 << depth) | (1 << j))
                flipped = masks ^ toggled
                comparisons[j] = (pack(BITS[:,None] > flipped),
                                  pack(BITS[:,None] >= flipped))
            self.option_filters.append((keys, cuts, good, root, comparisons))

    def search(self, degrees, active, options, depth, prefixes, mutual, cuts, walks, step, cyclic_triples=None):
        if depth == active:
            self.seen += len(prefixes)
            codes, matrices, coefficients = coefficients_for_batch(
                prefixes, mutual, walks, cyclic_triples, degrees, self.n, self.shifts, self.row_table, self.pole_table, self.walk_counts
            )
            self.survivors += len(codes)
            if not len(codes):
                return
            for i in routh_bounds(coefficients):
                self.stable += 1
                masks = [int(codes[i] >> shift) & 255 for shift in self.shifts]
                if not excludes_ray(masks):
                    self.witnesses.append(masks)
            return
        columns = prefixes.astype('<u8', copy=False).view(np.uint8).reshape(-1,8).T
        before = [np.ascontiguousarray(columns[j]) for j in range(depth)]
        final = depth+1 == active
        keys, cut_ok, pair_ok, root_ok, comparisons = self.option_filters[depth]
        allowed = cut_ok[cuts]
        back = np.zeros(len(prefixes), dtype=np.uint8)
        if root_ok is not None:
            allowed &= root_ok[before[0]]
        for j, previous in enumerate(before):
            allowed &= pair_ok[j][previous]
            back |= ((previous >> depth)&1) << j
        if not np.any(allowed):
            return

        for j, earlier_worse, earlier_equal, later_allowed in self.prefix_order_flags(
            prefixes, depth, comparisons
        ):
            strict,inclusive = comparisons[j]
            acceptable = np.where(later_allowed, inclusive[before[j]], strict[before[j]])
            # If the earlier comparison is already larger, all options survive.
            allowed &= np.where(earlier_worse, keys.sum(), np.where(earlier_equal,acceptable,0))
        if not np.any(allowed):
            return
        contributions = [COUNTS[previous & back] for previous in before]
        prefixes_batch, cost_batch, cuts_batch, walk_batch, cycle_batch = [], [], [], [], []
        buffered = 0
        for option, key in zip(options[depth], keys):
            mask = int(option)
            route = self.walk_counts[mask]
            keep = (allowed & key) != 0
            keep &= walks + route + self.min_remaining[depth+1] <= self.walk_limit
            if not np.any(keep):
                continue
            cost = mutual + COUNTS[back & mask]
            keep &= cost <= step
            keep &= walks + route + self.max_remaining[depth+1] > self.walk_floor[cost]
            if not np.any(keep):
                continue
            triangles = cyclic_triples[keep].astype(np.int16)
            for j in range(depth):
                if mask >> j & 1:
                    triangles += contributions[j][keep]
            if final:
                # c3 = fixed_degree_constant + (18-36n)*mutual + 27*walks + 27*triangles.
                # Exclude nonpositive c3 before allocating the full matrix words.
                relative = (18-36*self.n)*cost[keep].astype(np.int32)
                relative += 27*(walks[keep]+route+triangles).astype(np.int32)
                c3 = self.c3_constant + relative
                c2 = self.pair_constant - 9*cost[keep].astype(np.int32)
                good = (c3 > 0) & (4*self.n*c2 > c3)
                if not np.any(good):
                    continue
                indices = np.flatnonzero(keep)[good]
                keep = indices
                triangles = triangles[good]
            cycle_batch.append(triangles.astype(np.uint8))
            sliced = prefixes[keep] | (np.uint64(mask) << self.shifts[depth])
            prefixes_batch.append(sliced)
            cost_batch.append(cost[keep])
            walk_batch.append(walks[keep] + route)
            changes = (mask ^ (mask >> 1))
            cuts_batch.append(cuts[keep] | changes)
            buffered += len(sliced)
            if buffered >= BATCH:
                self.search(degrees, active, options, depth+1, np.concatenate(prefixes_batch),
                            np.concatenate(cost_batch), np.concatenate(cuts_batch), np.concatenate(walk_batch), step, np.concatenate(cycle_batch))
                prefixes_batch, cost_batch, cuts_batch, walk_batch, cycle_batch = [], [], [], [], []
                buffered = 0
        if buffered:
            self.search(degrees, active, options, depth+1, np.concatenate(prefixes_batch),
                        np.concatenate(cost_batch), np.concatenate(cuts_batch), np.concatenate(walk_batch), step, np.concatenate(cycle_batch))

    def process(self, max_degree):
        for degrees, step in self.sequences((), max_degree, self.cap, max_degree):
            active = sum(x > 0 for x in degrees)
            options = [[mask for mask in self.rows[j][degrees[j]] if mask < 1 << active] for j in range(active)]
            group_masks = [sum(1 << i for i,d in enumerate(degrees) if d==group)
                           for group in sorted(set(degrees),reverse=True)]
            self.profile = sum(COUNTS[BITS & group].astype(np.uint32) << (4*i)
                               for i,group in enumerate(group_masks))
            cuts = sum(1 << j for j in range(active-1) if degrees[j] != degrees[j+1])
            total = sum(degrees)
            trace = 4*self.n
            self.pair_constant = 7*self.n*(self.n-1)//2 - 9*total
            t3_base = 10*self.n+27*(self.n**2+2*total+self.n**3+3*self.n*total)
            self.c3_constant = (3*trace*self.pair_constant - trace**3+t3_base)//3
            self.walk_counts = np.array([sum(d for i,d in enumerate(degrees) if mask >> i & 1)
                                         for mask in range(1 << self.n)], dtype=np.int16)
            self.min_remaining = np.zeros(active+1, dtype=np.int16)
            self.max_remaining = np.zeros(active+1, dtype=np.int16)
            for j in range(active-1, -1, -1):
                self.min_remaining[j] = self.min_remaining[j+1] + min(self.walk_counts[options[j]])
                self.max_remaining[j] = self.max_remaining[j+1] + max(self.walk_counts[options[j]])
            q = 64
            c2 = 7*self.n*(self.n-1)//2 - 9*sum(degrees)
            # With b reciprocal pairs fixed so far, future b only increases the
            # minimum required Perron root. Path counts of length >= 2 are
            # bounded geometrically by the maximum row degree.
            pole = self.pole_table[0,np.maximum(0,c2 - 9*np.arange(self.cap+1))]
            denominator = pole - max_degree*q
            self.walk_floor = np.where(
                denominator>0,
                ((pole**2-self.n*q*pole-sum(degrees)*q**2)*denominator)//q**3,
                -1,
            )
            perron_cap = 4*self.n-1
            self.walk_limit = (perron_cap**3 - 1 - 3*self.n*perron_cap**2
                               - 9*sum(degrees)*perron_cap)//27
            if self.min_remaining[0] <= self.walk_limit:
                self.prepare_options(degrees, active, options)
                self.search(degrees, active, options, 0, np.zeros(1, dtype=np.uint64),
                            np.zeros(1, dtype=np.uint8), np.full(1, cuts, dtype=np.uint8),
                            np.zeros(1, dtype=np.int16), step, np.zeros(1, dtype=np.uint8))


def ray_matrix(masks, numerator, denominator=1):
    return [[numerator*(1+((mask >> j) & 1)) + denominator*int(i==j)
             for j in range(len(masks))] for i, mask in enumerate(masks)]


def monomial_interpolation(samples):
    coefficients = [F(0)]*len(samples)
    basis = [F(1)]
    differences = samples[:]
    for degree in range(len(samples)):
        for j, value in enumerate(basis):
            coefficients[j] += differences[0]*value
        differences = [b-a for a,b in zip(differences,differences[1:])]
        new = [F(0)]*(len(basis)+1)
        for j, value in enumerate(basis):
            new[j] -= degree*value/(degree+1)
            new[j+1] += value/(degree+1)
        basis = new
    if any(x.denominator != 1 for x in coefficients):
        raise ArithmeticError("nonintegral Cramer coefficient")
    return [x.numerator for x in coefficients]


def cramer_ray(masks):
    n = len(masks)
    values = [[] for _ in masks]
    for step in range(n):
        matrix = ray_matrix(masks, 3+step)
        for j, column_values in enumerate(values):
            replaced = [row[:] for row in matrix]
            for row in replaced:
                row[j] = 1
            column_values.append(determinant(replaced))
    return [monomial_interpolation(samples) for samples in values]


def excludes_ray(masks):
    return any(p[0] < 0 and all(c <= 0 for c in p) for p in cramer_ray(masks))


def characteristic_for_matrix(matrix):
    n = len(matrix)
    coefficients = [1]
    power = matrix
    traces = []
    for k in range(1,n+1):
        traces.append(sum(power[i][i] for i in range(n)))
        value = sum((-1)**(j-1)*coefficients[k-j]*traces[j-1] for j in range(1,k+1))
        new, residue = divmod(value,k)
        if residue:
            raise ArithmeticError("inexact characteristic coefficient division")
        coefficients.append(new)
        if k < n:
            power = [[sum(power[i][j]*matrix[j][k] for j in range(n)) for k in range(n)]
                     for i in range(n)]
    return coefficients


def known_witness():
    masks = [160,24,290,128,320,130,10,272,10]
    lower, upper = map(F, ("3.01260594928563", "3.01260594928567"))
    if not is_hurwitz(characteristic_for_matrix(ray_matrix(masks,lower.numerator,lower.denominator))):
        raise ArithmeticError("nine-neuron witness is not stable at the lower endpoint")
    if is_hurwitz(characteristic_for_matrix(ray_matrix(masks,upper.numerator,upper.denominator))):
        raise ArithmeticError("nine-neuron witness is still stable at the upper endpoint")
    radius = upper-3
    for p in cramer_ray(masks):
        if p[0] <= sum(abs(c)*radius**j for j,c in enumerate(p[1:],1)):
            raise ArithmeticError("nine-neuron Cramer sign was not preserved")
    print("Nine-neuron witness stable at s=t=3.01260594928563 and not Hurwitz at 3.01260594928567.",
          flush=True)
    return len(masks)


RAY_FINITE = {
    9: ([160, 24, 290, 128, 320, 130, 10, 272, 10], [1, 1, 1, 1, 1, 1, 1, 1, 1]),
    10: ([128, 24, 10, 128, 260, 130, 35, 272, 3, 160], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    11: ([130, 516, 320, 128, 41, 130, 514, 260, 514, 128, 64], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    12: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 41, 2048, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    13: ([130, 24, 10, 128, 260, 130, 0, 272, 10, 4137, 4, 128, 22], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    14: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 0, 22, 260], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    15: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    16: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 4, 66], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    17: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    18: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 10, 16384, 66, 4098], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    19: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 256, 66, 66, 4098, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    20: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 66, 4098, 128, 66], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    21: ([130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    22: ([130, 24, 10, 128, 260, 130, 8192, 272, 10, 4137, 65540, 128, 22, 1048704, 256, 10, 2050, 4098, 128, 262146, 130, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    23: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    24: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    25: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 1048704, 4, 66, 66, 4098, 128, 66, 130, 128, 4098, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    26: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    27: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 4, 8192, 22, 128, 1048586, 81920, 66, 4098, 128, 10, 130, 128, 4098, 128, 67108866, 20482, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    28: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    29: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 2, 69634, 4098, 268435458, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    30: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    31: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 1073741826, 128, 1073741826, 128], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    32: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 536870914, 1073741826, 128, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    33: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 536870914, 69634, 4098, 1073741826, 1073741826, 128, 128, 4294967298, 1081360], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    34: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    35: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    36: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    37: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    38: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    39: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    40: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 8, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    41: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 9, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    42: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    43: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 10, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    44: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 268435458, 69634, 4098, 2, 128, 2], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 11, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    45: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1, 1, 9, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    46: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 9, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    47: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 10, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    48: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1, 1, 11, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    49: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 11, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    50: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 12, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    51: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 6, 1, 1, 1, 1, 1, 1, 13, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    52: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 13, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    53: ([130, 24, 10, 128, 260, 130, 128, 272, 10, 4137, 65540, 8192, 22, 128, 4, 66, 1048642, 4098, 128, 8194, 130, 128, 4098, 128, 1073741826, 69634, 4098, 1073741826, 536870914, 128, 128, 4294967298, 268435504, 1049601], [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 7, 1, 1, 1, 1, 1, 1, 14, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
}


def forward_differences(values):
    coefficients = []
    while values:
        coefficients.append(values[0])
        values = [right - left for left, right in zip(values, values[1:])]
    return coefficients


def principal_hurwitz(coefficients):
    h=len(coefficients)-1
    first=[[coefficients[k] if 0<=(k:=2*j+1-i)<=h else 0 for j in range(h)] for i in range(h)]
    matrix=[row[:] for row in first]
    minors=[]
    previous=1
    for i in range(h):
        pivot=matrix[i][i]
        if not pivot:
            return [determinant([row[:k] for row in first[:k]]) for k in range(1,h+1)]
        minors.append(pivot)
        for j in range(i+1,h):
            for k in range(i+1,h):
                x,rem=divmod(pivot*matrix[j][k]-matrix[j][i]*matrix[i][k],previous)
                if rem:
                    raise ArithmeticError("inexact Hurwitz determinant division")
                matrix[j][k]=x
            matrix[j][i]=0
        previous=pivot
    return minors


def value(p,x):
    y=F(0)
    for c in reversed(p):
        y=y*x+c
    return y


def compress(p):
    p=list(p)
    while len(p)>1 and p[-1]==0:
        p.pop()
    return p


@lru_cache(maxsize=512)
def monomial_to_bernstein(d,a,b):
    den=[comb(d,j) for j in range(d+1)]
    return tuple(tuple(sum(F(comb(k,j)*comb(i,j),den[j])*a**(i-j)*(b-a)**j
                           for j in range(min(k,i)+1)) for i in range(d+1)) for k in range(d+1))


def bernstein(p,a,b):
    matrix=monomial_to_bernstein(len(p)-1,a,b)
    return [sum(coef*c for coef,c in zip(row,p)) for row in matrix]


def positive_on(p,a,b,depth=0):
    p=compress(p)
    if value(p,a)<=0 or value(p,b)<=0:
        return False
    if min(bernstein(p,a,b))>0:
        return True
    if depth==10:
        return False
    middle=(a+b)/2
    return positive_on(p,a,middle,depth+1) and positive_on(p,middle,b,depth+1)


def weighted_pencil(masks, sizes, include_uniform):
    n = len(masks)
    rows = [[j for j in range(n) if mask >> j & 1] for mask in masks]
    powers = [[int(i==j) for j in range(n)] for i in range(n)]
    traces, coefficients = [], [1]
    for k in range(1,n+1):
        scaled = [[size*x for x in row] for size,row in zip(sizes,powers)]
        uniform = [sum(col) for col in zip(*scaled)] if include_uniform else [0]*n
        following = []
        for sources in rows:
            row = uniform[:]
            for j in sources:
                row = [a+b for a,b in zip(row,scaled[j])]
            following.append(row)
        powers = following
        traces.append(sum(powers[i][i] for i in range(n)))
        value = sum((-1)**(j-1)*coefficients[k-j]*traces[j-1] for j in range(1,k+1))
        coefficient, remainder = divmod(value,k)
        if remainder:
            raise ArithmeticError("inexact quotient characteristic coefficient")
        coefficients.append(coefficient)
    return coefficients


def weighted_active(masks, sizes, t, retain_unit=False):
    q,u = t.denominator,t.numerator
    pencil = weighted_pencil(masks, sizes, True)
    if not retain_unit:
        pencil = compress(pencil)
    n = len(pencil)-1
    return [sum(pencil[k]*math.comb(n-k,j-k)*q**(j-k)*u**k for k in range(j+1))
            for j in range(n+1)]


def quotient_equilibrium(masks, sizes, right):
    n = len(masks)
    rows = [[j for j in range(n) if mask >> j & 1] for mask in masks]
    denominator = weighted_pencil(masks,sizes,False)
    p = [[1]*n]
    for k in range(1,n):
        p.append([denominator[k]-sum(sizes[j]*p[-1][j] for j in row) for row in rows])
    if any(sum(sizes[j]*p[-1][j] for j in row)!=denominator[n] for row in rows):
        raise ArithmeticError("invalid quotient equilibrium identity")
    sign = 1 if value(denominator,F(3))>0 else -1
    if not all(positive_on([sign*x for x in polynomial],F(3),right)
               for polynomial in (denominator,*zip(*p))):
        raise ArithmeticError("quotient equilibrium did not remain positive")


def verify_all_sizes():
    low, high = map(F,("3.01260594928563","3.01260594928567"))
    if set(RAY_FINITE) != set(range(9,54)):
        raise ArithmeticError("incomplete finite witness set")
    for n,(masks,sizes) in sorted(RAY_FINITE.items()):
        if sum(sizes)!=n or min(sizes)<=0 or not any(masks):
            raise ArithmeticError(f"invalid quotient witness at size {n}")
        endpoint = low if n==9 else high
        quotient_equilibrium(masks,sizes,endpoint)
        if min(principal_hurwitz(weighted_active(masks,sizes,endpoint)),default=1)<=0:
            raise ArithmeticError(f"quotient at size {n} was not positive stable")
    masks = [24,4,1,32,34,3,1]
    core = [1,1,1,3,4,1]
    first = 54-sum(core)
    if any(mask & (1 << (len(masks)-1)) for mask in masks):
        raise ArithmeticError("the growing class changes the normalized equilibrium")
    quotient_equilibrium(masks,[*core,first],high)
    for h,row in enumerate(zip(*[principal_hurwitz(weighted_active(masks,[*core,k],high,True))
                                 for k in range(first,first+len(masks)+1)]),1):
        differences = forward_differences(list(row))
        if differences[0] <= 0 or min(differences)<0 or any(differences[h+1:]):
            raise ArithmeticError("unproved infinite quotient Hurwitz condition")
    print("Stable positive noncliques at every n>=9 through 3.01260594928563.",
          flush=True)
    print("The certificates at n>=10 extend through 3.01260594928567.",
          flush=True)


def certify():
    start = time.monotonic()
    upper = known_witness()
    verify_all_sizes()
    for n in range(2, upper):
        enumeration = Enumeration(n)
        for degree in range(1,n):
            enumeration.process(degree)
            if enumeration.witnesses:
                raise ArithmeticError(f"smaller witnesses: {enumeration.witnesses}")
            print(f"n={n}, maximum degree <= {degree}: {enumeration.seen} matrices, "
                  f"{enumeration.stable} positive-stable before the equilibrium test, "
                  f"{time.monotonic()-start:.1f}s", flush=True)
    print("No smaller stable positive nonclique anywhere on s=t>=3.", flush=True)
    print(json.dumps({"interval": [str(upper),str(upper)]}))


if __name__ == "__main__":
    certify()
