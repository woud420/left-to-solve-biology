"""Classify minimal nonclique CTLN supports with integer certificates."""
from collections import deque
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, lcm
import json

import numpy as np


def labelled_representatives(n):
    width = n - 1
    row_limit = 1 << width
    column_lists = [[j for j in range(n) if i != j] for i in range(n)]
    moves = []
    for order in permutations(range(n)):
        tables = []
        for i, columns in enumerate(column_lists):
            dest = order[i]
            table = []
            for row in range(row_limit):
                recoded = 0
                for k, j in enumerate(columns):
                    if row & (1 << k):
                        new_col = order[j] - int(order[j] > dest)
                        recoded |= 1 << (width * dest + new_col)
                table.append(recoded)
            tables.append(table)
        moves.append(tables)

    marked = bytearray(1 << (n*width))
    for code in range(len(marked)):
        if marked[code]:
            continue
        rows = [(code >> (width*i)) & (row_limit-1) for i in range(n)]
        for tables in moves:
            image = 0
            for table, row in zip(tables, rows):
                image |= table[row]
            marked[image] = 1
        yield tuple(sum(((row >> k) & 1) << j for k,j in enumerate(columns))
                    for row,columns in zip(rows,column_lists))


def canonical(rows):
    n = len(rows)
    keys = [(row.bit_count(), sum((r >> i) & 1 for r in rows)) for i,row in enumerate(rows)]
    order = sorted(range(n), key=keys.__getitem__)
    ties = [[v for v in order if keys[v] == keys[i]] for i in range(n)]
    distinct = []
    for i in order:
        if ties[i] not in distinct:
            distinct.append(ties[i])

    def visit(group, prefix):
        if group < len(distinct):
            return min(visit(group+1, prefix+suffix) for suffix in permutations(distinct[group]))
        return tuple(sum(((rows[i] >> j) & 1) << k for k,j in enumerate(prefix)) for i in prefix)

    return visit(0, ())


def halve(coefficients):
    width = len(coefficients)
    left, right = [0]*width, [0]*width
    layer = list(coefficients)
    for level in range(width):
        shift = width-level-1
        left[level] = layer[0] << shift
        right[shift] = layer[-1] << shift
        layer = [a+b for a,b in zip(layer,layer[1:])]
    return left, right


def permission_candidate(forms, depth=0):
    if any(max(poly) <= 0 for poly in forms):
        return False
    if depth == 8 or all(min(poly) > 0 for poly in forms):
        return True
    children = zip(*(halve(poly) for poly in forms))
    return any(permission_candidate(child, depth+1) for child in children)


def screen(rows):
    """Return row words whose exact permission conditions survive."""
    n = rows.shape[-1]
    columns = np.arange(n, dtype=np.int32)
    N = (rows[:, :, None] >> columns[None, None, :]) & 1
    indegree, outdegree = N.sum(axis=2), N.sum(axis=1)
    arc_count = indegree.sum(axis=1)
    keep = (arc_count > 0) & (arc_count < comb(n,2)) & ~np.any((indegree == 0) & (outdegree != 0),axis=1)
    N = N[keep]
    rows = rows[keep]
    identity = np.eye(n, dtype=np.int32)
    C = np.tile(identity, (len(N),1,1))
    coeffs = [np.ones((len(N),n), dtype=np.int64)]
    for k in range(1,n):
        C = N @ C
        trace = np.trace(C, axis1=1, axis2=2).astype(np.int32)
        if np.any(trace % k):
            raise ArithmeticError("nonintegral characteristic coefficient")
        C -= (trace//k)[:,None,None]*identity
        coeffs.append(((-1)**k)*C.sum(axis=2))
    degree = n-1
    denom = lcm(*(comb(degree,j) for j in range(n)))
    basis = np.array([[comb(k,j)*2**(k-j)*(denom//comb(degree,j)) if j <= k else 0
                        for j in range(n)] for k in range(n)], dtype=np.int64)
    forms = np.stack(coeffs,axis=2) @ basis
    possible = ~np.any(forms.max(axis=2) <= 0, axis=1)
    for row, form in zip(rows[possible], forms[possible]):
        if permission_candidate(form.tolist()):
            yield tuple(map(int,row))


def screened_topologies(n, bases):
    per_side = 1 << (n-1)
    words = np.arange(per_side,dtype=np.int32)
    positions = np.arange(n-1,dtype=np.int32)
    new_column = (((words[:,None] >> positions) & 1) << (n-1))[:,None,:]
    incoming = np.tile(words, per_side)
    labels = set()
    for start in range(0,len(bases),24):
        group = np.array(bases[start:start+24],dtype=np.int32)
        rows = np.empty((len(group),per_side,per_side,n),dtype=np.int32)
        rows[:,:,:,:-1] = group[:,None,None,:] | new_column
        rows[:,:,:,n-1] = incoming.reshape(per_side,per_side)
        for survivor in screen(rows.reshape(-1,n)):
            labels.add(canonical(survivor))
    return sorted(labels)


def shift_by_two(values):
    return [sum(values[k]*comb(k,j)*2**(k-j) for k in range(j,len(values)))
            for j in range(len(values))]


def characteristic(rows):
    """Build the coefficients of w det(z I + K), with w=beta-2 and r=w*tau-1."""
    n = len(rows)
    integer_N = np.array([[(row >> j) & 1 for j in range(n)] for row in rows], dtype=np.int64)
    identity = np.eye(n,dtype=np.int64)
    C = identity.copy()
    determinant = [1]
    actions = [[1]*n]
    for k in range(1,n+1):
        product = integer_N @ C
        diagonal = int(np.trace(product))
        if diagonal % k:
            raise ArithmeticError("nonintegral characteristic coefficient")
        C = product-(diagonal//k)*identity
        sign = (-1)**k
        determinant.append(-sign*(diagonal//k))
        if k < n:
            actions.append([sign*int(value) for value in C.sum(axis=1)])

    coefficients = [{(1,0): 1}]
    for k in range(1,n+1):
        ordinary = shift_by_two([determinant[j]*comb(n-j,k-j) for j in range(k+1)])
        update = shift_by_two([sum(actions[j])*comb(n-1-j,k-1-j) for j in range(k)])
        result = {}
        for i,value in enumerate(ordinary):
            if value:
                result[i+1,0] = value
        for i,value in enumerate(update):
            if value:
                result[i,0] = result.get((i,0),0)+value
                result[i,1] = value
        coefficients.append({degree:value for degree,value in result.items() if value})
    permission = [{(i,0):value for i,value in enumerate(shift_by_two(col)) if value}
                  for col in zip(*actions)]
    return coefficients, permission


def linear_combination(*terms):
    out = {}
    for scale,poly in terms:
        for deg,value in poly.items():
            out[deg] = out.get(deg,0)+scale*value
    return {deg:value for deg,value in out.items() if value}


def product(*terms):
    result = {(0,0): 1}
    for term in terms:
        out = {}
        for (i,j),value in result.items():
            for (k,l),other in term.items():
                out[i+k,j+l] = out.get((i+k,j+l),0)+value*other
        result = {deg:value for deg,value in out.items() if value}
    return result


def leading_hurwitz(P, order):
    H = [[P[2*j-i+1] if 0 <= 2*j-i+1 < len(P) else {}
          for j in range(order)] for i in range(order)]
    terms = []
    for perm in permutations(range(order)):
        factors = [H[i][j] for i,j in enumerate(perm)]
        if all(factors):
            inversions = sum(a>b for a,b in combinations(perm,2))
            terms.append(((-1)**inversions,product(*factors)))
    return linear_combination(*terms)


def bernstein(form):
    if not form:
        return [[0]]
    least_x = min(i for i,j in form)
    least_y = min(j for i,j in form)
    dx,dy = max(i for i,j in form)-least_x,max(j for i,j in form)-least_y
    scale_x = lcm(*(comb(dx,i) for i in range(dx+1)))
    scale_y = lcm(*(comb(dy,j) for j in range(dy+1)))
    return [[form.get((i+least_x,j+least_y),0)*(scale_x//comb(dx,i))*(scale_y//comb(dy,j))
             for j in range(dy+1)] for i in range(dx+1)]


def split(form, axis):
    if len(form) == len(form[0]) == 1:
        return form,form
    if axis == 0:
        left,right = zip(*(halve(column) for column in zip(*form)))
        return list(zip(*left)),list(zip(*right))
    left,right = zip(*(halve(row) for row in form))
    return left,right


def exclude(forms, level_limit=40):
    queue = deque([(forms,0)])
    visits = 0
    while queue:
        box,level = queue.popleft()
        visits += 1
        if any(max(map(max,coeffs)) <= 0 for coeffs in box):
            continue
        if level >= level_limit or visits > 3000:
            return False
        queue.extend((child,level+1) for child in zip(*(split(coeffs,level%2) for coeffs in box)))
    return True


def hermite_biehler(P):
    if len(P) < 6:
        return []
    odd_discriminant = linear_combination((1,product(P[3],P[3])),(-4,product(P[1],P[5])))
    if len(P) == 6:
        return [odd_discriminant]
    a,b,c,d = P[0],P[2],P[4],P[6]
    return [
        odd_discriminant,
        linear_combination((1,product(b,b)),(-3,product(a,c))),
        linear_combination((1,product(c,c)),(-3,product(b,d))),
        linear_combination((1,product(b,b,c,c)),(-4,product(a,c,c,c)),(-4,product(b,b,b,d)),
                           (-27,product(a,a,d,d)),(18,product(a,b,c,d))),
    ]


def stable_positive_at(rows, epsilon, delta):
    w = delta/epsilon-1
    tau = 1/epsilon-1
    r = w*tau-1
    if w <= 0 or r <= 0:
        raise ArithmeticError("illegal parameters")
    P, permission = characteristic(rows)

    def evaluate(coeffs):
        return sum(value*w**i*r**j for (i,j),value in coeffs.items())

    if not all(evaluate(poly)>0 for poly in permission+P[1:]):
        raise ArithmeticError("nonpositive coefficient or permission numerator")
    if not all(evaluate(leading_hurwitz(P,k))>0 for k in range(2,len(P)-1)):
        raise ArithmeticError("nonpositive Hurwitz minor")
    # The test includes all principal matrices and all Cramer numerators.
    for size in range(1,len(rows)+1):
        for support in combinations(range(len(rows)),size):
            induced = tuple(sum(((rows[i] >> j)&1) << a for a,j in enumerate(support)) for i in support)
            sub_P,sub_permission = characteristic(induced)
            if any(evaluate(poly)==0 for poly in sub_permission+[sub_P[-1]]):
                raise ArithmeticError("degenerate witness")


WITNESSES = {
    (8,8,24,48,33,22): (Fraction(1,41),Fraction(16,615)),
    (8,8,24,48,34,22): (Fraction(1,41),Fraction(16,615)),
    (8,12,24,48,33,21): (Fraction(15,511),Fraction(480,15841)),
}


def bernstein_on_segment(poly, upper):
    """Bound every coefficient in r using Bernstein form in w on [0, upper]."""
    for power in sorted({j for _,j in poly}):
        degree = max(i for i,j in poly if j == power)
        for k in range(degree+1):
            bound = sum(poly.get((i,power),0) * upper**i * Fraction(comb(k,i),comb(degree,i))
                        for i in range(k+1))
            if bound <= 0:
                return False
    return bool(poly)


def verify_phase_comparison():
    geneson = (8,8,24,48,33,22)
    twin_variant = (8,8,24,48,34,22)
    third = (8,12,24,48,33,21)
    if characteristic(geneson) != characteristic(twin_variant):
        raise ArithmeticError("the twin variant changes the phase polynomials")

    P, permission = characteristic(third)
    obstruction = {(0,0): 1, (1,0): -10, (2,0): -23, (3,0): -19, (4,0): -7, (5,0): -1}
    if permission[1] != obstruction:
        raise ArithmeticError("incorrect phase boundary polynomial")
    low, high = Fraction("0.08302480385504"),Fraction("0.08302480385505")

    def value(w):
        return sum(coeff*w**i for (i,_),coeff in obstruction.items())

    if not value(low) > 0 > value(high):
        raise ArithmeticError("incorrect phase boundary isolation")
    others = permission[:1]+permission[2:]+P[1:]+[leading_hurwitz(P,k) for k in range(2,6)]
    if not all(bernstein_on_segment(poly,Fraction("0.084")) for poly in others):
        raise ArithmeticError("the third topology has an unverified stability margin")
    print(json.dumps({"third_topology_ratio_cap": ["1.08302480385504","1.08302480385505"]}))


def main():
    expected_canonical = {1:1,2:3,3:16,4:218,5:9608}
    observed = {}
    for n in range(2,7):
        bases = list(labelled_representatives(n-1))
        if len(bases) != expected_canonical[n-1]:
            raise ArithmeticError("incorrect labelled cover")
        survivors = screened_topologies(n,bases)
        excluded_first = 0
        excluded_extra = 0
        for rows in survivors:
            if n == 6 and rows in WITNESSES:
                stable_positive_at(rows,*WITNESSES[rows])
                observed[rows] = WITNESSES[rows]
                continue
            P,permission = characteristic(rows)
            basic = [bernstein(poly) for poly in permission+P[1:]]
            if any(max(map(max,coeffs)) <= 0 for coeffs in basic):
                excluded_first += 1
                continue
            full = basic + [bernstein(leading_hurwitz(P,k)) for k in range(2,n)]
            if exclude(full,level_limit=24):
                excluded_first += 1
                continue
            if exclude(full+[bernstein(poly) for poly in hermite_biehler(P)]):
                excluded_extra += 1
                continue
            raise ArithmeticError(f"unresolved graph n={n}, rows={rows}")
        print("order",n,"bases",len(bases),"survivors",len(survivors),"excluded",
              excluded_first,excluded_extra,flush=True)
    if set(observed) != set(WITNESSES):
        raise ArithmeticError("the enumeration lost a certified witness")
    for rows,(epsilon,delta) in sorted(observed.items()):
        print(json.dumps({"rows": rows, "epsilon": str(epsilon), "delta": str(delta)}))
    verify_phase_comparison()
    print(json.dumps({"interval": ["6", "6"]}))


if __name__ == "__main__":
    main()
