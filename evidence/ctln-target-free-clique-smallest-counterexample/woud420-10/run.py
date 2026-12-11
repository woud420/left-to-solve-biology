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
    certify_common_parameter()
    print(json.dumps({"interval": ["6", "6"]}))




def certify_common_parameter():
    """Verify a common globally nondegenerate parameter pair for all orders n>=6."""
    from fractions import Fraction
    import json

    D=83
    TAU=42
    BETA_NUM=168
    SIX=(8,8,24,48,33,22)
    SEVEN=(0,16,16,48,96,66,44)
    ROOT=(64,128,32,32,96,192,132,88)
    GROW=(0,1)


    def determinant(matrix):
        a=[row.copy() for row in matrix]
        denominator=sign=1
        for j in range(len(a)-1):
            pivot=next((i for i in range(j,len(a)) if a[i][j]),None)
            if pivot is None:
                return 0
            if pivot!=j:
                a[j],a[pivot]=a[pivot],a[j]
                sign=-sign
            for i in range(j+1,len(a)):
                for k in range(j+1,len(a)):
                    a[i][k],rem=divmod(a[j][j]*a[i][k]-a[i][j]*a[j][k],denominator)
                    if rem:
                        raise ArithmeticError("nonexact Bareiss division")
            denominator=a[j][j]
        return sign*a[-1][-1]


    def coefficients(matrix):
        """The integer coefficients of det(z I + A)."""
        n=len(matrix)
        result=[1]
        previous=[[int(i==j) for j in range(n)] for i in range(n)]
        for k in range(1,n+1):
            product=[[sum(matrix[i][s]*previous[s][j] for s in range(n))
                      for j in range(n)] for i in range(n)]
            term,rem=divmod(sum(product[i][i] for i in range(n)),k)
            if rem:
                raise ArithmeticError("nonexact characteristic division")
            result.append(term if k % 2 else -term)
            for i in range(n):
                product[i][i]-=term
            previous=product
        if any(value for row in previous for value in row):
            raise ArithmeticError("failed Cayley–Hamilton control")
        return result


    def quotient(rows,vertices=(),count=1,residue=0):
        n=len(rows)
        sizes=[1]*n
        for i,vertex in enumerate(vertices):
            sizes[vertex]=count+int(i<residue)
        return [[D*int(i==j)+(TAU*D+BETA_NUM*((rows[i]>>j)&1))*sizes[j]
                 for j in range(n)] for i in range(n)]


    def conditions(matrix):
        n=len(matrix)
        p=coefficients(matrix)
        h=[determinant([[p[2*j-i+1] if 0<=2*j-i+1<=n else 0 for j in range(k)]
                        for i in range(k)]) for k in range(1,n+1)]
        cramer=[determinant([row[:j]+[1]+row[j+1:] for row in matrix]) for j in range(n)]
        if determinant(matrix)!=p[-1]:
            raise ArithmeticError("determinant disagrees with the characteristic constant")
        return h,cramer


    def first_differences(values,degree):
        work=list(values)
        coefficients=[]
        for _ in range(degree+1):
            coefficients.append(work[0])
            work=[b-a for a,b in zip(work,work[1:])]
        if any(work):
            raise ArithmeticError("polynomial degree control failed")
        return coefficients


    def verify_tail(rows,grow):
        n=len(rows)
        if any(row & (1 << j) for j in grow for row in rows):
            raise ArithmeticError("growing classes must have zero missing columns")
        records=[]
        for residue in range(len(grow)):
            inputs=[conditions(quotient(rows,grow,k,residue)) for k in range(1,n+3)]
            hurwitz=[first_differences((data[0][j] for data in inputs),j+1) for j in range(n)]
            permission=[first_differences((data[1][j] for data in inputs),0) for j in range(n)]
            if not all(min(c)>0 for c in hurwitz+permission):
                raise ArithmeticError("forward-difference certificate failed")
            records.append({"residue":residue,
                "hurwitz_positive_degrees":[sum(v>0 for v in row)-1 for row in hurwitz],
                "permission_positive_degrees":[sum(v>0 for v in row)-1 for row in permission]})
        return {"rows":rows,"grow":grow,"certified_residues":records}



    def verify_root(rows):
        if not any(rows) or any(row & (1 << i) for i,row in enumerate(rows)):
            raise ArithmeticError("witness requires a loopless nonclique")
        h,cramer=conditions(quotient(rows))
        if min(h+cramer)<=0:
            raise ArithmeticError(f"unstable or nonpositive witness: {rows}")
        return {"rows":rows,"order":len(rows)}


    def main():
        epsilon=Fraction(1,1+TAU)
        delta=epsilon*(Fraction(BETA_NUM,D)-1)
        if not 0<epsilon<delta/(1+delta):
            raise ArithmeticError("illegal parameters")
        if D%2!=1 or (TAU*D)%2 or BETA_NUM%2:
            raise ArithmeticError("parity must certify global nondegeneracy")
        print(json.dumps({"epsilon":str(epsilon),"delta":str(delta)}))
        print(json.dumps(verify_root(SIX)))
        print(json.dumps(verify_root(SEVEN)))
        verify_root(ROOT)
        print(json.dumps(verify_tail(ROOT,GROW)))


    if __name__=="__main__":
        main()

    main()



"""Exact legal parameter region of the first two six-vertex CTLN supports."""

from fractions import Fraction
from math import gcd, lcm


def phase_trim(poly):
    values=list(poly)
    while values and not values[-1]:
        values.pop()
    return values


def phase_plus(a,b,sign=1):
    out=[0]*max(len(a),len(b))
    for i,x in enumerate(a):
        out[i]+=x
    for i,x in enumerate(b):
        out[i]+=sign*x
    return phase_trim(out)


def phase_multiply(a,b):
    if not a or not b:
        return []
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                out[i+j]+=x*y
    return phase_trim(out)


def phase_exact_division(a,b):
    work=list(a)
    quotient=[0]*max(0,len(work)-len(b)+1)
    while len(work)>=len(b):
        shift=len(work)-len(b)
        factor,remainder=divmod(work[-1],b[-1])
        if remainder:
            raise ArithmeticError("nonintegral polynomial quotient in Bareiss reduction")
        quotient[shift]=factor
        for i,x in enumerate(b):
            work[i+shift]-=factor*x
        work=phase_trim(work)
    if work:
        raise ArithmeticError("nonzero polynomial remainder in Bareiss reduction")
    return phase_trim(quotient)


def phase_determinant(matrix):
    values=[[list(x) for x in row] for row in matrix]
    n=len(values)
    divisor=[1]
    sign=1
    for i in range(n-1):
        pivot=next((j for j in range(i,n) if values[j][i]),None)
        if pivot is None:
            return []
        if pivot!=i:
            values[i],values[pivot]=values[pivot],values[i]
            sign=-sign
        for j in range(i+1,n):
            for k in range(i+1,n):
                a=phase_multiply(values[i][i],values[j][k])
                b=phase_multiply(values[j][i],values[i][k])
                values[j][k]=phase_exact_division(phase_plus(a,b,-1),divisor)
        divisor=values[i][i]
    return [sign*c for c in values[-1][-1]]


def phase_resultant(a,b):
    m,n=len(a)-1,len(b)-1
    rows=[]
    for coefficients,repeats in ((a,n),(b,m)):
        for k in range(repeats):
            rows.append([[] for _ in range(k)]+coefficients[::-1]+
                        [[] for _ in range(repeats-k-1)])
    return phase_determinant(rows)


def phase_evaluate(poly,x):
    answer=0
    for c in reversed(poly):
        answer=answer*x+c
    return answer


def phase_derivative(poly):
    return phase_trim(i*c for i,c in enumerate(poly) if i)


def phase_primitive(poly):
    if not poly:
        return []
    denominator=lcm(*(x.denominator for x in poly))
    integers=[int(x*denominator) for x in poly]
    common=gcd(*integers)
    return [x//common for x in integers]


def phase_poly_remainder(a,b):
    remainder=list(map(Fraction,a))
    while len(remainder)>=len(b):
        offset=len(remainder)-len(b)
        correction=remainder[-1]/b[-1]
        for j,c in enumerate(b):
            remainder[j+offset]-=c*correction
        remainder=phase_trim(remainder)
    return remainder


def phase_sturm_sequence(poly):
    values=phase_trim(poly)
    if not values:
        raise ArithmeticError("zero polynomial has no isolated-root count")
    eliminated=next(i for i,c in enumerate(values) if c)
    values=values[eliminated:]
    if len(values)==1:
        return [values]
    chain=[values,phase_derivative(values)]
    while next_poly:=phase_primitive([-x for x in phase_poly_remainder(chain[-2],chain[-1])]):
        chain.append(next_poly)
    return chain


def phase_root_count(chain,a,b):
    if phase_evaluate(chain[0],a)==0 or phase_evaluate(chain[0],b)==0:
        raise ArithmeticError("Sturm endpoint is a root")

    def variation(value):
        signs=[x>0 for q in chain if (x:=phase_evaluate(q,value))]
        return sum(left!=right for left,right in zip(signs,signs[1:]))

    return variation(a)-variation(b)


def phase_coefficient_columns(bivariate):
    columns=[]
    for j in range(1+max(q for p,q in bivariate)):
        columns.append(phase_trim(bivariate.get((i,j),0) for i in range(1+max(p for p,q in bivariate))))
    return columns


def phase_around(value):
    center=Fraction(value)
    half=Fraction("0.00000000000002")
    return (center-half,center+half)


phase_LIMIT=Fraction("0.325")
phase_A3=("0.1390720375393646","0.14898293885512176","0.15998506483434732","0.17211777953392135")
phase_A4=("0.12846147981266515","0.13663493930692355","0.14572187142835502",
    "0.1558255614263959","0.16704060911104082")
phase_A5=("0.1271613677976398","0.13386334248112655","0.1411571442923529",
    "0.14906331030461054","0.1575403580771037","0.16635502784914352")
phase_B5=("0.21319228620397798","0.20933343255253595","0.20575868977713924",
    "0.2024994113068665","0.19965233905994478","0.19750367065544278")


def phase_check_roots(poly,windows):
    chain=phase_sturm_sequence(poly)
    p=chain[0]
    if phase_evaluate(p,0)<=0 or phase_root_count(chain,Fraction(0),phase_LIMIT)!=len(windows):
        raise ArithmeticError("incorrect overall coefficient root count")
    signs=iter([1,-1,1,-1])
    for a,b in windows:
        if phase_root_count(chain,a,b)!=1:
            raise ArithmeticError("did not isolate an individual coefficient root")
        sign=next(signs)
        if sign*phase_evaluate(p,a)<=0 or sign*phase_evaluate(p,b)>=0:
            raise ArithmeticError("coefficient root does not change sign")


def phase_verify_complete_phase(characteristic, leading_hurwitz, factors):
    first=(8,8,24,48,33,22)
    second=(8,8,24,48,34,22)
    P,permission=characteristic(first)
    if (P,permission)!=characteristic(second):
        raise ArithmeticError("the two graph families differ")
    if phase_coefficient_columns(permission[4])!=[[1,-2,-3,-1]]:
        raise ArithmeticError("unexpected fifth equilibrium numerator")
    phase_check_roots([1,-2,-3,-1],[phase_around("0.324717957244746")])
    for poly in permission[:4]+permission[5:]+P+[leading_hurwitz(P,2)]:
        for column in phase_coefficient_columns(poly):
            if column:
                phase_check_roots(column,[])

    H={k:phase_coefficient_columns(leading_hurwitz(P,k)) for k in (3,4,5)}
    mapping={3:tuple((phase_around(x),) for x in phase_A3),4:tuple((phase_around(x),) for x in phase_A4),
             5:tuple((phase_around(x),phase_around(y)) for x,y in zip(phase_A5,phase_B5))}
    for key in (3,4,5):
        bounds=mapping[key]
        if len(H[key])!=len(bounds):
            raise ArithmeticError("incorrect Hurwitz degree in the second parameter")
        for poly,windows in zip(H[key],bounds):
            phase_check_roots(poly,windows)
        if not all(a[0][1]<b[0][0] for a,b in zip(bounds,bounds[1:])):
            raise ArithmeticError("incorrect order of the first roots")

    low,high=phase_around(phase_A5[0]),phase_around(phase_A5[-1])
    if not high[1]<phase_around(phase_A4[-1])[0]<phase_around(phase_A4[-1])[1]<min(phase_around(y)[0] for y in phase_B5):
        raise ArithmeticError("the exclusion strips did not overlap")
    for key in (3,4):
        if not (low[1]<mapping[key][0][0][0] and high[1]<mapping[key][-1][0][0]):
            raise ArithmeticError("incorrect sign at a boundary of the transition strip")
        exact=phase_resultant(H[5],H[key])
        content,listed=factors[str(key)]
        recomposed=[content]
        for factor,multiplicity in listed:
            for _ in range(multiplicity):
                recomposed=phase_multiply(recomposed,factor)
            if phase_root_count(phase_sturm_sequence(factor),low[0],high[1]):
                raise ArithmeticError("a smaller Hurwitz determinant can meet the stability boundary")
        if not exact or recomposed!=exact:
            raise ArithmeticError("incorrect resultant factorization")

    for term in H[5]:
        D=phase_derivative(term)
        if phase_evaluate(D,low[0])>=0 or phase_root_count(phase_sturm_sequence(D),low[0],high[1]):
            raise ArithmeticError("the stability boundary did not increase")

    return {"all_legal_second_parameters_w_below":["0.12716136779761","0.12716136779767"],
            "absence_at_or_above_w":["0.16635502784912","0.16635502784917"],
            "exact_transition_polynomial":"fifth Hurwitz determinant",
            "transition_is_unique_and_strictly_increasing":True,
            "permission_ceiling_w":["0.32471795724470","0.32471795724479"]}



PHASE_FACTORS = {'3': [55296, [[[-1536, -1280, 19968, 93888, 215424, 333840, 365680, 285572, 156398, 57848, 13143, 1432], 2], [[294912, 491520, 1015808, 1327104, 1283072, 891904, 553984, 327424, 185408, 88640, 39760, 16944, 6688, 2072, 595, 146, 27], 2], [[0, 1], 21]]], '4': [331776, [[[192, 520, 704, 540, 257, 76, 16, 4, 1], 1], [[-18048, -180832, -857472, -2569608, -5431796, -8544000, -10240173, -9342212, -6238010, -2591740, 2003, 1032890, 978509, 565932, 231560, 68186, 13923, 1780, 108], 1], [[-1536, -1280, 19968, 93888, 215424, 333840, 365680, 285572, 156398, 57848, 13143, 1432], 2], [[294912, 491520, 1015808, 1327104, 1283072, 891904, 553984, 327424, 185408, 88640, 39760, 16944, 6688, 2072, 595, 146, 27], 2], [[0, 1], 26]]]}

if __name__ == "__main__":
    print(json.dumps(phase_verify_complete_phase(characteristic,leading_hurwitz,PHASE_FACTORS)))
    main()
