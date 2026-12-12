"""A 32-vertex unweighted Bd reducer. Integer Bernstein certificate."""
from itertools import combinations, combinations_with_replacement, permutations, product
from fractions import Fraction
from math import comb, isqrt
import json
import numpy as np

PART = (10, 10, 6, 6)
N = sum(PART)
DEN = 2175
FIXED = 1 << 36


def chain():
    # Four cliques. Their order along the path is 3,0,1,2.
    order = (3, 0, 1, 2)
    group = [g for g, size in enumerate(PART) for _ in range(size)]
    edges = [[v for v in range(N) if u != v and
              abs(order.index(group[u]) - order.index(group[v])) <= 1] for u in range(N)]
    assert [len(row) for row in edges] == [25]*20 + [15]*12

    def orbit(x):
        i,j,a,b = x
        return min(x, (j,i,b,a))

    all_states = product(*(range(k+1) for k in PART))
    states = sorted({orbit(x) for x in all_states if 0 < sum(x) < N},
                    key=lambda x:(sum(x),x))
    index = {x:i for i,x in enumerate(states)}
    dim = len(states)
    weight = np.zeros(dim,dtype=int)
    for u in range(N):
        x = tuple(int(i == group[u]) for i in range(4))
        weight[index[orbit(x)]] += 1
    assert len(states) == 3001 and sum(weight) == N
    counts = np.zeros((dim,2,4),dtype=int)
    target = np.full((dim,2,4),dim,dtype=int)
    h = np.zeros(dim,dtype=int)
    for pos,x in enumerate(states):
        mutant = [i < k for k,n in zip(x,PART) for i in range(n)]
        for u,row in enumerate(edges):
            for v in row:
                if mutant[u] != mutant[v]:
                    counts[pos, int(mutant[v]), group[v]] += 75//len(row)
        for sign in range(2):
            for j,rate in enumerate(counts[pos,sign]):
                if not rate:
                    continue
                dest = list(x)
                dest[j] += 1 - 2*sign
                if sum(dest) == N:
                    h[pos] += rate
                elif sum(dest):
                    target[pos,sign,j] = index[orbit(tuple(dest))]
    levels = [0]
    for k in range(1,N):
        levels.append(levels[-1]+sum(sum(x)==k for x in states))
    return states,weight,counts,target,h,levels



def endpoints(states, high):
    """Power coefficients of the endpoint interpolant of the scaled solution."""
    n = (10, 10, 6, 6)
    weights = ((355, 357, 585, 575), (357, 355, 575, 585),
               (585, 575, 925, 975), (575, 585, 975, 925))
    rows = []
    for x in states:
        i, j, a, b = map(int, x)
        x = (i, j, a, b)
        m = sum(x)
        f0 = Fraction(3 * (i + j) + 5 * (a + b), 120)
        # Each disagreeing pair is counted once, with its mutant member first.
        f1 = Fraction(sum(weights[u][v] * x[u] * (n[v] - x[v])
                          for u in range(4) for v in range(4)), 34800)
        y1 = 32 * f0
        if high:
            d1 = 496 * f0 - 32 * f1
            y0 = d0 = Fraction(int(m > 0))
            if m == 1:
                d0 -= Fraction(87 if i + j else 55, 75)
            rows.append([y0, d0, 3 * (y1 - y0) - 2 * d0 - d1,
                         d1 + d0 - 2 * (y1 - y0)])
        else:
            d1 = 32 * f1 + (32 * m - 528) * f0
            rows.append([y1 - d1, d1, Fraction(0), Fraction(0)])
    return rows


def system(data, high):
    states,weight,counts,target,h,levels = data
    dim = len(states)
    diag = counts.sum(axis=2)
    rows = np.arange(dim)
    def mat(sign):
        # Sentinel dim has zero value and is the boundary column.
        ind = np.column_stack((rows,target[:,sign]))
        coeff = np.column_stack((diag[:,sign if high else 1-sign],-counts[:,sign]))
        return ind,coeff
    m0,m1 = mat(0),mat(1)

    def multiply_exact(mat, v):
        ind,coef = mat
        total = 0
        padded = np.vstack((v,np.zeros((1,v.shape[1]),dtype=object)))
        for j in range(5):
            total = total + coef[:,j,None].astype(object)*padded[ind[:,j]]
        return total

    p = np.array(endpoints(states,high),dtype=object)*DEN
    assert all(x.denominator == 1 for x in p.flat)
    p = np.array([[int(x) for x in row] for row in p],dtype=object)
    assert list(weight.astype(object) @ p) == [DEN*N,0,0,0]
    rhs = np.repeat(h.astype(object)[:,None]*DEN,N,axis=1)
    rhs[:,:4] -= multiply_exact(m0,p)
    rhs[:,1:5] -= multiply_exact(m1,p)
    if high:
        assert not np.any(rhs[:,:2])
        rhs = rhs[:,2:]
    for _ in range(2):
        rhs = np.cumsum(rhs,axis=1)
        assert not np.any(rhs[:,-1])
        rhs = rhs[:,:-1]
    return m0,m1,rhs,weight,levels


def solve_taylor(m0,m1,levels,left,d,right,degree):
    # Untrusted floating-point search for a polynomial vector.
    dim = len(m0[0])
    center = left/d
    A = np.zeros((dim,dim+1))
    for c,(ind,coeff) in zip((1,center),(m0,m1)):
        np.add.at(A,(np.arange(dim)[:,None],ind),c*coeff)
    blocks = []
    start = 0
    for lo,hi,end in zip(levels,levels[1:],levels[2:]+[dim]):
        inv = np.linalg.inv(A[lo:hi,lo:hi])
        lower = A[lo:hi,start:lo].copy()
        pivot = inv @ A[lo:hi,hi:end]
        A[hi:end,hi:end] -= A[hi:end,lo:hi] @ pivot
        blocks.append((start,lo,hi,end,lower,inv,pivot))
        start = lo
    out = np.zeros((dim+1,degree+1))
    ind,coeff = m1
    for k in range(degree+1):
        v = out[:,k]
        if k < right.shape[1]:
            v[:dim] = right[:,k]
        if k:
            v[:dim] -= (out[ind,k-1]*coeff).sum(axis=1)/d
        else:
            v[:dim] += 0.0001
        for a,b,c,e,lower,inv,pivot in blocks:
            v[b:c] = inv @ (v[b:c]-lower @ v[a:b])
        for a,b,c,e,lower,inv,pivot in reversed(blocks):
            v[b:c] -= pivot @ v[c:e]
    candidate = np.rint(out*FIXED)
    assert np.all(np.isfinite(candidate)) and np.max(np.abs(candidate)) < 2**52
    return candidate.astype(np.int64)


def rational(data):
    """Exact arithmetic circuit. Block (u,v,B) gives B + u v^T / sum(v)."""
    states,weight,counts,target,h,levels = data
    n = len(states)
    lose,win,start = n,n+1,n+2
    wires = np.zeros((n+3,n+3),dtype=np.int32)
    initial = [(0,0)]
    for i in range(n):
        if weight[i]:
            wires[start,i] = len(initial)
            initial.append((int(weight[i]),0))
        for direction in (0,1):
            rates = {}
            for j in range(4):
                c = int(counts[i,direction,j])
                if not c:
                    continue
                k = int(target[i,direction,j])
                if k == n:
                    k = lose if direction else win
                rates[k] = rates.get(k,0)+c
            for k,c in rates.items():
                assert k != i and not wires[i,k]
                wires[i,k] = len(initial)
                initial.append((c,0) if direction else (0,c))
    blocks = []
    offset = len(initial)
    active = np.ones(n,dtype=bool)
    incoming = np.count_nonzero(wires,axis=0)
    outgoing = np.count_nonzero(wires,axis=1)
    for _ in range(n):
        cost = incoming[:n]*outgoing[:n]
        cost[~active] = n**3
        i = int(cost.argmin())
        assert active[i] and not wires[i,i]
        active[i] = False
        a = np.flatnonzero(wires[:,i])
        b = np.flatnonzero(wires[i])
        assert len(a) and len(b)
        ix = np.ix_(a,b)
        before = wires[ix]
        blocks.append((wires[a,i],wires[i,b],before))
        stop = offset+before.size
        assert stop < 2**31
        fresh = np.arange(offset,stop,dtype=np.int32).reshape(before.shape)
        fresh[a[:,None] == b] = 0
        wires[ix] = fresh
        wires[:,i] = wires[i] = 0
        added = (before == 0) & (fresh != 0)
        incoming[b] += added.sum(axis=0)-1
        outgoing[a] += added.sum(axis=1)-1
        offset = stop
    win_id,lose_id = int(wires[start,win]),int(wires[start,lose])
    assert win_id and lose_id and np.count_nonzero(wires) == 2
    return initial,blocks,win_id,lose_id


def verify_raw(data, high, left, d, y):
    """Check all original scaled Bellman inequalities in Bernstein form."""
    states, weight, counts, target, h, _ = data
    dim = len(states)
    assert y.shape[0] == dim + 1 and not np.any(y[-1])
    assert y.dtype == np.int64 and 1 <= left < d
    p = np.array(endpoints(states, high), dtype=object)*DEN
    assert all(x.denominator == 1 for x in p.flat)
    p = np.array([[int(x) for x in row] for row in p], dtype=object)
    guesses = np.column_stack((FIXED*p, DEN*y[:-1].astype(object)))

    def product_of(factors):
        ans = np.array([1], dtype=object)
        for factor in factors:
            ans = np.convolve(ans, factor)
        return ans

    # t = T/D, u = d*t - left = U/D for the parameter x >= 0.
    D = np.array([d, d], dtype=object)
    T = np.array([left-1, left+1], dtype=object)
    U = np.array([-d, d], dtype=object)
    endpoint = [D-T, D-T] + ([T,T] if high else [])
    assert y.shape[1] - 1 + len(endpoint) <= 30
    bases = [product_of([T]*i + [D]*(30-i)) for i in range(4)]
    bases.extend(product_of(endpoint + [U]*i + [D]*(30-i-len(endpoint)))
                 for i in range(y.shape[1]))
    # Restore the full proposal, scaled by DEN*FIXED*D^30.
    z = guesses @ np.array(bases, dtype=object)
    z = np.vstack((z, np.zeros((1,31), dtype=object)))
    terminal = DEN*FIXED*sum(product_of([T]*i + [D]*(31-i)) for i in range(32))
    residual = -h.astype(object)[:,None]*terminal
    for sign in (0,1):
        diag = D if high == (sign == 0) else T
        jump = D if sign == 0 else T
        a = counts[:,sign].sum(axis=1).astype(object)[:,None]*z[:-1]
        b = sum(counts[:,sign,i].astype(object)[:,None]*z[target[:,sign,i]]
                for i in range(4))
        residual[:,:-1] += diag[0]*a - jump[0]*b
        residual[:,1:] += diag[1]*a - jump[1]*b
    assert np.all(residual >= 0)
    gap = N*DEN*FIXED*product_of([D]*30) - weight.astype(object) @ z[:-1]
    shape = N*DEN*FIXED*product_of(endpoint + [D]*(30-len(endpoint)))
    assert np.all((210 if high else 10)*gap >= shape)
    assert min(gap) >= 0 and max(gap) > 0
    assert left == 1 or gap[0] > 0
    assert left + 1 == d or gap[-1] > 0


def check_tangencies():
    # Both sides have degree at most 11 in either variable.
    terms = [
        (p, (-1) ** sum(p[i] > p[j] for j in range(5) for i in range(j)))
        for p in permutations(range(5))
    ]
    for a in range(1, 13):
        for b in range(1, 13):
            d, D = a + b - 1, a + 2*b - 1
            K = a*D + b*d
            B = (
                (2*(D + b*d), 0, -2*b*d, 0, 1),
                (0, 2*(a*D + (b+1)*d), -2*a*D, -2*b*d, 1),
                (-2*(a-1)*D, -2*(b-1)*d, 2*a*D + 3*b*d, -b*d, 2),
                (0, -2*(b-1)*d, -a*D, a*D + 2*b*d, 1),
                (2*a*(a-1)*D**2, 2*b*(b-1)*d**2,
                 6*a*b*d*D + a*a*D**2, 2*b*b*d**2 + 2*a*b*d*D + a*a*D**2,
                 (2*(a+b)-1)*K),
            )
            det = 0
            for p, sign in terms:
                for i, j in enumerate(p):
                    sign *= B[i][j]
                det += sign
            c = a - 1
            J = a*c + 5*a*b + 3*b*(b-1)
            F = (c+2*b)*(c*(c+3*b) + c+2*b) - c*b**3
            if det != -16*a*b*K*J*F:
                raise ArithmeticError("incorrect tangency factorization")


def certify(data, high):
    m0,m1,rhs,weight,levels = system(data,high)
    size = rhs.shape[1]
    segments = [(1,8),(3,8),(5,8),(13,16),(29,32),(61,64),(63,64)]
    last = Fraction(0)
    for left,d in segments:
        assert Fraction(left-1,d) == last
        last = Fraction(left+1,d)
        scale = DEN*d**(size-1)
        lift = np.array([[comb(i,j)*left**(i-j)*d**(size-1-i) if j<=i else 0
                          for j in range(size)] for i in range(size)],dtype=object)
        right = np.array(rhs @ lift,dtype=float)/float(scale)
        # Some BLAS builds set spurious flags. Only the integer verifier can accept.
        with np.errstate(all="ignore"):
            y = solve_taylor(m0,m1,levels,left,d,right,24)
        verify_raw(data,high,left,d,y)
        print("r>=1" if high else "r<=1", "certified through t =",last)
    assert last == 1


def four_classes(limit=32):
    rows = [x for x in combinations_with_replacement(range(1, limit), 4)
            if sum(x) <= limit]
    parts = np.array(rows,dtype=np.int64)
    loops = np.array(list(product((0,1),repeat=4)),dtype=np.int64)
    parts = np.repeat(parts,len(loops),axis=0)
    loops = np.tile(loops,(len(rows),1))
    pairs = list(combinations_with_replacement(range(4),2))
    ix = {(i,j):t for t,(i,j) in enumerate(pairs)}
    ix.update({(j,i):t for t,(i,j) in enumerate(pairs)})
    moduli = (1000003,1000033)
    inv = {}
    for p in moduli:
        assert all(p%i for i in range(2,isqrt(p)+1))
        inv[p] = np.array([0]+[pow(d,-1,p) for d in range(1, limit)],dtype=np.int64)

    def maybe_zero(w, n, d, p):
        # Border the pair process by the source 1 and the derivative functional.
        u = inv[p][d]
        t = (w @ (u*n)[:,:,None])[:,:,0] - np.diagonal(w,axis1=1,axis2=2)*u
        A = np.zeros((11,11,len(d)),dtype=np.int64)
        for h,(i,j) in enumerate(pairs):
            A[h,h] = t[:,i] + t[:,j]
            A[h,10] = 1
            for a,b in ((i,j),(j,i)):
                for k in range(4):
                    copies = n[:,k] - (k == i) - (k == j)
                    A[h,ix[k,b]] -= copies*w[:,a,k]*u[:,k]
            if i == j:
                # No distinct pair exists inside a singleton class.
                gone = n[:,i] == 1
                A[h,:,gone] = 0
                A[h,h,gone] = 1
                count = n[:,i]*(n[:,i]-1)//2
            else:
                count = n[:,i]*n[:,j]
            A[10,h] = 4*count*w[:,i,j]*u[:,i]*u[:,j]
        A[10,10] = (n.sum(axis=1)-1)*(u*n).sum(axis=1)
        A %= p
        for _ in range(10):
            # Division-free condensation. A singular matrix stays singular,
            # including when a pivot vanishes.
            A = (A[0,0]*A[1:,1:] - A[1:,0:1]*A[0:1,1:]) % p
        return A[0,0] == 0

    total = regular = survived = connected = 0
    hits = []
    for graph in product((0,1),repeat=6):
        B = np.zeros((4,4),dtype=np.int64)
        for bit,(i,j) in zip(graph,combinations(range(4),2)):
            B[i,j] = B[j,i] = bit
        if not np.all(np.linalg.matrix_power(B+np.eye(4,dtype=np.int64),3)):
            continue
        connected += 1
        W = np.tile(B,(len(parts),1,1))
        for i in range(4):
            W[:,i,i] = loops[:,i]
        degree = (W @ parts[:,:,None])[:,:,0]-loops
        keep = np.ptp(degree,axis=1)>0
        total += len(parts)
        regular += len(parts)-int(keep.sum())
        active = np.flatnonzero(keep)
        for p in moduli:
            if not len(active):
                break
            active = active[maybe_zero(W[active],parts[active],degree[active],p)]
            if p == moduli[0]:
                survived += len(active)
        for i in active:
            hits.append((graph, tuple(map(int, parts[i])), tuple(map(int, loops[i]))))
    assert connected == 38
    expected = [
        (graph, (6,6,10,10), (1,1,1,1))
        for graph in ((0,0,1,1,0,1), (0,1,0,0,1,1))
    ]
    assert hits == (expected if limit == 32 else [])
    print('surviving descriptions', hits)
    print('templates',connected,'descriptions',total,'regular',regular,'survived first',survived)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    check_tangencies()
    four_classes(32)
    data = chain()
    initial,blocks,win,lose = rational(data)
    print("Phi circuit",len(initial),"inputs",len(blocks),"eliminations",win,lose)
    del initial,blocks
    for high in (False,True):
        certify(data,high)
    print(json.dumps({"interval":["1","1"]}))


if __name__ == "__main__":
    main()
