"""Exact CTLN witnesses using a Chebyshev recurrence."""
from fractions import Fraction as F
from math import comb, gcd, ceil
import json


def folded_weights(m):
    h = [0]*m
    for j in range(m):
        i = m-1-2*j
        h[i if i >= 0 else -1-i] = m-j
    assert sorted(h) == list(range(1,m+1))
    return h


def universal(t):
    m, c = ceil(4*t), 64
    d = c*m*(m+1)
    return (m, c, d, d//8, [8*r for r in folded_weights(m)], 96*m*m*d)


def graph(m, c, d, second, aux, last):
    assert min(m,c,d,last) > 0 and len(aux) == m
    assert min(second,*aux) >= 0 and second+sum(aux) <= d
    sizes, rows = [1], [{}]

    def add(size, row):
        assert size > 0 and all(0 <= j < len(rows) and 0 <= v <= sizes[j]
                                for j,v in row.items())
        sizes.append(size)
        rows.append({j:v for j,v in row.items() if v})
        return len(rows)-1

    anchor, ordinary = [], []
    for i in range(m+1):
        row = {j:c*(i-k) for k,j in enumerate(ordinary)}
        anchor.append(add(1, {0:1, **row}))
        if i < m:
            ordinary.append(add(2*c*(m-i), {anchor[i]:1}))
    outputs = []
    for i in range(m):
        row = {j:c*(2*(m-1-k)-max(i-k,0)) for k,j in enumerate(ordinary)}
        a = add(1, {0:1, **row})
        outputs.append(add(1, {a:1}))

    top = {}
    for i in range(m):
        row = {anchor[i]:1}
        if i:
            row[ordinary[i-1]] = 1
        w = add(c*(m-i),row)
        top[w] = sizes[w]
    single = {anchor[m]:1,ordinary[-1]:1}
    rest = d-second-sum(aux)
    if rest:
        top[add(rest,single)] = rest
    if second:
        top[add(second,{anchor[m]:1,ordinary[-1]:2})] = second
    for i,r in enumerate(aux):
        if r:
            top[add(r,{**single,outputs[i]:1})] = r
    rows[0] = top
    add(last,{0:1})
    S = c*m*(m+1)//2
    assert sum(sizes) == last+3*S+d+3*m+2
    assert sum(top.values()) == S+d
    assert all(i != j and 1 <= v <= sizes[j]
               for i,row in enumerate(rows) for j,v in row.items())
    return sizes, rows


def accum(out, poly, scale=1, shift=0):
    if len(out) < len(poly)+shift:
        out.extend([0]*(len(poly)+shift-len(out)))
    for j,v in enumerate(poly):
        out[j+shift] += scale*v


def product(a,b):
    ans = []
    for j,value in enumerate(b):
        accum(ans,a,value,j)
    return ans


def evaluate(poly,x):
    v = 0
    for a in reversed(poly):
        v = x*v+a
    return v


def eliminate(sizes,rows,b):
    # The root R and a common input U parameterize all remaining rows.
    # Border equation p U - q sum sizes_i X_i = 0 for b=p/q.
    def column(r,u):
        x = [[r]]
        for i,row in enumerate(rows[1:],1):
            assert all(j < i for j in row)
            y = [0,-u]
            for j,count in row.items():
                accum(y,x[j],-count,1)
            x.append(y)
        first = [r,u]
        for j,count in rows[0].items():
            accum(first,x[j],count,1)
        last = [b.numerator*u]
        for count,poly in zip(sizes,x):
            accum(last,poly,-b.denominator*count)
        return first,last,x

    a,c,r = column(1,0)
    h,d,u = column(0,1)
    det = product(a,d)
    accum(det,product(c,h),-1)
    while det[-1] == 0:
        det.pop()
    return det,a,h,r,u


def shifted(det,t):
    # Descending coefficients of (1+X)^degree det(t/(1+X)),
    # multiplied by denominator(t)^degree.
    degree = len(det)-1
    q = [v*t.numerator**j*t.denominator**(degree-j) for j,v in enumerate(det)]
    return [sum(q[j]*comb(degree-j,i-j) for j in range(i+1)) for i in range(degree+1)]


def stable(co):
    first, second = co[::2],co[1::2]
    if first[0] <= 0:
        return False
    for _ in range(len(co)-1):
        if second[0] <= 0:
            return False
        row = [second[0]*v-first[0]*w for v,w in zip(first[1:],second[1:]+[0])]
        factor = gcd(*row) or 1
        first,second = second,[v//factor for v in row]
    return True


def activity(sizes,rows,t,b,elim):
    s = t/b
    det,a,h,r,u = elim
    scale = -(s+1)*b.numerator/(t*evaluate(det,t))
    root,common = -scale*evaluate(h,t),scale*evaluate(a,t)
    sol = [evaluate(f,t)*root+evaluate(g,t)*common for f,g in zip(r,u)]
    total = sum(w*x for w,x in zip(sizes,sol))
    for row,x in zip(rows,sol):
        assert x+s*total+t*sum(v*sol[j] for j,v in row.items()) == s+1
    return min(sol)>0

def continuant_det(args,b):
    m,c,d,second,aux,last = args
    # The binomial formula gives coefficients in y=z^2.
    polys = [[comb(i+j,2*j)*c**j for j in range(i+1)] for i in range(m+1)]
    r = polys[m]
    e = product(r,[1,d])
    h = folded_weights(m)
    derivative = []
    Fpoly = polys[m-1][:]
    accum(Fpoly,polys[m-1],d+second,1)
    D = e[1:]
    accum(D,r[1:],2)
    for i in range(m):
        accum(derivative,polys[i],c*h[i])
        transfer = [2*v for v in polys[m-1]]
        accum(transfer,polys[i],-1)
        assert min(transfer) >= 0
        accum(D,transfer)
        accum(Fpoly,transfer,aux[i],1)
    assert derivative == [(j+1)*v for j,v in enumerate(r[1:])]
    # Adding the m transfer polynomials to the m+1 prefix polynomials
    # gives R + 2m E_(m-1).
    C = Fpoly[1:]
    accum(C,r[1:])
    accum(C,polys[m-1][1:],2*m)
    accum(C,e[1:],1+b)
    result = []

    def add(poly,scale,shift):
        terms = [0]*(2*len(poly)-1)
        terms[::2] = poly
        accum(result,terms,scale,shift)

    anchors = 2*m+1
    add(e,b,0)
    add(e,last+anchors,1)
    add(e,1+b,2)
    add(Fpoly,1,1)
    add(Fpoly,-(last+anchors+1+b),2)
    for j,w in enumerate([1,-1,1]):
        add(D,w,1+j)
        add(C,-w,2+j)
    assert result.pop() == 0
    return [v*b.denominator for v in result]


def direct_standard(sizes,rows,co):
    # Expand the 45-vertex graph. Each row takes the first specified
    # members of its source classes as missing incoming neighbors.
    n = sum(sizes)
    assert n == 45
    start = [sum(sizes[:i]) for i in range(len(sizes))]
    miss = []
    for length,row in zip(sizes,rows):
        omitted = {start[j]+k for j,num in row.items() for k in range(num)}
        miss.extend([omitted]*length)
    assert any(miss) and all(i not in r for i,r in enumerate(miss))
    # At standard weights, K=4(I-W) has diagonal 4 and off-diagonal
    # entries 3 or 6. Compute det(XI+K) by Newton identities.
    power = [[int(i==j) for j in range(n)] for i in range(n)]
    traces,poly = [0],[1]
    for k in range(1,n+1):
        common = [3*sum(col) for col in zip(*power)]
        new = []
        for i,row in enumerate(miss):
            v = common[:]
            accum(v,power[i])
            for j in row:
                accum(v,power[j],3)
            new.append(v)
        power = new
        traces.append(sum(power[i][i] for i in range(n)))
        value,rem = divmod(sum((-1)**(j-1)*poly[k-j]*traces[j]
                               for j in range(1,k+1)),k)
        assert rem == 0
        poly.append(value)
    assert poly == product(co,[comb(n+1-len(co),k) for k in range(n+2-len(co))])
    # Bareiss pivots are the successive leading Hurwitz determinants.
    matrix = [[poly[h] if 0 <= (h:=2*j+1-i) <= n else 0
               for j in range(n)] for i in range(n)]
    prev = 1
    for i in range(n):
        pivot = matrix[i][i]
        assert pivot > 0
        for k in range(i+1,n):
            for j in range(i+1,n):
                matrix[k][j],rem = divmod(pivot*matrix[k][j]-matrix[k][i]*matrix[i][j],prev)
                assert rem == 0
        prev = pivot


def verify(t,b,small=False):
    t,b = F(t),F(b)
    s = t/b
    eps,delta = 1/(s+1),(t-1)/(s+1)
    assert delta > 0 and 0 < eps < delta/(1+delta)
    if small:
        assert eps == F(1,4) and delta == F(1,2)
        args = (2,1,7,0,[1,0],21)
    else:
        args = universal(t)
    sizes,rows = graph(*args)
    elim = eliminate(sizes,rows,b)
    assert activity(sizes,rows,t,b,elim)
    det = elim[0]
    assert det == continuant_det(args,b)
    assert len(det) == 2*args[0]+4
    assert det[:2] == [b.numerator,b.denominator*sum(sizes)]
    co = shifted(det,t)
    assert min(co)>0 and stable(co)
    if small:
        assert co == [1,142,201,8360,7748,135552,79936,387793]
        direct_standard(sizes,rows,co)
    print("t",t,"b",b,"order",sum(sizes),"degree",len(co)-1,flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify(3,1,small=True)
    verify(3,1)
    verify(4,4)
    verify(F(9,2),F(27,4))
    verify(8,40)
    verify(16,208)
    print(json.dumps({"interval":["1","1"]}))
