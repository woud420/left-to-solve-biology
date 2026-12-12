"""Exact cubic-order CTLN constructions, with a two-variable determinant check."""
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, floor, gcd
import json


def rounding(r,h,theta):
    # Coefficients at (k,i) multiply y^k P_i for i+k <= r.
    a = [[F(0)]*(r+1-k) for k in range(r+1)]
    for i in range(r+1):
        a[0][i] = 3*h*theta
        if i:
            a[1][i-1] = -h*h*theta
    integer, rem = {}, []
    for k,row in enumerate(a):
        for i,v in enumerate(row):
            I = floor(v)
            integer[k,i+k] = I
            assert abs(I) <= h*h+3*h+2
            assert k or I >= 0
            f = v-I
            if i+k == r:
                rem.append(f)
            else:
                row[i+1] += f
                a[k+1][i] -= 3*h*f
                if i:
                    a[k+2][i-1] += h*h*f
    assert all(0 <= v < 1 for v in rem)
    return integer,rem


def plan(m,h,b):
    r = m-2
    assert r >= 0 and h >= 1
    tags = [(j,i) for i in range(m) for j in 'PQ']

    def prefix(i):
        return Counter({(j,k):num for k in range(i)
                        for j,num in [('P',2*h),('Q',h)]})

    anchors,donors = {},{}
    for j,i in tags:
        row = prefix(i)
        if i and j=='Q':
            row['P',i-1] -= h
        anchors[j,i] = row
        if i <= r:
            donors[j,i] = 5*h

    for v in range(1,r+1):
        for k in range(1,v+1):
            for sign in (-1,1):
                tag = ('Z',k,v,sign)
                row = prefix(v)
                if k==1:
                    row['P',v-1] += sign
                else:
                    row['P',v-1] -= 1
                    row['Z',k-1,v-1,sign] += 1
                anchors[tag] = row
                donors[tag] = 1

    for j,i in tags:
        if i > r:
            continue
        tag = ('U',j,i)
        row = prefix(r)
        row.update(prefix(r))
        row.subtract(anchors[j,i])
        anchors[tag] = row
        donors[tag] = 7*h+2*i if j=='P' else 6*h

    # The two signs always enter the sum of anchor rows equally.
    low = prefix(m-1)
    for key in low:
        low[key] *= 1+floor(1+b)
    for row in anchors.values():
        low.update(row)
    for v in range(1,r+1):
        for k in range(1,v+1):
            a = low.pop(('Z',k,v,1),0)
            assert a == low.pop(('Z',k,v,-1),0)
            low['P',v] += 2*a
    assert all(j in 'PQ' and 0 <= i <= r and count >= 0
               for (j,i),count in low.items())
    K = sum(low.values())
    sinks = Counter({('U',j,i):v for (j,i),v in low.items()})
    I,rem = rounding(r,h,1+b-floor(1+b))
    for (k,v),a in I.items():
        if not a:
            continue
        sinks['U','P',v] += abs(a)
        if k:
            sinks['Z',k,v,-1 if a>0 else 1] += abs(a)

    J = (m-1)*(13*h+r)
    H = K+sum(map(abs,I.values()))
    B = len(anchors)+sum(sinks.values())
    assert len(anchors) == m*m+m
    assert sum(donors.values())+3*h*m == 3*h+2*J
    assert B <= m*m+m+2*H
    core = 1+B+3*h+2*J
    return anchors,donors,sinks,(J,H,B,core,rem)


def graph(m,h,planned,last):
    anchors,donors,sinks,params = planned
    sizes,rows = [1],[{}]
    outputs,source = {},{}

    def add(size,row):
        assert size > 0 and all(0 <= j < len(rows) and 0 <= v <= sizes[j]
                                for j,v in row.items())
        sizes.append(size)
        rows.append({j:v for j,v in row.items() if v})
        return len(rows)-1

    for tag,pattern in anchors.items():
        row = {source[key]:v for key,v in pattern.items()}
        vertex = add(1,{0:1,**row})
        outputs[tag] = vertex
        if tag in donors:
            source[tag] = add(donors[tag],{vertex:1})
    for tag,count in sinks.items():
        if count:
            add(count,{0:1,source[tag]:1})

    for i in range(m):
        for j,count in [('P',2*h),('Q',h)]:
            row = {outputs[j,i]:1}
            if i:
                row[source[j,i-1]] = 1
            w = add(count,row)
            rows[0][w] = count
    add(last,{0:1})
    assert sum(sizes) == last+params[3]
    assert sum(rows[0].values()) == 3*h*m
    assert all(i != j and 1 <= v <= sizes[j] for i,row in enumerate(rows)
               for j,v in row.items())
    return sizes,rows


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


def analytic_det(m,h,b,params,last):
    J,H,B,core,rem = params
    P = [[1],[1,3*h]]
    for j in range(2,m+1):
        row = P[-1][:]
        accum(row,P[-1],3*h,1)
        accum(row,P[-2],-h*h,2)
        P.append(row)
    E,Fpoly = P[m],P[m-1]
    L = [3*h*v for v in Fpoly]
    accum(L,P[m-2],-h*h,1)
    D = L[:]
    accum(D,P[m-2],2*J)
    C = [(1+b)*v for v in L]
    accum(C,P[m-2],2*H)
    for k,delta in enumerate(rem):
        accum(C,P[m-2-k],delta,k)
    result = []

    def add(poly,scale,shift):
        terms = [0]*(2*len(poly)-1)
        terms[::2] = poly
        accum(result,terms,scale,shift)

    add(E,b,0)
    add(E,last+B,1)
    add(E,1+b,2)
    add(Fpoly,1,1)
    add(Fpoly,-(last+B+1+b),2)
    for j,w in enumerate([1,-1,1]):
        add(D,w,1+j)
        add(C,-w,2+j)
    assert result.pop() == 0
    out = [v*b.denominator for v in result]
    assert all(v.denominator == 1 for v in out)
    assert out[:2] == [b.numerator,b.denominator*(last+core)]
    return [int(v) for v in out]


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


def standard_quotient(sizes,rows,co):
    # At standard weights K=4(I-W). Compare the full class polynomial
    # from Newton trace identities to the two-variable elimination.
    n = len(rows)
    assert n == 18 and sum(sizes)==435
    traces,poly = [0],[1]
    power = [[int(i==j) for j in range(n)] for i in range(n)]
    for k in range(1,n+1):
        common = [3*sum(w*v for w,v in zip(sizes,col)) for col in zip(*power)]
        new = []
        for i,row in enumerate(rows):
            y = common[:]
            accum(y,power[i])
            for j,count in row.items():
                accum(y,power[j],3*count)
            new.append(y)
        power = new
        traces.append(sum(power[i][i] for i in range(n)))
        v,rem = divmod(sum((-1)**(j-1)*poly[k-j]*traces[j]
                           for j in range(1,k+1)),k)
        assert rem == 0
        poly.append(v)
    deg = n+1-len(co)
    assert poly == product(co,[comb(deg,i) for i in range(deg+1)])
    mat = [[poly[x] if 0 <= (x:=2*j+1-i) <= n else 0
            for j in range(n)] for i in range(n)]
    prev = 1
    for i in range(n):
        pivot = mat[i][i]
        assert pivot > 0
        for j in range(i+1,n):
            for k in range(i+1,n):
                mat[j][k],r = divmod(pivot*mat[j][k]-mat[i][k]*mat[j][i],prev)
                assert r == 0
        prev = pivot


def verify(t,b,small=False):
    t,b = F(t),F(b)
    s = t/b
    eps,delta = 1/(s+1),(t-1)/(s+1)
    assert delta > 0 and 0 < eps < delta/(1+delta)
    if small:
        assert eps == F(1,4) and delta == F(1,2)
        m,h,n = 2,1,435
    else:
        m,h = ceil(8*t),64
        n = 9000*m**3
    planned = plan(m,h,b)
    params = planned[-1]
    J,H,B,core,rem = params
    if not small:
        assert m>=17 and J <= 3*m**3 and H <= 272*m**3
        assert 1+3*h+2*J <= 7*m**3 and core < n
        assert 80*h*(1+F(17,256)*(2+b)) <= 2*m**3
        assert 2*(28+2*m**3+214*J+14*H) < n-1-3*h-2*J
    sizes,rows = graph(m,h,planned,n-core)
    elim = eliminate(sizes,rows,b)
    assert activity(sizes,rows,t,b,elim)
    det = elim[0]
    assert det == analytic_det(m,h,b,params,n-core)
    assert len(det) == 2*m+2
    co = shifted(det,t)
    assert min(co)>0 and stable(co)
    if small:
        assert co == [1,1310,1072,62974,25988,755929]
        standard_quotient(sizes,rows,co)
    print("t",t,"b",b,"order",n,"degree",len(co)-1,"classes",len(sizes),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify(3,1,small=True)
    verify(F(65,32),F(1,17))
    verify(3,1)
    verify(F(55,13),F(77,9))
    verify(8,40)
    verify(F(35,4),F(4329,89))
    print(json.dumps({"interval":["1","1"]}))
