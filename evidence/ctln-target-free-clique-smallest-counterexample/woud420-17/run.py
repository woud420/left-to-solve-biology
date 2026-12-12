"""Certified examples and size obstructions for CTLN counterexamples."""
from fractions import Fraction as F
from math import comb, prod, gcd
import json


def counts(a):
    """Round the total at each i, sharing the remainder among omitted chains."""
    m = len(a)
    b = {}
    for i,k in enumerate(a, 1):
        q = k // m
        total = ((m-1)*k + m//2) // m
        for r,h in enumerate(j for j in range(1,m+1) if j != i):
            b[h,i] = q + int(r < total - (m-1)*q)
        used = [b[h,i] for h in range(1,m+1) if h != i]
        assert all(0 <= c <= k and abs(m*c-k) < m for c in used)
        assert 2*abs(m*sum(used)-(m-1)*k) <= m
    return b


def pairs(a):
    m = len(a)
    k = m
    out = {}
    for j in range(1, m+1):
        for _ in range(m // (4*j*j)):
            assert k >= 2*j and a[j-1] >= 4*a[k-1]
            gap = a[j-1] - a[k-1]
            out[j,k] = (gap + 16*m - 1) // (16*m)
            k -= 1
    return out


def chains(m, extra):
    return [()] + [(h,) for h in range(1,m+1)] + list(extra)


def core(a, extra):
    m = len(a)
    anchors = m*m + len(extra)*(m-1)
    return (1 + anchors + (m+1)*sum(a)
            + sum(sum(a)-a[j-1]-a[k-1]+1 for j,k in extra))


def graph(a, b, extra, nlast):
    m = len(a)
    assert nlast >= 1 and m >= 3 and all(0 < k <= a[0] for k in a)
    sizes, rows = [1], [{}]
    anchor, base = {}, {}

    def add(size, row):
        sizes.append(size)
        rows.append(row)
        return len(rows) - 1

    for h in chains(m, extra):
        for i in range(m, -1 if len(h) == 2 else 0, -1):
            if i not in h:
                omit = {base[h,j]: a[j-1] for j in range(i+1,m+1) if j not in h}
                anchor[h,i] = add(1, {0: 1, **omit})
                base[h,i] = add(a[i-1] if i else 1, {anchor[h,i]: 1})

    # Split consecutive slots modulo a_1 only at source-block boundaries.
    cuts = {0, a[0]}
    blocks = []
    start = 0
    sources = [(base[(h,),i], c) for (h,i),c in sorted(b.items())]
    sources.extend((base[h,0], r) for h,r in extra.items())
    for j,c in sources:
        assert 0 <= c <= a[0]
        end = start + c
        blocks.append((start, end, j))
        cuts.add(end % a[0])
        start = end
    assert start < 3 * a[0]
    top = {}
    pivot = sorted(cuts)
    for l,r in zip(pivot, pivot[1:]):
        missing = {j: 1 for left,right,j in blocks
                   if any(left <= l + k*a[0] < right for k in range(3))}
        assert len(missing) <= 3
        top[add(r-l, {anchor[(),1]: 1, **missing})] = r-l
    for left,right,j in blocks:
        assert sum(size * rows[k].get(j, 0) for k,size in top.items()) == right-left
    for i in range(2,m+1):
        top[add(a[i-1], {anchor[(),i]: 1})] = a[i-1]
    assert sum(top.values()) == sum(a)
    rows[0] = top
    add(nlast, {0: 1})
    assert sum(sizes) == core(a,extra) + nlast
    assert all(i != j and 1 <= c <= sizes[j] and j != len(rows)-1
               for i, row in enumerate(rows) for j, c in row.items())
    return sizes, rows, anchor, base


def polynomials(a, b, extra, y, beta):
    m = len(a)
    terms = [1+k*y for k in a]
    e = prod(terms)
    p = {}
    d = (e-1)/y
    for h in chains(m,extra):
        value = 1
        for i in range(m,0,-1):
            if i not in h:
                p[h,i] = value
                value *= terms[i-1]
        d += (value-1)/y
        if len(h) == 2:
            p[h,0] = value
            d += value
    f0 = 1 + y*sum(c*p[(h,),i] for (h,i),c in b.items())
    f = f0 + y*sum(c*p[h,0] for h,c in extra.items())
    c = (f-1 + sum(v-1 for v in p.values()) + (1+beta)*(e-1))/y
    return e, p, f0, f, d, c


def solve(a, b, extra, sizes, rows, anchor, base, z):
    e, p, _, f, d, _ = polynomials(a, b, extra, z*z, 0)
    q = e - z*f
    u = (1-z+z*z)/q
    v = [F(1)] * len(rows)
    v[0] = 1 + (u-1)/z
    for (h,i),j in base.items():
        v[j] = u*p[h,i]
        v[anchor[h,i]] = 1-u*(p[h,i]-1)/z
    for w in rows[0]:
        v[w] = 1+z*v[0]-z*sum(c*v[j] for j,c in rows[w].items())
    assert all(y + z*(sum(c*v[j] for j,c in row.items())-v[0]) == 1
               for y,row in zip(v,rows))
    assert sum(v[j]*sizes[j] for j in base.values()) == u*(d-(e-1)/(z*z))
    assert sum(v[j]*sizes[j] for j in rows[0]) == u*(q-1+z)/(z*z)
    return q, v


def hurwitz(co):
    """Each Bareiss pivot is the next leading principal determinant."""
    n = len(co) - 1
    a = [[co[k] if 0 <= (k := 2*j + 1 - i) <= n else 0
          for j in range(n)] for i in range(n)]
    last = 1
    for i in range(n):
        pivot = a[i][i]
        assert pivot > 0
        for k in range(i + 1, n):
            for j in range(i + 1, n):
                a[k][j], r = divmod(pivot * a[k][j] - a[i][j] * a[k][i], last)
                assert r == 0
        last = pivot


def char_coefficients(sizes, rows, s, t):
    """Descending coefficients of det(XI+B) by the trace identities."""
    n = len(rows)
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    co, traces = [1], [None]
    for k in range(1, n + 1):
        shared = [s * sum(c * u for c, u in zip(col, sizes)) for col in zip(*power)]
        new = []
        for row in rows:
            out = shared[:]
            for h, count in row.items():
                out = [a + t * count * b for a, b in zip(out, power[h])]
            new.append(out)
        power = new
        traces.append(sum(power[i][i] for i in range(n)))
        v, r = divmod(sum((-1)**(j - 1) * co[k - j] * traces[j]
                          for j in range(1, k + 1)), k)
        assert not r
        co.append(v)
    return co



def polynomial(m, a, b, rounding, pairs, last):
    a = [0] + list(a)
    s = sum(a)
    d = [0] * m
    c = [0] * m
    f = [1] + [0] * (m - 1)
    anchors = 0
    for omitted in [(), *((h,) for h in range(1, m + 1)), *pairs]:
        p = [1]
        for i in range(m, -1 if len(omitted) == 2 else 0, -1):
            if i in omitted:
                continue
            anchors += 1
            for j, weight in enumerate(p[1:]):
                c[j] += weight
            if not i:
                for j, weight in enumerate(p):
                    d[j] += weight
                    f[j + 1] += weight * pairs[omitted]
                break
            if len(omitted) == 1:
                for j, weight in enumerate(p):
                    f[j + 1] += weight * rounding[omitted[0], i]
            p.append(0)
            for j in range(len(p) - 1, 0, -1):
                p[j] += a[i] * p[j - 1]
        for j, weight in enumerate(p[1:]):
            d[j] += weight
        if not omitted:
            e = p
            for j, weight in enumerate(e[1:]):
                d[j] += weight
                c[j] += (1 + b) * weight
    for j, weight in enumerate(f[1:]):
        c[j] += weight
    assert anchors == m**2 + len(pairs) * (m - 1)
    core = 1 + anchors + (m + 1) * s + sum(s - a[j] - a[k] + 1 for j, k in pairs)
    n = last + core
    u = last + anchors + 1 + b
    poly = [0] * (2 * m + 3)

    def add(q, shift, scale):
        for j, value in enumerate(q):
            poly[2 * j + 1 + shift] += scale * value

    add(e, 0, last + anchors)
    add(e, -1, b)
    add(e, 1, 1 + b)
    add(f, 0, 1)
    add(f, 1, -u)
    for shift, weight in enumerate((1, -1, 1)):
        add(d, shift, weight)
        add(c, shift + 1, -weight)
    assert poly.pop() == 0
    assert poly[:2] == [b, n]
    return poly


def translate(poly, t):
    deg = len(poly)-1
    return [sum(poly[j] * t**j * comb(deg-j,i-j) for j in range(i+1))
            for i in range(deg+1)]


def is_hurwitz(co):
    # Positive row rescaling preserves every Routh first-column sign.
    p, q = co[::2], co[1::2]
    if p[0] <= 0:
        return False
    for _ in range(len(co)-1):
        if q[0] <= 0:
            return False
        new = [q[0]*v-p[0]*w for v,w in zip(p[1:], q[1:]+[0])]
        common = gcd(*new) or 1
        p, q = q, [v//common for v in new]
    return True


def verify(t, L2, last):
    b = 1 if t == 3 else t*(t-3)
    s = F(t, b)
    assert t > 2 and s*(t-2) > 1
    a = [L2//(i*i) for i in range(1,t+1)]
    r, extra = counts(a), pairs(a)
    sizes, rows, anchor, base = graph(a,r,extra,last)
    n = sum(sizes)
    assert rows[0] and n > 2*t+1
    _, v = solve(a,r,extra,sizes,rows,anchor,base,F(t))
    scale = (s+1)/(1+s*sum(w*y for w,y in zip(sizes,v))+t*v[0])
    activity = [scale*y for y in v]
    assert min(activity) > 0
    total = s*sum(c*y for c,y in zip(sizes,activity))
    for y,row in zip(activity,rows):
        assert y + total + t*sum(c*activity[j] for j,c in row.items()) == s+1

    poly = polynomial(t,a,b,r,extra,last)
    assert len(poly) == 2*t+2 and poly[:2] == [b,n]
    co = translate(poly,t)
    assert min(co) > 0 and is_hurwitz(co)

    if t in (3,4):
        # For s integral, reconstruct on the entire class quotient by traces.
        assert s.denominator == 1
        raw = char_coefficients(sizes,rows,int(s),t)
        assert not any(raw[len(poly):])
        assert [b*c for c in raw[:len(poly)]] == [c*t**j for j,c in enumerate(poly)]
        hurwitz(co)
    if t > 3:
        assert t*t-16*t < n <= (1000*t**4 + 64*t**3 if t<=32 else 2000*t**4 + 96*t**3)
    print("t",t,"s",s,"n",n,"classes",len(sizes),"Hurwitz degree",len(co)-1, flush=True)


def finite_constants():
    assert 17**5 > 3*F(5,2)**14 and 4**2 < 17
    assert sum(F(3**k,prod(range(1,k+1))) for k in range(6)) > 18
    assert 2*18-16 > 4*3+2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    finite_constants()
    verify(3,9,80)
    for t in range(4,33):
        verify(t,16*t**2,1000*t**4)
    for t in (*range(33,41),48,56,64):
        verify(t,24*t**2,2000*t**4)
    print(json.dumps({"interval":["1","1"]}))
