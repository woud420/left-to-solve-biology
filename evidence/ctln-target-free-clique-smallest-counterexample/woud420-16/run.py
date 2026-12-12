"""Rational certification of the polynomial-size CTLN construction."""
from fractions import Fraction as F
from math import comb, prod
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


def residues(a, b, extra, beta, nlast):
    m = len(a)
    anchors = m*m + len(extra)*(m-1)
    big_u = nlast + anchors + 1 + beta
    big_a = nlast + core(a,extra)
    assert big_a >= big_u
    out = []
    weights = []
    for j,k in enumerate(a,1):
        y = F(-1,k)
        e,p,f0,f,d,c = polynomials(a,b,extra,y,beta)
        delta = prod(1+r*y for i,r in enumerate(a,1) if i != j)
        assert not e and len(p) == anchors and abs(delta) >= F(1,2)
        rho, mu, cj, dj = (v/delta for v in (f0,f,d,c))
        assert abs(m*rho-1) <= F(4,63)
        shift = sum(((j == v)-(j == u))*F(r,a[u-1]-a[v-1])
                    for (u,v),r in extra.items())
        assert mu == rho + shift
        assert mu <= F(119,100*m) - F(int(4*j*j <= m),128*j*j)
        assert abs(cj) <= 10*m*k and abs(dj) <= 20*m*m*k
        twice_e = big_u*mu + cj + dj*(1+y)
        twice_wf = k*(mu+cj)-cj-dj
        assert twice_e <= F(122*big_a,100*m)
        assert abs(twice_wf) <= 20*m*k*k
        weights.append(mu)
        out.append((k, twice_e, twice_wf))
    assert sum(weights) == 1 and sum(map(abs, weights)) <= F(9,8)
    assert sum(abs(e) for _,e,_ in out) <= 2*big_a
    return big_a,out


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


def verify(t, s, a, nlast):
    assert t > 2 and s*(t-2) > 1
    b = counts(a)
    extra = pairs(a)
    sizes, rows, anchor, base = graph(a, b, extra, nlast)
    _, v = solve(a, b, extra, sizes, rows, anchor, base, F(t))
    scale = F(s+1) / (1 + s*sum(w*y for w,y in zip(sizes,v)) + t*v[0])
    activity = [scale*y for y in v]
    assert min(activity) > 0
    total = s*sum(c*y for c,y in zip(sizes,activity))
    for y,row in zip(activity,rows):
        assert y + total + t*sum(c*activity[j] for j,c in row.items()) == s+1

    co = char_coefficients(sizes, rows, s, t)
    beta = F(t,s)
    uniform = nlast >= 10**8*t**5
    if uniform:
        big_a, out = residues(a,b,extra,beta,nlast)
    for z in (F(1, 10), F(3, 2), F(t), F(-2)):
        q, v = solve(a, b, extra, sizes, rows, anchor, base, z)
        mass = sum(w*y for w,y in zip(sizes,v))
        assert sum(c*(z/t)**j for j,c in enumerate(co)) == q*(1 + z*(v[0]+F(s,t)*mass))
        if uniform:
            x = 1/z
            e = prod(1+k*z*z for k in a)
            g = big_a + beta*x - sum((u*x+f)/(x*x+k) for k,u,f in out)
            assert g == q*(beta*x+mass+beta*v[0])/e
    while not co[-1]:
        co.pop()
    r = len(co)-1
    shifted = [sum(co[i]*comb(r-i,j-i) for i in range(j+1)) for j in range(r+1)]
    hurwitz(shifted)
    print(f"t={t} s={s} m={len(a)} n={sum(sizes)} positive, {r} strict Hurwitz minors")


def sufficient(m):
    a = [64*m**3//(j*j) for j in range(1,m+1)]
    assert core(a,pairs(a)) < 300*m**4
    return a, 10**8*m**5


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    verify(3, 3, [27,6,3], 1000)
    verify(5, 3, [125,30,15,10,5], 10000)
    for m in (3,4,5,8):
        verify(m, 3, *sufficient(m))
    for m in (7, 11, 15, 16, 23, 37):
        a,nlast = sufficient(m)
        residues(a, counts(a), pairs(a), F(m*m), nlast)
    print(json.dumps({"interval": ["1", "1"]}))
