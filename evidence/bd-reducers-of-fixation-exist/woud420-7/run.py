"""All-order integer checks for weighted two-class Moran reducers."""
import json
import sys


class Poly:
    """Sparse bivariate integer polynomial in nonnegative variables x,y."""

    def __init__(self, terms):
        if isinstance(terms, int):
            self.terms = {(0, 0): terms} if terms else {}
        else:
            self.terms = {key: val for key, val in terms.items() if val}

    def __add__(self, other):
        out = self.terms.copy()
        for key, val in poly(other).terms.items():
            out[key] = out.get(key, 0) + val
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -v for key, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = poly(other).terms
        out = {}
        for (i, j), v in self.terms.items():
            for (a, c), w in b.items():
                key = (i+a, j+c)
                out[key] = out.get(key, 0) + v*w
        return Poly(out)

    __rmul__ = __mul__


def poly(x):
    return x if isinstance(x, Poly) else Poly(x)


X, Y = Poly({(1, 0): 1}), Poly({(0, 1): 1})


def require(ok):
    if not ok:
        raise ArithmeticError("certificate check failed")


def zero(x):
    require(not poly(x).terms)


def positive(x, strict=False):
    terms = poly(x).terms
    require(all(v >= 0 for v in terms.values()))
    if strict:
        require(terms.get((0, 0), 0) > 0)


def mat(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def nonnegative(m):
    for row in m:
        for x in row:
            positive(x)


def weights(b):
    p = b*(b+1)
    return p, 2*(p-1), b*b-2


def rates(b, k, i):
    j = k-i
    p, q, v = weights(b)
    a = i*((2-i)*q + (b-j)*p)
    d = j*((2-i)*q + (b-j)*v)
    u = (2-i)*(i*q + j*p + b*(q-p))
    return a + d, a, u


def gamma(b, k, third):
    return (2*b-3, 3*b) if third else (2, k)


def cone(b, k, third=False):
    n, d = gamma(b, k, third)
    # Columns are the two rays (1,0) and (-n,d).
    return [[1, -n], [0, d]]


def tests(b, k, third=False):
    n, d = gamma(b, k, third)
    return [[d, n], [0, 1]]


def up(b, k):
    r0, _, u0 = rates(b, k, 0)
    r1, _, u1 = rates(b, k, 1)
    positive(r0, True)
    positive(r1, True)
    return [[(r0-u0)*r1, 0], [r0*u1, r0*(r1-u1)]], r0*r1


def down(b, k):
    r1, a1, _ = rates(b, k, 1)
    r2, a2, _ = rates(b, k, 2)
    positive(r1, True)
    positive(r2, True)
    return [[(r1-a1)*r2, a1*r2], [0, r1*(r2-a2)]], r1*r2


def check_adjoint():
    # f is multiplied by b(b+1)Q throughout.
    b, k = X, Y
    p, q, v = weights(b)
    for i in range(3):
        r, a, u = rates(b, k, i)
        j = k-i
        zero(r-u - (b-j)*(v*j + i*q - 2*(q-p)))
        f = lambda t, l: p*t*t - (b+1)*l*(t-1) + l*(l-1)
        z = u*f(k+1, i+1) + (r-u)*f(k+1, i)
        z += a*f(k-1, i-1) + (r-a)*f(k-1, i) - 2*r*f(k, i)
        zero(z - p*q*k*(b+2-k))


def check_source():
    b = 8+X
    u1, _ = up(b, 1)
    u2, d2 = up(b, 2)
    v3, e3 = down(b, 3)
    v4, _ = down(b, 4)
    # Strict infinity-norm contraction for 0<c<1 needs ||U2|| <= 1.
    positive(d2 + u2[0][0])
    positive(d2 - u2[0][0])
    positive(u2[1][0])
    positive(u2[1][1])
    source = mat(u2, mat(u1, [[-1], [0]]))
    incoming = mat(v4, cone(b, 4))
    for c in (0, 1):
        m = mat(u2, v3)
        a = 4*d2*e3
        adj = [[a-c*m[1][1], c*m[0][1]], [c*m[1][0], a-c*m[0][0]]]
        block = mat(tests(b, 3, True), adj)
        z = mat(block, source)
        nonnegative(z)
        positive(z[1][0], True)
        nonnegative(mat(block, incoming))


def check_up(b, k, third=False):
    m, d = up(b, k)
    positive(m[0][0])
    positive(d-m[0][0])
    positive(m[1][0])
    positive(m[1][1])
    nonnegative(mat(tests(b, k+1), mat(m, cone(b, k, third))))


def check_transport():
    check_up(8+X, 3, True)
    for k in (4, 5, 6):
        check_up(8+X, k)
    check_up(7+X+Y, 7+X)
    k = 5+X
    b = k+Y
    m, _ = down(b, k)
    nonnegative(mat(tests(b, k-1), mat(m, cone(b, k))))
    # At k=b+1 only the second coordinate exists.
    b = 8+X
    m, _ = down(b, b+1)
    nonnegative(mat(tests(b, b), mat(m, [[0], [1]])))
    m, _ = up(b, b)
    zero(m[0][0])


def forms(b, k, last=False):
    p, q, _ = weights(b)
    den = p*q
    r, ell = [], []
    for i in range(3):
        t, a, _ = rates(b, k, i)
        f = lambda j: p*(k-1)*(k-1) - (b+1)*j*(k-2) + j*(j-1)
        r.append(t)
        ell.append(a*f(i-1)+(t-a)*f(i))

    if last:
        r[0] = 1
    for x in r:
        positive(x, True)
    # All three rows below have the same positive denominator.
    mult = [r[1]*r[2], r[0]*r[2], r[0]*r[1]]
    def difference(values):
        v = [t*m for t, m in zip(values, mult)]
        return [0 if last else v[0]-v[1], v[1]-v[2]]
    d = difference([den*k*(b+2-k)]*3)
    l = difference(ell)
    g = [-(k-1)*(k-2)*x - 6*y for x, y in zip(d, l)]
    return d, l, g, den*r[0]*r[1]*r[2]


def check_moments():
    k = 3+X
    b = k+Y
    d, l, _, _ = forms(b, k)
    for x in mat([[-z for z in d], l], cone(b, k)):
        for y in x:
            positive(y, True)
    k = 4+X
    b = k+Y
    _, _, g, _ = forms(b, k)
    nonnegative(mat([g], cone(b, k)))
    b = 8+X
    d, l, g, _ = forms(b, b+1, True)
    positive(-d[1], True)
    positive(l[1], True)
    positive(g[1])
    # Combine levels 3..7 before testing the two rays at level 3.
    _, _, row, scale = forms(b, 7)
    for j in (6, 5, 4, 3):
        _, _, g, d = forms(b, j)
        u, v = up(b, j)
        moved = mat([row], u)[0]
        row = [2*v*scale*x + d*y for x, y in zip(g, moved)]
        scale = 2*v*scale*d
    for x in mat([row], cone(b, 3, True))[0]:
        positive(x, True)


def all_orders():
    check_adjoint()
    check_source()
    check_transport()
    check_moments()


def rational(b):
    """Sparse polynomial determinant of the bordered fixation system."""
    require(b >= 2)
    n = b + 2
    p, q, v = weights(b)
    states = [(i, j) for j in range(b+1) for i in range(3) if 0 < i+j < n]
    index = {s: i for i, s in enumerate(states)}
    m = len(states)
    rows = []
    for a, (i, j) in enumerate(states):
        k = i+j
        up = ((1, 0, (2-i)*k*q), (0, 1, (b-j)*(i*p+j*v)))
        down = ((-1, 0, i*(n-k)*q), (0, -1, j*((2-i)*p+(b-j)*v)))
        row = [(a, sum(w for _, _, w in down), sum(w for _, _, w in up))]
        for di, dj, w in up:
            if w:
                u = (i+di, j+dj)
                row.append((m, 0, w) if u == (2, b) else (index[u], 0, -w))
        for di, dj, w in down:
            if w and k != 1:
                row.append((index[i+di, j+dj], -w, 0))
        rows.append(row)
    rows.append([(index[1, 0], -2, 0), (index[0, 1], -b, 0)])
    return {"N": n, "weights": [q*q, p*q, p*v], "bordered": rows}


def coefficients(rows):
    size = len(rows)
    last = [-1]*size
    for i,row in enumerate(rows):
        for j,_,_ in row:
            last[j] = i
    must = [0]*size
    for j,i in enumerate(last):
        require(i >= 0)
        must[i] |= 1 << j
    front = {0: [1]}
    for i,row in enumerate(rows):
        nxt = {}
        for mask,f in front.items():
            for j,c,d in row:
                bit = 1 << j
                used = mask | bit
                if mask & bit or used & must[i] != must[i]:
                    continue
                if (mask >> j).bit_count() % 2:
                    c, d = -c, -d
                if used not in nxt:
                    nxt[used] = [0]*(i+2)
                g = nxt[used]
                if c:
                    for k,x in enumerate(f):
                        g[k] += c*x
                if d:
                    for k,x in enumerate(f):
                        g[k+1] += d*x
        front = nxt
    return front[(1 << size)-1]

def certificate(b):
    data = rational(b)
    n, rows = data["N"], data["bordered"]
    check_chain(data)
    m = len(rows)-1
    denominator = coefficients([[e for e in row if e[0] < m] for row in rows[:-1]])
    numerator = coefficients([rows[-1]] + rows[:-1])
    if m % 2:
        numerator = [-v for v in numerator]
    require(sum(numerator) == sum(denominator))
    require(min(denominator) >= 0 and max(denominator) > 0)
    coeff = [0]*(m+n+1)
    for k,x in enumerate(denominator):
        coeff[k+n-1] += n*x
    for k,x in enumerate(numerator):
        for j in range(n):
            coeff[k+j] -= x
    for _ in range(2):
        for i in range(len(coeff)-1, 0, -1):
            coeff[i-1] += coeff[i]
        require(coeff[0] == 0)
        coeff = coeff[1:]
    require(min(coeff) >= 0 and max(coeff) > 0)
    return numerator, [n*v for v in denominator], coeff

def check_chain(data):
    n = data["N"]
    b = n-2
    edge = data["weights"]
    p, q, _ = weights(b)
    ordered = []
    for u in range(2):
        base = [edge[u+v] for v in range(2)]
        total = 2*base[0] + b*base[1] - base[u]
        values = [divmod(z*(q+b*p), total) for z in base]
        require(all(rem == 0 for _, rem in values))
        ordered.append([z for z, _ in values])
    states = [(i, j) for j in range(b+1) for i in range(3) if 0 < i+j < n]
    index = {s: i for i, s in enumerate(states)}
    for row, (i,j) in enumerate(states):
        # Count all parent/target class pairs in a representative state.
        mut, res = (i,j), (2-i,b-j)
        entries = {(row, 0): 0, (row, 1): 0}
        for power, parents, targets, sign in [(1,mut,res,1), (0,res,mut,-1)]:
            for u in range(2):
                for v in range(2):
                    rate = parents[u]*targets[v]*ordered[u][v]
                    if not rate:
                        continue
                    target = (i+sign*(1-v), j+sign*v)
                    entries[row,power] += rate
                    if target != (0,0):
                        col = index.get(target,len(states))
                        key = (col,power)
                        entries[key] = entries.get(key,0) + (rate if target == (2,b) else -rate)
        observed = {(j,e): x for j,c,d in data["bordered"][row] for e,x in enumerate((c,d)) if x}
        require(entries == observed)
    require(data["bordered"][-1] == [(index[1,0],-2,0), (index[0,1],-b,0)])


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--graph":
        print(json.dumps(rational(int(sys.argv[2]))))
    elif len(sys.argv) == 3 and sys.argv[1] == "--coefficients":
        a, d, g = certificate(int(sys.argv[2]))
        print(json.dumps({"numerator": a, "denominator": d, "gap_quotient": g}))
    else:
        for size in (2, 3, 4, 5, 6, 7, 149):
            certificate(size)
            print("direct certificate", size+2, "vertices")
        all_orders()
        print("polynomial inequalities verified for every b >= 8")
        print(json.dumps({"interval": ["1", "1"]}))
