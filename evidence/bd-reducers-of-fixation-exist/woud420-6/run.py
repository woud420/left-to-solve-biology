"""Classify Bd reducers among unweighted paths of four cliques of sizes a,b,b,a."""
import json
from itertools import permutations
from math import comb, factorial, lcm

import numpy as np


Q = 1 << 28


def check(condition):
    if not condition:
        raise ArithmeticError("certificate check failed")


def norm(v):
    return max(int(v.max()), -int(v.min()))


class Quotient:
    def __init__(self, sizes):
        self.sizes = sizes
        self.N = N = sum(sizes)
        shape = tuple(s + 1 for s in sizes)
        grid = np.indices(shape, dtype=np.int64).reshape(4, -1)
        number = np.arange(grid.shape[1], dtype=np.int64)
        reverse = np.ravel_multi_index(grid[::-1], shape)
        reps = number[(number <= reverse) & (number > 0) & (number < len(number)-1)]
        n = len(reps)
        orbit = np.full(len(number), n, dtype=np.int64)
        orbit[reps] = orbit[reverse[reps]] = np.arange(n)
        check(n == {32: 3001, 72: 62126}[N] and np.all(orbit[1:-1] < n))

        self.x = x = grid[:, reps].T
        m = x.sum(axis=1)
        deg = [sum(s for j, s in enumerate(sizes) if abs(i-j) <= 1)-1
               for i in range(4)]
        scale = lcm(*deg)
        check((deg, scale) == {32: ([15, 25, 25, 15], 75),
                               72: ([35, 50, 50, 35], 350)}[N])
        self.degree = deg
        self.scale = scale
        edge = np.array([[scale // deg[i] if abs(i-j) <= 1 else 0
                          for j in range(4)] for i in range(4)], dtype=np.int64)
        up = (sizes - x) * (x @ edge)
        down = x * ((sizes - x) @ edge)
        self.A, self.B = up.sum(axis=1), down.sum(axis=1)
        check(np.min(self.A) > 0 and np.min(self.B) > 0)
        check(max(norm(self.A), norm(self.B)) < 8192)
        self.h = self.A * (m == N-1)

        step = np.array([np.prod(shape[i+1:], dtype=np.int64) for i in range(4)])
        rates, dest = [], []
        for sign, rate in ((1, up), (-1, down)):
            j = reps[:, None] + sign * step
            j[rate == 0] = 0
            target = orbit[j]
            # Boundary rates stay in A,B. Transient products omit their columns.
            rates.append(np.where(target == n, 0, rate))
            dest.append(np.where(target == n, 0, target))
        self.rates, self.dest = rates, dest
        self.w = np.zeros((2, n), dtype=np.int64)
        for i, size in enumerate(sizes):
            self.w[0, orbit[step[i]]] += size
            self.w[1, orbit[-1-step[i]]] += size
        check(np.all(self.w.sum(axis=1) == N))

    def apply(self, high, j, v):
        check(v.dtype == np.int64 and norm(v) < (1 << 46))
        diagonal = self.A if high == (j == 0) else self.B
        return diagonal*v - np.einsum('ij,ij->i', self.rates[j], v[self.dest[j]])

    def residual_base(self, high):
        x, sizes, N = self.x, self.sizes, self.N
        m = x.sum(axis=1)
        if high:
            den = self.scale
            p0 = den * np.ones_like(m)
            temp = [55, 87, 87, 55] if N == 32 else [305, 413, 413, 305]
            p1 = den - (m == 1) * (x @ temp)
            check(np.array_equal(self.apply(True, 0, p0), self.h*den))
            check(np.array_equal(self.apply(True, 1, p0) + self.apply(True, 0, p1),
                                 self.h*den))
        else:
            if N == 32:
                den, factor = 2175, 2
                a = [1450, 870, 870, 1450]
                b = [[925, 575, 585, 975],
                     [575, 355, 357, 585],
                     [585, 357, 355, 575],
                     [975, 585, 575, 925]]
            else:
                den, factor = 427525, 1
                a = [488600, 342020, 342020, 488600]
                b = [[275800, 195160, 196420, 280600],
                     [195160, 137935, 138376, 196420],
                     [196420, 138376, 137935, 195160],
                     [280600, 196420, 195160, 275800]]
            p0 = factor * (x @ a)
            p1 = factor * ((x @ b) * (sizes - x)).sum(axis=1) + (2*m-N-1)*(p0//2)
            check(np.array_equal(self.apply(False, 0, p0) + self.apply(False, 1, p0),
                                 self.h*N*den))
            z = self.apply(False, 1, p0) + self.apply(False, 0, p1)
            check(np.array_equal(z + self.apply(False, 1, p1), self.h*comb(N, 2)*den))
            check(self.w[1] @ p0 == (N-1)*N*den)
            check(self.w[1] @ p1 == comb(N-1, 2)*N*den)
        check(self.w[0] @ p0 == N*den and self.w[0] @ p1 == 0)
        return den, self.apply(high, 1, p1)


def rational(model):
    """Return N and the sparse bordered determinant for det(J)/(N det(L))."""
    n = len(model.x)
    terms = np.zeros((n+1, 10, 3), dtype=np.int64)
    # Each row has ten slots (column, constant coefficient, linear coefficient).
    terms[:n, 0, 0] = np.arange(n)
    terms[:n, 0, 1] = model.B
    terms[:n, 0, 2] = model.A
    terms[:n, 1:5, 0] = model.dest[0]
    terms[:n, 1:5, 2] = -model.rates[0]
    terms[:n, 5:9, 0] = model.dest[1]
    terms[:n, 5:9, 1] = -model.rates[1]
    terms[:n, 9, 0] = n
    terms[:n, 9, 2] = model.h
    i = np.flatnonzero(model.w[0])
    terms[n, :len(i), 0] = i
    terms[n, :len(i), 1] = -model.w[0, i]
    return model.N, terms


def check_rational(model):
    # At neutrality multiply the bordered matrix by scaled fixation values
    # and a final coordinate equal to minus their common denominator.
    N, terms = rational(model)
    check(N == model.N)
    u = [model.scale // d for d in model.degree]
    den = sum(x*v for x, v in zip(model.sizes, u))
    z = np.append(model.x @ u, -den)
    product = ((terms[:, :, 1] + terms[:, :, 2]) * z[terms[:, :, 0]]).sum(axis=1)
    check(not product[:-1].any() and product[-1] == -den)


def lift(p, d, high, n):
    """Power coefficients after t=(p+u)/d, sharing one integer denominator."""
    a = [1 if high else comb(n-j-1, 2) for j in range(n-2)]
    k = len(a)-1
    return ([sum(a[i]*comb(i, j)*p**(i-j)*d**(k-i) for i in range(j, k+1))
             for j in range(k+1)], d**k)


def bernstein_min(a):
    k = len(a)-1
    return min(sum(a[j]*s**j*comb(i, j)*factorial(j)*factorial(k-j)
                   for j in range(i+1)) for s in (1, -1) for i in range(k+1))


def certify(model, mode, p, d, coeff):
    N = model.N
    high, lower = mode == 'high', mode == 'mirror'
    check(0 < p < d <= 16 and len(coeff) < N-2)
    den, base = model.residual_base(high)
    us, ud = lift(p, d, high, N)
    # Divide before scaling to keep the integer arrays within their range.
    q, r = np.divmod(base, den)
    check(max(den, norm(q)) * (d*Q) < 2**58)
    a = (d*Q)*q + ((d*Q)*r)//den
    check(norm(a) < 2**58)

    h = model.h
    margin = np.zeros_like(h)
    prev = 0
    means = []
    for j, numerator in enumerate(us):
        u = (d*Q*numerator)//ud
        check(u >= 0 and u*norm(h) < 2**58)
        if j < len(coeff):
            v = coeff[j]
            check(v.shape == h.shape)
            f0 = model.apply(high, 0, v)
            f1 = model.apply(high, 1, v)
            check(d*norm(f0) < 2**59 and p*norm(f1) < 2**59)
            means.append(int(model.w[int(lower)] @ v))
        else:
            f0 = f1 = 0
            means.append(0)
        z = d*f0 + p*f1 + prev + (a if j == 0 else 0) - u*h
        prev = f1
        check(norm(z) < 2**55)
        if j == 0:
            margin += -z if lower else z
        else:
            margin -= np.abs(z)
        margin -= h + 1
    check(margin.min() > 0)
    gd = 1
    if lower:
        hi, gd = lift(p, d, False, N-1)
        gap = [v*gd - N*Q*w for v, w in zip(means, hi + [0])]
    else:
        gap = [-v for v in means]
    if N == 32:
        num, denom = (2, 25) if mode == 'low' else (1, 500)
    else:
        num, denom = (1, 4) if mode == 'low' else (3, 1000)
    scale = N*Q*gd*factorial(len(gap)-1)
    check(denom*bernstein_min(gap) > num*scale)


# Only the proposal step below uses floating point. Failed proposals cannot pass
# the integer checks above for a false inequality.
def propose(model, mode, p, d, degree, bias):
    N = model.N
    high = mode == 'high'
    den, base = model.residual_base(high)
    us, ud = lift(p, d, high, N)
    d0, d1 = (model.A, model.B) if high else (model.B, model.A)
    center = p/d
    diag = d0 + center*d1
    rows = np.hstack(model.rates) / diag[:, None]
    rows[:, 4:] *= center
    idx = np.hstack(model.dest)
    down = model.rates[1].astype(float)

    def apply(x):
        return x - np.einsum('ij,ij->i', rows, x[idx])

    def dot(x, y):
        return np.einsum('i,i->', x, y)

    def small(x):
        return np.max(np.abs(x)) < 1.e-11

    def bicgstab(b):
        x = np.zeros_like(b)
        for restart in range(4):
            r = b-apply(x) if restart else b
            if small(r):
                break
            shadow = np.ones_like(r)
            if restart:
                shadow += np.random.default_rng(100+restart).normal(size=len(r))
            direction = r
            rho = dot(r, shadow)
            for _ in range(400):
                v = apply(direction)
                divisor = dot(v, shadow)
                if abs(divisor) < 1.e-60:
                    break
                alpha = rho/divisor
                residual = r - alpha*v
                if small(residual):
                    x += alpha*direction
                    break
                w = apply(residual)
                omega = dot(w, residual) / dot(w, w)
                x += alpha*direction + omega*residual
                r = residual - omega*w
                if small(r):
                    break
                old, rho = rho, dot(r, shadow)
                if abs(old*omega) < 1.e-70:
                    break
                direction = r + (rho*alpha/(omega*old))*(direction-omega*v)
            if np.max(np.abs(b-apply(x))) < 5.e-10:
                break
        return x

    out = []
    v = np.zeros_like(diag)
    for j in range(degree+1):
        b = (us[j]/ud)*model.h
        if j == 0:
            b = b - base/den + bias
        else:
            b -= (d1*v - np.einsum('ij,ij->i', down, v[model.dest[1]])) / d
        v = bicgstab(b/diag)
        out.append(np.rint(v*Q).astype(np.int64))
    return out


def verify(sizes):
    model = Quotient(sizes)
    check_rational(model)
    tests = [('high', 1, 4, 14, .025), ('low', 1, 4, 16, .5)]
    for mode, sign in (('low', 1), ('mirror', -1)):
        for p, d, degree, magnitude in ((5, 8, 17, .15), (13, 16, 15, .25),
                                         (15, 16, 22, .4)):
            tests.append((mode, p, d, degree, sign*magnitude))
    for mode, p, d, degree, bias in tests:
        y = propose(model, mode, p, d, degree, bias)
        certify(model, mode, p, d, y)
        print('verified', model.N, mode, p, d, degree, flush=True)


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


if __name__ == '__main__':
    check_tangencies()
    verify((6, 10, 10, 6))
    verify((21, 15, 15, 21))
    print(json.dumps({'interval': ['1', '1']}))
