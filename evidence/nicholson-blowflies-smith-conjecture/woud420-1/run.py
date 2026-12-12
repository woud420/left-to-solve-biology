"""A frequency certificate for rational rectangles in the Smith gap.

Uses the published Popov theorem and Liz–Röst Corollary 9, as in
TheBeems PR 191. A single scaled interval cover works at all delays
of interest. The geometry uses a tangent to the Nicholson feedback.
"""

import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, isqrt

D = 10**44


def up(a, b):
    assert b > 0
    return -((-a) // b)


class I:
    def __init__(self, x, y=None):
        if y is None:
            self.a = self.b = D * x
        else:
            self.a, self.b = x, y
        assert isinstance(self.a, int) and isinstance(self.b, int) and self.a <= self.b

    def __neg__(self):
        return I(-self.b, -self.a)

    def __add__(self, v):
        if isinstance(v, int):
            v = I(v)
        return I(self.a + v.a, self.b + v.b)

    __radd__ = __add__

    def __sub__(self, v):
        return self + -v

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        if isinstance(v, int):
            v = I(v)
        z = [self.a * v.a, self.a * v.b, self.b * v.a, self.b * v.b]
        return I(min(z) // D, up(max(z), D))

    __rmul__ = __mul__


def box(a, b=None):
    if b is None:
        b = a
    assert isinstance(a, F) and isinstance(b, F) and a <= b
    return I((D * a.numerator) // a.denominator, up(D * b.numerator, b.denominator))


def horner(c, x):
    y = I(0)
    for a in reversed(c):
        y = x * y + a
    return y


def const():
    def angle(m, n):
        s = sum(F((-1) ** i, m ** (2 * i + 1) * (2 * i + 1)) for i in range(n))
        return [s, s + F(1, m ** (2 * n + 1) * (2 * n + 1))]

    p, q = angle(5, 38), angle(239, 14)
    lo = 16 * p[0] - 4 * q[1]
    hi = 16 * p[1] - 4 * q[0]
    assert 3 < lo < hi < F(22, 7)
    return box(lo, hi)


PI = const()


def rsqrt(x):
    return I(isqrt(D * x.a), isqrt(D * x.b) + 1)


def div(x, y):
    assert x.a >= 0 and y.a > 0
    return I(x.a * D // y.b, up(x.b * D, y.a))


def atan(x):
    q = div(x, rsqrt(1 + x * x) + 1)
    z = q * q
    assert z.b < D
    p = horner(atan_short, z)
    return 2 * q * (p + I(0, up(z.b**22, D**21)))


atan_short = [box(F((-1) ** i, 2 * i + 1)) for i in range(22)]
cosine = [box(F((-1) ** i, factorial(2 * i))) for i in range(15)]
sine = [box(F((-1) ** i, factorial(2 * i + 1))) for i in range(15)]


def trig(x):
    mid = (x.a + x.b) // 2
    assert 0 <= mid < 4 * D
    z = I(mid, mid)
    e = x.b - mid + up(4**29 * D, factorial(29))
    return horner(cosine, z * z) + I(-e, e), z * horner(sine, z * z) + I(-e, e)


def popov():
    # The three conditions are N>0, N''>0, and the modulus test.
    minima = [100 * D] * 3
    for i in range(160):
        a = I(i * D // 80, (i + 1) * D // 80)
        k2 = 1 + a * a
        k = rsqrt(k2)
        t = PI - atan(a)
        r = div(a, a + k2 * t)
        assert t.a > 0 and r.a >= 0
        minima[2] = min(minima[2], ((1 - r * r * k2) * 36 - 25).a)
        V = (r - 1) * a
        B = r * a * a
        J = div(I(1), k)
        for l in range(120):
            y = I(l * D // 100, (l + 1) * D // 100)
            c, s = trig(t * y)
            U = 1 + B * y * y
            if l < 75:
                value = (1 + a * a * y * y) * J + U * c + V * y * s
                minima[0] = min(minima[0], value.a)
            else:
                second = (
                    2 * a * a * J
                    + (2 * B + 2 * V * t - U * t * t) * c
                    - (4 * B * t + V * t * t) * y * s
                )
                minima[1] = min(minima[1], second.a)
    print("scaled Popov margins in units of 10^-44", minima, flush=True)
    assert min(minima) > 0


def large():
    # Cover a >= 2 via t = 1/a. The ratio r*k is at most 2/pi.
    assert PI.a > 3 * D and 27**2 * (PI.a**2 - 4 * D**2) > 20**2 * PI.a**2

    def sweep(t, y, mode, d):
        h = rsqrt(1 + t * t)
        j = div(I(1), h)
        p = div(PI, I(2)) + atan(t)
        rho = div(I(1), t + h * h * p)
        c, s = trig(y * p)
        b = 1 - t * rho
        if mode == 0:
            # Drop positive first term, bound sinc above by one.
            assert c.a > 0 and b.a > 0
            g = j + rho * c - b * p
        elif mode == 1:
            g = (t * t + y * y) * j + (t + rho * y * y) * c - b * y * s
        else:
            g = (
                2 * j
                + (2 * rho - 2 * b * p - (t + rho * y * y) * p * p) * c
                - (4 * rho * p - b * p * p) * y * s
            )
        if g.a > 0:
            return 1
        if d >= 32:
            raise ArithmeticError((t.a, t.b, y.a, y.b, mode))

        def halves(q):
            m = (q.a + q.b) // 2
            return (I(q.a, m), I(m, q.b))

        if t.b - t.a > y.b - y.a:
            return sum(sweep(u, y, mode, d + 1) for u in halves(t))
        return sum(sweep(t, u, mode, d + 1) for u in halves(y))

    split = 87 * D // 100
    total = sweep(I(0, D // 64), I(0, D // 8), 0, 0)
    total += sweep(I(D // 64, D // 2), I(0, D // 8), 1, 0)
    total += sweep(I(0, D // 2), I(D // 8, split), 1, 0)
    total += sweep(I(0, D // 2), I(split, 27 * D // 20), 2, 0)
    print("Large gain Popov inequalities checked on", total, "cells", flush=True)


def bounds():
    for c0, c1, b in [(F(1), F(31, 20), F(1, 2)), (F(31, 20), F(1731, 1000), F(3, 10))]:

        def exp_bounds(x):
            assert 0 <= x <= 3
            term = F(1)
            s = term
            for j in range(1, 41):
                term = term * x / j
                s += term
            return s, s + term * x / 41 / (1 - x / 42)

        g = max(F(0), exp_bounds(c1)[1] - 2 * c1 - 1)
        assert b * exp_bounds(g)[1] < 1
        assert b * exp_bounds(1 + c0 - b)[0] > 1 + c0
    print("Eventual lower bounds 1/2 and 3/10 verified.")


def lower_coeff(a):
    return a.numerator * D // a.denominator


def upper_coeff(a):
    return up(a.numerator * D, a.denominator)


def fixed(x, coeff):
    v = 0
    for k in reversed(coeff):
        v = x * v // D + k
    return v


def above(x, coeff):
    v = 0
    for k in reversed(coeff):
        v = up(x * v, D) + k
    return v


# Taylor bounds for (u-1+exp(-u))/u^2 for u <= 1.016.
MLO = [lower_coeff(F((-1) ** i, factorial(i + 2))) for i in range(26)]
MHI = [upper_coeff(F((-1) ** i, factorial(i + 2))) for i in range(25)]
AT = [upper_coeff(F((-1) ** i, 2 * i + 1)) for i in range(27)]
LG = [lower_coeff(F(2, 2 * i + 1)) for i in range(30)]
LN2 = up(69314718055994530941723213 * D, 10**26)


def log_check():
    r = F(1, 3)
    assert sum(2 * r ** (2 * i + 1) / (2 * i + 1) for i in range(30)) + 2 * r**61 / (
        61 * (1 - r * r)
    ) < F(LN2, D)


def sector(u):
    assert 0 < u <= 127 * D // 125
    l = fixed(u, MLO)
    h = above(u, MHI)
    assert 0 < l <= h
    a = D * D // h - D
    b = up(D * D, l) - D
    assert D < a <= b and b - D < u < a
    k = up((b - u) * D**3, (D - u) * D**2 + u * u * l)
    assert a <= k <= 2 * D
    return a, k


def hopf(k):
    # arccos(-1/k)=pi-2 atan(sqrt(k^2-1)/(k+1)).
    a = isqrt(k * k - D * D) + 1
    z = (k - D) * D // (k + D)
    # fixed upper bound on the alternating polynomial evaluated at
    # the lower argument, using monotonicity of atan(sqrt(z))/sqrt(z).
    p = above(z, AT)
    return PI.a * D // a - up(2 * p * D, k + D) - 1


def delay(c):
    # L = c log(1+(c-1)/(1+c^2)).
    assert D < c <= 1731 * D // 1000
    v = D * (c - D) * D // (2 * (D**2 + c * c) + (c - D) * D)
    g = c * v * fixed(v * v // D, LG[:13]) // D**2
    assert 0 < g < D
    m = D.bit_length() - g.bit_length()
    m += int(g << m < D)
    x = g << m
    assert D <= x < 2 * D
    v = (x - D) * D // (x + D)
    return m * LN2 - v * fixed(v * v // D, LG) // D + 1


def area(N):
    lo = 0
    A = count = 0
    h = sha256()
    for i in range(1, N + 1):
        u = (127 * D * i**4) // (125 * N**4)
        hi, k = sector(u)
        assert hi > lo
        if lo:
            bottom = delay(lo)
            top = hopf(k)
            if top > bottom:
                assert bottom * 100 > 105 * D
                A += (hi - lo) * (top - bottom)
                count += 1
                line = f"{lo} {hi} {bottom} {top}"
                h.update((line + "\n").encode())
                if "--boxes" in sys.argv:
                    print(line)
        lo = hi
    print("rectangles", count, "area", F(A, D * D), h.hexdigest(), flush=True)
    return A


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    popov()
    large()
    bounds()
    log_check()
    ans = area(250000)
    print(json.dumps({"interval": [str(F(ans, D**2))] * 2}))
