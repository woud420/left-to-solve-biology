"""Rational certificates for global decay through the critical delay.

All numerical decisions use Python integers or fractions. The frequency
multiplier is due to jaykobdetar (PR 93). This checker uses direct interval
evaluation of its expanded real form and a half-period time shift.
"""

import json
from fractions import Fraction as F
from math import comb, factorial, isqrt

LOW = "0.1679381754623501652229379683197209596910"
HIGH = "0.1679381754623501652229379683197209596911"
D = 10**20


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


def threshold():
    scale = 10**56
    a = isqrt(99 * scale**2)
    lo = F(LOW)
    hi = F(HIGH)
    assert 0 < lo < hi < F(21, 125)
    # Bound the angle by comparing cosine at the inner endpoints.
    for x, side in ((lo * (a + 1) / scale, 1), (hi * a / scale, -1)):
        assert 1 < x < 2
        p = sum((-1) ** k * x ** (2 * k) / factorial(2 * k) for k in range(27))
        assert side * (p + F(1, 10)) > x**53 / factorial(53)
    print("T = acos(-1/10)/sqrt(99), bracketed at 40 places")
    return box(lo, hi), box(3 / (1 + 100 * hi), 3 / (1 + 100 * lo))


def horner(c, x):
    y = I(0)
    for a in reversed(c):
        y = x * y + a
    return y


cosine = [box(F((-1) ** k, factorial(2 * k))) for k in range(14)]
sine = [box(F((-1) ** k, factorial(2 * k + 1))) for k in range(14)]
err = up(D * 2**27, factorial(27))
assert err * factorial(28) >= D * 2**28


def terms(w, T, J):
    z = w * T
    assert 0 <= z.a <= z.b < 2 * D
    c = horner(cosine, z * z) + I(-err, err)
    s = z * horner(sine, z * z) + I(-err, err)
    u = 17 + J * w * w
    v = J - 17
    Q = 71 + w * w + u * c + v * w * s
    Q2 = 2 + (2 * J + 2 * v * T - u * T * T) * c - (4 * J * T + v * T * T) * w * s
    return Q, Q2, 17 * (s + w * c) - J * w * (c - w * s)


def multiplier(T, J):
    w = F(41, 4)
    v = w * w
    j = F(J.b, D)
    assert 0 < J.a <= J.b < 17 * T.a and T.b * w < 2 * D
    assert 17**2 > j * j and w > 1
    assert (71 + v) ** 2 > (1 + v) * (289 + j * j * v)
    assert 2 * (71 + v) > 289 + j * j * (1 + 2 * v) and j * j < 1
    assert terms(box(w), T, J)[2].a > 0
    M = 512
    assert (19 * M) % 2 == 0 and (41 * M) % 4 == 0
    split = 19 * M // 2
    end = 41 * M // 4
    assert F(19, 2) ** 2 < 99 < w * w
    margins = [D * 100, D * 100]
    for i in range(end):
        x = box(F(i, M), F(i + 1, M))
        k = int(i >= split)
        margins[k] = min(margins[k], terms(x, T, J)[k].a)
    assert min(margins) > 0
    print(
        "Q on [0,9.5] and Q'' on [9.5,10.25], interval lower bounds",
        *(str(F(x, D)) for x in margins),
    )
    print(
        "At w=sqrt(99) check Q=Q'=0 analytically. High frequencies use the phase envelope."
    )


def nonlinear():
    den = [comb(20, k) + int(k == 0) for k in range(21)]
    R = [
        (2 if k == 0 else 0)
        - (den[k] if k <= 20 else 0)
        + (10 * den[k - 1] if k else 0)
        for k in range(22)
    ]
    assert R[:2] == [0, 0] and R[2] == 5 * den[0]
    V = [(R[k + 3] if k + 3 < len(R) else 0) - 5 * den[k + 1] for k in range(20)]
    assert V[0] == 330 * den[0]
    for i in range(-60, 60):
        x = box(F(i, 1000), F(i + 1, 1000))
        r = horner(R[2:], x)
        d = horner(den, x)
        v = horner(V, x)
        assert d.a > 0 and max(abs(r.a), abs(r.b)) <= 22 * d.a and v.a >= 260 * d.b
    # 3.15/9 = 0.35. cos(3.15/2) < 0 by the alternating expansion.
    t = F(63, 40)
    assert sum((-1) ** k * t ** (2 * k) / factorial(2 * k) for k in range(5)) < 0
    K = F(7, 20)
    margin = 3 * (260 - 5 * F(3, 2) * K * 22) - 22**2
    assert margin > 0
    print("|R| <= 22 y^2, yR >= 5 y^3 + 260 y^4, half-period energy margin", margin)


def forcing(z, sign):
    assert 0 <= z <= D and sign in (-1, 1)
    a = D**20
    b = (D - sign * z) ** 20
    return up(D * sign * (a - b), a + b)


def envelope():
    N = 512
    assert 21 * D % (125 * N) == 0
    h = 21 * D // (125 * N)
    exp = [D]
    for _ in range(N):
        exp.append(up(exp[-1] * D, D - h))

    def step(A, sgn):
        c = forcing(A, sgn) if A < D else D
        y = m = 0
        for j in range(N, 0, -1):
            z = min(A, up(c * (exp[j] - D), D))
            H = forcing(z, sgn)
            y += up((H - y) * h, D if H >= y else D + h)
            m = max(m, y)
        return m

    target = D * 3 // 50
    assert 2 * D < target * sum(F(6) ** i / factorial(i) for i in range(7))
    assert 7 - 3 * F(21, 125) > 6
    A = 2 * D
    for j in range(20):
        vals = [step(A, i) for i in (-1, 1)]
        b = max(vals)
        print("band", j, "input", F(A, D), "maximum forced excursion", F(b, D))
        assert b < A
        if A == target:
            print(
                "forward band and entry after",
                7 * j,
                "time units from the two-unit band",
            )
            return
        A = max(b, target)
    raise ArithmeticError("no trapping band")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    print(
        "Bound general trajectories, then use the frequency inequality on finite cutoffs."
    )
    envelope()
    nonlinear()
    multiplier(*threshold())
    print(json.dumps({"interval": [LOW, HIGH]}))
