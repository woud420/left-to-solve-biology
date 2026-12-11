"""Exact-enclosure certificate for the fold in the 1952 Hodgkin–Huxley model."""
from fractions import Fraction
import io
import json
import math
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


# Interval
def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = self.lo if hi is None else np.asarray(hi, dtype=np.float64)

    def __add__(self, other):
        b = interval(other)
        return Interval(down(self.lo + b.lo), up(self.hi + b.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        b = interval(other)
        a0b0 = self.lo * b.lo
        a0b1 = self.lo * b.hi
        a1b0 = self.hi * b.lo
        a1b1 = self.hi * b.hi
        return Interval(
            down(np.minimum(np.minimum(a0b0, a0b1), np.minimum(a1b0, a1b1))),
            up(np.maximum(np.maximum(a0b0, a0b1), np.maximum(a1b0, a1b1))),
        )

    __rmul__ = __mul__

    def reciprocal(self):
        if np.any((self.lo <= 0) & (self.hi >= 0)):
            raise ArithmeticError("division by an interval containing zero")
        return Interval(down(1 / self.hi), up(1 / self.lo))

    def __truediv__(self, other):
        return self * interval(other).reciprocal()

    def __getitem__(self, key):
        return Interval(self.lo[key], self.hi[key])

    def magnitude(self):
        return np.maximum(-self.lo, self.hi)

    def center(self):
        return (self.lo + self.hi) * 0.5

    def strict_contains(self, other):
        return (other.lo > self.lo) & (other.hi < self.hi)

    def finite(self):
        return np.all(np.isfinite(self.lo) & np.isfinite(self.hi) & (self.lo <= self.hi))


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def q(numerator, denominator=1):
    if int(float(numerator)) != numerator or int(float(denominator)) != denominator:
        raise ArithmeticError("rational constants must start from exact integer operands")
    return Interval(numerator) / denominator


def stack(xs, axis=0):
    return Interval(
        np.stack([x.lo for x in xs], axis=axis),
        np.stack([x.hi for x in xs], axis=axis),
    )


def _directed_sum(xs, axis, rounding):
    values = np.moveaxis(xs, axis, -1)
    if values.shape[-1] == 0:
        return np.zeros(values.shape[:-1])
    while values.shape[-1] > 1:
        pairs = values.shape[-1] // 2
        summed = rounding(values[..., :2*pairs:2] + values[..., 1:2*pairs:2])
        if values.shape[-1] % 2:
            values = np.concatenate((summed, values[..., -1:]), axis=-1)
        else:
            values = summed
    return values[..., 0]


def sum_upper(xs, axis=-1):
    return _directed_sum(xs, axis, up)


def sum_interval(a, axis=-1):
    return Interval(_directed_sum(a.lo, axis, down), _directed_sum(a.hi, axis, up))


def exp_thin(x):
    """exp at point arrays. Halving gives an argument of magnitude at most one."""
    divisions = max(0, math.ceil(math.log2(max(1.0, np.max(np.abs(x))))))
    if divisions > 18:
        raise ArithmeticError("exponential exceeds the implemented range")
    z = Interval(x) / (1 << divisions)
    if np.any(z.magnitude() > 1 + 2**-20):
        raise ArithmeticError("bad exp scaling")
    # For |z| <= 1 + 2^-20, the Taylor error after degree 19 is < 4/20!.
    terms = THIN_EXP_COEFFS
    result = terms[-1]
    for coeff in reversed(terms[:-1]):
        result = coeff + z * result
    result = result + EXP_TAIL
    for _ in range(divisions):
        result *= result
    return result


def exp(x):
    x = interval(x)
    low = exp_thin(x.lo)
    high = exp_thin(x.hi)
    return Interval(low.lo, high.hi)


def exprel_coefficients(x, order):
    """The coefficients E^(j)(x)/j! are increasing for all real x."""
    endpoint = np.concatenate((x.lo, x.hi), axis=0)
    near = np.abs(endpoint) < 1
    far_argument = Interval(np.where(near, 1, endpoint))
    near_argument = Interval(np.where(near, endpoint, 0))
    efar = exp(far_argument)
    previous = (efar - 1) / far_argument
    out = []
    for k in range(order + 1):
        if k:
            previous = (efar * THIN_EXP_COEFFS[k] - previous) / far_argument
        # E^(k)(x)/k! = sum_l (x^l / (l! k! (k+l+1))).
        coeffs = REL_COEFFS[k]
        value = coeffs[-1]
        for coeff in reversed(coeffs[:-1]):
            value = coeff + near_argument * value
        value += EXP_TAIL * THIN_EXP_COEFFS[k]
        mid = len(x.lo)
        out.append(Interval(
            np.where(near, value.lo, previous.lo)[:mid],
            np.where(near, value.hi, previous.hi)[mid:],
        ))
    return out


# These factorials are represented exactly up to 22!, and the value 20!
# is an exact binary64 integer. Every reciprocal is rounded outward.
THIN_EXP_COEFFS = tuple(q(1, math.factorial(k)) for k in range(23))
EXP_RADIUS = q(4, math.factorial(20)).hi
EXP_TAIL = Interval(-EXP_RADIUS, EXP_RADIUS)
REL_COEFFS = tuple(
    tuple(THIN_EXP_COEFFS[k] * THIN_EXP_COEFFS[l] / (k + l + 1) for l in range(23))
    for k in range(23)
)


# Taylor
class Jet:
    """Value, period tangent, full initial derivative, and mixed derivative."""
    __slots__ = ("x", "u", "dx", "du")

    def __init__(self, x, u=0, dx=0, du=0):
        self.x, self.u, self.dx, self.du = map(interval, (x, u, dx, du))

    def __add__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.x + other, self.u, self.dx, self.du)
        return Jet(self.x + other.x, self.u + other.u, self.dx + other.dx, self.du + other.du)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, -self.u, -self.dx, -self.du)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.x * other, self.u * other, self.dx * other, self.du * other)
        return Jet(
            self.x * other.x,
            self.x * other.u + self.u * other.x,
            self.x * other.dx + self.dx * other.x,
            self.x * other.du + self.u * other.dx + self.dx * other.u + self.du * other.x,
        )

    __rmul__ = __mul__

    def lift(self, value, first, second):
        return Jet(value, first * self.u, first * self.dx,
                   first * self.du + second * self.u * self.dx)

    def recip(self):
        inverse = self.x.reciprocal()
        inv2 = inverse * inverse
        return self.lift(inverse, -inv2, 2 * inv2 * inverse)

    def __truediv__(self, other):
        return self * (other.recip() if isinstance(other, Jet) else interval(other).reciprocal())


class Series:
    """A lazy power series whose nodes cache every calculated coefficient."""

    def __init__(self, coefficient=None, initials=()):
        self.coefficient = coefficient
        self.values = list(initials)

    def __getitem__(self, k):
        while k >= len(self.values):
            self.values.append(self.coefficient(len(self.values)))
        return self.values[k]

    def append(self, value):
        self.values.append(value)

    def __add__(self, other):
        if isinstance(other, Series):
            return Series(lambda k: self[k] + other[k])
        return Series(lambda k: self[k] + other if k == 0 else self[k])

    __radd__ = __add__

    def __neg__(self):
        return Series(lambda k: -self[k])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Series):
            return Series(lambda k: sum(self[j] * other[k-j] for j in range(k+1)))
        return Series(lambda k: self[k] * other)

    __rmul__ = __mul__

    def recip(self):
        zero = self[0].recip()
        out = Series(lambda k: -(sum(self[j] * out[k-j] for j in range(1, k+1)) * zero),
                     [zero])
        return out

    def exp(self):
        c0 = exp(self[0].x)
        out = Series(
            lambda k: sum(self[j] * out[k-j] * j for j in range(1, k+1)) / k,
            [self[0].lift(c0, c0, c0)],
        )
        return out

    def exprel(self, order):
        initial = self[0]
        ranges = exprel_coefficients(initial.x, order + 2)
        seq = [initial.lift(ranges[k], (k+1)*ranges[k+1], ((k+1)*(k+2))*ranges[k+2])
               for k in range(order+1)]
        if not order:
            return Series(initials=[seq[0]])
        powers = [None, self]
        for j in range(2, order+1):
            source = powers[-1]
            def term(k, source=source, j=j):
                return sum(self[i] * source[k-i] for i in range(1, k-j+2))
            powers.append(Series(lambda k, r=term, j=j: r(k) if k >= j else Jet(0)))
        return Series(lambda k: sum(powers[j][k] * seq[j] for j in range(1, k+1)), [seq[0]])


def units(index, columns, box):
    out = np.zeros((len(box.lo), columns))
    out[:, index] = 1
    return out


def series(box, order):
    """Expects columns (u/100,m,n,h,u_T/100,m_T,n_T,h_T,J,T)."""
    if box.lo.shape[1] != 10:
        raise ValueError("expected ten coordinates")
    dimensions = box.lo.shape[1]
    states = [
        Series(initials=[Jet(box[:, i:i+1], box[:, i+4:i+5],
                             units(i, dimensions, box), units(i+4, dimensions, box))])
        for i in range(4)
    ]
    a, m, n, h = states
    J = Jet(box[:, 8:9], dx=units(8, dimensions, box))
    ratio = Jet(box[:, 9:10], 1, units(9, dimensions, box)) / 20
    u = a * 100
    an = ((10 - u) * q(1, 10)).exprel(order).recip() * q(1, 10)
    am = ((25 - u) * q(1, 10)).exprel(order).recip()
    bn = (u * q(-1, 80)).exp() * q(1, 8)
    bm = (u * q(-1, 18)).exp() * 4
    ah = (u * q(-1, 20)).exp() * q(7, 100)
    bh = (((30 - u) * q(1, 10)).exp() + 1).recip()
    m2, n2 = m*m, n*n
    u_rhs = (-(m2*m*h*(u-115)*120) - n2*n2*(u+12)*36 - (u-q(10613, 1000))*q(3, 10) + J)
    rhs = [
        u_rhs * q(1, 100) * ratio,
        (am - (am+bm)*m) * ratio,
        (an - (an+bn)*n) * ratio,
        (ah - (ah+bh)*h) * ratio,
    ]
    for k in range(order):
        for state, field in zip(states, rhs):
            state.append(field[k] / (k+1))
    values = []
    derivatives = []
    for k in range(order+1):
        jet = [state[k] for state in states]
        values.append(stack([v.x[:, 0] for v in jet] + [v.u[:, 0] for v in jet], axis=1))
        derivatives.append(stack([v.dx for v in jet] + [v.du for v in jet], axis=1))
    return values, derivatives


# Taylor Step
def inflate(x, relative, padding):
    width = up(x.hi - x.lo)
    extra = up(up(width * relative) + padding)
    return Interval(down(x.lo - extra), up(x.hi + extra))


def horner(coeffs, h):
    result = coeffs[-1]
    for term in reversed(coeffs[:-1]):
        result = result * h + term
    return result


def hull(a, b):
    return Interval(np.minimum(a.lo, b.lo), np.maximum(a.hi, b.hi))


def power(h, degree):
    product = Interval(np.ones_like(h.lo))
    for _ in range(degree):
        product *= h
    return product


def validate_step(x, steps, order, *, print_widths=False):
    h = Interval(steps[:, None])
    times = Interval(np.zeros_like(h.lo), h.hi)
    end_multiplier = power(h, order+1)
    range_multiplier = power(times, order+1)
    coefficients, derivative = series(x, order)
    base = horner(coefficients, times)
    rough = inflate(base, 0.25, 2**-24)
    for _ in range(4):
        y = Interval(
            np.column_stack((rough.lo, x.lo[:, 8:])),
            np.column_stack((rough.hi, x.hi[:, 8:])),
        )
        coarse_coefficients, coarse_derivatives = series(y, order+1)
        enclosure = base + range_multiplier * coarse_coefficients[-1]
        if not enclosure.finite():
            raise ArithmeticError("nonfinite enclosure")
        if np.all(rough.strict_contains(enclosure)):
            break
        failing = np.flatnonzero(~np.all(rough.strict_contains(enclosure), axis=1))
        if print_widths:
            print("rough enclosure failed at", failing.tolist(), flush=True)
        rough = inflate(hull(rough, enclosure), 0.125, 2**-24)
    else:
        raise ArithmeticError("could not enclose a time segment")

    result = horner(coefficients, h) + end_multiplier * coarse_coefficients[-1]
    norm = np.max(sum_upper(coarse_derivatives[1].magnitude(), axis=2), axis=1)
    flow_bound = exp(Interval(norm) * Interval(steps)).hi
    remainder_norm = sum_upper(coarse_derivatives[-1].magnitude(), axis=2)
    remainder = up(up(end_multiplier.hi * remainder_norm) * flow_bound[:, None])
    derivative_enclosure = horner(derivative, Interval(steps[:, None, None]))
    derivative_enclosure = derivative_enclosure + Interval(-remainder[:, :, None], remainder[:, :, None])
    if not result.finite() or not derivative_enclosure.finite():
        raise ArithmeticError("nonfinite Taylor flow")
    if print_widths:
        print("Taylor value remainder", np.max((end_multiplier * coarse_coefficients[-1]).magnitude()))
        print("Taylor derivative remainder", np.max(remainder))
        print("Largest rough state width", np.max(rough.hi - rough.lo))
    return result, derivative_enclosure, rough, coarse_coefficients[1]


# Shooting
def as_box(center, amount):
    return Interval(down(center - amount), up(center + amount))


def matmul(a, b):
    return sum_interval(a[..., :, :, None] * b[..., None, :, :], axis=-2)


def matvec(a, b):
    return sum_interval(a * b[..., None, :], axis=-1)


class CyclicPreconditioner:
    """Produce exact binary64 rows of an approximate inverse, one node at a time."""

    def __init__(self, a, b, fixed):
        self.a, self.b = a, b
        self.m, self.d, _ = a.shape
        self.fixed = list(fixed)
        self.free = [j for j in range(self.d) if j not in self.fixed]
        self.width = self.d*self.m
        self.unit = np.eye(self.d)
        self.start = self.unit.copy()
        self.start[:, self.fixed] = 0
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            sensitivity, residual = self.advance(sensitivity, residual, j)
        self.root = np.linalg.solve(sensitivity - self.start, -residual)

    def zero(self):
        return np.zeros((self.d, self.width))

    def advance(self, sensitivity, residual, j):
        sensitivity = self.a[j] @ sensitivity
        sensitivity[:, self.fixed] += self.b[j]
        residual = self.a[j] @ residual
        residual[:, self.d*j:self.d*(j+1)] -= self.unit
        return sensitivity, residual

    def blocks(self):
        sensitivity, residual = self.start.copy(), self.zero()
        for j in range(self.m):
            rows = sensitivity @ self.root + residual
            if j == 0:
                rows[self.fixed] = self.root[self.fixed]
            yield rows
            sensitivity, residual = self.advance(sensitivity, residual, j)

    def solve(self, rhs):
        return np.concatenate([rows @ rhs.ravel() for rows in self.blocks()])


def inverse_errors(preconditioner, a, b, values, *, report=False):
    """Enclose R*values and bound ||I-R*D|| with no unvalidated matrix products."""
    m, d = preconditioner.m, preconditioner.d
    fixed = preconditioner.fixed
    contractions = []
    residuals = []
    for i, rows in enumerate(preconditioner.blocks()):
        r = Interval(rows.reshape(d, m, d).transpose(1, 0, 2))
        target = sum_interval(matvec(r, values), axis=0)
        residuals.append(target)

        shift = Interval(np.roll(r.lo, 1, axis=0))
        product = matmul(r, a) - shift
        parameter_columns = sum_interval(matmul(r, b), axis=0)
        error_lo = product.lo.copy()
        error_hi = product.hi.copy()
        error_lo[0][:, fixed] = parameter_columns.lo
        error_hi[0][:, fixed] = parameter_columns.hi
        error_lo[i] = down(error_lo[i] - preconditioner.unit)
        error_hi[i] = up(error_hi[i] - preconditioner.unit)
        abs_error = Interval(error_lo, error_hi).magnitude()
        contractions.extend(sum_upper(sum_upper(abs_error, axis=2), axis=0))
    return max(contractions), Interval(
        np.stack([x.lo for x in residuals]), np.stack([x.hi for x in residuals])
    )


def fold_enclosure(data, radius, order):
    center = data[:, :10]
    steps = data[:, -1]
    radii = np.full_like(center, radius)
    # The phase equation fixes the section voltage, and its derivative is zero.
    radii[0, [0, 4]] = 0
    box = as_box(center, radii)
    box.lo[0, [0, 4]] = center[0, [0, 4]]
    box.hi[0, [0, 4]] = center[0, [0, 4]]
    print("computing thin center residual", flush=True)
    middle_flow, thin_derivative, _, _ = validate_step(Interval(center), steps, order, print_widths=True)
    residual = middle_flow - np.roll(center[:, :8], -1, axis=0)
    print("computing interval box derivative", flush=True)
    _, derivative, ranges, velocities = validate_step(box, steps, order, print_widths=True)
    a, b = derivative[:, :, :8], derivative[:, :, 8:]
    preconditioner = CyclicPreconditioner(thin_derivative[:, :, :8].center(),
                                         thin_derivative[:, :, 8:].center(), [0, 4])
    bound, applied_residual = inverse_errors(preconditioner, a, b, residual)
    correction = np.max(applied_residual.magnitude())
    contraction_test = up(correction + up(radius*bound))
    print("max residual", np.max(residual.magnitude()), "preconditioned", correction,
          "contraction", bound, "total radius", contraction_test, "box radius", radius, flush=True)
    if not (bound < 1 and contraction_test < radius):
        raise ArithmeticError("the shooting Krawczyk inclusion did not close")
    return box, derivative, ranges, velocities


# Fold Checks
def fold_curvature(box, derivative):
    a, b = derivative[:, :4, :4], derivative[:, :4, 8:9]
    second = matvec(derivative[:, 4:8, :4], box[:, 4:8]) + derivative[:, 4:8, 9]
    rhs = -second
    preconditioner = CyclicPreconditioner(a.center(), b.center(), [0])
    approx = preconditioner.solve(rhs.center()).reshape(-1, 4)
    nodes = approx.copy()
    nodes[0, 0] = 0
    residual = rhs - (
        matvec(a, Interval(nodes)) + b[:, :, 0] * approx[0, 0]
        - np.roll(nodes, -1, axis=0)
    )
    contraction, errors = inverse_errors(preconditioner, a, b, residual)
    if contraction >= 1:
        raise ArithmeticError("could not validate the branch Jacobian")
    maximum_error = (Interval(np.max(errors.magnitude())) / (1-Interval(contraction))).hi
    current_curvature = Interval(approx[0, 0]) + Interval(-maximum_error, maximum_error)
    print("branch Jacobian contraction", contraction, "J curvature", current_curvature.lo,
          current_curvature.hi, flush=True)
    if current_curvature.lo <= 0:
        raise ArithmeticError("the test did not establish positive current curvature")


def prove_least_period(box, ranges, velocities):
    section_voltage = box.lo[0, 0]
    section_possible = (ranges.lo[:, 0] <= section_voltage) & (ranges.hi[:, 0] >= section_voltage)
    up_possible = section_possible & (velocities.lo[:, 0] > 0)
    down_possible = section_possible & (velocities.hi[:, 0] < 0)
    print("possible crossings (up, down)", np.flatnonzero(up_possible).tolist(),
          np.flatnonzero(down_possible).tolist(), flush=True)
    if not up_possible[0] or not up_possible[-1] or np.any(section_possible & ~(up_possible | down_possible)):
        raise ArithmeticError("unclassified or nontransverse section crossing")
    if np.count_nonzero(up_possible & ~np.roll(up_possible, 1)) != 1:
        raise ArithmeticError("could not separate the single upward-crossing arc")


def monodromy_enclosure(step_matrices):
    """Validate the entire forward linear solve without interval wrapping."""
    center = step_matrices.center()
    points = [np.eye(4)]
    for step in center:
        points.append(step @ points[-1])
    points = np.array(points)
    residual = matmul(step_matrices, Interval(points[:-1])) - points[1:]
    weights = np.zeros((len(center), 4, 4))
    worst_contraction = worst_residual = 0.0
    for i, step in enumerate(center):
        weights[:i] = step @ weights[:i]
        weights[i] = np.eye(4)
        action = sum_interval(matmul(Interval(weights[:i+1]), residual[:i+1]), axis=0)
        worst_residual = max(worst_residual, np.max(action.magnitude()))
        product_error = Interval(weights[:i]) - matmul(
            Interval(weights[1:i+1]), step_matrices[1:i+1]
        )
        row_error = sum_upper(sum_upper(product_error.magnitude(), axis=2), axis=0)
        worst_contraction = max(worst_contraction, np.max(row_error))
    if worst_contraction >= 1:
        raise ArithmeticError("could not enclose the periodic variational solve")
    error = (Interval(worst_residual) / (1-Interval(worst_contraction))).hi
    print("variational preconditioner contraction", worst_contraction,
          "uniform error", error, flush=True)
    final_error = Interval(-error, error) * Interval(row_error[:, None])
    return Interval(points[-1]) + action + final_error


def verify_other_multipliers(derivative, initial_velocity):
    monodromy = monodromy_enclosure(derivative[:, :4, :4])
    print("monodromy width", np.max(monodromy.hi-monodromy.lo), flush=True)
    slope = initial_velocity[1:4] / initial_velocity[0]
    section = monodromy[1:4, 1:4] - slope[:, None] * monodromy[0:1, 1:4]
    trace = sum(section[j, j] for j in range(3))
    second = sum(section[i, i] * section[j, j] - section[i, j] * section[j, i]
                 for i in range(3) for j in range(i+1, 3))
    linear = trace - 1
    constant = second - linear
    if not (linear.finite() and constant.finite()):
        raise ArithmeticError("nonfinite multiplier bounds")
    total = up(linear.magnitude() + constant.magnitude())
    print("other multiplier quadratic: |linear| + |constant| <=", total, flush=True)
    if total >= 1:
        raise ArithmeticError("could not exclude other multipliers outside the unit disk")

# Untrusted centers, encoded as integer multiples of 2^-45.
SEED = """
7036874417766 9032583131121 15722827658074 12343661530686 0 294521018624 412391157838 -788672538693
7106689464631 9097616992485 15734960781554 12322248514512 -3473918960 292964232912 412174833274 -787921843383
7178513487851 9164331085194 15747301468193 12300457581991 -7014615132 291394834357 411954351897 -787147713005
7252424723803 9232785490742 15759856669751 12278275400209 -10624624823 289812614944 411729652166 -786349351323
7328505092909 9303042888700 15772633642434 12255688051096 -14306618519 288217350138 411500668919 -785525925046
7406840392090 9375168680702 15785639962859 12232681005036 -18063408988 286608797398 411267333114 -784676562480
7487520497050 9449231120036 15798883544948 12209239093845 -21897959884 284986694545 411029571545 -783800352234
7570639574713 9525301446932 15812372657780 12185346483230 -25813394902 283350758013 410787306543 -782896342026
7656296306109 9603454029643 15826115944473 12160986644883 -29813007498 281700680933 410540455655 -781963537605
7744594119957 9683766511370 15840122442146 12136142328414 -33900271210 280036131071 410288931295 -781000901848
7835641437146 9766319963018 15854401603002 12110795533374 -38078850614 278356748593 410032640382 -780007354067
7929551926250 9851199041735 15868963316615 12084927481651 -42352612941 276662143656 409771483946 -778981769586
8026444770110 9938492155119 15883817933453 12058518590633 -46725640384 274951893802 409505356708 -777922979670
8126444943446 10028291630869 15898976289707 12031548447578 -51202243133 273225541167 409234146636 -776829771859
8229683501272 10120693891595 15914449733480 12003995785725 -55786973144 271482589475 408957734472 -775700890824
8336297877802 10215799634332 15930250152386 11975838462804 -60484638689 269722500830 408675993229 -774535039836
8446432195261 10313714014217 15946390002620 11947053442696 -65300319692 267944692280 408388787653 -773330882971
8560237581851 10414546831568 15962882339529 11917616781168 -70239383857 266148532174 408095973665 -772087048206
8677872497786 10518412721431 15979740849743 11887503616709 -75307503616 264333336296 407797397756 -770802131539
8799503068019 10625431344407 15996979884891 11856688167737 -80510673867 262498363795 407492896364 -769474702328
8925303419855 10735727577313 16014614496925 11825143737574 -85855230499 260642812912 407182295207 -768103310049
9055456023188 10849431701875 16032660475058 11792842728851 -91347869665 258765816534 406865408588 -766686492671
9190152030558 10966679589294 16051134384327 11759756669204 -96995667750 256866437600 406542038674 -765222786912
9329591613552 11087612878079 16070053605729 11725856250390 -102806101954 254943664399 406211974733 -763710740603
9473984291339 11212379142010 16089436377909 11691111383203 -108787071380 252996405811 405874992353 -762148927444
9623549246242 11341132044533 16109301840295 11655491270830 -114946918478 251023486573 405530852634 -760535964414
9778515620213 11474031475182 16129670077575 11618964503561 -121294450647 249023642647 405179301355 -758870532107
9939122784915 11611243662870 16150562165364 11581499177992 -127838961742 246995516813 404820068130 -757151398237
10105620576744 11752941259986 16172000216842 11543063044061 -134590253163 244937654626 404452865553 -755377444545
10278269486552 11899303390259 16194007430096 11503623683428 -141558654115 242848500906 404077388345 -753547697245
10457340792050 12050515652214 16216608135835 11463148722724 -148755040518 240726396980 403693312506 -751661361106
10643116618829 12206770068782 16239827845056 11421606085148 -156190851932 238569578916 403300294494 -749717857119
10835889913627 12368264972274 16263693296145 11378964283645 -163878105704 236376177061 402897970444 -747716863549
11035964310838 12535204812350 16288232500802 11335192758427 -171829407355 234144217215 402485955435 -745658359974
11243653870356 12707799873025 16313474788037 11290262260897 -180057956016 231871623861 402063842841 -743542673662
11459282661546 12886265882923 16339450845369 11244145284943 -188577543452 229556225911 401631203783 -741370527324
11683184164530 13070823501186 16366192756181 11196816545189 -197402544929 227195765487 401187586712 -739143086968
11915700455963 13261697659484 16393734032023 11148253499899 -206547899784 224787910327 400732517158 -736862008161
12157181142180 13459116738672 16422109638464 11098436913967 -216029079190 222330270456 400265497687 -734529478634
12407981997914 13663311556806 16451356012879 11047351454667 -225862038104 219820419805 399786008103 -732148254767
12668463263933 13874514143507 16481511072319 10994986309745 -236063147897 217255923500 399293505954 -729721689142
12938987551875 14092956274337 16512614209409 10941335813962 -246649105572 214634371541 398787427397 -727253746094
13219917299581 14318867737895 16544706273905 10886400066649 -257636814898 211953419577 398267188483 -724749002106
13511611715471 14552474308100 16577829537343 10830185519347 -269043234203 209210837412 397732186938 -722212627954
13814423146369 14793995394786 16612027637906 10772705509505 -280885185008 206404565743 397181804516 -719650349921
14128692800171 15043641347561 16647345502416 10713980713859 -293179115236 203532781451 396615410004 -717068388026
14454745753345 15301610391233 16683829242105 10654039493939 -305940810485 200593971470 396032362977 -714473370270
14792885174439 15568085176322 16721526018655 10592918106463 -319185046870 197587014889 395432018390 -711872223186
15143385699387 15843228935589 16760483876832 10530660753653 -332925179368 194511272451 394813732095 -709272040600
15506485903682 16127181247545 16800751540018 10467319452813 -347172660588 191366682012 394176867383 -706679934261
15882379831830 16420053420775 16842378164980 10402953711048 -361936486598 188153857821 393520802625 -704102871729
16271207567301 16721923528956 16885413052407 10337629999462 -377222568957 184874190690 392844940068 -701547508494
16673044858070 17032831145619 16929905310137 10271421031213 -393033035649 181529945279 392148715840 -699020022447
17087891855042 17352771850011 16975903466552 10204404858645 -409365468242 178124349864 391431611156 -696525959423
17515661074411 17681691600274 17023455032466 10136663815559 -426212088287 174661673217 390693164680 -694070098405
17956164760500 18019481096982 17072606010944 10068283340432 -443558912746 171147282606 389932985953 -691656344028
18409101902660 18365970287580 17123400355885 9999350724144 -461384905798 167587676623 389150769709 -689287652429
18874045246316 18720923188897 17175879381990 9929953830669 -479661162426 163990486600 388346310814 -686965994210
19350428731010 19084033228710 17230081130757 9860179840665 -498350167174 160364440934 387519519513 -684692355694
19837535881980 19454919325892 17286039699526 9790114065829 -517405178680 156719287736 386670436507 -682466777000
20334489769089 19833122939586 17343784543167 9719838876430 -536769796158 153065672875 385799247356 -680288422976
20840245218684 20218106318477 17403339760778 9649432776222 -556377767030 149414972708 384906295559 -678155681065
21353584009554 20609252169428 17464723382451 9578969648826 -576153094197 145779083370 383992093626 -676066278828
21873113792224 21005864938864 17527946673836 9508518188642 -596010496336 142170171356 383057331362 -674017413220
22397271430643 21407173859442 17593013478459 9438141518476 -615856264140 138600392970 382102880605 -672005883874
22924331367933 21812337859227 17659919619446 9367896986238 -635589539447 135081592785 381129795641 -670028223308
23452419458274 22220452362327 17728652383291 9297836124938 -655104022885 131624993331 380139308614 -668080818209
23979532485296 22630557931769 17799190108157 9228004754305 -674290089769 128240889550 379132819351 -666160017399
24503563310511 23041650621626 17871501898063 9158443198709 -693037265252 124938362006 378111879225 -664262223617
25022331277628 23452693821079 17945547481751 9089186594651 -711236980095 121725022366 377078168897 -662383967769
25533617161436 23862631294307 18021277231286 9020265261604 -728785500893 118606803261 376033470078 -660521965572
26035201620667 24270401052421 18098632350461 8951705112021 -745586905839 115587802511 374979631758 -658673157560
26524905823008 24674949642811 18177545237070 8883528079348 -761555962063 112670188869 373918531686 -656834734140
27000632687788 25075246411393 18257940016477 8815752546583 -776620755615 109854173327 372852034217 -655004147872
27460407063681 25470297287255 18339733236908 8748393761723 -790724931421 107138046615 371781945883 -653179115298
27902413143326 25859157658119 18422834710126 8681464230155 -803829418609 104518280270 370709970317 -651357610682
28325027521467 26240943947601 18507148474978 8614974077423 -815913545003 101989685544 369637664218 -649537853813
28726846522784 26614843568605 18592573856272 8548931378600 -826975481320 99545621818 368566396111 -647718293817
29106706742789 26980123006459 18679006587789 8483342452847 -837031997109 97178244063 367497309545 -645897590565
29463698132049 27336133874655 18766339966377 8418212123452 -846117553016 94878777512 366431292153 -644074594988
29797169376221 27682316878883 18854466003884 8353543944908 -854282793521 92637807017 365368951747 -642248329272
30106725744826 28018203714867 18943276545349 8289340399390 -861592537394 90445568644 364310600214 -640417967647
30392219965454 28343417006691 19032664324973 8225603065453 -868123387142 88292231800 363256245623 -638582818264
30653736998528 28657668460312 19122523935791 8162332761972 -873961092186 86168161592 362205592521 -636742306436
30891573820888 28960755458732 19212752694182 8099529670330 -879197803231 84064152938 361158050025 -634895959406
31106215464834 29252556359563 19303251385996 8037193437727 -883929347997 81971630092 360112747012 -633043392677
31298308603295 29533024772559 19393924886804 7975323264268 -888252643206 79882807545 359068553414 -631184297879
31468633930781 29802183095653 19484682654110 7913917976224 -892263336518 77790810441 358024106468 -629318432085
31618078479042 30060115575510 19575439094178 7852976087574 -896053747739 75689754771 356977840689 -627445608468
31747608845162 30306961135643 19666113810086 7792495851677 -899711153406 73574789278 355928020273 -625565688174
31858246118165 30542906184875 19756631740737 7732475304660 -903316434883 71442102475 354872772743 -623678573278
31951043087021 30768177584554 19846923202704 7672912301871 -906943088978 69288899118 353810122705 -621784200706
32027064114291 30983035917046 19936923848082 7613804548531 -910656582777 67113351112 352738024757 -619882536989
32087367877863 31187769163063 20026574552057 7555149625562 -914514021401 64914528096 351654394751 -617973573750
32132993026586 31382686862806 20115821243712 7496945011375 -918564088719 62692312862 350557138781 -616057323822
32164946668628 31568114807063 20204614692953 7439188100295 -922847216329 60447306531 349444179444 -614133817906
32184195515279 31744390279766 20292910265386 7381876218179 -927395934830 58180727920 348313479101 -612203101702
32191659436310 31911857853377 20380667655672 7325006635682 -932235362785 55894310950 347163059976 -610265233431
32188207142900 32070865722752 20467850608510 7268576579556 -937383792183 53590203368 345991021101 -608320281700
32174653696349 32221762551409 20554426634881 7212583242300 -942853333889 51270869360 344795552167 -606368323659
32151759540843 32364894796037 20640366729850 7157023790414 -948650591935 48938998054 343574944454 -604409443405
32120230771907 32500604469990 20725645096836 7101895371485 -954777341159 46597419350 342327599054 -602443730600
32080720374734 32629227303949 20810238882108 7047195120280 -961231188133 44249027978 341052032634 -600471279267
32033830194832 32751091261274 20894127922213 6992920163996 -968006200380 41896716307 339746881013 -598492186739
31980113434410 32866515366435 20977294506126 6939067626793 -975093493367 39543316016 338410900842 -596506552749
31920077499419 32975808806794 21059723153216 6885634633719 -982481768597 37191548516 337042969635 -594514478616
31854187052520 33079270270623 21141400407461 6832618314111 -990157799263 34843983744 335642084439 -592516066551
31782867155433 33177187487278 21222314647934 6780015804548 -998106862465 32503006826 334207359371 -590511419025
31706506409321 33269836938654 21302455915184 6727824251418 -1006313118899 30170791981 332738022241 -588500638221
31625460023939 33357483714363 21381815752879 6676040813156 -1014759942313 27849282995 331233410480 -586483825546
31540052765026 33440381486217 21460387063919 6624662662195 -1023430202015 25540179533 329692966515 -584461081193
31450581745051 33518772580660 21538163980081 6573686986671 -1032306502268 23244928596 328116232776 -582432503756
31357319035141 33592888130581 21615141744219 6523110991911 -1041371382750 20964720410 326502846440 -580398189877
31260514086101 33662948290508 21691316604010 6472931901743 -1050607484301 18700488098 324852534032 -578358233935
31160395954303 33729162501514 21766685716252 6423146959641 -1059997684125 16452910509 323165105973 -576312727763
31057175334122 33791729794191 21841247060735 6373753429730 -1069525204398 14222417642 321440451138 -574261760390
30951046402898 33850839119888 21914999362786 6324748597672 -1079173697948 12009198154 319678531494 -572205417812
30842188487400 33906669701990 21987942023613 6276129771449 -1088927314393 9813208488 317879376866 -570143782775
30730767562715 33959391400386 22060075057642 6227894282055 -1098770749732 7634183224 316043079842 -568076934586
30616937595607 34009165083466 22131399036139 6180039484103 -1108689282074 5471646297 314169790882 -566004948930
30500841744890 34056143003004 22201915036416 6132562756370 -1118668795865 3324922778 312259713608 -563927897709
30382613431385 34100469168162 22271624596039 6085461502281 -1128695796629 1193150968 310313100316 -561845848890
30262377289719 34142279715560 22340529671487 6038733150336 -1138757417984 -924705423 308330247707 -559758866363
30140250013684 34181703273028 22408632600768 5992375154501 -1148841422416 -3029845185 306311492833 -557667009812
30016341106170 34218861315123 22475936069558 5946384994548 -1158936197068 -5123617753 304257209269 -555570334588
29890753543901 34253868508980 22542443080491 5900760176373 -1169030745606 -7207511699 302167803500 -553468891600
29763584366385 34286833049410 22608156925224 5855498232274 -1179114677020 -9283143681 300043711524 -551362727206
29634925197627 34317856982464 22673081159010 5810596721209 -1189178192099 -11352247888 297885395655 -549251883106
29504862708381 34347036516941 22737219577478 5766053229033 -1199212068166 -13416666070 295693341531 -547136396256
29373479025888 34374462323513 22800576195403 5721865368708 -1209207642552 -15478338145 293468055306 -545016298766
29240852097345 34400219821322 22863155227249 5678030780504 -1219156795206 -17539293442 291210061036 -542891617823
29107056012673 34424389452031 22924961069301 5634547132181 -1229051930745 -19601642561 288919898223 -540762375603
28972161291491 34447046941422 22985998283220 5591412119157 -1238885960198 -21667569867 286598119539 -538628589196
28836235138675 34468263548732 23046271580891 5548623464674 -1248652282630 -23739326601 284245288696 -536490270527
28699341672351 34488106303970 23105785810412 5506178919937 -1258344766818 -25819224594 281861978472 -534347426292
28561542127697 34506638233521 23164545943148 5464076264263 -1267957733065 -27909630578 279448768870 -532200057880
28422895039551 34523918574391 23222557061714 5422313305212 -1277485935274 -30012961050 277006245418 -530048161318
28283456406409 34540002977454 23279824348832 5380887878713 -1286924543327 -32131677686 274534997585 -527891727200
28143279838135 34554943700106 23336353076961 5339797849185 -1296269125826 -34268283258 272035617321 -525730740631
28002416689346 34568789788730 23392148598653 5299041109656 -1305515633227 -36425318049 269508697705 -523565181171
27860916180251 34581587251386 23447216337548 5258615581870 -1314660381398 -38605356712 266954831700 -521395022776
27718825506457 34593379221142 23501561779984 5218519216402 -1323700035607 -40811005563 264374611001 -519220233753
27576189939076 34604206110470 23555190467154 5178749992753 -1332631594959 -43044900271 261768624984 -517040776703
27433052916299 34614105757104 23608107987768 5139305919461 -1341452377269 -45309703922 259137459733 -514856608480
27289456127452 34623113561775 23660319971192 5100185034189 -1350160004399 -47608105419 256481697152 -512667680145
27145439590420 34631262618206 23711832081019 5061385403828 -1358752388023 -49942818208 253801914159 -510473936926
27001041723200 34638583835760 23762650009049 5022905124585 -1367227715847 -52316579289 251098681943 -508275318177
26856299410272 34645106055109 23812779469642 4984742322076 -1375584438252 -54732148495 248372565294 -506071757344
26711248064363 34650856157271 23862226194424 4946895151411 -1383821255372 -57192308016 245624121996 -503863181934
26565921684115 34655859166377 23910995927323 4909361797277 -1391937104593 -59699862151 242853902283 -501649513483
26420352908110 34660138346492 23959094419907 4872140474027 -1399931148459 -62257637247 240062448340 -499430667531
26274573065641 34663715292797 24006527427017 4835229425753 -1407802762993 -64868481837 237250293869 -497206553599
26128612224555 34666610017455 24053300702666 4798626926365 -1415551526405 -67535266931 234417963696 -494977075173
25982499236487 34668841030432 24099419996190 4762331279667 -1423177208199 -70260886462 231565973429 -492742129684
25836261779722 34670425415566 24144891048647 4726340819427 -1430679758660 -73048257855 228694829155 -490501608498
25689926399928 34671378902133 24189719589428 4690653909444 -1438059298712 -75900322722 225805027176 -488255396912
25543518548947 34671715932168 24233911333098 4655268943616 -1445316110150 -78820047658 222897053793 -486003374147
25397062621827 34671449723778 24277471976418 4620184345995 -1452450626228 -81810425124 219971385109 -483745413352
25250581992236 34670592330670 24320407195576 4585398570853 -1459463422609 -84874474414 217028486876 -481481381612
25104099046399 34669154698112 24362722643582 4550910102728 -1466355208651 -88015242690 214068814372 -479211139956
24957635215672 34667146715524 24404423947846 4516717456477 -1473126819042 -91235806078 211092812300 -476934543377
24811211007855 34664577265898 24445516707905 4482819177317 -1479779205773 -94539270808 208100914717 -474651440854
24664846037334 34661454272224 24486006493313 4449213840870 -1486313430432 -97928774404 205093544990 -472361675382
24518559054133 34657784741095 24525898841670 4415900053189 -1492730656826 -101407486906 202071115767 -470065084004
24372367971938 34653574803655 24565199256788 4382876450794 -1499032143920 -104978612112 199034028980 -467761497854
24226289895170 34648829754036 24603913206989 4350141700688 -1505219239090 -108645388854 195982675853 -465450742206
24080341145143 34643554085446 24642046123529 4317694500376 -1511293371678 -112411092280 192917436940 -463132636528
23934537285366 34637751524026 24679603399130 4285533577872 -1517256046855 -116279035149 189838682175 -460806994545
23788893146030 34631425060616 24716590386638 4253657691700 -1523108839781 -120252569134 186746770933 -458473624310
23643422847712 34624576980547 24753012397769 4222065630890 -1528853390049 -124335086117 183642052109 -456132328283
23498139824339 34617208891583 24788874701970 4190756214956 -1534491396428 -128530019496 180524864209 -453782903416
23353056845433 34609321750109 24824182525368 4159728293881 -1540024611883 -132840845467 177395535449 -451425141253
23208186037660 34600915885673 24858941049809 4128980748075 -1545454838879 -137271084313 174254383867 -449058828029
23063538905724 34591991023985 24893155411985 4098512488337 -1550783924954 -141824301670 171101717443 -446683744793
22919126352605 34582546308452 24926830702641 4068322455800 -1556013758573 -146504109776 167937834224 -444299667524
22774958699177 34572580320343 24959971965857 4038409621863 -1561146265247 -151314168712 164763022461 -441906367271
22631045703211 34562091097663 24992584198409 4008772988119 -1566183403912 -156258187611 161577560748 -439503610295
22487396577783 34551076152811 25024672349188 3979411586263 -1571127163582 -161339925852 158381718164 -437091158229
22344020009100 34539532489095 25056241318698 3950324477991 -1575979560251 -166563194228 155175754430 -434668768242
22200924173759 34527456616169 25087295958603 3921510754884 -1580742634060 -171931856086 151959920053 -432236193217
22058116755437 34514844564463 25117841071341 3892969538283 -1585418446713 -177449828445 148734456485 -429793181946
21915604961042 34501691898656 25147881409790 3864699979138 -1590009079153 -183121083084 145499596281 -427339479326
21773395536315 34487993730255 25177421676984 3836701257856 -1594516629481 -188949647595 142255563255 -424874826579
21631494780896 34473744729333 25206466525882 3808972584123 -1598943211132 -194939606420 139002572639 -422398961480
21489908562869 34458939135475 25235020559181 3781513196710 -1603290951291 -201095101844 135740831241 -419911618590
21348642332780 34443570767978 25263088329172 3754322363271 -1607561989566 -207420334965 132470537605 -417412529516
21207701137141 34427633035348 25290674337637 3727399380108 -1611758476897 -213919566633 129191882161 -414901423176
21067089631423 34411118944147 25317783035787 3700743571934 -1615882574713 -220597118357 125905047384 -412378026072
20926812092534 34394021107214 25344418824229 3674354291605 -1619936454337 -227457373184 122610207942 -409842062590
20786872430806 34376331751304 25370586052973 3648230919839 -1623922296630 -234504776545 119307530847 -407293255299
20647274201465 34358042724180 25396289021468 3622372864909 -1627842291878 -241743837078 115997175593 -404731325272
20508020615616 34339145501199 25421531978666 3596779562326 -1631698639923 -249179127420 112679294303 -402155992415
20369114550721 34319631191398 25446319123110 3571450474485 -1635493550541 -256815284972 109354031856 -399566975812
20230558560587 34299490543140 25470654603055 3546385090309 -1639229244047 -264657012645 106021526024 -396963994079
20092354884858 34278713949319 25494542516602 3521582924853 -1642907952162 -272709079577 102681907589 -394346765735
19954505458016 34257291452175 25517986911859 3497043518894 -1646531919107 -280976321837 99335300463 -391715009576
19817011917885 34235212747717 25540991787118 3472766438503 -1650103402942 -289463643106 95981821798 -389068445069
19679875613648 34212467189794 25563561091052 3448751274585 -1653624677148 -298176015349 92621582089 -386406792753
19543097613370 34189043793828 25585698722920 3424997642398 -1657098032448 -307118479476 89254685268 -383729774644
19406678711030 34164931240227 25607408532798 3401505181055 -1660525778866 -316296145989 85881228791 -381037114661
19270619433057 34140117877498 25628694321807 3378273552999 -1663910248025 -325714195640 82501303717 -378328539046
19134920044376 34114591725072 25649559842365 3355302443447 -1667253795688 -335377880080 79114994777 -375603776803
18999580553964 34088340475858 25670008798439 3332591559827 -1670558804527 -345292522527 75722380431 -372862560133
18864600719907 34061351498544 25690044845804 3310140631177 -1673827687132 -355463518433 72323532922 -370104624879
18729980053962 34033611839643 25709671592315 3287949407531 -1677062889251 -365896336191 68918518309 -367329710974
18595717825630 34005108225312 25728892598177 3266017659278 -1680266893258 -376596517849 65507396502 -364537562883
18461813065725 33975827062941 25747711376218 3244345176500 -1683442221853 -387569679878 62090221273 -361727930059
18328264569456 33945754442524 25766131392166 3222931768291 -1686591441979 -398821513967 58667040268 -358900567382
18195070899003 33914876137817 25784156064925 3201777262056 -1689717168965 -410357787881 55237894994 -356055235601
18062230385605 33883177607299 25801788766850 3180881502783 -1692822070877 -422184346372 51802820806 -353191701773
17929741131141 33850643994918 25819032824016 3160244352312 -1695908873086 -434307112168 48361846874 -350309739688
17797601009225 33817260130652 25835891516491 3139865688567 -1698980363036 -446732087038 44914996139 -347409130287
17665807665797 33783010530866 25852368078597 3119745404793 -1702039395205 -459465352955 41462285257 -344489662067
17534358519225 33747879398479 25868465699167 3099883408759 -1705088896268 -472513073355 38003724530 -341551131471
17403250759903 33711850622929 25884187521794 3080279621963 -1708131870429 -485881494523 34539317818 -338593343258
17272481349375 33674907779951 25899536645076 3060933978818 -1711171404935 -499576947106 31069062449 -335616110858
17142047018946 33637034131145 25914516122844 3041846425832 -1714210675748 -513605847763 27592949101 -332619256702
17011944267826 33598212623345 25929128964384 3023016920777 -1717252953375 -527974700986 24110961679 -329602612523
16882169360781 33558425887781 25943378134648 3004445431860 -1720301608838 -542690101082 20623077176 -326566019633
16752718325304 33517656239021 25957266554449 2986131936880 -1723360119771 -557758734350 17129265520 -323509329168
16623586948313 33475885673695 25970797100647 2968076422398 -1726432076638 -573187381461 13629489403 -320432402300
16494770772381 33433095868984 25983972606314 2950278882899 -1729521189054 -588982920060 10123704102 -317335110410
16366265091503 33389268180871 25996795860889 2932739319964 -1732631292193 -605152327601 6611857278 -314217335226
16238064946398 33344383642139 26009269610318 2915457741448 -1735766353271 -621702684443 3093888773 -311078968911
16110165119377 33298422960106 26021396557168 2898434160669 -1738930478082 -638641177213 -430269626 -307919914122
15982560128759 33251366514078 26033179360733 2881668595611 -1742127917585 -655975102460 -3960694413 -304740084002
15855244222863 33203194352518 26044620637118 2865161068144 -1745363074503 -673711870621 -7497470627 -301539402140
15728211373575 33153886189908 26055722959298 2848911603266 -1748640509934 -691859010304 -11040692107 -298317802470
15601455269513 33103421403281 26066488857171 2832920228363 -1751964949943 -710424172918 -14590461781 -295075229118
15474969308792 33051779028421 26076920817572 2817186972502 -1755341292124 -729415137672 -18146891946 -291811636197
15348746591403 32998937755701 26087021284283 2801711865754 -1758774612109 -748839816935 -21710104580 -288526987541
15222779911228 32944875925549 26096792658009 2786494938541 -1762270170001 -768706262005 -25280231653 -285221256381
15097061747700 32889571523509 26106237296343 2771536221037 -1765833416707 -789022669288 -28857415454 -281894424962
14971584257128 32833002174895 26115357513697 2756835742590 -1769470000164 -809797386896 -32441808926 -278546484100
14846339263693 32775145138999 26124155581218 2742393531205 -1773185771418 -831038921698 -36033576012 -275177432675
14721318250157 32715977302842 26132633726683 2728209613065 -1776986790539 -852755946820 -39632892014 -271787277066
14596512348274 32655475174446 26140794134360 2714284012099 -1780879332361 -874957309620 -43239943951 -268376030518
14471912328952 32593614875596 26148638944861 2700616749617 -1784869891998 -897652040135 -46854930931 -264943712452
14347508592162 32530372134075 26156170254958 2687207843986 -1788965190138 -920849360033 -50478064531 -261490347713
14223291156642 32465722275355 26163390117385 2674057310376 -1793172178073 -944558692049 -54109569173 -258015965756
14099249649394 32399640213705 26170300540610 2661165160567 -1797498042446 -968789669934 -57749682516 -254520599773
13975373295018 32332100442712 26176903488592 2648531402815 -1801950209684 -993552148916 -61398655844 -251004285762
13851650904899 32263077025174 26183200880506 2636156041789 -1806536350093 -1018856216661 -65056754451 -247467061541
13728070866276 32192543582357 26189194590455 2624039078584 -1811264381591 -1044712204756 -68724258043 -243908965707
13604621131226 32120473282591 26194886447152 2612180510795 -1816142473030 -1071130700684 -72401461118 -240330036538
13481289205578 32046838829175 26200278233585 2600580332671 -1821179047102 -1098122560305 -76088673360 -236730310859
13358062137812 31971612447590 26205371686660 2589238535344 -1826382782774 -1125698920816 -79786220021 -233109822844
13234926507951 31894765871979 26210168496827 2578155107133 -1831762617220 -1153871214184 -83494442296 -229468602787
13111868416495 31816270330899 26214670307678 2567330033926 -1837327747224 -1182651181017 -87213697700 -225806675829
12988873473426 31736096532314 26218878715538 2556763299644 -1843087629994 -1212050884873 -90944360421 -222124060645
12865926787329 31654214647825 26222795269029 2546454886779 -1849051983356 -1242082726940 -94686821673 -218420768101
12743012954660 31570594296125 26226421468624 2536404777018 -1855230785272 -1272759461082 -98441490033 -214696799878
12620116049208 31485204525669 26229758766179 2526612951944 -1861634272624 -1304094209185 -102208791756 -210952147069
12497219611802 31398013796559 26232808564462 2517079393814 -1868272939219 -1336100476759 -105989171083 -207186788756
12374306640298 31308989961640 26235572216660 2507804086427 -1875157532933 -1368792168735 -109783090512 -203400690564
12251359579909 31218100246811 26238051025876 2498787016060 -1882299051930 -1402183605381 -113591031065 -199593803200
12128360313928 31125311230569 26240246244627 2490028172489 -1889708739880 -1436289538269 -117413492511 -195766060978
12005290154906 31030588822779 26242159074320 2481527550090 -1897398080074 -1471125166182 -121250993569 -191917380335
11882129836349 30933898242710 26243790664738 2473285149009 -1905378788354 -1506706150878 -125104072078 -188047658339
11758859504995 30835203996356 26245142113511 2465300976416 -1913662804740 -1543048632584 -128973285124 -184156771192
11635458713766 30734469853073 26246214465597 2457575047833 -1922262283630 -1580169245077 -132859209136 -180244572734
11511906415455 30631658821571 26247008712756 2450107388525 -1931189582452 -1618085130227 -136762439929 -176310892944
11388180957251 30526733125323 26247525793039 2442898034978 -1940457248610 -1656813951810 -140683592706 -172355536441
11264260076193 30419654177444 26247766590276 2435947036433 -1950078004565 -1696373908424 -144623302000 -168378280992
11140120895664 30310382555103 26247731933584 2429254456499 -1960064730872 -1736783745275 -148582221566 -164378876021
11015739923027 30198877973577 26247422596882 2422820374829 -1970430446974 -1778062764631 -152561024198 -160357041124
10891093048558 30085099260018 26246839298432 2416644888856 -1981188289534 -1820230834643 -156560401492 -156312464582
10766155545775 29969004327056 26245982700401 2410728115607 -1992351488074 -1863308396282 -160581063517 -152244801885
10640902073348 29850550146383 26244853408445 2405070193563 -2003933337647 -1907316468040 -164623738417 -148153674253
10515306678737 29729692722431 26243451971336 2399671284593 -2015947168269 -1952276648048 -168689171922 -144038667155
10389342803743 29606387066351 26241778880615 2394531575945 -2028406310796 -1998211113207 -172778126753 -139899328837
10262983292169 29480587170455 26239834570297 2389651282291 -2041324058901 -2045142614903 -176891381935 -135735168826
10136200399803 29352245983350 26237619416619 2385030647842 -2054713626802 -2093094470798 -181029731991 -131545656446
10008965806964 29221315386003 26235133737843 2380669948509 -2068588102320 -2142090552174 -185193986012 -127330219309
9881250633856 29087746169008 26232377794125 2376569494133 -2082960394863 -2192155266220 -189384966598 -123088241794
9753025459020 28951488011361 26229351787449 2372729630764 -2097843177866 -2243313532614 -193603508655 -118819063503
9624260341168 28812489461086 26226055861640 2369150743012 -2113248825192 -2295590753674 -197850458040 -114521977698
9494924844741 28670697918087 26222490102460 2365833256442 -2129189340977 -2349012777275 -202126670039 -110196229694
9364988069541 28526059619654 26218654537797 2362777640039 -2145676282354 -2403605851668 -206433007667 -105841015230
9234418684807 28378519629089 26214549137964 2359984408737 -2162720674473 -2459396571230 -210770339782 -101455478786
9103184968162 28228021827975 26210173816102 2357454126007 -2180332917179 -2516411812111 -215139538986 -97038711863
8971254849862 28074508912668 26205528428711 2355187406511 -2198522682719 -2574678656619 -219541479322 -92589751202
8838595962819 27917922395642 26200612776319 2353184918827 -2217298803769 -2634224305111 -223977033719 -88107576957
8705175698923 27758202612395 26195426604297 2351447388245 -2236669151110 -2695075974012 -228447071210 -83591110794
8570961272172 27595288734687 26189969603827 2349975599633 -2256640500197 -2757260778521 -232952453872 -79039213945
8435919789215 27429118790965 26184241413055 2348770400380 -2277218385911 -2820805598379 -237494033488 -74450685187
8300018327894 27259629694897 26178241618426 2347832703421 -2298406944752 -2885736925014 -242072647921 -69824258762
8163224024431 27086757283040 26171969756217 2347163490338 -2320208743720 -2952080688205 -246689117171 -65158602243
8025504169941 26910436362758 26165425314295 2346763814549 -2342624595196 -3019862060300 -251344239105 -60452314342
7886826316953 26730600771588 26158607734105 2346634804578 -2365653357124 -3089105235878 -256038784842 -55703922685
7747158396685 26547183449392 26151516412911 2346777667415 -2389291717862 -3159833184641 -260773493787 -50911881548
7606468847814 26360116524695 26144150706302 2347193691957 -2413533965149 -3232067375176 -265549068284 -46074569598
7464726757507 26169331416769 26136509930985 2347884252541 -2438371738720 -3305827467130 -270366167889 -41190287642
7321902015495 25974758955117 26128593367883 2348850812549 -2463793766230 -3381130969243 -275225403248 -36257256430
7177965481970 25776329518124 26120400265554 2350094928101 -2489785582308 -3457992860589 -280127329564 -31273614545
7032889170073 25573973192802 26111929843951 2351618251810 -2516329230757 -3536425172357 -285072439655 -26237416436
6886646443730 25367619957623 26103181298538 2353422536598 -2543402950167 -3616436527448 -290061156597 -21146630644
6739212231543 25157199890616 26094153804792 2355509639561 -2570980843471 -3698031635217 -295093825952 -15999138299
6590563257415 24942643404955 26084846523093 2357881525860 -2599032532355 -3781210738769 -300170707576 -10792731967
6440678288484 24723881514430 26075258604029 2360540272615 -2627522797811 -3865969012354 -305291967036 -5525114945
6289538400875 24500846131238 26065389194129 2363488072781 -2656411208607 -3952295906656 -310457666631 -193901117
6137127263630 24273470398639 26055237442045 2366727238966 -2685651739985 -4040174440090 -315667756052 5203384502
5983431441045 24041689061058 26044802505184 2370260207144 -2715192385536 -4129580434681 -320922062702 10669304389
5828440713436 23805438874240 26034083556817 2374089540230 -2744974765873 -4220481695686 -326220281714 16206506140
5672148416142 23564659058050 26023079793655 2378217931443 -2774933738553 -4312837134846 -331561965719 21817718915
5514551796301 23319291794450 26011790443919 2382648207393 -2804997014525 -4406595838126 -336946514412 27505748510
5355652386615 23069282773073 26000214775889 2387383330819 -2835084787359 -4501696079912 -342373163987 33273470824
5195456394973 22814581786600 25988352106938 2392426402882 -2865109382548 -4598064287001 -347840976513 39123823498
5033975108352 22555143377932 25976201813047 2397780664915 -2894974935239 -4695613957386 -353348829356 45059795469
4871225308994 22290927540731 25963763338778 2403449499507 -2924577105939 -4794244540689 -358895404722 51084414167
4707229700273 22021900474504 25951036207710 2409436430810 -2953802844894 -4893840289370 -364479179470 57200730103
4542017339128 21748035394748 25938020033282 2415745123904 -2982530217030 -4994269092292 -370098415293 63411798544
4375624071290 21469313398016 25924714530047 2422379383095 -3010628300513 -5095381305094 -375751149431 69720658025
4208092964813 21185724380857 25911119525272 2429343148951 -3037957173036 -5197008594950 -381435186056 76130305409
4039474736754 20897268010545 25897234970853 2436640493918 -3064368000907 -5298962820708 -387148088508 82643667275
3869828167001 20603954744323 25883060955480 2444275616325 -3089703246730 -5401034973101 -392887172543 89263567399
3699220492546 20305806892468 25868597716998 2452252832572 -3113797011974 -5502994203548 -398649500804 95992690176
3527727774656 20002859718932 25853845654882 2460576567319 -3136475530802 -5604586974025 -404431878688 102833539852
3355435230654 19695162571508 25838805342745 2469251341456 -3157557831215 -5705536364427 -410230851818 109788395556
3182437521309 19382780031567 25823477540794 2478281757681 -3176856578676 -5805541577530 -416042705338 116859262169
3008838984161 19065793071282 25807863208116 2487672483469 -3194179115810 -5904277685094 -421863465203 124047817209
2834753802639 18744300204042 25791963514704 2497428231289 -3209328709548 -6001395661331 -427688901688 131355354029
2660306100377 18418418611431 25775779853083 2507553735896 -3222106013882 -6096522751909 -433514535296 138782721779
2485629950032 18088285227828 25759313849421 2518053728596 -3232310752444 -6189263227342 -439335645231 146330262736
2310869285945 17754057761339 25742567373990 2528932908391 -3239743620122 -6279199568835 -445147280602 153997747800
2136177710326 17415915627632 25725542550828 2540195909982 -3244208396988 -6365894132100 -450944274475 161784311127
1961718183380 17074060771301 25708241766477 2551847268660 -3245514261043 -6448891329860 -456721260881 169688385078
1787662588830 16728718347770 25690667677629 2563891382156 -3243478278598 -6527720366653 -462472694821 177707636833
1614191167754 16380137237650 25672823217551 2576332469652 -3237928042883 -6601898549707 -468192875305 185838908209
1441491815582 16028590364957 25654711601143 2589174528176 -3228704422826 -6670935187059 -473875971367 194078160381
1269759239377 15674374790837 25636336328496 2602421286740 -3215664375188 -6734336068712 -479516050977 202420425305
1099193975295 15317811555555 25617701186808 2616076158642 -3198683764871 -6791608508622 -485107112694 210859765756
930001269221 14959245243636 25598810250559 2630142192470 -3177660130556 -6842266904980 -490643119845 219389245874
762389826991 14599043250204 25579667879837 2644622022420 -3152515326484 -6885838754260 -496118036942 228000914108
596570444287 14237594730887 25560278716724 2659517818635 -3123197966599 -6921871031548 -501525867993 236685800298
432754530076 13875309223094 25540647679695 2674831238347 -3089685595016 -6949936826728 -506860696291 245433928447
271152541190 13512614932965 25520779955972 2690563378658 -3051986507234 -6969642104456 -512116725194 254234346439
111972349297 13149956689774 25500680991849 2706714731857 -3010141150064 -6980632436642 -517288319367 263075173595
-44582435292 12787793577796 25480356480971 2723285144171 -2964223035153 -6982599540920 -522370045907 271943666500
-198314155707 12426596264391 25459812350652 2740273778855 -2914339111234 -6975287448472 -527356714716 280826303030
-349032787170 12066844052043 25439054746286 2757679084497 -2860629553640 -6958498120863 -532243417496 289708883939
-496557571550 11709021690899 25418090013976 2775498769340 -2803266945941 -6932096339108 -537025564702 298576650784
-640718576817 11353615996641 25396924681520 2793729782350 -2742454847007 -6896013699548 -541698919819 307414418390
-781358150975 11001112325879 25375565437940 2812368301628 -2678425756714 -6850251570464 -546259630353 316206719490
-918332241722 10651990967304 25354019111733 2831409730621 -2611438513890 -6794882890093 -550704254970 324937958702
-1051511555727 10306723511239 25332292648095 2850848702435 -2541775179924 -6730052720157 -555029786288 333592572593
-1180782534995 9965769262694 25310393085345 2870679092373 -2469737479604 -6655977507480 -559233668917 342155192296
-1306048132182 9629571763462 25288327530816 2890894038607 -2395642886353 -6572943048178 -563313812424 350610804991
-1427228371731 9298555486944 25266103136490 2911485970757 -2319820451046 -6481301191865 -567268599032 358944910541
-1544260689159 8973122765552 25243727074627 2932446645920 -2242606481516 -6381465365371 -571096885958 367143669722
-1657100046445 8653651004556 25221206513690 2953767191545 -2164340183211 -6273905034097 -574798002436 375194040743
-1765718827102 8340490228681 25198548594796 2975438154408 -2085359370164 -6159139252567 -578371741576 383083901162
-1870106519799 8033960998700 25175760408961 2997449554803 -2005996349661 -6037729482175 -581818347326 390802152795
-1970269204291 7734352725302 25152848975353 3019790944982 -1926574074215 -5910271872425 -585138496910 398338807814
-2066228857574 7441922396961 25129821220767 3042451470808 -1847402641312 -5777389211566 -588333279201 405685054833
-2158022501593 7156893727966 25106683960482 3065419935564 -1768776205794 -5639722753223 -591404169558 412833304443
-2245701216341 6879456722468 25083443880660 3088684864860 -1690970352602 -5497924118075 -594353001703 419777214261
-2329329043797 6609767640915 25060107522391 3112234571615 -1614239959802 -5352647454663 -597181937261 426511694151
-2408981808833 6347949346778 25036681267459 3136057220149 -1538817564456 -5204542022346 -599893433582 433032892791
-2484745883079 6094092004308 25013171325894 3160140888510 -1464912227540 -5054245333936 -602490210461 439338167164
-2556716916805 5848254092387 24989583725311 3184473628248 -1392708879612 -4902376967054 -604975216356 445426036919
-2624998562302 5610463695364 24965924302030 3209043520981 -1322368116625 -4749533123670 -607351594655 451296125752
-2689701210151 5380720029164 24942198693940 3233838731200 -1254026405560 -4596281987867 -609622650502 456949092097
-2750940757318 5158995159760 24918412335053 3258847554883 -1187796652409 -4443159904066 -611791818623 462386551479
-2808837423242 4945235871299 24894570451652 3284058463634 -1123769080592 -4290668372747 -613862632534 467610992811
-2863514627313 4739365642437 24870678059955 3309460144135 -1062012365771 -4139271838762 -615838695447 472625690821
-2915097938221 4541286691768 24846739965176 3335041532843 -1002574973127 -3989396229297 -617723653120 477434616639
-2963714102986 4350882056200 24822760761871 3360791845946 -945486645056 -3841428184351 -619521168826 482042348340
-3009490160851 4168017669739 24798744835443 3386700604658 -890759990546 -3695714912448 -621234900561 486453983043
-3052552644895 3992544414044 24774696364689 3412757656037 -838392131934 -3552564597765 -622868480555 490675051878
-3093026872172 3824300116188 24750619325249 3438953189538 -788366369793 -3412247281728 -624425497089 494711438925
-3131036321355 3663111473168 24726517493855 3465277749563 -740653832258 -3274996141814 -625909478600 498569304955
-3166702095420 3508795886698 24702394453245 3491722244314 -695215080628 -3141009092422 -627323879987 502255016595
-3200142465695 3361163195583 24678253597635 3518277951260 -652001648610 -3010450636637 -628672071035 505775081329
-3231472492676 3220017296446 24654098138646 3544936519549 -610957497726 -2883453903037 -629957326830 509136088554
-3260803718361 3085157646767 24629931111585 3571689969699 -572020376177 -2760122808012 -631182820031 512344656769
-3288243924419 2956380646923 24605755381989 3598530690887 -535123072688 -2640534290826 -632351614848 515407386815
-3313896950257 2833480900353 24581573652355 3625451436157 -500194560583 -2524740575714 -633466662579 518330821016
-3337862564992 2716252353014 24557388468981 3652445315849 -467161030465 -2412771422215 -634530798543 521121407938
-3360236387404 2604489314925 24533202228848 3679505789530 -435946812463 -2304636331613 -635546740263 523785472463
-3381109848103 2497987367977 24509017186502 3706626656691 -406475191097 -2200326683603 -636517086745 526329190799
-3400570188435 2396544165200 24484835460864 3733802046450 -378669117383 -2099817782993 -637444318715 528758570050
-3418700490941 2299960127437 24460659041951 3761026406475 -352451823999 -2003070801349 -638330799677 531079431910
-3435579736585 2208039043915 24436489797460 3788294491343 -327747350119 -1910034602989 -639178777669 533297400110
-3451282884313 2120588583483 24412329479180 3815601350476 -304480983032 -1820647448607 -639990387600 535417891177
-3465880968959 2037420723479 24388179729231 3842942315842 -282579623870 -1734838573063 -640767654064 537446108146
-3479441213849 1958352103136 24364042086089 3870312989527 -261972084818 -1652529636627 -641512494541 539387036842
-3492027154923 1883204308366 24339917990393 3897709231311 -242589325011 -1573636051136 -642226722896 541245444386
-3503698773486 1811804094510 24315808790533 3925127146337 -224364632062 -1498068184305 -642912053097 543025879614
-3514512635128 1743983553410 24291715747992 3952563072955 -207233755811 -1425732446763 -643570103104 544732675100
-3524522032639 1679580230804 24267640042460 3980013570806 -191135000440 -1356532267364 -644202398847 546369950540
-3533777131061 1618437199691 24243582776707 4007475409214 -176009280657 -1290368963054 -644810378266 547941617228
-3542325113302 1560403094933 24219544981217 4034945555911 -161800147153 -1227142509971 -645395395361 549451383439
-3550210324993 1505332113987 24195527618591 4062421166138 -148453786074 -1166752222730 -645958724215 550902760508
-3557474417479 1453083988244 24171531587720 4089899572152 -135918996737 -1109097348870 -646501562970 552299069449
-3564156488046 1403523929078 24147557727736 4117378273144 -124147151403 -1054077585405 -647025037720 553643447976
-3570293216666 1356522552347 24123606821741 4144854925582 -113092140459 -1001593524222 -647530206313 554938857782
-3575918998690 1311955784723 24099679600333 4172327334002 -102710305946 -951547032835 -648018062039 556188091994
-3581066073055 1269704754873 24075776744925 4199793442212 -92960366030 -903841576678 -648489537195 557393782689
-3585764645690 1229655672229 24051898890877 4227251324942 -83803332629 -858382488796 -648945506523 558558408420
-3590043007906 1191699695766 24028046630431 4254699179911 -75202424118 -815077192391 -649386790503 559684301660
-3593927649626 1155732794928 24004220515484 4282135320313 -67122974754 -773835381342 -649814158512 560773656146
-3597443367405 1121655604617 23980421060182 4309558167702 -59532342190 -734569163373 -650228331837 561828534051
-3600613367230 1089373275889 23956648743357 4336966245271 -52399814259 -697193170241 -650629986544 562850872969
-3603459362143 1058795323833 23932904010818 4364358171515 -45696515964 -661624638867 -651019756206 563842492679
-3606001664778 1029835473876 23909187277488 4391732654245 -39395317493 -627783467039 -651398234496 564805101679
-3608259274914 1002411507625 23885498929419 4419088484958 -33470743882 -595592246962 -651765977633 565740303460
-3610249962196 976445109164 23861839325667 4446424533544 -27898886831 -564976279593 -652123506706 566649602527
-3611990344184 951861712615 23838208800054 4473739743297 -22657319085 -535863572444 -652471309862 567534410156
-3613495959889 928590351629 23814607662815 4501033126241 -17725011673 -508184823213 -652809844371 568396049881
-3614781338987 906563511366 23791036202139 4528303758735 -13082254215 -481873391411 -653139538576 569235762719
-3615860066899 885716983447 23767494685609 4555550777351 -8710578467 -456865259841 -653460793722 570054712134
-3616744845930 865989724226 23743983361546 4582773375009 -4592685174 -433098987657 -653773985683 570853988739
-3617447552649 847323716712 23720502460273 4609970797354 -712374291 -410515656464 -654079466578 571634614755
-3617979291708 829663836360 23697052195287 4637142339363 2945521432 -389058810798 -654377566295 572397548223
-3618350446291 812957720922 23673632764359 4664287342166 6395199527 -368674394124 -654668593915 573143686975
-3618570725363 797155644466 23650244350560 4691405190068 9649947600 -349310681384 -654952839053 573873872396
-3618649207916 782210395672 23626887123223 4718495307768 12722199919 -330918208957 -655230573112 574588892949
-3618594384362 768077160426 23603561238834 4745557157750 15623590881 -313449702826 -655502050456 575289487508
-3618414195263 754713408749 23580266841871 4772590237847 18365005462 -296860005594 -655767509514 575976348486
-3618116067534 742078786031 23557004065587 4799594078961 20956626770 -281106002930 -656027173810 576650124777
-3617706948292 730135008541 23533773032736 4826568242931 23407980810 -266146549940 -656281252924 577311424519
-3617193336478 718845763159 23510573856257 4853512320538 25727978583 -251942397872 -656529943399 577960817685
-3616581312403 708176611253 23487406639909 4880425929645 27924955651 -238456121519 -656773429580 578598838522
-3615876565345 698094896622 23464271478867 4907308713453 30006709278 -225652047603 -657011884409 579225987827
-3615084419313 688569657405 23441168460275 4934160338873 31980533285 -213496184395 -657245470157 579842735090
-3614209857109 679571541856 23418097663764 4960980495004 33853250724 -201956152771 -657474339118 580449520494
-3613257542788 671072727868 23395059161939 4987768891714 35631244506 -191001118872 -657698634250 581046756797
-3612231842621 663046846146 23372053020829 5014525258304 37320486076 -180601728485 -657918489781 581634831086
-3611136844665 655468906888 23349079300310 5041249342275 38926562271 -170730043255 -658134031770 582214106422
-3609976377025 648315229872 23326138054502 5067940908156 40454700444 -161359478811 -658345378635 582784923384
-3608754024894 641563377823 23303229332131 5094599736431 41909791972 -152464744835 -658552641641 583347601506
-3607473146463 635192092928 23280353176884 5121225622513 43296414243 -144021787131 -658755925363 583902440627
-3606136887760 629181236391 23257509627721 5147818375806 44618851201 -136007731702 -658955328112 584449722151
-3604748196503 623511730900 23234698719182 5174377818812 45881112562 -128400830836 -659150942341 584989710231
-3603309835023 618165505888 23211920481668 5200903786306 47086951763 -121180411196 -659342855013 585522652864
-3601824392330 613125445473 23189174941700 5227396124560 48239882732 -114326823901 -659531147957 586048782929
-3600294295372 608375338960 23166462122169 5253854690620 49343195559 -107821396561 -659715898190 586568319153
-3598721819538 603899833803 23143782042567 5280279351630 50399971130 -101646387239 -659897178228 587081467005
-3597109098471 599684390901 23121134719197 5306669984194 51413094794 -95784940304 -660075056366 587588419548
-3595458133216 595715242144 23098520165377 5333026473792 52385269125 -90221044121 -660249596950 588089358224
-3593770800774 591979350092 23075938391629 5359348714217 53319025846 -84939490542 -660420860625 588584453590
-3592048862073 588464369688 23053389405855 5385636607066 54216736951 -79925836145 -660588904565 589073866011
-3590293969422 585158611928 23030873213500 5411890061247 55080625104 -75166365160 -660753782695 589557746301
-3588507673465 582051009374 23008389817707 5438108992531 55912773337 -70648054039 -660915545895 590036236331
-3586691429680 579131083432 22985939219464 5464293323127 56715134110 -66358537620 -661074242187 590509469586
-3584846604440 576388913317 22963521417733 5490442981282 57489537773 -62286076806 -661229916915 590977571698
-3582974480687 573815106610 22941136409584 5516557900911 58237700458 -58419527737 -661382612915 591440660937
-3581076263222 571400771336 22918784190308 5542638021251 58961231462 -54748312367 -661532370665 591898848672
-3579153083655 569137489497 22896464753530 5568683286532 59661640129 -51262390426 -661679228435 592352239803
-3577206005021 567017291967 22874178091314 5594693645671 60340342282 -47952232675 -661823222422 592800933165
-3575236026109 565032634702 22851924194258 5620669051990 60998666229 -44808795439 -661964386877 593245021903
-3573244085492 563176376190 22829703051589 5646609462946 61637858378 -41823496338 -662102754226 593684593830
-3571231065305 561441756080 22807514651244 5672514839881 62259088467 -38988191180 -662238355181 594119731754
-3569197794774 559822374925 22785358979953 5698385147785 62863454469 -36295151962 -662371218845 594550513787
-3567145053514 558312174998 22763236023316 5724220355079 63451987157 -33737045935 -662501372810 594977013637
-3565073574618 556905422104 22741145765869 5750020433403 64025654380 -31306915681 -662628843248 595399300880
-3562984047544 555596688362 22719088191153 5775785357431 64585365054 -28998160159 -662753654996 595817441209
-3560877120813 554380835886 22697063281776 5801515104681 65131972892 -26804516683 -662875831641 596231496677
-3558753404537 553253001329 22675071019473 5827209655349 65666279893 -24720043778 -662995395590 596641525916
-3556613472787 552208581246 22653111385155 5852868992150 66189039595 -22739104883 -663112368144 597047584345
-3554457865802 551243218231 22631184358966 5878493100166 66700960128 -20856352865 -663226769561 597449724370
-3552287092064 550352787786 22609289920329 5904081966706 67202707058 -19066715290 -663338619124 597847995562
-3550101630238 549533385891 22587428047992 5929635581177 67694906051 -17365380434 -663447935192 598242444831
-3547901930985 548781317228 22565598720068 5955153934954 68178145366 -15747783989 -663554735258 598633116582
-3545688418671 548093084035 22543801914078 5980637021271 68652978179 -14209596435 -663659036003 599020052875
-3543461492952 547465375551 22522037606987 6006084835108 69119924769 -12746711041 -663760853337 599403293556
-3541221530273 546895058023 22500305775239 6031497373089 69579474550 -11355232473 -663860202450 599782876395
-3538968885269 546379165244 22478606394790 6056874633384 70032087982 -10031465973 -663957097852 600158837208
-3536703892069 545914889596 22456939441142 6082216615624 70478198356 -8771907081 -664051553412 600531209975
-3534426865533 545499573571 22435304889367 6107523320812 70918213464 -7573231881 -664143582397 600900026946
-3532138102400 545130701743 22413702714137 6132794751241 71352517162 -6432287738 -664233197503 601265318747
-3529837882371 544805893172 22392132889754 6158030910427 71781470837 -5346084505 -664320410893 601627114474
-3527526469121 544522894205 22370595390165 6183231803030 72205414774 -4311786174 -664405234225 601985441781
-3525204111253 544279571676 22349090188995 6208397434792 72624669443 -3326702955 -664487678679 602340326972
-3522871043186 544073906451 22327617259561 6233527812475 73039536701 -2388283754 -664567754988 602691795070
-3520527485993 543903987336 22306176574896 6258622943800 73450300919 -1494109040 -664645473461 603039869900
-3518173648189 543768005300 22284768107767 6283682837395 73857230037 -641884069 -664720844008 603384574154
-3515809726466 543664248005 22263391830692 6308707502741 74260576552 170567542 -664793876160 603725929462
-3513435906388 543591094643 22242047715959 6333696950123 74660578448 945309911 -664864579095 604063956445
-3511052363037 543547011032 22220735735640 6358651190586 75057460062 1684300678 -664932961653 604398674783
-3508659261627 543530544985 22199455861608 6383570235888 75451432903 2389396499 -664999032358 604730103261
-3506256758075 543540321923 22178208065548 6408454098464 75842696409 3062358245 -665062799434 605058259828
-3503844999545 543575040728 22156992318974 6433302791387 76231438673 3704855954 -665124270821 605383161638
-3501424124947 543633469810 22135808593237 6458116328327 76617837106 4318473512 -665183454192 605704825100
-3498994265417 543714443391 22114656859541 6482894723523 77002059072 4904713098 -665240356967 606023265917
-3496555544765 543816857986 22093537088953 6507637991748 77384262481 5464999409 -665294986328 606338499130
-3494108079895 543939669074 22072449252412 6532346148278 77764596341 6000683657 -665347349229 606650539153
-3491651981197 544081887941 22051393320739 6557019208867 78143201280 6513047362 -665397452410 606959399809
-3489187352924 544242578706 22030369264648 6581657189718 78520210035 7003305956 -665445302409 607265094362
-3486714293540 544420855489 22009377054755 6606260107455 78895747914 7472612198 -665490905573 607567635553
-3484232896048 544615879744 21988416661583 6630827979105 79269933223 7922059405 -665534268068 607867035621
-3481743248300 544826857729 21967488055574 6655360822073 79642877674 8352684532 -665575395885 608163306341
-3479245433291 545053038114 21946591207091 6679858654117 80014686765 8765471082 -665614294856 608456459043
-3476739529430 545293709715 21925726086432 6704321493336 80385460136 9161351865 -665650970655 608746504638
-3474225610800 545548199351 21904892663830 6728749358144 80755291907 9541211623 -665685428813 609033453642
-3471703747403 545815869815 21884090909463 6753142267255 81124270993 9905889512 -665717674720 609317316199
-3469174005385 546096117954 21863320793459 6777500239666 81492481400 10256181460 -665747713637 609598102099
-3466636447256 546388372853 21842582285901 6801823294643 81860002506 10592842398 -665775550697 609875820800
-3464091132092 546692094114 21821875356833 6826111451703 82226909319 10916588385 -665801190917 610150481445
-3461538115725 547006770229 21801199976262 6850364730600 82593272730 11228098612 -665824639201 610422092877
-3458977450926 547331917039 21780556114168 6874583151316 82959159739 11528017311 -665845900345 610690663660
-3456409187573 547667076278 21759943740504 6898766734042 83324633679 11816955560 -665864979046 610956202092
-3453833372814 548011814191 21739362825200 6922915499173 83689754416 12095493000 -665881879903 611218716216
-3451250051218 548365720228 21718813338172 6947029467291 84054578545 12364179455 -665896607423 611478213841
-3448659264913 548728405809 21698295249318 6971108659157 84419159573 12623536477 -665909166028 611734702548
-3446061053730 549099503155 21677808528529 6995153095700 84783548087 12874058806 -665919560055 611988189705
-3443455455320 549478664179 21657353145686 7019162798010 85147791921 13116215755 -665927793763 612238682481
-3440842505283 549865559438 21636929070667 7043137787326 85511936300 13350452525 -665933871338 612486187852
-3438222237272 550259877141 21616536273350 7067078085028 85876023989 13577191449 -665937796890 612730712612
-3435594683108 550661322213 21596174723612 7090983712632 86240095427 13796833176 -665939574465 612972263387
-3432959872876 551069615402 21575844391336 7114854691779 86604188850 14009757789 -665939208044 613210846639
-3430317835024 551484492440 21555545246412 7138691044228 86968340415 14216325867 -665936701544 613446468679
-3387080353308 558849506177 21234975894337 7515381578393 92825636865 16889354680 -665608543872 616818361044
-3342067016275 567206846496 20922260370202 7883305900134 98791838060 18903861016 -664747587171 619454948830
-3295309315224 576270336463 20617278239120 8242559072192 104904106173 20683909226 -663366219319 621373857362
-3246821791649 585929552676 20319911762618 8593237142655 111173748348 22415159453 -661475743566 622590852445
-3196613859471 596148513831 20030046110873 8935436297117 117599804391 24180404434 -659086801389 623120910786
-3144695165221 606923036305 19747569382212 9269252524373 124174932702 26017798009 -656209588221 622978701562
-3091078130558 618262645886 19472372533459 9594781507039 130888070999 27945961969 -652853978392 622178809571
-3035779210948 630182824206 19204349266968 9912118610916 137725702040 29974853393 -649029608831 620735839779
-2978819538860 642701630892 18943395895474 10221358915971 144672499952 32110483752 -644745943344 618664464630
-2920225252172 655838190071 18689411194892 10522597262227 151711696997 34356969672 -640012327301 615979442072
-2860027647109 669611975908 18442296250217 10815928297775 158825324260 36717418599 -634838037229 612695617629
-2798263222058 684042442031 18201954297311 11101446522707 165994397341 39194302224 -629232327354 608827917132
-2734973644798 699148798911 17968290562269 11379246326057 173199080548 41789602953 -623204473940 604391333704
-2670205659683 714949854252 17741212099518 11649422014486 180418845354 44504859114 -616763817714 599400911077
-2604010943721 731463879392 17520627629543 11912067832419 187632630297 47341164898 -609919804351 593871724623
-2536445916852 748708485721 17306447377051 12167277973837 194819005134 50299150417 -602682022846 587818861110
-2467571510155 766700504406 17098582910318 12415146586271 201956339826 53378953727 -595060241494 581257397964
-2397452895030 785455866955 16896946982494 12655767767754 209022977689 56580190664 -587064441176 574202382733
-2326159176303 804989486157 16701453375639 12889235557606 215997411362 59901925655 -578704845595 566668813301
-2253763052287 825315137894 16512016748275 13115643922002 222858459858 63342645452 -569991948109 558671619335
-2180340445055 846445344880 16328552487297 13335086735318 229585444708 66900237167 -560936534804 550225645364
-2105970104447 868391263671 16150976565074 13547657758235 236158363117 70571971731 -551549703475 541345635757
-2030733189615 891162576468 15979205402577 13753450613537 242558055965 74354493724 -541842878167 532046221828
-1954712832119 914767389379 15813155739424 13952558760513 248766368526 78243818416 -531827819006 522341911124
-1877993684846 939212138835 15652744511643 14145075468738 254766301788 82235336727 -521516627054 512247078925
-1800661461144 964501507912 15497888738019 14331093791942 260542152384 86323828696 -510921743990 501775961835
-1722802468708 990638354229 15348505415785 14510706542554 266079639227 90503485880 -500055946477 490942653286
-1644503142817 1017623651078 15204511426420 14684006267345 271366015150 94767942941 -488932335126 479761100689
-1565849583498 1045456443269 15065823452207 14851085224512 276390161997 99110318462 -477564318081 468245103909
-1486927101174 1074133819039 14932357904178 15012035362365 281142667878 103523264838 -465965589283 456408314676
-1407819775202 1103650899151 14804030861923 15166948299673 285615885523 107999026837 -454150101590 444264236554
-1328610029563 1134000844066 14680758025679 15315915307609 289803970962 112529508203 -442132035018 431826225022
-1249378229699 1165174879775 14562454680966 15459027293097 293702902061 117106345437 -429925760424 419107487284
-1170202304220 1197162342561 14449035675922 15596374783308 297310476767 121720987679 -417545799076 406121081416
-1091157394848 1229950742646 14340415411355 15728047910962 300626291223 126364781398 -405006778612 392879914511
-1012315537559 1263525846278 14236507843367 15854136400035 303651698281 131029058440 -392323385959 379396739543
-933745377450 1297871775521 14137226498287 15974729551460 306389747252 135705225857 -379510317858 365684150735
-855511919361 1332971124600 14042484499483 16089916228387 308845106063 140384855814 -366582229676 351754577292
-777676315791 1368805091383 13952194605497 16199784840586 311023967291 145059773895 -353553683227 337620275456
-700295693086 1405353622238 13866269258823 16304423327619 312933939813 149722144065 -340439094331 323293318890
-623423016351 1442595568278 13784620644492 16403919140432 314583928060 154364548683 -327252680857 308785587521
-547106993000 1480508850775 13707160757569 16498359221121 315984001043 158980062023 -314008411966 294108755013
-471392014310 1519070633375 13633801478544 16587829980658 317145253453 163562315959 -300719959234 279274275110
-396318133841 1558257498643 13564454655523 16672417274478 318079661246 168105556663 -287400650306 264293367170
-321921081139 1598045626449 13499032192110 16752206375888 318799934121 172604691405 -274063425653 249177001199
-248232308664 1638410971695 13437446139788 16827281947371 319319367290 177055324817 -260720798927 233935882778
-175279069559 1679329439020 13379608793632 16897728009905 319651694830 181453784247 -247384821347 218580438230
-103084523521 1720777052209 13325432790189 16963627910520 319810946777 185797134121 -234067050440 203120800419
-31667867816 1762730116260 13274831206381 17025064288364 319811311921 190083179498 -220778523380 187566795509
38955509716 1805165370280 13227717658333 17082119039607 319667008042 194310459257 -207529735056 171927931023
108773858927 1848060129647 13184006399108 17134873281557 319392161049 198478229576 -194330620948 156213385472
177778880203 1891392416162 13143612414392 17183407316378 319000694226 202586438568 -181190544752 140431999784
245965525161 1935141075215 13106451515258 17227800594831 318506228464 206635693088 -168118290657 124592270733
313331788401 1979285879298 13072440427258 17268131680441 317921994105 210627218823 -155122060086 108702346469
379878493377 2023807617482 13041496875159 17304478214502 317260754698 214562814887 -142209472654 92770024241
445609075274 2068688170776 13013539662785 17336916882303 316534742725 218444804113 -129387571057 76802750330
510529363556 2113910573531 12988488747494 17365523380918 315755607101 222275980285 -116662829536 60807622147
574647366594 2159459061301 12966265308959 17390372388881 314934372038 226059553462 -104041165583 44791392447
637973060545 2205319105772 12946791811993 17411537538015 314081406673 229799094496 -91527954489 28760475524
700518184341 2251477437540 12929992063280 17429091387649 313206404709 233498479728 -79128046346 12720955265
762296042393 2297922057673 12915791261940 17443105401378 312318373217 237161836761 -66845785141 -3321405116
823321316331 2344642239076 12904116043953 17453649926514 311425629645 240793492036 -54685029537 -19361151831
883609886833 2391628518767 12894894520530 17460794176292 310535806045 244397920843 -42649175010 -35393127969
943178666338 2438872682213 12888056310588 17464606214854 309655859497 247979700236 -30741176996 -51412459804
1002045443237 2486367740890 12883532567538 17465152945020 308792087726 251543465202 -18963574733 -67414542191
1060228737894 2534107904218 12881256000642 17462500098761 307950148917 255093868298 -7318515535 -83395023193
1117747670682 2582088547015 12881160891229 17456712230293 307135084788 258635542862 4192220760 -99349788132
1174621842070 2630306173555 12883183104092 17447852711676 306351346036 262173069794 15567197375 -115274943215
1230871224649 2678758379282 12887260094414 17435983730732 305602819314 265710947809 26805296406 -131166798853
1286516066895 2727443811147 12893330910577 17421166291129 304892855008 269253566985 37905694994 -147021852814
1341576808382 2776362127512 12901336193232 17403460214407 304224295099 272805185361 48867841984 -162836773283
1396074006110 2825513958466 12911218170998 17382924143728 303599500512 276369908286 59691435167 -178608381912
1450028271577 2874900867368 12922920653170 17359615549106 303020377396 279951670173 70376399148 -194333636904
1503460218217 2924525314367 12936389019825 17333590733857 302488401840 283554218263 80922863894 -210009616161
1556390418854 2974390622610 12951570209680 17304904842010 302004642587 287181098006 91331143959 -225633500501
1608839372838 3024500947827 12968412706093 17273611866371 301569781359 290835639604 101601718388 -241202556917
1660827482594 3074861251953 12986866521571 17239764656957 301184130424 294520945268 111735211249 -256714121854
1712375039400 3125477281470 13006883181140 17203414929469 300847647076 298239876715 121732372769 -272165584427
1763502218291 3176355551153 13028415704961 17164613273468 300559944710 301995042405 131594060980 -287554369502
1814229082121 3227503333975 13051418590550 17123409159892 300320300158 305788784017 141321223799 -302877920539
1864575594956 3278928657976 13075847794978 17079850947505 300127656990 309623161608 150914881449 -318133682055
1914561645148 3330640311031 13101660717440 17033985887862 299980624392 313499936914 160376109081 -333319081558
1964207078644 3382647854590 13128816182607 16985860128285 299877471271 317420554171 169706019486 -348431510779
2013531743350 3434961647649 13157274425174 16935518712322 299816115142 321386117825 178905745719 -363468305976
2062555545654 3487592882466 13186997076100 16883005577054 299794105313 325397366418 187976423483 -378426727092
2111298520590 3540553633846 13217947151031 16828363546545 299808599800 329454641905 196919173075 -393303935473
2159780917550 3593856924235 13250089041517 16771634320583 299856335316 333557853527 205735080677 -408096969844
2208023303994 3647516807311 13283388509662 16712858457747 299933589577 337706435337 214425178756 -422802720196
2256046690279 3701548473458 13317812687003 16652075351613 300036135040 341899296285 222990425313 -437417899158
2303872679499 3755968381213 13353330078509 16589323198704 300159183014 346134761733 231431681674 -451939010424
2351523647274 3810794419830 13389910572785 16524638956508 300297316998 350410505008 239749688502 -466362313697
2399022957641 3866046109259 13427525459763 16458058289501 300444413802 354723467564 247945039650 -480683785561
2446395222771 3921744845463 13466147457451 16389615500706 300593550910 359069765990 256018153447 -494899075628
2493666616210 3977914200883 13505750749630 16319343445724 300736898221 363444584033 263969240947 -509003457185
2540865251797 4034580292367 13546311036825 16247273425492 300865592100 367842047449 271798270625 -522991771497
2588021643578 4091772232016 13587805603418 16173435053142 300969589374 372255079326 279504928939 -536858364794
2635169266022 4149522680383 13630213404444 16097856089200 301037498591 376675233235 287088576120 -550597016862
2682345238999 4207868526589 13673515176483 16020562237995 301056385581 381092501305 294548196466 -564200860009
2729591168553 4266851726527 13717693578153 15941576896305 301011549978 385495094040 301882342370 -577662287048
2776954183072 4326520338775 13762733367124 15860920843018 300886269092 389869188542 309089071227 -590972846790
2824488215543 4386929808948 13808621622366 15778611855628 300661505153 394198641508 316165874286 -604123125350
2872255597104 4448144567568 13855348022675 15694664235613 300315571717 398464663424 323109596484 -617102611463
2920329046233 4510240025496 13902905195536 15609088219824 299823754763 402645450314 329916346238 -629899543779
2968794163223 4573305075959 13951289154295 15521889248621 299157883893 406715769737 336581394155 -642500738013
3017752573408 4637445245485 14000499846767 15433067053105 298285849040 410646498199 343099059654 -654891391649
3067325908094 4702786680667 14050541845206 15342614512685 297171058156 414404108164 349462584578 -667054863791
3117660873859 4769481218014 14101425216584 15250516219429 295771831757 417950104168 355663993023 -678972427673
3168935745551 4837712866448 14153166624270 15156746665798 294040730525 421240409820 361693936919 -690622993284
3221368735477 4907706145423 14205790728576 15061267945361 291923812831 424224710377 367541527287 -701982797499
3275228855582 4979736879757 14259331976115 14964026819118 289359819505 426845759690 373194151727 -713025059102
3330850122574 5054146275211 14313836898909 14864950948694 286279283277 429038665758 378637279579 -723719595913
3388650291759 5131359417634 14369367087666 14763944025426 282603559321 430730176029 383854257308 -734032400883
3449155796275 5211909800905 14426003065361 14660879421247 278243770112 431837992237 388826098267 -743925173143
3513035298799 5296472170709 14483849376256 14555591837629 273099649983 432270155083 393531272920 -753354798026
3581145369529 5385906994221 14543041336084 14447866207736 267058258777 431924551190 397945508071 -762272766220
3654593516263 5481321431108 14603754084447 14337422773547 259992503030 430688608300 402041606605 -770624514521
3734826500537 5584154127491 14666214878695 14223896745653 251759345568 428439258564 405789302629 -778348656261
3823756264593 5696295067628 14730720034923 14106810140781 242197479645 425043262505 409155170519 -785376042436
3923943108121 5820258139389 14797658670107 13985532071314 231124053949 420357994914 412102609701 -791628544184
4038868307359 5959434907159 14867546635688 13859221546733 218329689404 414232794070 414591928872 -797017352298
4173350640205 6118476952497 14941076142699 13726743003318 203570389619 406510959446 416580551200 -801440407511
4334202272911 6303888132403 15019190312388 13586537840313 186553733448 397032436150 418023350098 -804778216280
4345335213768 6316545009512 15024252098115 13577472863280 185407408104 396378034526 418094333463 -804947670783
4356611109690 6329342577311 15029337111514 13568368842307 184250773518 395716105398 418162988951 -805112295537
4368032935341 6342283618007 15034445738084 13559225131275 183083727053 395046609977 418229304765 -805272050909
4379603740924 6355370981583 15039578371899 13550041069223 181906164251 394369509536 418293269085 -805426896677
4391326654497 6368607587792 15044735415844 13540815979935 180717978777 393684765414 418354870064 -805576792016
4403204884380 6381996428209 15049917281848 13531549171502 179519062351 392992339019 418414095835 -805721695480
4415241721648 6395540568361 15055124391138 13522239935876 178309304690 392292191830 418470934507 -805861564980
4427440542713 6409243149934 15060357174496 13512887548410 177088593434 391584285404 418525374163 -805996357763
4439804812002 6423107393051 15065616072516 13503491267376 175856814083 390868581376 418577402867 -806126030395
4452338084739 6437136598635 15070901535888 13494050333470 174613849917 390145041464 418627008660 -806250538737
4465044009824 6451334150853 15076214025672 13484563969295 173359581924 389413627471 418674179558 -806369837920
4477926332826 6465703519652 15081554013596 13475031378837 172093888719 388674301291 418718903558 -806483882325
4490988899082 6480248263383 15086921982358 13465451746905 170816646462 387927024906 418761168635 -806592625555
4504235656925 6494972031517 15092318425935 13455824238566 169527728770 387171760397 418800962739 -806696020412
4517670661023 6509878567465 15097743849913 13446147998553 168227006631 386408469941 418838273802 -806794018866
4531298075850 6524971711499 15103198771816 13436422150648 166914348305 385637115813 418873089730 -806886572029
4545122179300 6540255403779 15108683721458 13426645797052 165589619231 384857660396 418905398412 -806973630125
4559147366424 6555733687492 15114199241298 13416818017722 164252681921 384070066175 418935187711 -807055142460
4573378153330 6571410712106 15119745886815 13406937869686 162903395855 383274295743 418962445469 -807131057388
4587819181225 6587290736752 15125324226890 13397004386339 161541617371 382470311806 418987159507 -807201322276
4602475220618 6603378133723 15130934844208 13387016576705 160167199549 381658077178 419009317620 -807265883473
4617351175697 6619677392111 15136578335670 13376973424668 158779992086 380837554792 419028907582 -807324686267
4632452088870 6636193121584 15142255312819 13366873888186 157379841174 380008707693 419045917145 -807377674853
4647783145500 6652930056295 15147966402290 13356716898466 155966589368 379171499043 419060334033 -807424792287
4663349678818 6669893058959 15153712246262 13346501359104 154540075444 378325892126 419072145947 -807465980445
4679157175045 6687087125067 15159493502946 13336226145201 153100134257 377471850342 419081340563 -807501179979
4695211278724 6704517387282 15165310847068 13325890102438 151646596594 376609337211 419087905530 -807530330272
4711517798263 6722189119990 15171164970394 13315492046118 150179289008 375738316376 419091828468 -807553369386
4728082711712 6740107744039 15177056582256 13305030760162 148698033663 374858751597 419093096970 -807570234014
4744912172780 6758278831662 15182986410109 13294504996080 147202648156 373970606758 419091698600 -807580859425
4762012517104 6776708111595 15188955200103 13283913471883 145692945337 373073845858 419087620889 -807585179407
4779390268779 6795401474393 15194963717683 13273254870964 144168733124 372168433017 419080851335 -807583126210
4797052147165 6814364977970 15201012748206 13262527840930 142629814302 371254332472 419071377402 -807574630485
4815005073984 6833604853350 15207103097587 13251730992379 141075986320 370331508573 419059186520 -807559621217
4833256180717 6853127510657 15213235592968 13240862897642 139507041075 369399925784 419044266076 -807538025657
4851812816329 6872939545351 15219411083412 13229922089452 137922764682 368459548678 419026603420 -807509769255
4870682555315 6893047744709 15225630440629 13218907059577 136322937241 367510341931 419006185857 -807474775580
4889873206104 6913459094581 15231894559727 13207816257382 134707332588 366552270323 418983000647 -807432966246
4909392819831 6934180786425 15238204359995 13196648088340 133075718036 365585298728 418957035000 -807384260826
4929249699493 6955220224628 15244560785719 13185400912466 131427854100 364609392113 418928276075 -807328576769
4949452409506 6976585034142 15250964807028 13174073042699 129763494213 363624515524 418896710973 -807265829306
4970009785701 6998283068428 15257417420775 13162662743206 128082384428 362630634088 418862326739 -807195931357
4990930945752 7020322417752 15263919651461 13151168227608 126384263101 361627712996 418825110352 -807118793430
5012225300084 7042711417820 15270472552189 13139587657140 124668860564 360615717499 418785048724 -807034323515
5033902563274 7065458658785 15277077205662 13127919138716 122935898777 359594612895 418742128692 -806942426972
5055972765968 7088572994647 15283734725224 13116160722923 121185090967 358564364517 418696337018 -806843006417
5078446267349 7112063553051 15290446255943 13104310401909 119416141245 357524937721 418647660377 -806735961599
5101333768174 7135939745517 15297212975743 13092366107190 117628744209 356476297871 418596085355 -806621189269
5124646324428 7160211278108 15304036096581 13080325707347 115822584517 355418410323 418541598443 -806498583043
5148395361598 7184888162577 15310916865678 13068187005628 113997336453 354351240406 418484186025 -806368033264
5172592689633 7209980727999 15317856566804 13055947737430 112152663457 353274753405 418423834377 -806229426846
5197250518601 7235499632918 15324856521619 13043605567671 110288217640 352188914537 418360529653 -806082647119
5222381475092 7261455878044 15331918091072 13031158088037 108403639267 351093688928 418294257878 -805927573658
5247998619404 7287860819509 15339042676863 13018602814102 106498556218 349989041589 418225004941 -805764082112
5274115463557 7314726182729 15346231722975 13005937182311 104572583423 348874937385 418152756581 -805592044013
5300745990174 7342064076890 15353486717266 12993158546819 102625322256 347751341006 418077498377 -805411326584
5327904672278 7369887010095 15360809193142 12980264176181 100656359913 346618216932 417999215737 -805221792529
5355606494066 7398207905208 15368200731306 12967251249884 98665268742 345475529397 417917893886 -805023299821
5383866972689 7427040116422 15375662961580 12954116854707 96651605545 344323242346 417833517850 -804815701466
5412702181122 7456397446598 15383197564823 12940857980912 94614910845 343161319396 417746072440 -804598845265
5442128772160 7486294165410 15390806274931 12927471518236 92554708102 341989723780 417655542243 -804372573558
5472164003620 7516745028337 15398490880932 12913954251706 90470502900 340808418303 417561911596 -804136722950
5502825764805 7547765296549 15406253229183 12900302857222 88361782079 339617365278 417465164575 -803891124034
5534132604305 7579370757732 15414095225673 12886513896946 86228012822 338416526468 417365284971 -803635601084
5566103759214 7611577747899 15422018838433 12872583814439 84068641698 337205863014 417262256272 -803369971740
5598759185831 7644403174246 15430026100065 12858508929568 81883093638 335985335366 417156061637 -803094046674
5632119591941 7677864539098 15438119110394 12844285433151 79670770866 334754903196 417046683876 -802807629235
5666206470764 7711979965008 15446300039253 12829909381331 77431051764 333514525315 416934105420 -802510515075
5701042136653 7746768221073 15454571129399 12815376689660 75163289671 332264159575 416818308295 -802202491756
5736649762664 7782248750528 15462934699583 12800683126887 72866811620 331003762764 416699274095 -801883338334
5773053420085 7818441699678 15471393147768 12785824308420 70540916991 329733290495 416576983943 -801552824915
5810278120046 7855367948255 15479948954512 12770795689459 68184876099 328452697078 416451418465 -801210712196
5848349857328 7893049141269 15488604686522 12755592557763 65797928693 327161935390 416322557744 -800856750970
5887295656494 7931507722419 15497363000389 12740210026052 63379282362 325860956723 416190381290 -800490681612
5927143620486 7970766969176 15506226646519 12724643024006 60928110859 324549710627 416054867990 -800112233525
5967922981814 8010851029598 15515198473264 12708886289851 58443552318 323228144736 415915996067 -799721124574
6009664156504 8051784960987 15524281431271 12692934361505 55924707367 321896204576 415773743030 -799317060467
6052398800951 8093594770478 15533478578057 12676781567256 53370637123 320553833358 415628085618 -798899734117
6096159871853 8136307457667 15542793082831 12660422015958 50780361079 319200971754 415478999752 -798468824963
6140981689398 8179951059384 15552228231564 12643849586713 48152854849 317837557651 415326460466 -798023998259
6186900003901 8224554696724 15561787432341 12627057918007 45487047782 316463525880 415170441849 -797564904318
6233952066078 8270148624456 15571474220988 12610040396283 42781820434 315078807928 415010916971 -797091177721
6282176701168 8316764282931 15581292267020 12592790143921 40036001878 313683331615 414847857812 -796602436486
6331614387137 8364434352625 15591245379897 12575300006589 37248366852 312277020753 414681235179 -796098281188
6382307337176 8413192811450 15601337515633 12557562539938 34417632729 310859794760 414511018624 -795578294044
6434299586753 8463074994975 15611572783764 12539569995623 31542456299 309431568251 414337176348 -795042037943
6487637085464 8514117659704 15621955454705 12521314306597 28621430347 307992250590 414159675107 -794489055438
6542367793964 8566359049568 15632489967514 12502787071673 25653080025 306541745394 413978480100 -793918867687
6598541786247 8619838965784 15643180938091 12483979539310 22635858983 305079950000 413793554862 -793330973350
6656211357579 8674598840261 15654033167835 12464882590595 19568145266 303606754883 413604861137 -792724847437
6715431138382 8730681812699 15665051652794 12445486721405 16448236945 302122043018 413412358752 -792099940107
6776258214399 8788132811578 15676241593331 12425782023717 13274347476 300625689184 413216005471 -791455675434
6838752253455 8846998639205 15687608404334 12405758166045 10044600759 299117559210 413015756848 -790791450117
6902975639175 8907328060994 15699157726021 12385404372994 6757025880 297597509152 412811566066 -790106632159
6968993611988 8969171899184 15710895435346 12364709403918 3409551526 296065384389 412603383761 -789400559513
"""
CURRENT = float.fromhex("0x1.90a91a901f672p+2")
PERIOD = float.fromhex("0x1.3e52e7ece5350p+4")

def certify():
    np.seterr(over="raise", divide="raise", invalid="raise", under="ignore")
    if np.finfo(np.float64).nmant != 52 or np.nextafter(0.0, 1.0) == 0:
        raise ArithmeticError("the certificate requires IEEE binary64 with subnormals")
    nodes = np.loadtxt(io.StringIO(SEED), dtype=np.int64)
    if np.any(np.abs(nodes) >= 2**53) or nodes.shape != (730, 8):
        raise ValueError("bad dyadic seed dimensions or magnitude")
    nodes = np.ldexp(nodes.astype(np.float64), -45)
    durations = np.r_[np.full(512, 1/128), np.full(122, 1/8), np.full(96, 1/128)]
    if sum(map(Fraction.from_float, durations)) != 20:
        raise ValueError("the normalized shooting times must sum to 20")
    if not (nodes[0, 0] > 0 and nodes[0, 4] == 0):
        raise ValueError("the seed must fix the voltage phase and its tangent")
    data = np.column_stack((nodes, np.full(len(nodes), CURRENT),
                            np.full(len(nodes), PERIOD), durations))
    box, derivative, ranges, velocities = fold_enclosure(data, 2**-25, 16)
    fold_curvature(box, derivative)
    prove_least_period(box, ranges, velocities)
    velocity = series(box[:1], 1)[0][1][0]
    verify_other_multipliers(derivative, velocity)
    answer = ["6.26032124", "6.26032131"]
    exact_lo, exact_hi = map(Fraction, answer)
    if not (6 < exact_lo <= Fraction.from_float(float(box.lo[0, 8]))
            <= Fraction.from_float(float(box.hi[0, 8])) <= exact_hi < Fraction(13, 2)):
        raise ArithmeticError("the validated root is outside the requested current interval")
    print(json.dumps({"interval": answer}))


if __name__ == "__main__":
    certify()
