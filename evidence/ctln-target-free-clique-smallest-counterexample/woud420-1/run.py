"""Certify standard-parameter CTLN counterexamples for every order n >= 53."""

from fractions import Fraction
from itertools import combinations
import json


CORE_SIZES = (1, 1, 1, 3, 4, 1)
MIN_CLONE_SIZE = 42
# (destination, source) of each missing arc between classes.
MISSING = {
    (0, 3), (0, 4), (1, 2), (2, 0), (3, 5),
    (4, 1), (4, 5), (5, 0), (5, 1), (6, 0),
}
DIMENSION = len(CORE_SIZES) + 1


def determinant(matrix):
    """Bareiss fraction-free elimination with row pivoting."""
    rows = [list(row) for row in matrix]
    sign = 1
    previous_pivot = 1
    for col in range(len(rows) - 1):
        pivot_row = next(
            (row for row in range(col, len(rows)) if rows[row][col]), None
        )
        if pivot_row is None:
            return 0
        if pivot_row != col:
            rows[col], rows[pivot_row] = rows[pivot_row], rows[col]
            sign = -sign
        pivot = rows[col][col]
        for row in range(col + 1, len(rows)):
            for j in range(col + 1, len(rows)):
                value = pivot * rows[row][j] - rows[row][col] * rows[col][j]
                rows[row][j], remainder = divmod(value, previous_pivot)
                if remainder:
                    raise ArithmeticError("Bareiss division is inexact")
            rows[row][col] = 0
        previous_pivot = pivot
    return sign * rows[-1][-1]


def quotient(size):
    weights = (*CORE_SIZES, size)
    return [
        [int(i == j) + 3 * weights[j] * (1 + ((i, j) in MISSING))
         for j in range(DIMENSION)]
        for i in range(DIMENSION)
    ]


def positive_core_vector():
    weights = (*CORE_SIZES, MIN_CLONE_SIZE)
    if any(j == DIMENSION - 1 for _, j in MISSING):
        raise ValueError("clone class must have a zero nonedge column")
    base = [
        [int(i == j) + 3 * weights[j] * ((i, j) in MISSING)
         for j in range(DIMENSION)]
        for i in range(DIMENSION)
    ]
    denominator = determinant(base)
    vector = [
        Fraction(determinant([
            [1 if j == col else entry for j, entry in enumerate(row)]
            for row in base
        ]), denominator)
        for col in range(DIMENSION)
    ]
    if min(vector) <= 0 or any(
        sum(entry * value for entry, value in zip(row, vector)) != 1
        for row in base
    ):
        raise ValueError("the rank-one reduction requires a positive solution")
    return vector


def hurwitz_minors(matrix):
    order = len(matrix)
    coefficients = [1]
    for k in range(1, order + 1):
        coefficients.append(sum(
            determinant([[matrix[i][j] for j in subset] for i in subset])
            for subset in combinations(range(order), k)
        ))
    return [
        determinant([
            [coefficients[k] if 0 <= (k := 2 * j + 1 - i) <= order else 0
             for j in range(size)]
            for i in range(size)
        ])
        for size in range(1, order + 1)
    ]


def forward_differences(values):
    coefficients = []
    while values:
        coefficients.append(values[0])
        values = [right - left for left, right in zip(values, values[1:])]
    return coefficients


def certify():
    epsilon, delta = Fraction(1, 4), Fraction(1, 2)
    if not 0 < epsilon < delta / (1 + delta):
        raise ValueError("parameters must be legal")
    if min(*CORE_SIZES, MIN_CLONE_SIZE) < 1 or not MISSING or any(
        i == j or not (0 <= i < DIMENSION and 0 <= j < DIMENSION)
        for i, j in MISSING
    ):
        raise ValueError("expected a loopless nonclique blow-up")

    vector = positive_core_vector()
    print("Positive rank-one core solution:", ", ".join(map(str, vector)))

    # Each characteristic coefficient is affine in the clone size. The
    # leading minor of order j therefore has degree at most j.
    samples = [
        hurwitz_minors(quotient(MIN_CLONE_SIZE + offset))
        for offset in range(DIMENSION + 1)
    ]
    for j, values in enumerate(zip(*samples), start=1):
        coefficients = forward_differences(values[:j + 1])
        if coefficients[0] <= 0 or any(c < 0 for c in coefficients[1:]):
            raise ValueError(f"Hurwitz minor {j} fails its sign certificate")
        print(f"Hurwitz minor {j} in the binomial basis:", coefficients)

    print(f"Standard-parameter counterexamples for n >= {sum(CORE_SIZES) + MIN_CLONE_SIZE}")
    print(json.dumps({"interval": ["1", "1"]}))


if __name__ == "__main__":
    certify()
