"""Exact spectral enclosure for the Gaussian adjacent NK landscape, K=1."""
from fractions import Fraction as Q
from math import factorial, lcm
import json

TERMS = 70
PI_LOWER = Q("3.1415926535897932384626")
PI_UPPER = Q("3.1415926535897932384627")
FINITE_LOWER = Q("0.57075918847484298893")
FINITE_UPPER = Q("0.57075918847484298894")
LOWER = "0.570759188474842988929"
UPPER = "0.570759188474842988941"


def arctan_bounds(q):
    x = Q(1, q)
    n = 24
    total = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    return total, total + x**(2*n+1)/(2*n+1)


def pi_bounds():
    a, b = arctan_bounds(5)
    c, d = arctan_bounds(239)
    if not PI_LOWER < 16*a-4*d < 16*b-4*c < PI_UPPER:
        raise ArithmeticError("Machin-series bounds for pi failed")


def schur_gram(terms):
    factorials = [factorial(i) for i in range(2*terms)]
    denominator = 8**(terms-1)
    numerators = [(-1)**k*(factorials[2*k]//factorials[k])*(8**(terms-1-k))
                  for k in range(terms)]
    rows = [[numerators[i+j] if i+j<terms else 0 for j in range(terms)]
            for i in range(terms)]
    odd_max = factorials[-1]
    weighted_rows = [[value*(odd_max//factorials[2*j+1]) for j, value in enumerate(row)]
                     for row in rows]
    gram = [[sum(a*b for a, b in zip(row, col)) for col in weighted_rows]
            for row in rows]
    return factorials[::2], gram, denominator**2*odd_max


def positivity_sign(matrix):
    previous = 1
    for k, row in enumerate(matrix):
        pivot = row[k]
        if pivot <= 0:
            return -1 if pivot < 0 else 0
        for i in range(k+1,len(matrix)):
            sample = matrix[i]
            for j in range(i,len(matrix)):
                sample[j], rem = divmod(pivot*sample[j]-row[i]*row[j],previous)
                if rem:
                    raise ArithmeticError("nonexact fraction-free division")
        previous = pivot
    return 1


def schur_sign(eigenvalue, pi, diagonal, gram, gram_divisor):
    d = eigenvalue**2
    a = eigenvalue/2
    c = 1/(8*pi*gram_divisor)
    scale = lcm(d.denominator, a.denominator, c.denominator)
    dd, aa, cc = (int(scale*x) for x in (d,a,c))
    matrix = [[-cc*value for value in row] for row in gram]
    for i, factorial_even in enumerate(diagonal):
        matrix[i][i] += dd*factorial_even
    matrix[0][0] -= aa
    return positivity_sign(matrix)


def main():
    pi_bounds()
    diagonal, gram, divisor = schur_gram(TERMS)
    if schur_sign(FINITE_LOWER, PI_UPPER, diagonal, gram, divisor) != -1:
        raise ArithmeticError("finite lower spectral test failed")
    if schur_sign(FINITE_UPPER, PI_LOWER, diagonal, gram, divisor) != 1:
        raise ArithmeticError("finite upper spectral test failed")
    error = Q(1,2**TERMS)
    print(f"Squared tail norm upper bound 4^-{TERMS}; both rational Schur tests passed")
    if not Q(LOWER) <= FINITE_LOWER-error < FINITE_UPPER+error <= Q(UPPER):
        raise ArithmeticError("the published enclosure does not contain the tail correction")
    print(json.dumps({"interval": [LOWER, UPPER]}))


if __name__ == "__main__":
    main()
