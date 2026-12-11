# A 64-leaf tanglegram with 936 crossings and a product formula

The program outputs a 64-leaf tanglegram whose minimum crossing
number is exactly 936. Thus `gamma(64) >= 936`. The bit-reversal
construction in Theorem 1 of
[Czabarka, Liu and Székely](https://doi.org/10.37236/12194)
gives 912 at this size. The replay also verifies a separate
13-leaf tanglegram with crossing number 27, improving the
25-crossing witness in
[PR #115](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/115).
The interval in `claim.json` is the exact crossing number of the
64-leaf witness.

## Construction and exact crossing count

For tanglegrams `A` and `B` of sizes `r` and `m`, let the left
tree of the product be the left tree of `A` with a copy of the
left tree of `B` replacing each leaf. On the right do the reverse,
replacing each leaf of the right tree of `B` with a copy of the
right tree of `A`. For base matchings `alpha` and `beta`,
match left leaf `(a,b)` to right leaf `(beta(b),alpha(a))`.
The displayed pair on each side gives the outer and inner tree
coordinates in that order.

Every pair of matching edges belongs to one of three classes.

1. If the two edges have the same first left coordinate, the
   induced tanglegram is a copy of `B`. Across all such classes
   the count is at least `r * crt(B)`.
2. If they have the same second left coordinate, the induced
   tanglegram is a copy of `A`. These contribute at least
   `m * crt(A)`.
3. Given distinct `a,a'` and distinct `b,b'`, the two pairings
   `(a,b),(a',b')` and `(a,b'),(a',b)` have the same outer
   order on the left and opposite outer orders on the right.
   Exactly one of the two crosses, in every layout. These
   contribute exactly `binom(r,2) * binom(m,2)`.

The two factor minima can be attained together. Choose the
optimal outer order of `A` on the left and replicate its optimal
right order in each inner right copy. Choose the optimal outer
order of `B` on the right and replicate its optimal left order
in each inner left copy. Consequently the product crossing
number is exactly

```text
r * crt(B) + m * crt(A) + binom(r,2) * binom(m,2).
```

The 64-leaf witness uses the planar size-two tanglegram for
`A` and the exact 220-crossing size-32 witness from
[PR #16](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/16)
for `B`. The program prints both trees as nested pairs of
zero-based leaf indices and their matching array. It checks the
signed crossing matrix of the explicit product against the
two factor matrices and independently counts crossings in
the attaining composed layout.

## Factor verification

For any two matching edges, their relative order on each
side depends only on the flip at their lowest common ancestor.
The program accumulates a signed integer matrix with one row
and column per internal node on the two sides. The largest
signed score maximizes the number of consistently ordered
pairs minus the number of reversed pairs. Subtracting the
score from the total number of pairs and halving gives the
minimum crossing number.

A row or column with at most one nonzero entry can be
eliminated because its free sign contributes the absolute
value of that entry regardless of the neighboring sign.
The remaining left signs are enumerated by a Gray walk, fixing
one by simultaneous sign reversal. The best right signs at
each step are the signs of the resulting column sums. The
eliminated signs are recovered in reverse order. A separate
pairwise count in the resulting layouts checks both factor
optima and the 13- and 15-leaf witnesses. Everything uses exact integers
and the Python standard library.

## Consequence for repeated products

For a size-`n` tanglegram let
`D(T) = binom(n,2)/2 - crt(T)` be its deficit. The product
formula gives `D(A × B)/(r*m) = D(A)/r + D(B)/m`.
The size-32 factor has deficit 28, so its `k`-fold product
has size `n = 32^k` and deficit `(7/40) n log2(n)`.
This yields an explicit family with
`gamma(n) >= binom(n,2)/2 - (7/40) n log2(n)`
for those orders.

## A 15-leaf witness

The explicit fifteen-leaf tanglegram in the verifier has crossing number 39, so \(\gamma(15)\ge39\). This improves the lower bound of 38 in [biology PR #118](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/118), which supplied the seed for the matching and tree-rotation search. The exact signed crossing calculation replays the optimized layout and proves its minimum.
