# A finite obstacle recurrence for Klarner’s constant

For edge-connected, nonempty finite subsets of the square lattice counted up to translation, this computation proves **λ ≤ 4.260**. The upper endpoint is 213/50. The lower endpoint 4.00253 is retained from [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf). This proof strengthens the upper bound only.

## Inputs and contribution

The method starts with [Bui's convolution approach](https://arxiv.org/abs/2511.00461) and the numerical geometric decompositions from the public [Épi certificate](https://github.com/BakeLab/Epi-results/tree/main/mathematics/klarner), reported at 4.29569. The source file certificate.json.gz has SHA-256 921fcaac5e43f69b2fceb311146215e5aa01d5492e00045c78fc5354a72675f2. The checker includes a coordinate and incidence table derived from these data, with the anchor first. It validates all 1,186 templates and all 10,539 resulting terms. It uses neither the supplied bound nor the supplied vector as an assumption.

The key change is to **keep part of the known empty region when passing to a child**. Discarding a known obstruction can admit completions that are geometrically impossible. Carrying a few obstructions forward makes it possible to delete entire branches of the child's recurrence. The resulting system is generated from the root. A numerical solver proposes values, then an integer verifier checks every inequality for the new system. This gives a direct comparison at all areas, complementing the earlier finite-prefix approach in [PR 206](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/206) and [PR 238](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/238).

## What a state counts

Fix an occupied set O and a disjoint forbidden set H in absolute lattice coordinates. Count each finite connected set containing O and disjoint from H once, with weight z raised to its area. These are anchored objects, so positions of patterns within a shape matter. Let S be the resulting series. It has zero constant term because O is nonempty. The root has O = {(0,0)} and excludes (−1,−1), (−1,0), (−1,1), (0,−1). Any animal can translate its lowest site in the leftmost occupied column to (0,0), giving an injection from translation classes into this root class.

Every derivation gives a coefficientwise upper bound for S by a sum of monomials in z and other such series. Within a fixed derivation branch the encoding is injective. The original animal is the union of the recorded removed sites and the inverse images of the component animals. Overcounting on the right is harmless.

- **Split** at an undecided site. The empty case adds it to H. The occupied case adds it to O. Even a site away from O is allowed. Intermediate O need not be connected.
- **Closed** is valid when O is connected and every neighbor outside O is forbidden. The only possibility is O itself.
- **Peel** a block B from O, mark it forbidden, and pay its area. The remaining occupied core is nonempty and connected, and every possible external neighbor of O is adjacent to this core. Every connected component of an animal outside O touches O, so removing B preserves connectivity.
- **Relax** to a listed template via a square-lattice symmetry and translation. The occupied sets agree exactly, and every forbidden site of the template has to be known absent.
- **Cut** removes a specified block and partitions the rest of O into two or three nonempty connected groups. Each undecided neighbor of O is assigned to one adjacent group. Give each group the assigned sites actually occupied in the animal. Every remaining occupied site outside O can now be assigned by growth from this boundary, with a fixed tie order. Indeed each component outside O has a site touching O, already assigned to a group it touches. This gives disjoint connected children. Child j avoids H, all of O outside its own group, and the boundary sites assigned to other groups. The checker fits its template to those exact constraints. The product of the child series times the weight of the removed block bounds the possibilities, since it allows even tuples whose children overlap.

## Recovering the geometric data

Each seed line gives two words for O and H followed by a tree in prefix order. Each coordinate pair is encoded by two characters, with M denoting zero on each axis. An underscore denotes an empty set. Template indices start at zero. A question mark with a point introduces the empty and occupied subtrees in order. A minus sign with a set introduces a peel and one subtree. A period is a closed leaf. An equals sign names a relaxation target. A star introduces three slash-separated lists. The first gives the group of each site of O in lexicographic order, with zero for the removed block. The second gives zero-based owners of the sorted undecided neighbor sites. The last gives the child template indices in group order. A rigid fit is found by checking all eight signed coordinate permutations with translation fixed by the least occupied site.

## Carrying extra forbidden sites

Each state now adds a set E of sites outside O and H that must be absent. The compiled term records every site tested full along that path, including any peeled later. If E contains such a site, that term is impossible. At each remaining child, take the union of the old restrictions left over after fitting the child template and the image of E under the same rigid motion. The latter sites are absent in the parent animal, hence in every child. They cannot belong to a required child core on a surviving branch. Retaining any subset of these restrictions gives a valid bound.

Here each template keeps sites at Manhattan distance at most five from O. Among inherited sites in that region, retain up to seven with smallest priority tuple. The first component is three times the distance from O plus the distance to its free boundary. The second is the latter distance, with 30 used for an empty boundary. Coordinates resolve ties. This choice affects sharpness and cost only. Each site has a distinct bit. The low eleven bits of the state code specify the template and the remaining bits encode E. A queue collects the full closure of the root under the surviving transitions, including terms pointing back to existing states.

## From finite inequalities to a growth bound

Write the lifted system as S ≤ P(z,S) coefficientwise. The checker verifies that the original graph of dependencies through monomials of degree one in the series and zero in z is acyclic. Such dependencies in the lifted system project to those same edges. All other nonconstant monomials either pay a positive power of z or use at least two series with zero constant term. Thus the coefficient of any degree is controlled by lower degrees and a finite acyclic set of same-degree predecessors.

Start formal iteration at zero. The iterates are increasing and for each degree eventually dominate the true coefficients at that degree by the preceding induction. A nonnegative vector v with P(50/213,v) ≤ v therefore bounds every finite partial sum at 50/213. This proves convergence of the root series there. The injection above and the root test give λ ≤ 213/50.

## Reproduction and arithmetic

Run `python3 -I run.py` with NumPy 2.2.6. All input is embedded. The numerical stage uses extrapolated fixed-point iterations to suggest v and rounds it to units of 10⁻⁹. Only the integer vector enters the proof. A failed proposal aborts the run.

All powers of z are rounded upward in billionths using integer division. Starting from each such power, the verifier multiplies by each child numerator and rounds upward again after every multiplication, padding with the exact multiplicative identity. It checks the largest possible intermediate numerator plus the rounding allowance against 2⁶³ before each vector operation. The contiguous sum for a parent is similarly bounded by its longest row length times the maximum term. The program checks the parent indices cover every equation, every child is in range or the padding index, and the smallest integer slack is strictly positive. All certificate arithmetic is exact or rounded outward. The final line reports the interval only after these checks.
