# A contact restriction for lattice animals gives λ ≤ 169/40

For translation classes of nonempty finite edge-connected subsets of the square lattice, the upper endpoint proved here is **4.225**. The lower endpoint 4.00253 comes from [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf).

The improvement over [candidate #2118, woud420-6](https://github.com/woud420/left-to-solve-biology/tree/7cafe862b6c07884eb0814bd74c4925bbb800dc0/evidence/klarner-constant-lattice-animals/woud420-6) at 4.260 comes from keeping information **between** the pieces at a cut. A designated piece takes priority when assigning whole connected components. This rules out many pairs of sites in different pieces, even some pairs more than one step apart. A finite covering inequality exploits up to five simultaneous restrictions at each cut. The program also adapts the number of inherited obstacles to individual configurations.

The approach draws on [Bui's convolution method](https://arxiv.org/abs/2511.00461) and uses the geometric seed data of the [Épi certificate](https://github.com/BakeLab/Epi-results/tree/main/mathematics/klarner) as encoded in #2118. The source file certificate.json.gz has SHA-256 921fcaac5e43f69b2fceb311146215e5aa01d5492e00045c78fc5354a72675f2. All 1,186 seed decompositions and their 10,539 terms are checked again. Neither a prior upper bound nor any prior numerical vector is an assumption.

## Objects and elementary decompositions

Fix z = 40/169. For disjoint sets O and H of lattice sites, let S(O,H) count finite connected sets containing O and avoiding H, with weight z to the power of their area. The core O is nonempty. These objects have fixed positions. For any area cutoff n the weighted sum through n is finite, since a connected set of area at most n containing a given site stays within n steps of that site.

The root core is the origin and its forbidden set consists of (−1,−1), (−1,0), (−1,1), (0,−1). Translate the lowest site in the leftmost occupied column of any animal to the origin. This injects translation classes into the root objects and preserves area.

Write N(O) for the set of all four-neighbors of sites of O. A seed row is a tree of the following operations.

- A split tests any site outside O and H. The empty branch adds it to H and the occupied branch adds it to O. A temporary O can be disconnected.
- A closed leaf requires O connected and N(O) contained in O ∪ H. Its contribution is exactly the weight of O.
- A peel removes a specified block from O, pays its area in powers of z, and adds it to H. The smaller core must be nonempty and connected. Every site of N(O) outside O ∪ H must still neighbor the smaller core. Thus each connected component outside O keeps an attachment to the smaller core.
- A relaxation moves the core by a lattice isometry to a template with exactly that core and a subset of the known forbidden sites. The program also records the surplus forbidden sites for possible retention.
- A cut pays for a removed block and partitions the remaining core into two or three nonempty connected groups. Each site of D = N(O) ∖ (O ∪ H) is reserved for one adjacent group. The checker confirms each incidence, including when the site neighbors multiple groups.

At a cut, first give the occupied sites in D to their designated groups. In the remaining occupied sites outside O ∪ D, give each **whole connected component** to one group it touches, prioritizing a distinguished group A and resolving any other ties in fixed order. Every such component touches an occupied site of D by connectivity. Each resulting piece is connected and avoids H, all core sites outside its group and every site of D reserved for another group. The program fits its template against these constraints.

Within each branch the encoding is injective. The original animal is recovered by taking the union of the inverse images of its pieces and all the removed sites. The areas of the pieces and the paid areas add to the original area.

## A geometric incompatibility

Call the occupied sites outside O ∪ D exterior. An exterior site of any later piece cannot equal or neighbor **any** site of A. It cannot neighbor the original core, by the definition of D. Contact with an occupied site of D belonging to A would have awarded the entire component to A. Contact with an exterior site belonging to A would put them in the same component.

The program simplifies a child before testing contacts. A core with no free neighbor is paid for in full. A template with a single derivation leaf leading to one child without any new occupied tests can be followed directly. Such a derivation has no splits, since every split gives at least two leaves. These unary steps only peel and change coordinates or relax restrictions. Every originally reserved site still belonging to the child remains adjacent to its surviving core, by the peel test. Sites removed by peels stay forbidden in the full inherited constraints used to check contacts.

Return these simplified children to common parent coordinates. Denote the distinguished child's core and forbidden set by O₁,H₁ and a later child's by O₂,H₂. Here the forbidden sets include all known surplus constraints from the derivation. Choose p available in the first child and q available in the later child, requiring q outside N(O₂). By the preceding paragraph an occupied q is exterior. Write C(u) for u together with its four neighbors.

The program certifies that p and q cannot both occur when any of the following holds.

1. They coincide or are neighbors.
2. Removing H₁ ∪ (C(q) ∖ O₁) disconnects p from O₁.
3. Removing H₂ ∪ (C(p) ∖ (O₂ ∪ N(O₂))) disconnects q from O₂.

Indeed, if q occurs then all sites of the first piece must avoid C(q). If p occurs then all sites of the later piece outside its core and the neighbors of its core must avoid C(p). The tests discard only sites that would be unavailable under simultaneous occurrence. Each piece must still connect its target to its core. The finite reachability test uses a rectangle surrounding the core, target and all blocked sites with a margin of one site. Any path outside can be clamped in both coordinates to the rectangle, preserving adjacency up to repetitions. The clamped part lies on the unblocked boundary.

At each selected cut the program checks a list of tests. A test specifies a set P in A and a set Q in each later piece. Every site of P must be incompatible with every site of every corresponding Q. Consequently, whenever A uses any point of P, the tuple of all later pieces must avoid all corresponding Q sites.

## A nonnegative cover for up to five tests

Use the same finite area cutoff for each child. For any subset I of test indices, let x(I) be an upper bound for the weighted count of first pieces avoiding the sets P of all tests in I. Let y(I) bound the count of tuples of later pieces avoiding all corresponding sets Q for tests in I. The product of the individual bounds is valid for y, since relaxing all further restrictions between those pieces enlarges the tuple count.

Either table can be decreased at I to the smallest entry over subsets of I. Avoiding additional sites only shrinks a class. Denote the full index set by T. Choose nonnegative costs c(I) satisfying for every subset J of T

    sum over I ⊆ J of c(I) ≥ y(T ∖ J).

For a particular first piece, let J consist of exactly the tests whose P sets it avoids. All compatible later tuples must avoid the Q sets of the other tests. Their total weight is therefore bounded by the left side. Summing over first pieces and interchanging the sums gives the following upper bound on the combined weight of the compatible tuples.

    sum over I ⊆ T of c(I) x(I).

To construct a cover, visit masks J in increasing binary order. All strict subsets have already been processed. Set c(J) to the positive part of the deficit in the covering inequality. This enforces that inequality and preserves all earlier ones. The argument also works with the two tables exchanged, because the incompatibilities are symmetric once the priority assignment has been made. Use the least of the two resulting upper bounds and the unconditional product. With no tests the ordinary product suffices. No subtraction of upper bounds for overlapping classes is assumed valid.

## Finite states, verification and convergence

A state adds extra forbidden sites E to a template. A branch is dropped if it tests any such site occupied, including a site later peeled. At a surviving transition the child inherits the union of the surplus constraints, the image of E and any sites required absent by its vacancy mask. Retaining any subset gives a valid upper bound. In particular the extra restrictions used by the cover may themselves be relaxed.

Here the checker keeps sites within five lattice steps of the core. Their priority key is (3d + f, f, site), with d the distance to the core and f the distance to its free neighbors, using 100 if there are none. Smaller keys are preferred. The program first builds the closure retaining up to three sites. An approximate frequency calculation on that system allocates up to sixteen sites according to the three highest-priority sites. The final closure is collected by a queue from the root. The low eleven bits identify a template and the remaining bits encode E. The frequency calculation and floating-point extrapolation only make choices and suggest a vector. The proof works for any choices that pass the subsequent integer checks.

For each state i the program checks that its proposed upper value v(i) covers the sum of its branch bounds using the proposed child values. To see why this suffices, induct on the area cutoff n, starting with zero. In a term paying positive area or having at least two children, each nonempty child has area at most n−1. Thus the child upper bounds are available, including for every vacancy mask. The cover bounds the contribution through n even though it may include tuples whose total area is larger. A unary term paying no area uses the same cutoff. The program checks that these dependencies among seed templates form an acyclic graph. Following a chain of unary steps in the simplification only shortcuts that graph, and extra forbidden sets leave its ordering valid. Induction in this order proves the proposed bounds at every n.

All partial sums at the root are therefore bounded uniformly. The root injection gives convergence of the generating series of translation classes at 40/169. The root test gives λ ≤ 169/40.

## Data and reproducibility

Run `python3 -I run.py` with Python 3.12 and NumPy 2.2.6. All inputs are embedded. In SEEDS each line gives the occupied and forbidden sets followed by a prefix tree. A pair of letters encodes a coordinate pair with M as zero on each axis. An underscore denotes the empty set. A question mark introduces a split, empty arm first. A minus sign specifies a peel, a period closes a branch and an equals sign introduces a template index. A star gives three slash-separated lists. They specify group numbers on the sorted occupied sites with zero for the removed block, zero-based owners of the sorted free neighbors, and template indices in group order. All fits check translations and signed coordinate permutations.

Each CONTACTS line gives a template index, leaf index and distinguished child index after simplification, all zero-based. The remaining words describe the tests. Each gives the sets in local child coordinates separated by slashes, distinguished child first, then the other children in their original order.

The integer verifier rounds proposed values to units of 1/D with D = 400,000,000. It checks positivity and an upper limit of 3. Each power of z is rounded up by integer division. For scaled products it uses ceil(ab/D), including every price times count. The covering deficits are computed exactly in scaled integers. Each price is at most 9D because a tuple of later children has at most two factors. Each scaled product before rescaling is at most 27D², and the verifier checks this bound plus the rounding allowance against 2⁶³. A cover has at most 32 terms. Before paying the area shift the unconditional product caps each cut bound at 27D. The total number of terms gives a safe integer bound for every row sum, also checked against 2⁶³. Acceptance requires strict positive slack everywhere.

The local replay checked 2,205 cuts with 25,261 site pairs, 1,903,119 states and 13,634,530 terms. The smallest integer slack was 81 units.
