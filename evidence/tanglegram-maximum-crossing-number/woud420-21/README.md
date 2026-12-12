# Sharp crossing counts at 60, 64 and 128 leaves

The certified interval **[824,824]** is the minimum crossing count of the emitted 60-leaf tanglegram. Thus **γ(60) ≥ 824**. The program also proves each of the following maxima over a specified class.

| Size | Maximum | Class |
| ---: | ---: | --- |
| 60 | 824 | Six by ten groups, one match per cell |
| 64 | 948 | Each tree has four disjoint 16-leaf clades, each splitting 8+8. **Every matching** is allowed. |
| 128 | 3934 | Eight by eight groups, two matches per cell |

A group means a clade, the leaves below a vertex. In the grids, the groups partition each side and a cell consists of the matches between one group on the left and one on the right. All binary top trees ordering the groups and all binary trees inside them are allowed. In particular at 128 the two leaves going to one opposite group can lie anywhere in their own group.

At 64 the top tree on four clades can have either shape on each side. There is no requirement on the shapes of the sixteen eight-leaf subtrees or on any intersection counts. This includes the maximum over **all permutations of two complete binary trees of height six**. The attaining values at 64 and 128 were already known from [NickPlaysCrypto, desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1). The upper bounds here concern broader classes. The three unrestricted maxima remain open.

Run `python3 -I run.py`. Only the standard library and integer arithmetic are used. The output gives the witness trees and matching at 60, two matching permutations at 64 and 128, intermediate certificates and the interval for 60.

## Signed score and the two complete-tree witnesses

Use matches as common leaf labels. For reference child orders, a left split A,B and a right split E,F give the entry

    M[(A,B),(E,F)] = |A∩E| |B∩F| − |A∩F| |B∩E|.

It counts agreements minus disagreements of pairs with those two lowest common ancestors. Every pair occurs exactly once. Flipping either split reverses this contribution, and the flips are independent. Therefore

    G = max xᵀ M y = binom(n,2) − 2 crt,

where each sign is ±1. A fixed sign vector on one side lets the other side optimize each sign independently, giving a sum of absolute dot products. In particular G has the parity of binom(n,2).

At 64 and 128 the routine `witness` takes complete trees, labels their leaves from zero in reference order and constructs a permutation by a digital prefix rule. It checks bijectivity and, at 128, the two-per-cell condition on successive blocks of 16 leaves. Using only that permutation, it builds every determinant directly by intersections of bit sets. For height h the only nonzero entries are in blocks of left and right depths summing to h−1, root depth zero. The checker verifies the other entries vanish. These blocks have disjoint sets of variables. Enumerating the signs on their smaller sides gives optima

    64      32, 16, 12, 12, 16, 32
    128     64, 32, 24, 20, 24, 32, 64.

They sum respectively to 120 and 260, verifying 948 and 3934.

## Six by ten grids

For the 60-leaf witness the output uses nested binary pairs for the two trees and label 10i+j for cell (i,j), starting at zero. The matching is the identity. For any six by ten grid, each choice of two rows and two columns contributes exactly one crossing between opposite corners, independently of both top orders. The remaining pairs yield two independent optimization problems.

* Choose the six-row top order against the ten attached trees on the rows, one in each column.
* Choose the ten-column top order against the six attached trees on the columns, one in each row.

For the given trees the program enumerates every top order. The routine `closest` minimizes inversions in an attached tree by optimizing each split independently. Its two cross-child costs are complementary. The minima in the two directions are 47 and 102, giving 675+47+102=824. The program constructs the corresponding layouts, verifies their label sets and recounts all inversions.

### Upper bound for the whole grid class

Write H_j for the expected absolute value of a sum of j independent fair signs, including H₀=0. Give the signs of one top tree independent fair values and optimize each opposing attachment. At a split of an attachment with child sizes a,b the absolute coefficients against the top splits have sum at least a+b−gcd(a,b).

Indeed project the top tree onto those a+b labels, colored by the two children of the attachment split. Suppress unary vertices, which contribute zero. If the gcds of the two child count vectors at a projected split are d,e and the gcd of their sum is f, the absolute determinant is at least d+e−f. A nonzero determinant has magnitude at least de, and at a zero determinant the vectors are multiples of the same primitive vector so f=d+e. Sum from leaf gcds one.

A magnitude k can be replaced by k independent unit signs without increasing the expected absolute value. With all other terms fixed at t, the original expectation is max(|t|,k), an upper bound for the replacement by symmetry and its range. Dropping further independent signs cannot increase the mean by convexity. Consequently a lower bound D_m on the mean optimized score of one m-leaf attachment is

    D₁=0,    D_m=min_{1≤a<m} D_a+D_(m−a)+H_(m−gcd(a,m)).

Directly evaluating this recurrence up through ten gives D₆=11/2 and D₁₀=171/16. The two signed optima are at least 10D₆ and 6D₁₀. Each is even, since respectively 10·binom(6,2) and 6·binom(10,2) pairs are involved. They are therefore at least 56 and 66. Opposite corners contribute zero to the signed score. Thus G≥122, proving the maximum 824.

## Arbitrary matchings at 64

We must exclude G≤118. On each side contract the eight eight-leaf subtrees, called attachments, to eight tips. The resulting top tree has three upper splits ordering the four 16-leaf clades and four lower splits dividing them. The upper shape is balanced or a comb. Label the clades 0,1,2,3 in a reference order. Write a split as (i,j,k) for intervals [i,j), [j,k). In ancestor-first order these are

    balanced    (0,2,4), (0,1,2), (2,3,4)
    comb        (0,1,4), (1,2,4), (2,3,4).

The left top shape on the four clades is T and the right one U. The seven by seven top part of M is

                right upper    right lower
    left upper       D              Bᵀ
    left lower       A              Z.

Let W be the four by four table of common counts of 16-leaf clades. Each row and column sums to 16. Splitting a row into counts from its two attachments gives two vectors of length four summing to that row. Do this for all rows, and independently for the columns. Call these eight pairs the half margins. They determine A and B, with D already determined by W. Splitting each cell of W into its two-by-two table of attachment intersections then gives Z and all the counts of the eight opposite colors in each attachment.

### A bound for any partition into groups

There is a difficulty if two or more matches share both groups. Interior signs on the two sides can interact, so separate optimization against the tops need not be valid. The following bound for **arbitrary group sizes and top shapes** handles this interaction.

Fix top signs x,y. At a split inside a left group let a,b be count vectors of its children by right group. Against a top split I,J of those colors the coefficient is

    a(I)b(J)−a(J)b(I).

Let s be the dot product against the right top signs, and k=Σ_i a_i b_i. Define s and k symmetrically on the other side. There are exactly k pairs here with their other lowest common ancestor also inside a group. Each such pair contributes a term ±1 times the two interior signs, including multiplicity before cancellation in the determinant.

Independently choose every interior sign with a mean z in [−1,1] of our choice. Each interacting pair contributes at least −(z²+w²)/2 in expectation, where w is its other mean. Summing charges k z²/2 at each vertex. Thus, for any top signs, a lower bound for G is their top-top score plus the sum over all interior vertices of

    V_k(s)=max_{−1≤z≤1} (s z−k z²/2)
          = |s|                      if k=0,
            s²/(2k)                  if k>0 and |s|≤k,
            |s|−k/2                  otherwise.

The optimizing mean for k>0 is s/k clipped to [−1,1]. This argument also works after sampling any joint law of top signs, since it applies conditionally on them.

### Two tables for each top shape

For an attachment with count vector w of length eight we use the following lower bounds on the expected sum of V. Each minimizes over all labeled attachment trees with the given counts.

* F(w) uses all seven opposite signs independent and fair.
* C(w) uses the three upper signs independent and fair, and allows **any fixed four lower signs**, minimizing over them as well.

At a singleton the value is zero. Enumerate every split w=a+b with nonempty parts up to exchanging the children. For F, add the two child values and the mean V_k for the list of seven coefficients above, then minimize. For the second calculation first fix the four signs positive throughout. Add their four signed coefficients into one constant. Since V is even and the other three terms symmetric, this constant may be given an independent fair sign without changing the mean. This yields the same recursion with a list of length four. In either recursion the signs can be shared across vertices because expectations add. It is enough to carry counts, since individual labels of each color can be partitioned according to a,b.

Any other fixed lower signs give the positive-sign problem after interchanging the two colors in the corresponding pairs. This leaves the upper signs unchanged. The program minimizes the second table over those interchanges by storing the smaller count first within each pair and trying every original vector. F is invariant under them. There are 1,086 such fine profile classes. Also make f,c by minimizing F,C for each prescribed vector of four pair sums. There are 165 such vectors. Use the shape of the **opposite** tree for each attachment.

The routine `clip` enumerates signed sums of the nonzero magnitudes. All expectations use the scale 256·lcm(1,…,16), also sufficient for the other calculations. Indeed k≤16 at an eight-leaf split and the tables use at most seven signs. The larger unit-sign lists used at 60 have length at most nine. The checker verifies exact divisibility.

### Four sign choices

Let F_L,C_L denote sums for the eight left attachments and F_R,C_R the corresponding right sums. Let h(V) for a matrix V be the sum over its rows of the mean absolute dot product with fair signs. Let p(V) be the maximum sum of absolute entries selected by a permutation for a square matrix. In particular p(0)=0. We use four bounds

    G ≥ F_L + F_R + p(D) + p(Z),                                    (1)
    G ≥ C_L + C_R + h(A) + h(B),                                    (2)
    G ≥ F_L + C_R + h([A Z]),                                       (3)
    G ≥ C_L + F_R + h([B Zᵀ]).                                      (4)

Here brackets join rows horizontally.

For (1), couple each set of opposite signs by a maximizing permutation with the appropriate sign changes. Sample one side uniformly and copy each sign, negated if needed, to its assigned partner. Do this independently on upper and lower parts. Both marginals are uniform, and all top entries outside the two permutations have mean zero contribution.

For (2), sample both upper parts independently and fairly. Optimize each left lower sign against the right upper signs alone, and each right lower sign against the left upper signs alone. Use fresh fair signs at ties. This gives the two h terms. The lower vectors are independent of one another and individually centered, so Z contributes zero in expectation. D does too. Each side's own upper signs are independent of its lower signs, as required for C.

For (3), sample the entire right top and the three upper left signs independently and fairly. Optimize the four lower left signs against the right top. The upper left signs still have zero expected contribution to the top-top score and are independent of their own lower signs. The other choice (4) exchanges sides.

### Excluding coarse counts

Any partial row or column absolute sum in D is at most G. Indeed fix that one sign, optimize against the indicated opposite signs and give all unused signs independent fair values. Likewise the permutation term in (1) can use only the already exposed rows of D, padding by zeros.

For the row w of W belonging to two left attachments with half margins a,b, the contribution to the F sum in (1) is bounded below by f(a)+f(b). The contribution to the C sum and h term in (2) is bounded below by

    c(a)+c(b)+mean absolute dot product for the three determinants of a,b against U.

The transposed statement holds for each column, using T. In `marginal_tables` keep every split w=a+b into two vectors of sum eight, up to exchange. For each of (r,s)=(1,0),(0,1),(1,1),(3,1) keep also the minimum of r times the first charge plus s times the second. For an actual matching, summing these minima over rows and columns, then adding r p(D), gives at most (r+s)G by (1),(2).

The routine `coarse` fills a prefix table P with P[i,j] the total in the first i rows and first j columns of W. The boundary values are fixed. For each pair of upper splits (a,b,c) and (d,e,f), in row-major order of the split lists, we know the total N in [a,c) by [d,f) and the first-child totals X,Y. In fact the boundary indices of a split come from ancestors or the outer boundaries, so the needed entries are already present. Try every integer

    max(0,X+Y−N) ≤ k ≤ min(X,Y)

as the first-child intersection. This fixes P[b,e] and contributes determinant Nk−XY. Any actual table follows one such branch. Apply the row and column caps above as entries become known.

After each completed row of D, the known row endpoints of W are zero, four and the new boundaries from the left splits processed so far. Each column of W has known prefix sums at those endpoints. For each of the four weight choices take the least charge over all columns consistent with these sums. Add the charges for fully known rows of W, ignoring other rows since all charges are nonnegative. Use the partial permutation bound on D. A result above (r+s)·118 excludes the branch. The four choices need not minimize at the same filling.

For each surviving W, `half_margins` recovers all pairs a,b for its rows and columns consistent with the two budgets from (1) and (2), using p(D) but omitting p(Z). It deducts the actual coarse charges and reserves the separate minimum for each remaining row and column. Sorting the two halves just renames the attachments within a clade. Reduce the resulting records by the independent upper tree automorphisms, also exchanging the whole sides for equal shapes. On four tips the comb allows exchanging its last two tips, and the balanced shape permits every permutation preserving the sibling partition.

    T, U                       W      half margins      after symmetry
    comb, comb                 1            1                    1
    comb, balanced             1           73                   20
    balanced, balanced         9         2537                   62

### Testing every finer filling

Within a cell of W of size m with first half counts u,v, the four finer counts in row order are

    k, u−k, v−k, m−u−v+k,

over the same integer range as before with N,X,Y replaced by m,u,v. Group **all** choices of k by the resulting magnitude |mk−uv| in Z. For each row of W and prescribed four magnitudes, try every combination of cell fillings in that row. Store the minima of the two F charges together and of the two C charges together. Likewise do this independently in each column. Relaxing their consistency can only lower the sums. The h and p terms depend only on magnitudes.

The routine `possibilities` now tests all four bounds on each matrix of magnitudes. It checks that the 1,776 surviving cases have balanced upper shapes and all half margin entries equal to two. Thus every cell of W has size four, and within it the finer counts are either four ones or a permutation of two diagonal twos with zeros elsewhere. The corresponding magnitudes are 0 and 4.

### The last four signs

For such a matrix, a row of Z with d nonzero entries corresponds to two attachments. Each has d opposite color pairs of type (0,2) up to order, the rest (1,1). The analogous rule holds for columns. The program verifies that their F and C values depend only on d, testing every choice of the d positions. For d=0 the F value is 15/2.

First take the four lower signs on each side to maximize the signed score of Z, and give all upper signs independent fair values. This permits the C bounds and yields a lower bound

    C_L + C_R + max xᵀ Z y.

For the remaining cases use **coupled marginal laws** on the four lower signs. On either side allow the uniform law or either uniform law conditional on the product of the four signs. Give the upper signs independent fair values as before. Under a prescribed product any three lower signs are still independent fair signs. Thus F remains valid if at least one of the four lower coefficients always vanishes at the splits of an attachment. This is the case for d≥1 since a color is absent in at least one pair.

For d=0 there is one label of each color. A split with all four lower coefficients nonzero must use all eight labels and separate every color pair. Only the root can do this. Then the three upper coefficients vanish and the other four are units up to sign. The expected absolute dot product of those four units is 3/2 under the uniform law and either 1 or 2 at prescribed product, by counting signs. Thus F minus 1/2 is valid for each such attachment. Charge one unit per zero row when the right lower signs have prescribed product, and one per zero column for the left lower signs.

To pair two laws, represent each up to simultaneous reversal of its four signs by a list of length eight with first sign positive, repeating each entry twice in a conditioned law. Choose a permutation between the two lists and a uniform index. Give the two matched vectors a relative sign making their dot product through Z nonnegative. Finally reverse both together with probability one half. Each marginal has its stated law even with the choice of relative sign. The expected Z score is the mean of the absolute pair scores. The routine `coupling` maximizes their sum by subset recursion. For a subset of size k, pair the kth row to each member in turn and add the optimum on the smaller subset.

These final tests use only the signed matrix and the row and column degrees. They are invariant under arbitrary permutations of rows and columns, and transposition. This symmetry of the bounds need not be a tree symmetry. Reducing the 1,776 supports gives eleven. Testing all signs gives 7,168 matrices, with 496 needing the coupling test. The smallest resulting lower bound is 119. This excludes G≤118 and proves the sharp maximum 948.

## Two matches per cell at 128

Here there are eight groups of 16 leaves on each side and the two top trees on eight groups are arbitrary. The top-top matrix is zero by the cell counts. Between interiors there is exactly one entry of magnitude one from each cell, at the splits separating its two labels. Distinct cells give distinct positions, though one vertex can support several entries.

Call a cell endpoint bad if its separating vertex has any nonzero coefficient against the opposite top tree. For a group with b bad endpoints, we bound below the expected optimized score against independent fair signs on the opposite top, ignoring the interior-interior entries for now. The program `fees` obtains the following bounds, given doubled.

    b            0    1    2    3    4    5    6    7    8
    twice cost  30   44   40   42   36   39   38   39   36

### Counting bad endpoints

Within a group the eight opposite groups are colors. A subtree state (i,j) means i colors occur once and j colors twice. At a split put x singleton colors and y whole double colors into the first child. Let z double colors split between the children and put l=j−y−z. The child states are (x+z,y) and (i−x+z,l).

The opposite top, restricted to the colors present, is an arbitrary binary tree with one leaf per such color. Its leaves carry count vectors according to the two children of this split.

    vector    (1,0)   (2,0)   (0,1)   (0,2)   (1,1)
    count       x       y       i−x     l       z

The routine `lists` tries every tree on this multiset by every nonempty division up to exchange. A single item or a multiset with one coordinate identically zero has no nonzero determinants. Otherwise merge child lists and append the nonzero magnitude, if any, of the determinant of their totals. This covers the actual projection, since omitted colors only cause zero contributions. Take the least mean absolute signed sum of the resulting lists. The top tree may differ from split to split in this relaxation.

At a split the coefficient list is identically zero precisely if the two nonempty child vectors over colors are proportional. Indeed if all determinants vanish then both children of each projected top split inherit the same proportions, down to individual colors. Conversely proportionality makes all these determinants vanish. Thus a zero minimum mean identifies exactly this case since a nonzero coefficient would force a positive mean. Charge zero bad endpoints in this case and z otherwise. Each doubled color separates at exactly one vertex. The recursion `fees` adds this count to the children's bad counts and adds the minimum mean to their costs, minimizing separately at each total count. A singleton costs zero. The table is the result at (0,8).

### Recovering the middle score

Use independent uniform signs for the two tops, optimizing the interior signs against them except at vertices supporting a good endpoint. Those vertices have zero coefficients against the opposite top. In each group tie all their signs to one new sign for the group. Optimize the new signs for the cells with two good endpoints. All other cell entries have mean zero after independently on each side reversing all untied interior signs together with the opposite top signs with probability one half. The two scores against the tops are unchanged. Thus G is at least their expected sum plus the optimum of the eight by eight sign matrix with zeros outside good-good cells.

Let B count bad endpoints over all groups. At least 64−B good-good cells remain. A matrix with m nonzero unit entries has optimum at least 70m/256. Give one side independent fair signs and optimize the other. Each column of degree d contributes H_d≥70d/256 for d≤8, as checked by enumeration. When B≥5 the table therefore gives

    G ≥ 240 + (3/8)B + (70/256)(64−B) > 258.

When 1≤B≤4, at least one group adds at least three above 15, giving G≥243+60·70/256>258.

At B=0 every cell remains. For any eight by eight sign matrix let S be the sum of the eight absolute column sums after applying fair row signs. Then E S=8H₈=35/2. Each individual squared sum has mean eight. For two columns differing in d positions, the expected product of absolute sums is at least 9/2. Indeed absorb one column into the random signs and put the differences in the first d positions. The program averages the product over all 256 choices for each d from zero through eight. Thus

    E S² ≥ 64 + 56·9/2 = 316 > 18 E S.

Some S exceeds 18. It is even, so the optimum is at least 20. In every case G≥260 by parity, proving the sharp maximum 3934.

## Separate local checks

For the three printed witnesses I rebuilt each coefficient by assigning each pair of leaves to its two lowest common ancestors. I found the connected components of the nonzero entries as a bipartite graph and enumerated the smaller side of each component. The component optima at 60 were 12,54,16,40, giving the same 824 crossings. At 64 and 128 this recovered the block scores listed above. As a control on the prefix-table recursion, I also enumerated the 64-leaf coarse matrices by whole rows, reusing the profile bounds and testing the resulting sets for equality. All three shape pairs agreed exactly. These supplemental runs are separate from the proof above.

## Sources and scope

The agreement formulation builds on [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57). The digital witnesses and grid methods draw on [desk 384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1), [atlasruntime, desk 2150](https://github.com/atlasruntime/left-to-solve-biology/tree/e174d912b94bdaaa74ca09257821c6b4df3e11a7/evidence/tanglegram-maximum-crossing-number/atlasruntime-1), [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184), [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256) and [my PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The 60-leaf search reuses the ten-label top shape and attachment method of [my desk 3041](https://github.com/woud420/left-to-solve-biology/tree/7ffc794abd7de0a1d4b7e815b69508331425dec0/evidence/tanglegram-maximum-crossing-number/woud420-14). The gcd argument comes from [my desk 2784](https://github.com/woud420/left-to-solve-biology/tree/9f35906cbc4da3766d5cabd94e402d9b30d7e635/evidence/tanglegram-maximum-crossing-number/woud420-13).

The repeated-color fee computation and middle signs build on [my desk 3347](https://github.com/woud420/left-to-solve-biology/tree/1c1fcb517f596ac5ce67f094f98dd72eac384eeb/evidence/tanglegram-maximum-crossing-number/woud420-20), [my PR 313](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/313) and [ajghergich, PR 305](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/305). At 128 the charge is now per endpoint and allows arbitrarily many good vertices in a partly bad group. The new 64-leaf proof uses clipping, simultaneous bounds from several sign laws, the search through count tables without assuming a grid, and the final prescribed-product couplings. Developed with OpenAI Codex. Adapted material is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
