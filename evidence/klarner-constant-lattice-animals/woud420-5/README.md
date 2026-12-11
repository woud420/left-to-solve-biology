# A rational upper bound of 4.50091 for Klarner's constant

This certificate bounds the growth constant of translation classes of square-lattice polyominoes by \(450091/100000=4.50091\). It uses Bui's 17 neighborhood inequalities together with exact coefficients through size 17 for the underlying restricted polyomino classes. The interval's lower endpoint \(4.00253\) is the published lower bound of Barequet, Rote and Shalah. [Bui, Section 4 and Lemma 4](https://arxiv.org/html/2511.00461v2#S4) · [Barequet, Rote and Shalah](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf) · [Earlier 17-variable certificate, PR #165](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/165).

## Exact enumeration

Translate each polyomino so that the leftmost cell on its lowest occupied row is \((0,0)\). The search uses Redelmeier's expansion. At each partial shape, examine its open neighbor cells in increasing bit order and recurse on their inclusion. In the recursive branch retain the open cells not yet examined and add newly reached neighbors. A cell already encountered remains in the seen set, so a cell skipped during this sibling traversal cannot reappear later in the branch. For a given final normalized polyomino, choose at every step the first open cell that belongs to it. Connectivity ensures such a cell exists until the polyomino is complete. All earlier skipped cells lie outside it, so this path is possible and unique. Every cell lies within 16 grid edges of the origin, and the allowed region excludes cells that would change its canonical anchor.

For speed, pack the enumerated shapes into batches as little-endian sequences of 64-bit words. For each local offset, shift those words with the carry from the adjacent word and zero padding at both ends. All population counts are exact unsigned integer operations. For the last level the search retains the frontier of each size-16 shape. Every frontier cell is a distinct last-level child. Count the existing valid anchors once for each child, then subtract a copy when the added cell hits a forbidden position of the diagram. An anchor is gained precisely when the added cell supplies its sole missing required position while every forbidden position is empty. The frontier mask makes both corrections exact without visiting each child separately. All the per-batch totals are far below \(2^{63}\).

Recover the five classes \(G,H,T,R,F\) from the other twelve using the exact disjoint identities \(G=E+Q\), \(H=D+S\), \(T=X+V\), \(R=Y+W\), and \(F=G+P\) from Bui's Appendix B. The checker compares its exact prefix table digest with the table from independent direct enumeration of all 17 classes.

The 17 masks transcribe the corresponding diagrams in Bui's Section 4. A translation of a polyomino meets a diagram exactly when its first required cell lies at a cell of that shape and all other required and forbidden cells pass their mask tests at that anchor. Each valid anchor counts one translation with that fixed diagram. The program counts the anchors for all shapes at each size. Every normalized polyomino is counted in the class \(F\) by placing its canonical cell at the required cell and using the entirely empty row below it.

## Tail comparison

Write \(A_i\) for a neighborhood series, \(P_i(z,A)\) for the right side from Lemma 4, \(C_i\) for the exact polynomial prefix through degree 17, and \(T_i=A_i-C_i\). The same inequalities also hold at degree one with the displayed initial terms. With \([>17]\) discarding all smaller degrees, the tail inequalities become
\[
T_i\ \le_{\mathrm{coeff}}\ [>17]\,P_i(z,C+T).
\]
Every tail starts at degree 18. Thus the discarded coefficients of \(P_i(z,C+T)\) depend only on \(C\), including when the right side has a linear term with no power of \(z\). At real \(z\ge0\), the right side of the tail update is a polynomial in nonnegative tail values with nonnegative coefficients. Its constant is the nonnegative numerical value of the tail of \(P_i(z,C)\).

Iterate this update in formal series starting with the zero tails. The approximations are increasing, and each eventual coefficient dominates the true coefficient. This is induction on size, with the same-size relations in the order \(G,F,H,T,R\) after the other states. Every other term uses a strictly smaller input size because of a power of \(z\) or because all factors have positive minimum degree. Hence each fixed coefficient has a finite derivation in the iteration.

The checker validates a rational vector \(v\) at \(z=100000/450091\). It checks componentwise that \(v-C(z)\) is nonnegative and at least the tail update at that vector. Monotonicity then bounds every iterate at that value. Coefficientwise dominance and nonnegative sums give \(A_F(z)\le v_F\), so the polyomino series converges there and the required growth constant is at most \(1/z\). The certificate search used floating point for proposals. The enumeration, truncation and final inequalities use only exact integers and rational numbers.

Run python3 -I run.py with Python 3.12. The script re-enumerates all prefixes and checks a digest of the resulting count table before checking the 17 rational inequalities. It uses no data files and uses NumPy only for unsigned-integer batch operations.
