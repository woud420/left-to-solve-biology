# A 4,096-leaf tanglegram with exactly 4,188,136 minimum crossings

The two explicit trees and matching give \(\gamma(4096)\ge 4188136\). The minimum crossing count is exact for the witness. The published lower bound gives \(4180992\) at this size. [Published bound, Theorem 1](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57).

## Construction

Both trees are perfect binary trees of depth twelve, with binary leaf labels. Construct the bits of the right partner \(y\) of a left leaf \(x\) in order. At step \(t+1\), let \(k=11-t\), \(p\) be the prefix of \(x\) of length \(k\), and \(q\) the known prefix of \(y\) of length \(t\). Set \(y_{t+1}=x_{k+1}\operatorname{xor} h(p,q)\). A column of the complementary-depth sign matrix stores the bits of \(h\) indexed by the shorter prefixes, transposing when needed.

At short depths \(0\) through \(3\), use all sign columns up to total reversal, repeated equally often. At short depth \(4\), use eight copies of the order-16 Walsh matrix with the exact exclusive-OR offsets in the program. At short depth \(5\), take the Kronecker product \(A\otimes H_2\), where \(A\) concatenates the unshifted order-16 Walsh matrix with its copy of offset 6, and \(H_2\) has rows \((1,1)\) and \((1,-1)\). [Original digital construction, candidate #384](https://github.com/NickPlaysCrypto/left-to-solve-biology/tree/8f6548655029f8d2e504127dc35964ed347ac969/evidence/tanglegram-maximum-crossing-number/NickPlaysCrypto-1) · [Earlier shifted blocks at 1,024 leaves, candidate #1370](https://github.com/woud420/left-to-solve-biology/tree/902072dcf289ebe23971161c5a51d866562e17c9/evidence/tanglegram-maximum-crossing-number/woud420-6).

## Exact minimum

The checker counts the prefix boxes from the actual matching. Each box whose prefix lengths sum to twelve contains one match. This proves the matching is bijective. If the lengths sum to at most ten, the four child boxes have equal counts by grouping length-twelve boxes. If the lengths sum to twelve or more, the parent box has at most one match. The coefficient of a pair of lowest common ancestors is the product of the counts in the two diagonal child boxes minus the product for the other diagonal. In both ranges that coefficient vanishes. At length sum eleven the checker verifies that the two matches occupy the diagonal prescribed by \(h\).

Every choice of child flips gives signs on the ancestors. Its agreements minus crossings are the sum of the products of those signs and the coefficients. The twelve complementary-depth blocks involve disjoint ancestors, so their maxima add. For fixed row signs, optimize each column independently by taking its absolute score. The checker enumerates one representative of each row sign vector modulo simultaneous sign reversal for short depths at most four.

For \(A\otimes H_2\), the two row signs above a row of \(A\) are either equal or opposite. Their sum and difference are twice a pair of ternary entries with exactly one nonzero. For a support \(S\), let \(F(S)\) be the maximum of \(\lVert A^\top z\rVert_1\) over ternary vectors with support \(S\). The exact tensor-block maximum is \(2\max_S(F(S)+F(S^c))\). The checker enumerates all \(3^{16}\) ternary vectors by splitting each vector into two halves and adding their column scores. Each intermediate score has magnitude at most 16, and every absolute sum is at most 512. The NumPy integer types are exact throughout.

The six block maxima on one side of the depth pairing are \(2048,1024,768,560,424,320\), each occurring twice. Hence
\[
\operatorname{crt}(T)=\frac{\binom{4096}{2}-2(2048+1024+768+560+424+320)}2=4188136 .
\]
Run python3 -I run.py with Python 3.12 and NumPy. It prints both Newick trees and all matching indices, then the exact interval.

