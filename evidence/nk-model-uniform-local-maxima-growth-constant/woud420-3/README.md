# A scalar determinant, forty signed modes and the spectral tail for Gaussian adjacent K = 1

For the Gaussian two-site transfer operator the probability growth constant starts with
$$
 \lambda_0=0.57075918847484298893251779587782794474095555097162\ldots
$$
The submitted interval has width $10^{-398}$. The calculation actually isolates each of the first forty signed modes to width $10^{-1000}$. The shorter output keeps each decimal endpoint within the comparator's 400-character limit.

The main simplification is an oscillator scale at which the off-diagonal block is a **weighted partial sum**. A two-variable recursion gives the Fredholm determinant. It costs a linear number of arithmetic operations per spectral test. This also lets us describe the infinite sequence of eigenvalues.

* All nonzero eigenvalues are simple. In order of decreasing absolute value, indexed from zero, their signs alternate strictly starting with positive. Thus for **every** spectral truncation and **every** odd ring size the error has the sign of the first omitted mode.
* For $\rho=2-\sqrt3$, $R=\rho^2$, $g=\sqrt{1-R}/2$, put
  $$
    b_n=\frac{g\rho^n}{\sqrt\pi}\frac{\Gamma((n+1)/2)}{\Gamma(n/2+1)},
    \qquad L(x)=\sum_{k\ge1}\frac{kx^k}{1-x^k}.
  $$
  Then the individual high modes satisfy
  $$
    \lambda_n=(-1)^n b_n\left(1+\frac{L(R)-L(-\rho)/2}{n^2}+O(n^{-3})\right).
  $$
  In particular their magnitude ratio tends to $2-\sqrt3$. The correction follows from a partition expansion of the determinant.
* For the expected number $M_N$ of peaks on the $N$-site ring, $N\ge2$, one has
  $$
  \left|M_N-\sum_{j=0}^{39}(2\lambda_j)^N\right|<(1.66\cdot10^{-24})^N .
  $$
  Here the powers use the true eigenvalues. Interval evaluation using their enclosures adds the corresponding rounding widths.

Run **python3 -I run.py** using only the Python standard library. The option **--all** prints the 40 signed rational brackets, numbered from one. No approximation library or numerical linear algebra is needed for replay. The analytic asymptotic is separate from the finite certificate.

## Model and earlier work

For a fixed binary state let the independent Gaussian table entries used by it be $X_i$, taken standard normal by rescaling. The change of bit $i$ resamples the two affected entries at distinct indices within their tables. Distinct flips at the focal state use distinct fresh entries even for overlapping windows. Thus the conditional probability of a local maximum is the cyclic product of $\Phi((X_i+X_{i+1})/\sqrt2)$ with $\Phi$ the standard Gaussian CDF. Integrating gives
$$
 M_N/2^N=\operatorname{tr}(T^N),\qquad
 (Tf)(x)=\int\Phi((x+y)/\sqrt2)f(y)\,d\gamma(y)
$$
on standard Gaussian probability measure $\gamma$. The kernel is real symmetric and square integrable. In particular
$\operatorname{tr}(T^2)=1/3$, because the CDF evaluated on a standard normal is uniform. The cyclic trace formula follows by kernel composition, or by taking the Hilbert–Schmidt inner product of $T$ and $T^{N-1}$. The strict ordering proved below shows that $\lambda_0$ is the required growth constant.

This is the probability normalization in the [problem](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant) and [adjacent transfer model of Hwang et al.](https://arxiv.org/abs/1708.06556). Earlier Gaussian enclosures include [PR 29](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/29), [my desk 1313](https://github.com/woud420/left-to-solve-biology/tree/bb1f2d59c743625c5e853b50b3f1ddd8af3681f2/evidence/nk-model-uniform-local-maxima-growth-constant/woud420-1) and [PR 276 by green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/276). Zjjj10 noted the parity structure in desk 1145. PR 276 certified the first two modes to about 120 places and established parity of the one-term error. Here we use a different Hermite scale, obtain the all-mode results above and give independent enclosures. This work concerns the random mathematical model.

## 1. Matrix with a partial-sum block

Use flat Lebesgue measure by multiplying functions by $w(x)=(2\pi)^{-1/4} e^{-x^2/4}$. The conjugated kernel is
$$
 K(x,y)=w(x)w(y)\Phi((x+y)/\sqrt2).
$$
Set $\alpha=\sqrt3/2$. Use the orthonormal oscillator basis
$$
 e_n(x)=(\alpha/\pi)^{1/4} e^{-\alpha x^2/2}
                 \operatorname{He}_n(\sqrt{2\alpha}\,x)/\sqrt{n!}.
$$
Here the probabilists' Hermite polynomials have generating function $\exp(zu-u^2/2)$. Orthonormality follows by integrating two such generating functions. Completeness follows because a function orthogonal to all basis elements has zero integral against their generating function for all complex $u$ by Gaussian domination, and Fourier uniqueness applies after multiplication by the Gaussian ground state.

Writing $\mathcal D=\partial_x+x/2$, we have
$$
 \mathcal D K(x,y)=\frac1{2\pi\sqrt2}e^{-(x^2+xy+y^2)/2},\qquad
 \mathcal D e_n=c\left(\sqrt n\,e_{n-1}-\rho\sqrt{n+1}\,e_{n+1}\right),
 \quad c=\frac{\alpha+1/2}{\sqrt{2\alpha}} .
$$
The first kernel has eigenvalues $\kappa(-\rho)^n$ on $e_n$, where $\kappa=1/(2\sqrt{\pi(1+\alpha)})$. To check this integrate against $e_0(y)\exp(\sqrt{2\alpha}\,yu-u^2/2)$. Completing the square gives $\kappa e_0(x)\exp(-\rho\sqrt{2\alpha}\,xu-\rho^2u^2/2)$. The basis differentiation identity follows from the same generating function. Coefficient comparisons can be made by integration by parts against each $e_n$, so no unbounded operator is applied to a formal series.

Define positive sequences by
$$
 G_0=A_0=1,\qquad
 \frac{G_i}{G_{i-1}}=\rho\sqrt{\frac{2i-1}{2i}},\qquad
 \frac{A_i}{A_{i-1}}=\rho\sqrt{\frac{2i}{2i+1}}\quad(i\ge1).
$$
The simultaneous reflection identity $K(x,y)+K(-x,-y)=w(x)w(y)$ gives the even-even block and zero odd-odd block. Indeed integration of the generating function against $w$ gives the ground overlap times $\exp(\rho u^2/2)$ with squared ground overlap $\sqrt{1-R}$. Consequently, in even then odd order,
$$
 T\ \simeq\ \begin{pmatrix}gGG^\top&V^\top\\V&0\end{pmatrix},
 \qquad V_{ij}=d A_i G_j\,\mathbf1_{j\le i},\qquad
 d^2=(\kappa/c)^2=\frac{\sqrt3 R}{\pi}.
$$
For the last formula compare coefficients in the differentiated kernel.
$$
 \sqrt{2i+1} V_{ij}-\rho\sqrt{2i} V_{i-1,j}
     =d R^j\,\mathbf1_{i=j}.
$$
Start with zero preceding row. The proposed entries solve this since $A_j G_j=R^j/\sqrt{2j+1}$. Absolute summability of all matrix entries follows from $G_i,A_i\le\rho^i$, proving trace class by summing rank-one operators.

## 2. Scalar equation and ordering

Compress both blocks to the first $m$ coordinates each, denoting the resulting operator by $T_m$. The same argument below works at infinite length. For a nonzero eigenvalue $1/t$ write the even vector as $x_i=G_i z_i$, and let $h_i=\sum_{j=0}^i G_j^2 z_j$. The odd coordinates must be $td A_i h_i$. The even equation then reads
$$
 z_i=tg h_{m-1}+t^2\sum_{k=i}^{m-1}d^2 A_k^2 h_k .
$$
Differences show that $z_0=0$ would force the whole vector to vanish. Normalize it to one and use
$$
 h_{-1}=0,\qquad z_0=1,\qquad
 h_i=h_{i-1}+G_i^2 z_i,\qquad z_{i+1}=z_i-t^2d^2 A_i^2 h_i .
$$
The last condition is
$$
              F_m(t):=z_m-tg h_{m-1}=0 .
$$
Conversely this condition reconstructs an eigenvector by summing backwards. For the infinite version replace the two terminal quantities by their limits. The updates are two triangular shears of determinant one. Their distances from identity are summable locally uniformly in complex $t$, by geometric decay. The products converge locally uniformly since partial products are bounded by the exponential of that sum, and their limit still has determinant one. Thus $F$ is entire, both sequences are bounded for each fixed $t$, and the reconstructed vectors are square summable. A terminal zero of $h$ at an eigenvalue would force a terminal zero of $z$ as well, contradicting invertibility.

This proves simplicity, since the eigenvector is determined by $z_0$ and the operators are self-adjoint. There are arbitrarily many positive and negative eigenvalues since each $V_m$ is invertible, and each finite form has inertia $(m,m)$ by completing the cross term. The same holds with the even rank-one term negated. Denote this latter operator by $T_-$. It is unitarily equivalent to $-T$ by changing the sign of the odd coordinates. Since $T-T_-$ is positive rank one, their positive eigenvalues interlace by the min-max principle, with those of $T$ first. They cannot have a common nonzero eigenvalue. Taking the inner product of the two eigenvectors against the operator difference would yield zero, whereas both have nonzero overlap with the even vector $G$ by the terminal $h$ condition. The inequalities are therefore strict. This gives the claimed ordering of the signed spectrum. For odd $N$ the alternating-series test now gives the sign of the error after any finite number of terms. For even $N$ all contributions are positive.

In finite dimension $F_m$ has degree at most $2m$, has constant coefficient one, and vanishes at all $2m$ distinct reciprocal eigenvalues. Hence it equals $\det(I-tT_m)$. The infinite version is the Fredholm determinant. For example, expand the finite determinants by principal minors. The sum of absolute values of order-$j$ principal minors is bounded by the $j$th elementary symmetric sum of the row norms by Hadamard's inequality, hence by the $j$th power of their sum divided by $j!$. The sum of row norms is finite by absolute summability. This proves convergence of the principal-minor expansion on every compact set. Alternatively the products of signed eigenvalue factors converge to the same function since the compressions converge in trace norm.

## 3. Direct certification of forty modes

In the finite sign tests the script uses the recurrence at two rational points inside each proposed eigenvalue interval, substituting $t=1/\lambda$. At decimal depth $p$ the proposed outer interval is
$$
 [a/10^p,(a+1)/10^p]
$$
with integer $a$ from **FLOORS**. The script tests signs after moving both endpoints inward by $10^{-p-6}$. These intervals avoid zero. Opposite strict signs imply an eigenvalue of the compression inside the smaller interval.

For $m=2p+80$ the operator-norm error is below $4(27/100)^m<10^{-p-6}$. Indeed the sum of squared geometric bounds over pairs with either index at least $m$ is at most $2R^m/(1-R)^2$ per block. Use the Hilbert–Schmidt norm, $g,d<1$ and $\rho<27/100$. The min-max principle therefore places a true eigenvalue in each outer interval. With $p=1000$ throughout, they are disjoint in magnitude. Using the smaller endpoint magnitudes $l_j$ the script verifies, after each prefix of length $k$,
$$
 0<1/3-\sum_{j<k} l_j^2<l_{k-1}^2 .
$$
This excludes any missing larger or repeated mode by the full Hilbert–Schmidt identity. At $k=40$ the residual sum of squares is below $(8.3\cdot10^{-25})^2$. The bound on $M_N$ follows by the $\ell^N$ versus $\ell^2$ inequality.

All operations in the sign tests are enclosures by integer pairs with denominator $10^{p+145}$. Integer square roots bound $\sqrt3$ and $\sqrt{1-R}$. For $\pi$ use $16\arctan(1/5)-4\arctan(1/239)$ with alternating series and the sign of the first omitted term once its size falls below a unit of the scale. The identity follows from the tangent addition law and the quadrant. Each step uses floor and ceiling division, choosing endpoints by the sign of the other factor when multiplying by a nonnegative interval. An unresolved sign aborts the calculation. Approximate roots only suggested the integer list. They are unnecessary for verifying it.

## 4. Positive coefficients after removing a periodic sign

In the notation at the start, $b_{2i}=gG_i^2$ and $b_{2i+1}=d^2 A_i^2/g$. Indeed $b_0=g$, $b_1=2g\rho/\pi=d^2/g$ by $1-R=2\sqrt3\rho$, and
$$
                b_{i+2}/b_i=R(i+1)/(i+2).
$$
With $\epsilon_n=(-1)^{n(n+1)/2}$ the determinant has the expansion
$$
 F(t)=\sum_{n\ge0}\epsilon_n a_n t^n,\quad
 a_n=\sum_{0\le s_0\le\cdots\le s_{n-1}}\ \prod_{i=0}^{n-1} b_{i+2s_i},\quad a_0=1 .
$$
To see this, store $(z_i,-tg h_{i-1})$. The first update adds $-t b_{2i}$ times the first coordinate to the second, the second adds $t b_{2i+1}$ times the new second to the first. Start at $(1,0)$ and sum the terminal coordinates. Each nonconstant term picks a strictly increasing subsequence of update indices, starting even and alternating parity, exactly $i+2s_i$. The signs multiply to $\epsilon_n$. This proves the finite expansion with indices below $2m$. Absolute summability of the $b_i$ justifies the limit.

Put $B_n=\prod_{i<n}b_i$, $C_n=a_n/B_n$. Then
$$
 C_n=C\left(1-\frac{L(R)}n+\frac{c_2}{n^2}+O(n^{-3})\right),
 \qquad C=\prod_{k\ge1}(1-R^k)^{-1}
$$
for a constant $c_2$. Here and below the asymptotic statements use $n\to\infty$. To prove this, reverse the shifts into a partition $\mu_\ell=s_{n-\ell}$, $1\le\ell\le n$, of size $M=\sum_\ell\mu_\ell$. Its contribution to $C_n$ is
$$
 R^M\prod_{\ell=1}^{n}\prod_{h=0}^{\mu_\ell-1}
           \left(1-\frac1{n+2-\ell+2h}\right).
$$
In particular $1\le C_n\le C$ by summing the geometric series for the multiplicity of each part. For $M\le n^{1/4}$ expand the product, writing $d_{\ell h}=2-\ell+2h$. The result is
$$
 1-M/n+\left(\sum_{\ell,h}d_{\ell h}+\binom M2\right)/n^2
      + O((1+M)^6/n^3).
$$
Indeed each $|d_{\ell h}|\le 2+3M$, so expanding each reciprocal has error $O((1+M)^2/n^3)$, and products of three or more deviations have sum bounded by $\sum_{j\ge3}(2M/n)^j/j!$. The displayed coefficients are independent of $n$ after dropping zero parts. The contribution of larger partitions, even with any fixed polynomial weight, is smaller than any inverse power of $n$, by convergence of the partition product at any $R'$ strictly between $R$ and one. Finally the weighted sum of $M R^M$ is $C L(R)$ by logarithmic differentiation. This proves the expansion.

## 5. Locating the individual high modes

Use the complex variable $v$ and substitute $t=(-1)^n v/b_n$. Divide $F(t)$ by its term of index $n$ and call the result $f_n(v)$. For $q=-\rho$ and $T_j=j(j-1)/2$ define
$$
             \Theta(v)=\sum_{j\in\mathbb Z}(-1)^j q^{T_j} v^j .
$$
On every compact annulus about zero the normalized expansion is
$$
 f_n(v)=\sum_{j\in\mathbb Z}(-1)^j q^{T_j}v^j
 \left[1-\frac{T_j}{2n}
  +\frac{(j^3-j)/12+T_j^2/8+jL(R)}{n^2}\right]+O(n^{-3}).
$$

Here are details of uniformity. Write $H(u)=\Gamma((u+1)/2)/\Gamma(u/2+1)$. It is decreasing for nonnegative real $u$ by the beta integral, since $H(u)=2\int_0^{\pi/2}\sin^u(x)\,dx/\sqrt\pi$. Therefore
$$
 \frac{B_{n+j}}{B_n b_n^j}\le\rho^{T_j}\qquad (j\ge-n).
$$
For negative $j$ this uses the reciprocal product at earlier indices. Since $1\le C_i\le C$, the terms with $|j|>n^{1/4}$ are negligible to every power of $1/n$, also for the bilateral approximating sum.

For $|j|\le n^{1/4}$ use Stirling's formula with remainder,
$$
 \log H(u)=-\tfrac12\log(u/2)-1/(4u)+O(u^{-3}).
$$
This follows by subtracting the expansions of the two log gamma functions through the $1/(12z)$ term. Summing $\log H(n+k)-\log H(n)$ from $k=0$ to $j-1$ (minus the reversed range for $j<0$) gives
$$
 -\frac{T_j}{2n}+\frac{j^3-j}{12 n^2}
       +O((1+|j|)^4/n^3)
$$
by summing $-k/(2n)+(k^2+k)/(4n^2)$. Exponentiation contributes the additional $T_j^2/8$ at second order. The ratio $C_{n+j}/C_n$ is $1+jL(R)/n^2+O((1+|j|)^2/n^3)$ by Section 4. All remainders after multiplication are bounded by $O((1+|j|)^8/n^3)$ times the Gaussian-decaying factor $\rho^{T_j}|v|^j$. This proves the formula, with derivative estimates on smaller annuli by Cauchy's formula.

Up to a nonzero constant,
$$
 \Theta(v)=(1-v)\prod_{k\ge1}(1-q^k v)(1-q^k/v).
$$
Indeed the product converges locally uniformly off zero and satisfies $P(qv)=-P(v)/v$. Comparing Laurent coefficients determines them up to a common factor, giving precisely the series, and the product is nonzero away from its listed roots. On the circles $|v|=\sqrt\rho$ and $|v|=1/\sqrt\rho$ its windings are zero and one. All factors with $k\ge1$ have winding zero on both. Thus for large $n$ the same windings hold for $f_n$, which has a pole of order $n$ at zero. The argument principle counts $n$ zeros inside the smaller circle and $n+1$ inside the larger. The intervening zero $v_n$ tends to the simple zero 1 and corresponds to $\lambda_n$ with zero-based indexing.

For clarity the argument counts the reciprocals with their correct multiplicities. The finite $F_m$ have only simple real roots. At any zero of their locally uniform limit, a small disk containing no other limit root contains, for large $m$, as many roots of $F_m$ as its multiplicity. Norm convergence and min-max convergence of the ordered positive and negative eigenvalues imply that this number is one, since every nonzero limit eigenvalue is simple. Small eigenvalues cannot contribute to a bounded disk of reciprocals.

At $v=1$ the terms involving $T_j$ or $T_j^2$ cancel in pairs $j,1-j$. The product also gives
$$
 \Theta''(1)=0,\quad
 \frac{\Theta'''(1)}{\Theta'(1)}
      =-6\sum_{k\ge1}\frac{q^k}{(1-q^k)^2}=-6L(q).
$$
For the last equality expand each denominator and interchange the two absolutely convergent sums. Since $j^3-j=j(j-1)(j-2)+3j(j-1)$, we obtain
$$
 f_n(1)/\Theta'(1)=\big(L(R)-L(q)/2\big)/n^2+O(n^{-3}).
$$
The derivative at one is $\Theta'(1)+O(n^{-1})$, with uniformly bounded second derivatives nearby. A Taylor expansion about one gives $v_n=1-(L(R)-L(q)/2)/n^2+O(n^{-3})$. Taking $\lambda_n=(-1)^n b_n/v_n$ proves the stated asymptotic.

