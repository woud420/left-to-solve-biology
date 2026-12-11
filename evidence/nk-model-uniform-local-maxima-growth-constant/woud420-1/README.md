# A rational enclosure of the Gaussian adjacent NK growth constant

For Gaussian fitness contributions in the adjacent \(K=1\) model, the per-locus probability growth rate lies in
\[
[0.570759188474842988929,\;0.570759188474842988941].
\]
The width is \(1.2\times10^{-20}\). The normalization is the probability that a fixed state is a local maximum, before multiplication by the number \(2^N\) of states. This tightens the Gaussian interval in PR #29. [Earlier interval](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/29) · [Hwang et al., adjacent transfer operator](https://arxiv.org/abs/1708.06556).

## Transfer operator and coefficients

Use standard Gaussian probability measure \(\gamma\) and its cumulative distribution function \(\Phi\). The integral operator on \(L^2(\gamma)\) has kernel \(f((x+y)/\sqrt{2})\), where \(f=\Phi\). Conditioned on the Gaussian fitness values at the focal genotype, each one-locus flip compares the sum of the two affected values with an independent sum of two standard Gaussians. For a cyclic sequence the product of the resulting probabilities is the trace integral of successive applications of this operator. This is the Gaussian \(K=1\) operator in the problem. It is self-adjoint and Hilbert–Schmidt, with a strictly positive kernel. The nonnegative Perron eigenvalue is the largest eigenvalue and gives the exponential growth rate. Strict kernel positivity separates it in modulus from the negative spectrum. [Transfer operator source](https://arxiv.org/abs/1708.06556).

Let \(\mathrm{He}_j\) denote the probabilists' Hermite polynomial, with squared norm \(j!\) under \(\gamma\). For a standard Gaussian \(Z\), integration by parts gives \(\mathbb E[f(Z)\mathrm{He}_n(Z)]=\mathbb E[f^{(n)}(Z)]\). For \(n=2k+1\) one obtains
\[
\mathbb E[f(Z)\mathrm{He}_{2k+1}(Z)]
=\frac{(-1)^k(2k)!}{2\sqrt{\pi}\,4^k k!}.
\]
Indeed \(\Phi^{(2k+1)}(z)=\mathrm{He}_{2k}(z)\Phi'(z)\), and completing the square in the Hermite generating function gives \(\mathbb E[\Phi'(Z)e^{tZ-t^2/2}]=e^{-t^2/4}/(2\sqrt{\pi})\). The degree-zero coefficient is \(1/2\), and every positive even-degree coefficient vanishes by reflection.

Apply the Hermite addition identity at \((x+y)/\sqrt2\). In the unnormalized product basis, the inner product of \(\mathrm{He}_i\) with \(T\mathrm{He}_j\) is \(1/2\) for \(i=j=0\), zero at positive even \(i+j\), and
\[
\frac{1}{2\sqrt{2\pi}}\,
    \frac{(-1)^k(2k)!}{8^k k!},\qquad i+j=2k+1.
\]
The separate norm factors \(i!\) and \(j!\) cancel the binomial coefficient from the addition identity.

## Full-domain tail and finite spectral test

Retain total Hermite degrees \(0,1,3,\ldots,2m-1\), with \(m=70\). The squared norm of the discarded coefficient at total degree \(2k+1\) is \(\binom{2k}{k}/(4\pi\,16^k(2k+1))\), since \((X+Y)/\sqrt2\) is standard Gaussian under the product measure. Using \(\binom{2k}{k}\le4^k\) and summing the geometric series bounds the squared Hilbert–Schmidt norm of the discarded kernel by \(4^{-m}\). The Rayleigh quotient therefore moves by at most \(2^{-m}\). This bound covers the entire Gaussian domain.

The finite Gram matrix of the Hermite basis is diagonal with factorial entries. The finite operator matrix has one even-even entry \(1/2\), an all-zero odd-odd block, and the even-odd block \(R/(2\sqrt{2\pi})\) from the factorial formula. For \(s>0\), eliminate the positive odd block from \(sD-T\). Multiplying its Schur complement by \(s\) gives
\[
s^2 D_{\rm even}-\tfrac{s}{2}e_0e_0^\top
       -\frac{1}{8\pi}R D_{\rm odd}^{-1}R^\top.
\]
The last Gram matrix is positive semidefinite. Using an exact upper bound on \(\pi\) in the lower spectral test gives the larger Schur matrix. A strictly negative pivot after positive preceding pivots proves a negative direction even for this larger matrix. Using an exact lower bound on \(\pi\) in the upper spectral test gives the smaller Schur matrix. Positive pivots prove it is positive definite. The checker obtains both rational bounds for \(\pi\) from Machin's identity and the alternating arctangent series.

The checker clears denominators and uses fraction-free symmetric elimination. It then expands the two finite spectral endpoints by \(2^{-70}\) and checks that the published decimal interval contains them. All arithmetic used by the certificate is integer or rational. Run python3 -I run.py with Python 3.12 to replay it. The reflection structure was also noted by Zjjj10 in desk note #1145.
