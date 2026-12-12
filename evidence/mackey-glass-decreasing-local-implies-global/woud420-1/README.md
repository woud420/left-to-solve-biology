# Global stability at the critical delay and a uniform decay bound

Consider the scalar equation in [Liz and Röst, Example 2 and Conjecture 1(a)](https://www.math.u-szeged.hu/~rost/papers/Rost2010NORWALiz.pdf),
$$
 x'(t)=-x(t)+\frac{2}{1+x(t-\tau)^{20}},
 \quad \omega=\sqrt{99},\qquad T=\frac{\arccos(-1/10)}{\omega}.
$$

**Result.** For $0\le\tau\le T$, every continuous nonnegative initial history converges to 1. This includes equality, where the linearization has imaginary roots. In the history supremum norm the equilibrium is stable uniformly in the delay. If $A=\|x_0-1\|_\infty$ is sufficiently small, then
$$
 \|x_t-1\|_\infty\le
 \frac{C A}{\sqrt{1+t A^2}}\exp[-c(T-\tau)t]\qquad (t\ge0) .             \tag{1}
$$
The constants are independent of the delay and history. For bounded sets of initial data the same estimate holds with a set-dependent prefactor. On an open interval immediately to the right of $T$, every delay admits a nonconstant positive periodic solution. In particular the largest endpoint of an interval of global attractivity starting at zero is **exactly** $T$. The replay certifies an enclosure of this endpoint with width $10^{-40}$.

This develops [jaykobdetar's PR 93](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93), which addresses strict delays. I use its frequency inequality and a modification of its excursion estimate. To reach equality I estimate general trajectories directly, using a half-period translation, time cutoffs and a pair of critical Fourier modes. The argument also gives (1) and a sharpness result by the implicit function theorem. No periodic-orbit reduction or local stability assumption is needed for convergence. All results are about the specified dimensionless mathematical equation.

## 1. A forward band for general solutions

Write $y=x-1$, $g(u)=2/(1+(1+u)^{20})-1$ and $R(u)=g(u)+10u$. The solution exists globally by the method of steps (ordinary scalar ODE at zero delay). Positivity of the input preserves nonnegativity and $0\le x(t)\le 2+x(0)e^{-t}$. Eventually $|y|\le2$, with entry time bounded on bounded sets.

The program verifies that eventually $|y|\le a=3/50$. Here and throughout, eventually means at every later time. Suppose $|y|\le B\le2$ from time $S$. Consider a positive excursion of $v=\sigma y$ with $\sigma\in\{-1,1\}$, and define $h(z)=\sigma g(-\sigma z)$. It is increasing on the relevant domain and nonnegative for $z\ge0$. Let $c=h(B)$ if $B<1$, and use $c=1$ otherwise. Always $v'+v\le c$ from $S+\tau$.

Translate a zero at time $u\ge S+2\tau$ to the origin. Integrating up to that zero gives
$$
 v(-s)\ge-\min(B,c(e^s-1)),\qquad 0\le s\le\tau.
$$
For the subsequent positive excursion,
$$
 v'(t)+v(t)\le h\big(\min(B,c(e^{b-t}-1))\big)
       \quad(0\le t\le\tau),\qquad b=21/125>T .
$$
The argument of $h$ is below one. After that first delay the forcing is nonpositive for as long as this excursion continues. The same observation handles $\tau=0$. The right side above decreases on $[0,b]$. The checker uses 512 cells and upper bounds the solution starting from zero using constant forcing at each left endpoint. On a cell it is monotone toward that constant, so endpoints cover the full cell. Write $m(B)$ for the larger of the two computed bounds.

If at a time $t\ge S+7$ there has been no zero since $S+2\tau$, the absolute value has decayed at least exponentially from $S+3\tau$, so is at most $2 e^{-6}<a$. Otherwise apply the excursion bound after the last zero. Thus each step replaces $B$ by $\max(a,m(B))$ after seven units. From 2 the program reaches $a$ after eight steps and proves $m(a)<a$.

There is also a uniform small neighborhood of the initial equilibrium history from which $|y|\le a$ for **all** future times. The equation and a Lipschitz bound on $g$ give $\sup_{[-\tau,3b]}|y|\le C A$ by Gronwall. Take $C A<a$. At a hypothetical first hit of $a$ in absolute value later, either there was a zero after $2\tau$ and the excursion bound gives at most $m(a)$, or there was none and the absolute value has been decreasing since $3\tau$. Both are impossible. The excursion calculation only uses bounds up to the proposed first hit.

## 2. Three inequalities for the cutoff argument

The nonlinear bounds on $[-a,a]$ checked by the program are
$$
 |R(y)|\le22 y^2,\qquad yR(y)\ge 5y^3+260y^4.                           \tag{2}
$$
For the linear operator
$$
 (\mathcal B_\tau v)(t)=10v(t)+v'(t+\tau)+v(t+\tau)
$$
the Fourier symbol with modes $e^{iwt}$ is $B=10+E$ with $E=e^{iw\tau}(1+iw)$. Set $j=3/(1+100T)$ and $\delta=T-\tau$. The multiplier of PR 93 satisfies
$$
 Q=|B|^2+jw\operatorname{Im}B-3\operatorname{Re}B
  =71+w^2+17\operatorname{Re}E+jw\operatorname{Im}E
  \ \ge c_0\delta                                                        \tag{3}
$$
with an absolute $c_0>0$.

Here is the verification. Take $w\ge0$ by symmetry. From $w=41/4$ onward, the squared leading term $(71+w^2)^2$ exceeds $(1+w^2)(289+j^2w^2)$. The difference and its derivative in $w^2$ are positive at the cutoff and it is a convex quadratic. This gives a positive uniform lower bound on $Q$ there by the phase envelope and growth at infinity. Below the cutoff the phase term is a positive multiple of
$$
 \cos(\arctan w+w\tau-\arctan(jw/17)).
$$
The angle is nonnegative. At delay $T$ it is strictly increasing in $w$ since $T>j/17$. At the cutoff it is below $2\pi$, and $17\operatorname{Im}E-jw\operatorname{Re}E>0$ there, so it is below $\pi$. The worst delay on this whole range is therefore $T$.

At $T$ the interval calculation gives $Q>0$ on $[0,19/2]$ and $\partial_w^2 Q>0$ on $[19/2,41/4]$. At $w=\omega$, $E=-10$ and $\partial_w E=-\omega/10-i(1/10+10T)$, giving $Q=\partial_w Q=0$. Hence this is the sole nonnegative-frequency zero, at delay $T$ only. There $\partial_\tau Q=-10j\omega^2<0$. In a neighborhood use this strict derivative bound and $Q(w,T)\ge0$ to obtain (3). The remaining compact portion has positive minimum.

The third inequality uses a shift by $p=\pi/\omega$. With $S_p v(t)=v(t-p)$, for every real $v\in H^1(\mathbb R)$,
$$
 \|(I+S_p)v\|_2\le \tfrac7{20}\|\mathcal B_\tau v\|_2.                  \tag{4}
$$
Indeed $|1+e^{-iwp}|\le p\,||w|-\omega|$. Also $|B|\ge|\sqrt{1+w^2}-10|\ge (9/\omega)||w|-\omega|$, the last inequality by the increasing secant slopes of $\sqrt{1+w^2}$ on $w\ge0$. The ratio is at most $\pi/9<7/20$, proving (4) by Plancherel. The shift eliminates the critical modes without placing any restriction on the spectrum of the trajectory.

## 3. Fourth-power summability, including at equality

Start the clock at any time with the whole future in the band. In particular we may start at time zero for sufficiently small initial data. Let $L>2$ and form a real $H^1$ function $v$ equal to $y$ on $[0,L]$, extended by straight segments down to zero at $-1$ and $L+1$, and zero beyond. Put
$$
 A_0=\sup_{[-\tau,0]}|y|,\quad A_L=\sup_{[L-2,L]}|y|,\quad
 H=A_0+A_L,\quad I_4=\int_{\mathbb R}v^4.
$$
We use this construction with $A_0\le a$. The error $e=\mathcal B_\tau v-R(v)$ vanishes on $[0,L-\tau]$. It is supported on two bounded end regions, $[-1-\tau,0]$ and $[L-\tau,L+1]$. On the first, $v,v',e$ are bounded almost everywhere by $C A_0$, and on the second by $C A_L$, by the equation, the linear ramps and the finite-time Gronwall bound. In particular $\|e\|_2\le CH$.

Write $u=S_p v$. Since the two cubic integrals coincide, (4) and Hölder give
$$
 2\left|\int v^3\right|
  \le \|v+u\|_2\|v^2-vu+u^2\|_2
  \le 3\cdot\tfrac7{20}\,(22\sqrt{I_4}+CH)\sqrt{I_4}.
$$
Apply Plancherel to (3). Its mixed term is $j\int (\mathcal B_\tau v)v'$ because the real part of $B\overline{iw}$ is $w\operatorname{Im}B$. Since $\int R(v)v'=0$ by a primitive, (2) gives
$$
 c_0\delta \|v\|_2^2
 \le \|\mathcal B_\tau v\|_2^2
     +j\int(\mathcal B_\tau v)v'-3\int v\mathcal B_\tau v
 \le 22^2 I_4-3\int v R(v)+ C H^2 .
$$
Every cross term containing $e$ is controlled on its two support regions. By the cubic bound the net coefficient saved on $I_4$ is
$$
 3(260-5\cdot\tfrac32\cdot\tfrac7{20}\cdot22)-22^2=491/4>0.
$$
Absorbing $C H\sqrt{I_4}$ by Young's inequality proves
$$
 I_4+\delta\|v\|_2^2+\|\mathcal B_\tau v\|_2^2+\|(I+S_p)v\|_2^2
       \le C (A_0^2+A_L^2).                                             \tag{5}
$$
The last two terms use (2) and (4) once more.

Since $A_L$ is bounded, the integral of $y^4$ over the half-line is finite. The derivative is bounded, so $y(t)\to0$ and $A_L\to0$. This already proves global attraction through equality. Let $v$ now denote the extension with just the initial ramp followed by the entire trajectory. Passing to the limit in (5) by Fatou gives the bound $C A_0^2$ on its left side. For subsequent Fourier estimates we first use the finite cutoffs, then take limits. This avoids assuming square integrability of $y$ at the endpoint.

## 4. Uniform stability in the history norm

Take $A=A_0$ sufficiently small as in section 1. First, $\|v\|_4^4+\|v'\|_4^4\le C A^2$ by (5) and the equation, including the short initial history in the derivative estimate. Thus $U=\|v\|_\infty\le C\sqrt A$ by the one-dimensional Sobolev inequality. We improve this to $C A$.

### Separating the critical frequencies

Use the fixed critical parameters even when $\tau<T$. Let $k=1+i\omega$ and define
$$
 z(t)=v(t)+k\int_0^T e^{i\omega s}v(t-s)\,ds,\qquad d=\frac1{1+kT}.
$$
Then $\|z\|_\infty\le C U$, $\|z\|_4\le C\|v\|_4$ and
$\|(I+S_p)z\|_2\le C A$. Differentiation and $ke^{i\omega T}=-10$ give
$$
 z'=i\omega z+v'+v+10v(t-T).                                            \tag{6}
$$
We claim
$$
 \|v-2\operatorname{Re}(dz)\|_\infty\le C A.                             \tag{7}
$$
For a finite cutoff the multiplier $Z(w)$ from $v$ to $z$ is smooth and bounded, with $Z(\omega)=1+kT$ by the integral and $Z(-\omega)=0$ by (6). Hence
$D(w)=1-dZ(w)-\overline{dZ(-w)}$ vanishes at both critical frequencies. On any bounded frequency range its magnitude is bounded by a constant times the distance to those two points, while at large frequencies it is bounded. Thus
$$
 \sqrt{1+w^2}|D(w)|\le C|\sqrt{1+w^2}-10|\le C |B|.
$$
By Plancherel and the $H^1$ supremum bound we obtain (7) for finite cutoffs with $C(A+A_L)$, and then for the half-line extension by taking $L$ to infinity at each time.

### Controlling the critical component

Integrate the derivative of $|z|^2$ from $T$ to any $t\ge T$. By (6) it is twice the real part of
$$
 \bar z(t)\{R(v(t-\tau))+10[v(t-T)-v(t-\tau)]\}.
$$
For $\delta>0$, (5) and the equation give
$\delta(\|v\|_2^2+\|v'\|_2^2+\|z\|_2^2)\le C A^2$. Therefore the integral of the term with the difference of delays is bounded by $C\delta\|z\|_2\|v'\|_2\le C A^2$. At equality that term vanishes identically.

Write $u(t)=v(t-\tau)$. In $R(u)=5u^2+O(|u|^3)$ the cubic error costs at most $C\|z\|_4\|u\|_4^3\le C A^2$. For the remaining integral put $f=\bar z u^2$. On the whole line,
$$
 \|f+S_p f\|_1
 \le \|(I+S_p)z\|_2\|u\|_4^2
    +2\|z\|_4\|u\|_4\|(I+S_p)u\|_2
 \le C A^2 .
$$
This follows by adding and subtracting $(S_p\bar z)u^2$. The integrals of $f$ and $S_p f$ over $[T,t]$ differ by at most $2p\|f\|_\infty\le C U^3$. Thus $|\int_T^t f|\le C(A^2+U^3)$. Since $|z(T)|\le CA$ by the finite-time estimate, we have
$$
 \sup_{t\ge T}|z(t)|^2\le C(A^2+U^3).
$$
Together with (7) and the finite-time estimate up to $T$, this gives $U^2\le C(A^2+U^3)$. As $U\le C\sqrt A$, the cubic term can be absorbed for small enough $A$, independently of $\tau$. This proves the uniform bound $U\le C A$.

## 5. Rate of approach

Both the uniform stability bound and (5) restart at any time with a sufficiently small history. Let $C_1\ge1$ be a uniform stability constant. A history bounded by $a_0$ sufficiently small has future history norms bounded by $C_1 a_0$ and
$$
 \int_0^\infty \big(|y|^4+\delta |y|^2\big)\,dt\le C a_0^2 .
$$
On each unit interval starting at an integer $l\ge1$, the supremum to power $m=2$ or $4$ is bounded by $C\int_{l-1}^{l+1}|y|^m$ by the one-dimensional Sobolev inequality and the equation. Consequently the sum over these intervals of the fourth powers of their suprema plus $\delta$ times the squares is at most $C a_0^2$. In at most $C/(a_0^2+\delta)$ time, one such interval must have supremum at most $a_0/(2 C_1)$, since every failing interval costs at least $c a_0^2(a_0^2+\delta)$. Its right endpoint has a history no larger than this bound since $T<1$. All future histories have norm at most $a_0/2$.

Restart with successive bounds $a_l=2^{-l} A$. The elapsed time to achieve the $l$th bound is at most $C\sum_{i<l}1/(a_i^2+\delta)$. Bounding the sum by $C 4^l/A^2$ gives $\|x_t-1\|\le C A/\sqrt{1+t A^2}$. Bounding it instead by $l/\delta$ gives $\|x_t-1\|\le C A e^{-c\delta t}$ if $\delta>0$. Using the first bound for half the time and restarting the second for the remaining half gives (1), after reducing the initial radius if needed. The zero history deviation gives the constant solution.

For histories in any bounded set we reach the band after a uniformly bounded time by section 1. Once the band includes the entire history, (5) gives a uniform bound on the remaining fourth-power integral. The same unit-interval argument therefore reaches the small stability neighborhood in uniformly bounded additional time. This gives (1) with a prefactor depending on the bounded set, using the already proved small-data version near $A=0$.

## 6. Why the threshold cannot be increased

Here is a local construction of nonconstant periodic solutions immediately to the right. Use real $2\pi$-periodic function spaces. Seek
$$
 y(t)=\rho u(\Omega t),\qquad u(\theta)=\cos\theta+v(\theta),
$$
where $v\in H^1$ has both first Fourier coefficients zero. With $\xi=\Omega\tau$ solve in $L^2$
$$
 \Omega u'+u-\rho^{-1}g(\rho u(\,\cdot-\xi))=0.
$$
At $\rho=0$ extend the quotient by $-10u(\cdot-\xi)$. This map is continuously differentiable from the indicated variables into $L^2$ near $(v,\Omega,\xi,\rho)=(0,\omega,\omega T,0)$, which is a zero. Indeed the scalar quotient is smooth at zero by the integral of $g'$. The unshifted composition is smooth in $H^1$ locally by the product rule and boundedness in one dimension. Translation is continuously differentiable as a joint map $H^1\times\mathbb R\to L^2$, with derivative in the phase equal to the translated negative derivative. Continuity in operator norm for the function derivative follows from $\|S_h-I\|_{H^1\to L^2}\le |h|$.

The linearization in $v$ has Fourier multipliers $1+il\omega+10e^{-il\omega T}$ off the first modes $l=\pm1$. They are nonzero by the modulus condition, and their magnitudes grow linearly, giving a bounded inverse from the corresponding $L^2$ subspace to $H^1$. The two derivatives in $\Omega,\xi$ supply $-\sin\theta$ and $10\sin(\theta-\omega T)$, which span the first modes. The implicit function theorem now gives a continuous local branch parametrized by $\rho$. The solutions are classical since the equation gives a continuous derivative. For small $\rho>0$ they are nonconstant and $1+y$ stays positive. By sections 1–3 their delays must be strictly above $T$. The continuous function $\xi(\rho)/\Omega(\rho)$ takes the value $T$ at zero, so its range contains an interval immediately to the right. This proves sharpness without assuming that linear instability alone prevents convergence of all initial histories.

## 7. Exact replay

Run `python3 -I run.py` with the Python standard library and assertions enabled. The program verifies the following reductions.

* The excursion computation uses scale $10^{20}$ and rounds up at every step. For a cell width $h=b/512$ use $e^h\le 1/(1-h)$ to bound the exponential powers. For a constant forcing $H$ the endpoint is $y+(H-y)(1-e^{-h})$. For upper inputs use $h$ for the final factor if $H\ge y$ and $h/(1+h)$ otherwise. The exact endpoint is increasing in both inputs, so the rounded update is an upper bound. All feedback values are evaluated by integer powers and directed division.
* For (2) multiply by $1+(1+y)^{20}$ and cancel $y^2$ in $R$ and $y^3$ in $R-5y^2$. The reduced inequalities use interval Horner evaluation over 120 cells, including zero. The half-period constant uses $\pi<3.15$, checked by an upper alternating cosine sum at $3.15/2$.
* The bracket of $T$ uses integer square roots and Taylor's theorem for cosine through degree 52, with remainder at most $|x|^{53}/53!$. Cosine decreases on the tested range. The frequency grid has step $1/512$. With $u=17+jw^2$, $v=j-17$, $C=\cos(wT)$ and $S=\sin(wT)$, evaluate
$$
 Q=71+w^2+uC+vwS,\qquad
 Q''=2+(2j+2vT-uT^2)C-(4jT+vT^2)wS.
$$
  Sine and cosine are enclosed by Taylor polynomials through degrees 27 and 26 on arguments in $[0,2]$. Both remainders are at most $2^{27}/27!$. Interval arithmetic uses unbounded integers with outward rounding after products, and exact fractions for the scalar comparisons. The inequalities cover full cells, including their ends.

The printed interval encloses $T$ itself. The code checks numerical inequalities. The reduction, stability, rate and sharpness arguments above require mathematical review. The result concerns only this scalar equation. Developed with OpenAI Codex. Credit to jaykobdetar for the multiplier, the initial excursion approach, and the motivation for controlling a cubic integral in [PR 93](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/93). This write-up and the new implementation are shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

