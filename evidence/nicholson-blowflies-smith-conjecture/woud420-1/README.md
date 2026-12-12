# A sector certificate of area greater than 1.29104 for the Smith gap

I certify **249,967** closed rational rectangles of positive area on which the positive equilibrium of Nicholson's scalar equation attracts every positive solution. The areas add without overlap of interiors to
$$
 1.2910490878287566679806286484551555270580628961937410188584597185779962670661013627336159.
$$
The interval is this area in the $(c,\tau)$ plane. All rectangles are strictly inside the specified gap. Their total exceeds the reported union area $1.27976843318722947372421$ of [PR 185](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/185) and [PR 191](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/191). Consequently this certificate adds at least 0.01128 of new area even if that whole union were covered. I do not add previous areas into the claim.

The proof uses the published Popov criterion and the eventual bound of Liz and Röst, as in TheBeems' PR 191. The new calculation makes one frequency check for **all** positive sector endpoints $k>1$ at their respective linear critical delays. A tangent construction supplies the exact maximum feedback ratio as a function of its contact point. This permits a fine rational cover up to large delays, with no search for separate multipliers on individual boxes.

Run `python3 -I run.py` with assertions enabled. Only the standard library is needed. For the full list pass `--boxes`. The lines consisting of four integers give the left, right, lower and upper endpoints in units of $10^{-44}$. Their SHA-256, including one LF after each line, is `7e32b4eeef6f8d3e6e0bc0d321c77042b6fbcf11cf021ac69f3d967ac8a1a32a`. The verifier regenerates every row and sums its integer area. The digest is only for comparison.

## 1. Published criteria and their hypotheses

Put $K=1+c$, $f(x)=xe^{K-x}$. We consider $x'=-x+f(x(t-\tau))$, with positive initial data, and $1<c\le1.731$. The function $f$ is nonnegative on the positive half-line, vanishes at zero with derivative $e^K>1$, increases to its sole maximum at 1 with strictly negative second derivative up to that point, and then decreases. Its positive fixed point $K$ exceeds 1. By [Liz and Röst, Lemma 7 and Corollary 9](https://arxiv.org/pdf/0807.3022#page=7), the limiting interval of any positive solution lies in $[G(G(1)),G(1)]$, where
$$
 G(z)=e^{-\tau}K+(1-e^{-\tau})f(z).
$$
In particular $G(1)\in[K,f(1)]$ and $G(G(1))\ge f(f(1))=\exp(2c+1-e^c)$. The program checks
$$
 f(f(1))>b,\qquad f(b)>K
$$
with $b=1/2$ for $1\le c\le1.55$ and $b=3/10$ for $1.55\le c\le1.731$. It uses the right endpoint in the first test since $2-e^c<0$, and the left in the second since $f(b)/K$ increases. Thus all late values exceed $b$.

In the shifted variable $y=x-K$, set $W(y)=K-f(K+y)$ for $y\ge b-K$ and extend by the line through the origin and the left endpoint for $y<b-K$. Then $W$ is continuous and Lipschitz. Unimodality and the two tests give $y W(y)\ge0$. The next section verifies $yW(y)\le k y^2$ everywhere for an explicit $k>1$ for each rectangle.

Use [Wigren (2016), Lemma 2 and Fig. 4](https://doi.org/10.1049/iet-cta.2015.0580), the Popov criterion of Vidyasagar, Theorem 6.7.63. The convolution kernel is
$$
 g(t)=\mathbf1_{t\ge\tau}\,e^{-(t-\tau)},\qquad
 \widehat g(s)=e^{-s\tau}/(1+s).
$$
It is causal and integrable. Its distributional derivative is a unit mass at $\tau$ minus $g$. Both belong to the required convolution algebra. In the negative feedback equation $v=u_2+g*(u_1-W(v))$ take $u_1=0$. To see that the starting transient satisfies the input assumptions, restart sufficiently late so the solution is twice continuously differentiable and already in the stated range. Set $v(t)=\chi(t)y(t)$ with a smooth cutoff zero near 0 and one after time 1, and take $u_2=v+g*W(v)$. This is a valid choice of input for the given trajectory. It vanishes near zero. On compact intervals it and its first two weak derivatives are square integrable by the Lipschitz bound and the kernel derivative. From $t\ge1+\tau$, the differential equation gives $u_2'=-u_2$, so the same holds on the full half-line. The delay and Lipschitz condition give well-posedness by steps.

The frequency test in the published theorem is a **strict positive uniform margin** for
$$
 1/k+\operatorname{Re}\big[(1+irw)\widehat g(iw)\big],\qquad w\ge0,
$$
for some $r\ge0$. Sections 3 and 4 check this test. The theorem then gives $v\in L^2$. The original solution and derivative are eventually bounded by the limiting interval and equation, so $v$ is uniformly continuous. Hence $v$ tends to zero, proving the desired convergence.

## 2. The exact sector via its tangent

For $y>0$ the ratio $W(y)/y$ is the average of $(c+t)e^{-t}$ on $[0,y]$, at most $c$. For $y=-z<0$ on the physical branch the ratio is
$$
 \frac{(1+c-z)e^z-(1+c)}{z}=\frac1z\int_0^z(c-t)e^t\,dt .
$$
It increases with $c$ at fixed $z$. For $u>0$ define
$$
 D_u=\frac{e^{-u}-1+u}{u^2},\quad c_u=D_u^{-1}-1,\quad k_u=(c_u-u)e^u .
$$
At $c=c_u$, $z=u$ gives equality of the last average and its endpoint integrand, by substitution. The checker ensures $1<c_u$, $c_u-1<u<c_u$. The integrand increases until $c_u-1$ and decreases strictly thereafter. Thus its average increases up to $u$ and decreases thereafter. Indeed the sign of the derivative of the average is the sign of $z$ times the integrand at $z$ minus its integral, and the derivative of this difference is $z$ times the derivative of the integrand. Hence $k_u$ bounds the sector for all $c\le c_u$ in the specified range, including the linear extension. The checker rounds $c_u$ down to the right edge of each rectangle and $k_u$ up to its sector bound $k$.

## 3. A single finite cover of the Popov inequalities

Write
$$
 T(k)=\frac{\arccos(-1/k)}{\sqrt{k^2-1}},\qquad k>1 .
$$
It decreases continuously from infinity to zero. For any $0<\tau<T(k)$ choose $h>k$ with $\tau=T(h)$, and put
$$
 a=\sqrt{h^2-1},\quad \theta=\pi-\arctan a,\quad
 r=\frac{a}{a+h^2\theta},\quad w=a y.
$$
At this delay it suffices to prove the non-strict frequency inequality with $1/h$ in place of $1/k$. Replacing it by $1/k$ then gives uniform margin $1/k-1/h>0$. On multiplying through by $1+w^2$ the required non-strict inequality is
$$
 N(y)=\frac{1+a^2y^2}{h}+(1+r a^2 y^2)\cos(\theta y)
             -(1-r)a y\sin(\theta y)\ge0 .
$$
There is an exact double contact at $y=1$. Indeed $\cos\theta=-1/h$, $\sin\theta=a/h$. Substitution gives $N(1)=0$ and
$h N'(1)=a^2(1-r)-r a h^2\theta=0$.
The finite inequalities verifying $N$ are given below. This normalization keeps the double zero at a fixed point even as the delay varies over the entire positive axis.

For the tail, the modulus of $(1+irw)\widehat g(iw)$ is $\sqrt{(1+r^2 w^2)/(1+w^2)}$. Thus
$$
 (1-r^2h^2)y^2>1
$$
is sufficient. On a bounded interval, $N>0$ below a splitting point and $N''>0$ from there to the tail suffice by the double contact. In evaluating
$$
 P(y)=J_0+J_2 y^2+(U_0+B y^2)\cos(\theta y)+V y\sin(\theta y)
$$
the second derivative used is
$$
 2J_2+[2B+2V\theta-(U_0+B y^2)\theta^2]\cos(\theta y)
 -(4B\theta+V\theta^2)y\sin(\theta y).
$$

### Low and moderate gains

For $a\in[0,2]$ check $N>0$ on $0\le y\le3/4$ and $N''>0$ on $3/4\le y\le6/5$. Use 160 equal cells in $a$ and intervals of length $1/100$ in $y$. The checker uses $J_2=a^2/h$, $U_0=1$, $B=r a^2$, $V=(r-1)a$. It also checks $36(1-r^2 h^2)>25$ in every $a$ cell. The closed $a=0$ endpoint is just a convenient continuous extension.

### Large gains

For $a\ge2$ use $t=1/a\in[0,1/2]$, $H=\sqrt{1+t^2}$, $\theta=\pi/2+\arctan t$, $\rho=1/(t+H^2\theta)$. Then $h=aH$, $r=t\rho$ and
$$
 N(y)/a=(t^2+y^2)/H+(t+\rho y^2)\cos(\theta y)
                 -(1-t\rho)y\sin(\theta y).
$$
The tail starts at $27/20$ since $rh=H\rho\le2/\pi$. Check positivity on $[0,87/100]$ and positive second derivative on $[87/100,27/20]$. Use the displayed formula, with $J_2=1/H$, $U_0=t$, $B=\rho$ and $V=t\rho-1$. On the corner $0\le t\le1/64$, $0\le y\le1/8$ the checker instead tests positive cosine, $1-t\rho\ge0$, and
$$
 1/H+\rho\cos(\theta y)-(1-t\rho)\theta>0.
$$
This bounds the coefficient after factoring out $y^2$ using $\sin z\le z$ and retaining the separate terms $t^2/H+t\cos(\theta y)$. These terms are positive for finite $a$ there. All three regions are covered by interval subdivision at midpoints of the longer dimension. The replay accepts 6,009 terminal cells. Any unresolved inequality at depth 32 stops the computation.

### Interval evaluation

The common scale is $D=10^{44}$. Integer interval products bound all four pairs of endpoints with floor and ceiling. Division in the frequency test uses nonnegative numerators and positive denominators. Integer square roots use floor and a one-unit addition for the upper end. Machin's formula and alternating sums bound $\pi$. For $x\ge0$, write $q=x/(1+\sqrt{1+x^2})$. The checker bounds $\arctan x$ by $2q$ times the first 22 terms of $\arctan(q)/q$, adding $[0,(q^2)^{22}]$ to this last polynomial. This is the alternating series remainder bound for $q^2<1$. For the sine and cosine, use the midpoint rounded down to the grid and allow the larger distance to either end by the unit derivative bound. The midpoint Taylor series through degrees 29 and 28 respectively have errors at most $4^{29}/29!$ since the midpoint is between 0 and 4.

## 4. The finite list of boxes

Generate
$$
 u_i=\frac1D\left\lfloor \frac{127D\, i^4}{125\cdot250000^4}\right\rfloor,
 \qquad i=1,\ldots,250000.
$$
For each $u_i$ bound $D_{u_i}$ by the partial sums through powers 25 and 24 of $\sum_{j\ge0}(-u_i)^j/(j+2)!$. The terms decrease in magnitude. The lower and upper Horner calculations use coefficients and products rounded respectively down and up. Inverting gives the endpoints for $c_{u_i}$. The lower endpoint is $c_i$. For the sector upper bound $k_i$ the code uses the upper endpoint minus $u_i$, divided by the lower bound $1-u_i+u_i^2 D_{u_i}$ for $e^{-u_i}$. It checks all the inequalities of section 2. The $c_i$ strictly increase.

For each $i\ge2$ use horizontal span $[c_{i-1},c_i]$. Set the lower delay just above
$$
 -\log L(c_{i-1}),\qquad L(c)=c\log\left(1+\frac{c-1}{1+c^2}\right).
$$
Both factors of $L$ increase on these spans since $c<1+\sqrt2$. Thus the rectangles are strictly beyond the condition of [Liz, Tkachenko and Trofimchuk, section 2](https://arxiv.org/abs/math/0112047). For a lower bound on $\log(1+x)$ put $v=x/(2+x)$ and take the first 13 positive terms of $2\sum_{j\ge0}v^{2j+1}/(2j+1)$. Given a positive lower bound $g<1$ on $L$, choose $m$ with $z=2^m g\in[1,2)$. Bound $-\log g$ above by $m\log 2-\log z$, with the same lower series of 30 terms for $\log z$ and a checked upper constant for $\log 2$ using the geometric tail at $v=1/3$. Add one grid unit for strictness.

The upper delay is strictly below $T(k_i)$, so is also strictly below $T(c)$ throughout the span. For $a=\sqrt{k_i^2-1}$ write
$$
 T(k_i)=\pi/a-\frac{2}{k_i+1}
    \frac{\arctan(\sqrt z)}{\sqrt z},\qquad z=\frac{k_i-1}{k_i+1}.
$$
Use an upper bound for $a$ in the first term. The quotient in the second term decreases in $z$ by its integral $\int_0^1 (1+z s^2)^{-1}ds$. Evaluate its alternating polynomial through power 26 at the lower rounded value of $z$, rounding upward. This is an upper bound since $0\le z<1$. Subtract a further unit for strictness.

Retain a box only when the upper delay exceeds the lower. Each included row is checked to have positive lower delay. Since their horizontal interiors are disjoint, the sum of the products of the endpoint differences divided by $D^2$ is their exact union area.

The finite tests in this submission are interval inequalities for the hypotheses of published theorems. They do not settle the rest of Smith's conjecture. Credit to andreasfp96-stack and TheBeems for the earlier certificates, in particular the delayed convolution formulation in PR 191 and desk #1371 and #3040. The tangent parametrization, the all-gain frequency cover and the new mesh are developed here with OpenAI Codex. Shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

