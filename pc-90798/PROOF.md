# The pre-catastrophe limit for a family of saturable pulses

## 1. Statement and construction

We prove Milestone 1 for the focusing equation $i\epsilon\psi_t+\epsilon^2\psi_{xx}/2+V(|\psi|^2)\psi=0$ with $V(u)=u/(1+u)$. The pulse parameter $e$ below is fixed before the semiclassical parameter $\epsilon$ tends to zero. Define

$$
 \theta=\pi/6,\qquad
 G(z)=\frac{\theta}{1-e^4z^2}+e^2\left(\frac{1}{1-z}+\frac{1}{1+z}\right),
 \qquad A_e(x)=\tan\big(G(-i e^2 x)/2\big).
$$

**Theorem.** For every sufficiently small $e>0$, this explicit datum belongs to $\mathcal D$ and satisfies (H) for $V(u)=u/(1+u)$. For this datum and every $0<t_1<t_0$, the following error bound holds on the whole line:

$$
 \sup_{x\in\mathbb R,\ 0\le t\le t_1}
 \left(\left|u^\epsilon-u_d\right|+\left|j^\epsilon-u_d v_d\right|\right)
 \le C(e,t_1)\epsilon
$$

for all sufficiently small $\epsilon>0$. Here $u^\epsilon=|\psi|^2$, $j^\epsilon=\epsilon\Im(\bar\psi\psi_x)$, and $u_d,v_d$ are the analytic dispersionless solution with initial data $(A_e^2,0)$. We do not claim a result on the Painlevé scale.

The broad part of $G$ gives a positive, slowly varying pulse. The two small pole terms give a converging pair of complex characteristics. We use one of those characteristics as the upper edge of a strip. The main estimate is that the greatest first-order growth rate on this edge is attained on the imaginary axis, where it equals the rate of loss of strip width. This equality allows a strict energy margin on every shorter time interval.

First omit the dilation by $e^2$ in $A_e$. Unless otherwise stated, $x,t$ refer to these undilated variables. Put

$$
 z=-ix,\quad a=\sqrt u,\quad R=2\arctan a+iv,\quad S=2\arctan a-iv,
 \qquad a=\tan((R+S)/4),\quad v=(R-S)/(2i).
$$

On the initial line $R=S=G(z)$. The dispersionless equations give $a_t+v a_x+a v_x/2=0$ and $v_t+v v_x-2a a_x/(1+a^2)^2=0$. Since $\partial_x=-i\partial_z$ and $a/(1+a^2)=\sin(2\arctan a)/2$, we obtain

$$
 R_t=L(R,S)R_z,\qquad S_t=-L(S,R)S_z,\qquad
 L(R,S)=\frac{R-S}{2}+\frac12\sin\frac{R+S}{2}.
 \tag{1}
$$

Write

$$
 s=\tfrac12\sin\theta,\quad \tau=1/s,\quad
 \alpha=\tfrac12+\tfrac14\cos\theta,\quad \beta=\tfrac12-\tfrac14\cos\theta,
 \quad d=\sqrt{\alpha\tau}.
$$

Thus $s=1/4$, $\alpha>\beta>0$ and $(L_R,L_S)(\theta,\theta)=(\alpha,-\beta)$. Here $s$ is the background speed, not the speed evaluated at the catastrophe.

## 2. Analytic characteristic labels

Fix a large constant $K$ independent of $e$; only the far-field argument below sets a lower bound on $K$. Introduce labels $p,q$ by $R=G(p),\ S=G(q)$. The label $q$ is unrelated to the catastrophe constant in the question. In label formulas abbreviate

$$
 L=L(G(p),G(q)),\quad M=L(G(q),G(p)),\quad D=L+M.
$$

We construct $z=Z(p,q),\ t=T(p,q)$ on the product of two copies of the rectangle

$$
 |\Re p|<1-de/4,\qquad |\Im p|<3K.
$$

We use $O$ and $o$ for $e\downarrow0$, uniformly in indicated domains; constants can depend on $K$. On this rectangle $G=\theta+O(e)$, $G'=O(1)$ and $D=2s+O(e)$ on the product. The equations are

$$
 Z_p=M T_p,\qquad Z_q=-L T_q,\qquad Z(p,p)=p,\quad T(p,p)=0.
 \tag{2}
$$

Set $P=T_p,\ Q=-T_q$. They solve

$$
 P_q=-Q_p=\frac{-M_q P+L_p Q}{D},\qquad P(p,p)=Q(p,p)=1/D(p,p).
 \tag{3}
$$

Indeed, integrating the two equations from the diagonal on straight segments gives a convergent iteration: the coefficients are bounded and each integration shortens the segment between the arguments. The $n$-th iterated integral of a bounded vector has norm at most its supremum times $C^n|p-q|^n/n!$, by direct induction. This proves analytic existence, uniqueness and a uniform bound. The forms $P\,dp-Q\,dq$ and $MP\,dp+LQ\,dq$ are closed by (3). Integration gives (2). The functions are real on real arguments, and uniqueness gives

$$
 T(-q,-p)=T(p,q),\qquad Z(-q,-p)=-Z(p,q).
 \tag{4}
$$

The Jacobian is $-D P Q$. At regular points the inverse solves (1), as is seen by holding one label fixed in (2).

The following expansions are uniform:

$$
 \begin{aligned}
 T&=(p-q)/(2s)+O(e),\\
 2sP&=1-\alpha G'(p)T+O(e),&2sQ&=1+\alpha G'(q)T+O(e),\\
 Z+sT&=p-\alpha(G(p)-\theta)T+O(e^2\log(1/e)),\\
 Z-sT&=q+\alpha(G(q)-\theta)T+O(e^2\log(1/e)).
 \end{aligned}\tag{5}
$$

For the derivative formulas, the integral of $|G'|$ along any segment in the rectangle is $O(e)$, and that of $|G-\theta|$ is $O(e^2\log(1/e))$. For example, use arclength measured from the closest point to each pole: distance squared is at least $(de/4)^2$ plus arclength squared. In the integral for $P$, the $M_q$ term is therefore $O(e)$ and the other coefficient is $L_p/D=(\alpha/(2s)+O(e))G'(p)$. The integral of $Q$ from $p$ to $q$ is $-T$. This proves the $P$ formula, and the $Q$ formula follows by (4). Integrate $P$ to obtain the first line. Finally, integrate $(Z+sT)_q=(L-s)Q$ from the diagonal, using the first-order Taylor expansion of $L$ and the two integral bounds. Reflection gives the last line. On subrectangles with an extra margin $c e$ the errors in (5) retain their indicated orders under any fixed number of derivatives in $e$-scaled label variables, by Cauchy's formula.

### The real triangle

There is a real $b=1-e(d+o(1))$ with $P(b,-b)=Q(b,-b)=0$. Indeed for $p=1-e k,\ q=-p$, $2sP$ tends in $C^1$ near $k=d$ to $1-\alpha\tau/k^2$, with a simple zero there. Define $t_c=T(b,-b)=\tau+O(e)$. On the triangle

$$
 -b\le q\le p\le b
$$

both $P$ and $Q$ are positive except at $(b,-b)$. Here are details, including the case in which just one derivative has a small limiting value. In a fixed scaled corner $0\le(b-p)/e,(q+b)/e\le c_0$, with $c_0$ small, (5) gives $-e T_{pp},-e T_{qq}\ge c>0$. Also $L_p>0,\ M_q<0$. In the two coordinates $l=(b-p)/e, m=(q+b)/e$, the own derivatives $P_l,Q_m$ are positive, and $P_m=Q_l=e(-M_qP+L_pQ)/D$. Positivity first holds on the axes by the scalar linear equations there, then throughout the corner by the positive own derivatives. More explicitly $P(l,0)\ge c l$ and $Q(0,m)\ge c m$; solving for $Q(l,0)$ and $P(0,m)$ gives positive values for $l,m>0$, respectively. In particular

$$
 P\ge c l,\quad Q\ge c m,\quad P(0,m)=O(e m^2)
 \tag{6}
$$

in these coordinates, since $Q(0,m)=O(m)$.

To extend positivity beyond the corner, (5) shows that $P$ is bounded below by a positive constant for $p\le b-c_0 e$, and $Q$ is so bounded for $q\ge-b+c_0 e$. For example the positive part of $G'(p)$ in the first range is at most $(d+c_0+o(1))^{-2}+O(e^4)$ and $T\le\tau+O(e)$. For $p>b-c_0 e$, (5) also bounds $P$ below when $q\ge 0$, since then $T\le\tau/2+O(e)$. For fixed such $p$ and $-b+c_0e\le q\le 0$, propagate $P>0$ by the scalar equation (3) from the corner: $L_p Q>0$. Reflection treats $Q$. This proves the assertion without using a nonuniform expansion at a vanishing derivative.

For $0\le t<t_c$, the real level $T=t$ in the triangle is a graph $q=q(p,t)$ with endpoints on $q=-b$ and $p=b$, by the strict monotonicities. Along it $dZ/dp=D P>0$. Its image is $[-h(t),h(t)]$, by (4), where

$$
 q_t=q(b,t),\qquad h(t)=Z(b,q_t),\qquad
 h'(t)=-L(G(b),G(q_t)),\qquad h(0)=b,\quad h(t_c)=0.
 \tag{7}
$$

The last value is by continuous extension. The derivative follows from (2). We have $\theta\le G(q_t)\le G(b)=\theta+e/d+o(e)$, so

$$
 -h'(t)\ge s+c e,\qquad h(t)+st=b-\alpha t(G(b)-\theta)+o(e)\le b+o(e).
 \tag{8}
$$

The first inequality follows by expansion using $\alpha>\beta$; the second uses (5).

## 3. Inversion across the strip

We now prove that the branch just constructed extends analytically to

$$
 z=z_0+i y,\qquad |z_0|\le h(t),\quad |y|\le 2K,\qquad 0\le t<t_c,
 \tag{9}
$$

with real $z_0,y,t$, including neighborhoods of the indicated points. The uniform estimates in this section will also give the maximum-speed inequality. At the real point $z_0$ write the labels as $p_0,q_0$ and attach subscript $0$ to coefficient values there. Use oriented shifts

$$
 X=y/e,\qquad Y_1=(p_0-p)/e,\qquad Y_2=(q-q_0)/e,
 \qquad \sigma_1=-1,\quad \sigma_2=1.
$$

### Small scaled shifts, including near a zero derivative

Put $d_1=D_0 P_0,\ d_2=D_0 Q_0$. These numbers are positive and bounded, but need not have a positive uniform lower bound. With $\Delta$ denoting differences from the real point, solve

$$
 \frac{-\Delta Z-L_0\Delta T}{e}=-iX,\qquad
 \frac{\Delta Z-M_0\Delta T}{e}=iX.
$$

These equations are equivalent to $\Delta T=0,\ \Delta Z=i y$. The left sides have the form

$$
 d_i Y_i + a_i Y_i^2+ E_i(Y),\qquad
 |E_i|\le C(e+|Y|)|Y|^2,\qquad |\partial_Y E_i|\le C(e+|Y|)|Y|,
 \tag{10}
$$

on a fixed small polydisc, with $|Y|=\max |Y_i|$. Here $a_i$ are the exact real pure quadratic coefficients in the respective own variables. To see the bounds, the two rows of the Jacobian in the shifted variables are exactly

$$
 \big((M+L_0)P,(L_0-L)Q\big),\qquad
 \big((M_0-M)P,(L+M_0)Q\big).
$$

At the real point this gives the diagonal linear part; differentiating shows that the mixed and opposite-variable quadratic terms are $O(e)$ by (3) and bounded first derivatives of $L,M$. Bounded scaled third derivatives follow from the bounds on $P,Q$ and Cauchy's formula. The $a_i$ are bounded. Whenever $d_i\to0$ as $e\to0$, necessarily $t\to\tau$ and the corresponding

$$
 k_1=(1-p_0)/e,\qquad k_2=(1+q_0)/e
$$

tends to $d$, by (5). In that case $a_i\to1/d$: for instance $2a_1=-e(M_p P+D T_{pp})_0$, and $e G''(p_0)\to 2/d^3$; the second coefficient follows by reflection. Thus when $d_i$ is small, $a_i$ is bounded below by a positive constant.

For $0<|X|\le\eta$, with $\eta$ a sufficiently small fixed number, let

$$
 y_i^*=\frac{2\sigma_i iX}{d_i+\sqrt{d_i^2+4 a_i\sigma_i iX}},\qquad
 r_i=\frac{|X|}{d_i+\sqrt{|X|}},\qquad r=\max_i r_i,
$$

using square roots with positive real part. The solution continued from zero satisfies

$$
 |Y_i-y_i^*|\le C(e+r)\frac{r^2}{d_i+\sqrt{|X|}}.
 \tag{11}
$$

Indeed $|y_i^*|\le C r_i$, $|\Im y_i^*|\ge c r_i$ with sign $\sigma_i X$, and $|d_i+2a_i y_i^*|\ge c(d_i+\sqrt{|X|})$. These follow directly from the formula, separating $d_i$ bounded below from $a_i$ bounded below positively. Write $Y_i=y_i^*+w_i$ and iterate

$$
 w_i\longmapsto -\frac{a_i w_i^2+E_i(y^*+w)}{d_i+2a_i y_i^*}.
$$

On $|w|\le C_1(e+r)r$, $C_1$ large, this is a self-map and a contraction for small $e,\eta$, by (10) and $r\le\sqrt{|X|}$. Substitution gives (11). It also gives nonsingularity of the Jacobian. The estimate is $o(r_i)$ as $e,|X|\to0$, and can be made a small fixed fraction of $r_i$ throughout this range. In particular $\Im Y_i$ has the indicated sign. At $X=0$ the ordinary analytic inverse exists since $d_i>0$; continuity and local uniqueness identify the branches. All labels stay inside the rectangle by taking $\eta$ small.

### Bounded scaled shifts

We describe the limiting inverses away from $X=0$. For any sequence $e\to0$ take subsequences so that $t\to t_*$, $k_i\to k_i^*\in[d,\infty]$, $X\to X_*$ finite. In this paragraph write $k=k_i^*$ and $\lambda=\alpha t_*\le d^2$. For finite $k$ the limiting equation for $Y_i$ is

$$
 w+\lambda/w=k+\lambda/k+\sigma_i iX_*,\qquad w=k+Y_i.
 \tag{12}
$$

For $k=\infty$ it is $Y_i=\sigma_i iX_*$. To justify the decoupling, take differences of $-(Z+sT)$ and $Z-sT$ in (5), divide by $e$ and use $\Delta T=O(e)$ on bounded scaled neighborhoods. In either row one obtains

$$
 Y_i+\alpha t\,\frac{G(\zeta_i)-G(\zeta_i^0)}{e}+O(e\log(1/e)),
 \qquad (\zeta_1,\zeta_2)=(p,q),\quad (\zeta_1^0,\zeta_2^0)=(p_0,q_0).
$$

For finite $k$ the quotient tends to $1/(k+Y_i)-1/k$. If a label is near the *opposite* pole, $p_0\to-1$ or $q_0\to1$, real ordering forces $t_* =0$, so that its pole correction drops out. All these limits hold locally with derivatives on scaled polydiscs staying a fixed scaled distance within the rectangles, by (5).

For $X_*\ne0$ choose the root with $|w|>\sqrt\lambda$ (the unique root for $\lambda=0$). This root is simple, has the sign of $\sigma_i X_*$ in its imaginary part, and $\Re w\ge k$. Indeed the two roots have product $\lambda$, and a root of modulus $\sqrt\lambda$ would give a real right side. The triangle inequality and monotonicity of $r+\lambda/r$ for $r\ge\sqrt\lambda$ show $|w|\ge k$. Taking real parts then proves the asserted bound. For $k=\infty$ the limiting shift is purely imaginary, so even the opposite pole has a positive scaled margin. The roots vary continuously also as $k\to\infty$ in the shift variable $w-k$.

Here and below the limiting inverse argument is uniform in the following sense. On $\eta/2\le |X|\le 2B$ for any fixed large $B$, use as approximate shifts the roots just specified with actual $k_i,t,X$ and with $\lambda=\min(\alpha t,k_i^2)$ for each finite $k_i$. The cap has no effect on the limits. The shifts are bounded and their labels have a fixed scaled margin. The residuals in the scaled difference equations tend uniformly to zero, the inverse Jacobians there are uniformly bounded, and second derivatives are uniformly bounded on sufficiently small fixed polydiscs. Otherwise a subsequence as above contradicts (12) and its simplicity. Subtracting the equations multiplied by the inverse Jacobian at the approximation is a contraction on a small fixed ball, with solution at distance $o(1)$. Local uniqueness and continuity glue these inverses. They agree with (11) on the overlap: every subsequential limit of the small-shift solution there has the correct imaginary sign, which uniquely selects (12). Thus the distance to the approximation tends uniformly to zero on the overlap. For $X\to0$ with neither limiting derivative zero, the same convergence holds holomorphically on a fixed complex neighborhood of $X=0$, by the nonsingular analytic inverse there.

### Large scaled shifts

For $B\le |y|/e$ and $|y|\le 2K$, solve $Z\pm sT=z\pm st$ near the free labels $z+st,z-st$. Their real parts have absolute value at most $b+o(e)$ by (8). In a polydisc of radius $de/4$ about these labels, the corrections to the identity in (5) have size $O(e/B)+o(e)$ and derivatives $O(1/B)+o(1)$ on the half-sized polydisc, by Cauchy's formula. A contraction gives the inverse for large fixed $B$, with the same bound on its displacement. In the overlap $B\le|X|\le2B$ the bounded-shift branch lies in the uniqueness polydisc: any limiting root above has $|\Im w|\ge |X_*|$ by (12), or has shift $\sigma_i i X_*$ in the infinite-$k$ case. Thus both labels have imaginary parts of modulus at least $e B/2$ there for small $e$, and (5) puts them within $O(e/B)+o(e)$ of the free labels. The constants here use only the fixed rectangle bounds. In particular if $|y|/e\to\infty$ in (9),

$$
 R=\theta+o(e),\qquad S=\theta+o(e).
 \tag{13}
$$

This completes the inverse construction. The local branches depend continuously on the real parameters and are nonsingular, hence give joint analytic solutions locally in $(z,t)$. At $t=0$ these are the initial branch $p=q=z$ by continuation from the real interval. They respect conjugation of $z$ and the reflection (4), by the same uniqueness.

## 4. The tails and the maximum on the boundary

For completeness we construct the far-field continuation of (1). Fix a constant $C_0$ larger than twice the supremum of the two speeds on the closed unit polydiscs about $(g,g)$, $0\le g\le\theta$. Take $H> C_0(\tau+2)+10$, and $K>4H$. For any real $y_0$ with $|y_0|\ge K$, put $g=\theta/(1+e^4 y_0^2)$. On $|z-i y_0|<H$,

$$
 |G(z)-g|+|G'(z)|\le C_H e^2 g.
 \tag{14}
$$

This follows by differentiating the rational functions, combining the two simple fractions as $2/(1-z^2)$. On the cone $|z-i y_0|+C_0|t|<H$, $|t|<\tau+2$, solve (1) by iteration starting at $(g,g)$. Given the old functions, transport $G$ by the corresponding old speeds, i.e. follow $dz/dt=-L$ for $R$ and $dz/dt=M$ for $S$ to time zero along the segment in complex time, then evaluate $G$. The cone keeps these paths inside. Every new iterate differs from $g$ by at most $C_H e^2 g$. Its spatial derivative is bounded by $C_H e^2 g\exp(C(\tau+2))$ if the old derivatives are at most one, by the differentiated characteristic ODE. This preserves that derivative bound of one for small $e$. Differences of footpoints are bounded by a fixed multiple of the uniform differences of the old iterates by the same ODE estimate. Thus (14) gives a contraction for the function values. The iterates are holomorphic (the characteristic ODE can locally be iterated by convergent successive integrations), and their limit solves (1), with the same value bound. The transport identity follows also by composing the locally unique characteristic flows. This argument gives neighborhoods of fixed size about the required points in the tails.

These solutions agree with one another and with the central construction on overlaps. Indeed analytic solutions agree near $t=0$ by recursively differentiating (1); the identity extends along each overlap to the points needed here. For example at fixed $z$ and real $t$ in the strip the segment back to zero stays in the strip by (8) and in the cone. We obtain solutions on the closed strips $|\Re z|\le h(t)$ for every $t<t_c$, analytic across their edges. On any closed shorter interval they have a positive extra width by compactness and the uniform tail neighborhoods. They belong, with all spatial derivatives, to $L^2$ on horizontal lines in the original $x$ coordinate there, uniformly in time, by (14) and Cauchy's formula. Symmetries imply that on real $x$ the functions $a,v$ are real, with $a$ even, $v$ odd. Also $a>0$, by (14) in the tails and proximity to $\tan(\theta/2)>0$ in the center.

### A sharp bound for the first-order matrix

For amplitude and velocity triples $U=(a,\widetilde a,v)$ with two real amplitude components, introduce

$$
 B(U)=\begin{pmatrix}
 v&0&a/2\\0&v&\widetilde a/2\\-2a/F^2&-2\widetilde a/F^2&v
 \end{pmatrix},\qquad F=1+a^2+\widetilde a^2.
 \tag{15}
$$

We use its holomorphic continuation, without conjugating the squares. The dispersionless triple is $U=(a,0,v)$. Put $A_*=a(ih(t),t)$ in the original space coordinate and

$$
 \ell=\frac{2}{1+A_*^2},\qquad H_*=\operatorname{diag}(\ell,\ell,1).
$$

The largest eigenvalue of the negative Hermitian imaginary part of $H_* B(U) H_*^{-1}$ on the upper edge is

$$
 \mu(R,S)=-\Im v+\left|\ell a/4+\overline{a/(1+a^2)^2}/\ell\right|.
 \tag{16}
$$

Here $\operatorname{Im}_{\rm H} B=(B-B^*)/(2i)$; (16) follows from the two off-diagonal entries. The value of $\ell$ is fixed along the line. At $z=h(t)$ let $R_0=G(b), S_0=G(q_t)$. Then

$$
 \mu(R_0,S_0)=L(R_0,S_0)=-h'(t).
$$

We claim that for every $0\le t<t_c$ and every real $y$,

$$
 \mu(R(h(t)+iy,t),S(h(t)+iy,t))\le L(R_0,S_0).
 \tag{17}
$$

For $|y|\ge K$, the amplitude is $a_g+O(e^2)$, $a_g=\tan(g/2)\in[0,\tan(\theta/2)]$, and $v=O(e^2)$. The function $w\mapsto \ell w/4+w/(\ell(1+w^2)^2)$ is increasing on this interval, since $3\tan^2(\theta/2)<1$. At its right endpoint its value is $s+O(e^2)$, since it is stationary with respect to $\ell$ at the matching weight $2/(1+\tan^2(\theta/2))$ and $\ell$ differs by $O(e)$. Apply (8).

In the center define $D_R=\Re(R_0-R), D_S=\Re(S_0-S)$. The Taylor formula for (16) is

$$
 \mu(R_0,S_0)-\mu(R,S)=(\alpha+O(e))D_R-(\beta+O(e))D_S
 +O(|R-R_0|^2+|S-S_0|^2).
 \tag{18}
$$

Indeed the absolute value is smooth near the positive center value and conjugation symmetry kills first derivatives in imaginary directions. For real arguments the derivative equals that of $L$ at the center, since the matched weight there is stationary as just noted.

We prove strict positivity in (18) for $0<|y|\le K$ by exclusion of violating sequences $e\downarrow0$. Take subsequential limits of $t$ and $|X|=|y|/e$, and of the scaled distances of the labels to the poles in the extended half-line. If $|X|\to\infty$, (13) gives $D_R/e\to 1/d$ and $D_S/e\le1/d+o(1)$, which suffice. For bounded $X$ use the real point $z_0=h(t)$, so $p_0=b, q_0=q_t$. The first scaled distance tends to $d$.

Suppose first $|X|\to x_*>0$. For $k\ge\sqrt\lambda$, $k>0$, set

$$
 J(k,\lambda,x)=\frac1k-\Re\frac1w,\qquad
 w+\lambda/w=k+\lambda/k+ix,
$$

where the outer root of (12) is used. For $x>0$, $J$ is positive and nonincreasing in $k$ for fixed $\lambda$. One elementary proof uses the probability measure $\nu_\lambda$ of density $\sqrt{4\lambda-r^2}/(2\pi\lambda)$ on $[-2\sqrt\lambda,2\sqrt\lambda]$ for $\lambda>0$, and the unit mass at zero for $\lambda=0$. With $m=k+\lambda/k$,

$$
 J(k,\lambda,x)=\int\frac{x^2}{(m-r)((m-r)^2+x^2)}\,d\nu_\lambda(r).
 \tag{19}
$$

In fact the integral of $1/(z-r)$ against this measure is $(z-\sqrt{z^2-4\lambda})/(2\lambda)$, with the square root asymptotic to $z$. To check it, substitute $r=2\sqrt\lambda\cos w$ and divide $\sin^2 w$ by $z-2\sqrt\lambda\cos w$; the integral of its reciprocal denominator from $0$ to $\pi$ is $\pi/\sqrt{z^2-4\lambda}$ by the tangent half-angle substitution for real $z>2\sqrt\lambda$, then analytic continuation. At the real endpoint use the integrable inverse-square-root bound. Taking the difference of the real values at $m$ and $m+ix$ gives (19); the zero case follows directly. Monotonicity follows pointwise since $m$ is nondecreasing.

By (12) the limit of $D_R/e$ is $J(d,\alpha t_*,x_*)$. For $S$, if both pole distances divided by $e$ tend to infinity the limit is zero. If $q_t$ is at finite scaled distance $k$ from $-1$, then $t_*=\tau$ and the limit is $J(k,\alpha\tau,x_*)$. If it is at finite scaled distance $k$ from $+1$, then $t_*=0$ and the limit is $J(k,0,x_*)$ by the free shift in (12). Always $k\ge d$. Thus the limit for $S$ is no greater than that for $R$, and $\alpha>\beta$ gives strict positivity.

If $X\to0$ and $t_*<\tau$, both derivatives have positive limits by (5). The same comparison holds after dividing the deficits by $e X^2$, now using $\lim_{x\to0}J(k,\lambda,x)/x^2=\int(m-r)^{-3}\,d\nu_\lambda(r)$ for the relevant finite distances. Indeed the scaled increments of $G$ converge holomorphically near $X=0$ by the regular inverse just proved, vanish at zero, and have purely imaginary first derivatives for real $X$ by conjugation. Thus the second-order real coefficients converge and the remainders are uniform. The squared increments in (18) are $O(e^2 X^2)$.

It remains to treat $X\to0$, $t_* =\tau$, the nonuniform part of the argument. Then $d_1\to0$. If $d_2\to0$ as well, $k_2\to d$ and (6) implies $d_1/d_2\to0$ at this boundary ($l=0,\ m\to0$). Otherwise pass to a subsequence with $d_2$ bounded below. In both cases $d_1\le d_2$ eventually. With $r=r_1$ in (11) set $H=\Re y_1^*$. We have

$$
 H\asymp \frac{r^2}{d_1+\sqrt{|X|}},\qquad
 \Re y_2^*\le (1+o(1))H.
 \tag{20}
$$

For the first estimate use, when $a_i>0$,

$$
 \Re y_i^*=\frac{\Re\sqrt{d_i^2+4a_i i|X|}-d_i}{2a_i}.
$$

For fixed $a_i>0$ this decreases with $d_i$ by differentiation. Dividing by $\sqrt{|X|}$ gives a positive continuous function of $w=d_i/\sqrt{|X|}$ and $a_i$, asymptotic to $a_i/w^3$ at infinity uniformly on compact positive ranges of $a_i$, by Taylor expansion. This proves comparability and permits a relative $1+o(1)$ change when $a_i\to1/d$. Thus if both derivatives vanish, monotonicity proves the second inequality in (20). If $d_2$ stays bounded below, $\Re y_2^*=O(X^2)=o(H)$.

The errors in (11) are $o(H)$, and $r^2=o(H)$. Taylor expansion of $G$ at the real labels, using $G'(b)\to1/d^2$ and $G''=O(1/e)$, yields

$$
 D_R=e(1/d^2+o(1))H,\qquad D_S\le e(1/d^2+o(1))H.
$$

For the second estimate, if $d_2\to0$ then $-G'(q_t)\to1/d^2$; otherwise the real shift is $o(H)$. The squared increments in (18) are $O(e^2r^2)$. This proves strict positivity also in the last case. The sequence argument proves (17) for all sufficiently small $e$ simultaneously for the whole interval, with equality only at $y=0$. Conjugation gives the corresponding lower-edge estimate for the positive Hermitian imaginary part.

## 5. Verification of (H)

The undilated datum is even, strictly positive, real-analytic and in every $H^k$ by its rational inner expression, whose derivatives decay at infinity, and because the tangent avoids poles on its range. The same is true after dilation. The strip construction has proved (H1) in undilated variables with $u_d=a^2, v_d=v$. In particular the analytic solutions patch on an open neighborhood of the specified real slab. At $x=0$, $p=-q$ increases to $b$ as $t\uparrow t_c$ by the real triangle; hence $u_d(0,t)\to u_0=\tan^2(G(b)/2)>0$.

Near $(b,-b)$ the map of labels to $(u,v)$ is locally invertible, since $G'(b)=-G'(-b)\to1/d^2$ and $a$ stays positive there. Its analytic inverse exists in a complex ball of radius $c e$ around $(u_0,0)$: in $e$-scaled coordinates the Jacobian has a bounded inverse and second derivatives are uniformly bounded by Cauchy's formula. For instance, subtracting the map times its inverse linearization from the identity gives a contraction on a sufficiently small fixed scaled ball for targets in a smaller one. Regard $\mathcal X=iZ$ and $T$ as functions of $(u,v)$ there. They are real for real $(u,v)$, since then $q=-\bar p$ by the local inverse and (4). They are odd and even in $v$, respectively, by (4). Inverting the dispersionless equations gives

$$
 \mathcal X_v=vT_v-uT_u,\qquad \mathcal X_u=vT_u+V'(u)T_v.
$$

The identities initially hold off the Jacobian zero set and extend by analyticity (or follow directly from (2)). Thus

$$
 df=(\mathcal X-vT)\,du-uT\,dv
$$

is closed and defines an analytic potential with $f(u,0)=0$, odd in $v$. We have $f_{uu}=V'T_v$, $f_{vv}=-uT_v$, the claimed potential equation and the hodograph identities. At the center $\nabla T=0$ and $T_{pq}=0$ by (3), while $T_{pp}=T_{qq}<0$ by the corner estimates. Since $p_v=i/G'(b)$ and $q_v=-i/G'(-b)$ at fixed $u$, it follows that $T_{vv}>0$. Consequently

$$
 f_{uu}=0,\qquad f_{uv}=-t_c,\qquad f_{vvv}=-u_0 T_{vv}<0.
$$

We verify the common radius required in (H2), not just separate local neighborhoods. Under the dilation let $L_e=e^{-2}$, replace $(x,t)$ in the undilated solution by $(x/L_e,t/L_e)$ and multiply $f$ by $L_e$. Then $t_0=L_e t_c$, and the displayed sign and derivative statements hold with $t_0$ in place of $t_c$. Take $\rho=e^2$. In the target space-time box, the undilated time distance to $t_c$ and the absolute undilated space coordinate are at most $e^4$. At $z_0=0$, $p_0=-q_0$ lies within $O(\sqrt{e(t_c-t)})$ of $b$ in undilated time: integrate (6) along the diagonal $p=-q$ from the corner, noting that reaching the edge of the scaled corner already costs at least $c e$ in time. The imaginary displacement in either label is $O(\sqrt{e|y|})$ by (11). Thus both labels are within $O(e^{5/2})$ of their corner values, and so are the state variables, by bounded derivatives. This is less than $\rho$ in Euclidean norm for small $e$, and the potential is analytic on the whole radius-$\rho$ disc since $\rho<c e$. These points use the stated local label inverse, so (H2) and (H3) follow.

## 6. A shrinking-strip energy estimate with the characteristic speed

We work again in undilated variables on any fixed $[0,t_f]$, $t_f<t_c$. All constants here may depend on this interval and on $e$. Write $U=(a,0,v)$ for the dispersionless triple as above, and

$$
 J_0=\frac12\begin{pmatrix}0&-1&0\\1&0&0\\0&0&0\end{pmatrix}.
$$

We will construct a real triple $U^\epsilon$ such that

$$
 U^\epsilon_t+B(U^\epsilon)U^\epsilon_x=\epsilon J_0 U^\epsilon_{xx},\qquad
 U^\epsilon(0)=U(0),\qquad
 \sup_{0\le t\le t_f}\|U^\epsilon-U\|_{H^4(\mathbb R)}\le C\epsilon.
 \tag{21}
$$

This system uses a complex amplitude but a real phase. The real triple is extended holomorphically in space for the estimates.

By Section 4, $U$ has an extra analytic width beyond $h(t)$ uniformly on this interval, with bounds on all spatial Sobolev norms. Also $1+a^2$ is bounded away from zero throughout the closed strip, by proximity to the background and the tail estimates. The diagonal multiplier $H_*(t)$ and its inverse and first time derivatives are bounded. The maximum eigenvalue in (17) changes by at most $C_2 |h-w|$ on moving inward to height $w$, by the derivative bound and the elementary variational characterization of Hermitian eigenvalues. Set

$$
 w(t)=h(t)-\gamma(t),\qquad \gamma'=(1+C_2)\gamma,\qquad \gamma(0)>0
$$

with $\gamma(0)$ sufficiently small that $w\ge\min_{[0,t_f]}h/2>0$. Thus on the upper line $x+iw(t)$,

$$
 \operatorname{Im}_{\rm H}(H_*B(U)H_*^{-1})-w'I\ \ge\ \gamma(0) I.
 \tag{22}
$$

The lower line has the conjugate bound with signs reversed. This is the only place we need a strictly positive margin. We gain it by a smaller width on a shorter interval, without replacing the first-order growth rate by a constant upper bound.

### Projected difference equation

Let $P_n$ project onto real spatial Fourier frequencies $|k|\le n$, with Fourier convention $\partial_x\leftrightarrow ik$. For the difference $W$ use the band-limited approximation

$$
 W_t+P_n[B(U+W)W_x]=\epsilon J_0 W_{xx}
 +P_n\left[\epsilon J_0 U_{xx}-(B(U+W)-B(U))U_x\right],\qquad W(0)=0.
 \tag{23}
$$

The variable $W$ here depends on $n$. For fixed $n$ this is a locally Lipschitz ODE in the closed band-limited subspace of real $L^2$: derivatives and $L^\infty$ are bounded there in terms of the $L^2$ norm, and the real denominator is at least one. Local existence and continuation on bounded sets follow by integrating the ODE as a contraction over small time steps. Its values have entire spatial extensions.

Put $m=4$ and define

$$
 E=\sum_{\pm}\sum_{j=0}^m\|H_*\partial_x^j W(x\pm iw,t)\|_2^2.
$$

Work first as long as $E^{1/2}\le\eta_0$ with $\eta_0$ small and fixed. All intermediate line $H^m$ norms of $W$ are $O(E^{1/2})$ by the Fourier multipliers $\exp(-k y)$ for translation by $iy$. In particular $W$ is uniformly small in the strip by the one-dimensional Sobolev inequality, and the denominator in (15) stays bounded away from zero. The same smallness preserves (22) for $U+W$ with half the margin. On either line $B(U+W)$ is bounded in $H^m$ and $B(U+W)-B(U)$ has $H^m$ norm at most $C E^{1/2}$. These statements follow by differentiating the rational expression, using the denominator bound and putting all derivatives of order $\le m-1$ in $L^\infty$ except one factor in $L^2$; for the difference integrate its derivative along $U+\sigma W$, $0\le\sigma\le1$. The Sobolev inequality used here follows from Fourier inversion and Cauchy–Schwarz with $(1+k^2)^{-1/2}$.

Projection in (23) commutes with evaluation on the lines in the sense that the projected holomorphic product has boundary values equal to the projections of the boundary values of the product. Indeed for a holomorphic function with these spatial Sobolev bounds the Cauchy–Riemann equation in Fourier variables is $\partial_y\widehat f=-k\widehat f$; one can first restrict to compact frequency intervals. This also explains the translation rule just used.

### The principal term

For $F_j=H_*\partial_x^j W(x+iw,t)$, the transport term on the left, including motion of the line, is

$$
 P_n[(C-iw'I)\partial_x F_j],\qquad C=H_* B(U+W)(x+iw,t)H_*^{-1},
$$

up to terms bounded in $L^2$ by $C_3 E^{1/2}$. Indeed the derivative of the weight is bounded; in every differentiated-product commutator at least one derivative lands on $B$ and at most $m$ on $W$, so the preceding product estimates apply. The remaining forcing from (23) has norm $O(\epsilon+E^{1/2})$ after the derivatives and weight. The dispersive term $\epsilon J_0\partial_x^2 F_j$ has zero real energy pairing since $H_*$ commutes with $J_0$ and $J_0^*=-J_0$. The projection can be dropped in the pairing with $F_j$.

We spell out the one-sided frequency argument to avoid a loss in the speed. Write $C-iw'I=C_1+i N$, with $C_1,N$ Hermitian. Then $N\ge\gamma(0)I/2$. The real part of the pairing with $C_1\partial_x F_j$ is bounded in absolute value by $\|\partial_x C_1\|_\infty\|F_j\|_2^2/2$, by integration by parts. Let $D_x$ be the multiplier $k$ and $|D_x|$ the multiplier $|k|$. Since $i\partial_x=-D_x=|D_x|-2D_x\mathbf 1_{D_x>0}$, the second term here costs $O(E)$ in the pairing with $N$: on positive frequencies $F_j$ on the upper line is the corresponding lower-line value times $\exp(-2kw)$, so $\|D_x\mathbf 1_{D_x>0}F_j\|_2\le C E^{1/2}$ since $w$ is bounded below. For the other term,

$$
 \Re\langle F_j,N|D_x|F_j\rangle
 \ge \langle |D_x|^{1/2}F_j,N|D_x|^{1/2}F_j\rangle-C\|F_j\|_2^2.
$$

Indeed the commutator with the half derivative followed by a half derivative has $L^2$ norm bounded by $C\int |k|\,|\widehat{N+w'I}(k)|\,dk$ as an operator. This follows from

$$
 |\sqrt{|k|}-\sqrt{|l|}|\sqrt{|l|}\le |k-l|
$$

and the convolution inequality. The constant matrix commutes, and the integral is bounded by the uniform $H^m$ bounds. Thus the upper-line principal term has a lower bound $-C E$ in the real energy pairing. Conjugation gives the lower-line estimate, because the triple is real on the real line. Combining terms and using $2\epsilon\sqrt E\le E+\epsilon^2$ gives

$$
 E'(t)\le C(E(t)+\epsilon^2).
$$

Integration from zero proves $E^{1/2}\le C'\epsilon$ up to $t_f$ by continuity for sufficiently small $\epsilon$, uniformly in $n$. Indeed this improves the assumed bound by a factor of at least two and controls the real $L^2$ norm for ODE continuation.

### Removal of the projection and the observables

The positive lower bound on $w$ implies uniform real-line $H^k$ bounds for $W$ of size $C_k\epsilon$ at every finite order, by the exponential Fourier weights of both lines. Equation (23) gives bounds on $W_t$ at each finite order as well. On compact intervals of space and time we can therefore take a subsequence converging locally uniformly with all spatial derivatives by equicontinuity and diagonal extraction. To pass through $P_n$ simply subtract the unprojected terms: the removed tails tend to zero uniformly by their higher real Sobolev bounds and Fourier inversion. Integrating in time gives the unprojected equation and continuous time differentiability of the limit. The real Sobolev estimates pass by integration on finite spatial intervals and then increasing those intervals. Adding back $U$ proves (21); the resulting solution is continuous in all real Sobolev norms, for instance by integrating the equation with its bounds at every order.

Write $U^\epsilon=(a_1,a_2,v_1)$, $A_1=a_1+i a_2$, and define a real phase by

$$
 \phi(x,t)=\int_0^t\big(V(|A_1(x,s')|^2)-v_1(x,s')^2/2\big)\,ds'.
$$

The third equation in (21) and $v_1(x,0)=0$ imply $\phi_x=v_1$. The first two equations give

$$
 (A_1)_t+v_1(A_1)_x+\tfrac12 A_1(v_1)_x=i\epsilon(A_1)_{xx}/2.
$$

Direct differentiation now gives the prescribed NLS for $A_1\exp(i\phi/\epsilon)$ with the undilated initial datum. It coincides with the solution in the question by uniqueness, which also follows from the $L^2$ difference estimate for the globally Lipschitz nonlinearity at fixed $\epsilon$. Its density and current are

$$
 |A_1|^2,\qquad |A_1|^2 v_1+\epsilon\Im(\overline{A_1}(A_1)_x).
$$

Equation (21) and the spatial Sobolev inequality give the uniform $O(\epsilon)$ errors from $a^2$ and $a^2v$ on $[0,t_f]$. Finally, the dilated problem at parameter $\epsilon$ is the undilated one at parameter $\epsilon/L_e$ evaluated at $(x/L_e,t/L_e)$. This identity holds for the current too because its spatial derivative contributes $1/L_e$. Taking $t_f=t_1/L_e$ proves the theorem.
