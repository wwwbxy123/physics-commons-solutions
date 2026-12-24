# Spectral-parameter independence throughout the principal regime

This part uses the notation and elementary elliptic facts in Sections 1–3 of `PROOF.md`. `PRESSURE.md` contains a self-contained proof of the one real pressure equality used below. We need neither a spontaneous polarization assumption nor a zero-free strip for transfer eigenvalues.

## 1. Statement

**Theorem A (field definition).** For **every** $a,b,d>0$, $c>a+b+d$, on the even square tori with the factor $\exp(h\sum_e\varepsilon_e)$ of [P], the expectation at the specified edge has an infinite-side limit for each $h>0$. Its limit as $h\downarrow0$ exists and equals a number

$$
 m(q,x)\in[0,1]
$$

independent of $u$ (the entire interval $0<u<\lambda$). This theorem alone does not assert strict positivity.

**Theorem B (evaluation in an anisotropy-independent region).** If at **some** $u_0\in(0,\lambda)$ with the prescribed $k,\lambda$ one has $(a+b+d)/c<1/48$, then at **every** $u\in(0,\lambda)$ the field answer is the strictly positive product (2) of `PROOF.md`. In particular a sufficient condition, involving just the nomes, is

$$
 2E(\gamma/2)/E(\gamma)+E(\gamma/2)^2<1/48,
$$

where $\gamma=-\log x$, $P=-\tfrac12\log q$ and $E$ is defined in (6) there. Along each such spectral family, as $u\downarrow0$ the ratio $(a+b+d)/c$ tends to $1$, so Theorem B reaches points outside the original low-temperature simplex. We do not claim agreement with the fixed-boundary answer at those additional points.

### 1.1. Strategy

The free energy at zero field gives an analytic scale for a column in the complex rapidity strip. On the two boundary lines each local tensor, after dividing by this scale, is unitary in one of two orientations. A purely imaginary external field preserves this norm estimate. Fourier inversion projects onto any specified value of the total staggered polarization. Consequently **each** such coefficient divided by the bulk scale is bounded by an exponential in the perimeter throughout the strip. Subharmonicity and positivity then propagate the absence of a bulk exponential penalty from one real rapidity to any other. The largest polarization with no such penalty is exactly the one-sided slope of the field pressure.

## 2. Existence and differentiability of the field pressure

Set $c=1$ by scaling; this does not change the measures. Let $N$ be even, $V=N^2$, and use $n_-=\#\{e:\varepsilon_e=-1\}$. In the notation of (3) of `PROOF.md`, write

$$
 Z_N(t,h)=\sum_{\varepsilon} W_t(\varepsilon)\exp\big(h(2V-2n_-)\big),
 \qquad p(t,h)=\lim_{N\to\infty,\ 2\mid N}\frac{1}{V}\log Z_N(t,h)
$$

where $W_t$ is the zero-field product of local weights. Throughout $0<t<\gamma$ unless a complex argument is specified. Staggering is well defined on these tori and (3) applies without change.

**Real pressure.** The limit exists for every real $h$, and agrees with the real pressure of square boxes with all outer stubs fixed to $+$, where field weights on outer stubs may be included or omitted. Here are details of the comparison, since the parity rule is a hard constraint. Represent every edge spin by the product of the two neighboring face spins. For a box take one exterior face spin fixed to $+$ and the $(N-1)^2$ bounded unit faces as variables. Outer stubs have spin $+$ on this representation. Propagating across edges from the exterior face gives all allowed configurations uniquely: the product around a dual face is $+1$ by the vertex parity condition, including boundary vertices. Equivalently the minus edges are an even subgraph of the box, generated uniquely over $\mathbb F_2$ by its bounded face boundaries. On a torus there are four possible twists. Multiply the edge products by a fixed even subgraph representing either winding or both (one complete row and/or one complete column of edges). This gives every configuration twice. Indeed the bounded plaquette boundaries on the torus have exactly the one relation given by their sum, by connectedness of the dual graph. Their span has dimension $V-1$, while the even subgraph space has dimension $2V-V+1=V+1$; the two windings are independent modulo the plaquettes by intersection with transverse cuts.

The resulting unconstrained face-spin sums have bounded real local log weights of range at most one in the maximum norm on faces, for fixed physical parameters and real $h$. Removing the terms meeting the seams on the torus or touching the exterior in a box changes logs by $O(N)$, also for twists; this leaves the free-boundary finite-range sums on $N\times N$ or $(N-1)\times(N-1)$ face squares. To see their common limit, tile a side $n$ by full squares of a fixed side $l$ and a remainder of at most $2nl$ faces. Delete interactions crossing tile boundaries and all terms involving the remainder. Their total log cost, including the unconstrained remainder spins, is $O(n^2/l+nl)$, with constant independent of $l,n$. Thus limsup and liminf of the per-face log sum differ by at most $O(1/l)$ for every $l$. This proves the claim.

**Positive field.** The following elementary Lee–Yang argument works on the whole simplex $A+B+D<1$. At one vertex the generating polynomial for minus incidences is, up to naming the three weights $a_1,a_2,a_3$ in an appropriate order,

$$
 1+z_1z_2z_3z_4+a_1(z_1z_2+z_3z_4)
 +a_2(z_1z_3+z_2z_4)+a_3(z_1z_4+z_2z_3).
$$

For $|z_1|=|z_2|=1$ write this as $C+B_0 z_3+z_1 z_2(\overline{B_0}+\bar C z_3)z_4$, where $C=1+a_1 z_1 z_2$ and $B_0=a_2z_1+a_3z_2$. Since $|C|\ge1-a_1>a_2+a_3\ge|B_0|$, the squared modulus of the constant in $z_4$ exceeds that of its coefficient by $(|C|^2-|B_0|^2)(1-|z_3|^2)>0$ for $|z_3|<1$. Hence there is no zero for $|z_3|,|z_4|<1$. Keep $z_3,z_4$ there and scale the three weights simultaneously from zero to their true values. On $|z_2|=1$ the number of zeros in $|z_1|<1$ stays zero by the argument principle, the initial polynomial being $1+z_1z_2z_3z_4$. With $|z_1|<1$ fixed the same reasoning in $z_2$ now gives nonvanishing in the full polydisk.

Multiply the vertex polynomials with distinct incidence variables. Gluing the two incidences of an edge replaces $C_0+C_1z+C_2w+C_3zw$ by $C_0+C_3y$. This preserves nonvanishing on open unit polydisks: fix the other variables there, so $C_0\ne0$; on setting $z=w$ the resulting quadratic has both roots of modulus at least one if $C_3\ne0$, hence $|C_3|\le|C_0|$. After all gluings and specializing each $y$ to $e^{-2h}$,

$$
 Z_N(t,h)=e^{2Vh} Q_N(e^{-2h}),\qquad Q_N(0)=1,
$$

where $Q_N$ has degree at most $2V$ and zeros of modulus at least one. This $Q_N$ is unrelated to the scalar function in the pressure supplement. The analytic logs $V^{-1}\log Q_N(y)$ chosen zero at zero are locally uniformly bounded on $|y|<1$: each inverse-root factor gives a log series bounded by $-\log(1-|y|)$ there, with at most $2V$ terms before division by $V$. By normal families, convergence on $0<y<1$ implies locally uniform convergence on the disk, also for derivatives. In particular $p(t,h)$ is differentiable for $h>0$ and the real derivatives converge.

By the symmetry interchanging the two axes and by translations all edge means are the same in the staggered variables. The finite-volume mean in question therefore equals $(2V)^{-1}\partial_h\log Z_N(t,h)$. Taking the inner limit gives $\tfrac12\partial_h p(t,h)$. The real pressure is even by global reversal and convex as a limit of log-sums of exponentials, and is $2$-Lipschitz. Thus the desired outer limit exists and is $\tfrac12\partial_{h+}p(t,0)\in[0,1]$.

## 3. A bounded analytic family for each spin sum

For complex $z$ in $0\le\Re z\le\gamma$ define

$$
 f(z)=\sum_{j\ge1}
 \frac{(x^{2j}-q^j)^2(1+x^{2j}-e^{-2jz}-x^{2j}e^{2jz})}
 {j x^{2j}(1-q^{2j})(1+x^{2j})}.
\tag{F1}
$$

This converges normally in a neighborhood of the closed strip, as $0<q<x^2<1$, and is invariant under $z\mapsto\gamma-z$. For real arguments it is precisely the proposed correction to $\log c$ in PC-90717. We prove its pressure interpretation below rather than assuming it.

**Boundary unitarity.** For imaginary $z=iy$, $B(z)=E(z)/E(\gamma)$ is purely imaginary. With $J=E(\gamma)^2$ one has $D(z)=J A(z) B(z)$ and

$$
 |A(iy)|^2(1-J^2 B(iy)^2)=1-B(iy)^2.
$$

Indeed $\overline{E(\gamma+iy)}=E(\gamma-iy)$ and the identity follows from (5) in the pressure supplement, also obtained from (11) of the main proof. Thus the two blocks of $R(iy)$ in (4) both have orthogonal columns of squared norm $1-B(iy)^2$. For the scalar factor, denote $H(v)=-i\theta_1(iv,q)$, $B_4(v)=\theta_4(iv,q)$ as in the pressure supplement (where $B_4$ is called $B$). Equations (5)–(6) there give

$$
 1-B(iy)^2=\frac{H(\gamma+iy)H(\gamma-iy)}{H(\gamma)^2}\frac{B_4(0)^2}{B_4(iy)^2}=\exp(2\Re f(iy)).
$$

For the last equality expand the logarithms of the products in (2) of the supplement using $\log(1-v)=-\sum_{j\ge1}v^j/j$. At index $j$ the $H$ factors give $2(x^{2j}+q^{2j}/x^{2j})(1-\cos(2jy))/(j(1-q^{2j}))$, and the $B_4$ factors give $-4q^j(1-\cos(2jy))/(j(1-q^{2j}))$. Their sum is exactly $2\Re f(iy)$ at this index. Consequently $e^{-f(iy)}R(iy)$ is unitary. On $\Re z=\gamma$ reversing the vertical legs gives $R(\gamma-z)$ with the same scale, so this reversed tensor is unitary too.

Write $Z_{N,s}(z)$ for the zero-field weight sum restricted to $\sum_e\varepsilon_e=s$. For every possible $s$,

$$
 \big| e^{-Vf(z)} Z_{N,s}(z)\big|\le 2^{2N}\qquad(0\le\Re z\le\gamma).
\tag{F2}
$$

To prove it, attach $\exp(i\alpha\varepsilon_e)$ on each edge, $\alpha$ real. At either boundary of the strip, orient vertical lines as above, orient horizontal lines to the right, and cut once through every line, e.g. along the two seams. Now the grid is a product of unitaries on $2N$ spins: order the vertices compatibly with the directions and the edge phases are diagonal unitaries. Tracing (with a permutation if needed) gives precisely $e^{-Vf(z)}Z_N(z,i\alpha)$, of modulus at most $2^{2N}$. Multiply by $e^{-is\alpha}$ and integrate in $\alpha$ with normalized Lebesgue measure on the circle to get (F2) on the boundary. Every entry in (6) of `PROOF.md` is holomorphic on a neighborhood of the closed strip, and the expression in (F2) is $2\pi i$-periodic. The maximum principle on the resulting compact annulus gives (F2) everywhere. The same estimate holds for unrestricted $Z_N(z,0)$ by taking $\alpha=0$.

**Propagation lemma.** Suppose a sequence of nonempty polarization sectors, one per selected side $N\to\infty$, satisfies

$$
 \frac{1}{V}\log Z_{N,s_N}(t_0)\to f(t_0)
\tag{F3}
$$

at some real $0<t_0<\gamma$. Then it does so for every real $0<t<\gamma$. This also holds for the unrestricted sum.

*Proof.* Let $u_N(z)$ be $1/V$ times the log modulus in (F2), less $2N\log(2)/V$. It is nonpositive and subharmonic. On every compact real subinterval of the strip the $u_N$ are uniformly Lipschitz: all allowed vertex weights are strictly positive and have log derivatives bounded independently of $N$, so the derivative of a log of a positive sum of products, divided by $V$, is bounded too. If convergence to zero fails at some real $t_1$, a subsequence is at most $-\eta$ on a fixed subinterval around $t_1$, for some $\eta>0$. On an upper half-disk based on this subinterval and contained with its closure in the strip, compare $u_N$ with the harmonic extension of a nonpositive continuous boundary function supported on the diameter, nonzero there and lying in $[-\eta,0]$. The maximum principle gives a fixed negative upper bound on a smaller disk in its interior. This bound propagates to $t_0$ along a finite chain of overlapping disks inside the strip by the area sub-mean inequality: take a fixed sufficiently small radius $r$ so that disks of radius $3r$ along a compact path lie inside the strip, start with a disk of radius $r$ with the negative bound, and step by distances at most $r$. For any point of the next radius-$r$ disk, its radius-$3r$ disk contains the previous radius-$r$ disk (choose $4r$ clearance along the path); its negative bound is therefore at least $1/9$ as large in absolute value. This contradicts (F3). $\square$

## 4. Consequence for the magnetization

The unrestricted $p(t,0)$ is at most $f(t)$ by Section 3. At $t_0=\gamma/2$, Proposition 1 of `PRESSURE.md` gives the opposite inequality along widths divisible by four: the original and staggered sums agree by the reference-arrow substitution, and the single even-block Perron value raised to the $N$th power is a lower bound on the full trace there. Since the pressure limit exists over all even sides, $p(t_0,0)=f(t_0)$. The propagation lemma applied to the unrestricted sum yields $p(t,0)=f(t)$ on all the real interval.

Let $\mathcal M_t$ be the set of limits of $s_N/(2V)$ along subsequences with (F3) at $t$. The propagation lemma makes this set the same for every $t$. We claim

$$
 \tfrac12\partial_{h+}p(t,0)=\max\mathcal M_t.
\tag{F4}
$$

Indeed each such limit $m$ gives $p(t,h)\ge f(t)+2hm$ by retaining the corresponding summand, proving one inequality. Conversely take $h_j\downarrow0$ positive. Choose even $N_j\to\infty$ so that $|V_j^{-1}\log Z_{N_j}(t,h_j)-p(t,h_j)|$, $2N_j\log(2)/V_j$, and $\log(4V_j+1)/V_j$ are all below $h_j^2$. A maximizing summand $Z_{N_j,s_j}(t)e^{s_j h_j}$ has log divided by $V_j$ at least $p(t,h_j)-2h_j^2$ since there are at most $4V_j+1$ terms. By (F2) its zero-field log divided by $V_j$ is at most $f(t)+h_j^2$, and by $|s_j|\le2V_j$ it converges to $f(t)$. Thus limit points of $s_j/(2V_j)$ lie in $\mathcal M_t$ and are at least $\tfrac12\partial_{h+}p(t,0)$, as required. This proves (F4) and Theorem A. $\square$

## 5. Identification of the field slope at low temperature

Fix weights in the open simplex (1) of `PROOF.md`, and write $p_*$ for the positive fixed-boundary answer proved there. We prove the equality $\tfrac12\partial_{h+}p(t,0)=p_*$ by an argument with boxes only. All boxes in this section have **fixed plus stubs in the staggered variables**, including at nonzero field. Their pressure agrees with $p(t,h)$ by Section 2. We put the field on internal edges only, denoting their set by $\mathcal E$ and their spin sum by $S$.

For $h\ge0$, Jensen's inequality gives the lower bound from the zero-field box expectations:

$$
 p(t,h)-p(t,0)\ge 2 h p_*.
$$

Indeed the expectation of $S$ divided by the area tends to $2p_*$ since all edges whose distance to the boundary diverges have the same limiting mean, and the boundary layer has vanishing density. For the reverse bound large contours must be handled separately; their interiors can be much larger than their supports.

### 5.1. Uniform estimates for small polymers

Use the exact polymer representation of Lemma 1 in `PROOF.md`, with $r=8$; use $w(P)$ for the activity and $|P|$ for the number of sites. Take an integer cutoff $l\ge1$, and call the polymers with $|P|\le l$ small. For any edge $e$, not necessarily central, its spin in a polymer family is $\prod_P\chi_e(P)$ by the same propagation rule as there. The number of internal edges with $\chi_e(P)=-1$ for one small polymer is bounded by $b_l=10^6(l+1)^2$. To see this in the ordinary square, continue a marked edge in both directions along its line to the fixed stubs. A negative sign requires a hit on both sides, and the maximum-norm diameter of the support is at most $l-1$ by side and corner adjacency. Thus the edge lies within $2l$ of any chosen support site, giving the stated loose bound.

Uniformly in the box and a site $v$,

$$
 \sum_{P\ni v}|P|w(P)<1/16,\qquad
 \sum_{P\ni v}(33/32)^{|P|}w(P)\le 1/16.
\tag{F5}
$$

The second is the rooted-tree estimate of Lemma 1. For the first, dominate by the generating series $F(s)$ of rooted trees with eight slots, $F=s(1+F)^8$; $s=1/48$ dominates the sum of absolute local pattern weights. At this $s$, $F\le 1/32$ by iteration since $(33/32)^8/48<1/32$. The bounds also hold with some slack at slightly larger $s$, so the series may be differentiated. Thus $sF'(s)=F(1+F)/(1-7F)\le33/800<1/16$. This proves (F5).

Consider the zero-field probability on the small polymer gas, and let

$$
 m_{e,l}=\mathbb E_{\rm small}\Big[\prod_{P\ \mathrm{present}}\chi_e(P)\Big].
$$

These numbers are positive by the interpolation and nonvanishing in (5) of `PROOF.md`, with all large-polymer multipliers set to zero. Moreover, as $l\to\infty$, $m_{e,l}$ differs from the full zero-field box expectation at $e$ by $o(1)$ uniformly in box and edge. Indeed the log ratios in Lemma 1, with and without cutoff, have identical coefficients through degree $l$, since a larger polymer contributes at degree $>l$. They have the common uniform bound on $|z|\le65/64$ proved there (the same two paths start at any marked edge). Cauchy's estimate and the resulting geometric tail bound prove the assertion for the logs and hence for the means.

### 5.2. Small-polymers comparison with deletions and field

Let $B$ now denote the union of the supports of the large polymers in a fixed allowed family, and fix their spin contribution $\xi_e\in\{+1,-1\}$ on every edge. Given these polymers the remaining allowable small polymers avoid $B$ and its neighbors. Put

$$
 S_\xi=\sum_{e\in\mathcal E}\xi_e\prod_{P\ \mathrm{present,\ small}}\chi_e(P).
$$

For $0\le h\le1/(2b_l)$, let $\mathbb E_{B,h}$ denote expectation on this restricted small gas reweighted by $\exp(h S_\xi)$. There are constants $C_l$ of at most polynomial growth in $l$ such that

$$
 \mathbb E_{B,h} S_\xi\le \sum_{e\in\mathcal E}m_{e,l} + C_l (hV+|B|).
\tag{F6}
$$

Here is a direct coupling proof. Compare to the unrestricted zero-field small gas by resampling the indicator of one uniformly chosen small polymer at each step in both systems with the same uniform $[0,1]$ random number. A stationary coupling exists by averaging the iterates of any initial coupling of the two Gibbs laws in this finite state space; the marginals are preserved by the resampling. Include the deleted indicators in the first gas as fixed zeros. Put $d_P$ equal to the probability of disagreement at $P$ in this coupling.

In the unrestricted gas the conditional probability of occupation is $w(P)/(1+w(P))$ if no other incompatible polymer is present and zero otherwise. In the restricted gas it is zero for a deleted or blocked polymer, otherwise $w(P)e^u/(1+w(P)e^u)$ for some $|u|\le2h b_l$, since at most $b_l$ edge signs change. This last expression differs from its value at $u=0$ by at most $2e h b_l w(P)$ by the mean value theorem, using Euler's number $e=\exp(1)$. By stationarity, $d_P$ equals the disagreement probability just after that indicator is updated (all other updates leave it unchanged). Consequently

$$
 d_P\le w(P)\left[2e h b_l+\mathbf 1_{P\ \mathrm{deleted}}+\sum_{Q\ne P:\,Q\text{ incompatible with }P}d_Q\right].
$$

Summing after multiplication by $|P|$ and using (F5), with at most $9|Q|$ sites in the closed neighborhood of a support, yields

$$
 D_*:=\sum_P|P|d_P\le \frac{2e h b_l V+9|B|}{16}+\frac9{16}D_*.
$$

In any pair of samples the difference of $S_\xi$ is at most $2 b_l$ times the number of disagreeing indicators. Its mean in the unrestricted gas is $\sum_e\xi_e m_{e,l}\le\sum_e m_{e,l}$. This proves (F6), for example with $C_l=10(b_l+1)^2$.

### 5.3. Summing the large supports

Integrate (F6) from $0$ to $h$ at fixed large family, then average over the large family in the full zero-field box law. This gives

$$
 \log\mathbb E_{0} e^{h S}
 \le h \sum_e m_{e,l}+C_l h^2 V+\log\mathbb E_0 e^{C_l h |B|}.
$$

For any specified list of distinct large polymers, the probability that all are present is at most the product of their weights: if compatible, the remaining sum is restricted to a subset of the zero-field gas, and all activities are nonnegative. As $|B|$ is the sum of sizes of the large polymers present, expanding the exponential as a product over indicators yields

$$
 \log\mathbb E_0 e^{C_l h |B|}
 \le \sum_{P:\, |P|>l} w(P)\big(e^{C_l h |P|}-1\big)
 \le \frac{C_l hV}{16}\left(\frac{65}{66}\right)^l
$$

whenever $e^{C_l h}\le65/64$. Indeed $e^u-1\le u e^u$ for $u\ge0$, and summing (F5) over $v$ counts each polymer $|P|$ times. Divide by $hV$, take the infinite-box limit and then $h\downarrow0$ with $l$ fixed. The uniform cutoff approximation of Section 5.1 and $C_l(65/66)^l\to0$ give $\partial_{h+}p(t,0)\le2p_*$ on sending $l\to\infty$. This proves agreement at the initial low-temperature point. Theorem A transports the answer to all spectral parameters with the same $q,x$, proving Theorem B. $\square$

## 6. Relation to earlier work

The field definition is the alternative allowed in [P]. We use a direct proof of the Lee–Yang disk property in its multiaffine contraction form. The scalar pressure computation in the supplement is adapted from the companion solution to PC-90717, based on the Baxter functional-equation method. The step specific to Theorem A is to project the partition sum on a fixed polarization *before* using the complex-rapidity bound and to propagate the zero exponential penalty separately for each sequence of sectors. Theorem B combines this with the low-temperature two-ray argument and the small/large polymer comparison above. No statement about positive polarization on the remaining spectral families follows just from the convexity and existence arguments.
