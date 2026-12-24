# Quantitative tangent growth in the equilibrium hard-disk gas

## Results and scope

Use exactly the gas, ambient derivative, measure and order of limits in PC-90785. Write $\rho=\tilde n$, $\ell=\log(1/\rho)$, $d=2N$, $U=N\bar\nu_0/2$. Outside a null set there are ordered logarithmic singular-value rates $\lambda_1\ge\cdots\ge\lambda_{2d}$, with $\lambda_{2d+1-i}=-\lambda_i$ and $\lambda_1=\underline\lambda=\overline\lambda$. Put $H_r=\sum_{i=1}^r\lambda_i$, $1\le r\le d$. We prove:

1. For all sufficiently small $\rho$,
   $$
   \limsup_{N\to\infty}\mathbb E_{\mu_N}|H_d/U-\ell|\le C. \tag{1}
   $$
   Thus the sum of the positive rates has its leading coefficient, with a bounded normalized error in mean absolute deviation. This concerns singular-value rates directly, not an invocation of an entropy formula.
2. In particular, for every $c<1/4$,
   $$
   \lim_{\rho\downarrow0}\limsup_{N\to\infty}
   \mu_N\big((M_N\setminus G)\cup\{x\in G:\underline\lambda<c\bar\nu_0\ell\}\big)=0. \tag{2}
   $$
3. For every $0<\eta<1$, uniformly for $N\rho\ge1$, $0<\rho<1/4$,
   $$
   \mathbb E_{\mu_N} H_r\le C_\eta U\ell\,(r/N)^{1-\eta}. \tag{3}
   $$
   In particular $\mathbb E\lambda_1\le C'_\eta N^\eta\bar\nu_0\ell$. This is **not** a uniform-in-$N$ upper half of the logarithmic law. For a fixed positive fraction of the spectrum, (1) and (3) give genuinely two-sided information; a consequence is spelled out at the end.

These are partial results. They do not decide the front-speed law, give a lower prefactor above one, or complete Milestone 1. No independence of successive collisions or ergodicity of the gas is assumed.

Change length and speed units to $a,v_0$, hence the time unit to $a/v_0$. Below, $L=\sqrt{N/\rho}$, $V=L^2$, $\tau=1/\rho$, $\bar\nu_0=2\sqrt\pi\rho$ and $U=N\sqrt\pi\rho$. All rates return to the original units by multiplication by $v_0/a$. Constants without subscripts are absolute and may change from line to line.

## 1. Equilibrium and collision flux

Let $Z_j$ be the admissible configuration volume of $j$ labelled centers in the **same** torus, $Z_0=1$. Inserting one center leaves at least $V(1-\pi\rho)$ area. Hence the joint position density of any $m$ specified labels on admissible tuples lies between

$$
 V^{-m}(1-m\pi\rho)\quad\text{and}\quad V^{-m}(1-\pi\rho)^{-m}. \tag{4}
$$

Indeed, divide the volume of extensions by $Z_N$. For the lower bound use $Z_N\le V^m Z_{N-m}$ and exclude bad extensions by the union bound, each center under the remaining equilibrium being uniform by translations. The upper bound follows by insertion. These same estimates apply to the interior trace at one contact by using the extension volumes there (the extra equality sets in the extension integral have zero volume).

Write $g_{ij}=v_i-v_j$. The velocity is a standard Gaussian vector projected to the zero-sum subspace, rescaled to radius $\sqrt{2(N-1)}$. The Gaussian radius is independent of direction. In particular

$$
 \mathbb E|g_{12}|^2=4,\qquad \mathbb E|g_{12}|\to\sqrt\pi,
 \qquad \mathbb E|g_{12}||g_{34}|=\pi \quad(N\ge4). \tag{5}
$$

For degree two these are exactly the Gaussian expectations: projection leaves differences unchanged and the squared Gaussian radius has mean $2(N-1)$. For degree one its radius divided by $\sqrt{2(N-1)}$ tends to one in mean, by the variance of its square. A difference of two planar standard Gaussians has mean length $\sqrt\pi$ by polar integration.

Here is the flux rule used throughout. For a pair $i,j$ put $q_i=q_j+e$, $e\in S^1$. Its incoming measure per unit time is

$$
 Z_N^{-1}\mathbf 1_{\rm admissible}\,(-g_{ij}\cdot e)_+\,de\,dq_j\prod_{b\ne i,j}dq_b\,d\sigma(v), \tag{6}
$$

where $de$ is angle and $\sigma$ is the normalized velocity law. One can use outgoing velocities and the positive dot product instead. Denote the sum over unordered contacts by $F$; integrals against it are expected sums of contact marks per unit time. In particular

$$
 F(1)\le (1-\pi\rho)^{-2}\binom N2\,2\mathbb E|g_{12}|/V. \tag{7}
$$

For clarity, this rule and global regularity can be obtained by stopping. Initial boundary points are null. Until the first singularity or accumulation, each regular branch is locally smooth and invertible by reversing the velocities. The tube of trajectories at a single boundary has volume element (6) times the time element: in the relative position coordinate the normal speed is $|g_{ij}\cdot e|$. Reflection preserves the sphere law and exchanges inward and outward flux. Thus free tubes, including any fixed finite number of transversal reflections, transport volume without change. In particular the regular fixed-time map on its surviving domain preserves volume onto its image. The first tangency or multiple contact after finitely many regular impacts has null initial volume: at the last free flight the singular data have zero boundary measure (an extra contact imposes an independent position equality, tangency a velocity equality). Their free tubes are null by the smooth parametrization by boundary data and time, and one can pull back from a rational time in that flight by the surviving map. The same argument excludes hits at prescribed times using regular boundary data with the time fixed.

For regular impacts before stopping in a bounded interval, mapping an initial point with a marked impact to its incoming state and elapsed time is injective by backward uniqueness. On each smooth itinerary the same tube Jacobian applies, and the regular domains admit countable charts. The expected count is therefore at most the interval length times (7), excluding accumulation almost surely. Apply both directions of time and countably many intervals. This proves $\mu_N(G)=1$ and invariance modulo null sets. The flux bound is now equality for arbitrary nonnegative marks with the measure (6): almost every incoming state has a short regular flight backwards; its tube and invariance show that almost every such state has regular continuation in both directions, by Fubini. Thus the marked map covers almost every boundary-time datum. In what follows, marks may include deterministic features of the future.

## 2. From a single-time count to a collision-rate estimate

Let $Y$ count actual impacts in a unit interval at equilibrium. We claim

$$
 \limsup_{N\to\infty}\mathbb E|Y/U-1|\le C\sqrt\rho. \tag{8}
$$

For fixed velocities count in $X$ each unordered pair whose free continuation from the initial data would cross its contact circle inwards in this interval and whose relative speed is less than $(L-2)/2$. In relative torus positions the area for that pair is $b_{ij}=2|g_{ij}|\mathbf 1_{\{|g_{ij}|<(L-2)/2\}}$. Indeed integrate the incoming parametrization $e-tg_{ij}$ over $0<t<1$; there is no second incoming hit, nor overlap at the initial time, since distinct lifted circles are separated by at least $L-2$ and a line enters a given circle at most once. In general, without a speed cutoff, the integral with multiplicity over a window of length $h$ is $2h|g_{ij}|$; a nonnegative weight of the hit time can be integrated in the same parametrization.

By (4) and (5), $\liminf_N\mathbb E X/U\ge 1-2\pi\rho$. For two distinct disjoint pairs their simultaneous area fraction before exclusions is $b_{ij}b_{kl}/V^2$, and for pairs sharing one label the same formula holds by fixing that center. Apply (4) with four or three labels. Shared-label terms in $\mathbb E X^2$ are $O(N^3/V^2)$ by (5) and Cauchy–Schwarz, and the diagonal contributes $O(U)$. The disjoint terms use $\mathbb E b_{ij}b_{kl}\le4\pi$. Consequently $\limsup_N\mathbb E X^2/U^2\le(1-\pi\rho)^{-4}$, so $\limsup_N\mathbb E|X/U-1|\le C\sqrt\rho$.

For a contact $ij$ define a third-label mark: sum over $p\in\{i,j\}$ and $b\notin\{i,j\}$ all free incoming hits of $p,b$ in the next $h$ units using the snapshot velocities, weighted by $f(t)\ge0$ at time $t$. Either the incoming or the outgoing snapshot can be used. Its total flux integral is at most

$$
 C U\rho\int_0^h f(t)\,dt. \tag{9}
$$

Indeed bound the three-label density by (4), integrate the third position with the multiplicity formula above, then integrate the root contact angle. The velocity factor $\mathbb E|g_{ij}||g_{pb}|$ is bounded by 4 and $N^3/V^2=O(U\rho)$. For outgoing data use the outgoing version of (6).

Any unrealized candidate in $X$ can be charged to the first actual collision of either endpoint before the predicted hit. That collision must involve a third label; the two candidate endpoints still have their original velocities just before it. Their free continuation witnesses the candidate in the incoming mark with $h=1,f=1$. Distinct spoiled candidates at that contact use distinct pairs. Hence $Y\ge X-Z$ where $\mathbb E Z\le C U\rho$. Now $\mathbb E|Y/U-1|=2\mathbb E(1-Y/U)_++\mathbb E Y/U-1$; (7) and the bound for $X$ prove (8).

## 3. Differential, volume, and existence of rates

Use full ambient variations $(u,z)=(\delta q,\delta v)$. Free flight for time $s$ gives $(u+sz,z)$. At a hit let $n$ have entries $e/\sqrt2,-e/\sqrt2$ on the pair and zero elsewhere, and $p$ the analogous vector with $e$ rotated by a right angle. Put $\beta=n\cdot v<0$, $R=I-2nn^T$. The tangent jump at a common reference time is

$$
 (u,z)\longmapsto(Ru,R(z+Ku)),\qquad
 K=-2\sqrt2\,\beta\left(p-\frac{p\cdot v}{\beta}n\right)
 \left(p-\frac{p\cdot v}{\beta}n\right)^T. \tag{10}
$$

Indeed the time shift is $-n\cdot u/\beta$, so the normal changes by $\sqrt2\,p p^T(u-v(n\cdot u)/\beta)$. Differentiating reflection and undoing the time shift gives (10). In particular $K$ is positive rank one, supported on the pair, with

$$
 \kappa=\operatorname{tr}K=2|g_{ij}|^2/|e\cdot g_{ij}|,
 \qquad F(\kappa+\log^-\kappa+1)\le C U. \tag{11}
$$

Here $\log^-x=\max(0,-\log x)$. The flux cancels the denominator of $\kappa$ and $\kappa\ge2|g_{ij}|$ bounds the small-value term after multiplication by $|e\cdot g_{ij}|$. This uses (4)–(6).

These maps are symplectic by their displayed forms. For their product $D_t$ the singular values come in reciprocal pairs since $D_t^{-1}$ is orthogonally equivalent to $D_t^T$. Thus $f_t^{(r)}=\log\|\bigwedge^r D_t\|$ is nonnegative; it is the sum of the first $r$ log singular values. Over any subinterval of a unit interval the forward and inverse log exterior norms are bounded by $2d+\sum\log(1+\kappa)$ over that unit interval: the free shear costs at most $2d$ per unit time, and only one singular value of the kick exceeds one. This majorant is integrable by (11).

Here are details of the limiting argument so no ergodic-component hypothesis is hidden. For a measure-preserving map $T$, nonnegative integrable subadditive functions $f_{n+m}\le f_n+f_m\circ T^n$ have $f_n/n$ convergent almost surely. Indeed $g=\liminf f_n/n$ is integrable by Fatou, $g\le g\circ T$, hence equality almost surely. Fix $b>0$. Wherever possible take a block of length $j\le K$ with $f_j\le j(g+b)$, otherwise take length one and pay $R_K=f_1$ there, zero elsewhere. Greedily concatenate up to the final fewer than $K$ steps, paid separately at cost $f_1$ per step. The latter cost divided by $n$ tends to zero almost surely by summable tails of an integrable variable at multiples of any positive number and the union bound for tails of the resulting event series. The averages of $R_K$ have supremum exceeding $a>0$ on a set of measure at most $\mathbb E R_K/a$: for lengths at most $J$, scan an orbit segment of length $M$, taking a witnessing block whenever possible, skipping a single step otherwise. All marked starts among the first $M$ are covered by selected blocks with total length at most the sum of $R_K$ through $M+J$ divided by $a$. Integrate, send $M$ to infinity, then $J$ to infinity. Since $R_K\downarrow0$ almost surely, the supremum vanishes almost surely in the limit $K\to\infty$. Subadditivity gives $\limsup f_n/n\le g+b$; take a countable sequence $b\downarrow0$.

Apply this to $T=\Phi_1$ and integer exterior log norms. The unit-interval majorant above divided by the interval index tends to zero almost surely by the same summable-tail argument, so the limits hold through **all** noncollision times. Differences of successive limits give the rates claimed in the statement.

For the horizontal initial graph $z=0$ write its evolution as $(A u,BA u)$, starting at $A=I,B=0$. Free propagation gives $A\mapsto(I+sB)A$, $B\mapsto B(I+sB)^{-1}$; at a hit $A\mapsto RA$, $B\mapsto R(B+K)R^T$. Thus $B$ is positive semidefinite and the least singular value of $A$ is at least one. Define

$$
 W=|\det A|\det(I+\tau B).
$$

For fixed $N,\rho$ we have $t^{-1}\log W(t)\to H_d$. To see this, the full product factors as

$$
 D_t=\begin{pmatrix}A&0\\BA&A^{-T}\end{pmatrix}
 \begin{pmatrix}I&X_t\\0&I\end{pmatrix},\qquad
 X_t=\int_0^t A^{-1}A^{-T}\,ds. \tag{12}
$$

The lower-right Schur complement follows from symplecticity; differentiating $A^{-1}$ times the upper-right block gives the integrand on free flights and there is no jump. Thus $\|X_t\|\le t$. Each wedge of $d$ columns of the first factor has volume at most $|\det A|\sqrt{\det(I+B^2)}\le W$: the horizontal columns have least singular value at least one, so any subfamily has volume at most the full horizontal volume, and the remaining columns have norm at most one. This bounds $\|\bigwedge^d D_t\|$ by $\binom{2d}d^{1/2}(1+t)^d W$. Conversely projecting the horizontal image by $(u,z)\mapsto u+\tau z$ gives $W\le (1+\tau^2)^{d/2}\|\bigwedge^d D_t\|$. Both comparisons are used only as $t\to\infty$ at fixed parameters.

## 4. Counting logarithmic volume gains

Between impacts $\dot B=-B^2$, so

$$
 0\le (\log W)'=\operatorname{tr}\big(B(I+\tau B)^{-1}\big)\le d/\tau.
$$

At a hit write $K=\kappa zz^T$ with $|z|=1$ (here $z$ denotes the kick direction). The rank-one determinant identity gives the jump

$$
 J=\log\big(1+\tau\kappa\,z^T(I+\tau B^-)^{-1}z\big).
$$

Let $s$ be the time since the latest earlier hit involving **either** label, or infinity if neither has yet hit since the start. For this fixed pair-supported vector, $b=z^TBz$ satisfies $\dot b\le-b^2$ by Cauchy–Schwarz, and unrelated contacts leave it unchanged. Hence $b^-\le1/s$ (zero in the infinite case). Applying Cauchy–Schwarz to the positive matrix and its inverse gives

$$
 \ell-\log^-\kappa-\log 2-\log^+(\tau/s)
 \le J\le\ell+\log(1+\kappa), \tag{13}
$$

where $\log^+x=\max(0,\log x)$ and the gap cost is zero at infinity.

Charge a positive gap cost to the earlier hit. From its **outgoing** snapshot the later pair must hit under straight continuation, because neither label was interrupted. For a changed partner this is bounded by (9) with $f(t)=\log(\tau/t)$ on $(0,\tau)$, whose integral is $\tau$. For the very same pair there can be only one next uninterrupted hit, and its flight covers at least $L-2$ in relative distance, because the initial circle is outgoing. Thus charge at most $\tau|g_{ij}|/(L-2)$ for that case. By (5)–(6) the total expected cost per unit time charged at earlier hits is at most $C U(1+\tau/(L-2))$. Each earlier hit can charge several different later pairs but at most once per such pair before its next interruption, which is covered by the sum in (9).

For integer $n$, use (11), (13), the drift bound and stationarity on each of the $n$ unit intervals. The triangle inequality gives

$$
 \mathbb E\left|\frac{\log W(n)}{nU}-\ell\right|
 \le \ell\,\mathbb E|Y/U-1|+C(1+\tau/(L-2)). \tag{14}
$$

The term $d/(U\tau)$ is absolute. First send $n\to\infty$ by Fatou and (12), then take the upper limit in $N$ at fixed $\rho$. Since $\sqrt\rho\log(1/\rho)$ is bounded, (8) proves (1). Finally $\lambda_1\ge H_d/d$ and $U/d=\bar\nu_0/4$ give (2) by Markov's inequality. For later use the **upper** half of (13) alone yields $\mathbb E H_d\le C U\ell$ for all parameters, without the gap term.

## 5. A uniform bound for a fixed Euclidean cluster

We give the geometric argument needed for (3). For each $k$, a regular finite trajectory of at most $k$ equal unit-diameter disks in the Euclidean plane with no external impacts has at most $K_k<\infty$ collisions, independent of duration and energy. Only existence of a bound is needed.

**Short intervals.** Subtract center-of-mass motion and rescale time to total configuration speed one (zero speed is trivial). Work first on an interval of length at most $\delta\le 1/8$. Use the set of active pairs, those colliding in the interval. Write $n_e(q)$ for the configuration unit normal of pair $e$, defined even away from contact as the gradient of its distance divided by $\sqrt2$. Every velocity impulse has form $b n_e$ with $b>0$. All these normals have scalar product at least $c_k>0$ with one fixed unit vector: take initial positions translated separately in each active connected component to put one of its centers at zero, and normalize the resulting configuration vector. Its norm before normalization is at most $2k^{3/2}$ since each active edge initially has length at most $1+2\delta$. On contact its unnormalized dot product is at least $(1-2\delta)/\sqrt2$. In particular any consecutive impulses with sum of strengths $A_0$ have net length at least $c_k A_0$.

Let $A_*$ be the sum of strengths throughout the interval. For any velocity snapshot $w$, the scalar $n_e(q(t))\cdot w$ is continuous and has free derivative at least $-2A_*$: the Hessian of pair distance divided by $\sqrt2$ is positive semidefinite with norm at most 2 at distances at least one, $|v|=1$, and $|w-v(t)|\le A_*$. This uses the Euclidean, not periodic, pair distance.

Take any consecutive block of collisions containing every active pair. Denote its strength by $B_*$, and the strengths strictly to the left and right by $A_-,A_+$. Let $w_-,w_+$ be the velocities just before and after the block. For each active pair, at one of its block hits the absolute scalar products of its normal with either $w_-$ or $w_+$ are at most $2B_*$: the incoming absolute normal speed is half the impulse and the velocity discrepancy is at most $B_*$. Thus at earlier hits the scalar product with $w_-$ is at most $2B_*+2\delta A_*$, and at later hits the scalar product with $w_+$ is at least its negative. Let $P_-,P_+$ be the net impulses on the left and right. Conservation of speed gives

$$
 \tfrac12 c_k^2 A_-^2\le |P_-|^2/2=P_-\cdot w_-\le A_-(2B_*+2\delta A_*),
$$

and the same estimate on the right with $-P_+\cdot w_+$. Hence $A_*\le (1+8/c_k^2) B_*+(8\delta/c_k^2)A_*$. Choose $\delta$ depending only on $k$ so the last coefficient is at most $1/2$. Every complete block consumes a fixed fraction of total strength. Greedily take shortest successive complete blocks, leaving a final incomplete block. There are at most a bounded number of complete blocks. Each minus its final hit, and the remainder, omit at least one pair. Induction on the number of active pairs now bounds the count in the short interval, starting from zero. The same constants apply to subintervals.

**Arbitrary durations.** Induct on the number of disks, one disk being trivial. Center the positions and velocities and normalize speed as above. Choose time zero at the minimum of $|q|$ on the trajectory segment, with value $r_0>0$. Treat either side as forward motion, using time reversal if necessary and counting a possible hit at zero separately. On that side $q\cdot v$ starts nonnegative, increases with slope one in flight and has positive jumps, since $q\cdot n_e=1/\sqrt2$ at a hit. Hence $|q(t)|\ge t$. Also

$$
 |q(t)-t v(t)|\le r_0:
$$

the vector is constant on flights and its squared length drops by $2t q\cdot\Delta v$ at a hit. Thus for $t\ge T=D_k r_0$ the vector $q(t)/t$ changes from $q(T)/T$ by at most $1/D_k$, integrating the derivative bound $r_0/t^2$.

A centered configuration of norm $r$ has some projected gap of at least $b_k r$, $b_k=k^{-3/2}$: project along a center of norm at least $r/\sqrt k$ and sort. At $T$, if reached, apply this to $q(T)/T$. Take $D_k$ so large that $2/D_k<b_k/2$ and $b_k T/2>1$ (uniformly, since $r_0\ge1/\sqrt2$). The two groups then stay separated by more than one throughout the tail, so induction bounds its count. Up to $T$, if $r_0\le 4/b_k$, a bounded number of the short intervals suffice. Otherwise divide into intervals of length at most $b_k r_0/4$. At each left endpoint the projected gap is at least $b_k r_0$, and relative displacement is at most twice the interval length, again separating two groups. The number of intervals is bounded in terms of $k$ only. Induction applies on each; endpoints can be counted separately. This proves the Euclidean assertion.

## 6. Size of the future component at a collision

Fix $h=\alpha\tau$ and a root contact at time zero under outgoing flux. Join the root labels and draw all edges of collisions in $(0,h]$. Let $m$ be the size of the root's connected component, ignoring the order of its edges, and $S$ its sum of squared speeds at zero. These labels have no external impacts in the window. We claim that for some absolute $C_0$,

$$
 F\{m=j\}\le C_0 U(C_0\alpha)^{j-2},\qquad 2\le j\le N. \tag{15}
$$

In the notation $F\{\cdot\}$ the pair specifying the contact is the root in each term of the flux sum. For each fixed $k\ge3$, if $N\rho\ge1$ and $\alpha\le\alpha_0$ for a sufficiently small absolute $\alpha_0>0$, it follows with an additional speed estimate below that

$$
 F\{m\ge k\ \text{or}\ h\sqrt S>L/(16k)\}\le C_k U\alpha^{k-2}. \tag{16}
$$

**Translation variables.** Fix a root pair and a proposed set of $j$ labels containing it. Bound the position density by (4) at the root. Apart from the contact angle, the initial positions have $j-1$ free planar coordinates. Ignore all external restrictions for an upper bound: on the event of interest these $j$ labels evolve as an isolated system. Start with the root component and $j-2$ singletons. List in chronological order only the $j-2$ contacts that merge two previously distinct components. All internal recollisions are allowed.

For a prescribed list of merging label pairs, the initial translation coordinates can be replaced by one common translation and the relative initial shifts at successive merges. Indeed each component keeps the initial origin of one child as origin; replacing the two child origins by one of them and their difference has Jacobian one on the torus. The root labels initially have specified relative position. At a merge time $t$ the two components, referred to their own origins, have internal positions $x_p(t),x_q(t)$ fixed by earlier merge data and initial velocities. They evolve independently up to this merge. For contact normal $e$ the required relative shift is

$$
 e-x_p(t)+x_q(t)\pmod L.
$$

Its absolute Jacobian in $(t,\arg e)$ is $|e\cdot(v_p(t^-)-v_q(t^-))|$. The total Jacobian is triangular in merge order. Specifically, a relative shift inside a child does not depend on any later translation of the whole child. On each regular history these formulas give local smooth changes of variables; one can cover by countably many charts, or integrate with multiplicity, since every realized history is recovered by its times, normals, list, velocities and common origin. Keep only realizable prefixes in constructing the isolated evolutions. Dropping exclusions in an upper integral never requires extending an undefined trajectory: branches with no regular continuation to the specified time contribute zero. Regularity on the actual histories suffices. The common origin integrates to $V$.

**Summing the choices.** At fixed ordered merge times, conditional on any prefix of choices and angles, every still-separated component advances internally to the next time. The sum over available joining label pairs of the angle-integrated absolute Jacobian is bounded by

$$
 C\sum_{p<q}|v_p-v_q|\le C j^2\sqrt{S/j},
$$

using the velocities just before this merge, with $S$ conserved over the isolated set. Thus the sum of the products of Jacobians integrated over angles is at most $(C j^2\sqrt{S/j})^{j-2}$, by successive branching. The root angle integration contributes at most $C|g_{12}|$ after naming the root labels $1,2$. The ordered time volume is $h^{j-2}/(j-2)!$.

For any specified $j$ labels, uniformly in $N$,

$$
 \mathbb E\big[|g_{12}|(S/j)^{(j-2)/2}\big]\le C^j. \tag{17}
$$

Indeed use $|g_{12}|\le\sqrt{2S}$. For any $p\ge1$ the $p$-th moment of $S$ is at most that of the projected Gaussian subvector's squared norm by radial independence and Jensen applied to the squared radius. The covariance on these $2j$ coordinates has eigenvalues at most one. The squared Gaussian norm is therefore dominated by a sum of $2j$ independent squared standard Gaussians, whose integer moment of order $b$ is $2^b j(j+1)\cdots(j+b-1)$ by polar integration. Taking $b=\lceil(j-1)/2\rceil$ and the power-mean inequality proves (17), including $j=2$. Extra fixed powers of $\sqrt S$ cost only constants depending on $k$ when $j\le k$ and the extra power is at most $k$.

Combining (4) and the translation integral with at most $N^2/2$ roots and $N^{j-2}/(j-2)!$ label choices gives the bound

$$
 C^j\frac{N^2}{V}\left(\frac{Nh}{V}\right)^{j-2}
 \frac{j^{2(j-2)}}{((j-2)!)^2}.
$$

The factorial ratio is at most exponential by $b!\ge(b/\mathrm e)^b$ for $b\ge1$. This proves (15). For $j\ge k$ sum the geometric tail for $C_0\alpha_0\le1/2$. For $j<k$ and $h\sqrt S>L/(16k)$, insert the factor $(16k\alpha\sqrt S)^{k-j}\ge1$ since $L/\tau=\sqrt{N\rho}\ge1$. The extra-moment observation after (17) proves (16).

## 7. Exterior growth from layers of contacts

Fix $k\ge3$, $N\rho\ge1$ and first suppose $L\ge8k$. In a block of length $h=\alpha\tau$ classify each contact by the component from that contact to the **end of the block**, including the root pair. It is good if $m<k$ and $h\sqrt S\le L/(16k)$, otherwise bad. The bad count $B_h$ satisfies

$$
 \mathbb E B_h\le C_k h U\alpha^{k-2}. \tag{18}
$$

Indeed extending the window to a full length $h$ after the contact can only enlarge its component and its initial squared speed sum, so (16) applies by stationarity.

A good component lifts to isolated Euclidean motion during its residual window. For every contact edge in it, the initial torus distance at the root time is at most $1+2h\sqrt S$. Lift the positions along a spanning tree using these short representatives. All lifted pair distances throughout the window are bounded by $(k-1)(1+2h\sqrt S)+2h\sqrt S\le k+L/8<L/2$. Thus no other image can enter a collision. Section 5 bounds the number of hits in the component by a constant depending only on $k$, allowing one more for an initial contact. Furthermore a later contact sharing a label with a good one is good: its residual component is a subset of the earlier one, whose total squared speed is conserved throughout. Every chronological chain with consecutive contacts sharing labels and starting at a good contact has length at most a constant $D_k$ by this same Euclidean bound.

For this estimate use the equivalent norm of $(u/\tau,z)$ on variations; time-asymptotic rates do not change. Factor the derivative on a block as pair operations. Immediately before each contact apply to each of its labels the free shear for the time since its own last contact or the block start. Apply the remaining shears at the block end. This is exact because free motion of an uninvolved label commutes with the contact. The operator norm of each such free part is at most $\exp(\alpha)$, and each pair operation is the identity off a space of dimension eight. By (10) the scaled contact has at most one singular value greater than one and that value is at most $1+\tau\kappa$.

Any bad operation following a good one with no intervening operations commutes past it, since opposite types in this order must have disjoint labels. Hence all bad operations can be moved to the beginning while preserving their order. Give each good contact height one plus the maximum height of earlier good contacts sharing a label, with empty maximum zero. Sorting by height just commutes disjoint operations, and there are at most $D_k$ layers of pairwise disjoint contacts.

Let $B=\alpha^{-(k-2)}\ge1$, $P=\log(1+\tau B)$. For a good layer the log exterior norm of order $r$ is at most

$$
 r(\alpha+P)+\sum_{\rm layer}\log^+(\kappa/B).
$$

Indeed the free parts form a direct sum; among the contact singular values contributing to the top $r$, each of the expanding ones costs at most $P+\log^+(\kappa/B)$. Each bad operation separately costs at most $8\alpha+P+\log^+(\kappa/B)$, by its support. The final free part costs $r\alpha$. Summing and applying (11), (18) and $\log^+(\kappa/B)\le\kappa/B$, the expected log exterior norm in this scaled metric divided by $h$ is at most

$$
 C_k P\big(r/h+U\alpha^{k-2}\big). \tag{19}
$$

By submultiplicativity and stationarity this also bounds the expected log exterior norm divided by time for every integer number of blocks. Fatou and the almost sure fixed-parameter limits of Section 3 give (19) for $\mathbb E H_r$.

For $r\le N$ take $\alpha=\alpha_0(r/N)^{1/(k-1)}$ with $\alpha_0\le1$ as in Section 6. The result is

$$
 \mathbb E H_r\le C_k U(r/N)^{1-1/(k-1)}\big(\ell+\log(N/r)\big).
$$

Choose $1/(k-1)<\eta$ and absorb the logarithm by the spare power of $r/N$. If $L<8k$, then $N<64 k^2$ and the general upper bound for $\mathbb E H_d$ from Section 4 suffices after enlarging $C_k$. It also handles $N<r\le 2N$. This proves (3).

**A spectral consequence.** For every small $p>0$ put $r=\lfloor pN\rfloor$. On $H_d\ge(3/4)U\ell$ and $H_r\le(1/4)U\ell$, one has $\lambda_{r+1}\ge U\ell/(2d)=\bar\nu_0\ell/8$. By (1), (3) with $\eta=1/2$ and Markov's inequality,

$$
 \limsup_{\rho\downarrow0}\limsup_{N\to\infty}
 \mu_N\{\lambda_{\lfloor pN\rfloor+1}<\bar\nu_0\ell/8\}\le C\sqrt p.
$$

Thus the leading volume rate cannot be carried by a vanishing fraction of the singular directions. The estimates do not rule out a much larger rate for the first direction: fixed-size cluster control loses uniformity as the cluster cutoff increases. Neither the kinetic operator nor a front-selection assumption enters the argument.
