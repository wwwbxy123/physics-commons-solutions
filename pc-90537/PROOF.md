# From fixed-energy decay to an almost power modulus for the Bernoulli lattice IDS

## 1. Result and external inputs

Consider $H=-\Delta+\lambda V$ on $\mathbb Z^d$, with diagonal $2d+\lambda V_x$, off-diagonal $-1$ on nearest neighbors, $d\ge2$, $\lambda>0$, and independent Bernoulli variables of mean $p\in(0,1)$. Write $Q_r(z)=z+([-r,r]^d\cap\mathbb Z^d)$, $Q_r=Q_r(0)$, and $|x|=\|x\|_\infty$. A solution on a cube means a real function there satisfying $(H-E)u=0$ one layer inside, with no boundary condition. Throughout, $E$ is fixed in a compact interval $J$; bounds are uniform in $E$, not simultaneous in $E$.

**Input (G).** For dyadic integers $s$ large, the following local event has probability at least $1-s^{-\kappa}$, for some $g,\kappa>0$: every solution on $Q_{4s}(z)$ satisfies
$$
 \max_{Q_s(z)}|u|\le e^{-gs}\max_{Q_{4s}(z)}|u|. \tag{1}
$$
All events in (1) are determined by the indicated cube.

**Theorem.** Under (G), for each $\epsilon>0$ there are $c,C>0$ such that, writing $T=\log(1/h)$, $0<h<e^{-e}$,
$$
 \mathbb E\langle\delta_0,1_{[E-h,E+h]}(H)\delta_0\rangle
 \le C\exp\left(-\frac{cT}{(\log T)^{d-1+\epsilon}}\right). \tag{2}
$$
In particular this controls $N(b)-N(a)$ for **all pairs** in $J$, by taking $E=(a+b)/2$ and $h=(b-a)/2$ for small increments. This is not a power of $h$.

Applications and status:

* For $d=2$, $p=1/2$, $\lambda=1$, this proves (2) on a positive-length interval $J=[0,E_*]$ using the published fixed-energy theorem of Ding and Smart [DS, Theorem 1.4]. No preprint theorem is needed in this case.
* For every $d\ge2$, $p=1/2$ and $\lambda>0$ the same conclusion follows **subject to** [LLZ, Theorem 4.4], a preprint result whose multiscale induction is only sketched there. We do not certify that induction. We use only the explicitly stated symmetric law, not extensions suggested in remarks. The implication (G) to (2) works for any $p$.
* The corresponding upper spectral edge follows for the symmetric law: conjugating $4d+\lambda-H$ by the alternating parity sign gives $-\Delta+\lambda(1-V)$. Closed windows avoid endpoint issues. The global Hölder question and even a fixed positive exponent on an edge interval remain open here.

Indeed both cited fixed-energy estimates bound every Dirichlet Green entry by $\exp(O(R^{1-\gamma})-c|x-y|)$, with failure probability $O(R^{-\gamma'})$ for positive $\gamma,\gamma'$. Use the Dirichlet cube $Q_{4s-1}$ in [DS], whose side is unrestricted, or use $Q_{4s}$ in [LLZ] with the following minor adjustment: for (1) cover $Q_s$ by a bounded number of central half-cubes of radius-$s$ Dirichlet cubes contained in $Q_{4s-1}$. This latter covering works for both references. Apply the inverse to the boundary forcing from neighboring values outside each Dirichlet cube. The polynomial boundary size is absorbed in the exponential and $\kappa$ can be decreased. This proves (G).

The proof will improve (1) itself. A dimension counts interior solutions with an exceptionally small outer collar relative to an inner collar. A regular annulus cannot increase this dimension. If it stays positive and unchanged, two continuations with opposite values at one fresh site cannot both work when the solution is appreciable there. Quantitative support makes this a conditional probability loss. First we use very wide annuli, then repeat at polylogarithmic widths, charging possible dimension increases to failed cells.

## 2. A support estimate

Here is a fixed-power-loss version of the probabilistic continuation argument of [LLZ, Sections 2–3]. We give details to avoid a dependence on its results. We need no frozen sites or varying energies. We use a determinant update for the adaptive cuts.

For any $K>0$ and $0<\eta<1$, except with probability $\le \exp(-s^a)$ for some $a>0$, every solution on $Q_s$ with $|u(0)|=1$, $\|u\|_\infty\le e^{Ks}$ has at least $s^{d-\eta}$ sites of modulus $\ge e^{-Cs}$ there. Here and below constants may depend on the fixed parameters. The elementary recurrence, solving for $u(x+e_i)$ at $x$, has coefficients with absolute sum bounded by a constant $D>2$. In particular a value propagates in a prescribed signed coordinate direction: apply the equation one step forward to obtain a value at least $1/D$ as large one or two steps forward, with transverse shift at most one. Starting at the origin this supplies at least $c s$ such sites in $Q_{\lfloor s/10\rfloor}$ at threshold $e^{-C_0s}$.

We detail one amplification. Let $r,r'$ be fixed positive fractions of $s$ (rounded down), $r<r'<s$, and suppose at least $s^b$ sites of $Q_r$ have modulus $\ge e^{-As}$, $0<b<d$. For any $b'<1+(1-1/d)b$ with $b'>1$, the conclusion is at least $s^{b'}$ sites in $Q_{r'}$ above $e^{-A's}$, for a sufficiently large fixed $A'$, except on an event of probability $\le e^{-s^{a'}}$ independent of the solution.

Use the $d$ independent vectors $e_1+e_2,e_1-e_2,e_1+e_3,\ldots,e_1+e_d$. At least one direction has $\ge s^{b(1-1/d)}$ distinct parallel lines meeting the large set. Indeed use coordinates in this real basis and delete one coordinate at a time. The sum of the entropies of these projections of a uniform point is at least $(d-1)$ times its entropy: expand by the chain rule in coordinate order and note that omitting a conditioning variable cannot decrease conditional entropy. Bound each projection entropy by the log of its support size. By symmetry take the direction $e_1+e_2$; a union bound handles all choices.

Write $\ell=\lfloor(r'-r)/10\rfloor$. For each integer $m$ between $r+4\ell$ and $r+8\ell$ take the data on the two back planes $x_1=-m-1,-m$ with transverse coordinates in $[-m,m]^{d-1}$, and the nearest exterior transverse sides of this cross section at $-m\le x_1\le m-1$. These sets lie in $Q_{r'}$ and are disjoint for every third $m$ (each is in the radial layers $m,m+1$). The recurrence in $+e_1$ reconstructs the interior up to plane $m$ from these data, with row norms at most $e^{C_1s}$ by iteration. If the conclusion fails, some such data set has at most $C_2s^{b'-1}$ entries above $e^{-A's}$. Retain just these $k$ coordinates as variables $\theta$, zeroing the rest. The error in each reconstructed value is at most $e^{(C_3-A')s}$. Take $A'$ sufficiently large as specified below. We can union bound over $m$ and the retained sets at cost $\exp(O(s^{b'-1}\log s))$.

Condition on potentials outside $Q_r$. Group the sites of $Q_r$ by lines $(j+t,t,\zeta)$ with $\zeta\in\mathbb Z^{d-2}$ and scan the groups by increasing $j=x_1-x_2$, breaking ties deterministically. For each line, beyond its forward exit (last parameter $t_0$ in $Q_r$), take $\ell$ target sites $(j+1+t,t,\zeta)$ for $t_0<t\le t_0+\ell$. They lie in the reconstructed domain and are disjoint across lines. Source rows (values along the line inside $Q_r$ as linear forms in $\theta$) depend only on earlier groups. Target rows depend only on earlier groups and this group. Flipping a source bit changes each target row by $\pm\lambda$ times that source row. In fact the recurrence first inserts this change one step in $+e_1$ and every further dependency step has first-coordinate increase one or two and transverse displacement at most one. Thus a changed bit can affect only sites with $x_1-x_2$ at least one larger. For equality the path after insertion must always advance by $e_1+e_2$, with coefficient $-1$ at each step. This also excludes other tied lines. The unique path stays inside the reconstruction domain.

Here are details making the adaptive estimate simultaneous in $\theta$. Start $B=I_k$; the width of row $v$ is $(vB^{-1}v^t)^{1/2}$. All rows have Euclidean norm $\le e^{C_1s}$ after increasing $C_1$. Fix $F>A+K+5$ and $U>F+3$. In a group call it active if some source width is at least $e^{-Fs}$, using the matrix before this group. A success means at least half the targets have pre-update width at least $(\lambda/2)e^{-Fs}$. Conditional on the past, on activity the chance of success is at least $p_*:=\min(p,1-p)$: select the first witnessing source, condition on the other bits of its group, and use the row difference and the triangle inequality. This assertion holds for every fixed schedule of updates made after earlier groups.

For an actual $\theta$ yielding the supposed failure, after each group with a pre-update wide target whose truncated value has modulus $\le e^{-Us}$, select just one such row $v$ and set $B\leftarrow B+e^{2Us}v^tv$. Here wide means at least $(\lambda/2)e^{-Fs}$. Each update multiplies the determinant by at least $1+(\lambda^2/4)e^{2(U-F)s}$, whereas the final determinant is at most $e^{C_4sk}$ from the row bound and polynomial number of rows. There are $O(k)$ updates. Also $\theta^t B\theta\le\|\theta\|^2+O(k)\le e^{(2K+2)s}$ for large $s$. Thus every actually large source group is active by Cauchy–Schwarz, provided the truncation error is $< e^{-Us}/2$, ensured by $A'>U+C_3+2$. The case $k=0$ cannot have a large source. A successful group with no update contributes at least $\ell/2$ sites above $e^{-A's}$ for the true solution.

For each fixed list of update positions and selected row indices, run those updates unconditionally; this makes the activity predictable even if the original list was selected with hindsight. If $n$ is the active count and $j$ the number of active successes, $\mathbb E\exp(c_0 n-j)\le1$ for $c_0=-\log(1-p_*(1-e^{-1}))>0$, by successive conditioning. A violating witness has $n\ge s^{b(1-1/d)}$ and $j=O(k+s^{b'-1})=o(n)$. The $\exp(O((k+1)\log s))$ possible lists and the earlier union costs are absorbed by this exponential tail. This proves the amplification. Starting with $b$ slightly below one, finitely many steps with arbitrarily small fixed losses from the map $b\mapsto1+(1-1/d)b$ reach $b>d-\eta$. Choose the finitely many radii between $s/10$ and $9s/10$. This proves the support estimate.

## 3. A dimension process

Work at large radius $L$ and a dyadic width $s$ with $s=o(L)$ and $\log L=o(s)$. Constants below do not grow with $L,s$. Tile the lattice by translates of $[0,s-1]^d$ on the $s$-grid. Call a cell regular if (1) holds at its lower corner. Its test cube is contained within distance $5s$ of every site of the cell. A useful forced version, at any such site $x$, is
$$
 |v(x)|\le e^{-gs}\max_{Q_{5s}(x)}|v|+e^{C_5s}\|f\|_\infty,\qquad (H-E)v=f. \tag{3}
$$
Only the equation one layer inside the test cube is needed. Indeed correct the residual by a function of supremum at most $e^{C_5s}\|f\|_\infty/2$, constructed by the forward recurrence with zero data on the two back planes and the lateral boundary. Apply (1) to the corrected solution. The same correction works on any radius-$L$ cube with cost $e^{C_6 L}$.

For $r\ge100s$ define the collars, using radial coordinates $|x|$,
$$
 A_r=[r-8s,r],\qquad B_r=[r-40s,r-32s].
$$
We also write $A_r u,B_r u$ for restrictions. On the finite-dimensional space of solutions on $Q_r$, let $k_r$ be the nonpositive index (number of nonpositive eigenvalues) of
$$
 q_r(u)=\|A_r u\|_2^2-e^{-2as}\|B_r u\|_2^2,\qquad a=g/4.
$$
Choose a maximal nonpositive spectral subspace $S_r$ using the Euclidean inner product, with orthogonal projection $P_r$ in this solution space. The nullity is included. Vanishing of $A_r u$ forces $u=0$: the two outer layers determine successive inner layers, solving at a neighbor one step farther out along a maximizing coordinate. In particular $B_r$ is injective on $S_r$. The same recurrence gives
$$
 \max_{|x|=r-t}|u(x)|\le D^{t+1}\|A_r u\|_\infty \qquad(0\le t\le r), \tag{4}
$$
in the sense that every site of radius $r-t$ obeys this bound. We fix deterministic choices whenever needed; all local probability spaces are finite.

A transition goes from $r$ to $R=r+Ms$, for a fixed large integer $M>200$ to be chosen. Take the annulus $D_r=[r-40s,R]$. Test all cells meeting $D_r\setminus(B_r\cup A_R)$. Their test cubes lie in $D_r$. Say the transition is regular if all pass. Otherwise let $m_r$ count failed cells. We claim
$$
 k_R\le k_r+C s^{d-1}m_r. \tag{5}
$$
Indeed constrain the vectors in $S_R$ to vanish on the two outer layers of each failed cell, using $O(s^{d-1})$ conditions per cell. By the inward recurrence on this cubical cell they vanish on the entire cell. For any vector remaining, (3) with zero forcing (or vanishing) bounds its value at every noncollar site of $D_r$ by $e^{-gs}$ times its annular maximum. Thus the maximum is attained on $B_r$ or $A_R$. Iterating along maximizing steps of length at most $5s$ up to a collar gives, with $m=\lfloor(M-10)/6\rfloor$,
$$
 \|B_R u\|_\infty\le e^{-gms}\|B_r u\|_\infty+\|A_R u\|_\infty.
$$
A maximizing chain from a nonzero site strictly increases until reaching a collar; to hit $B_r$ from $B_R$ requires at least $m$ steps. Since $u\in S_R$, $\|A_Ru\|_\infty\le e^{-as}\|B_Ru\|_2$, and all powers of $L$ are $e^{o(s)}$. Consequently
$$
 \|A_Ru\|_\infty\le e^{-gms}\|B_ru\|_\infty,\qquad
 \|A_ru\|_2\le e^{-(g-o(1))s}\|B_ru\|_\infty. \tag{6}
$$
The second inequality uses the one-step estimate at $A_r$. Restriction to $Q_r$ is injective on the constrained space by the maximum estimate and (6), and its image is nonpositive for $q_r$. This proves (5).

For any solution on $Q_R$ and a regular transition with $k_r=0$, put $X_r=\|A_ru\|_\infty$. Then
$$
 X_r\le e^{-gs}\max(\|B_ru\|_\infty,X_R),\qquad
 \|B_ru\|_\infty\le e^{(a+o(1))s}X_r.
$$
Thus $X_R\ge e^{gs} X_r$. In all cases (4) gives $X_R\ge e^{-C_M s}X_r$ for fixed $C_M$.

## 4. Conditional loss when a positive dimension persists

Fix $0<\eta<1$ and reveal the potential on $Q_r$. If $k_r>0$ and there exists a completion to $Q_R$ with regularity and $k_R=k_r$, choose one such reference completion, using the prefix alone. Select a nonzero $u_*\in S_R$ there with $\|B_r u_*\|_\infty=1$, attained at $x_*$. Require the support estimate of Section 2 on all $Q_s(y)\subset Q_R\setminus Q_r$ with $|y-x_*|\le50s$, with a fixed growth constant $K$ chosen below. If no reference is called for, impose no support tests. Call the conjunction of regularity and the required tests a clean transition. The reference itself need not be clean. We claim, whenever $k_r>0$,
$$
 \Pr(\text{clean and } k_R=k_r\mid V|_{Q_r})\le 1-c s^{-\eta}. \tag{7}
$$
In particular no conditional independence of good events is presumed.

Let $\mathcal A$ be the event on the left and suppose it is nonempty. For each completion in $\mathcal A$, the map $u\mapsto P_r(u|_{Q_r})$ from $S_R$ to $S_r$ is an isomorphism by (6), negativity and equality of dimensions. Select $u$ to have the same image as $u_*$. For any two selected solutions $u,v$ their difference $w=u-v$ on $Q_r$ lies in the positive complement, hence
$$
 \|B_r w\|_\infty\le e^{as}\|A_r w\|_2. \tag{8}
$$
Using (6) for $u,u_*$ in (8) shows $\|B_ru\|_\infty\le2$ and $|u(x_*)|\ge1/2$ for large $s$. All selected solutions have annular supremum at most 2 and $\|A_Ru\|_\infty\le 2e^{-gms}$.

Use the signed coordinate propagation of Section 2 in a direction attaining $|x_*|$. Stop when that coordinate in absolute value first reaches $r+3s$. There is a point $y$ within $50s$ of $x_*$ with $|u(y)|\ge e^{-C_7s}$, and $Q_s(y)$ lies in the fresh annulus. Take $K=C_7+2$ in the clean event. Thus at least $s^{d-\eta}$ sites $z$ of the **same fixed patch** $Q_{60s}(x_*)\cap(Q_R\setminus Q_r)$ have $|u(z)|\ge e^{-Hs}$, with $H$ independent of $M$. The sites and $y$ may vary with the completion, but $x_*$ and the patch are fixed given the prefix.

Flipping any one of these bits must exit $\mathcal A$. Otherwise let $v$ be the selected solution after the flip. The discrete Green identity on $Q_{R-1}$ (subtract the two equations multiplied by the opposite solutions and sum; internal edges cancel) gives
$$
 \lambda |u(z)v(z)|\le C L^d e^{-2gms}.
$$
The patch lies in $Q_{R-1}$. No norm of $u,v$ deep in the interior occurs. On $D_r$ use (3) in the first environment for $w=u-v$, whose forcing has modulus at most $\lambda|v(z)|$. Write $W=\|w\|_{\infty,D_r}$. By (8) and the estimate at $A_r$,
$$
 \|B_rw\|_\infty\le e^{(a+o(1))s}(e^{-gs}W+\lambda e^{C_5s}|v(z)|).
$$
At $A_R$ the difference is at most $4e^{-gms}$, and elsewhere outside the two collars the parenthesized bound applies. Absorb the small coefficient of $W$ to obtain $W\le e^{C_8s}|v(z)|+8e^{-gms}$, with $C_8$ independent of $M$. Choose $M$ so $gm>2H+C_8+10$. Then the Green identity and $|u(z)|\ge e^{-Hs}$ give $|u(z)|\le W+|v(z)|< e^{-Hs}$, a contradiction.

Double count these flip edges. Every word in $\mathcal A$ has at least $s^{d-\eta}$ exiting edges, and each outside word is reached at most $C s^d$ times. Bernoulli weights at the ends of each edge have ratio bounded by $(1-p_*)/p_*$. This proves (7).

## 5. Counting transitions

Use $r_j=100s+jMs$, $0\le j\le n=\lfloor(L-100s)/(Ms)\rfloor$, so $n\asymp L/s$. Fix $g_0>0$ sufficiently small depending only on $g,M$. If some solution on $Q_L$ has
$$
 |u(0)|>e^{-g_0 L}\|u\|_{\infty,Q_L}, \tag{9}
$$
then at least $c_1 n$ transitions have $k_{r_j}>0$ or are irregular. Indeed, $X_{r_0}\ge D^{-100s-1}|u(0)|$ by (4). If all but $c_1 n$ steps grew by $e^{gs}$ and the others lost at most $e^{C_Ms}$, choosing $c_1<g/(2(g+C_M))$ and $g_0<g/(4M)$ would contradict (9) for large $L$.

Let $P$ count steps with positive parent dimension. Let $Z$ count those steps among them that are not clean or have a dimension change, i.e. losses of the event inside (7). Successive conditioning by (7) gives
$$
 \mathbb E\exp(c_2s^{-\eta}P-Z)\le1 \tag{10}
$$
for some $c_2>0$, by the same exponential bound as in Section 2. Let $F$ be the number of failed distinct grid cells tested anywhere, and $U$ the number of transitions failing the support test. Any cell is tested in at most two transitions. On a clean transition dimension cannot rise. Total strict decreases are bounded by initial dimension plus total positive increments. Hence
$$
 Z\le U+2F+k_{r_0}+C s^{d-1} F. \tag{11}
$$
We will also use the variant $Z\le U+2F+(1+2F)\max_j k_{r_j}$, by splitting at irregular transitions.

Since the reference point in Section 4 is chosen from the prefix alone, the required fresh cubes individually have their original conditional laws. By a union bound over their centers the conditional probability of a failed support test at a step is $\le C s^d e^{-s^a}\le e^{-s^{a/2}}$. We use this version throughout the counts. Thus for integer $t\ge1$,
$$
 \Pr(U\ge t)\le {n\choose t} e^{-t s^{a/2}}. \tag{12}
$$
For $F$ use a fixed coloring of the grid by residues modulo 12 in each coordinate; within a color the tests use disjoint cubes. There are at most $C(L/s)^d$ candidates. With $c_3=12^d$ and $p_s$ a bound on the failure probability in (1),
$$
 \Pr(F\ge t)\le c_3 {\lceil C(L/s)^d\rceil\choose \lceil t/c_3\rceil} p_s^{\lceil t/c_3\rceil}. \tag{13}
$$
A binomial coefficient with lower index exceeding the upper is zero.

## 6. First pass: stretched-exponential probability

Choose $0<\delta<1/4$ so small that $d\delta<\kappa(1-\delta)/4$ and take dyadic $s\asymp L^{1-\delta}$. Use $\eta=\delta/8$. Then $n s^{-\eta}\gtrsim L^{7\delta/8}$. By (12)–(13) and (G), outside probability $\le C\exp(-L^{b_1})$ for some $b_1>0$, $F,U\le L^{\delta/8}$. We show, with a similar exception,
$$
 \max_j k_{r_j}\le L^{\delta/4}. \tag{14}
$$
This is needed because a single irregular transition at this width might have a large cost in (11).

Use a second grid of root cells of side $s/16$ covering $Q_L$, and successively subdivide by a large fixed dyadic factor $B$, down to side $s_0\in[L^\xi,B L^\xi)$, where $\xi>0$ and $\xi d<\delta/32$. For each cell of side $t$ use (1) at size $t$ and its lower corner. For any fixed $Q_{r_j}$, a root meeting $Q_{r_j}\setminus A_{r_j}$ has its test cube inside $Q_{r_j}$, as do all descendant tests. The latter cubes are nested inside the parent test cube since a child corner is within the parent side length. Say a base cell survives if it and all ancestors fail. At any site outside the outer collar and not in a surviving base cell an $\ell^2(Q_{r_j})$-unit vector in $S_{r_j}$ has modulus at most $e^{-g s_0}$ by a passed test. On the outer collar it has modulus at most $e^{-as}$ by definition. Thus every such vector has at least half its squared mass in surviving base cells for large $L$. Summing over an orthonormal basis, using Bessel at each site, gives $k_{r_j}\le 2s_0^d$ times the number of surviving base cells over all roots. This count works simultaneously for all $j$.

For clarity, a tail bound for this count follows. In a cell of side $t$ let $Y_t$ count base cells below it surviving from that cell downward. At the base $Y_{s_0}\le1$. Otherwise $Y_t=1_{\rm fail}\sum_i Y_{t/B,i}$. If each child has $\mathbb E e^{vY}\le 2$, coloring its siblings as in (13) and applying Hölder over colors gives
$$
 \mathbb E\exp((v/c_3)\textstyle\sum_i Y_i)\le 2^{B^d/c_3}.
$$
Cauchy–Schwarz on the parent failure event gives $\mathbb E\exp((v/(2c_3))Y_t)\le 1+t^{-\kappa/2}2^{B^d/(2c_3)}\le 2$ for large $L$. No parent-child independence is used. Start with $v=\log 2$ and choose $B$ so large that $\log_B(2c_3)<\delta/64$. At every root $v\gtrsim L^{-\delta/64}$, so except with stretched-exponentially small probability no root has more than $L^{\delta/16}$ survivors, by Markov and a polynomial union bound. The number of failed roots is at most $L^{\delta/16}$ with the same type of exception by (13) at side $s/16$, since the number of roots is $O(L^{d\delta})$. Only failed roots can contribute. This proves (14), as $2s_0^d L^{\delta/8}\le L^{\delta/4}$.

Now (9) gives $P\ge c_1 n/2$ outside the indicated exceptions. The variant of (11) and (14) give $Z=O(L^{3\delta/8})=o(ns^{-\eta})$. By (10) this combination has probability $\le\exp(-c n s^{-\eta})$. Thus the probability that **any** solution satisfies (9) is $\le C\exp(-L^{b_2})$ for some $b_2>0$.

This upgrades (G): for all sites in $Q_s(z)$ apply the centered result with $L=s$ on their own radius-$s$ cubes, all contained in $Q_{4s}(z)$. A union bound upgrades (1) with a possibly smaller $g>0$ and $p_s\le\exp(-s^b)$ for some $0<b<1$. In this and subsequent repetitions the geometric constants are fixed anew for the new $g$.

## 7. Two further passes

Suppose (1) has failure bound $p_s\le e^{-s^b}$, $0<b<1$. Choose $A>1/b$ and dyadic $s\asymp(\log L)^A$. Fix $0<\eta<1$. All the preceding transition estimates apply. Let $q=n s^{-\eta}$. By (12), $\Pr(U>c_4q)\le e^{-c q}$ for any fixed small $c_4>0$, since the log binomial cost per failure is $O(\log s)$, using ${n\choose t}\le(en/t)^t$. By (13),
$$
 \Pr(F>c_4 q/s^{d-1})\le C\exp(-c q s^{b-d+1}),
$$
because $s^b\gg\log L$. The initial dimension is bounded by $|Q_{100s}|=O(s^d)=o(q)$. Outside these exceptions, (9) implies $P\ge c_1 n/2$ and (11) implies $Z\le c_2 c_1 q/4$ by choosing $c_4$ small. Using (10) gives
$$
 \Pr(\text{some solution satisfies (9)})
 \le C\exp\left(-c L/(\log L)^{A(d+\eta-b)}\right). \tag{15}
$$
Here $d\ge2$ and $b<1$, so $q s^{b-d+1}\le q$. A first application of (15) and the centered-to-core union bound give (1) with failure $\le e^{-s^{b'}}$ for **every fixed** $b'<1$ sufficiently close to one. Apply (15) once more with that $b'$, choosing $A>1/b'$ close to one and $\eta>0$ small so that $A(d+\eta-b')<d-1+\epsilon$. This proves the desired failure bound for (9).

## 8. Infinite-volume passage

Take $L=\lfloor c_5 T\rfloor$ with $c_5>0$ sufficiently small. Let $P=1_{[E-h,E+h]}(H)$ on the full lattice, $u=P\delta_0$. It is real, $\|u\|_2\le1$, $\|(H-E)u\|_2\le h$, and $u(0)=\langle\delta_0,P\delta_0\rangle\in[0,1]$. The correction following (3) gives an exact solution on $Q_L$ within $h e^{C_6 L}\le e^{-T/2}$ of $u$ in supremum norm. Outside the event in (15) with the final exponent, $u(0)\le 2e^{-g_0 L}+e^{-T/2}$. On that event use $u(0)\le1$. Expectation gives (2) for large $T$, and changing $C$ covers the rest. No finite-volume eigenvalue count or continuity assumption was used.

## References

* [DS] J. Ding and C. K. Smart, *Localization near the edge for the Anderson Bernoulli model on the two dimensional lattice*, Invent. Math. 219 (2020), 467–506. [Text consulted, Theorem 1.4](https://arxiv.org/pdf/1809.09041v3).
* [LLZ] L. Li, S. Liu and L. Zhang, *Localization near the edge for the lattice Anderson-Bernoulli model in general dimension*, [preprint, version 2](https://arxiv.org/pdf/2609.30209v2), Sections 2–3 and Theorem 4.4. Section 2 above adapts the line amplification and adaptive record idea; the stated support variant is proved here. Only the additional all-dimensional application invokes the preprint's multiscale assertion.
