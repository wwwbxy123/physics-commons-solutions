# Dilute steps of the cubic Ising interface (PC-90700)

## 1. Statement and proof strategy

Use the nearest-neighbour Ising model on the cubic lattice, with coupling one and Boltzmann exponent $\beta\sum_{\langle i,j\rangle}\sigma_i\sigma_j$, counting every bond meeting the box once. We use the mixed boundary spins $+1$ for $i\cdot n\ge0$, $-1$ otherwise, and write $Z_n,Z_+$ for the mixed and all-plus partition functions. The projected tension is
$$
\tau^p_\beta(u)=-\lim_{L_1,L_2\to\infty}\lim_{L_3\to\infty}\frac{1}{\beta L_1L_2}\log\frac{Z_{(u_1,u_2,1)}}{Z_+} .
$$
Here and below subscripts of mixed partition functions need not be normalized. We use the existence and convexity theorem in [1, Theorem 1] as in the question. Set $f(m)=\tau^p_\beta(m,0)$, $\sigma(\phi)=\partial_{t+}\tau^p_\beta(t\cos\phi,t\sin\phi)|_{t=0}$, $s=\sigma(0)$, $q=e^{-2\beta}$.

**Theorem 1.** There is a $q_*>0$ such that for $0<q<q_*$ there is a real even analytic germ $a(p)$ on the real line at zero, with $a(p)=2q\cos p+O(q^2)$ locally analytically, such that, writing $D_*=-a''(0)/2=q+O(q^2)>0$,
$$
\beta s=-\log q-a(0),\qquad
\beta(f(m)-f(0))=\beta s |m|+\frac{\pi^2D_*}{3}|m|^3+o(|m|^3).
\tag{1}
$$
The stiffness satisfies $\beta[\sigma(0)+\sigma''(0)]=1/(2D_*)$. In particular the coefficient in the physical units of the question is $\pi^2/[6\beta^2(\sigma(0)+\sigma''(0))]$.

**Strategy.** Transfer in the direction parallel to an axial step. A plane perpendicular to this direction has two kinds of directed bonds. Give a bond with a spin change in the wrong direction a large penalty. This is an exact rewriting by flux conservation, not a restriction on the surfaces. The penalty-free configurations are words of two letters, and the minority letters are the particles. We make a change of orthonormal basis in which the transfer acts on a flat background as the identity (after removing the background pressure), and on an isolated particle by a convolution. Only these two local sectors are diagonalized. Diagonalizing the whole band of monotone configurations by perturbation theory would require unjustified uniform spectral separation.

The local construction below is by convergent power series. Its main estimate is on **collections** of disjoint operator supports acting on a configuration with finitely many defects. The number of sites in a shifted terrace need not be controlled by its defect energy. Instead, after the flat subtractions, a nontrivial collection must see a wrong bond or a particle, and the diagonal transfer penalizes untouched wrong bonds. This distinction matters both for convergence and for handling configurations with bulk droplets.

After extracting the one-particle generator, both signs of the many-body error can be estimated by local close-pair counts on the words, up to a small cost per wrong bond. A fermionic form estimate makes these errors of higher order than the quadratic part of the symbol. We take the infinite-volume limit at fixed slope first. Only then do we use the small-density expansion. The link to the stiffness will use the isolated-step result of Miracle-Solé, with the step displacement and projected length specified explicitly.

## 2. Transfer across a strip and order of limits

Use coordinates $(x,y,z)=(i_1,i_2,i_3)$, $y$ as transfer time, and put $\eta=(1-\sigma)/2\in\{0,1\}$. Write $L,T,H$ for the numbers of sites in the three directions. On an $x,z$ slice $V$, use increasing $x,z$ as positive directions. A **bad** edge has $\eta$ changing from 0 to 1; a down edge has it changing from 1 to 0. Write $b_e$ for the bad-edge indicator and $d=\sum b_e$, counting edges incident to $V$, including exterior bonds. With the mixed boundary at slope $m\ge0$, take $H$ large enough so the bottom is 1 and the top is 0. The exterior left and right columns are $1_{z<h_l}$ and $1_{z<h_r}$, with integer thresholds and $K=h_l-h_r\ge0$, $K=mL+O_m(1)$. Net down flux is $L$ vertically and $K$ horizontally. Thus the number of spatial disagreements is exactly $L+K+2d$.

On the full $2^{|V|}$-dimensional space let $X_i$ flip the spin at $i$, and put
$$
 T_V(t)=q^d\prod_{i\in V}(I+tX_i)q^d .
\tag{2}
$$
This formula also defines an operator for an arbitrary finite $V\subset\mathbb Z^2$ and any fixed exterior spins, always with incident edges. In the physical model $t=q$; we keep the variables independent in constructing a basis. If $c$ is the prescribed mixed end slice, $d(c)=0$. Apart from the common spin-independent factor $e^{\beta\#\text{bonds}}$, the physical partition function is $q^{(L+K)T}\langle c,T_V(q)^{T+1}c\rangle$, with basis vectors denoted by their configurations. All these transfers are strictly positive entrywise and positive definite at $t=q\in(0,1)$. Write $\lambda_{L,H,K}$ for the top eigenvalue of (2) with these exterior thresholds, and use subscript 0 for the horizontal interface, both thresholds 0. Dependence on the separate heights is suppressed.

**Lemma 2.** For each fixed $m\ge0$,
$$
 -\beta(f(m)-f(0))=\lim_{L\to\infty}\frac1L\left(K\log q+\lim_{H\to\infty}\log\frac{\lambda_{L,H,K}}{\lambda_{L,H,0}}\right).
\tag{3}
$$

*Proof.* Here are details justifying the strip order of limits. For fixed $L$ the homogeneous infinite slab of this width, in the other two coordinates infinite, with all side spins fixed equal, has a unique Gibbs state. We recall the short argument. With side spins plus, there is a field $\beta$ for each incident side bond. The pressure per column of $L$ spins is differentiable at zero additional uniform field. Indeed each $x$-column with its internal bonds and side fields has a multiaffine partition polynomial in the down-spin fugacities, nonzero on the **closed** unit polydisk. In the two-component recursion along the column the ratio of the minus to plus partial sum starts at modulus at most $e^{-2\beta}<1$, propagation sends $w$ to $(q+w)/(1+qw)$, and multiplication by the next fugacity and field factor preserves the strict disk. The final sum is nonzero. For fixed $L$ compactness enlarges the radii strictly past 1.

To see explicitly why adding the remaining bonds keeps a uniform enlargement, use a copy of the variable for each endpoint of each such bond and its polynomial $1+q(u+v)+uv$, zero-free on the open unit bidisk. At a shared spin contract two copies by $A+Bu+Cv+Duv\mapsto A+Dw$. Open zero-free radii $r,s$ give radius $rs$: after rescaling, nonvanishing implies $|C+Du|\le |A+Bu|$ on the unit circle, and likewise with $B,C$ exchanged. Integrate the squared inequalities and add to obtain $|D|\le |A|$, with $A\ne0$. This proves the contraction claim. Free boxes in $y,z$ thus have a uniform zero-free disk of radius $>1$ for common fugacity. The normalized logarithms are locally bounded there by factorization over the zeros, taking the branch real at zero fugacity. The real pressure limit exists by tiling boxes and bounding the cut bonds by their total absolute energy, so analyticity at fugacity 1 follows by normal families. The pressures with plus and minus edge conditions in $y,z$ agree with it by the boundary energy bound. Convexity in the additional field then gives equal limiting mean magnetizations for these two conditions. By ferromagnetic monotonicity the plus and minus infinite-volume states exist, and the spatial averages converge to the corresponding averages over the $L$ sites of one column: sandwich interior sites by the infinite-volume law and finite boxes of fixed radius in $y,z$, then increase the radius. Equality of the averages gives equality at each site by stochastic ordering, hence equality of the states by a monotone coupling. Spin reversal handles minus sides.

Compare the two heights $H'>H$ with the same $L,T$. Keep an inner region of height about $H/2$ and exchange the exteriors of the two systems $(H',K)$ and $(H,0)$ across its two horizontal cuts, producing systems $(H,K)$ and $(H',0)$. The exterior fields beyond the cuts are common to both slopes. A bound on the change of the sum of the two log partition functions is $4\beta$ times the expected Hamming distance of coupled inner-rim configurations (one bond per rim site), using a coupling in the appropriate direction for each sign of the bound. Indeed, in the finite Gibbs variational principle keep the two interior marginals, and for each sample of the coupled rims sample the other system's exterior conditional on its old rim. The new sum of entropies is at least the old sum by concavity of conditional entropy under mixing, since each original exterior conditioned on the inside depends only on its rim. The only energy change is on the two systems' cut bonds. The reverse swap proves the opposite estimate.

Both rim laws admit a joint coupling with the same upper and lower bounding laws on collars of thickness tending to infinity inside the common homogeneous regions, by monotonicity. For clarity, take disjoint collars of radius $\lfloor H/10\rfloor$ about the two cuts with their full $x,y$ extent. Condition on their complements and use common monotone heat-bath updates with the extreme boundary conditions on the free ends of the collars, keeping the common fixed side spins. Thus the expected distance per rim site is bounded by the mean difference of the extreme marginals, tending to zero for $H,T\to\infty$, uniformly in $H'>H$. This follows from homogeneous slab uniqueness just proved, by first retaining any fixed smaller radius in $y,z$ for sites far enough from the time ends. Hence the log ratio divided by $T$ changes by $o_L(1)$ under this height change. For fixed $H$, sending $T\to\infty$ gives the log eigenvalue ratio plus $K\log q$ by Perron–Frobenius. The uniform comparison proves the same result with $H\to\infty$ first, followed by $T\to\infty$ and with the height limit of the eigenvalue ratio. Finally the joint $L,T$ limit after the height limit is the one in the question, so these iterated limits give (3). $\square$

## 3. A local normal form

All constructions in this section use only the square lattice in $x,z$. A **flat** configuration is $f_h(x,z)=1_{z<h}$, including the two constant limits. A **clean** configuration is flat or a single step: for some integer $h$, the columns have threshold $h+1$ for $x\le j$ and $h$ for $x>j$. The only horizontal down edge is then at $(j,h)$. The term *locally flat* (respectively *locally clean*) on a connected nonempty set $X$ means that on $X^+$, the set and its nearest neighbours, the spins agree with some such configuration. Write $E(X)$ for the edges with an endpoint in $X$. If a configuration agrees with a clean one outside a finite set and has no bad edges anywhere, it is clean of the same type: monotonicity along every row and column proves this, with the single step allowed to move. In particular if a locally clean input changes only in $X$ and produces no bad edge in $E(X)$, the output is locally clean, by extending the input first. For a flat input it must be unchanged.

We describe precisely the local series calculus used below. A local matrix labelled by $X$ changes spins only in $X$, with entries depending only on input and output in $X^+$. All labels are translation covariant. A grade $n\ge1$ has an extra factor $t^n$ and $1\le|X|\le n$, with $X$ connected. For finite $V$ use only $X\subset V$ and evaluate with the fixed exterior. A gas with activities $S_{n,X}$ is the matrix
$$
 \mathcal G_V(S)=\sum_{\Gamma}\left(\prod_{(n,X)\in\Gamma}t^n S_{n,X}\right)
 \prod_{e\in E(V)\setminus\bigcup_{(n,X)\in\Gamma}E(X)} q^{2b_e},
\tag{4}
$$
where $\Gamma$ is an unordered set of pairs (grade, support); the supports of any two different pairs must have distance $\ge2$, so in particular repeats of a support are forbidden. The indicated factors commute. For (2) the activities are $q^{d_X}(\prod_{i\in X}X_i)q^{d_X}$ at $n=|X|$, where $d_X=\sum_{E(X)} b_e$. Indeed take the connected components of the flipped set.

Multiplying (4) on either side by exponentials of sums of local matrices gives another gas, by grouping all supports in a product by connected components of their union. For each new component use the untouched-edge factors within it, that is, those from (4) on its incident edges not incident to an old activity. This is an identity of formal series: terms on distinct components commute and the interlacings in each exponential supply precisely the multinomial coefficients. It works also for matrix factors overlapping on their fixed neighbours only. An equivalent characterization is that the contribution with union **exactly** a finite set $X$ equals the alternating sum over $Y\subset X$ of the operator for $Y$ times the unused diagonal on $E(X)\setminus E(Y)$, with sign $(-1)^{|X\setminus Y|}$. Spins of $X\setminus Y$ are held fixed in each summand. For connected $X$ this extracts its activity. In particular transpose symmetry is inherited by activities.

Call a series *local with exponential bounds* if its coefficient norms obey
$$
 \sum_{X\ni 0}\|C_{n,X}\|_1\le C^n,
\tag{5}
$$
where the matrix norm is the larger of the absolute row and column sums, maximized over the frozen neighbour spins. The constants below are uniform for $|q|\le q_0$ with a sufficiently small fixed $q_0$; transpose, not complex adjoint, is used for complex parameters. At real parameters all matrices are real.

**Lemma 3 (local dressing).** There are local skew-symmetric series $K_j$ and local diagonal series $B_j$, $j=0,1,\ldots$, of grades $2^j\le n<2^{j+1}$, satisfying (5) with a common constant, analytic in $q$. Starting at $T_V(t)$, make the successive replacements
$$
 R\longmapsto e^{-B_j/2} e^{-K_j} R e^{K_j}e^{-B_j/2}.
\tag{6}
$$
Sums of local matrices in an exponent are restricted to $V$. The limit $R_V$ is a gas with (5). For every activity, a locally flat input gives a zero column; a locally clean input can only give an output with no bad edge in $E(X)$. The series converge for sufficiently small $|t|$ independently of $V$, in the sense of (5), and for each finite $V$ also as matrices. Each coefficient of $B_j$ is a constant plus a linear combination of the spins $\eta_i$ in $X^+$.

### 3.1. The estimate on collections

*Proof of Lemma 3.* We give the construction and convergence proof. Use configurations $\xi$ which are finite changes of clean configurations on the whole plane. Their total number $d(\xi)$ of bad bonds is finite. The set $C(\xi)$ of **all** horizontal changes and vertical bad bonds has size at most $2d(\xi)+1$, by row flux conservation. If $\xi$ is not locally flat on $X$, some edge of $C(\xi)$ lies within distance $4n$ of $X$: otherwise in the rectangle spanned by $X^+$ the rows are constant and vertically nonincreasing. The same argument, using a rectangle with one horizontal down edge and no bad edges, gives local cleanness there. Indeed all but one row are constant and the exceptional row is a single threshold; monotonicity vertically forces the other rows on their respective sides. We use the first observation here and both later.

For a fixed input $\xi$ and a finite set $F$ of sites, allow a collection in (4) only if each activity with locally flat input has $X\cap F\ne\emptyset$. Use the infinite plane in (4), so only finitely many nontrivial unused diagonal factors occur. In this section sum over finite collections only. For nonempty collections sum separately over grades and all output configurations $\zeta$ the absolute values of these terms with weights
$$
 r^{\sum n}\exp\{a(d(\xi)+d(\zeta))-h|F|\}
$$
(in place of the powers of $t$). Denote the supremum by $M_{r,a,h}$. The empty term without the root discount is bounded by 1 if $|q|e^a\le1$. The norm of nonempty collections is initially arbitrarily small with $r$ for fixed $a,h>0$ and sufficiently small $q_0$. In fact the factors $q^{d_X}$ pay the defect weights, and the sum of the possible activities ignoring incompatibility is at most $Cr(1+d(\xi)+|F|)$ by the lattice animal bound (a size $n$ set containing a specified site can be traced by a nearest-neighbour walk of length $2(n-1)$). To ensure uniformity in $d$, take $q_0 e^{a+1}\le1$ and retain $e^{-d(\xi)}$; the nonempty sum is bounded by
$$
 e^{-d(\xi)-h|F|}\big[\exp(Cr(1+d(\xi)+|F|))-1\big].
$$

Suppose now the current gas has the two conclusions about flat and clean inputs at grades $<N=2^j$, and $M_{r,a,h}=M\le\epsilon$, with $2\le a\le3$ and $0<h\le1$. We use $\epsilon$ small. On an input globally clean, any collection of grades $<N$ preserves global cleanness, as each change has no incident bad edge. The nonempty collections with such grades have total weighted norm at most $M$ with $F=\emptyset$. In particular on a globally flat input none are present. We first specify (6) to grades $N,\ldots,2N-1$ using $K=K_j$, $B=B_j$. All equations here are for the gas activities, not for the full operator with arbitrary disconnected factors.

### 3.2. Linear equations within a band

For a clean input on $X$ take the clean-to-bad entries of $K_{n,X}$ (bad means some $b_e=1$ in $E(X)$) as unknowns, set the transposed entries to their negatives, and all other entries to zero. In the indicated band the transformed clean-to-bad part comes from the old source of that grade and the connected products in $RK-KR$ with only grades $<N$ from $R$. No two new factors fit in this band. $B$ has no effect here: a diagonal factor together with old low grades cannot change a globally clean state to a bad one. In $RK-KR$, the empty old collection gives $(q^{2d_X(\zeta)}-1)K_{n,X}(\zeta,\xi)$. Thus the equations making these entries zero are triangular in grade; their denominators have modulus at least $1-q_0^2$. They depend only on the indicated patch, since all products use labels within $X$. A locally clean input can always be extended globally clean to evaluate each equation. On a globally clean configuration, a $K$ acting first creates a bad edge, and a $K$ acting after a clean-preserving old collection also acts by its clean-to-bad entries only.

Here are uniform bounds for these equations. Take $0<\delta\le1/20$, $r_1=r e^{-\delta}$. In a finite square $\mathcal B$ of side $10N+10$ sum over all band supports $X\subset\mathcal B$ and outputs, weighted by $r_1^n e^{a d(\zeta)}$, then take the supremum over globally clean inputs. The source is bounded by $C N^C e^{-\delta N}M$. To see this for an individual collection consisting of one activity, mark a site of $X$ as $F$ and sum over all such sites in $\mathcal B$ (a factor $e^h$ is harmless). For the terms with a nonempty old collection, the same norm of the unknowns is multiplied by at most $2M$ before division. For $KR$, first sum the old collections on the clean input with $F=\emptyset$; the intermediate input is globally clean. For $RK$, on the intermediate state $\rho$ produced by $K$, all old activities have grades $<N$ so none can have locally flat input. Use $F=\emptyset$ again; $e^{a d(\rho)}\ge1$. In both estimates one can drop the final connectivity restriction and the final band cutoff when summing absolute values (retaining the restriction that the old factors are of low grade). Concretely, if $Z$ denotes the sum norm of the unknowns in the square and $Z_0$ the analogous source norm, the estimate is $(1-q_0^2)Z\le Z_0+2MZ$. The connected product with these factors has a unique union label, so summing first over this label does not introduce another multiplicity. The unused diagonal outside the combined support is one, since the original input is globally clean and all changes occur inside. Thus, taking $2\epsilon+q_0^2<1/2$, the same bound with a larger constant holds for the solution.

Define the norm of a generator by summing its absolute column entries with the weight $e^{a|d_X(\zeta)-d_X(\xi)|}$, taking the maximum over all input patches, and then summing over $X\ni0$ and grades with factor $r_1^n$. Write this as $\|K\|_{r_1,a}$. The preceding bound gives
$$
 \|K\|_{r_1,a}\le C N^C e^{-\delta N} M.
\tag{7}
$$
Indeed all relevant supports fit in one square centered at zero; there are only $O((N+1)^2)$ clean restrictions to its one-neighbour enlargement, by the two threshold parameters. We may sum over those restrictions before the maximum, which also bounds transposed entries at any bad input. Skew symmetry bounds row norms as well.

On globally flat input the new diagonal in the band before the $B$ factors is simply the old source: any term linear in $K$ gives zero there, using the old clean-preserving property and transpose symmetry. Multiplication by $e^{-B/2}$ on each side subtracts $B_{n,X}$, since a nonempty old low collection on flat input is zero. For each label prescribe the diagonal values $b_X(f_h)$ of $B_{n,X}$ to be the old source values there, suppressing the grade subscript. A useful extension to all spins is
$$
 b_X(\eta)=b_X(0)+[b_X(1)-b_X(0)]\eta_{p_X}
 +\sum_{l}\gamma_{X,l}\big(\eta_{x_l,l-1}-\eta_{x_l,l}\big),
\tag{8}
$$
where $p_X$ is a fixed site of $X$ in its leftmost column (take the lowest), and $\gamma_{X,l}$ is the difference between $b_X(f_l)$ and the first two terms evaluated at $f_l$. Only $l$ for which the indicated vertical edge can be chosen incident to $X$ are needed: the vertical projection of $X$ is an interval, and outside the corresponding range $f_l$ is constant on $X^+$. Choose the leftmost possible $x_l$. At $f_h$ the only nonzero difference is at $l=h$. This proves the asserted cancellation for every locally flat input. The same marking estimate as for the source proves (7) for $B$, including the sum of absolute coefficients of (8); polynomial factors in $N$ are immaterial.

### 3.3. Closing the iteration

We supply the norm bookkeeping, in particular to avoid a volume factor for old activities attaching anywhere on a large new support. Let $r_2=r e^{-2\delta}$, $a'=a-\delta$, $h\le \delta/20$. First estimate the nonempty collections **without any locally flat component** of the new gas at $r_2,a'$, with no marking. Those not using new generators contribute at most $M$. For terms with $k\ge1$ new generators, expand the four exponentials in (6). Denote their supports in order by $X_1,\ldots,X_k$ with one representative $u_i\in X_i$ each, the input by $\xi$, and the total grade including all old activities by $n$. Every connected component of the union is nonflat on the original input. Here one can expand the product of the new activities into an ordered list for each of the four exponentials and a single middle collection without an extra counting factor: interlace the lists on the distinct components in all possible ways. The factorial denominators of these lists sum to the product of the per-component denominators, and the matrix factors on distinct components commute even after taking absolute values, since they change disjoint spins and do not read each other's changed spins. In particular the representatives can be joined in a labelled forest to sites incident to $C(\xi)$, with sum of edge lengths at most $C_0 n$ for an absolute $C_0$. Indeed in each component containing any representative connect some point to a charge within four times its grade, traverse a spanning tree of the union in both directions, and take the representatives in order of first visit, using lattice distance between successive ones. Coincident representatives are allowed. If $C(\xi)$ is empty there are no such terms.

At the middle factor $R$, call the input and output $\rho,\rho'$. Every old locally flat activity on $\rho$ must meet $F=\bigcup_i X_i^+$, since otherwise it is an unchanged isolated component. Thus the middle factor summed in absolute values at $r$ with weight $e^{a(d(\rho)+d(\rho'))}$ costs at most $(1+M)e^{h|F|}$. Use $|F|\le 5n$ and
$$
 a'(d(\xi)+d(\zeta))\le a(d(\rho)+d(\rho'))+a\sum_{i=1}^k |\Delta_i d|-\delta d(\xi),
$$
where the changes are across the new factors only. These changes are measured on the incident edges. This bound is applicable in the order of matrix multiplication, using the column norms in (7) on either side of the old gas. An old unused bond in the component of a new generator is still counted in the middle factor, as required by the regrouping rule. After paying the generators at $r_1$ and the middle factor at $r$, the radius discount still leaves $e^{-\delta n/2}$ to pay for the forest, by $h\le\delta/20$. We can replace this by the larger product of edge weights $e^{-\delta |u-v|_1/(2C_0)}$. We may now drop the connectivity restrictions except for this forest majorant and the marking requirement at the middle factor.

For detail, first fix the forest on the $k$ labelled representatives, each choosing a parent among them or among $D\le 4d(\xi)+2$ prescribed charge endpoints. At each edge the sum over relative positions costs at most $C\delta^{-2}$, and with a representative fixed the sum over supports and grades is bounded by (7). There are at most $(k+D)^k$ parent lists. The sum of the reciprocal factorials from the four exponential orders is $4^k/k!$. Using $k!\ge(k/e)^k$ and
$$
 \sup_{d\ge0}e^{-\delta d}(1+(4d+2)/k)^k\le (C/\delta)^k
$$
(by maximizing $(1+4x+2)e^{-\delta x}$) bounds all new contributions by
$$
 (1+M)\sum_{k\ge1}\big[C\delta^{-3}(\|K\|_{r_1,a}+\|B\|_{r_1,a})\big]^k .
\tag{9}
$$
The same proof bounds the single new activity terms on a globally flat input, restricted to $X\ni0$, with $e^{a'd(\zeta)}$: use the origin as the forest root, and include the origin in $F$ (a harmless factor $e^h$). For zero insertions the old bound is $e^h M$. These arguments are estimates on formal coefficients at every finite cutoff, with constants independent of it.

Now take $r'=r e^{-4\delta}$. A locally flat activity at a site has grade $n\ge2N$. It can be evaluated at a globally flat input, where it has the same incident bad-bond counts. Summing over possible flat restrictions at a root at grade $n$ costs at most $2n+5$; thus the sum of their weighted absolute column norms per root at $r',a'$ is at most
$$
 C\delta^{-C}e^{-\delta N}\big(M+\text{bound in (9)}\big)=:b.
$$
In any collection these flat components can be stripped off first. Removing them leaves unchanged the column factors and input defects of all other components, and their own output defects are additive, since incident edge sets are disjoint. The total cost of the flat components meeting any prescribed $F'$ is thus bounded by $e^{b|F'|}$, with nonempty cost $e^{b|F'|}-1$. If $b\le h'/2$, keeping the new marker discount $e^{-h'|F'|}$ gives a bound for the next $M_{r',a',h'}$ of
$$
 M+\text{bound in (9)}+2b/h' .
$$
In particular we have not made a fixed loss per site of the large generator at each iteration.

Take $a_0=3$, $\delta_j=2^{-j/4}/40$, $h_j=\delta_j/20$, $a_{j+1}=a_j-\delta_j$, $r_{j+1}=r_j e^{-4\delta_j}$. Then $a_j\ge2$, $\inf r_j>0$. All bounds of the form $C N^C\delta_j^{-C}e^{-\delta_j N}$ are bounded and summable over $N=2^j$. By (7) the ratio in (9) can be kept below $1/2$, and $b\le h_{j+1}/2$, by choosing the upper bound $\epsilon$ on the $M$'s sufficiently small. The preceding recurrence then multiplies $M$ by at most $1+C N^C\delta_j^{-C}e^{-\delta_j N}$, with a possibly larger absolute $C$. Its product is finite, so choosing $r_0$ sufficiently small initially closes the induction. This proves convergence of the generators with (5) and the claimed cancellations at all grades. All estimates are uniform for complex $q$ in the indicated disk, giving analyticity by the recursion and normal convergence.

For the full activities, including columns on arbitrary backgrounds, use the alternating-sum characterization following (4). For small $|t|$ the total operator norms in each finite volume $Y$ of all the generator exponents summed over bands are bounded by $C|Y|$, by (5) and (7). Hence the norm of the resulting operator on $Y$ is at most $e^{C|Y|}$, using (2). Cauchy's estimate and the $2^{|X|}$ subset sum give a bound $C^n$ on the spectral norm for an individual activity of grade $n$ on $X$. Passing to absolute row and column sums and summing over rooted shapes only costs another exponential, since $|X|\le n$. This proves (5) for $R_V$ and finishes the proof of Lemma 3. $\square$

### 3.4. What the diagonal subtractions do at the ends

For a strip of fixed horizontal width $L$, write $V=I\times J$ with $|I|=L$, $|J|=H$. We will compare different exterior heights in the **same** strip. It is essential to handle each end of the $z$-direction, since a boundary term of order $L$ in its log eigenvalue would not be negligible. We prove the following.

**Lemma 4 (end cancellation).** For fixed $L$ and fixed exterior thresholds, let $R_H$ denote the gas of Lemma 3 in this strip at $t=q$. Let $\Lambda_K$ be the norm of this same gas on the infinite strip, on square-summable functions of configurations equal to the prescribed constant phases outside a bounded height interval, with the given side columns. Then
$$
 \lim_{H\to\infty}\log\frac{\lambda_{L,H,K}}{\lambda_{L,H,0}}=\log\frac{\Lambda_K}{\Lambda_0} .
\tag{10}
$$
For the horizontal interface $\Lambda_0=1$.

*Proof, first step: the bulk coefficients.* For a fixed grade consider the affine diagonal sum (8) over $X\subset V$. Group shapes by their horizontal span $w$ (number of columns). We claim that at every grade the sum of $b_X(1)-b_X(0)$ over shapes of span $w$ modulo translations is zero. Consequently the diagonal sum on $V$ is a scalar $c_{j,V}$, the same at the two slopes, plus terms localized near the two ends in $z$. More explicitly, for each shape and horizontal translate, the first term sums over vertical translates to a scalar and the difference terms in (8) telescope. For the term involving $\eta_{p_X}$ the vertical sums run over the same column (the leftmost), missing only sites near the ends. If the span sums vanish this leaves only end terms. At grade $n$ the remainders are supported within $2n+2$ of the ends and have sum of norms at most $L C^n$, also when $H<4n+4$ by increasing $C$. This bound uses the absolute coefficient version of (7). For fixed grade, once the bands at the ends are disjoint and the side spins there constant, the remainder is the sum of two $H$-independent matrices in end coordinates. We take $c_{j,V}$ to be the sum from the first term only.

To prove the claim use induction on grade and **pure exterior spins**, first all 0 and then all 1. The original transfers have identical spectra: reversing the spins preserves total $d$, since in this case the total signed flux is zero. At $t=0$ the top eigenvalue 1 is simple, with unit vector the constant configuration, and all other eigenvalues have modulus at most $q_0^2$. Work with formal perturbation of that simple eigenvalue. In grade $n$ use all rotations through that grade and all subtractions of grades $<n$, stopping before the subtraction of grade $n$. Splitting one band this way has the same coefficients through $n$ since new terms in a band have pairwise total grade at least twice the band's lower endpoint. The resulting gas has pure-input column zero for nonempty activities below $n$, and grade-$n$ expectation in the constant configuration $c$ equal to $\sum_{X\subset V} b_X(c)$ at this grade.

Recover the original transfer by undoing (6). Factor out the known common scalars. Move the rotations together to the outside (a similarity), leaving only the old end factors, conjugated by products of rotations, on the two sides of the gas. Through every fixed grade these factors differ from identity only near the ends, with coefficients bounded independently of $H$ for fixed $n,L$: in the commutator series for conjugation, each successive support must meet or be adjacent to the previous union, and the total size is at most the grade, in addition to the original end width. The eigenvalue coefficient of order $n$ is therefore $\sum b_X(c)+O_{n,L}(1)$. For precision, write a formal eigenvector with component 1 at $c$. Each lower vector coefficient is supported on configurations changing $c$ only within bounded distance of the ends, with bounded norm: by induction multiply earlier coefficients by the lower operator coefficients, project off $c$ and divide by $1-q^{2d}$ off $c$. Nonempty lower gas components must have nonconstant input on their patch, so they must be within their size plus one of a changed spin. All sums in this induction involve boundedly many sites. The eigenvalue equation at $c$ gives the displayed estimate. Comparing the two constant phases and dividing by $H$ gives
$$
 \sum_{w\le L}(L-w+1)\sum_{[X]:\,\mathrm{span}(X)=w} [b_X(1)-b_X(0)]=0 ,
$$
where $[X]$ denotes a translation class (at the fixed grade $n$). This holds for every $L$, proving the claim by second differences. All assertions here are grade by grade, so no perturbation radius uniform in $V$ is required.

*Second step: bounded end factors.* Undoing all of (6), and removing the common scalar and outside orthogonal similarity, gives an operator of the form
$$
 O_H R_H O_H^* .
$$
Here $O_H$ and its inverse are bounded uniformly in $H$ for fixed $L$, and are norm limits, uniformly as $H\to\infty$, of products of two invertible factors acting within bounded distance of the two ends, independent of $H,K$ in end coordinates. To verify this, each diagonal end exponent is conjugated by products of later rotations. For fixed total grade the commutator observation above applies. The expansion of these conjugated exponents has norm bounds $C_L C^n$ in grade $n$, summed over bands, with an absolute exponential base $C$. One direct justification is to consider each local initial diagonal summand of grade $m\le n$. Only rotations in a neighbourhood of distance $2n+2$ of its support can contribute. To avoid estimating an exponential of the volume of that neighbourhood, expand in iterated commutators. For $k$ rotations of grades $n_i$ with $\sum n_i=n-m$, each successive support has at most $C n$ choices of a site at which to attach to the union (initial term here is a single spin). Sum their norms using (5); each commutator costs a factor 2. For the factorials in the ordered exponentials one may instead sum over unrestricted **labelled** lists with $1/k!$, sorting by band before applying the commutators: each ordered band list is reproduced with precisely its reciprocal product of factorials. Equivalently, for a fixed multiset of grades the sum over ordered lists allowed by the bands, including their factorials, is the unrestricted multinomial count divided by $k!$. Thus the extra cost is bounded by $\sum_{k\le n}(Cn)^k 2^n/k!\le C'^n$, including grade compositions. Initial summands cost $LC^m$. Exponentiating the resulting absolutely summable end exponents and multiplying the factors proves the assertion for $O_H$ and the reverse product of inverses. In particular no global smallness of the operator norm of a rotation is needed.

*Third step: separation in the dressed space.* We spell out why end factors cancel, rather than dropping them as surface corrections. In the strip extend the exterior side columns constantly in $x$ beyond each side. For $K\ge0$ the total number of distinguished edges $C(\xi)$ in the extended configuration is at most $K+2d(\xi)$. The strip can be finite, semi-infinite with a constant phase at infinity, or infinite with the two prescribed phases. In a pure strip use $K=0$ and constant exterior. For all these gases (5), vanishing on flat inputs, and (4) give, for some $a>0$ and absolute $C$,
$$
 \sum_{\zeta} e^{a(d(\xi)+d(\zeta))}|R(\zeta,\xi)|\le e^{-d(\xi)}\exp\{Cq(K+2d(\xi))\}.
\tag{11}
$$
Indeed $d_X$ at either end is at most $4|X|$, so the per-activity exponential weights are absorbed by (5), and one retains another $e^{-d(\xi)}$ using both the unused penalty and an extra $e^{d_X(\xi)}$ on active terms. Every contributing activity has a distinguished edge within $4n$, so the sum ignoring exclusion is at most $Cq(K+2d)$ before exponentiation. The same estimate with $q$ in the activity bounds replaced by $2q$ shows that collections of total grade $\ge n$ have matrix norm $O_K(2^{-n})$ by the row and column test. These bounds justify all infinite-strip matrices by absolutely summable rows and columns. They are positive semidefinite by taking finite-volume limits on vectors of finite configuration support: the unused diagonal is unchanged and terms approaching remote ends vanish or belong to the stated tail. The same argument applies to pure semi-infinite strips with the physical outer edge kept. For $K=0$ the reference configuration is an eigenvector of eigenvalue 1, and all others have $d\ge1$ and are in a block of norm $<1$ by (11). Thus $\Lambda_0=1$, also for pure strips.

Replace $O_H$ first by an invertible end approximation of fixed support as in the second step. For this approximation let $N_-,N_+$ be the norms of the corresponding conjugated (by congruence) pure semi-infinite strip operators at the bottom and top ends. We show that the norm of the finite operator tends to $N_-\Lambda_K N_+$. For the lower bound take tensor products of finitely supported unit test vectors in the three spaces, with pure spins in between. For every fixed grade cutoff the compression agrees with the three separate operators once the distances are large: no active component can live in the constant region, and none at that cutoff can reach across the gaps. The tails are uniform by (11), equally for the tensor product, by applying the doubled-activity estimate separately. Taking suprema proves the lower bound.

For the upper bound take a subsequence whose norm tends to a positive value (otherwise the upper bound is automatic), and normalized top eigenvectors. These have uniformly bounded expectation of $d$. Indeed (11) and transpose symmetry give a uniform bound on $\|e^{a d}R_H e^{a d}\|$ for fixed $K$. Conjugating either fixed end matrix by $e^{a d}$ is bounded independently of $H$ (only a fixed number of incident edges are affected). Apply the eigenvector equation, dividing by an eigenvalue bounded away from zero, to bound the norm of the eigenvector multiplied by $e^{a d}$. Outside the range of the two side thresholds, each horizontal row of spins deviating somewhere from the prescribed constant phase contributes at least one horizontal bad edge, because its two exterior spins are equal. Choose a cut far above the thresholds and a cut far below, both far from the ends, so the probability of a deviating row within $\lfloor\sqrt H\rfloor$ of either cut tends to zero. This is possible by averaging over disjoint such bands in the middle halves of the two long constant-phase portions. Projecting the eigenvector onto pure spins in these bands changes it by $o(1)$ in norm. The compression there now agrees up to $o(1)$ with a compression of the three-operator tensor product: embed the three portions in the infinite central and semi-infinite outer strips by extending by the prescribed pure phases beyond the cuts. Any activity seeing the cut with grade less than $\lfloor\sqrt H\rfloor/4$ has constant input on its patch and vanishes; unused bonds on the cut give factor one. The tails are uniform as before. This proves the upper bound.

Finally remove the end approximation using (11) and uniform norm convergence. The two positive end norms are bounded above and away from zero by the uniform bounds on the factors and their inverses, using the pure eigenvalue 1. They are the same for the two mixed boundary conditions. This proves the ratio claim (10), with positivity of $\Lambda_K$ also following from the compression argument below. $\square$

## 4. One particle and the remainder

We next factor off the one-particle generator from the gas $R$. A transition on $X$ will be called clean-preserving if both patches are locally clean and it changes no exterior spin. Such an entry preserves each $b_e$ and the horizontal net flux. If non-diagonal, it moves a single horizontal down edge along its row by $r\ge1$ sites, by changing a contiguous block of $r$ spins: extend one patch to a global clean configuration and use the observation at the start of Section 3. Conversely on an arbitrary configuration such a transition still changes exactly the indicated horizontal edges in that row, since the incident bonds have the same values as on the extension.

**Lemma 5.** There is a real symmetric local series $A$, with (5), supported only on clean-preserving entries, zero on locally flat inputs, for which
$$
 R=e^{A/2} S e^{A/2},\qquad S=\mathcal G(S_{n,X}),
\tag{12}
$$
where the activities (5) of $S$ have zero columns and rows on locally clean inputs and outputs. In the one-step infinite plane the generator is convolution in the position of the step with symbol
$$
 a(p)=a_0+2\sum_{r\ge1} a_r\cos(rp),\qquad
 |a_0|+|a_1-q|+\sum_{r\ge2}e^{c r}|a_r|\le Cq^2
\tag{13}
$$
at $t=q$, for fixed $c>0$. The grade-one generator at general $t$ is exactly $t$ times the matrix of single-site corner moves: for a flip the left and lower neighbours must both be 1, the right and upper neighbours both 0, and either centre value is allowed. The grade-one activities of $S$ at $t=q$ have norm $O(q^2)$ including the grade factor.

*Proof.* On a finite set $Y$ with an exterior agreeing with a global clean configuration, restrict $R_Y$ to the invariant block of configurations with no bad bonds, i.e. clean extensions of that exterior. This block equals identity plus a series $P$ whose absolute column sum over nonzero grades at small fixed radius is $<1/2$ uniformly in $Y$. This follows by (5) and the fact that every nontrivial component must be within $4n$ of the single horizontal edge. The logarithm by its ordinary series converges with a uniform bound. For a connected support $X$ and clean input define the clean-output entries of $A_{n,X}$ by the support-exact alternating sum of these logarithms over $Y\subset X$ (the other spins fixed to those of the input). Include no unused diagonal, which is 1 on this block. Set all other entries to zero. Each restricted logarithm between these entries depends only on $X^+$: the allowed states are exactly those with zero bad count on the incident bonds and the fixed remaining spins. This proves independence of the extension and transpose symmetry. A disconnected support has zero such coefficient since its restricted gas is a tensor product and its logarithm a sum; coefficients vanish below the support size by expanding the logarithm and collecting the unions. Cauchy's estimate followed by the subset sum gives (5), as in Section 3.3. A locally flat input gives zero since its block is the identity.

Consequently on any finite set and clean exterior the sum $A$ is precisely this logarithm on the clean block by subset inversion. Multiplying by $e^{-A/2}$ on both sides and using the gas rule gives $S$. Its activities satisfy (5) by the finite-set Cauchy estimate. On a clean input the full product is the identity, so every nonempty activity column is zero by subset inversion with the unused diagonal (on the unchanged clean state that diagonal is 1). This reasoning applies to any locally clean input by extension. Formula (12) passes to the infinite strip: $A$ preserves $d$ and its absolute row sum on that block is $\le Cq(K+2d)$ by the distinguished-edge count. Exponentials can first be taken on each such block. Multiplying the converging series there gives (12) by the gas rule, or by truncating the strip and taking limits on vectors of finite configuration support. The bound (11) also applies to $S$, so that the product is bounded, even though the norms of the individual exponentials need not be uniform in $d$.

In grade one, the empty transfer on the clean block is identity and the rotation commutator has zero compression. A flip between states with zero incident bad bonds requires and suffices for the neighbour pattern stated, which is locally clean. There is no diagonal shift in this grade, so $B$ has no first-order term. Any remaining flip has a factor $q$ in (2); the corresponding rotation to cancel a clean-to-bad entry is also $O(q)$ in that coefficient. This proves the grade-one assertions. Summing on a one-step background in the infinite plane gives a convolution by translation invariance and a real even symbol by symmetry. The degree-$n$ contributions are within $4n$ of the horizontal edge and shifts are at most $n$, proving (13) and joint analyticity in $q,p$ at $t=q=0$ for $p$ in a fixed complex strip. $\square$

### 4.1. Diagonal chains

Fix a strip with $x=1,\ldots,L$ and all heights, with the spins extended beyond the two sides. Associate to each integer $j$ the ascending zigzag chain of edges
$$
 \cdots\to(j+z,z)\to(j+z+1,z)\to(j+z+1,z+1)\to\cdots .
$$
Each edge is in precisely one chain and each chain has net down flux one. Call a chain broken if it contains a bad edge. With $d$ total bad edges at most $d$ chains are broken and together they contain at most $2d$ down edges. An unbroken chain has just one down edge; put a particle at $j$ if that edge is horizontal. If $h_j$ is the first empty vertical index on its starting diagonal $x-z=j$, then the threshold on the next diagonal is $h_j-p_j$ where $p_j\in\{0,1\}$ is the occupation at $j$. A particle at $j$ is the horizontal edge in row $h_j-1$. In particular the positions of all particles and the spin strings on broken chains determine the configuration, by starting at the constant left threshold $h_l$ sufficiently far to the left and proceeding through each unbroken run. The number of particles on unbroken chains is $K+O(d)$, since there are $K+d_x$ horizontal down edges in all if $d_x$ horizontal bonds are bad.

For $d=0$ this is an exact bijection with $K$-subsets of a consecutive interval of $L+K$ sites. Indeed, in descending order of the rows $h_l-1,\ldots,h_r$, the $x$ positions of the horizontal down edges are nondecreasing integers in $[0,L]$; subtracting the row index gives strictly increasing $j$ in $[1-h_l,L-h_r]$. Conversely each such subset gives the required monotone slice. For $d>0$ use the following quantitative replacement. Every particle lies in $[1-h_l-d,L-h_r+d]$. To see this including nonmonotone diagonals, use the charge $H_j=\sum_z(\eta(j+z,z)-1_{z<0})$. Then $H_j-H_{j+1}$ is exactly the horizontal net down flux of the chain by summation, and $H_j=h_j$ on an unbroken chain. The total of all increases of $H_j$ is at most $d$, and the charges at the two infinities are $h_l,h_r$. Thus $H_j\le h_l+d$ and $H_{j+1}\ge h_r-d$. At a particle $H_{j+1}=H_j-1$ and its horizontal down edge is at $0\le x=j+H_j-1\le L$. These inequalities give the asserted interval.

Write $J$ for this enlarged interval, $W=|J|=L+K+2d$, and $P(\xi)$ for the particle set on unbroken chains. For a small fixed $\mu>0$ put
$$
 V_2(\xi)=\sum_{i,j\in P(\xi):\,i<j} e^{-\mu(j-i)} .
$$
Here the sum is over unordered pairs. Constants in the estimates below may depend on $\mu$ but not on $K,L,d$. We will take $q$ small enough so that all exponential activity tails used below outrun $e^{-100\mu n}$. A patch of size $n$ on which the input is not clean must have within distance $4n+4$ either a bad bond or two horizontal down edges by the rectangle argument. Thus its root is near a broken chain or a pair of particles at chain distance $O(n)$, with the following counting qualification: when charging to broken chains use the actual bad edges and their at most $2d$ horizontal down edges, not the infinite length of the chains. If the patch sees two horizontal down edges both belonging to unbroken chains, their indices differ by at most $20n+20$. The number of possible root sites within the required distance of any of these witnesses is $O((n+1)^2)$ per edge or pair. This gives a total summation cost $C(n+1)^2[d+e^{40\mu n} V_2]$ for a rooted norm bound of grade $n$.

### 4.2. Two-sided transfer estimates

Let $P_0$ denote the orthogonal projection onto the states with $d=0$ (not the particle set). We use diagonal quantities as multiplication operators. For sufficiently small $q>0$,
$$
 S\ \le\ \exp[-d+Cq^2 V_2],\qquad
 P_0 S P_0\big|_{d=0}\ \ge\ \exp[-Cq^2 V_2]\big|_{d=0}.
\tag{14}
$$
For the first inequality bound the absolute column sum by stripping off $e^{-2d}$ from the input, using the unused factors in (4) and multiplying active norms by at most $e^{8n}$. The grade-one residual is $O(q^2)$ by Lemma 5. The preceding nonclean count bounds the remaining absolute sum by $\exp(Cq^2(d+V_2))$. A symmetric matrix is bounded above by the diagonal of its absolute row sums, by $2|uv|\le |u|^2+|v|^2$. This proves the first estimate.

For the second, on compression every contributing activity individually preserves absence of defects, since the incident edge sets are disjoint. The unused diagonal is identity and the result is an ordinary operator gas on the monotone subspace. Two compatible compressed activities commute: neither can change a bad bond produced by the other. To estimate its inverse, consider words of activities modulo exchanges of adjacent compatible letters, including the empty word. Multiply the gas by the sum of all such words with sign $(-1)^{\text{length}}$. For any nonempty word class the possible collections that can be removed at the beginning are exactly all subsets of its minimal letters (where multiplication is ordered from input to output). These are the minimal elements for the partial order imposed by retaining the order of every incompatible pair, including repetitions; any two linear extensions are related by adjacent exchanges of incomparable letters. Alternating over subsets cancels the class. This proves the formal inverse formula.

For completeness its absolute column sums converge with bound $\exp(Cq^2 V_2)$ on a monotone input. Group a word into layers of successive minimal letters; each layer is a compatible set and every letter above the first is incompatible with some letter in the previous layer. Assign each a deterministic such parent. This gives a forest of unordered rooted trees labelled by activities. It determines the word class since one can read by layers, and no siblings (or roots) have identical labels. For each label $X$ of grade $n$ set $w_X$ equal to its absolute column norm including $q^n$ (we suppress the grade). The sum of tree weights rooted at $X$ is at most $w_X e^n$: by induction on depth the children cost at most $\exp(\sum_{Y\sim X} w_Y e^{n_Y})\le e^n$ since the incompatible supports meet $X^+$ and the per-site sum is $O(q^2)$ by (5) and Lemma 5. This estimate uses only the allowed nonzero labels; on an infinite strip one can first use finite label sets and then take increasing limits. Each root acts on the original input and has a nonclean patch. Summing the roots as an unordered collection with the nonclean count proves the bound. Thus the series really is the inverse, with the asserted upper bound in quadratic forms. The compression is positive by congruence and (12); inversion proves the second inequality of (14). This proves also $\Lambda_K>0$.

## 5. From the gas to a fermionic form

For fixed $d$ split the configuration basis into classes by fixing the broken indices and the full spin strings there. Fix also the number $k$ of good particles. Each class embeds isometrically by the ordered subset map into $\bigwedge^k\ell^2(J)$, the increasing-coordinate basis having its usual positive orientation. Write $F_d$ for the direct sum over the classes of the **compressions** of $d\Gamma(a)$ in these embeddings: $a$ is the convolution (13) restricted to $J$ by zero extension and $d\Gamma$ denotes the sum of a one-particle operator over particles. Empty classes are ignored. In particular $d=0$ gives just the full exterior power. The following comparisons are uniform; the constant in a bound denoted by $C$ can increase from line to line.

**Lemma 6.** On the block of defect count $d$ one has
$$
 |\langle v,(A-F_d)v\rangle|\le Cq(d+1)\|v\|^2+Cq^2\langle v,V_2 v\rangle .
\tag{15}
$$
The estimate holds also for the diagonal absolute row sums of $A-F_d$, meaning each row sum is bounded by the corresponding diagonal of the right hand side. For $0\le u\le1$ and $W_0=C_0 q^2 V_2$ with fixed $C_0$, replacing $A_{ij}$ by $A_{ij}\cosh(u((W_0)_i-(W_0)_j)/2)$ gives the same conclusion, with constants also depending on $C_0$.

*Proof.* A corner move interchanges adjacent letters on two successive chains, unless one is broken. Explicitly, for a flip at $(x,z)$ the incoming left and lower edges and outgoing right and upper edges belong to the two chains $x-z-1,x-z$. On unbroken chains with pattern 10 or 01 the threshold rule makes these exactly the four bonds of a flippable site, provided it is in the strip. A move involving a broken chain can occur only within one chain index of it, and the total number of corresponding down edges is $O(d)$, by the chain counts. Conversely, on two unbroken chains the interchange gives the unique changed diagonal threshold between them. If this is not an allowed configuration the compression omits it. A move involving a site fixed by the strings of broken chains is likewise omitted, and these sites belong to at least one broken chain. The nearest-neighbour fermion sign is positive. Thus the entire grade-one discrepancy costs $O(qd)$ in absolute row sums, without any pair term of order $q$.

Consider grade $n\ge2$. Each matrix entry of the local generator can be counted at a horizontal down edge: for off-diagonal entries take the one that moves, and for diagonal entries use a horizontal change seen in the patch or in a rectangle of radius $4n+4$ around it (or charge to a bad edge there). To compare to isolated-particle sums we give the details of the good and exceptional regions. For every horizontal down edge on chain $j$, discard it from the comparison if its chain is within $100n$ of a broken one, if there is another particle at distance $\le100n$, or if its $x$ position is within $20n$ of $0$ or $L$. Also discard particles within $20n$ of the ends of $J$. The number discarded is bounded by
$$
 C(n+1)(d+1)+2e^{100\mu n} V_2 .
$$
For the side count, along an unbroken run the function $j\mapsto j+h_j-1$ is nondecreasing with increments $1-p_j$. Among particles not already discarded for closeness to others, the values at successive retained ones in a run increase by at least one. There are at most $d+1$ runs. The other counts follow immediately from the definition of $V_2$ and the bounds on broken chains.

Near a retained particle the whole patch out to lattice distance $15n$ agrees with an isolated step, since the chain thresholds on either side are constant with a single drop. Every support contributing to the one-step column in that grade lies there, as the $4n$-rectangle observation and $|X|\le n$ show. The diagonal coefficients and moves of length at most $n$ are therefore exactly those from (13), including all such moves: the required spins are internal, and changing them as for a single step changes just the one particle in the good word without modifying a broken chain. The compression allows them, with positive sign since no particle is crossed. Conversely any contributing patch seeing only this retained down edge in its $4n$ neighbourhood is of this form. All other nonzero activities can be counted at a discarded edge or a bad edge: if a patch is not locally flat, the rectangle test supplies a charge, and if it is retained there is no other nearby charge. Counting root sites costs at most $C(n+1)^2$ per witness. The single-particle reference entries at the discarded particles, including any omitted or sign-changed fermionic hops, obey the same bound by (5). Thus the grade-$n$ discrepancy costs at most
$$
 (Cq)^n\big(d+1+e^{100\mu n}V_2\big).
$$
The down edges here include the ones at $x=0,L$; no losses proportional to $K$ occur at these boundaries. Summation proves (15).

For the last assertion of the lemma each nondiagonal generator entry moves one horizontal down edge by at most $n$, preserving the bad edges. If it touches or passes a broken index, a good occupation may disappear or appear; charge these terms as above to $O((n+1)d)$ edges. In general adding or removing a particle changes $V_2$ by at most $2\sum_{r\ge1}e^{-\mu r}$, so the hyperbolic factor is uniformly bounded. In all other cases a good particle at $j$ moves to $j'$ and
$$
 |\Delta V_2|\le (1+e^{\mu n})\sum_{i\in P\setminus\{j\}}e^{-\mu|i-j|}.
$$
Here the contribution of $\cosh-1$ is bounded by $Cq^4 |\Delta V_2|$ because $|\Delta V_2|$ is bounded. Summing first at the moving edges and then over grades proves the claim even for grade one. $\square$

We next record the kinetic estimate used to keep the coefficient in (1) sharp. Use Fourier transform on $\mathbb Z$ with measure $dp/(2\pi)$ on $[-\pi,\pi]$.

**Lemma 7.** On any finite interval $J$, with one-body multipliers restricted by zero extension, the diagonal pair count on the exterior powers satisfies
$$
 V_2\le C_\mu d\Gamma(|p|^{5/2}).
\tag{16}
$$

*Proof.* Embed into the lattice Fock space. Write $a_x$ for annihilation at $x$ in this proof only, and $n_x=a_x^*a_x$. For $r>0$, the expectation of $\sum_x n_x n_{x+r}$ is $\sum_x\|a_{x+r}a_x\psi\|^2$. Let $l$ run through $\pi 2^{-j}$, $j\ge0$, and denote by $b_x$ the annihilator with frequencies $l/2<|p|\le l$, and by $c_x$ that with $|p|\le l/2$. The contribution to $a_{x+r}a_x$ where the larger frequency lies in this shell is
$$
 (c_{x+r}-c_x)b_x - c_x(b_{x+r}-b_x)+(b_{x+r}-b_x)b_x .
$$
This follows by anticommutation and $b_x^2=0$. The operator norm of an annihilator is bounded by the one-body vector norm, so $\|c_x\|\le C l^{1/2}$ and $\|c_{x+r}-c_x\|,\|b_{x+r}-b_x\|\le C r l^{3/2}$. By Parseval, $\sum_x\|b_x\psi\|^2$ equals the expected shell occupation $N_l$, and $\sum_x\|(b_{x+r}-b_x)\psi\|^2\le r^2 l^2 N_l$. The squared norm in $\ell^2_x$ of this shell contribution is therefore bounded by $C r^2 l^3 N_l$. Sum its square roots by Cauchy–Schwarz with $\sum_l l^{1/2}<\infty$ to bound the total squared norm by $C r^2\sum_l l^{5/2}N_l$. The shell decomposition converges pointwise in operator norm from the one-body Fourier cutoffs, so this estimate passes to the full pair expression. Summing with $e^{-\mu r}$ proves (16). $\square$

**Lemma 8.** Define $h(p)=a(0)-a(p)$. For sufficiently small $q>0$, $h(p)\ge c q |p|^2$ on $[-\pi,\pi]$ and $h(p)=D_* p^2+O(qp^4)$. For some constant $C_1$ the following are bounds on the logarithm of the strip norm:
$$
 \begin{split}
 \log\Lambda_K &\ge K a(0)-C_1 q-\inf\operatorname{spec}_{\wedge^K(J_0)} d\Gamma(h+C_1 q^2|p|^{5/2}),\\
 \log\Lambda_K &\le \sup_{d,\,k}\left\{k a(0)+C_1 q(d+1)-d-
 \inf\operatorname{spec}_{\wedge^k(J)} d\Gamma(h-C_1 q^2 |p|^{5/2})\right\},
 \end{split}
\tag{17}
$$
where $|J_0|=L+K$, $|J|=L+K+2d$, $d\ge0$, $0\le k\le |J|$, $|k-K|\le 3d$.

*Proof.* Formula (13) and $|1-\cos(rp)|\le r^2 p^2/2$ give the claims on $h$. For the lower bound compress (12) to $d=0$, a finite-dimensional space preserved by $A$. By (14) the compressed transfer dominates $e^{A/2}e^{-Cq^2 V_2}e^{A/2}$. If this last matrix is bounded above by $\lambda I$, then $e^{-Cq^2V_2}\le\lambda e^{-A}$; operator monotonicity of the logarithm gives $A-Cq^2 V_2\le (\log\lambda)I$. Monotonicity follows for example by integrating the order-reversing inverse in the resolvent formula for the logarithm. Apply (15) and (16).

For the upper bound, (14) bounds the transfer by an operator preserving each $d$ block. There $A,W_0=Cq^2 V_2$ are bounded. The norm of the bound is $e^{-d}\|e^{W_0/2}e^{A/2}\|^2$. The evolution $Y(u)=e^{uW_0/2}e^{uA/2}$ has generator $(W_0+e^{uW_0/2}A e^{-uW_0/2})/2$ on the left. Its Hermitian part is half the sum of $W_0$ and the cosh-modified matrix of Lemma 6. Thus differentiation of $\|Y(u)v\|^2$ and integration over $0\le u\le1$ bound the logarithm of $\|Y(1)\|^2$ by the supremum of the top spectral values of that sum. Apply (15)–(16), and enlarge each word class from its compression to the whole exterior power. This proves (17). The quadratic-form upper bound on the full strip follows initially on sums of finitely many $d$ blocks and then by density. $\square$

## 6. The dilute limit

*Proof of Theorem 1.* For either sign, $g_\pm=h\pm C_1 q^2 |p|^{5/2}$ is continuous, even, positive off zero for small $q$, and $g_\pm(p)=D_*p^2+o(p^2)$. For every finite $J$ and $k$,
$$
 \inf\operatorname{spec}_{\wedge^k(J)}d\Gamma(g_-)\ge |J|\,E_-(k/|J|),
 \qquad E_-(\rho)=\inf_{0\le w\le1,\ \int w=\rho}\int g_- w,
\tag{18}
$$
where the integrals use normalized Fourier measure. Indeed the one-body density matrix is a positive contraction of trace $k$, so its Fourier diagonal divided by $|J|$ is between 0 and 1 with integral $k/|J|$. The infimum occupies the lowest symbol values first, by exchanging mass (or testing against $g_- -\lambda$ at a level with the prescribed quantile). In particular $E_-$ is increasing and Lipschitz with constant $\|g_-\|_\infty=O(q)$, and
$$
 E_-(\rho)=\frac{D_*\pi^2}{3}\rho^3+o(\rho^3).
$$
For the last fact compare in a small neighbourhood of zero with $(D_*\pm\epsilon)p^2$, outside which there is a positive gap; the trial interval is $[-\pi\rho,\pi\rho]$. The quantity $W E_-(k/W)$ changes by at most $Cq(|\Delta k|+|\Delta W|)$, by the Lipschitz bound and $0\le k/W\le1$ (compare first at the larger width). Since $|a(0)|=O(q)$, the $-d$ in (17) absorbs all $O(qd)$ discrepancies. The upper bound is consequently
$$
 \log\Lambda_K\le K a(0)+Cq-(L+K)E_-(K/(L+K)).
$$
For the opposite bound in (17), take the Slater determinant of $K$ plane waves on the interval of length $W_0'=L+K$, with consecutive periodic momenta closest to zero. As $L\to\infty$ with $K/L\to m$, the trial energy divided by $W_0'$ tends to $\int_{-\pi\rho}^{\pi\rho} g_+(p)\,dp/(2\pi)$, $\rho=m/(1+m)$. For a fixed trigonometric polynomial this is a Riemann sum with a vanishing fraction of missing boundary bonds; approximate the continuous symbol uniformly for the general statement. This last integral is also $D_*\pi^2\rho^3/3+o(\rho^3)$ as $\rho\downarrow0$.

Together (3), (10) and these bounds give (1), since $(1+m)\rho^3=m^3+o(m^3)$, and evenness handles negative $m$. In particular this establishes part (a) without using any theorem about the step free energy.

## 7. Identifying the stiffness

### 7.1. Single-step convention

In this section we independently compute the isolated-step free energy near the axis. The known result we use to identify it with the quantity in the problem is the **directional derivative equals free energy per unit step length** theorem [2, Theorem 7; 1, Theorem 4], as stated in the question. We will not need analyticity, ensemble equivalence or the values of any low-temperature coefficients from the step literature.

In a band with $T$ sites in the longitudinal direction $y$, put a unit step on each end at $x=i$ and $x=i+r$. Write $c_j$ for the slice with thresholds 1 to the left of and including $j$, 0 to its right. The step is in the $z=0$ row. The side columns have thresholds 1 and 0. Use $f_0$ on both ends in the flat denominator, with both side thresholds 0. Here take centered boxes and $i$ fixed when sending the width $L$ to infinity; at finite $L$ the two step positions range over the $L+1$ edges including the two side edges. Set $N=T+1$, and define
$$
 G_T(r)=\lim_{L\to\infty}\lim_{H\to\infty}
 \frac{\langle c_{i+r},T_{V,1}(q)^N c_i\rangle}
 {\langle f_0,T_{V,0}(q)^N f_0\rangle},\qquad
 F_N(p)=\sum_{r\in\mathbb Z} e^{pr}G_T(r).
\tag{19}
$$
Here subscripts 1 and 0 indicate step and flat sides. The actual Ising step-to-flat ratio is $q^T G_T(r)$ since the step adds exactly one unit of horizontal flux to each of $T$ slices. There is no constraint on the first and last **interior** slices. The longitudinal end data are the exterior spins. If $v=\tan\phi$ is fixed close to zero, the straight-line boundary prescription at $z=0$ gives the displacement $r_T=\pm Tv+O(1)$ by integer rounding. Indeed the boundary line is $x\cos\phi+y\sin\phi=0$. At fixed $T$ the side columns have the prescribed values once the width is large enough. Our calculation will in particular give independence of the common translation of the two ends and of the sign in the limiting free energy.

Thus the single-step theorem in the notation of this problem reads
$$
 \frac{\beta\sigma(\phi)}{\cos\phi}
 =-\log q-\lim_{T\to\infty}T^{-1}\log G_T(r_T).
\tag{20}
$$
Here the projection is along the second axis, not the first. To make the convention explicit, in [2, (27)–(30) and the projected-length description after (35)] $L_1$ is the length of projection **along** the reference direction of the step (our $T$ after interchanging the horizontal axes), and the integer $N$ there, not our $N$, is its **transverse displacement**, equal up to rounding and sign to $L_1\tan\phi$. In particular the $\cos\phi/L_1$ prefactor in [2, (18)] and [1, (64)] must use the corresponding interchange of horizontal components in the normal when $L_1$ is the longitudinal length. Literally combining the printed components with an unchanged first-axis length would not give free energy per unit length, and at the axis would even use the wrong side of the box. We use the geometric statement of the theorem (or equivalently the projected convention of [2, (28), (34)–(36)]). Indeed the actual step length here is $T/\cos\phi+O(1)$ and passage from polar surface tension to projected slope uses $t=\tan\theta$ and the factor $1/\cos\theta=1+O(t^2)$.

### 7.2. An analytic bound uniform in time

**Lemma 9.** For some $r_0,p_0>0$, the limits in (19) exist for $0<q<r_0$ and $F_N$ extends holomorphically to $|q|<r_0$, $|\operatorname{Re}p|<p_0$, with $|F_N|\le C e^{CN}$. They are independent of $i$. On smaller disks and strips, for some analytic $E(q,p)=1+O(q)$, periodic in $p$ of period $2\pi i$, one has
$$
 F_N(p)= E(q,p)\exp[N a(ip)] + O((C|q|)^N).
\tag{21}
$$
All constants are independent of $N$. Here $a(ip)$ is the analytic continuation of the even symbol (13), which depends on $q$.

*Proof.* Throughout take $t=q$. Write $U$ for the product of the rotations $e^{K_j}$ in the reverse reconstruction of the original transfer from (6), with the lowest band on the left. Use transpose for the analytic extension of the inverse $U^{\mathsf T}$. The **reduced** transfer in this proof is $U R U^{\mathsf T}$, i.e. we omit the common scalar and the vertical end factors in Lemma 4. The reduced $N$-step matrix is $U R^N U^{\mathsf T}$. We first establish an analytic bound for its normalized endpoint elements. We then verify the equality to the physical ratio in the height limit by analytic continuation at fixed $L,T$; this order avoids any uniform-overlap assumption on boundary vectors.

**Spatial support rule.** For a diagonal matrix element between two copies of a clean configuration $c$, group active supports of the local exponentials and gases by connected components of their union in the **spatial** slice, irrespective of time. All spins outside the union are unchanged. At intermediate times all incident diagonal factors can be assigned to the component concerned, since distinct components have disjoint incident edges; the other factors are 1 since $c$ is clean. Thus the diagonal element is a scalar hard-core gas of connected sets, with a weight $w_X(c)$ depending only on $c$ on $X^+$ and beginning in order $\ge|X|$ in $q$. The rule works for products taken grade by grade, using the interlacing multiplicities in each exponential. The log has the same connected-support property: introduce a marker for each component type, expand the log formally, and observe that the coefficient of a monomial involving disconnected groups is zero by retaining only those markers, since then the gas factors. These rules include the usual alternating-sum extraction over subsets of a given support. If the two endpoints differ on a nonempty connected interval $I'$ of sites, all of $I'$ must be inside a single component, now with a marked weight. Other components have the original diagonal weights. Dividing by the diagonal gas gives a sum of marked weights times a ratio of the diagonal gas avoiding their neighbours to the unrestricted one. The log of this last ratio uses only connected terms touching the removed neighbourhood. Thus through order $n$ the off-diagonal element divided by its own diagonal depends only on a neighbourhood of radius $O(n+1)$ of $I'$ and vanishes for $n<|I'|$. This formal rule also holds with the order of the initial and final states reversed.

**Uniform estimates on the reduced transfer.** For any finite set $Y$, using exterior $c$, the restricted gas $R_Y$ has norm at most $e^{C|q|}$ for small complex $q$, and at most 1 if $c$ is globally flat. Indeed (11) works on $Y$ with $K=0$ or 1, since the full-plane input is a finite modification of $c$ with all bad edges incident to $Y$. In the flat case the exact flat singleton is unchanged and its complement is a strict contraction. These are bounds on the Euclidean operator norm by absolute row and column sums; no complex positivity is used. Also $\|U_Y^{\pm1}\|\le e^{C|q|\,|Y|}$ by (5). Hence, for mutually compatible components of total size $s$, on a disk $|q|\le r_1$ with small fixed $r_1>0$,
$$
 \left|\prod_X w_X\right|\le (C|q|)^s e^{C N},
\tag{22}
$$
including the case of one marked component. To see this, extract the **whole union at once** by the alternating sum over its subsets $Y$ of the appropriate entries of $U_Y R_Y^N U_Y^{\mathsf T}$, taking zero for a subset omitting any changed spin. The exact-union sum is the product by the spatial support rule. On $|q|=r_1$ it is at most $2^s e^{Cs+CN}$ and it vanishes through order $s-1$; use the maximum principle after dividing by $q^s$. In particular there is only one factor $e^{CN}$, not one per component. For a single diagonal activity with locally flat input the same proof using the flat extension gives $|w_X|\le(C|q|)^{|X|}$ **without** the time factor.

**The regular gas.** With input $c_i$, retain only diagonal activities having locally flat input, calling the resulting partition function $Z_{\rm reg}$. Let $Z_0$ be the full reduced diagonal on $f_0$. Both have the uniform small-activity bound just proved. Here are details of the needed scalar estimates. On any finite allowed set $D$ divide such a partition function by that with a site $u$ deleted. The quotient is
$$
 1+\sum_{X\subset D:\,u\in X} w_X\frac{Z_{D\setminus X^+}}{Z_{D\setminus\{u\}}}.
$$
For small $|q|$, induction bounds its deviation from 1 by $1/2$ since the displayed inner quotient is at most $2^{5|X|}$ and the rooted shape count is exponential. This works also with arbitrary deletions of activity types. Thus deletion of $s$ sites costs at most $2^s$ in a quotient and $|\log Z_D|\le C|D|$ on the branch through zero. By subset inversion, an exact-union coefficient of $\log Z_D$ at order $n$ is bounded by $C^n$ on a connected shape of size $\le n$ by Cauchy's estimate, and otherwise vanishes. These estimates are uniform in $N$.

For $Z_{\rm reg}/Z_0$ we need the cancellation between shifted terraces. At fixed order $n$ in either log, let $\ell_X(0),\ell_X(1)$ be the exact-union coefficients in the constant phases for the reduced diagonal, using the same $N$. Their differences sum to zero over shapes of any fixed horizontal span, modulo translation. Indeed in every rectangle the two original pure diagonal elements for time $N$ coincide by spin reversal. In passing to reduced elements the scalar of Lemma 4 is common. The omitted factors are exponentials of sums of terms localized near the ends at every fixed order (Section 3.4). In the diagonal log only connected terms meeting those ends are affected, of total size bounded at fixed order, so the two reduced pure log coefficients differ by $O_{L,n,N}(1)$ independently of $H$. To apply the support rule here each conjugated end exponent can be kept as its individual nested commutators: each is joined to a single end spin by successive supports, has diameter at most a constant times its order and can only involve the nearby end data. Dividing by $H$ and taking second differences in $L$ proves the span assertion just as in Lemma 4.

For a fixed horizontal translate of a shape, the difference of the log coefficients comparing $c_i$ to $f_0$ vanishes unless the vertical translate is within $O(n+1)$ of level zero. After taking the height limit, away from the kink this comparison is between two flat levels either equal or differing by one. For equal levels it is zero. On the shifted side the sum over vertical translates telescopes to the difference of the two constant-phase coefficients (up to sign). This cancels after summing over shapes of the same horizontal span at fixed leftmost column. More explicitly, for a span $w$ all placements with the rightmost column plus one $\le i$ use the shifted level and all with the leftmost column minus one $>i$ use the unshifted level. Thus only $O(n+1)$ horizontal placements per shape near $i$ contribute. The uniform exponential coefficient bounds prove existence of both limits on a smaller fixed disk (first for each $L$, then uniformly as $L\to\infty$) and a bound by a constant for the limiting quotient. They give independence of $i$ as well.

**Exceptional components.** To recover the numerator of the reduced analogue of (19) sum over the collection of components not locally flat on $c_i$. If $r\ne0$ the marked component is among them: the interval of changed sites in the $z=0$ row includes a site incident to the original horizontal down edge. For each collection with union $X$ the remaining sum divided by $Z_{\rm reg}$ is the quotient obtained by deleting $X^+$, bounded by $2^{5|X|}$, and it has a limit for each fixed collection by the connected log rule. Every exceptional component of size $s'$ has a site within $4s'$ of the kink. Therefore there are at most $C^s$ collections of total size $s$: count their sizes by compositions, their anchor choices per component by $C(s'+1)^2$ and their shapes exponentially. The factor for choosing displacements and summing $e^{pr}$ costs at most $(2s+1)e^{p_0s}$ since $|r|\le s$. Using (22) and decreasing the disk, the absolute sum is bounded by $Ce^{CN}$, uniformly for $|\operatorname{Re}p|\le p_0$, including at finite widths and heights. Together with the regular quotient this proves the desired bound and limits for the reduced analogue. At finite $L$ use only displacements available in the strip.

**Return to the physical ratio.** At fixed $L,T$ the original normalized entries after $H\to\infty$ are real analytic for $0<q<1$. Indeed transfer vertically through the finite $x,y$ cross-section. All layers except the $z=0$ layer are identical in numerator and denominator; the two long constant-phase portions have simple positive Perron roots and analytic spectral projections by finite-dimensional simple-eigenvalue perturbation. The common powers cancel and the limiting denominator is strictly positive. Near zero these limits are analytic also at zero after removing the straight-step factor as in (19). One direct verification uses the spatial support rule for (2): for fixed $N$ each active site flips at least once, so the exact-union weights are at most $(2^N|q|)^{|X|}$ by counting histories with nonnegative spatial powers. The preceding scalar deletion estimate applies on a disk depending on $N$. Differences of diagonal log coefficients at fixed $L$ are localized vertically to within $O(n+1)$ of the changed row, and the marked ratio is localized as well. This justifies coefficientwise passage to the height limit, without uniformity in $N$.

At each order, the reduced ratios have exactly the same height-limit coefficients as the original ones. The common scalar cancels. In the diagonal log all terms involving an omitted end correction are confined to a bounded distance of an end at fixed order, as above, and are identical for the two boundary conditions. In a marked ratio they cannot reach the changed interval. Thus the reduced and original functions agree near zero for each fixed $L,T$, and hence agree throughout the real part $0<q<r_0$ of the **uniform** reduced disk by the analytic identity theorem. We may now take the width limit and the displacement sum by the absolute estimates just proved. This proves the analyticity and bound for the physical (19).

**Leading time dependence.** Fix $n<N$ and work through order $n$. In the reduced expression the no-bad-bond subspace is invariant for $R$ and is exactly the flat singleton or the space of single-step positions. On it $R=e^A$ by (12); on the complementary block $R=O(q)$ since $R(0)$ is the no-bad-bond projection. Thus the complementary block of $R^N$ does not contribute in these orders. Write $C_{ij}=\langle c_i,U c_j\rangle$ and $C_f=\langle f_0,U f_0\rangle$ in the respective systems. The normalized matrix through order $n$ is therefore
$$
 C e^{N A} C^{\mathsf T}/C_f^2
\tag{23}
$$
on the step positions. In the bulk the generator is translation invariant through each fixed order: the interaction support is within $4n$ of the kink and shifts are at most $n$. The ratios $C_{ij}/C_{ii}$ likewise have bulk translation-invariant coefficients by the marked-interval rule and start at order $|i-j|$. To check the diagonal factor take the $ii$ entry of (23). It is $(C_{ii}/C_f)^2$ times a bulk translation-invariant series with constant term 1. The physical diagonal ratio has already been shown to stabilize independently of $i$. Taking the formal square root through 1 proves that $C_{ii}/C_f$ stabilizes independently of $i$. Its coefficients do not depend on $N$, since the ratio on the left is a single change-of-basis ratio in finite volume, and for order $n$ it suffices to use any one $N>n$ to prove stabilization. No unnormalized overlap in growing volume has been assumed bounded below.

Let $B(p)$ be the resulting formal Laurent transform of $C/C_f$ in the bulk, using $e^{p(i-j)}$; only finitely many displacements enter at each order. Transforming (23) gives
$$
 F_N(p)e^{-Na(ip)}=B(p)B(-p)\pmod{q^{N}} .
$$
The coefficient at order $n$ on the right is bounded by $C^{n+1}$ uniformly in the strip by taking $N=\max(2,n+1)$ and applying the proved analytic bound and Cauchy's inequality on a fixed smaller circle. Thus the right side defines an analytic $E=1+O(q)$ there. Returning to arbitrary $N$, the two sides agree through order $N-1$ and are bounded by $Ce^{CN}$ on a fixed smaller circle. The maximum principle after division by $q^N$ proves (21) (absorbing the exponential factor on multiplying back). $\square$

### 7.3. Tilt and conclusion

Put $b(p)=a(ip)$. For small fixed real $q>0$ and small real $p$, $b''(p)>0$ since $b(p)=2q\cosh p+O(q^2)$ locally analytically. Moreover for $|\theta|\le\pi$,
$$
 \operatorname{Re}\big(b(p+i\theta)-b(p)\big)\le -c q\theta^2.
$$
Indeed the first harmonic gives $-2q\cosh p(1-\cos\theta)$ and the remaining terms cost $Cq^2\theta^2$ by (13) and $1-\cos(r\theta)\le r^2\theta^2/2$. For $v$ close to 0 choose $p$ near zero with $b'(p)=v$. Fourier inversion of (21) on $p+i[-\pi,\pi]$ for $r=Nv+O(1)$ yields
$$
 G_T(r)=e^{N b(p)-pr}\frac{E(q,p)}{\sqrt{2\pi N b''(p)}}(1+o(1)).
$$
In detail, after removing the exponential the integrand from the leading term at $\theta=s/\sqrt N$ tends to $E(q,p)\exp(-s^2 b''(p)/2)$ and is bounded by $C e^{-cq s^2}$; the remainder is bounded in the unscaled integral by $C(Cq e^{-b(p)})^N$. Here $q$ is fixed, and $E(q,p)$ is real positive by its real series and proximity to 1. Reversing the sign of $v$ changes $p$ to $-p$ and gives the same rate. By (20),
$$
 \beta\frac{\sigma(\phi)}{\cos\phi}=-\log q+p v-b(p)=\beta s+\frac{\tan^2\phi}{4D_*}+O(\tan^4\phi),
$$
since $b''(0)=2D_*$ and $b$ is even. This also proves analyticity near zero, so $\beta(\sigma(0)+\sigma''(0))=1/(2D_*)$, as claimed. This completes Theorem 1. $\square$

For the facet profile write $c=\pi^2D_* /(3\beta)$. At $x=s+u$, $u>0$, the profile deficit is $\sup_{m\ge0}\{um-[f(m)-f(0)-sm]\}$. For any $\epsilon\in(0,c)$ the bracket is bounded between $(c-\epsilon)m^3$ and $(c+\epsilon)m^3$ up to some $m_0>0$. Beyond $m_0$ its ratio to $m$ is nondecreasing by convexity, and thus that range cannot contribute for small $u$. Maximizing the two cubics and then sending $\epsilon\downarrow0$ gives $2u^{3/2}/(3\sqrt{3c})(1+o(1))$, with prefactor $2\beta\sqrt{2(\sigma(0)+\sigma''(0))}/(3\pi)$.

## 8. Relation to earlier work

The model and milestones are those of Physics Commons [PC-90700, #5690](https://github.com/OpenRSI-Foundation/physics-commons/issues/5690). We use the surface-tension existence and convexity theorem as stated in [1]. For the stiffness we use only the directional derivative identification with the free energy per unit step length [2] as detailed in Section 7.1. We do not use an independent-step hypothesis, an SOS approximation or a uniform-in-slope extrapolation of a liquid-phase result. In particular, the tilted torus theorem of Laslier and Lubetzky [3, Theorem 1] concerns slopes bounded away from the axial regime here. Ioffe and Velenik [4, Section 4.3.2] discuss the general difficulty of controlling the residual interaction of several low-temperature lines. The local rotation and collection estimates above provide a different route for this question: they leave the high-defect sector in the full transfer space and estimate the remaining interactions as forms. Section 6 gives the cubic expansion independently of the single-step input, while Section 7 matches its coefficient to the stiffness.

### References

1. S. Miracle-Solé, *Facet shapes in a Wulff crystal*, [arXiv:1206.3736v1](https://arxiv.org/abs/1206.3736v1), Sections 1 and 4.
2. S. Miracle-Solé, *Surface tension, step free energy and facets in the equilibrium crystal*, [CPT-94/P.3083, mp_arc 94-326](https://web.ma.utexas.edu/mp_arc/c/94/94-326.ps.gz), especially Sections 3–5, (27)–(36), Theorems 5 and 7. Numbering here refers to the October 1994 preprint.
3. B. Laslier and E. Lubetzky, *GFF for 3D Ising interfaces in three moves of Tetris*, [arXiv:2611.16943v2](https://arxiv.org/abs/2611.16943v2), Theorem 1 and Section 1.
4. D. Ioffe and Y. Velenik, *Low-temperature interfaces: prewetting, layering, faceting and Ferrari–Spohn diffusions*, [arXiv:1611.00658v3](https://arxiv.org/abs/1611.00658v3), Section 4.3.2.
