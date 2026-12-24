# Vanishing charge and spin Drude weights in the half-filled Hubbard chain at positive temperature

## 1. Statement and strategy

**Theorem.** In the infinite-volume, zero-field, zero-chemical-potential state of PC-90761, for every real $U\ne0$ and every $0<\beta<\infty$,

$$
 D_c(\beta,U)=D_s(\beta,U)=0. \tag{1}
$$

The on-site interaction is $U(n_{x\uparrow}-1/2)(n_{x\downarrow}-1/2)$ and the hopping amplitude in the Hamiltonian is $-1$. All norms and projections used to prove (1) are taken at the specified temperature. No finite-ring time average enters.

The local algebra behind the proof is the spin-current cancellation and the cubic construction of [2], originally used at infinite temperature. There is a difficulty with taking those norm estimates to positive inverse temperature: two spins at *different* sites in a cubic term can contract, and different translates of a local field need not be orthogonal. Here we subtract all internal thermal contractions. A bound on the remaining products follows from clustering through order six. Only one cubic construction is needed: its differentiated cutoff lies on a shell in two relative coordinates, and an average over disjoint shells tends to zero in norm after the contractions are removed.

The contraction that survives in the current direction is twice the zero-wave-number static variance of a spin component. We prove it is strictly positive by testing a slowly tapered spin sum against a single-site matrix unit and using the finite-temperature KMS condition. We work first with the spin current for both signs of $U$ and then transform the result to charge.

## 2. Infinite-volume conventions

Write $\theta_x$ for spatial translation, $\tau_t$ for time evolution, $D=i[H,\cdot]$ for the local derivation, and $\omega=\omega_{\beta,U}$ for the state. We use the four-state spin-chain algebra of the question. All fermionic fields used in the proof are even local expressions; in particular their spin-chain supports lie in the intervals spanned by their fermionic sites. Disjoint such intervals commute.

We use the following results from [1], with theorem numbers from arXiv:2011.00611v2. The hypotheses are a finite-dimensional chain on $\mathbb Z$, a translation-invariant finite-range interaction and its thermal state. Here the interaction consists of on-site and nearest-neighbor matrices. Section 2.1 and Theorem 2.2 give uniqueness, space-time invariance and exponential clustering. In particular, for local matrices $A,B$ on separated intervals,

$$
 |\omega(AB)-\omega(A)\omega(B)|\le C\|A\|_{\rm op}\|B\|_{\rm op}
 e^{-c\,\operatorname{dist}(A,B)} . \tag{2}
$$

All constants may depend on $\beta,U$. We use (2) across a single gap at a time.

For a local $A$ denote its class in the zero-wave-number Hilbert space by $[A]$. Its inner product is

$$
 \langle [A],[B]\rangle_0=\sum_{z\in\mathbb Z}
 \big(\omega((\theta_z A)^\dagger B)-\omega(A^\dagger)\omega(B)\big). \tag{3}
$$

This is [1, Eq. (15)], with null vectors factored out before completion. In particular $[\mathbf 1]=0$ and $[\theta_z A]=[A]$ by absolute convergence and reindexing. Brackets denote a linear map, not an algebra homomorphism.

By [1, Theorem 5.11.III–IV, Eq. (64), Corollary 8.10 and Eq. (5)], time evolution induces a strongly continuous unitary group on this space. Its skew-adjoint generator $L$ has all local classes in its domain and $L[A]=[DA]$. If $P$ denotes projection onto the fixed subspace $\ker L$, then

$$
 P[DA]=0,\qquad D_{\rm Drude}(j)=\frac\beta2\|P[j]\|_0^2 . \tag{4}
$$

The first assertion follows by pairing with a fixed vector and differentiating at zero. The second is [1, Theorem 3.2.I] with the prefactor from the question for a Hermitian current $j$. Thus for every finite local primitive we can discard its derivative *before* taking any limit. No uniform bound on the primitives will be used.

### Open intervals and analytic local elements

We give details of the KMS and symmetry facts needed below, including why we can use open-interval Gibbs states for static identities. On a finite interval $I$ take all on-site and hopping terms contained in $I$, and write $D_I=i[H_I,\cdot]$. For $A$ supported on $m$ consecutive sites (or inside such an interval) the series

$$
 \tau_z^I(A)=\sum_{n\ge0}\frac{z^n}{n!}D_I^n A \tag{5}
$$

converges in operator norm uniformly in $I$ containing the support and on compact sets of complex $z$. Indeed expand in nested commutators, keeping an enclosing interval that grows whenever a bond extends it. There are at most two choices for each growth step. If there are $k$ of them, at each of the other $n-k$ steps there are at most $2(m+k)$ possible internal terms. Disjoint terms contribute zero. Let $b$ bound twice the norm of each individual interaction matrix. For $|z|\le t$ the sum of the norm majorants is at most

$$
 \|A\|_{\rm op}\sum_{k\ge0}\frac{(2bt)^k}{k!}\exp(2bt(m+k))<\infty . \tag{6}
$$

Here $\binom nk$ selects the growth steps. Each fixed Taylor coefficient stabilizes as $I$ exhausts the line. Thus the thermodynamic limit is entire on local $A$; on real times it is the given dynamics.

Write $\omega_I$ for the normalized open Gibbs state. Along a locally converging subsequence, with limit $\omega_*$, the functions $\omega_I(B\tau_z^I(A))$ for fixed local $A,B$ converge to $\omega_*(B\tau_z(A))$ by (5)–(6) and approximation by local polynomials. In $0\le\operatorname{Im}z\le\beta$ they are bounded by $\|A\|_{\rm op}\|B\|_{\rm op}$ by the three-lines theorem: on each boundary line this follows by unitarity and Gibbs cyclicity, and each finite-volume function is bounded in the strip. The boundary values satisfy the KMS relation, hence so do the limits. The uniform bound extends the strip functions by norm approximation from local pairs to all pairs. Thus $\omega_*$ is KMS. Subsequences with local limits exist by compactness on the countable family of finite intervals, and uniqueness identifies the limit of the whole family with $\omega$. In particular, for local $A,B$,

$$
 \omega(AB)=\omega(B\tau_{i\beta}(A)),\qquad
 \|\tau_{i\beta}(A)\|_{\rm op}<\infty . \tag{7}
$$

This also allows the use of exact finite-interval symmetries on even local expressions and their real-time correlations. For example, spatial reflection $x\mapsto-x$ on the fermion labels preserves the state, by taking symmetric intervals. So do joint spin rotations of the two modes at every site. These are finite CAR automorphisms preserving the trace and $H_I$: the hopping is spin independent and the interaction is a function of the total occupation at each site. The open-interval Jordan–Wigner formulas for even operators agree with their infinite-chain versions when their supports lie inside. Reflection here means the fermionic relabeling, so it need not be identified with a bare reversal of tensor factors.

## 3. Strict positivity of the static variance

For a non-scalar centered Hermitian single-site matrix $q$ put $q_x=\theta_x q$, $c(r)=\omega(q_0 q_r)$ and

$$
 \chi_q=\sum_{r\in\mathbb Z}c(r)=\|[q]\|_0^2 . \tag{8}
$$

**Lemma 1.** $\chi_q>0$.

**Proof.** Suppose $\chi_q=0$. For integers $R\ge1$ set $a_R(x)=(1-|x|/R)_+$ and $Q_R=\sum_x a_R(x)q_x$. Translation invariance and the assumed zero sum give

$$
 \omega(Q_R^2)=-\frac12\sum_r c(r)\sum_x(a_R(x+r)-a_R(x))^2
 \le \frac1R\sum_r r^2|c(r)| . \tag{9}
$$

Indeed the squared $\ell^2$ norm of the unit difference is $2/R$, and a displacement $r$ is a sum of $|r|$ such differences. The last sum is finite by (2).

In an eigenbasis of $q$ choose a basis vector $v$ with $\omega(|v\rangle\langle v|)>0$ (the projections sum to one), and $u$ with a different eigenvalue. The on-site matrix $A=|u\rangle\langle v|$ at the origin satisfies $[Q_R,A]=\lambda A$ for a fixed $\lambda\ne0$. In this commutator we use the full local spin-chain matrix algebra. By (7),

$$
 \lambda\omega(A^\dagger A)
 =\omega(Q_R A\tau_{i\beta}(A^\dagger))-\omega(A^\dagger A Q_R). \tag{10}
$$

Both terms on the right tend to zero by Cauchy–Schwarz and (9), since the other factors are fixed bounded operators. The left side is nonzero, a contradiction. $\square$

## 4. A bound for products with internal contractions removed

The next estimate permits arbitrary coincidences of positions, including partially overlapping bond operators. It will replace independence of the sites.

For a list of centered local fields, using any translates of a fixed finite collection of bounded local matrices and their adjoints, set

$$
 \begin{aligned}
 W(A,B)&=AB-\omega(AB)1,\\
 W(A,B,C)&=ABC-\omega(AB)C-\omega(AC)B-\omega(BC)A-\omega(ABC)1 .
 \end{aligned} \tag{11}
$$

The fields inside expectations always have the displayed order. In particular $W(A,B,C)^\dagger=W(C^\dagger,B^\dagger,A^\dagger)$. These products have mean zero; the notation does not assume a Gaussian state.

**Lemma 2.** Let $p=2$ or $3$. Fix the ordered labels $X^1,\ldots,X^p$ of the centered fields and write $X^i_x=\theta_x X^i$. For finitely supported $f$ on $\mathbb Z^{p-1}$,

$$
 \left\|\sum_{r=(r_2,\ldots,r_p)} f(r)
 [W(X^1_0,X^2_{r_2},\ldots,X^p_{r_p})]\right\|_0
 \le C\left(\sum_r |f(r)|^2\right)^{1/2}. \tag{12}
$$

**Proof.** For an ordered list $Y_1,\ldots,Y_n$ define scalar cumulants recursively by

$$
 \omega(Y_1\cdots Y_n)=\sum_{\pi}\prod_{B\in\pi}\kappa(Y_i:i\in B), \tag{13}
$$

where $\pi$ ranges over all set partitions of the indices and each block inherits the original index order. In particular, singletons vanish for the centered fields in use.

For $2\le n\le6$, if the translation parameters of the fields are $x_i$, we have

$$
 |\kappa(Y_1,\ldots,Y_n)|\le C e^{-c\,(\max_i x_i-\min_i x_i)}. \tag{14}
$$

To see this, split the spatially sorted positions at a largest gap, of size at least the diameter divided by $n-1$. If the gap is bounded by twice a fixed support radius plus one, the diameter is bounded and the recursive definition suffices. Otherwise the two groups have disjoint enclosing intervals. Fields from opposite groups commute, so we can factor the moment into the product of the two submoments, up to the error from (2) across that gap. The product of submoments expands into exactly the partitions with no block crossing the gap. After subtracting these, each remaining proper partition has a smaller crossing block to which induction applies, giving exponential decay in the gap. The partition with just one block now satisfies the bound as well. This argument starts with (2) at $n=2$ and never reorders within either group.

In the expectation of a product of two $W$'s, each of length $p$, the expansion (13) retains precisely the partitions in which **every block meets both lists**. In fact an internal non-singleton block of one list can only be a pair or a full triple, with at most one such block in the list. Its cumulant is the corresponding moment since the entries are centered. The subtractions in (11) remove the partitions containing that block, and multiplying the two subtractions restores those removed twice. This inclusion-exclusion argument also applies when positions coincide.

For the Gram matrix in (12), fix the first configuration $x=(0,r_2,\ldots,r_p)$ and take the adjoint of that word. In (3) we can shift the second word instead. Summing absolute values over its relative positions and the common shift amounts to summing over all $y=(y_1,\ldots,y_p)\in\mathbb Z^p$ once. There is no disconnected mean term. In each surviving partition, assign to every $y_i$ a fixed $x_{a(i)}$ in its block. The product of the bounds (14) is at most

$$
 C\exp\left(-\frac cp\sum_{i=1}^p |y_i-x_{a(i)}|\right), \tag{15}
$$

because each block contains at most $p$ of the $y$ coordinates. Its sum over all $y$ is bounded uniformly in $x$. There are only finitely many partitions. This bounds the absolute row sums of the Gram matrix, and Hermiticity bounds the column sums. The Schur bound gives (12). $\square$

## 5. The local Hubbard identities

Let $c_x$ be the column of annihilators and $t^a=\sigma^a/2$ the spin matrices. With $a=1,2,3$ define

$$
 \begin{aligned}
 T_{xy}^a&=c_x^\dagger t^a c_y, & S_x^a&=T_{xx}^a,\\
 j_x^a&=-i(T_{x,x+1}^a-T_{x+1,x}^a),& K_x^a&=T_{x,x+2}^a+T_{x+2,x}^a-2S_{x+1}^a .
 \end{aligned} \tag{16}
$$

Thus $j_x^3$ is the spin current of the question. The three vectors $S,j,K$ have centered components by spin-rotation symmetry. In particular, rotations by $\pi$ give $\omega(S_y^a S_k^b)=0$ if $a\ne b$. Write

$$
 g(r)=\omega(S_0^1 S_r^1),\qquad \chi=\sum_r g(r)>0, \tag{17}
$$

using Lemma 1. The cross product preserves the indicated factor order. Put $C_{ij}=S_i\times S_j$ and $A_x=S_x\times j_x-j_x\times S_{x+1}$. Then

$$
 DS_x=j_{x-1}-j_x,\qquad Dj_x=K_x-K_{x-1}-U A_x . \tag{18}
$$

These identities are the local input of [2, Eq. (U4) and preceding continuity equation]. Here is a verification. Write $H=H_{\rm hop}+U V$. The CAR give

$$
 [H_{\rm hop},T_{ij}]=-T_{i-1,j}-T_{i+1,j}+T_{i,j-1}+T_{i,j+1}.
$$

Substitution gives the hopping terms in (18), and $[V,S_x]=0$. With $y=x+1$, $e_\uparrow=1$, $e_\downarrow=-1$ and $\bar\sigma$ the opposite spin, the on-site number commutators give

$$
 i[V,j_x^3]=\tfrac12\sum_\sigma e_\sigma(n_{x,\bar\sigma}-n_{y,\bar\sigma})
 (c_{x\sigma}^\dagger c_{y\sigma}+c_{y\sigma}^\dagger c_{x\sigma}). \tag{19}
$$

For $X^\pm=X^1\pm iX^2$, direct multiplication gives

$$
 \begin{aligned}
 i(S_x^+j_x^- -j_x^+ S_y^-)
 &=(n_{y\downarrow}-n_{x\downarrow})c_{x\uparrow}^\dagger c_{y\uparrow}\\
 &\quad +(n_{x\uparrow}-n_{y\uparrow})c_{y\downarrow}^\dagger c_{x\downarrow} .
 \end{aligned} \tag{20}
$$

Indeed insert $S_x^+=c_{x\uparrow}^\dagger c_{x\downarrow}$ and $j_x^+=-i(c_{x\uparrow}^\dagger c_{y\downarrow}-c_{y\uparrow}^\dagger c_{x\downarrow})$, and interchange the two spins for the minus components. Subtract the spin-interchanged version of (20) and divide by two. This gives $A_x^3$ equal to the negative of (19); rotations give the remaining components.

Each $[S_0^a]$ lies in $\ker L$ by (18). Let $E$ be orthogonal projection onto their span. By fermionic reflection and translation invariance,

$$
 \langle[S_0^a],[j_0^3]\rangle_0=-\langle[S_0^a],[j_{-1}^3]\rangle_0
 =-\langle[S_0^a],[j_0^3]\rangle_0=0 . \tag{21}
$$

Indeed reflection sends $S_x^a$ to $S_{-x}^a$ and $j_0^3$ to $-j_{-1}^3$. Thus $P-E$ is an orthogonal projection, it kills every $[S_x^a]$ and $[Dp]$ for local $p$, and $(P-E)[j_0^3]=P[j_0^3]$.

## 6. A cubic primitive at one scale

For a translation-invariant coefficient of finite relative support, $\sum^*$ means the sum of the **classes of the products**, once per orbit of simultaneous translation of the named integer coordinates. The brackets on the products are implicit. For instance $\sum^*_{x,y}f(y-x)A_x B_y=\sum_r f(r)[A_0 B_r]$. One may anchor any one coordinate at zero. The result is the class of a finite local sum. Taking its derivative means applying $L$, or equivalently applying $D$ to the anchored products before taking classes. All reindexings below are equivariant under common translation.

For integers $\ell\ge4$ choose a real Lipschitz cutoff $\varphi$ on $[0,\infty)$ equal to one through $1$, linear from $1$ to $0$ on $[1,2]$, and zero thereafter. Set

$$
 \begin{aligned}
 G(i,j,k)&=\varphi\left(\frac{\max(i,j,k)-\min(i,j,k)}{\ell}\right),\\
 F(i,k)&=G(i,i+1,k),\qquad
 \Delta G(x,y,k)=G(x+1,y,k)-G(x,y,k).
 \end{aligned} \tag{22}
$$

The symmetric kernel gives the following version of the cubic primitive of [2, Eq. (U9)], with the component labels cyclically permuted, no spectators and no scalar normalization:

$$
 p_\ell=\sum_{i<j,\ k}^{*}G(i,j,k) C_{ij}^2 S_k^1
       +\frac1U\sum_{i,k}^{*}F(i,k) j_i^2 S_k^1 . \tag{23}
$$

Here superscripts are Cartesian component indices: $(X\times Y)^2=X^3Y^1-X^1Y^3$. Every $k$ is allowed, including endpoints. There is no need for a subtraction linear in the spins, whose class would have zero derivative anyway.

The exact derivative, prior to taking any expectations, is

$$
 \begin{aligned}
 Lp_\ell&=B_\ell+T_\ell+U^{-1}V_\ell,\\
 B_\ell&=\sum_{x,y,k:\ y\notin\{x,x+1\}}^*
 \operatorname{sgn}(y-x)\Delta G(x,y,k)
 (j_x^3 S_y^1 S_k^1-j_x^1 S_y^3 S_k^1),\\
 T_\ell&=\sum_{x,\ i<j}^*\Delta G(x,i,j)
 (S_i^3 S_j^1-S_i^1 S_j^3)j_x^1,\\
 V_\ell&=\sum_{x,k}^*\big((F(x,k)-F(x+1,k))K_x^2 S_k^1
       +(F(x,k+1)-F(x,k))j_x^2 j_k^1\big).
 \end{aligned} \tag{24}
$$

For clarity, differentiating the ordered pair in the first sum of (23) gives the following terms at bond $x,x+1$.

* The pair $i=x,j=x+1$ gives $(S_x\times j_x-j_x\times S_{x+1})^2 S_k^1$ with coefficient $F(x,k)$. These terms cancel exactly with the $-U A_x$ part of the second sum's derivative by (18).
* If the unchanged member of the pair is $y>x+1$, the two differentiated positions $x$ and $x+1$ give $-G(x,y,k)$ and $G(x+1,y,k)$ multiplying $(j_x\times S_y)^2 S_k^1$. For $y<x$ the order of the two factors in the cross product is interchanged. They commute because $y$ is off the bond, so this changes the sign. This yields $B_\ell$.

Differentiating the last spin of the first sum gives $T_\ell$ by the symmetry of $G$. Finally the $K$ difference and the derivative of the last spin in the second sum give $U^{-1}V_\ell$ by reindexing. This proves (24), including coincidences: we used the product rule in the displayed order and never commuted the third factor through the first two.

## 7. Removing the thermal contractions

In $V_\ell$ we may replace both products by $W$ from (11) because constants have zero class. With $x=0$ each weight is supported on $O(\ell)$ positions $k$ and is bounded by $\ell^{-1}$, since changing one argument of the diameter by one changes it by at most one (the same holds for moving the two adjacent arguments together). Lemma 2 gives

$$
 \|V_\ell\|_0\le C\ell^{-1/2}. \tag{25}
$$

Let $Y_\ell$ be the sum of $B_\ell$ and $T_\ell$ with each ordered triple replaced by $W$ in (11). The difference from the original sum consists of constants and linear terms obtained by contracting one pair. Constants vanish in (3). Contracting a current with a spin leaves a single spin, annihilated by $P-E$. We do not set such contractions to zero, even at coincident sites. Contracting two spins with different labels gives zero by spin symmetry. Thus the only remaining term comes from the pair $S_y^1 S_k^1$ in $B_\ell$, and

$$
 (P-E)(B_\ell+T_\ell)=(P-E)Y_\ell+b_\ell P[j_0^3], \tag{26}
$$

where

$$
 b_\ell=\sum_{d\notin\{0,1\},\ r\in\mathbb Z}
 \operatorname{sgn}(d)\big(G(1,d,d+r)-G(0,d,d+r)\big)g(r). \tag{27}
$$

Here $x=0$, $d=y-x$ and $r=k-y$. In particular every separation $r$, not just zero, enters this formula.

Set $v_d(r)=G(0,d,d+r)$. At fixed $r$ the difference in (27) is $v_{d-1}(r)-v_d(r)$. The signed sum over $d\le-1$ telescopes to $v_{-1}(r)$ and the sum over $d\ge2$ to $v_1(r)$. Since $0\le G\le1$ and both boundary values tend to one for each $r$, absolute summability from (2) gives

$$
 b_\ell=\sum_r\big(v_{-1}(r)+v_1(r)\big)g(r)\longrightarrow 2\chi>0 . \tag{28}
$$

## 8. Averaging the shells

Every coefficient in $Y_\ell$, with $x=0$, has absolute value at most $1/\ell$. In each of the four ordered triples it is zero unless the diameter of the three integer parameters belongs to $[\ell,2\ell+1]$. Indeed moving one parameter by one changes the diameter by at most one, and $\varphi$ is constant on both complementary ranges in (22). There are at most $(4\ell+3)^2$ choices of the other two parameters. Hence each of the four coefficient arrays has bounded $\ell^2$ norm, uniformly in $\ell$. For the triples ending in a current the anchoring in (12) is obtained by a bijection of the relative coordinates, which preserves the diameter and the sum of squares.

For $\ell_n=4^n$, $n=1,2,\ldots$, these diameter shells are disjoint. The average over the first $M$ arrays for each ordered label list has $\ell^2$ norm at most $C M^{-1/2}$. By (12) and the triangle inequality over the four lists,

$$
 \left\|\frac1M\sum_{n=1}^M Y_{\ell_n}\right\|_0\le C M^{-1/2}. \tag{29}
$$

The disjointness used here is in **coefficient space**. Orthogonality of the corresponding thermal observables is neither assumed nor needed.

Apply $P-E$ to (24), using (4), (21) and (26). Average the result over $n=1,\ldots,M$. By (25) and (29),

$$
 \left|\frac1M\sum_{n=1}^M b_{\ell_n}\right|\,\|P[j_0^3]\|_0
 \le C M^{-1/2}+\frac{C}{|U|M}\sum_{n=1}^M 2^{-n}. \tag{30}
$$

By (28) the coefficient on the left tends to $2\chi>0$. This proves $P[j_0^3]=0$, hence $D_s(\beta,U)=0$ for either sign of the nonzero interaction. All sums before the last limit involve only finite local primitives. No rate of convergence of the time average is needed.

## 9. Charge and normalizations

On open intervals use the CAR automorphism $\gamma$ given by

$$
 c_{x\uparrow}\mapsto c_{x\uparrow},\qquad
 c_{x\downarrow}\mapsto(-1)^x c_{x\downarrow}^\dagger . \tag{31}
$$

For adjacent down-spin modes the staggering sign and the fermionic reordering sign cancel, so each directed hopping becomes the opposite directed hopping. The centered down-spin occupation changes sign. Hence $\gamma H_I(U)=H_I(-U)$ and $\gamma j_x^3=j_x^{\rm charge}/2$, with $j_x^{\rm charge}$ exactly as in the question. The finite-interval trace is preserved. Applying (31) to the thermal correlations at $-U$ and passing to the infinite line at fixed sites and fixed real time by Section 2 gives the spin correlations at $-U$ equal to one quarter of the charge correlations at $U$, including the disconnected terms. Summing in space and using (4) yields

$$
 D_c(\beta,U)=4D_s(\beta,-U)=0 . \tag{32}
$$

This transformation was used only on even expressions in finite intervals and their limits. No extension commuting with translations on all odd spin-chain matrices is needed.

### Normalization checks

In the product trace each species contributes $1/2$ to the squared norm of the charge current on its bond (exactly one occupied mode), and other bonds and mixed species give zero. Thus $S_0(0)=1$.

At $U=0$, (23) is unavailable. In this free case the charge current is conserved modulo a spatial difference by the hopping computation in Section 5 with the spin matrix replaced by the identity. Write $\epsilon(k)=-2\cos k$, $v(k)=2\sin k$ and $f(k)=(1+e^{\beta\epsilon(k)})^{-1}$. The infinite-chain two-point occupation kernel has symbol $f$. Indeed the open-interval quadratic Hamiltonian diagonalizes into independent fermionic modes whose occupations have means $(1+e^{\beta\epsilon})^{-1}$ at mode energy $\epsilon$. This gives the finite two-point matrix as the same function of the single-particle hopping matrix. Uniform polynomial approximation on $[-2,2]$ gives its local limit since matrix elements of each fixed power stabilize. The free four-point contraction formula follows by expanding in the independent modes and using the CAR, and passes to this local limit.

For one species the bond current has momentum kernel $e^{i(q-k)x}i(e^{-ik}-e^{iq})$ with measure $dk\,dq/(2\pi)^2$. The connected equal-time contraction with the bond at zero therefore has integrand $e^{i(q-k)x}|e^{-ik}-e^{iq}|^2 f(k)(1-f(q))$. Fourier summation over $x$ sets $q=k$ by smoothness and periodicity. Including both species, the zero-wave-number variance is $2\int_{-\pi}^{\pi}v(k)^2 f(k)(1-f(k))\,dk/(2\pi)$. Multiplication by $\beta/2$ gives the low-temperature limit $\sum_{k=\pm\pi/2}|v(k)|/(2\pi)=2/\pi$, since $\beta f(1-f)$ tends to the delta mass in energy. These checks are independent of the interacting proof.

## References

1. Benjamin Doyon, *Hydrodynamic Projections and the Emergence of Linearised Euler Equations in One-Dimensional Isolated Systems*, Commun. Math. Phys. **391**, 293–356 (2022), doi:10.1007/s00220-022-04310-3. The numbering here refers to [arXiv:2011.00611v2](https://arxiv.org/abs/2011.00611v2).
2. fykuang02, *Spin and eta transport in the half-filled Hubbard chain*, PC-3087, submission 5071, version 1, [Uniform subballistic power bound for the Hubbard spin and charge responses](https://github.com/fykuang02/PC-3087/blob/v1/upper.md), Sections 2 and 4. The algebraic identities and cubic primitive in Sections 5–6 above adapt that construction. The thermal estimates and projection argument here do not use its tracial norm bounds.
