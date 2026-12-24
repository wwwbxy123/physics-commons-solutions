# A scaling limit, not a fixed-spin plateau (PC-90731)

This is a partial-result note. The thermodynamic limit is taken **first**. Even a limiting plateau on a field scale of order one does not imply Milestone 1. The use of positive-square commutator bounds and localization is inspired by the earlier pyrochlore calculation PC-90789; the arguments needed here are given below.

## Statement

Write $N=L^2$, $h=3S+t$, $e_S=e^{(S)}_0$. With constants defined below, the result of the calculation is

$$
e_S(3S+t)=-2S^2-tS/3+S e_2+e_4-\frac1{18}\operatorname{dist}(t,I)^2+o(1),\qquad I=[6m+3d,-3d]. \tag{1}
$$

Here $I$ has strictly positive length; the optional enclosure below gives $0.8952438<|I|<0.8952440$. For any fixed real $t$, every thermodynamic magnetization at $3S+t$ is therefore

$$
S/3+(t-\operatorname{proj}_I t)/9+o(1).
$$

Indeed apply the secant bounds for a concave function at $t\pm s$, first let $S\to\infty$ then $s\downarrow0$. The same conclusions are locally uniform in $t$, by the secant bounds on a finite mesh and monotonicity of the slopes. In particular the two possible edges of a genuine fixed-spin plateau at $S/3$ must lie within $o(1)$ of the interval $3S+I$ (not necessarily near its endpoints).

In the dual variables, for every **fixed** real $q$ we obtain

$$
u_S(S/3+q)=-S^2+3Sq+Se_2+e_4+\tfrac92 q^2+\max_{t\in I} tq+o(1).
$$

Indeed, by the slope conclusion, one can enclose the maximizing field between $3S+\min I-9|q|-1$ and $3S+\max I+9|q|+1$ for all sufficiently large $S$. Uniform convergence on this bounded offset range permits maximizing (1). Thus the limiting correction has a kink of the specified width; the order of limits does not establish a kink before taking $S\to\infty$.

## Exact squares and the harmonic symbol

Use **both** triangle orientations, with weights $w=1/2$. Write $B_i=S_i^+/\sqrt{2S}$, $Q_p=\sum_{i\in p} S_i^z-S$, $C_{pi}=\sqrt w\,1_{i\in p}$, $R=CB$. All operators are on spins unless oscillator variables are explicitly specified. Adding $N(2S^2+3S/2+tS/3)$ to the field Hamiltonian gives exactly

$$
K(t)=\tfrac S2\sum_p(R_p^*R_p+R_pR_p^*)+\tfrac12\sum_p w Q_p^2-\tfrac t3\sum_p w Q_p. \tag{2}
$$

In particular replacing $Q_p$ by $Q_p-r$ in its square and $t$ by $t'=t-3r$ in the linear term gives $K(t)+Nr^2/2$. Denote that modified operator by $K_r(t')$.

Use three-site cells with primitive translations $(1,1),(2,-1)$ and offsets $0,(1,0),(-1,0)$. The Bloch matrix $A=C^*C$ has diagonal 3 and off-diagonals from the six nearest neighbors. In the physical-position phase convention its cyclic off-diagonals are all $\gamma=\sum_{\delta} e^{ik\cdot\delta}$, $\delta=(1,0),(0,-1),(-1,1)$ (coordinates dual to lattice indices). Equivalently, in cell phases $k\cdot(1,1)=u$, $k\cdot(2,-1)=v$, the cyclic entries are $f,e^{i(u+v)}f,f$ with $f=1+e^{-iu}+e^{-iv}$. We integrate with probability Haar measure in $(u,v)$, denoted by a bar. $A$ is positive definite except at the cell origin: in physical phases it is diagonal in the three color Fourier vectors with eigenvalues $|1+e^{iq_1}+e^{iq_2}|^2$ for $q=k$ shifted by each of the three color momenta. At zero two eigenvalues vanish quadratically (the complex zero has invertible real Jacobian), the third equals 9.

Fix the sign pattern $\eta=\operatorname{diag}(1,1,-1)$. Set $D=C\eta C^*$, let $P_-$ be its negative spectral projector, $P_+=1-P_-$. Put

$$
U=\eta C^* P_+D^{\dagger} C\eta,\quad V=-\eta C^* P_-D^{\dagger} C\eta,\quad e_2=-3/2+\overline{\operatorname{tr}|D|}/6, \tag{3}
$$

where $\dagger$ denotes pseudoinverse. Away from zero $U-V=\eta$. The letters $U,V$ also denote the corresponding real-space convolution kernels. On each triangle in color order they restrict to

$$
V_p=\begin{pmatrix}n&m&d\\m&n&d\\d&d&1+2n\end{pmatrix},\qquad U_p=V_p+\eta . \tag{4}
$$

Indeed the kernels are real by conjugation at opposite momenta. Lattice symmetries preserving the set of down sites permute the two up colors and are transitive on each type of edge (rotations about a down site and translations by the color lattice). Also $\operatorname{tr}(\eta V)=-1$ a.e. by inertia. Define

$$
e_4=-3n^2-2nm-6nd+m^2-2d^2.
$$

Here and below the same facts hold for either translated sign pattern. To see boundedness of the symbols, for a normalized eigenvector $u_j$ of $D$ of nonzero eigenvalue $\lambda_j$ form $v_j=\eta C^*u_j/\sqrt{|\lambda_j|}$. These satisfy $Av_j=\lambda_j\eta v_j$, $v_i^*\eta v_j=\operatorname{sign}(\lambda_j)\delta_{ij}$ and $U,V$ are the sums of $v_jv_j^*$ of the respective signs. For a Euclidean unit eigenvector $v$ of the pencil with $\lambda\to0$, the component along the constant color direction is $O(|\lambda|)$ in physical phases, by the hard equation. The compression of $\eta$ to the orthogonal plane is invertible (eigenvalues $1,-1/3$), so the soft equation implies $|\lambda|\le c|k|^2$. Hence $|v^*\eta v|=v^*Av/|\lambda|$ stays bounded away from zero. This proves uniform boundedness and also that the entire soft subspace tends to the plane $\sum z_i=0$. At the origin one can complete the hard direction $(1,1,-1)$ by the two soft vectors

$$
v_l=(1,-1,0)/\sqrt2,\qquad v_u=(-1,-1,2)/\sqrt2,\tag{5}
$$

for oscillator covariances on finite tori. This point has no effect on the integrals.

Useful identities are

$$
e_2=4n+2m+4d<0,\qquad m+d<0.\tag{6}
$$

Indeed $\operatorname{tr}|D|=\operatorname{tr}(A(U+V))$, giving the first equality by counting bonds. The trace norm of the difference of two positive matrices is strictly below the sum of their traces unless their ranges are orthogonal (use the sign contraction). The up and down columns of $C$ are not orthogonal for a.e. momentum. Finally $m\le n$ by positivity, so $m+d=e_2/4+m/2-n<0$.

## Why competing classical directions are excluded

For unit vectors $s_a$ on the three colors with $\sum s_a=\hat z$, put $G_{ab}=s_a\cdot s_b$, $J=\operatorname{diag}(i[s_a]_\times)$, and $T=(\sqrt A\otimes1_3)J(\sqrt A\otimes1_3)$. Then

$$
\overline{\operatorname{tr}|T|}/12\ \ge\ 3/2+e_2=:g,
$$

with equality only at one of the three up-up-down patterns. Here is a pointwise proof. For $A>0$ the six nonzero eigenvalues have characteristic polynomial $p(x)=x^6-a x^4+b x^3+c x^2+d' x-e$ (three positive, three negative). Let $H=A\circ G$ be the entrywise product. The identity $[s]_\times[t]_\times=ts^T-(s\cdot t)1$ gives

$$
2a=\operatorname{tr} T^2=2\sum |A_{ij}|^2G_{ij},\quad \operatorname{tr}T^4=2\operatorname{tr}(HA HA),\quad c=a^2/2-\operatorname{tr}T^4/4.
$$

For the fourth trace the two cyclic contractions are $G_{ij}G_{kl}$ and $G_{il}G_{jk}$. Also $e=(\det A)^3\det(A^{-1}\circ G)$: the product in modulus is the determinant of $A\otimes1$ compressed to the three tangent planes, by moving factors cyclically and using $|\det J_{\rm tangent}|=1$; the complementary minor formula gives the result.

The three off-diagonal Gram entries sum to $-1$, each at least $-1$. Thus $G$ is a convex combination of the three collinear Grams with weights $(1+G_{ij})/2$. The vertices have identical spectral data by cyclic symmetry. $a$ is constant; $c$ is concave, strictly so when $\gamma\ne0$, since $\operatorname{tr}(HA HA)=\|\sqrt A H\sqrt A\|_F^2$. $\log e$ is concave by the second derivative of log determinant. Thus $c,e$ are at least the vertex values. At a vertex the spectrum occurs in opposite pairs and $c>0$, $b=d'=0$. Consequently $|p(iy)|\ge y^6+ay^4+cy^2+e\ge|p_{\rm vertex}(iy)|$ for $y>0$, strictly for nonvertices at generic momenta. Integration of $\log(|p(iy)|/y^6)$ on $(0,\infty)$ gives $\pi\operatorname{tr}|T|/2$ by elementary integration for each eigenvalue. At a vertex $\operatorname{tr}|T|=2\operatorname{tr}|D|$. The specified sum fixes the collinear axis.

We record the fixed-box localization argument carefully. In an open square of side $R\in 3\mathbb N$ use only complete triangles in the positive squares of (2). For fixed $R$, any sequence of states of cost $O_R(S)$ admits in the limit a probability measure on triples $s$ as above, with limiting moments of the normalized spins, and

$$
\liminf_{S\to\infty}\frac{\langle K_{\rm squares}\rangle}{S}\ge \int\frac14\operatorname{tr}|(C_R\otimes1)J(s)(C_R^*\otimes1)|\,d\mu(s). \tag{7}
$$

Here take subsequences attaining the liminf, and $J$ repeats on sites. To prove this, successively measure each normalized Cartesian component $X=S_i^a/S$ with Kraus density $(2\pi\sigma^2)^{-1/4}e^{-(X-u)^2/(4\sigma^2)}$, $\sigma=S^{-1/4}$. The averaged Heisenberg channel is $e^{-\operatorname{ad}_X^2/(8\sigma^2)}$ by diagonalizing $X$. It changes any fixed normalized spin monomial by $O_R(S^{-2}\sigma^{-2})$ in norm by the double commutator and contraction. Thus the average energy cost is $o_R(S)$, and the average conditional variance in each component tends to zero: immediately after measuring that component the mean squared deviation from the readout is $\sigma^2$; later averaged channels change it by $o_R(1)$ by the same bound on the first two moments and bounded mean absolute readout. Hence conditional means reproduce all fixed moments asymptotically (telescope products using Cauchy-Schwarz). The Casimir and the triangle costs force unit lengths and exact sums in every limiting law. Adjacent triangles force equality of their opposite spins, and the triangle dual graph of the square is connected, giving the color triple. Finally for the list $Y$ of weighted triangle deviations in Cartesian components, $\langle YY^T\rangle$ and its transpose are positive, so $\frac12\sum\langle Y_j^2\rangle\ge\frac14\|\langle[Y_j,Y_k]\rangle_{jk}\|_1$. In each conditional state its right side divided by $S$ is precisely the integrand at the conditional means. This proves (7). The same argument applies with $Q-r$ and bounded linear fields on internal triangles: a cost $O_R(S)$ controls the original squares by completing the square, and the bounded shifts change the expectation by $O_R(\sqrt S+1)$.

Dividing the integrand in (7) by $R^2$ gives $\overline{\operatorname{tr}|T|}/12+o_R(1)$ uniformly in $s$: completing the torus changes rank by $O(R)$ at bounded norm, periodic traces converge by uniform continuity, and the two square-root factors can be moved by polar decomposition. Two consequences follow.

* For any fixed $\epsilon>0$, if every site in an open square is labeled either up or down with $\eta_i S_i^z/S\ge 1-\epsilon$ on the state, or intermediate with $|S_i^z|/S\le1-\epsilon/2$, and the labels do not constitute a single up-up-down coloring, then the internal $K_r(t')$ costs at least $(g+c_\epsilon)R^2 S$ for all sufficiently large fixed $R$ and then sufficiently large $S$ (take $0<\epsilon<1/4$). Indeed every limiting color triple is separated uniformly from all vertices or the constraints are impossible. Support constraints pass by moment convergence, and there are finitely many patterns for fixed $R$.
* In translation-averaged ground states with $\langle K(t)\rangle/N\le Sg+O(1)$, the mean fraction of sites with $|S_i^z|/S\le1-\epsilon/3$ tends to zero in the successive limits. Apply (7) to a translated fixed box; its expected internal cost is at most $R^2(Sg+o(S))$ by positivity of the squares, translation averaging and the global $O(\sqrt S)$ per-site bound on the linear term. The weight away from the vertices tends to zero as $R\to\infty$ by compactness and strict selection. Bound the indicator by a continuous cutoff. The argument works along arbitrary sequences $S,L\to\infty$ with the stated energy bound.

## Exact transverse identity and the trial states

On the torus, the transverse term in (2) equals

$$
F+\tfrac12\sum_i s_i S_i^z,\qquad F=S\big(\|P_+R\psi\|^2+\|P_-R^*\psi\|^2\big),\qquad s_i=(C^*(1-2P_-)C)_{ii}, \tag{8}
$$

in expectations (componentwise adjoint; the real-space projections are real). This just commutes the negative block using $[B_i,B_j^*]=\delta_{ij} S_i^z/S$. Define $N_i=S-\eta_i S_i^z$ and $\ell_i=-\eta_i s_i/2+t'\eta_i$. In the infinite-volume convention $s_{\rm up}=3+6(n+m+d)$, $s_{\rm down}=-3-12(n+d)$ by $AV\eta=-C^*P_- C$. The constant from (8) is $Sg$ per site. Set $\nu=(n,n,2n)$ and

$$
W(k)=\operatorname{diag}\ell_i+\text{symbol of }\ \tfrac12\sum_p w\, \eta(U_p+V_p)\eta\ \text{on the triangle sites}.
$$

At zero the diagonal is $(-3m-3d+t',-3m-3d+t',-6d-t')$, off-diagonals $3m,-3d,-3d$. Its form restricted to (5) is diagonal with entries $t'-6m-3d,-3d-t'$. In particular for $t'$ interior to $I$ it is strictly positive on the soft plane. Direct substitution also gives

$$
e_4=\tfrac13\sum_{i=A,B,C}\ell_i\nu_i+\tfrac12\sum_{i,j\in p}\eta_i\eta_j U_{ij}V_{ij}. \tag{9}
$$

For the upper bound use canonical modes $B^0=(a,b,c^*)$ on the colors having commutator $\eta$. Take the centered Gaussian vacuum with covariance $\langle B_i^0 B_j^{0*}\rangle=U_{ij}$ and $\langle B_i^{0*}B_j^0\rangle=V_{ij}$, other same-charge moments zero. Indeed the columns $v_j$ above, completed at zero as in (5), form a pseudo-unitary change of annihilators and creators at each momentum (using opposite momentum for the creator). In finite volume these transformed annihilators have a vacuum: writing them as $La+Ma^*$ on all oscillator sites, $LL^*-MM^*=1$, $LM^T=ML^T$, so $L^{-1}M$ is symmetric of norm less than one; the exponential of $-a^*L^{-1}Ma^*/2$ applied to the original vacuum is normalizable by the singular-value decomposition for a complex symmetric matrix (alternatively, in the finite-dimensional Bargmann Gaussian norm, the exponent of its squared modulus is bounded by $\|L^{-1}M\|\,|z|^2$, strictly below the Gaussian decay; monomial orthogonality gives the oscillator norm). Commuting annihilators to the right gives the pairing rule for its moments. Displace $B^0$ by a fixed vector $z$ in the soft plane repeated on cells (the ordinary oscillator translation). All fixed single-site number moments stay bounded uniformly in volume by (3). This displaced vacuum is killed by the positive and adjoint-negative combinations in (8) with $B^0$, because $Cz=0$ and $Cv_j$ lies in the eigenspace of $\lambda_j$.

Map each oscillator to a spin by retaining occupations $0,\ldots,2S$ and sending the discarded part incoherently to occupancy zero. In occupation coordinates $N_i$ is the number, and $B_i$ is $\sqrt{1-N_i/(2S)}\,a_i$ on up sites and its adjoint on down sites. For every polynomial of fixed degree on one or two sites one may use the truncated operators extended by zero instead, with error smaller than any fixed inverse power by the moment bounds and Cauchy-Schwarz. For (8) one should avoid summing this error over long distances: compare the **original local** transverse expression to that with the zero extensions, then apply (8) to the extensions, whose commutators are the spin commutators on the retained levels and zero elsewhere. In vector norm the extended $B,B^*$ differ from $B^0,B^{0*}$ by $O(1/S)$ per site by $1-\sqrt{1-x}\le x$ and the same tail bounds. Thus $F/N=O(1/S)$ by boundedness of $C$ and the projections.

The expectation of $N_i$ is $\nu_i+|z_i|^2$ up to vanishing errors after the torus limit. $Q_p=-\sum_{i\in p}\eta_i N_i$ has mean $-z^*\eta z$, and variance $\sum_{ij\in p}\eta_i\eta_j U_{ij}V_{ij}+ z^*\eta(U_p+V_p)\eta z$ by pairings. Consequently in (2) the trial energy per site is

$$
Sg+e_4+\tfrac13 z^*W(0)z+\tfrac12(z^*\eta z)^2+o(1)\quad (t'=t).
$$

Choose $z=0$ in $I$; below or above $I$ use $v_l$ or $v_u$ times $\sqrt{\operatorname{dist}(t,I)/3}$. This proves the upper bound in (1).

## Lower bound within a sign region

Fix $t'$ strictly inside $I$ and any fixed real $r$. The following estimate is for a subset $G$ of the torus on which a single color sign pattern is prescribed. Write $b_G$ for the number of sites within lattice distance three of a crossing edge, zero if $G$ is the whole torus. Use only complete triangles in $G$ for $K_{r,G}(t')$. For every $\delta>0$ there exist $\epsilon\in(0,1/4)$ and $C_\delta<\infty$ such that for every state supported on $N_i\le\epsilon S$ on $G$,

$$
\langle K_{r,G}(t')\rangle\ge |G|(Sg_L+e_4-\delta)-C_\delta S b_G.\tag{10}
$$

Here $g_L=\operatorname{tr}|D|/(2N)$ in real space tends to $g$; $S,L$ must be sufficiently large, independently of the shape of $G$. Constants below may depend on $t',r$. Purify mixed states and write $\Omega$ for the vector, $\|O\|_\Omega=\|O\Omega\|$.

To prove this, extend $R$ by zero on omitted triangles (write $R_G$). Identity (8) remains exact with $R_G$ and $s_i$ computed with the cut incidence. On all sites more than distance one from the complement the coefficients in (8) are unchanged because the column of $C$ is unchanged. Thus, up to errors $O(S b_G)+o_L(1)\sum_{G}\langle N_i\rangle$, the left side of (10) is

$$
|G|Sg_L+F+\sum_{i\in G}\ell_i\langle N_i\rangle+P/2,\qquad P=\sum_{p\subset G} w\|Q_p-r\|_\Omega^2 . \tag{11}
$$

Here the field term counts each bulk site exactly and any color imbalance in summing the constant is bounded by $O(b_G)$ by partitioning into three-site cells. The site coefficients converge by Riemann sums. No $o_L(S)$ bulk error is needed.

Choose an even smooth cutoff $\chi$, zero for $|x|\le\kappa$ and one for $|x|\ge2\kappa$, $0\le\chi\le1$. Define linear operators on the sites by

$$
a=\eta C^* P_+\chi(D)D^{\dagger} R_G,\quad b^*=\eta C^* P_-\chi(D)D^{\dagger} R_G,\qquad X=1_G B-a-b^*.\tag{12}
$$

These use the uncut $C^*$, and $1_G B$ is zero off $G$. Lowercase $a,b$ here denote spin combinations, not canonical oscillators. Then

$$
A_0:=\sum_i (\|a_i\|_\Omega^2+\|b_i\|_\Omega^2)\le C_\kappa F/S. \tag{13}
$$

We detail the error estimates so the small parameters are ordered. Write $M=|G|+\sum_G\langle N_i\rangle$, $D_0=1+\epsilon S$, $M'=M+C_\kappa D_0 b_G$ (increasing $C_\kappa$ as needed). Constants without subscripts are uniform for small $\kappa$. The following properties follow from (12):

1. For $Z=B1_G,a,b,X$ and their adjoints, $\sum_i\|Z_i\|_\Omega^2\le C M'$. In fact replacing $R_G$ in (12) by $C1_GB$ costs squared norm at most $C_\kappa D_0 b_G$ by the omitted crossing triangles. The resulting multipliers of $1_GB$ for $a,b^*$ are $U^\chi\eta,-V^\chi\eta$, where $U^\chi,V^\chi$ use (3) with one extra factor $\chi(D)$; their operator norms are bounded uniformly by the pencil bounds. For $B,B^*$ the single-site squares are bounded by $N_i+1$ in both orientations. On the subspace $N_i\le\epsilon S+4$ all the indicated linear combinations have operator norms (as maps from this subspace) at most $C_\kappa\sqrt{D_0}$. Indeed the real-space coefficient kernels in (12) have summable rows uniformly in $L$ for each fixed $\kappa$: the smooth spectral functions of the finite Bloch matrices are smooth (e.g. extend the scalar functions compactly and differentiate the Fourier integral of the matrix exponential); integrate by parts, then periodize. Each application changes occupancy by at most one.

2. On triangles farther than $R_\kappa$ from the complement, on that enlarged occupancy subspace,

$$
[a_i,a_j^*]=U_{ij}+O(\rho),\quad [b_i,b_j^*]=V_{ij}+O(\rho),\quad [X_i,X_j^*]=O(\rho),\tag{14}
$$

and all mixed commutators of different families $a,b,X$ and adjoints are $O(\rho)$. Here and below $\rho$ can be made arbitrarily small by taking $\kappa$ small, $R_\kappa$ sufficiently large, then $\epsilon$ sufficiently small, and finally $S,L$ large. To check this, replace the single-site commutator by $\eta_i$ with error $\epsilon+4/S$, and the cut coefficient rows by the uncut ones using their summable tails, paying $C_\kappa(\epsilon+4/S)+o_{R_\kappa;\kappa}(1)$. On the full lattice with numerical commutator, decompose into the $v_j$ columns. The $a,b^*$ modes carry respective signs and weights $\chi(\lambda_j)$, $X$ carries the remainder. Thus (14) holds with $\chi^2$ in the first two covariances, and the other nonzero errors involve $1-\chi$. All these differences in individual matrix entries are bounded by a constant times the fraction of modes with $|\lambda_j|<2\kappa$, tending to zero in successive limits by the pencil bounds and invertibility a.e. (the permanent nullspace of $C^*$ contributes nothing). The numerical entries converge by Riemann sums. Finally for $i\in p$ on those triangles, exactly

$$
[a_i,Q_p]= -\sum_{j\in p} U^\chi_{ij}\eta_j B_j,\qquad [b_i,Q_p]=-\sum_{j\in p} V^\chi_{ij}\eta_j B_j^*,\tag{15}
$$

because all incidence columns at the three sites are intact, $[B_j,Q_p]=-B_j$ there, and $b^*$ has the minus sign in its multiplier. The entries in (15) may be replaced by (4) with coefficient error $O(\rho)$.

In the remaining estimates sums on triangles may be restricted to this interior, losing at most $C_\kappa D_0 b_G$ for constant and quadratic terms, by property 1 and the number of excluded sites. For positive $P$ we simply discard excluded terms when taking a lower bound. In identities with a quadratic observable, the integrated error (sum of absolute errors over interior triangles or sites) denoted by $E$ is bounded by

$$
E\le C\rho M'+C_\kappa\sqrt{M' F/S}+C_\kappa D_0 b_G. \tag{16}
$$

First,

$$
\langle N_i\rangle=\nu_i+\|X_i\|_\Omega^2+\text{error of type (16)}.\tag{17}
$$

Indeed $B_i^* B_i=N_i+1_{\eta_i=-1}+O((\epsilon+1/S)N_i)$ on the support. Expand $B=X+a+b^*$, drop any annihilator $a,b$ on the far right or its adjoint on the far left by (13) and Cauchy-Schwarz, and commute in the remaining terms using (14). This gives $V_{ii}+\|X_i\|_\Omega^2$ for $\langle B_i^* B_i\rangle$ up to (16). The same reasoning works at pairs of triangle sites. In particular $M'\le C(|G|+\sum_i\|X_i\|_\Omega^2)+C_\kappa F/S+C_\kappa D_0 b_G$ for sufficiently small $\rho$ by absorbing the mixed term.

The key bound retains the fluctuation energy of $Q_p$ without expanding its square in boson powers. Set $Y_p=-\sum_{i\in p}\eta_i(a_i^*L_i+b_i^*J_i)$ with $L_i=b_i^*+X_i$, $J_i=X_i^*$. Define

$$
T_p=\sum_{ij\in p}\eta_i\eta_j\left[U_{ij}V_{ij}+(U_{ij}+V_{ij})\langle X_i^* X_j\rangle\right].
$$

We claim on interior triangles

$$
\begin{split}
\|Y_p\|_\Omega^2&=T_p+\mathrm{err}_p,\\
\langle Y_p^*(Q_p-r)\rangle&=T_p+\mathrm{err}'_p,\\
\sum_p(|\mathrm{err}_p|+|\mathrm{err}'_p|)&\le E+C_\kappa D_0 F/S+C_\kappa\sqrt{D_0 (P+|G|)F/S}.\tag{18}
\end{split}
$$

For the first line commute the leading annihilator through the adjacent creator. Commutators by (14) give $U_{ij}\langle L_i^*L_j\rangle+V_{ij}\langle J_i^*J_j\rangle$ with the sign factors, up to $C\rho M'$. The other terms are inner products of vectors $d_i Z_j\Omega$, $d=a,b$, $Z=L,J$. For $(d,Z)=(a,L),(b,J),(a,J)$ their squared norms sum to at most $C_\kappa D_0 A_0+C\rho^2|G|$ by commuting $d$ to the right, since $[d_i,Z_j]=O(\rho)$ for each such pair. In the sole exception $(d,Z)=(b,L)$, commuting instead adds $V_{ij}\Omega$ of bounded norm. A factor $b_i L_j$ is always paired with $a_j J_i$, so these extra vectors cost at most $C\rho |G|+C_\kappa\sqrt{|G| D_0 F/S}$ by Cauchy-Schwarz. Expanding $L,J$ and using (14),(13) gives the first line with that error. For the second line use (15). The commutator terms involve $U_{ij}\langle L_i^*B_j\rangle+V_{ij}\langle J_i^*B_j^*\rangle$ with the same sign factors, giving $T_p$ up to (16) by (14),(13). The remaining terms pair $(Q_p-r)Z_i\Omega$ with $d_i\Omega$. Commute the former to $Z_i(Q_p-r)\Omega+[Q_p,Z_i]\Omega$; the commutator is a bounded linear combination of the three $B_j,B_j^*$ by (15) and the definition of $X$. Property 1 and (13) give the last two bounds needed. This proves (18).

Now use $\|(Q_p-r)\Omega\|^2\ge 2\operatorname{Re}\langle Y_p^*(Q_p-r)\rangle-\|Y_p\|_\Omega^2$ on a fraction $1-\tau$ of $P$, keeping $\tau P$ untouched. For any $\xi>0$ the total errors, including $\tau\sum w|T_p|$ and those from (17), can be bounded by

$$
\xi M'+F/2+\tau P/2+C_{\xi} D_0 b_G.\tag{19}
$$

Indeed $\sum|T_p|\le C M'$; take $\tau$ and $\rho$ small compared with $\xi$, then choose $\epsilon$ small enough and $S$ large enough so $C_\kappa D_0/S$ and $C_\kappa/S$ are small compared with $\xi,\tau$, and use Young's inequality on the mixed errors including the extra square root in (18). All constants depending on fixed cutoffs can be absorbed into $C_{\xi}$. This order of choices does not use $R$ from the sign labeling.

Substitution into (11) gives the constant (9) and the quadratic form $W$ in $X\Omega$ up to the errors (19). To see its lower bound let $X^{\rm full}$ denote (12) with $C1_GB$ in place of $R_G$. Then $X^{\rm full}\Omega$ at each momentum is in the span of the pencil columns with $|\lambda|<2\kappa$ (and the soft plane at zero). Thus for sufficiently small $\kappa$, the continuous form $W(k)$ is bounded below by a fixed positive multiple of the identity on this span, by (5) and strict positivity of the two entries there. Replacing $X$ by $X^{\rm full}$ costs squared vector norm $C_\kappa D_0 b_G$; values of $X$ outside $G$ also have squared norm sum at most $C_\kappa D_0 b_G$ by the summable kernel tails (sum squared row tails by distance from the boundary, using arbitrarily high powers of decay, and at most $C(j+1)^2 b_G$ sites at distance $j$). Thus the interior form is at least $c\sum_i\|X_i\|_\Omega^2-C_\kappa D_0 b_G$ by boundedness of $W$ and Young's inequality. Taking $\xi$ sufficiently small using the bound after (17) proves (10).

## Assembling the lower bound

It suffices to take $L$ through multiples of $6R$ for fixed $R$, by existence of the thermodynamic limit. Localize the ground state in the commuting $S_i^z/S$ by a smooth partition of unity in squares on each site with the three supports specified after (7), and the sign cutoffs identically one when $\eta_i S_i^z/S\ge 1-\epsilon/2$. The sum over outcomes of the changes in the energy expectation is $o(N)$ in successive limits: for a hopping matrix element the multiplier is a product of two inner products of unit vectors of cutoff values separated by $1/S$. Its deviation from one is $O_\epsilon(S^{-2})$ and vanishes unless an endpoint has $|S_i^z|/S\le1-\epsilon/3$ for large $S$. The hopping amplitudes are $O(S^2)$ and each bond gives only two hops per basis state. Use $2|u v|\le |u|^2+|v|^2$ and the second consequence of (7). Diagonal terms are unchanged.

For each outcome tile by $R\times R$ squares. A square with a consistent up-up-down sign pattern is good, and $G$ for each of the three patterns is the union of all its good squares. All other squares are bad. Apply (10) to these three unions and the first consequence of (7) to each bad square. Remaining triangles have individual cost at least a fixed negative constant by completing the square. There are at most $C R$ such triangles and at most $C R$ boundary sites per bad square or per side between distinct good patterns. Each side between distinct good patterns has a crossing triangle with a wrong sign sum: take two triangles on either side of any shared diagonal in the strip, or note that if all crossing triangles had correct sign sum then propagation through the connected triangulated rectangle would force both colorings to agree. On such a triangle $|Q_p|\ge(2-3\epsilon)S$, so its cost is at least $c S^2$ for large $S$. These triangles can be chosen within the corresponding pair of squares, hence are distinct. Therefore $C_\delta S R$ boundary losses per bad square are paid for by its $c_\epsilon S R^2$ surplus on choosing $R$ sufficiently large after $\epsilon$, and those per mismatch by its $c S^2$ surplus on choosing $S$ large after $R$. This gives $\liminf_{S\to\infty}\lim_{L\to\infty}(\langle K_r(t')\rangle/N-Sg)\ge e_4-\delta$ for ground states of $K(t)$ with $t=t'+3r$.

Finally let $\delta\downarrow0$ and approximate the point of $I$ closest to $t$ by interior points $t'$. The square-completion constant $-r^2/2=-(t-t')^2/18$ gives (1).

**Remaining obstruction.** Even a concave analytic smoothing on a scale tending to zero is compatible with (1). For example one can convolve the limiting correction with centered Gaussians of vanishing variance; the resulting functions are strictly concave everywhere. The omitted terms in the localization and high-mode estimates are bulk errors, not bounded by a constant times the density of excess charge. No assertion at any finite spin follows about exact incompressibility.

## Optional numerical enclosure of the limiting coefficients

The companion `verify.py` uses exact algebra (SymPy) and real ball arithmetic (python-flint). It is not needed for strict positivity of the limiting width. Its strict enclosures for the endpoints of $I$ are $(-0.2506546,-0.2506534)$ and $(0.6445903,0.6445905)$; for $e_2,e_4$ they are $(-0.3147142,-0.3147141)$ and $(-0.0003963,-0.0003961)$. Here are the details of the reduction. Use $(u,v)=2\pi(x,y)$, $x,y\in[0,1]$, and set

$$
p=\sin^2(\pi x),\quad q=\sin^2(\pi y),\quad r=\sin^2(\pi(x-y)),\quad a=4(p+q+r),\quad b=16pqr/a^2.
$$

For almost all momenta $0<a=9-|\gamma|^2\le9$, $0\le b\le a/108$ by AM-GM. Expanding $\det(w+\eta A)$ gives $w^3+3w^2-aw-a^2(1/4+b)$. Its positive root $w$ is the magnitude of the negative eigenvalue. Write $z=w/a$; then $P(z)=az^3+3z^2-z-1/4-b=0$. The root lies between $1/4$ and $1/2$ by substitution and $P'(z)\ge1/2$ there. The projector onto this negative eigenspace for $\eta A$ is $-V\eta$; by the other two roots it also equals

$$
\frac{(\eta A)^2-(3+w)\eta A+(w^2+3w-a)1}{3w^2+6w-a}.
$$

Thus $N_k=(V_{CC}-1)/2=(1-wz)/P'(z)$ lies in $[0,2]$ by positivity of $V$ and $\operatorname{tr}\eta V=-1$. The down-site entry of $AV=-w\eta V$ and (6) now give

$$
e_2=\bar w/3-1,\qquad n=\overline{N_k},\qquad d=e_2/2+\overline{wN_k}/3-n,\qquad m=-e_2/2-2\overline{wN_k}/3.
$$

The script integrates $w,N_k,wN_k$ on dyadic squares by four-node Gauss quadrature in each coordinate; integrands are symmetric under interchange and simultaneous reversal of coordinates. On a square of side $h$, the error in the **mean** is bounded by $h^8/44100$ times the sum of suprema of absolute eighth Taylor coefficients in each coordinate. Indeed the stated Gauss nodes and normalized weights integrate powers through seven by substitution, so use the Hermite interpolant matching value and derivative at the nodes. Its pointwise error is bounded by the supremum of the eighth Taylor coefficient times the squared monic node polynomial, by Rolle's theorem. The latter polynomial square has mean $h^8/(9\binom84^2)$ by integration. Tensorize by positivity of the weights. Root enclosures are obtained by the mean value theorem from the residual at a candidate and an enclosure of $P'$ on the hull of that candidate and the previous root interval. At order $j=1,\ldots,8$ of a coordinate power series for $z$, inserting an unknown coefficient changes the $j$th coefficient of $P$ by precisely $P'(z)$ times that unknown; this gives the interval recursion in the script. Boxes too near the origin or too poorly resolved at the maximum depth use the trivial bounds $|w|\le5, |N_k|\le2, |wN_k|\le10$.
