# A gapped spin system with infinitely many types in the vacuum representation

**Result (PC-90815, Task).** The asserted finiteness is false. There is a translation-invariant, range-five Hamiltonian on qubits on the square lattice and a translation-invariant pure ground state with gap at least $1/2$ for which there are continuum many distinct types in the question. The states exhibiting this are **all in one representation**. This does not disprove the separate countability statement about representations or address cone sectors.

The distinction is between agreement to all orders for **each fixed support size**, and agreement to all orders uniformly over **all** observables in the exterior. Conjugation by an almost local unitary gives the latter, but the definition of $E(\omega)$ asks only for the former. We construct a tail of weak rotations on just one row. At each stage we make more fixed tests insensitive to it. There is one exceptional test, energy: its uniform linear response is zero. Its first spatial derivative response is independent of the uniform tests and lets us cancel even the nonlinear energy changes. The model is chosen to prove those response ranks, not to have topological order.

## 1. The chain and the response ranks needed

Write $X,Y,Z$ for Pauli matrices and $\tau_x$ for translation on a chain indexed by $\mathbb Z$. Even means invariant under the automorphism acting on each spin by conjugation by $Z$. Products displayed in a word use consecutive sites starting at 0. Put

$$
a=2^{-30},\qquad V=YXYXYX,\qquad
h_\lambda=-Z/2+(a/2)YY+\lambda V,\qquad H_\lambda=\sum_x\tau_x h_\lambda.
$$

An identity summand per site may freely be added. We will choose a real $0<\lambda<2^{-30}$. Use a translation-invariant even state $\nu_\lambda$ constructed in Section 2. For even Hermitian local tests $A$ and inputs $F$ write

$$
L_A(F)=i\sum_y\nu_\lambda([\tau_y F,A]),\qquad
M_A(F)=i\sum_y y\,\nu_\lambda([\tau_y F,A]).
$$

These sums are finite. List as $O_1,O_2,\ldots$ all nonidentity even Pauli words with leftmost nonidentity at 0, omitting the word $Z$ alone, with no repetitions. Thus $h_\lambda,O_1,O_2,\ldots$ form a basis of the even local densities modulo scalars and translation differences (take complex coefficients when necessary). Stationarity gives $L_{h_\lambda}=0$.

We prove that for a common choice of $\lambda$, for every $n$ the real functionals on the even Hermitian local inputs

$$
L_{O_1},\ldots,L_{O_n},M_{h_\lambda} \tag{1}
$$

are linearly independent. This is a finite-list rank statement, with no estimates uniform in $n$. Sections 3–5 prove it. Section 6 uses just this rank property and stationarity to produce the tail.

## 2. An analytic family with a uniform gap

We give details to avoid needing a gap stability or perturbation theorem. Use periodic rings of length $l>12$, and add $1/2$ per site, writing the Hamiltonian as $N+\sum_i U_i$, where $N$ counts down spins, $U_i=\tau_i((a/2)YY+\lambda V)$, and $I_i=[i,i+5]$ on the ring. In the down-spin subset basis $|S\rangle$ use the matrix norm of maximum absolute column sum. Then $\|U_i\|_1\le\eta=a/2+|\lambda|$. Temporarily allow complex $|\lambda|<2^{-30}$.

Let $C_S$ create down spins on the sites in $S$ (it kills a basis vector already down at any of these sites), $C_\varnothing=1$. These commute. Set $K=\sum_{S\ne\varnothing}s_S C_S$ with translation-invariant coefficients, in the norm $\|s\|=\max_j\sum_{S\ni j}|s_S|$. Define

$$
W_i=e^{-K}U_i e^K,\qquad W_i|\varnothing\rangle=\sum_S w_{i,S}|S\rangle.
$$

Only sets meeting $I_i$ are needed in the conjugation, so on $\|s\|\le 1$ we have $\|W_i\|_1\le\eta e^{12}$ and Lipschitz constant $12\eta e^{12}$ in $s$, by expanding the commutator exponential. Solve

$$
s_S=-|S|^{-1}\sum_i w_{i,S}\qquad(S\ne\varnothing).
$$

Indeed the right side is translation invariant; its norm is computed by averaging the site sum over $j$, cancelling $|S|^{-1}$. Thus its norm is at most $l^{-1}\sum_i\|W_i\|_1$, and likewise for differences. It is a contraction of the unit ball since $\rho=12\eta e^{12}<1/2$. Iteration from zero gives analytic coefficients, by uniform convergence.

Since $[N,C_S]=|S|C_S$, the transformed Hamiltonian is

$$
e^{-K}(N+\sum_i U_i)e^K=E+N+R,\quad E=\sum_i w_{i,\varnothing},\quad
R=\sum_i\left(W_i-\sum_S w_{i,S}C_S\right).
$$

Each parenthesis kills $|\varnothing\rangle$ and commutes with $C_T$ when $T$ misses $I_i$. Its norm is at most $2\eta e^{12}$. Consequently $\|R|T\rangle\|_1\le \rho |T|$. In the block on nonempty sets every eigenvalue $z$ of $N+R$ satisfies $\big|z-|T|\big|\le\rho|T|$ for some nonempty $T$ (apply the transposed eigenvector equation at a component of largest modulus). Hence zero is simple and the other eigenvalues have real part $\ge 1-\rho$. For real parameters this gives a simple ground state and gap $>1/2$. Its state is even and translation invariant by uniqueness.

For analytic local expectations, the left zero vector $u$ of $N+R$, normalized by $u_\varnothing=1$, is obtained by the contraction $u_T=-\sum_S u_S R_{ST}/|T|$ on the other entries. Its sup norm is at most 1 by iteration. For any fixed local matrix $B$, the analytic value

$$
u\, e^{-K} B e^K |\varnothing\rangle
$$

is the ground expectation for real parameters: $e^K|\varnothing\rangle$ and $u e^{-K}$ are right and left eigenvectors of the original matrix with pairing 1, so their outer product is the simple ground projection. The displayed value is bounded independently of $l$ by $e^{2|\operatorname{supp}B|}\|B\|_1$. Pass to one subsequence $l\to\infty$ so these values converge analytically on the disk for all local Pauli words: extract converging Taylor coefficients diagonally and use the Cauchy estimates on smaller disks. For real $\lambda$ they define a state $\nu_\lambda$ by consistency, positivity and norm continuity. Stationarity and the gap inequality with $\Delta=1/2$ pass to local tests directly from the rings. At zero perturbation we can also vary $a$ down to zero with the same gap bound.

## 3. Uniform symmetries of the free state

We regard a uniform sum $A=\sum_x\tau_x b$ as a formal interaction, modulo scalars and differences of translates of densities. Equivalently, collect coefficients of each nonidentity translation orbit. Its commutator on local tests is a finite sum. A uniform symmetry here means just

$$
\nu_0(i[A,F])=0\quad\text{for every even local }F. \tag{2}
$$

We work with even densities. In commutator tests, vanishing on even Hermitian inputs implies vanishing on arbitrary even inputs by complex linearity. We show that (2) forces $A$ to be quadratic in Majorana variables, commuting with the free Hamiltonian.

### 3.1. Notation for the Clifford algebra

On a finite interval take $\gamma_{x,1}=(\prod_{j<x}Z_j)X_x$, $\gamma_{x,2}=(\prod_{j<x}Z_j)Y_x$, with the product from the left end. They obey $\{\gamma_i,\gamma_j\}=2\delta_{ij}$, where a label includes the component. Even products are independent of the left end. The ordered products of distinct labels are a basis: by the relations they span since $Z_x=-i\gamma_{x,1}\gamma_{x,2}$ and then $X_x,Y_x$ can be recovered, and their count is the dimension. Even products give exactly the even algebra. Thus the even local correspondence and its inverse preserve translations on the line.

Represent degree $m$ in a density by

$$
\frac1{m!}\sum_{i_1,\ldots,i_m} T_{i_1\ldots i_m}\gamma_{i_1}\cdots\gamma_{i_m},
$$

with a finite antisymmetric tensor. Its symbol $T(z_1,\ldots,z_m)$ retains the component indices and replaces site indices $x_j$ by factors $z_j^{x_j}$. For a uniform sum restrict to $\prod_j z_j=1$. This loses exactly translation differences: monomial exponents coincide after restriction precisely when they differ by a common shift. Vanishing on the unit torus there implies the Laurent polynomial is zero by Fourier coefficients.

For $\gamma(f)=\sum_{x,b} f_{x,b}\gamma_{x,b}$ use $f(z)=\sum_x f_x z^x$. Commutation with a uniform quadratic $A$ acts on these columns by the matrix $D_A(z)=2T(z,z^{-1})$, since $[\gamma_i\gamma_j,\gamma_k]=2(\delta_{jk}\gamma_i-\delta_{ik}\gamma_j)$. In particular $D_A(z^{-1})^t=-D_A(z)$. On degree $m$ this commutator acts by $\sum_j D_A(z_j)^{(j)}$ on the symbol, superscripts indicating tensor slots: apply the derivation to the antisymmetrized product. It preserves degree. The identities apply also to commutators of formal sums: each density only meets finitely many translates of the other, and the relative shifts may be collected before or after taking the symbol.

Since $-Z=i\gamma_{0,1}\gamma_{0,2}$ and $YY=i\gamma_{0,1}\gamma_{1,2}$, the matrix for $H_0$ is

$$
D(z)=\begin{pmatrix}0&i(1+a z^{-1})\\-i(1+a z)&0\end{pmatrix},\qquad
D(z)^2=q(z)I,\quad q(z)=(1+a z)(1+a z^{-1}).
$$

On the unit circle write $e(z)=\sqrt{q(z)}>0$ and $P_\pm(z)=(I\pm D(z)/e(z))/2$. These are orthogonal spectral projections and $P_\pm(z^{-1})^t=P_\mp(z)$.

### 3.2. Vacuum contractions and the top degree

For clarity we justify the free contractions. On a ring the ground at $\lambda=0$ has parity $\prod Z_j=1$ by the simple gap and continuation from $a=0$. The quadratic Majorana Hamiltonian with **antiperiodic** end condition agrees with the spin Hamiltonian on this parity subspace: for sites $1,\ldots,l$ the boundary product $-i\gamma_{l,1}\gamma_{1,2}$ equals $(\prod Z_j)Y_lY_1$. Its one-particle matrix is $D$ on $z^l=-1$. In the full Clifford space choose an orthonormal basis of the positive spectral subspace in site coordinates, with the negative basis its complex conjugate since the matrix in those coordinates is imaginary. The corresponding $\gamma(f)/\sqrt 2$ are creations, their adjoints annihilations: they satisfy the canonical anticommutators by orthogonality, and using eigenvectors their commutators with the Hamiltonian are respectively positive and negative energies times themselves. The commuting number projections (creation times annihilation) have all joint eigenspaces of equal dimension by flipping each occupation with creation plus annihilation. There are $l$ modes on dimension $2^l$, so the vacuum is simple and is the ground since removing any occupied mode lowers energy. Its parity stays even on varying $a$ from zero, as $e\ge 1-a$. Thus it gives the ring ground state in question.

The vacuum expectation of a product is computed by splitting the first factor into creation and annihilation, dropping creation against the vacuum bra and anticommuting annihilation to the right, where it kills the vacuum ket. On passing to the limit for fixed labels, the projection kernels converge by Riemann sums to the Fourier multipliers $P_\pm$ above. This proves the same contraction rule on the line for even products. It also applies to absolutely summable columns by expansion; the projections of finite columns have rapidly decreasing coefficients by smoothness on the circle and integration by parts.

Suppose $m\ge2$ is the highest nonzero even degree in $A$ modulo translations. Discard any higher degrees with zero uniform symbol, which change no uniform commutator. In (2) test with the product of $m$ annihilators $\gamma(P_-g_j)$ for arbitrary finite columns $g_j$. Such tests follow by truncating the projected columns. Indeed a degree-$m$ word in the test meets only a bounded number of translates of the density in **Majorana labels**, uniformly in the positions: disjoint even monomials commute. This gives absolute convergence and continuity in the column $\ell^1$ norms. The term with the annihilators on the right vanishes. With them on the left, each must contract into the density, so only its degree $m$ contributes. The contractions are $2(P_-g_j)_{x,b}$ against $\gamma_{x,b}$; antisymmetry makes the permutations equal after their signs, leaving a nonzero constant times the tensor pairing. Thus

$$
\bigotimes_{j=1}^m P_+(z_j)\ T(z_1,\ldots,z_m)=0\qquad (|z_j|=1,\ \prod z_j=1). \tag{3}
$$

In detail, the shifted contractions sum products $\sum_x\prod_j(P_-g_j)_{x+x_j,b_j}$. Fourier inversion pairs $T$ on the product-one torus with the columns $(P_-g_j)(z_j^{-1})$ by ordinary transpose. This identity follows also by integrating the absolutely convergent Fourier series there, selecting equal shifts. Moving the projections across uses $P_-(z^{-1})^t=P_+(z)$. Arbitrary monomial choices of the $g_j$ give all Fourier coefficients, hence (3) by continuity. Testing with creations gives the same equation with all signs minus.

For $m\ge4$, the square roots $e(z_j)$ can be continued with **independent sign changes** on this torus complexified. Here are details. Use $z_1,\ldots,z_{m-1}$ as independent nonzero complex coordinates and $z_m=(\prod_{j<m}z_j)^{-1}$. Away from $z_j=-a,-1/a$ all roots are locally holomorphic. For each $j$ a point with $z_j=-a$ and all others avoiding both forbidden values exists by choosing the other free coordinates generically subject to the product. A small transverse loop around this point changes only root $j$, since the zero is simple. Reach its base from a unit point avoiding the forbidden sets: in independent coordinates the excluded sets, including zero coordinates, are zeros of finitely many polynomials, so a complex line joining two allowed points has just finitely many forbidden parameters, which can be avoided. Return along the reverse path. Equation (3) is a holomorphic identity near unit points by the one-variable identity theorem in each variable; continue it around these loops. It follows for every sign tuple, so summing over them gives $T=0$, a contradiction.

Therefore only degree two can remain. In that case (3) and its opposite give $P_+D_A P_-=P_-D_A P_+=0$, i.e. $[D,D_A]=0$. Thus $[H_0,A]=0$ modulo scalars and shifts, by injectivity of the quadratic symbol. This proves the claim about (2).

## 4. The six-site interaction removes the other uniform symmetries to first order

Let $A,B$ be uniform even Hermitian local-density sums. Suppose

$$
\nu_\lambda(i[A+\lambda B,F])=O(\lambda^2) \tag{4}
$$

for each even local $F$. We will show $A$ is a scalar multiple of $H_0$ modulo scalars and shifts. We allow also an extra term $\lambda c\sum_x x\tau_x h_0$ inside the commutator in (4) for a real constant $c$.

At order zero Section 3 gives $A$ quadratic with $[D,D_A]=0$. Commute the putative symmetry $S$ with $H_\lambda$. Jacobi and stationarity give

$$
\nu_\lambda([[H_\lambda,S],F])=-\nu_\lambda([S,[H_\lambda,F]])=O(\lambda^2),
$$

since $[H_\lambda,F]$ is a fixed finite list of even tests with polynomial coefficients. All Jacobi identities here hold term by term: the terms in a nested bracket on a fixed test must form a connected cluster meeting that test, so only finitely many indices contribute, even with weights. For the optional weighted term retain order one only. The order-zero commutator vanishes as a derivation. The order-one coefficient is the uniform sum

$$
i\left([H_0,B]-[A,\textstyle\sum_x\tau_x V]+c[H_0,\textstyle\sum_x x\tau_x h_0]\right).
$$

The last bracket is uniform by antisymmetrizing the two translates, replacing the weight $y$ in $[h_x,h_y]$ by $(y-x)/2$, and is quadratic. This coefficient satisfies (2), so its degree six vanishes. Writing $T_B,T_V$ for the degree-six symbols gives

$$
\left(\sum_{j=1}^6 D(z_j)^{(j)}\right) T_B
=\left(\sum_{j=1}^6 D_A(z_j)^{(j)}\right) T_V,\qquad \prod_j z_j=1. \tag{5}
$$

Since $V=-i\gamma_{0,1}\gamma_{1,1}\cdots\gamma_{5,1}$, its symbol is $-i$ times the Vandermonde determinant in the six $z_j$ times the tensor of six first coordinate vectors. Hence its projection to any sign tuple is nonzero at distinct unit $z_j$: neither eigenline is orthogonal to the first coordinate.

A matrix commuting with $D$ has the form $D_A=u(z)I+v(z)D(z)$ with rational $u,v$ regular on the unit circle (use the trace and the nonzero upper off-diagonal entry of $D$). Transpose at $z^{-1}$ shows $u(z^{-1})=-u(z)$ and $v(z^{-1})=v(z)$. Set $z=\exp(ik)$, $E(k)=e(z)$, $f_\pm(k)=u(z)\pm v(z)E(k)$. Projecting (5) shows, for distinct phases and $\sum k_j=0$ modulo $2\pi$,

$$
\sum_j \sigma_j E(k_j)=0\quad\Longrightarrow\quad \sum_j f_{\sigma_j}(k_j)=0,\qquad \sigma_j\in\{+1,-1\}. \tag{6}
$$

Use triples $k_1,k_2,k_3$ with sign plus and their negatives with sign minus. Take the six phases distinct and $E'(k_1)\ne E'(k_2)$. The momentum and signed energy constraints are independent at these points, so their local common level set has tangent space the common kernel of the two differentials (solve for the first two angles). By (6) the differential of the last sum is in the span of those two differentials there. In particular for $j=1,2,3$,

$$
f_+'(k_j)=b+d E'(k_j).
$$

Fix the first two angles, possible as $E$ is nonconstant and periodic. They determine $b,d$, while the third may vary except for finitely many angles. By continuity the identity holds everywhere. Periodicity gives $b=0$, so $u+ve=c_0+d e$ on the circle. The function $e$ is not rational since $q$ has a simple zero at $-a$. Consequently $v=d$, $u=c_0$, and the inversion property gives $c_0=0$. We have proved $D_A=dD$, hence $A=d H_0$ as claimed.

## 5. Independence including the first moment

Put $J_\lambda=\sum_x x\tau_x h_\lambda$. This is used only in commutators on finite supports. Translation invariance gives $L_A(F)=-\nu_\lambda(i[\sum_x\tau_x A,F])$ and $M_{h_\lambda}(F)=\nu_\lambda(i[J_\lambda,F])$.

Suppose an analytic linear combination $A(\lambda)+c(\lambda)J_\lambda$, with $A$ a uniform sum in the first $n$ words, annihilates expectations of commutators on all even tests to order $O(\lambda^2)$. Its bracket

$$
C(\lambda)=i[H_\lambda,A(\lambda)+c(\lambda)J_\lambda]
$$

is a uniform finite-range sum analytic in $\lambda$, by the same antisymmetrization as above. By Jacobi it satisfies (4) to first order. Section 4 forces $C(0)$ proportional to $H_0$.

This implies $c(0)=0$. Indeed the quadratic part from $[H_0,A(0)]$ has a traceless matrix $[D,D_{A(0)_2}]$; other degrees cannot contribute. Commutation with $J_0$ acts on the one-Majorana columns by $D(z)T+G(z)$, with $T=z\,d/dz$ and $G$ a Laurent matrix. To see this, on an input at site $r$ each contributing translate carries weight $r$ plus a fixed offset, giving $DT$ and a translation-invariant remainder. By Jacobi the matrix from $[H_0,J_0]$ is

$$
[D,DT+G]=-D(TD)+[D,G],\qquad
\operatorname{tr}(-D(TD))=-Tq\not\equiv 0,
$$

where $TD$ inside parentheses differentiates only the coefficients. This computation is on finite columns and uses the local Clifford derivations, so no infinite operator domain is needed. Since $D$ itself is traceless, the weighted coefficient must vanish. Section 4 now applies to the original combination with the optional $\lambda c'(0)J_0$ term. It gives $A(0)$ proportional to $H_0$, so $A(0)=0$ since the word $Z$ is omitted.

Finally the matrix of (1) on all even Hermitian Pauli inputs has real analytic entries by Section 2. If every full-column minor (functionals as columns) vanished identically, take over the field of fractions of real analytic germs at zero a maximal independent set of rows. There would be a nonzero common kernel vector over that field, since the column count is finite. Clear denominators and divide out the common power of $\lambda$ so the vector is analytic with nonzero constant term. It would give exactly a combination just ruled out, already to first order. Thus for each $n$ at least one full minor is not identically zero. Its real zeros are discrete inside the interval. Choose one $\lambda$ in $(0,2^{-30})$ avoiding the countable union of these zero sets. This fixes the Hamiltonian and state for the rest of the proof. Write $h=h_\lambda$ and $\nu=\nu_\lambda$.

## 6. Construction of the tail

We give the estimates in detail because the lack of a common radius bound in the question is essential. For each real $t$ we will produce an even Hermitian norm-convergent sum

$$
G_t=\sum_{x\in\mathbb Z}\tau_x U_t(x),\qquad
\mu_t(B)=\nu(e^{iG_t}B e^{-iG_t}).
$$

For every fixed local $A$, $\mu_t(\tau_x A)-\nu(\tau_x A)$ will be rapidly decreasing in $|x|$. However at a common sequence $x_n\to\infty$ there will be norm-one tests $O_{n+1}$ of radius $x_n^{o(1)}$ with

$$
\mu_t(\tau_{x_n}O_{n+1})-\nu(\tau_{x_n}O_{n+1})
=t x_n^{-3}+O_t(x_n^{-4+o(1)}). \tag{7}
$$

Here and below $O(s^{-p+o(1)})$ means a bound $C_\epsilon s^{-p+\epsilon}$ for every $\epsilon>0$, not requiring uniformity as $\epsilon\downarrow0$.

### 6.1. Smooth inputs and finite responses

Use smooth functions $U(s)$ of a real variable, valued in even Hermitian local operators, zero for $s\le 1$ and in a common finite matrix algebra on every compact interval. Say $U$ has order $p$ if its support radius at large $s$ is $O(s^{o(1)})$ and

$$
\|U^{(j)}(s)\|=O(s^{-p-j+o(1)})\qquad(j\ge0).
$$

The radius bound applies also to derivatives, by taking a neighborhood of $s$. For scalar functions only the derivative estimates at infinity will matter. Profiles initially specified on a tail can always be cut off smoothly near the left end.

For a test $A$ define $D_m(A,U;s)$, $m\ge1$, as

$$
\frac{i^m}{m!}\sum_{y_1,\ldots,y_m\in\mathbb Z}
\nu\left([\tau_{y_1}U(s+y_1),[\ldots,[\tau_{y_m}U(s+y_m),A]\ldots]]\right),
$$

and $D_{\le m}=\sum_{r=1}^m D_r$. These are real for Hermitian tests. At integer $s=x$, translating the commutator expansion for $\tau_x A$ back by $-x$ replaces the generator by $\sum_y\tau_y U(x+y)$, which explains the offsets. Real $s$ is used only for estimates and integration. We record three estimates.

* For fixed $m$ and inputs of orders $p_1,\ldots,p_m$ in the respective slots the order of this multilinear expression is at least $\sum p_i$. Inner to outer, each offset must be no farther from the current support than its input radius. When the current radius is $s^{o(1)}$, $|y|>s/2$ is impossible for large $s$: the input radius is bounded by $C(1+|s+y|)^{1/2}$ and $U$ is zero to the left. Then $|y|\le s^{o(1)}$ since $s+y$ is comparable to $s$. This repeats for the fixed number of brackets, bounding the term count by $s^{o(1)}$. The sums are locally finite also on compact $s$-intervals by the same sublinear growth. Differentiate by the product rule and use $\|[B,C]\|\le 2\|B\|\|C\|$. These bounds at derivative zero hold also for moving norm-one tests of radius $s^{o(1)}$, with no differentiation of the test.
* At order one in the input, Taylor expansion gives for $W$ of order $k$

$$
D_1(A,W;s)=L_A(W(s))+M_A(W'(s))+\text{a function of order }k+2. \tag{8}
$$

Indeed use the integral remainder with $y^2 W''(s+\theta y)$; the same offset and counting bounds hold uniformly for $0\le\theta\le1$, since the radius is bounded using $s+|y|$. The differentiated versions follow identically. Keeping just $L_A$ costs order $k+1$.
* For $U$ of order 3 the norm sum defining $G$ converges. At integer $s=x\to+\infty$, $D_{\le m}$ equals the change in expectation up to $O(x^{-3(m+1)+o(1)})$. In fact Taylor's integral remainder for the unitary conjugation is bounded by $\|\operatorname{ad}_G^{m+1}(\tau_x A)\|/(m+1)!$, and the first estimate bounded the sum of norms as well. At large negative $x$ a fixed test commutes with $G$ since the union of input supports after translation is bounded on the left.

### 6.2. A slowly growing list of controls

By (1), for each $n\ge1$ choose local inputs $P_n,Q_n,R_{nj}$ ($1\le j\le n$) with

$$
\begin{array}{c|ccc}
 & P_n & Q_n & R_{nj}\\ \hline
 L_{O_i},\ 1\le i\le n &0&0&\delta_{ij}\\
 M_h&0&1&0
\end{array}
\qquad L_{O_{n+1}}(P_n)=1.
$$

This is surjectivity onto finite real coordinate spaces; for $P_n$ use the list with one more test. Set $R_{nj}=0$ for $j>n$. No size bound is assumed. Interpolate the arrays as smooth functions $P(s),Q(s),R_j(s)$ of order zero. Explicitly take integers $b_n$ increasing with $b_{n+1}>4b_n$, $b_1>2$. On $[b_n,2b_n]$ interpolate linearly between arrays $n-1$ and $n$ with a smooth step in $s/b_n$ constant near both ends, starting with a zero array; on $[2b_n,b_{n+1}]$ keep array $n$. Choose $b_n$ so large that the total norms and maximum support radii of the two arrays, $n$, and the radii of $O_1,\ldots,O_{n+1}$ are at most $b_n^{1/n}$. The derivative estimates hold even summing the norms of all $R_j^{(r)}(s)$ for each fixed $r$. The $M_h$ identities hold for all large $s$, and for each fixed $i$ its row identities hold eventually for **all** columns. Set $x_n=3b_n$.

Start with $U^{[3]}(s)=t s^{-3}P(s)$ on the right, zero on the left. For each fixed $O_i$ the first response has order 4 by (8). For $h$ it has order 5: $L_h=0$ and $M_h((U^{[3]})')=(M_h(U^{[3]}))'=0$ eventually. Higher responses have order at least 6.

### 6.3. Improving one order at a time

For $k\ge4$ suppose $U=U^{[k-1]}$ has order 3 and

$$
d_i(s)=D_{\le k}(O_i,U;s)\text{ has order }k\text{ for every fixed }i,
\qquad d_h(s)=D_{\le k}(h,U;s)\text{ has order }k+1.
$$

We construct a correction $W_k$ of order $k$. Put $b(s)=\int_s^\infty d_h(v)\,dv$ for large $s$; it has order $k$, with $b'=-d_h$. Choose scalars $u_i(s)$ equal to $-d_i(s)$ eventually for each fixed $i$, with the order $k$ estimates **uniform in $i$**. To do this multiply $-d_i$ by a smooth step from zero to one on $[T_i,2T_i]$. Choose $T_i\to\infty$ so large that the resulting derivatives of orders $0\le j\le i$ are bounded by $s^{-k-j+1/i}$ for $s\ge T_i$, using the order bounds with loss $1/(2i)$ and the product rule. For each fixed derivative and loss only finitely many initial indices then require separate constants.

Take on the tail

$$
W_k=bQ+\sum_i u_i R_i.
$$

It has order $k$ by the summed bounds of Section 6.2 and is locally a finite sum. Cut off on the left as needed. For each fixed $i$, eventually $L_{O_i}(W_k)=-d_i$; also $M_h(W_k)=b$ eventually. Thus (8) gives

$$
D_1(O_i,W_k;s)=-d_i+\text{order }k+1,
\qquad D_1(h,W_k;s)=-d_h+\text{order }k+2.
$$

All changes in multilinear terms of degree at least two and at most $k$ have order $\ge k+3$, and the new term of degree $k+1$ has order $3(k+1)$. This proves the induction for $U^{[k]}=U^{[k-1]}+W_k$.

Realize all these finite expansions by one input

$$
U_t=U^{[3]}+\sum_{k\ge4}\chi(s/S_k) W_k(s),
$$

where $\chi$ is a smooth step from zero to one between 1 and 2. Choose $S_k\to\infty$ so large that for $s\ge S_k$ the cut-off term has radius $\le s^{1/k}$ and derivatives through order $k$ bounded by $2^{-k}s^{-k-j+1/2}$ for derivative $j$. This is possible by the order estimates. The sum is locally finite, and for each $K\ge3$, $U_t-U^{[K]}$ has order $K+1$: finitely many earlier cutoffs are eventually one, each fixed omitted term has its own order bound, and sufficiently late terms obey the summable estimates with an extra power to spare. The support radius is subpower by separating any finite initial segment from the tail.

For fixed $i$ and arbitrarily large $K$, replacing $U^{[K]}$ by $U_t$ changes the response through degree $K+1$ by order at least $K+1$, by multilinearity. The induction and the norm remainder now give rapid agreement on $O_i$ and on $h$. Agreement follows for their fixed translates and for $Z$ itself by the formula for $h$. Odd tests have expectation zero in both states by evenness, so this holds on every fixed local observable. On any fixed interval the estimate is uniform on the norm unit ball by expanding in its finite Pauli basis.

Finally $U_t-t s^{-3}P$ has order 4 at infinity. For $O_{n+1}$ at $x_n$ use the moving-test version of the first estimate and Taylor expansion through the uniform linear term only. All but $t x_n^{-3} L_{O_{n+1}}(P_n)$ cost $O_t(x_n^{-4+o(1)})$. This proves (7).

## 7. The plane, purity and separation

Use $h$ horizontally on every row, and take the state $\omega$ which is the product of the copies of $\nu$ on the rows. This is the local limit of periodic square systems along the subsequence of Section 2, with simple product ground states and gap $\ge1/2$ (energies add). Hence it is translation invariant, and for every local $A$ the finite-system spectral inequality passes to

$$
\omega(A^*[H,A])\ \ge\ \tfrac12\bigl(\omega(A^*A)-|\omega(A)|^2\bigr).
$$

Here is a direct purity argument for these limits. Finite-system time evolutions $\alpha_s(A)=e^{isH}Ae^{-isH}$ have a norm limit on fixed local tests for every fixed time, comparing finite systems by embedding their centered boxes. Indeed for small times the commutator series is uniformly convergent: after $j$ brackets a term uses at most $m+6j$ sites from initial size $m$, hence at most $6(m+6j)$ choices for the next bracket, each costing at most $2\|h\|$. Division by $j!$ in the series gives a positive convergence radius independent of $m$ by the ratio test. Each fixed coefficient stabilizes. Iterate small times using isometry and local approximation, which gives the claim at general times and norm continuity of the limiting evolution.

If $0\le f\le\omega$ is a positive functional, Cauchy–Schwarz gives $|f(A)|\le\omega(A^*A)^{1/2}$. By Hilbert space completion and the Riesz representation, $f$ is uniformly approximable on the norm unit ball by $\omega(B^*\,\cdot\,)$ with local $B$. For a smooth compactly supported frequency function $g$, let $\check g$ be its inverse kernel so $\int \check g(s)e^{isE}\,ds=g(E)$. In the finite systems the coefficients $\omega_l(B^*\alpha_s^{(l)}(A))$ have only frequencies $0$ and $\ge1/2$, with constant term $\omega_l(B^*)\omega_l(A)$. Passing under the integrable kernel by norm convergence and boundedness, then approximating $f$, shows that integrating $f(\alpha_s(A))$ against $\check g$ gives zero for $g$ supported in negative frequencies, and $g(0) f(1)\omega(A)$ for support in $(-1/2,1/2)$. By conjugacy using $A^*$ it gives zero also for support in positive frequencies. Take a real even smooth $g$ supported in $(-1/2,1/2)$ equal to one near zero. The difference $g(E/R)-g(E)$ for $R>1$ splits into functions supported strictly on either side of zero. Thus the integral with the kernel of $g(E/R)$ is still $f(1)\omega(A)$; as $R\to\infty$ that kernel is $R\check g(Rs)$, giving $f(A)$ by continuity. This proves purity by the criterion that any dominated positive functional is proportional (apply it to a weighted component of a convex decomposition).

On row zero use $G_t$ from Section 6, and define $\psi_t=\omega\circ\operatorname{Ad}(e^{iG_t})$, with $\operatorname{Ad}(U)(A)=UAU^*$. This is pure. The unitary belongs to the quasi-local algebra, so all the GNS representations are equivalent: the vectors $\pi_\omega(e^{-iG_t})\Omega_\omega$ are cyclic in that same representation. For a ball of fixed radius missing row zero the state is unchanged. Otherwise its center has bounded vertical coordinate, and taking expectations in all other rows gives a row test of no larger norm supported on an interval of fixed size (partial expectation is contractive, e.g. by diagonalizing the other rows' reduced density matrix). The uniform fixed-interval estimate in Section 6 gives exactly the bounds required for $E(\omega)$.

If $t\ne t'$, the tests of (7) on row zero differ in expectation between $\psi_t$ and $\psi_{t'}$ by at least $|t-t'|x_n^{-3}/2$ for large $n$. Their supports miss the ball of radius $x_n/2$ around the origin. For any almost local unitary $W$, the norm of its commutator with any such test is at most twice its distance to that ball's algebra, hence decreases faster than every power of $x_n$. Therefore no such $W$ relates the two states. This proves the claimed disproof under precisely the stated equivalence relation.
