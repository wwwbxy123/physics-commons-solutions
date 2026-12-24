# Intermediate spectral compressibility in the periodic power-law Gaussian model

**Claim (Milestone 2).** In the complex Hermitian case, for every sufficiently
small fixed positive bandwidth one has
\[
 0<\chi^-_2(b)\le\chi^+_2(b)<1.
\]
We also obtain logarithmic exponent one for the small-bandwidth deficit.
The proof does not identify the linear term in the deficit and makes no
claim about the large-bandwidth limit.

## A. Setup and geometry

Write $p(x)=p_0e^{-x^2/2}$, $p_0=(2\pi)^{-1/2}$, and let $d(i,j)$ be
cyclic distance on $N$ sites. Use the exact variances
\[
 s_{ij}=\frac{b^2}{b^2+(N/\pi)^2\sin^2(\pi(i-j)/N)}.
\]
We use $0<b\le b_*$, decreasing the absolute constant $b_*$ as needed.
Constants denoted by $C,c$ are positive and may change; they do not depend
on sizes or on $b$, unless indicated. The random matrices considered have
independent standard real Gaussian diagonals, independent circular complex
Gaussian entries above the diagonal, and Hermitian symmetry. Variances of
entries above the diagonal can be decreased, including to zero. Unless
specified otherwise we require only the following mask restriction: after
partitioning the circle into a bounded number of intervals, the factors
multiplying $s_{ij}$ are constant in each Cartesian product of two intervals,
including pairs from the same interval. We allow arbitrary principal
submatrices. An interval of length $r$ means its intersection with the
retained sites, with the geometric length always specified when it matters.
The bound on the number of intervals will be fixed by the construction below.

Write $G=(H-E-i\eta)^{-1}$, $M=\Im G=(G-G^*)/(2i)$, $\eta>0$;
$G_B,M_B$ denote compressions to $B$, not resolvents of minors.
A superscript indicating deletion or an explicit submatrix in the inverse
will distinguish the latter. The trace norm and Hilbert–Schmidt norm are
$\|\cdot\|_1$ and $\|\cdot\|_F$, the operator norm is $\|\cdot\|$;
$e_k$ sums principal minors of order $k$. The notation $\|X\|_{L^q}$
refers to scalar random variables. Apart from ordinary positive Hermitian
imaginary parts, the proof uses inverses of matrices whose imaginary part
is negative definite. These inverses have positive imaginary part by
$\Im T=T^*(-\Im T^{-1})T=T(-\Im T^{-1})T^*$.

The two main steps are:

* A fractional-moment estimate for the **average** diagonal mass on an
  interval of length $r$, decaying as a positive power of $r\eta$ if this
  product is small. This will both allow us to replace exterior absorption
  by a small error in a block level-repulsion estimate, and let us discard
  very small scales in cutting a system into two.
* Comparison of the number variance with that in independent small systems
  by successive bisection. Direct absolute-value estimates on the effect of
  a cut lose a logarithm of the system size. We use a winding estimate,
  Gaussian differentiation, and the preceding fractional moment to obtain
  a summable error. The small-system variance has a strict deficit detected
  by the imaginary resolvent and transferred to sharp counts by interlacing.

### Rectangles

For disjoint cyclic intervals $A,Q$, decompose $A\times Q$ by distances
from the two ends facing one another along either way around the circle.
Here are details to ensure uniform constants. Partition each interval at
its midpoint, and each resulting half according to distance from its outer
end, in dyadic runs $[l,2l)$ of the number of sites counted from that end,
starting at one. For a pair of runs of scales $l,k$, both oriented distances
between their sites vary by at most an absolute factor (the distance to the
opposite end within a half varies by at most two). Thus $d(i,j)\asymp D$
there, for some $D\gtrsim\max(l,k)$. Cutting also at mask endpoints costs a
bounded number of pieces per scale pair. Subdivision into a further bounded
number of rectangles ensures that the side lengths in coordinate differences
are at most $cD$ with any preassigned small absolute $c$.

On such a rectangle with nonzero multiplier $t\in(0,1]$, one may write
\[
 t s_{ij}=\frac{t b^2}{D^2}\sum_\nu c_\nu f_\nu(i)g_\nu(j),
 \qquad c_\nu\ge0,\quad 1/3\le f_\nu,g_\nu\le1,
 \qquad\sum c_\nu^a\le C_a\quad(a>0).                 \tag{A1}
\]
Indeed the normalized variance, as a function of the difference divided by
$D$, is bounded above and below by positive constants on the real tile and
has a bounded analytic continuation to a fixed neighborhood. For example,
$N\sin(\pi z/N)/\pi$ has derivative bounded on $|\Im z|\le N$, and its
absolute value on the real tile is comparable to $D$, so a disk of radius
$c_1D$ about a real tile point suffices. Expand at a corner and binomially
separate the powers of the increments, normalized to absolute value at most
one. For $c$ small enough the sum of absolute nonconstant coefficients is
less than one eighth of the constant, with geometric decay in degree.
Replace each $1\pm uv/4$ by the average of
$(1+u/2)(1\pm v/2)$ and $(1-u/2)(1\mp v/2)$, allocating four times the
absolute coefficient from the constant, then normalize. This proves (A1).

For bisection of a consecutive system of $n$ sites into halves differing
by at most one, we need a version with only a bounded number of tiles per
dyadic **distance**, and a bounded-complexity mask throughout. Split each
half once more at its midpoint. For two quarters facing the same cut,
write $x,y$ for distances from their facing ends counted from one. Fill
successive squares $x,y\le r$ for dyadic $r$, clipping to the quarters.
If the gap outside the system is $g=N-n$ at that cut (or $g=0$ at the
inner cut), begin with a dyadic $r$ comparable to $1+g$, capped at a size
covering the quarters. At each later step the square difference splits into
two rectangles. There $d(i,j)$ is comparable to $r$ unless the initial gap
is larger, in which case a larger $D$ is used in (A1), with a correspondingly
smaller variance. This follows since the opposite route has length at least
a constant times $n$ for these quarters. For quarters not facing the same
cut, distances are comparable to $n$. Subdivide each rectangle as above.
Rounded endpoints and bounded $n$ are covered by increasing the constants.
Thus only $C$ tiles occur for each dyadic $1\le r\lesssim n$, with side
lengths at most $C r$ and variance expansion (A1) bounded by $C b^2/r^2$.
Add tiles in the indicated order, finishing each pair of quarters before
the next: completed squares and at most one partially filled square
difference have bounded mask complexity, as required.

In applying S, W, E, I below, increase the tile scale $r$ by a fixed
power of two so that both lengths are at most $r$, and multiply the
coefficients in (A1) by $t(r/D)^2$. This preserves all the stated
summability and dyadic bounds. A partially added tile can be used as
well, by decreasing $t$ for that tile.

## B. Spectral averaging, including a weighted version

In this section $G$ can be any inverse $(H-E-iY)^{-1}$ with a deterministic
positive definite diagonal damping $Y$. The elementary bounds not using
independence of the off-diagonal entries hold also with deterministic
Hermitian additions. Diagonal densities may be normal densities of variance
in $[1/2,1]$, with bounded density denoted by $p_*$ (equal to $p_0$ for
standard normals). By taking a scalar Schur complement,
$G_{ii}=1/(x_i-z_i)$, $\Im z_i>0$, where $x_i=H_{ii}$.
Thus $\mathbb E_i\Im G_{ii}\le\pi p_*$ conditional on all other variables.
With a common damping sent to zero by the spectral theorem, this gives
\[
 \mathbb E_i (\mathbf1_I(H))_{ii}\le p_*|I|.
\]
All uses of endpoints can ignore individual eigenvalues at prescribed
energies by this estimate. In addition
\[
 \mathbb E\det M_U\le (\pi p_*)^{|U|}.                  \tag{B1}
\]
Indeed the Schur complement of $M_{ii}$ in $M$ is at most the imaginary
part of the inverse with site $i$ deleted. To see this, write $M$ as the
Gram matrix of the columns of $Y^{1/2}G$. Projecting off column $i$ allows
one first to subtract its multiples so that row $i$ vanishes; the remaining
rows before orthogonal projection are exactly the corresponding columns for
the deleted inverse. Now integrate and iterate. For eigenvalue counts
$n_I$, interlacing gives $n_I-1\le n_I^{(i)}$ with deletion of $i$;
expanding one factor of $n_I$ by spectral weights and iterating shows
$\mathbb E (n_I)_k\le(n p_* |I|)^k$ in dimension $n$, with falling factorials.

We also use a probability law weighted by $m^s/\mathbb E m^s$ where
$m=\operatorname{Tr}_{Q}\Im G'$ is a nonzero partial trace for an inverse
of a principal submatrix with fixed positive diagonal damping, and
$0<s<1/2$. It may use different damping from $G$. Below, $s=0$ denotes the
ordinary law. Conditional on all variables except one diagonal, $m$ is
constant or a nonnegative quadratic polynomial divided by $|x-z|^2$,
by the rank-one formula and the Gram representation. Consequently every
interval of length $u\le1$ has conditional weighted probability at most
$C_s u^{1-2s}$. Here are details: normalize the polynomial to have maximum
one on $[-1,1]$. Its coefficients are bounded and it is bounded below on
a subset there of fixed positive length, by compactness. The normalizer is
at least $c_s(1+|z|)^{-2s}$. Use
$(1+|z|)/|x-z|\le1+(1+|x|)/|x-z|$ and boundedness of the Gaussian density
times any fixed polynomial, then integrate $|x-\Re z|^{-2s}$.
The conditional interval bound continues to hold given any smaller set
of the other variables by averaging.

Let $W$ be nonnegative diagonal with entries $w_i$, $T=WGW$,
$N_t=\#\{j:s_j(T)>t\}$ with singular values in decreasing order. For
$0<p\le1-2s$, writing $\mathbb E_s$ for this weighted expectation, we have
\[
 \mathbb E_s {N_t\choose k}\le
 \frac1{k!}\big(C_s t^{-p}\sum_i w_i^{2p}\big)^k.            \tag{B2}
\]
Indeed $T'=T(I-iT/t)^{-1}=W(H-E-iY-iW^2/t)^{-1}W$ has at least $N_t$
singular values exceeding $t/2$, by applying $I-iT/t$ to a right singular
subspace of $T$ and using the triangle inequality. Since
$\Im T'\ge (T')^*T'/t$, its $k$th elementary symmetric function is at
least $(t/4)^k\binom{N_t}{k}$. Apply the deletion argument for (B1) to
each minor of $\Im T'/t$: a single diagonal contributes at most
$C_s\min(1,(w_i^2/t)^{1-2s})$ by the interval bound and dyadic summation
of the scalar Poisson kernel with width at least $w_i^2/t$. This proves
(B2). In particular it applies to a compression by taking zero weights.

Two consequences will be useful. First, for $0<p\le1-2s$, $p<1$, with $A_p=\sum_i w_i^{2p}$,
\[
 \Big\|\sum_j\min(1,s_j(T))\Big\|_{L^q(\mathbb P_s)}
 \le C_{q,p,s}(1+A_p),\qquad q\ge1,\quad p<1.             \tag{B3}
\]
Integrate $N_t$ over $0<t<1$ using the first $\lceil q\rceil$ factorial
moments. Under the unweighted law, for $0<a<1$ we also have
$\mathbb E\sum_j s_j(T)^a\le C_a\sum_i w_i^{2a}$. Indeed use the
single-site estimate before replacing the minimum by a power in (B2) and
integrate $a t^{a-1}\mathbb E N_t$ on $(0,\infty)$.

Second, if $W$ has $w_j^2$ equal to the variance of a deleted coupling row,
then $\sum w_j^{2a}\le C_a b^{2a}$ for $1/2<a<1$. Conditioning on the minor
and expanding its weighted inverse into singular vectors shows for the
independent Gaussian coupling column $h$ that
\[
 \mathbb E|h^*G^{(i)} h|^a\le C_a b^{2a};                  \tag{B4}
\]
indeed each product of two standard Gaussian linear forms in unit directions
has bounded absolute $a$th moment, and $a$-powers are subadditive. This
holds also in the limit of zero damping by Fatou. For the original standard
diagonals, the mean local spectral density is
$\mathbb E p(E+h^*(H^{(i)}-E)^{-1}h)$, by scalar averaging and dominated
convergence of the Poisson kernel integrals, using the almost sure
invertibility of the minor. This expression is continuous by the same
argument. With $a=3/4$ we obtain, uniformly in energy and in all masks,
\[
             \rho_i(E)=p(E)+O(b^{3/2}).                   \tag{B5}
\]
For later use the unweighted bound also holds after adding a scalar
imaginary shift to any compressed inverse: for $T=G_B$ and $\delta=1/r$,
$|B|\le C r$, the variable $r^{-1}\operatorname{Tr}\Im[T(I-i\delta T)^{-1}]$
has all fixed moments bounded independently of $r$. Indeed the imaginary
part has norm at most $r$, while (B1) bounds every expected $e_k$ by
$(C r)^k/k!$. In expanding powers of its trace, repeated eigenvalues cost
at most $r$ per repetition.

## C. A directional bound at an interface

Fix $s=1/200$ in the biased laws of Section B. The following estimate is
needed because a direction through an interface generally depends on the
very couplings used to form the Schur complement. It would not suffice to
assert a uniform operator bound on the averaged resolvent of a diagonally
random matrix with arbitrary deterministic deformation.

Let $A$ be the retained sites in an interval, $h=|A|\ge1$. Write $J$ for
the coupling from its complement to $A$. We conditionally eliminate the
complement with an inverse $Z$, of nonnegative imaginary part. In the
ordinary case $Z$ is its resolvent with deterministic diagonal damping
at least $\eta$. The biased law may be formed from any principal submatrix
of the complement as in B, or be unweighted. A second case, needed only
when the entire dimension $n$ satisfies $n\eta\le1$, is as follows:
a subset $F$ of the complement has internal Hermitian part $K=H_F-E$.
Replace $K-i\eta$ there by $(\Re(K-i\eta)^{-1})^{-1}=K+\eta^2 K^{-1}$,
leaving the rest of the complement damped as before. In both cases define
\[
 T=(H_A-E-i y-J Z J^*)^{-1},\qquad 0< y\le 3/\sqrt h,\quad |E|\le 1.
\]
Here $H_A$ denotes the submatrix. All inverses exist almost surely:
for the second case use invertibility of $K$ and elimination of $F$ first.
The bias uses an ordinary damped inverse even in this case.

Suppose $J=J_0+g v^*$, with $v$ a fixed vector conditional on the
complement, and $g$ an independent circular Gaussian column with independent
entries of variances between $c/h$ and $C/h$. The other summand is an
independent centered Gaussian matrix conditional on the complement; both
summands are independent of $H_A$ under that conditioning, and the
conditional covariance of the sum is the original one. In the ordinary case we claim
\[
              \mathbb E_s g^*(\Im T)g\le C .                 \tag{C1}
\]
In the second case, for the unnormalized bias $m^s$, we claim instead
\[
 \mathbb E m^s g^*(\Im T)g\le C\mathbb E m^s+
 C_D (\mathbb E m)^s (n\eta)^{1-s}h^{-D}\qquad (D>0).     \tag{C2}
\]
The proof allows $v$ and the variances to depend measurably on the
complement. Neither $H_A$ nor $g$ is used in the bias.

### Control of the deformation

In this section, 'with high probability' means with exceptional probability
$O_D(h^{-D})$ under the biased law for every fixed $D$. Let $W$ on the
complement have $w_j^2=\sum_{i\in A}s_{ij}$ (unmasked upper bound).
For $p=0.98$ one has $\sum w_j^{2p}\le C h^{1-p}$: discard unretained
sites from the cyclic ordering, only decreasing distances, and at the
$k$th site from either end bound $w_j^2$ by
$C b^2\min(k^{-1},h/k^2)$. Thus by (B3), for the ordinary resolvent
$Z_d$, $WZ_d W$ is the sum of a matrix of rank at most $h^{0.03}$ and
one of trace norm at most $h^{0.03}$ with high probability. Indeed split
its singular values at one and use arbitrary moments.

In the second case $Z_d$ always denotes the ordinary resolvent with
$K-i\eta$ on $F$ and the rest of the damping unchanged. We additionally
exclude a complement event of ordinary
probability $\le C_D(n\eta) h^{-D}$ for any $D$. Namely, by (B2) unweighted
with unit weights and $p=1$, both the number of $|\lambda(K)|$ below $\eta$
and the number of singular values of $Z_d$ exceeding $1/(4\eta)$ are at
most $h^{0.03}$ outside such an event. The first statement uses the
zero-damping limit; use the first $q$ factorial moments with arbitrarily
large $q$ and $n\eta\le1$. On this exceptional event we will use a crude
bound polynomial in $h$ and
$\mathbb E m^s\mathbf1_{\rm exc}\le(\mathbb E m)^s\mathbb P({\rm exc})^{1-s}$.

Outside the exceptions $W Z W$ has the same rank plus trace norm bound
as $W Z_d W$, up to constants. Here are details. Write
$Z^{-1}-Z_d^{-1}=D_0+D_1$, where $\|D_0\|\le2\eta$ and $D_1$ has rank
at most $h^{0.03}$ by deleting the large part of $\eta^2 K^{-1}$. Replace
$Z_d$ by $Z_g$ with singular values above $1/(4\eta)$ set to zero.
By the resolvent identity and rank inequalities,
\[
 Z=Z_d-Z_d D_0(I+Z_g D_0)^{-1} Z_d+\text{a matrix of rank }O(h^{0.03}).
\]
Indeed the exact formula uses $D_0+D_1$ and $Z_d$ in place of $D_0$ and
$Z_g$ in the correction, and the difference of two inverses has rank
at most the rank of the difference. Project off left and right singular
spaces of the large part of $W Z_d W$ by one projection $P$ of codimension
$O(h^{0.03})$. Since $\Im Z_d\ge\eta Z_d^*Z_d,\eta Z_d Z_d^*$,
\[
 \eta\max(\|Z_d WP\|_F^2,\|P W Z_d\|_F^2)\le
 \operatorname{Tr}P W(\Im Z_d) W P\le h^{0.03}.
\]
The sandwiched correction thus has trace norm $O(h^{0.03})$, as claimed.

It follows that $C=J_0 Z J_0^*$ is, with high probability outside the
additional exception, the sum of a rank $O(h^{0.03})$ matrix and one of
trace norm at most $h^{0.04}$. For every deterministic unit vector $u$
conditional on the complement, the Gaussian vector $J_0W^{-1}u$ has
expected squared norm at most one since the covariance is dominated by
that of $J$. Thus all fixed moments of its length are bounded, by
Gaussian moments and the triangle inequality. Apply this to each left
and right singular vector in the small trace-norm part of $W Z W$ and
use the triangle inequality in every $L^q$ followed by Markov's inequality.
Zero-weight columns can simply be dropped.

### Mesoscopic comparison

Shift $y$ to $\tau=y+1/\sqrt h$. For the moment take this as the damping
on $A$, and put
\[
 U=(H_A-E-i\tau)^{-1},\qquad G_0=(U^{-1}-C)^{-1}.
\]
The norm of each inverse is at most $\sqrt h$. We show, with high
probability outside the additional exception,
\[
                   \|G_0-U\|_F\le C' h^{0.70}.             \tag{C3}
\]
Remove a further $\lfloor h^{0.40}\rfloor$ singular directions from the
small trace-norm part of $C$; the remainder $C_l$ has norm at most
$C' h^{-0.36}$ and $\|C_l\|_F^2\le C'h^{-0.32}$. We need the following
bound conditional on that matrix. For any fixed positive matrix $D$,
\[
 \|\operatorname{Tr}D\Im U\|_{L^q}\le C_q
           (\operatorname{Tr}D+\sqrt h\|D\|),\quad q\ge1. \tag{C4}
\]
For diagonal $D$, use (B1) and principal minors of
$D^{1/2}(\Im U)D^{1/2}$, bounding repeated eigenvalues in powers of
its trace by $\sqrt h\|D\|$. In general use invariance of $H_A$ under
conjugation by independent signs. Conditional on $U$, the trace after
sign conjugation is a positive quadratic form in the signs, with $L^q$
norm bounded by $C_q$ times the sum of its diagonal coefficients. This
follows by diagonalizing the positive form and applying the ordinary
scalar sign moment bound to each squared linear form (or expanding even
moments). The diagonal result now applies.

Use $U^*U=\Im U/\tau$ and (C4) with $D=C_l C_l^*$ to get
$\|\|UC_l\|_F^2\|_{L^q}\le C_q h^{0.28}$. Thus $\|UC_l\|_F\le h^{0.16}$
with high probability. In $G_0-U=U C G_0$, the term from $C_l$ has
Frobenius norm at most $h^{0.66}$. To bound the remainder, project out
the range of $U(C-C_l)$ and bound the removed part of $G_0-U$ by
its operator norm times the square root of that rank. This proves (C3).

### Estimating the distinguished Gaussian direction

To justify the shift just made, for fixed $g,J_0,Z$ integrate the analytic
scalar $g^*Tg$ in the standard Gaussian diagonals of $H_A$, moving all $h$
contours down by $i/\sqrt h$. The inverses along the deformation are
bounded by $1/y$, and the modulus of the new Gaussian density relative to
the unshifted one is $e^{1/2}$. It suffices to estimate the expectation
of the **absolute value after this shift**, since the desired quantity
is the imaginary part of the original expectation. In particular on the
additional exception the bound $\sqrt h\|g\|^2$ suffices for (C2), increasing
$D$ in the exception estimate. On the other exceptional events the same
bound and Cauchy–Schwarz suffice, because those events have arbitrarily
small polynomial probability under the biased law.

Let $T_\tau$ denote the shifted inverse. Set $a=J_0 Z v$ and let $P$ be
the orthogonal projection away from $G_0a$ (the identity if zero).
Expanding $JZJ^*$ shows $T_\tau g\in\operatorname{span}(G_0g,G_0a)$.
Since $\tau\|T_\tau g\|^2\le\Im(g^*T_\tau g)$, Cauchy–Schwarz gives
\[
 |g^*T_\tau g|\le\sqrt h\left(\|(I-P)g\|^2+
        \frac{|g^*P G_0g|^2}{\|P G_0g\|^2}\right),          \tag{C5}
\]
with $0/0$ interpreted as zero. The first term costs $O(h^{-1/2})$ in
expectation by independence. We detail the second.

Write $R=h^{-3/2}\|U\|_F^2$. For $1\le k\le\sqrt h$ we have
\[
                   \mathbb P(R<c/k)\le C e^{-c' k^2}.       \tag{C6}
\]
Indeed $X_k=h^{-1}\operatorname{Tr}\Im(H_A-E-i k\tau)^{-1}$ has mean
bounded below by a positive constant by (B5) and $|E|\le1$, $k\tau\le4$.
Resampling the independent upper-triangular entries of one row changes
it by at most $4/(hk\tau)$, since the resolvent change has rank at most
two. Apply bounded differences and use $X_1\ge X_k/k$ by the scalar
Poisson kernel, $R=X_1/(\tau\sqrt h)$. The same row bound at $k=1$
shows $X_1$ has bounded moments of every fixed order. Also
$h^{-1}\operatorname{Tr}D U$ has all fixed moments bounded for any fixed
$\|D\|\le C$ diagonal: bounded differences applies to its real and imaginary
parts, and the conditional mean of each diagonal element upon averaging
its own standard Gaussian is bounded, by the Fourier integral for
$(x-z)^{-1}$ and $\int_0^\infty e^{-t^2/2}\,dt<\infty$.

Restrict to (C3) and $R\ge h^{-0.03}$, losing only exceptional events
by (C6). Then $h^{-3/2}\|P G_0\|_F^2$ lies between constant multiples
of $R$, for large $h$, since projection removes at most $\sqrt h$ in
Frobenius norm. Write $g=h^{-1/2}D^{1/2}\xi$ with $c I\le D\le C I$
and standard circular $\xi$. Conditional on everything except $g$,
$h^{-1/2}\|P G_0g\|^2$ is a sum of independent mean-one exponentials
with nonnegative coefficients of sum comparable to $R$ and maximum
$O(h^{-1/2})$. It is at least $c'R$ except with probability
$C\exp(-c''\sqrt h R)$ by the elementary exponential moment bound.
Thus its reciprocal on the retained event has bounded moments of every
fixed order by (C6). On the discarded event use the crude operator bound.

Finally $g^*P G_0 g$ has bounded moments there: its conditional mean
$h^{-1}\operatorname{Tr}D P G_0$ is bounded in modulus by comparison with
$h^{-1}\operatorname{Tr}D U$. The centered
quadratic form has $L^q$ norm at most $C_q h^{-1}\|P G_0\|_F$ by taking
Hermitian parts, diagonalizing, and expanding even moments of centered
exponentials. For the trace estimate, the rank $O(h^{0.4})$ contribution
projected off in the proof of (C3) costs $O(h^{-0.1})$ after division by
$h$, by the operator norm. The remaining contribution is bounded by
$C h^{-1}\|U C_l\|_F\|G_0\|_F\le C h^{-0.09}(1+\sqrt R)$; the projection
$I-P$ costs $O(h^{-1/2})$. Cauchy–Schwarz now bounds (C5) in expectation
uniformly. Bounded $h$ requires only the crude operator bound. This proves
(C1) and (C2).

## D. Closing the fractional-moment recursion

Fix a geometric interval $B$ of length $r$, retaining the same symbol for
its sites in the matrix. Write $F$ for its complement in the matrix,
$J=H_{B,F}$, $R=(H_F-E-i\eta)^{-1}$,
\[
 A=H_B-E-J(\Re R)J^*,\quad W=J(\Im R)J^*,\qquad
 T=G_B=(A-i\eta-iW)^{-1}.
\]
We prove that, uniformly in all allowed matrices, $|E|\le1$,
\[
 \mathbb E (r^{-1}\operatorname{Tr}M_B)^s\le C(\eta r)^\kappa,
 \qquad\kappa=s/2.                                      \tag{D1}
\]
Empty sets cost zero. For $\eta r\ge1$ this follows directly from (B1).
For smaller products put $T_\lambda=(T^{-1}-i\lambda)^{-1}$. We will also
use $T^{\rm re}=(A-i\eta)^{-1}$ if the **whole** matrix size $n$ obeys
$n\eta\le1$.

Use (A1) on $B\times F$, splitting $J$ as a sum of independent rectangular
Gaussian matrices $J_a$, one for each nonnegative separated term in (A1).
Here the index $a$ includes the tile. If infinitely many terms occur,
the sum converges absolutely almost surely since the standard deviations
are summable at each fixed size. Let $A_a,Q_a$ be the rows and columns of
the term, $h_a=|A_a|$, and $l,k$ their geometric run scales in A. Set
\[
 u_a=h_a t b^2 c_\nu/D^2,\qquad m_a=\operatorname{Tr}_{Q_a}\Im R,
 \qquad d_a=u_a m_a,
 \qquad X_a(V)=\|(\Im V)^{1/2} J_a(\Im R)^{1/2}\|_F^2.
\]
Drop empty or zero terms. With $0<\lambda\le1/r$, (C1) yields
\[
 \mathbb E d_a^{s-1}X_a(T_\lambda)\le C\mathbb E d_a^s.    \tag{D2}
\]
Indeed, write the rectangular Gaussian as $\sqrt{u_a}$ times a matrix with
row and column factors $\sqrt{f_\nu},\sqrt{g_\nu}$ and independent circular
entries of variance $1/h_a$ before those factors. Conditional on $H_F$,
diagonalize the compression of $\Im R$ to $Q_a$ sandwiched by the column
factors. Its eigenvalues sum to at most $m_a$. By unitary invariance of
the Gaussian columns, $X_a(V)/(u_a m_a)$ is thus a weighted sum, with
weights summing to at most one, of $g^* (\Im V)_{A_a} g$ as in C.
For each summand separate just that Gaussian column from the total coupling
of $A_a$ to its complement; the associated row vector is supported in $F$.
Eliminating all sites outside $A_a$ gives exactly the ordinary situation of
C with damping $\eta+\lambda$ on $B$ and $\eta$ on $F$.
The weights, directions and bias use only the complement. More explicitly,
the conditional bounds in the projection argument are uniform over the
choice of direction but the exceptional estimates were integrated. To
justify the weighted sum, use a single additional uniform random variable
to choose the summand according to its weights conditional on the
complement, adding a zero outcome if necessary. For each fixed value of
this variable (C1) applies to the resulting measurable choice. This gives
(D2). In exactly the same manner (C2) gives
\[
 \mathbb E d_a^{s-1}X_a(T^{\rm re})\le
 C\mathbb E d_a^s+C_D (u_a\mathbb E m_a)^s(n\eta)^{1-s}h_a^{-D}.
                                                               \tag{D3}
\]

Partition according to $\|T\|\le r$ or $Kr/2<\|T\|\le Kr$ for dyadic
$K\ge2$, denoting the first event by $K=1$. Conditional on the couplings
and the exterior, the probability of each event $\mathcal A_K$ is at most
$C/K$ by (B2), or by the same proof on the full compression keeping all but
its own diagonals fixed. With $\lambda=1/(Kr)$, on this event
$T=T_\lambda(I-i\lambda T)$ and
$T_\lambda T_\lambda^*\le\lambda^{-1}\Im T_\lambda$. Hence
\[
 r^{-1}\operatorname{Tr}\Im T\le4K\operatorname{Tr}(\eta I+W)\Im T_\lambda.
\]
By the triangle inequality for Frobenius norms and $2s<1$, the $s$th power
of the $W$ contribution without $4K$ is at most $\sum_a X_a(T_\lambda)^s$.
By Hölder and (D2),
\[
 \mathbb E\mathbf1_{\mathcal A_K} X_a(T_\lambda)^s
 \le (\mathbb E d_a^{s-1} X_a(T_\lambda))^s
      (\mathbb E\mathbf1_{\mathcal A_K}d_a^s)^{1-s}
 \le C K^{s-1}\mathbb E d_a^s.
\]
The $\eta$ contribution has the same estimate with $(\eta r)^s$ in place
of $\mathbb E d_a^s$ by (B1). Summing $K^{2s-1}$ dyadically proves
\[
 \mathbb E (r^{-1}\operatorname{Tr}M_B)^s\le
 C\big[(\eta r)^s+\sum_a\mathbb E d_a^s\big].               \tag{D4}
\]

Let $U$ be the supremum of the ratio in (D1) at fixed $N,\eta,b$ over
all masks, principal submatrices, intervals and $|E|\le1$. It is finite
by (B1). Applying it to the exterior, using $h_a\le l$ and (A1), gives
\[
 \sum_a\mathbb E d_a^s\le C b^{2s} U
 \sum_{l\le r,\ k\ge1\ \mathrm{dyadic}}
   \left(\frac{lk}{\max(l,k)^2}\right)^s(\eta k)^\kappa
 \le C b^{2s} U (\eta r)^\kappa.                         \tag{D5}
\]
Indeed for each dyadic $l$ the inner sum is geometric on either side of
$l$ since $\kappa<s$, and the remaining sum of $l^\kappa$ is geometric.
All constants are uniform: taking a principal submatrix does not introduce
new mask boundaries. Thus $U\le C+C b^{2s}U$, proving (D1) and (D5) with
bounded $U$ by choosing $b_*$ small enough.

## G. Two-level suppression with a Hermitian deformation

Write $p_0=(2\pi)^{-1/2}$ and let $e_2$ be the second elementary symmetric function of the eigenvalues. Consider an $r\times r$ Hermitian matrix $A$ with any deterministic Hermitian mean, independent Gaussian diagonal fluctuations of variance one and independent circular complex Gaussian fluctuations above the diagonal, all independent, with off-diagonal variances at least $\sigma^2$, $0<\sigma\le1$. No upper bound on the mean is required. For $K\ge1$, $\eta>0$ and $w=K\eta\le\sigma$, we claim
\[
\mathbb E e_2\big(\operatorname{Im}(A-i\eta)^{-1}\big)
\le (p_0r)^2\left[\frac{4\pi}{K}
 + K^2\left(64p_0r\sigma+\frac{18e^5}{7}\frac{K\eta}{\sigma}\right)\right]. \tag{G1}
\]
In particular, for any fixed $a>0$ take $\sigma=ab/r$. The right side is at most $0.8(\pi p_0 r)^2/2$ (or any prescribed positive fraction instead of $0.8$) by first fixing $K$ large, then taking $r\eta/b$ and $b$ sufficiently small. These choices do not depend on the deformation or on $r$.

**Nested counting estimates.** For intervals $I_1\subseteq\cdots\subseteq I_k$ the expected number of ordered distinct eigenvalues with the $j$th in $I_j$ is at most
\[
(p_0r)^k\prod_{j=1}^k |I_j|. \tag{G2}
\]
Indeed, writing $n_j$ for the counts, the number is $n_1\prod_{j=2}^k(n_j-j+1)_+$, with $t_+=\max(t,0)$. Expand $n_1$ in diagonal entries of the spectral projection. In the summand at site $i$, each remaining factor is at most $(n_j^{(i)}-j+2)_+$ by interlacing with the principal minor deleting $i$. Integrating the projection entry over the diagonal variable at $i$ gives at most $p_0 |I_1|$: the diagonal resolvent entry is the reciprocal of that variable minus an upper half-plane number, with imaginary part of the reciprocal integrating to $\pi$. Integrating over energy and passing to the boundary gives the stated estimate for the projection. The other factors now refer only to the minor, so induction proves (G2).

**Removing tails.** Put $f(t)=\eta/(t^2+\eta^2)$. The left side of (G1) sums $f(\lambda_i) f(\lambda_j)$ over unordered pairs. The contribution with at least one $|\lambda_i|>w$ is bounded using ordered distinct pairs with the first factor replaced by $g=\min(f,f(w))$. Superlevel intervals of $g$ and $f$ are concentric, so integration of (G2) gives the upper bound $(p_0r)^2\int f\int g\le(p_0r)^2\,4\pi/K$. Here $\int f=\pi$ and $\int g\le 2wf(w)+2\eta/w\le4/K$. It remains to bound the expected number of unordered pairs in $[-w,w]$, each with weight at most $\eta^{-2}$.

**Third levels.** For such a pair call it good if the remaining eigenvalues $\mu$ all satisfy $|\mu|>8\sigma$ and
\[
\sum_{|\mu|>8\sigma} \sigma^2/\mu^2\le 1/16.
\]
The indicator of a bad pair is bounded by the number of remaining levels in $[-8\sigma,8\sigma]$ plus $16$ times the displayed sum. Group the latter levels by $8\cdot 2^j\sigma<|\mu|\le16\cdot 2^j\sigma$ for $j\ge0$. Using (G2) for triples, the expected number of bad pairs is at most
\[
\frac{(2p_0rw)^2}{2}\, p_0r
\left[16\sigma+16\sum_{j\ge0}\frac{32\cdot 2^j\sigma}{64\cdot 4^j}\right]
=64(p_0r)^3w^2\sigma. \tag{G3}
\]

**Pair expansion.** Split off an independent Gaussian unitary ensemble summand of variance $\sigma^2$ per entry, conditioning on the remainder $D$. Label the eigenvalues uniformly without ordering. In eigenvalue and unitary coordinates $(\lambda,U)$ the conditional density relative to Lebesgue measure times Haar measure is proportional to
\[
\prod_{i<j}(\lambda_i-\lambda_j)^2
\exp\!\left[-\sum_i\frac{\lambda_i^2-2\lambda_i(U^*DU)_{ii}}{2\sigma^2}\right].
\]
Indeed the matrix density is proportional to $\exp[-\operatorname{Tr}(A-D)^2/(2\sigma^2)]$. The change of variables has the displayed Jacobian since an infinitesimal unitary rotation in the $ij$ plane multiplies both real off-diagonal coordinates by the eigenvalue difference; the diagonal phases and permutations supply only constants. Repeated eigenvalues have probability zero.

For a fixed labeled pair write its two levels as $x\pm d$, $d\ge0$. Hold $U$, the other levels $\mu$, and $x$ fixed, summing the densities over the two signs of the difference. The remaining density in $d$ is proportional to
\[
d^2 e^{-d^2/\sigma^2}\cosh(\gamma d)
\prod_{\mu}\big((x-\mu)^2-d^2\big)^2,
\]
where $\gamma$ is real. On $|x|\le w$ with good remaining levels, $|x-\mu|\ge 7|\mu|/8$. For $0\le d\le 2\sigma$ the product divided by its value at zero lies in $[e^{-1},1]$, since $d^2/(x-\mu)^2\le4/49$ and
\[
-2\sum_{\mu}\log\big(1-d^2/(x-\mu)^2\big)
\le \frac{8(8/7)^2}{1-4/49}\cdot\frac{1}{16}<1.
\]
By monotonicity of $\cosh(\gamma d)$, the integral on $[0,w]$ is bounded by $e^5(w/\sigma)^3/7$ times that on $[\sigma,2\sigma]$, using the ratio of integrals of $d^2$. On this comparison interval both levels belong to $[-3\sigma,3\sigma]$. Integrating over the fixed coordinates, dropping the restrictions in the comparison integral, and summing over unordered pairs bounds the expected good count by
\[
\frac{e^5}{7}(w/\sigma)^3\frac{(6p_0r\sigma)^2}{2}
\]
by (G2), **after** removing the conditioning on $D$. Together with (G3) and the tail bound this proves (G1).

## H. A deficit for the imaginary resolvent

Take an unmasked consecutive small system of size $n$ with
$n\eta\asymp b^{1-d/4}$, where $0<d<1/3$ is fixed, and $E=0$.
Here and below a small-system statement is for sufficiently small $b$ and
then sufficiently large $n$, uniformly in the original period $N\ge n$.
Take consecutive subintervals $B$ of size
$r=\lfloor c_0 b/\eta\rfloor$, where $c_0>0$ is a sufficiently small fixed
constant. In the notation of D, we first bound the effect of $W$ when
comparing $T$ with $T^{\rm re}$.

Let $S=\sum_a d_a^s$. From (D5),
$\mathbb E S\le C b^{2s+\kappa}$. The event
$\mathcal B=\{S>b^{2s+\kappa/2}\}$ thus has probability
$O(b^{\kappa/2})$ and depends only on $H_F$. Its contribution to
$\mathbb E e_2(\Im T)$ is $o_b(1)r^2$ by (B1) on the conditional block,
keeping $J,H_F$ fixed. On the complementary event use Cauchy–Schwarz:
\[
 \operatorname{Tr}W\Im T^{\rm re}
 \le \big(\sum_a X_a(T^{\rm re})^{1/2}\big)^2
 \le S^{(1-s)/s}\sum_a d_a^{s-1} X_a(T^{\rm re}).
\]
Here $\sum_a d_a^{1-s}\le S^{(1-s)/s}$ since $(1-s)/s\ge1$.
The sum on the right has expectation $O(b^{2s+\kappa})$ by (D3).
Indeed the extra error there sums to at most $C b^{2s}(n\eta)^{1-s}$:
use $\mathbb E m_a\le C k$ and take $D=2$ in that estimate, so that
$h_a^{s-2}\le1$ and the remaining dyadic sum is bounded by a constant
times $\sum_{l,k} k^s/\max(l,k)^{2s}<\infty$. This extra power is sufficient
since $(1-d/4)(1-s)>\kappa$. Consequently
\[
 \mathbb E\mathbf1_{\mathcal B^c}\operatorname{Tr}W\Im T^{\rm re}
 \le C b^{2+\kappa(1+s)/(2s)}=o_b(b^2).                 \tag{H1}
\]

By the formula for adding $-iW$ to the inverse, using the contraction
$(I-iW^{1/2}T^{\rm re}W^{1/2})^{-1}$ and the two Hilbert–Schmidt factors,
\[
 \|T-T^{\rm re}\|_1\le \eta^{-1}\operatorname{Tr} W\Im T^{\rm re}.
\]
When $\operatorname{Tr}\Im T\le4/\eta$, the increase of $e_2$ from
$\Im T^{\rm re}$ to $\Im T$ is at most $(4/\eta)\|T-T^{\rm re}\|_1$:
compare ordered eigenvalues, keeping only positive increments and using
that the sum of absolute changes is at most the trace norm of the
Hermitian difference. Equivalently, along the segment from $\Im T$ to
$\Im T^{\rm re}$, the derivative of $e_2$ is the trace pairing with
$\operatorname{Tr}(X) I-X$; the eigenvalue argument avoids a bound on the
second endpoint. The trace-norm inequality follows also by subtracting
the negative part and then adding the positive part, using monotonicity
of ordered eigenvalues in each step. When $\operatorname{Tr}\Im T>4/\eta$,
use $0\le\Im T\le I/\eta$ to obtain
$3e_3(\Im T)\ge (\operatorname{Tr}\Im T-2/\eta)e_2(\Im T)$.
The cost of this event is $O(\eta r^3)$ by (B1).

Conditional on the exterior and $J$, the Hermitian part $A$ satisfies
the hypotheses of G with $\sigma=b/(2r)$ by the variance formula. Choose
$c_0$ to obtain the fraction $0.8$ there. Since $r\eta\asymp c_0 b$,
(H1) bounds the comparison cost by $o_b(1)r^2$ and we conclude
\[
       \mathbb E e_2(M_B)\le 0.9(\pi p_0 r)^2/2 .          \tag{H2}
\]
Partition the small system into $\lfloor n/r\rfloor$ disjoint intervals
of size $r$ and a remainder. Sum (H2) over the full intervals; for all
remaining pairs use (B1) individually. For large $r$, the saving over
$\binom r2 (\pi p_0)^2$ in each full interval is at least $c r^2$.
As $n/r\gtrsim b^{-d/4}$, this proves
\[
            \mathbb E e_2(M)\le (\pi p_0 n)^2/2-c n b/\eta,  \tag{H3}
\]
with a possibly smaller constant. This is precisely the input needed next.

## P. From a resolvent deficit to a sharp count on a small block

Write $n$ for the block size, $p_0=1/\sqrt{2\pi}$, $N_J$ for the eigenvalue count
in $J$, and $G(z)=(H-z)^{-1}$ for the block resolvent. No translation invariance
in energy is assumed. We first show that the **deficit**
\[
 D(J)=(p_0 n |J|)^2-\mathbb E[N_J(N_J-1)]
\]
is nonnegative and nondecreasing under inclusion of bounded intervals. Indeed, for
$A\subseteq J$, resample just the diagonal at site $i$ independently, giving a matrix
$H^{(i)}$. Rank-one interlacing gives $N_J(H)-1\le N_J(H^{(i)})$. Multiply by
$\langle e_i,\mathbf 1_A(H)e_i\rangle$, and average over the old diagonal. Its
spectral average is at most $p_0|A|$; this follows also by integrating the imaginary
part of the diagonal resolvent $(H_{ii}-a)^{-1}$, $\Im a>0$ independent of $H_{ii}$,
and then taking the boundary limit. Summing over $i$ and using the same bound again,
\[
 \mathbb E[N_A(N_J-1)]\le p_0 n |A|\,\mathbb E N_J
 \le (p_0 n)^2 |A|\,|J|. \tag{P1}
\]
In particular $D(J)\ge0$. All fixed interval endpoints have zero expected count.
When extending an interval $K$ at one end by length $h$ to get $J$, put $A=J\setminus K$.
The second factorial count increases by $2N_A(N_J-1)-N_A(N_A-1)$. Thus (P1) gives
$D(J)-D(K)\ge -(p_0 n h)^2$. Splitting the extension into $k$ equal pieces divides
this error by $k$. Sending $k$ to infinity and treating the two ends in turn proves
monotonicity.

Take $I=(-w/2,w/2)$, $m=nw$ and $\eta>0$. We claim the finite-dimensional bound
\[
 (\pi p_0 n)^2-2\mathbb E e_2(\Im G(i\eta))
 \le \eta^{-2} D(I)+8\pi (p_0 n)^2\eta/w. \tag{P2}
\]
Here $e_2$ is the second elementary symmetric function of the eigenvalues, so
$2e_2(\Im G(i\eta))$ is the sum over **ordered** pairs of distinct indices of
the products of the corresponding two eigenvalues of $\Im G(i\eta)$.
To see (P2), subtract the expected ordered distinct-pair measure from $(p_0 n)^2 dx\,dy$,
obtaining a signed measure $\nu$ with $\nu(J\times J)=D(J)$. For
$g(x)=\eta/(x^2+\eta^2)$ the left side of (P2) is $\int g(x)g(y)\,d\nu$.
Replace $g$ by $f=g\mathbf 1_I$. The discarded integral is bounded **above** by
\[
 (p_0n)^2\big[(\textstyle\int g)^2-(\textstyle\int f)^2\big]
 \le 2\pi(p_0n)^2\int_{|x|\ge w/2}\eta x^{-2}\,dx
 =8\pi(p_0n)^2\eta/w,
\]
since the subtracted pair measure is positive. Use the signed derivative measure
$df$, including its jumps at $\pm w/2$. For $x,y$ away from those endpoints,
\[
 f(x)f(y)=\int_{u\le \min(x,y)} df(u)
                 \int_{v\ge \max(x,y)} (-df(v)).
\]
Fubini on this bounded support gives
\[
 \int f(x)f(y)\,d\nu
   =\int_{u\le v}D([u,v])\,df(u)(-df(v))\le f(0)^2 D(I).
\]
Indeed the only positive weights have $u<0<v$, with total weight $f(0)^2$;
all other terms are nonpositive by the nonnegativity of $D$. For positive weights
we used monotonicity. This proves (P2), without any sign hypothesis on the
pointwise pair deficit.

Fix $0<d<1/3$, take $b^{1-d}\le m\le 4b^{1-d}$ and put $\eta=b^{3d/4}w$.
Suppose the block estimate is
\[
 \mathbb E e_2(\Im G(i\eta))\le (\pi p_0 n)^2/2-c n b/\eta \tag{P3}
\]
for an absolute $c>0$. From (P2),
\[
 D(I)\ge 2c n b\eta-8\pi (p_0 n)^2\eta^3/w
       \ge c m b^{1+3d/4}, \tag{P4}
\]
for sufficiently small $b$, since $n\eta^2/(bw)=m b^{3d/2-1}\le4b^{d/2}$.
Let $\mu=\mathbb E N_I$. For $p_0m\le 1/2$, $\mu\le p_0m$ implies
$\mu-\mu^2\le p_0m-(p_0m)^2$, so $\operatorname{Var}N_I\le p_0m-D(I)$.
For the stronger comparison to the actual mean, use the density bound
$0\le p_0m-\mu\le [Cb^{3/2}+o_{n\to\infty}(1)]m$. Then
\[
 0\le (p_0m)^2-\mu^2\le [2p_0 Cb^{3/2}+o_{n\to\infty}(1)]m^2.
\]
Since $5/2-d>1+3d/4$, (P4) and the exact identity
$\operatorname{Var}N_I=\mu+(p_0m)^2-\mu^2-D(I)$ imply
\[
 (1-p_0m)\mu\le \operatorname{Var}N_I
   \le \mu-c' m b^{1+3d/4}, \qquad c'=c/2, \tag{P5}
\]
for sufficiently small fixed $b$ and then sufficiently large $n$. The lower bound
uses only $N_I^2\ge N_I$. In particular the variance divided by $p_0m$ is bounded
below by $1-O(b^{1-d})$ in the lower limit in $n$. If (P3) is known with an
$o(n^2)$ error at fixed $b$, one can first halve $c$ to absorb that error, since
$n\eta\le 4b^{1-d/4}$. The same proof works if either endpoint of the
allowed $m$ range is multiplied by a fixed positive factor and (P3) holds in
the adjusted range. In particular, no particular rounding of the block sizes is
required. The density bound also gives the direct comparison
\[
 (1-O(b^{1-d})) p_0 m-o_{n\to\infty}(1)
  \le \operatorname{Var}N_I\le p_0m-c m b^{1+3d/4}.
\]
Here the upper inequality follows from (P4), not from an estimate on the density
difference. In replacing $p_0$ by $\rho_N(0)$ on the right, the loss
$O(b^{3/2})m$ is smaller than the gain since $3/2>1+3d/4$.

**Alternative alignment of the means.** Here is a convenient consequence of the one-tile
winding bound. Suppose the original size-$N$ matrix is cut into blocks by a
bounded number of splits at fixed $b,L$ and each split uses $O(1+\log N)$ tiles.
Let $\rho_{\rm cut}$ denote the expected density of this direct sum, normalized
by $N$, and $\rho_N$ that of the uncut matrix. For either matrix write the
Gaussian diagonal as the sum of an independent common scalar of variance $1/(2N)$
and a residual Gaussian vector. The latter has covariance
$\mathrm{Id}-\mathbf 1\mathbf 1^*/(2N)\ge\mathrm{Id}/2$, so it contains an
independent diagonal of variance $1/2$. Thus the residual normalized density is
bounded by $\sqrt 2 p_0$ by spectral averaging. Convolution with the scalar
Gaussian makes both original densities Lipschitz with constant $O(\sqrt N)$,
by the $L^1$ norm of the derivative of its density.

On the centered window of width $N^{-3/4}$, the expected counts differ by
$O_{b,L}(1+\log N)$, by the one-tile winding estimate at the two endpoints and
telescoping. After division by $N^{1/4}$ the comparison error vanishes, while
the difference between each averaged density and its value at zero is
$O(N^{-1/4})$. Consequently $\rho_{\rm cut}(0)-\rho_N(0)=o_{N\to\infty}(1)$.
For $w=L/(N\rho_N(0))=O_{b,L}(1/N)$, the sum of the sharp block means is therefore
$L+o_{N\to\infty}(1)$ by the same Lipschitz estimate. No uniformity in $L$ is
needed in this comparison.

## S. Singular tails and signed traces of a resolvent block

Fix $r\ge1$, $|B|\le 2r$, $E\in\mathbb R$, and $\eta>0$. Condition on
all matrix variables except the independent standard normal diagonals on
$B$, denoted by $X=\operatorname{diag}(x_i)_{i\in B}$. By Schur complementation,
\[
 T=\big[(H-E-i\eta)^{-1}\big]_{BB}=(X-A)^{-1},\qquad
 \operatorname{Im} A\ge \eta I.
\]
Indeed $A$ contains $(E+i\eta)I$, a Hermitian term, and the compression
through the coupling of the complementary resolvent, whose imaginary part
is nonnegative. The bounds below hold conditionally for **every** such $A$.
Write $S=T/r$, let $s_j=s_j(S)$ be its decreasing singular values (extended
by zeros), and let $S_{(K)}$ denote the remainder after removing the first
$K$ terms of any singular value decomposition. In particular $S_{(0)}=S$.
With $\|Y\|_q=(\mathbb E|Y|^q)^{1/q}$ for $q>0$, we claim
\[
 s_j\le (r\eta)^{-1},\qquad
 \mathbb P\{s_j>u\}\le \frac{(C/u)^j}{j!},\qquad
 \|s_j\|_q\le C_q/j\quad(j>q).                                      \tag{S1}
\]
For any deterministic diagonal $D$ of operator norm at most one,
\[
 \|\operatorname{Tr} D S_{(K)}\|_q\le C_{K,q}\qquad(0<q<K+1).          \tag{S2}
\]
No absolute values are taken inside the trace in (S2).

**Small singular values of the inverse pencil.** Put $T_t=(X-A-itI)^{-1}$
for $t\ge0$. Then $\|T_t\|\le(\eta+t)^{-1}$ by the imaginary part of the
quadratic form of its inverse, and $\operatorname{Im} T_t\ge t T_t^*T_t$.
With the other coordinates fixed, $(T_t)_{ii}=1/(x_i-a)$ for some $a$
in the open upper half-plane, by taking one more Schur complement.
Consequently
\[
 \left|\mathbb E_{x_i}(T_t)_{ii}\right|\le
 \int_0^\infty e^{-v^2/2}\,dv=\sqrt{\pi/2}.
\]
Here $1/(x_i-a)=i\int_0^\infty e^{-iv(x_i-a)}\,dv$, so the Gaussian
characteristic function gives the inequality. This bounds the mean of
the imaginary part as well.

If $s_j>u$, on a $j$-dimensional subspace $\|(X-A)v\|\le t\|v\|$ with
$t=1/(ru)$. Thus $s_j(T_t)\ge1/(2t)$ and
$\operatorname{Tr}\operatorname{Im}T_t\ge j/(4t)$. Resampling $x_i$
independently produces $S^{(i)}$ differing from $S$ by rank at most one.
Hence $s_{j-1}(S^{(i)})>u$ whenever $s_j>u$: intersect the space where
$S$ expands by more than $u$ with the kernel of the difference.
For $j=1$ read the resampled event as certain. Writing $P_j=\mathbb P(s_j>u)$,
$P_0=1$, we get
\[
 P_j\le \frac{4t}{j}\sum_{i\in B}\mathbb E\big[(\operatorname{Im} T_t)_{ii}
               \mathbf1_{\{s_{j-1}(S^{(i)})>u\}}\big]
 \le \frac{C}{ju} P_{j-1}
\]
by integrating the old $x_i$ first. This proves the tail bound in (S1).
Integrating $\min(1,(Ce/(ju))^j)$ against $q u^{q-1}du$ proves its
moment bound, since $j/(j-q)$ is bounded for integers $j>q$ at fixed $q$.

**The regular part.** Write $U=T_{1/r}/r$ and $Y=\operatorname{Tr}\operatorname{Im}U$.
We have $\|U\|\le1$, so resampling any $x_i$ changes $Y$ by at most two
by the rank bound. With $Y^{(i)}$ the resampled version and $k\ge0$ an integer,
\[
 \mathbb E Y^{k+1}\le\sum_{i\in B}\mathbb E\big[(\operatorname{Im} U)_{ii}
                 (Y^{(i)}+2)^k\big]\le C\mathbb E(Y+2)^k.
\]
The same one-coordinate estimate and induction bound all moments of $Y$.

First take $D$ real. Set $Z=\operatorname{Tr}D U$,
$Z_* = \operatorname{Tr}(D T_{1/\sqrt r})/r$. The conditional mean of
$Z_*$ is bounded by the one-coordinate estimate. Each diagonal resampling
changes $Z_*$ by at most $2/\sqrt r$ by the rank and norm bounds. Thus
$\|Z_*\|_k\le C_k$ for each fixed positive integer $k$: the martingale
revealing the $x_i$ has differences of magnitude at most $2/\sqrt r$,
so the real and imaginary parts have bounded sub-Gaussian tails about
their means by the bounded-differences inequality.

Now shift every Gaussian integration line in $\mathbb E Z^k$ to
$\mathbb R-ih$, $h=r^{-1/2}-r^{-1}$. In the intervening strips the
inverse has norm at most $r$ since the imaginary part of its pencil is
at most $-I/r$. Thus the integrand is holomorphic there, the polynomial
factor in the resolvent is bounded for fixed $r$, and Gaussian decay
removes the vertical sides one variable at a time. This gives
\[
 |\mathbb E Z^k|=
 \left|\mathbb E\left[e^{ih\sum_{i\in B} x_i+|B|h^2/2} Z_*^k\right]\right|
 \le e\,\mathbb E |Z_*|^k\le C_k.                                      \tag{S3}
\]
Crucially $|\operatorname{Im} Z|\le Y$. For even $k\ge2$, expanding the
real part of $(x+iy)^k$ and using Young's inequality yields
$x^k\le \operatorname{Re}(x+iy)^k+x^k/2+C_k |y|^k$ for real $x,y$.
Taking expectations and using (S3) now bounds $\|Z\|_k$. This proves all
finite absolute moment bounds for $\operatorname{Tr}D U$, also for complex
$D$ by splitting its diagonal into real and imaginary parts.

**Removing the cutoff.** Since $\operatorname{Im} S\ge0$,
$\|(I-iS)^{-1}\|\le1$. Thus $U=S(I-iS)^{-1}$ has singular values at most
$\min(1,s_j)$. It follows from (S1) that $\|U\|_{\rm HS}$ has all finite
moments, and $\|S_{(K)}\|_{\rm HS}$ has moments of each order $q<K+1$.
Indeed, for the tail after any integer $J>\max(q,2)$, use the triangle
inequality in $L^{p/2}$ with $p=\max(q,2)$ to sum $\|s_j\|_p^2\le C_p/j^2$
for $j>J$. The finitely many earlier terms are controlled separately.
If $P$ projects on the first $K$ left singular vectors (or all available),
$U=S+iSU$ gives
\[
 S_{(K)}-U=-P U-i S_{(K)} U.
\]
The absolute trace against $D$ of the right side is at most
$K+\|S_{(K)}\|_{\rm HS}\|U\|_{\rm HS}$. Applying Hölder with a slightly
larger moment $q'\in(q,K+1)$ on the first norm proves (S2).

## W. A uniform winding estimate for adding one tile

Let $B=B_1\sqcup B_2$ be the support of a tile, with $|B_i|\le r$.
Write $H_0=H$, $H_1=H+V$, where $V$ is independent of $H$, zero outside
$B_1\times B_2$ and its adjoint, and Hermitian. Put $X=rV_{BB}$.
The entries of $X$ from $B_1$ to $B_2$ are independent circular complex
Gaussians of mean zero, with variances admitting a representation
\[
 q_{ij}=b^2\sum_\nu c_\nu f_\nu(i)g_\nu(j),\qquad
 |f_\nu|,|g_\nu|\le 1,\qquad \sum_\nu\sqrt{|c_\nu|}\le C,\quad b\le1.
\]
Take real coefficients and functions, and extend $q$ symmetrically and by
zero elsewhere. Denote $G_a=(H_a-z)^{-1}$ for $z=E+i\eta$, $\eta>0$.
For each fixed $k\ge1$ we claim, uniformly,
\[
 \|\operatorname{Im} L(z)\|_k+\|\eta\operatorname{Tr}(G_1-G_0)\|_k\le C_k,
 \qquad L(z)=\operatorname{Tr}\log(H_1-z)-\operatorname{Tr}\log(H_0-z),   \tag{W1}
\]
with principal logarithms. Hence the change in an interval count, sharp or
convolved with a Poisson kernel, also has bounded $k$-th moment.

We use the estimates of S on $S=(G_0)_{BB}/r$, writing $s_j$ for its
decreasing singular values and $S_{(K)}$ for the remainder after removing
the first $K$ terms of a singular value decomposition. Specifically,
$\mathbb E s_1^{1/2}\le C$ and, for $K>6k$ fixed,
\[
 \Big\|\sum_{j>K}s_j^{3/2}\Big\|_{4k}
 +\sup_{F\ \mathrm{diagonal},\ \|F\|\le1}
    \|\operatorname{Tr}F S_{(K)}\|_{2k}\le C_{k,K},                    \tag{W2}
\]
where $F$ is deterministic and $\|F\|$ denotes operator norm. The first
term follows by summing $\|s_j\|_{6k}^{3/2}\le C_k j^{-3/2}$. Empty
remainders are zero.

**Second moment of a determinant.** Condition on $H$ and consider
$p(t)=\det(I+tXS)$, $t\in\mathbb C$. Let $Y$ have independent circular
complex Gaussian entries with variances $q_{ij}$ (no symmetry constraint),
and independently let $D$ be diagonal, given by independent standard
circular complex Gaussians $\xi_\nu$ of variance one via
\[
 D_i=b\sum_\nu \sqrt{|c_\nu|} f_\nu(i)\xi_\nu\quad(i\in B_1),\qquad
 D_j=-b\sum_\nu \operatorname{sgn}(c_\nu)\sqrt{|c_\nu|}
                 g_\nu(j)\overline{\xi_\nu}\quad(j\in B_2).
\]
The sums converge absolutely almost surely and in all finite moments;
$\mathbb E D_i D_j=-q_{ij}$. Wick expansion gives
\[
 \mathbb E_X|p(t)|^2
 =\mathbb E_Y\big|\mathbb E_D\det(I+t(D+Y)S)\big|^2
 \le\mathbb E_{Y,D}|\det(I+t(D+Y)S)|^2.                             \tag{W3}
\]
Indeed, expand in rows, selecting in each active row $i$ the term
$tX_{ij}S_{j,\cdot}$; repeated selected indices $j$ give zero. In the
product with the conjugate determinant, a pairing between factors has
covariance $\mathbb E X_{ij}\overline{X_{kl}}=q_{ij}\delta_{ik}\delta_{jl}$,
exactly that of $Y$. A pairing inside a determinant can only contract
$X_{ij}$ with $X_{ji}$. Swapping these two selected rows of $S$ gives
indices $i,j$ in their own rows, and changes the coefficient $q_{ij}$
to $-q_{ij}$, precisely the diagonal pairing of $D$. These disjoint swaps
are reversible for each pairing. Use independent copies of $D$ on the two
sides, with the second conjugated. This proves the identity.

Fix $D$, let $A=I+tDS$, $C'=tS$, and choose a constant $Q\ge\max q_{ij}$.
Then
\[
 \mathbb E_Y|\det(A+YC')|^2
 \le\int_0^\infty e^{-u}\det(A^*A+uQ(C')^*C')\,du.                 \tag{W4}
\]
In fact the row expansion has orthogonal distinct monomials in $Y$.
Their squared norms are products of variances, so replacing all variances
by $Q$ only increases the result. For each choice of $d-\ell$ rows of
$A$ and $\ell$ rows of $C'$, $d=|B|$, the squared determinant of these
stacked rows occurs with weight $\ell!Q^\ell$ from assigning the latter
rows to the unused positions. This is the right side by Cauchy–Binet
and $\int_0^\infty u^\ell e^{-u}du=\ell!$.

**Logarithmic control.** Let $F_\nu,J_\nu$ be the diagonal matrices of
$f_\nu,g_\nu$ respectively, extended by zero, and put $a_\nu=\sqrt{|c_\nu|}$,
\[
 U=\sum_\nu a_\nu |\xi_\nu|^2,\qquad
 T^2=\sum_\nu a_\nu\left(|\operatorname{Tr}F_\nu S_{(K)}|^2+
                  |\operatorname{Tr}J_\nu S_{(K)}|^2\right),\qquad
 R=\sum_{j>K}s_j^{3/2}.
\]
Thus $\mathbb E e^{\epsilon U}\le C$ for a fixed small $\epsilon>0$ by
Jensen with weights proportional to $a_\nu$, and
$\|D\|\le C\sqrt U$, $|\operatorname{Tr} D S_{(K)}|\le C T\sqrt U$.
For $|t|\le3$, apply Hadamard's inequality to the determinant in (W4)
in a right singular basis $v_j$ of $S$. Each diagonal entry is
\[
 1+2\operatorname{Re}\langle v_j,tDSv_j\rangle+
 |t|^2(\|DSv_j\|^2+uQ s_j^2).
\]
Its logarithm is at most $2\operatorname{Re}\langle v_j,tDSv_j\rangle+C((\sqrt U+\sqrt u)s_j)^{3/2}$: for $(\sqrt U+\sqrt u)s_j\le1$ use
$\log(1+x)\le x$, and otherwise bound both the logarithm from above
and the absolute linear term by $C(\sqrt U+\sqrt u)s_j$.
Apply this only to $j>K$. The first $K$ factors have product bounded by
$C_K(1+s_1)^{2K}(1+U+u)^K$. The remaining product is bounded by
\[
 \exp\{C T\sqrt U+C R(U^{3/4}+u^{3/4})\}
 \le\exp\{\epsilon U/2+u/2+C_\epsilon(T^2+R^4)\}.
\]
Consequently (W3)–(W4) bound $\mathbb E_X |p(t)|^2$ by
$A_0=C_K(1+s_1)^{2K}\exp(C_K(T^2+R^4))\ge1$. For
$M=\sup_{|t|\le2}|p(t)|\ge1$, Cauchy's formula on radius 3 and
Cauchy–Schwarz give $\mathbb E_X M^2\le9A_0$. Thus the conditional
probability that $\log M>\tfrac12\log(9A_0)+v$ is at most $e^{-2v}$ for
$v\ge0$. By (W2) and the summability of $a_\nu$, $\|\log A_0\|_k\le C_k$
and hence $\|\log M\|_k\le C_k$.

**Phase and derivative.** For real $t\in[0,1]$, the determinant quotient
$\det(H+tV-z)/\det(H-z)=p(t)$ never vanishes. Its continuous argument
starting at zero ends at $\operatorname{Im}L(z)$ by continuity of the
trace logarithm. The polynomial $h(t)=(p(t)+\overline{p(\bar t)})/2$ has
$h(0)=1$ and supremum at most $M$ on radius 2. Jensen's formula bounds
its number of zeros in the unit disk including the boundary by
$\log M/\log 2$. Between consecutive zeros of the real part on the
segment, the net argument change is at most $\pi$. This proves the first
bound in (W1). Since $L$ is analytic, $|\operatorname{Tr}(G_1-G_0)|=|L'(z)|=|\nabla\operatorname{Im}L(z)|$. Differentiating the Poisson
formula on the disk of radius $\eta/2$ gives $\eta |L'(z)|$ at most four
times the circular average of $|\operatorname{Im}L|$. Minkowski gives
the other bound. Taking differences of phases at the two endpoints and
dividing by $\pi$ gives the Poisson-smoothed count change up to sign;
letting $\eta\downarrow0$ and applying Fatou gives the sharp assertion,
since deterministic endpoints are almost surely not eigenvalues.

## E. Endpoint comparison at small tile scales

Use the notation of W, with $S_a=(G_a)_{BB}/r$, $m_a=\operatorname{Tr}\operatorname{Im}S_a$
for $a=0,1$ and $y=\eta r$. Here $\operatorname{Im}T=(T-T^*)/(2i)$.
We use the local fractional estimate at both endpoints of the matrix change:
for some fixed $s,\kappa>0$,
\[
 \mathbb E m_a^s\le C y^\kappa\quad(0<y\le1).                         \tag{E1}
\]
Only energies in its range of validity are considered. The assertion for
$B$ follows from that on its two component intervals by adding the masses
and rescaling: a component of length $l\le r$ contributes at most
$C(l/r)^s(\eta l)^\kappa\le C y^\kappa$ to the power-moment bound.
As in S, subscripts $k$ on norms of scalar random variables denote $L^k$.

Write $P$ for coordinate restriction to $B$, $U=X/b$, and set
\[
 F=\frac{\eta}{r}P G_0G_1P^*,\qquad Y=\eta\operatorname{Tr}(G_1-G_0).
\]
Then
\[
 Y=-b\operatorname{Tr}UF,\qquad \|F\|_*\le\sqrt{m_0m_1},             \tag{E2}
\]
where the star denotes trace norm. The first identity uses
$G_1-G_0=-G_1VG_0$ and cyclicity, and the second uses the Hilbert–Schmidt
product inequality and $\eta G_a^*G_a=\operatorname{Im}G_a$.
We will show that, for every finite $k\ge1$, there exists $d_k>0$ with
\[
 \|Y\|_k\le C_k\min(1,y^{d_k}).                                    \tag{E3}
\]
The constant bound is (W1). A direct norm bound on $U$ in (E2) would
lose a power of the tile size. Instead we integrate by parts **only in
$U$**, using (E1) to localize at the endpoints, not along the path.

**Derivatives.** Write $U=\sum_l\xi_l A_l$, with $\xi_l$ independent
real standard normals, independent of $H_0$. For each edge $ij$ of the tile
use the two matrices
\[
 \frac{\sqrt{q_{ij}}}{b\sqrt{2}}(e_{ij}+e_{ji}),\qquad
 \frac{\sqrt{q_{ij}}}{b\sqrt{2}}i(e_{ij}-e_{ji}),
\]
where $e_{ij}$ are matrix units. Since $q_{ij}\le Cb^2$, these are
bounded multiples of members of a Hilbert–Schmidt orthonormal basis.
Writing $|\cdot|_2$ for Hilbert–Schmidt norm, we have
\[
 \sum_l|\operatorname{Tr}A_l T|^2\le C |T|_2^2,\qquad
 \sum_l|T A_l R|_2^2\le C |T|_2^2|R|_2^2.
\]
The second inequality follows by completing the basis and evaluating
the resulting sum in matrix units. Put $S=S_1$, $M=\operatorname{Im}S$.
Differentiating in these real Gaussian coordinates gives
\[
 dS=-b S\,dU\, S,\quad dF=-bF\,dU\, S,\qquad
 dM=-b(S\,dU\, M+M\,dU\, S^*).
\]
In particular $|\nabla m_1|\le C b |S|_2 m_1$ by $M\ge0$.
For the diagonal matrices $F_\nu,J_\nu$ of W define
\[
 Z^2=\sum_\nu |c_\nu|\left(|\operatorname{Tr} F_\nu S|^2+
                                  |\operatorname{Tr} J_\nu S|^2\right).
\]
Both $|S|_2$ and $Z$ have uniformly bounded moments of order $1/2$.
Indeed, a fixed number $K>6$ of leading singular terms contributes at
most $C K s_1(S)$ to either, and the remainder has bounded second moment
by (S1)–(S2), the Hilbert–Schmidt tail estimate in S, and
$\sum_\nu |c_\nu|\le C$. The gradients of $|S|_2$ and $Z$
are bounded by $C b |S|_2^2$: for each trace use
$|\nabla\operatorname{Tr}D S|\le C b|S D S|_2$ when $\|D\|\le1$.
All such norm derivatives are needed only away from zero.

**Gaussian estimate.** Let $0<\tau\le1\le R$ and let $\chi$ be a smooth
function valued in $[0,1]$, equal to one on $[0,1]$ and zero on $[2,\infty)$.
Set
\[
 \psi=\chi(m_0/\tau)\chi(m_1/\tau)\chi(|S|_2/R)\chi(Z/R),\qquad
 u_l=\psi\operatorname{Tr} A_l F.
\]
On the support of $\psi$ and its derivatives we have
$|\nabla\psi|\le C b R$, $\|F\|_*\le 2\tau$ and $|S|_2,Z\le 2R$.
In bounding the derivative of $\chi(m_1/\tau)$ we used the factor $m_1$
in the gradient bound, and $m_0$ is independent of $U$. It follows that
\[
 \sum_l|u_l|^2\le C\tau^2,\qquad
 \sum_{l,h}|\partial_h u_l|^2\le C b^2 R^2\tau^2.
\]
Indeed $\sum_h|\partial_hF|_2^2\le C b^2|F|_2^2 |S|_2^2$ by the second
basis estimate, and the first one applies to $F$ and each $\partial_hF$.
The contracted derivative $\sum_l\partial_l u_l$ also has absolute value
at most $C b R\tau$. For the derivative of $\psi$ use Cauchy–Schwarz;
for the remaining term the identity is
\[
 \sum_l\operatorname{Tr}A_l F A_l S
 =\sum_{i\in B_1,j\in B_2}\frac{q_{ij}}{b^2}
       (F_{ii}S_{jj}+F_{jj}S_{ii}).
\]
Its absolute value is at most $C\|F\|_* Z$ by the separated variance
representation and Cauchy–Schwarz in $\nu$. Thus no dimension factor arises.

For $\delta u=\sum_l(\xi_l u_l-\partial_l u_l)$, two Gaussian integrations
by parts give
\[
 \mathbb E|\delta u|^2=\mathbb E\sum_l|u_l|^2+
 \mathbb E\sum_{l,h}\partial_h u_l\,\overline{\partial_l u_h}
 \le C\tau^2(1+b^2R^2).
\]
These differentiations are legitimate at fixed dimension and $\eta>0$ by
the resolvent bound and smooth cutoffs constant near zero. Combining with
the contracted derivative and (E2) gives $\|\psi Y\|_2\le C b\tau(1+bR)$.
For $y\le1$ take $\theta=\min(1/4,\kappa/(4s))$, $R=y^{-\theta}$,
$\tau=y^{2\theta}$. Then $\|\psi Y\|_2\le C y^\theta$, whereas
$\mathbb P(\psi\ne1)\le C(y^{\kappa/2}+y^{\theta/2})$ by (E1) and the
half-moment bounds. Cauchy–Schwarz using (W1) gives a positive-power
$L^1$ bound for $Y$. Interpolation with (W1) at order $2k$ proves (E3).

For an interval $I$ of length $w$ write $N_I^\eta(H)$ for the count
smoothed by the Poisson kernel of scale $\eta$. Integrating (E3) over $I$
and using the phase bound of W separately yields
\[
 \|N_I^\eta(H_1)-N_I^\eta(H_0)\|_k
 \le C_k\min\{1,(w/\eta)(\eta r)^{d_k}\},                         \tag{E4}
\]
for $\eta r\le1$; for $\eta r>1$ this also holds using the uniform bound
on $Y$. The centered difference costs at most a further factor two.

## I. Interpolation of the variance, averaged over endpoints

With the notation of W put $H_t=H_0+\sqrt t\,V$ for $0\le t\le1$.
Suppose the estimates of S hold uniformly on this path. Let $u<v$ lie in
$[-3w,3w]$ with joint probability density at most $C/(\gamma w^2)$,
$0<\gamma\le1$. Translation of this entire range is harmless. Write
$\langle\cdot\rangle$ for endpoint averaging, distinct from matrix
expectation $\mathbb E$. Allow $\eta=\eta(u,v)\in[\eta_0/2,2\eta_0]$
with $0<\eta_0\le w$. For the smoothed count $A_t=N_{[u,v]}^\eta(H_t)$ set
$M_k=\sup_{t,u,v}\|A_t-\mathbb E A_t\|_k$ over the path and the endpoint
support. For every $0<\epsilon<1$ and some finite $Q=Q(\epsilon)$ we have
\[
 \left\langle |\operatorname{Var}A_1-\operatorname{Var}A_0|\right\rangle
 \le C_\epsilon b^2\left(\gamma^{-1}+
             \max(1,(\eta_0r)^{-\epsilon})M_Q+r^{-1}M_4^2\right).       \tag{I1}
\]
In particular the cost $\gamma^{-1}$ does not multiply any count moment.
All constants may depend on the fixed density and variance-profile bounds,
but not on $r,\gamma,w$ or the matrix dimension.

**Mixed singular values.** At any one spectral parameter $z=x+i\eta$ let
$G=(H_t-z)^{-1}$, $S=G_{BB}/r$, with singular values $s_1\ge s_2\ge\cdots$.
For $a\ge d\ge1$ we have
\[
 \mathbb P(s_1>a,\ s_2>d)\le C/(ad).                                \tag{I2}
\]
Indeed write $G_{BB}=(D-C)^{-1}$ by the Schur complement, with $D$ the
independent Gaussian diagonal in $B$ and $\operatorname{Im} C\ge\eta I$.
On $s_1>a$ put $h=1/(ar)$; the least singular value of $D-C-ihI$ is at
most $2h$. Thus $T=(D-C-ihI)^{-1}$ satisfies
$\operatorname{Tr}\operatorname{Im}T\ge h\operatorname{Tr}T^*T\ge ar/4$.
On $s_2>d$, after replacing any one $D_i$ by an independent copy the
largest scaled singular value is still $>d$, since the inverse changes by
rank at most one. Bound the joint indicator by $4/(ar)$ times the sum of
$\operatorname{Im}T_{ii}$ times this resampled indicator for each $i$.
Condition on all variables except the original $D_i$. Its integral of
$\operatorname{Im}T_{ii}$ is at most $\pi p_0$ by scalar spectral averaging,
$p_0=(2\pi)^{-1/2}$. The resampled event has probability at most $C/d$
by the same one-point estimate. This proves (I2) as $|B|\le2r$.
In particular $\mathbb E(s_1s_2)^p\le C_p$ for $0<p<1$, by summing over
dyadic ranges of $s_1,s_2\ge1$ and using the one-point estimate otherwise.

For deterministic diagonal contractions $D_1,D_2$ consider
\[
 B(S)=\operatorname{Tr}(D_1 S)\operatorname{Tr}(D_2 S)
                   -\operatorname{Tr}(D_1 S D_2 S).
\]
We claim $\|B(S)\|_{1+e}\le C_\epsilon\max(1,(\eta r)^{-\epsilon})$
for $e=\epsilon/10$. Split off the first $K$ singular terms of $S$ and
call the remainder $R$. Put
$Z=|R|_2+|\operatorname{Tr}D_1 R|+|\operatorname{Tr}D_2 R|$,
using Hilbert–Schmidt norm. Choose $K$ so large that $\|Z\|_{10/e}\le C_e$
by S. In expanding $B(S)$, the contribution of a rank-one term paired with
itself is zero. All other contributions are bounded in sum by
$C_K(s_1s_2+s_1 Z+Z^2)$ using Hilbert–Schmidt Cauchy–Schwarz. Since
$s_j\le(\eta r)^{-1}$, the first term to power $1+e$ costs at most
$\max(1,(\eta r)^{-4e})\mathbb E(s_1s_2)^{1-e}$ in expectation. For
$s_1Z$ use Hölder with exponents $1+e,(1+e)/e$ after taking power
$1+e$, bounding $\mathbb E s_1^{(1+e)^2}$ by
$C_e\max(1,(\eta r)^{-4e})$ in the same way. This proves the claim.

**Heat derivative.** For $i\in B_1,j\in B_2$ write $\partial_{ij}$ and
$\partial_{ji}$ for the complex entry derivatives, so that their product
is one quarter the two-dimensional Laplacian in $H_{ij}$. Write $\partial_{ii}$
for the real diagonal derivative. Use the operator
$\mathcal D_{ij}=\partial_{ij}\partial_{ji}-\partial_{ii}\partial_{jj}$.
With $A=A_t$, $A^\circ=A-\mathbb E A$, the heat equation for Gaussian
convolution and two diagonal integrations by parts give
\[
 \frac{d}{dt}\operatorname{Var}A=
 \sum_{i\in B_1,j\in B_2}\frac{q_{ij}}{r^2}\mathbb E\mathcal D_{ij}(A^\circ)^2
 +\mathbb E\left[(A^\circ)^2\sum_{i\in B_1,j\in B_2}
                     \frac{q_{ij}}{r^2}H_{ii}H_{jj}\right].             \tag{I3}
\]
The centering constant is held fixed in entry derivatives; its time
derivative drops out. At fixed dimension and positive $\eta$ all
derivatives used are bounded, justifying also integration to $t=0$.
The last sum inside expectation has $L^2$ norm at most $C b^2/r$ by
orthogonality. This gives the last term of (I1).

Let $G_x=(H_t-x-i\eta)^{-1}$, $D_x=\operatorname{Im}(G_x)_{BB}/r$,
$S_x=(G_x)_{BB}/r$. Denote the principal minor on $i,j$ by $[\cdot]_{ij}$
(in this section this means its determinant). By differentiating
$A=\pi^{-1}\operatorname{Im}\operatorname{Tr}(\log(H_t-u-i\eta)-\log(H_t-v-i\eta))$ one obtains
\[
 r^{-2}\mathcal D_{ij}(A^\circ)^2
 =-\frac{2A^\circ}{\pi}\operatorname{Im}([S_u]_{ij}-[S_v]_{ij})
   -\frac{2}{\pi^2}[D_u-D_v]_{ij}.                                  \tag{I4}
\]
Indeed the entry gradient on the tile is $r(D_u-D_v)/\pi$ transposed,
while the mixed second derivative of the trace logarithm in directions
$X,Y$ equals $-\operatorname{Tr}(G_x X G_x Y)$. In the first term of
(I4) the sum of $q_{ij}[S_x]_{ij}$ is a linear combination of $B(S_x)$
with coefficient absolute sum at most $C b^2$, by the separated variance
representation, taking diagonal contractions supported respectively on
$B_1,B_2$. Thus Hölder with $Q=(1+e)/e$ gives the middle term of (I1).

**Two endpoints.** For positive semidefinite $D,F$ write
$e_2(D)=\sum_{i<j}[D]_{ij}$ and
$\mathcal B(D,F)=\operatorname{Tr}D\operatorname{Tr}F-\operatorname{Tr}(DF)$.
This bilinear form is nonnegative and increasing in either positive
argument, also on each principal two-dimensional subspace. Consequently
\[
 \sum_{i\in B_1,j\in B_2}q_{ij}|[D_u-D_v]_{ij}|
 \le C b^2(e_2(D_u)+e_2(D_v)+\mathcal B(D_u,D_v)).
\]
For each single energy $\mathbb E e_2(D_x)\le C$ by (B1) summed over at
most $2r^2$ pairs, each with the factor $r^{-2}$. This also applies to
$D_* = \operatorname{Im}(H_t-iw)^{-1}_{BB}/r$.
To bound the cross term, first replace each $\eta$ by $\eta_0$, at cost
at most two per factor by scalar Poisson comparison. Then
\[
 \int_{-3w}^{3w} \operatorname{Im}(H_t-x-i\eta_0)^{-1}_{BB}\,dx/r
 \le C w D_* .
\]
Indeed on the spectral variable $|\lambda|\le6w$ the scalar integral is
at most $\pi$; outside, it is at most $24w\eta_0/\lambda^2$. Bilinearity
and the joint density bound now give
$\langle\mathcal B(D_u,D_v)\rangle\le C\gamma^{-1}e_2(D_*)$.
This controls the last term of (I4) without a separated-energy correlation
assumption. Applying these bounds in (I3) and integrating proves (I1).

## J. Bisection, width averages and the order of limits

Fix $0<d\le1/40$ sufficiently small for (P3). All bisections use the original
period $N$ in the variance profile. A node consists of $n$ consecutive sites;
it is either the full matrix on those sites or, when specified, an intermediate
matrix in joining its two halves as in A. For a window $I$ of width $w$ put
$m=nw$. Write $X_I$ for the centered count, $V(I)$ for its variance, and
$X_I^s,V^s(I)$ for their analogues after smoothing the indicator with the
Poisson probability kernel of width $\eta=b^6 w$. This smoothing is unrelated
to the one in (P3). Let $\ell=1+\log(1/b)$.

### Moment bounds and removal of smoothing

For any fixed $q\ge2$, near the origin,
\[
 \|X_I^s\|_{L^q}\le C_q\ell\sqrt{1+m}.                         \tag{J1}
\]
Indeed for $m\le1$ this follows by the factorial moments in B at all centers
and Jensen's inequality for the Poisson average. At a split, the change of
$X_I^s$ on one tile at distance scale $r$, even if only partially added, has
$L^q$ norm at most $C_q\min(1,b^{-6}(\eta r)^{\kappa_q})$ by (E4),
where $\kappa_q=d_q>0$ in that estimate. Thus the total centered change has norm at most
$C_q(\ell+\log(1+m))$: sum a geometric series below $\eta r=b^{6/\kappa_q}$,
then count dyadic scales up to $r\lesssim n$. This uses only intervals
sufficiently close to zero to apply E on the integration range.

Bisect until $m\le1$, representing the centered count by the sum of the
centered leaf counts and all centered joining errors. Couple everything
by independent entries on the original sites. At each fixed depth these
terms on distinct nodes are independent, so the norm of their sum is at
most $C_q$ times the square root of the sum of their squared norms. For
example for even integer $q$, expand the moment: singleton indices vanish
and for each multiplicity $k\ge2$ use $\sum a_i^k\le(\sum a_i^2)^{k/2}$
on the individual norms. Larger even moments suffice for other $q$.
At depth $j$ there are at most $2^j$ nodes of mass at most $m2^{-j}+w$.
For $w\le1/2$ and $m>1$ the sum of the norm bounds over depths is at most
\[
 C_q\sum_{j=0}^{\lceil\log_2(2m)\rceil}2^{j/2}
       (\ell+\log(2+m2^{-j}))\le C'_q\ell\sqrt m,
\]
by summing backwards. This proves (J1), also for partially joined nodes.

In what follows take $N\to\infty$, $w\to0$, centers tending to zero, and
$m$ bounded by any fixed $M_0$, allowed to depend on $b$. Constants outside
$o(1)$ terms will be independent of $M_0$. Then
\[
 \sqrt{V(I)}\le(C\ell+o(1))\sqrt m,\qquad
 |V(I)-V^s(I)|\le(C b^3\ell^2+o(1))m.                            \tag{J2}
\]
To verify this, take $F$ the supremum over such sequences of the upper
limits of $\|X_I\|_{L^2}/\sqrt m$. It is finite by B, which gives the crude
bound $C\sqrt{1+M_0}$ even away from zero. By (J1) and B the smoothed
version of $F$ is at most $C\ell$ (use B directly when $m\le1$).
$X_I-X_{I+u}$ is the difference of two centered counts of widths
$\min(w,|u|)$. For $|u|\le\sqrt w$ their standardized norms are at most
$F+o(1)$, uniformly by the definition using sequences. The remaining
Poisson mass tends to zero, so its contribution after standardization
vanishes by the crude bound. Minkowski's inequality gives
\[
 \limsup \frac{\|X_I-X_I^s\|_{L^2}}{\sqrt m}
 \le 2F\int_{\mathbb R}\frac{\sqrt{b^6|v|}}{\pi(1+v^2)}\,dv
 =2\sqrt2\,b^3 F.
\]
Absorb this term in $F\le C\ell+2\sqrt2\,b^3 F$ and use the difference
of squares. This proves (J2).

A translation of either type of window by $O(w)$ changes its variance by
$o(1)$: translating all $n$ independent Gaussian diagonals by $h=O(w)$
gives a likelihood ratio whose difference from one has $L^2$ norm
$(e^{n h^2}-1)^{1/2}=o(1)$. Apply Cauchy–Schwarz to the first two raw
moments, using B for the fourth moment. Thus we can insert a common
uniform center in $[-w,w]$ when averaging variances, then return to zero.
All averages below are averages of variances, not variances with a random center.

### Cost of comparing one split

Let $a$ vary in $[7/8,9/8]$ with probability density bounded by $1/\gamma$,
$0<\gamma\le1$, and average over widths $aw$ and the independent center
above. The two endpoints have joint density at most $C/(\gamma w^2)$
inside $[-3w,3w]^2$ and the smoothing scale is $a\eta$. At each split the
absolute difference of averaged smoothed variances before and after the join
is at most
\[
 C_d b^{2-d/8}\big[(1+m)^{3/5}+\gamma^{-1}(1+m)^{1/10}\big]+o(1). \tag{J3}
\]
To see this, choose $K$ fixed with $K\kappa_2>10$. For $\eta r<b^K$ sum
the $L^2$ changes as in (J1), bounding variance differences by the change
times the sum of centered norms. This costs at most
$C b^4\ell\sqrt{1+m}$. For $\eta r\ge b^K$ apply (I1) with (J1), obtaining
per tile, for any sufficiently small $\epsilon>0$,
\[
 C_\epsilon b^2\big[\gamma^{-1}+b^{-K\epsilon}\ell\sqrt{1+m}
                         +r^{-1}\ell^2(1+m)\big].
\]
There are at most $C_K(\ell+\log(1+m))$ such tiles and their minimum $r$
tends to infinity when present. Hence the last term disappears at fixed
$b,M_0$. Take $K\epsilon<d/16$ and absorb logarithms using
$\ell^2\le C_d b^{-d/16}$ and $\log(1+m)\le C(1+m)^{1/10}$, proving (J3).

Bisect according to the nominal width $w$, stopping at mass $\le3x$, for
fixed $x>0$ and initial $m>3x$. A child has mass within $w/2$ of half
its parent's, so leaves have masses in $[3x/2-w/2,3x]$. Keep this same
tree through the width average. For $0\le t<1$ the sum of $(1+m_j)^t$
over internal nodes of masses $m_j$ is at most $C_t(m/x)(1+x)^t$ for
small $w$. Indeed at depth $k$ an internal node requires $m2^{-k}+w>3x$
and there are at most $2^k$ nodes. Sum $2^k(1+m2^{-k}+w)^t$ over these
depths, a geometric bound. Before each join its two variances add by
independence. Sum (J3), and use (J2) only at the root and leaves. Translating
back to center zero, with $V_j(v)$ denoting the sharp variance at width $v$
on node $j$ and $V(v)$ that at the root, we get
\[
 \frac1m\left|\mathbb E_a\left[V(aw)-\sum_{j\ \mathrm{leaf}}V_j(aw)\right]\right|
 \le C_d b^{2-d/8}\frac{(1+x)^{3/5}+\gamma^{-1}(1+x)^{1/10}}x
          +C b^3\ell^2+o(1).                                        \tag{J4}
\]
Here $m$ is bounded below at fixed $b,x$ and the number of splits stays
bounded as $N\to\infty$. Thus all discarded terms vanish even for varying
trees; the displayed constants in (J4) do not grow with $M_0$.

### Two stages to recover sharp variances

Set $x_0=b^{1-d}$, $x_1=b^{-1/5}$, $h_b=b^{1+3d/4}$. First take any
full consecutive node with $x_1\le m\le4x_1$. Apply (J4) with $x=x_0$,
$\gamma=1/8$ and uniform $a$ on either $[7/8,1]$ or $[1,9/8]$. The right side is
$O_d(b^{1+7d/8}+b^3\ell^2)+o(1)$, negligible compared to $h_b$ for small
$b$ after the inner limit. All actual leaf masses $a m_j$ are in
$[x_0,4x_0]$ for large $N$. By (P5), summing these leaf bounds gives
\[
 (p_0-C x_0)m\mathbb E a-o(1)\le\mathbb E_a V(aw)
       \le(p_0-c h_b)m\mathbb E a+o(1).                             \tag{J5}
\]
For $v=aw$ write $D(v)$ for the centered window deficit defined in P,
$\mu(v)$ for its mean count. Since $\mu(v)=p_0 n v+O(b^{3/2}m)+o(1)$ by
(B5),
\[
 D(v)=\mu(v)-V(v)+(p_0nv)^2-\mu(v)^2
      =p_0nv-V(v)+O(b^{3/2}(1+4x_1)m)+o(1).
\]
The displayed error coefficient is $o_{b\downarrow0}(h_b)$. Monotonicity
from (P1) bounds $D(w)$ below by its average for $a\le1$ and above by
its average for $a\ge1$. Using (J5) and returning to variances thus gives
\[
 (p_0-C x_0)m-o(1)\le V(w)\le(p_0-c h_b)m+o(1)
            \qquad(x_1\le m\le4x_1).                               \tag{J6}
\]

Next take $m>3x_1$ and use (J4) with $x=x_1$, $\gamma=b^{1+2d}$, and
uniform $a$ on $[1-\gamma,1+\gamma]$. In the inner limit its bound is
\[
 O_d\left(b^{2-d/8+2/25}+b^{1+9/50-17d/8}+b^3\ell^2\right)
    =o_{b\downarrow0}(h_b)
\]
since $d\le1/40$. All actual leaf masses now belong to $[x_1,4x_1]$.
Use (J6) on them to obtain (J5) for this new average with $\mathbb E a=1$.
To remove it, for $0\le u\le\gamma w$ note that
\[
 |V(w+u)+V(w-u)-2V(w)|\le 2 V(u)+o(1).                            \tag{J7}
\]
Indeed divide $[0,w+u]$ into three pieces of lengths $u,w-u,u$.
The variance of the whole plus the variance of the middle minus the
variances of the first two and last two unions equals twice the covariance
of the end counts. Apply Cauchy–Schwarz and the translation estimate above,
uniform also for lengths $\le w$ shifted by $O(w)$. By (J2), $V(u)$ is at
most $C\ell^2\gamma m+o(1)$, negligible on the scale $h_b m$.
Symmetric averaging in (J7) therefore proves (J6) for $m>3x_1$ too,
with decreased $c>0$ and increased $C$ if needed.

Finally take $n=N$ and $w=L/(N\rho_N(0))$. By (B5) and B,
$p_0-Cb^{3/2}\le\rho_N(0)\le p_0$. For each sufficiently small fixed $b$
and each sufficiently large fixed $L$, $m=L/\rho_N(0)$ is bounded and
exceeds $3x_1$. Apply the extended (J6) and let $N\to\infty$ first. Its
bounds divided by $L$ then hold independently of $L$, and $b^{3/2}=o(h_b)$.
Taking the stipulated outer limits gives
\[
 0<1-C b^{1-d}\le\chi^-_2(b)\le\chi^+_2(b)
             \le 1-c b^{1+3d/4}<1
\]
for sufficiently small positive $b$. No limiting point process or exchange
of a large-window limit with a spectral integral was used.

Since this holds for every arbitrarily small fixed $d>0$, it also yields
$$
 \lim_{b\downarrow0}\frac{\log(1-\chi^\pm_2(b))}{\log b}=1
$$
for either sign, by taking logarithms first at fixed $d$ and then letting
$d$ decrease to zero. This logarithmic exponent does not identify the slope.
