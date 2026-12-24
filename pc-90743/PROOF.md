# Critical asymptotics on the rooted Bethe lattice

## Result and inputs

For the standard Gaussian model in the question, $t=2/(K\log K)$, for every sufficiently large fixed $K$ we obtain

$$
\mathop{\rm ess\,lim}_{E\uparrow E_c}\sqrt{E_c-E}\,(-\log\rho_{\rm typ}(E))
   = 2\pi\sqrt{\frac{\partial_s^2\lambda(1,E_c)}{-2\partial_E\lambda(1,E_c)}}\in(0,\infty).
\tag{1}
$$

Here $\lambda$ is specified below, with the fractional-moment convention $s$, not $s/2$. This implies both bounds of the question and gives the constant in Beyond (a). We also prove Beyond (b) in the last section. All estimates near the edge are uniform outside a single null set of energies. Constants may depend on $K$ unless large-$K$ dependence is discussed.

We use the following results of Aggarwal and Lopatto, *Mobility edge for the Anderson model on the Bethe lattice*, arXiv:2503.08949v1 (11 March 2025), referred to as AL: Theorem 1.3 for the spectral intervals, and Lemmas 2.5(6), 2.7(1), 2.10 and 2.11 for the real transfer criterion. We use the cited version as a preprint theorem, not any prediction about the critical behavior. Indeed the Gaussian meets Definition 1.1 with $L=20$ by direct differentiation; $\sqrt{2\pi}/4+1/20<2<20$, and at the two crossings of $1/8$ the absolute slope stays above $1/20$ on the required radius-$1/20$ neighborhoods. We work within $|E-E_1|<1/10$, $E_1=\sqrt{2\log(4\sqrt{2/\pi})}$. The upper edge lies in its interior. On this larger interval the Gaussian slope remains strictly negative and bounded away from zero, also after shifting the argument by up to $1/10$.

The main device is to extend real transfer eigenfunctions by **geometric** Poisson averaging. A nonnegative defect identity at $s=1$ continues to complex $s$. At the imaginary displacement where the transfer eigenvalue returns to $1/K$, this forces a half-period of spread on the log scale. A converse uses a test function cut to a single positive half-period.

## 1. Boundary laws

Use forward, root-of-subtree resolvents. At almost every fixed energy they have almost sure finite boundary values simultaneously at every vertex. Write $Z=tG$ for one such value, $Y=\Im Z$, $B=(V-E)/t$. The Schur complement gives

$$ Z=1/(B-\textstyle\sum_{j=1}^K Z_j), \tag{2} $$

where children are independent and independent of $B$. The denominator is nonzero almost surely by the independent Gaussian. Uniformly, $\Pr(|Z|>R)\le C/R$ by conditioning on the children. The event $Y=0$ has probability zero or one since its probability equals its $K$-th power. It has probability one on the pure-point side by spectral boundary values; it has probability zero on the absolutely continuous side. For the latter assertion, on the absolutely continuous interval the expected root measure has density $\mathbb E\Im G/\pi$ a.e. by Tonelli. This density is strictly positive a.e.: average the Poisson-smoothed measure first over $V_0$, obtaining the Gaussian convolved with a Cauchy kernel of scale $\eta+t^2\sum \Im G_j(E+i\eta)$ evaluated at $E+t^2\sum\Re G_j(E+i\eta)$. The expression is bounded and converges to a strictly positive value (also at scale zero). Integration against compactly supported continuous functions identifies the density by dominated convergence. This argument also works conditionally on the subtrees.

For $z=u+iy$ in the upper half-plane let $P_z$ be Cauchy law of center $u$, scale $y$, with point masses on the real boundary. It is harmonic measure; it is transported by real upper-half-plane Möbius maps and Cauchy scales add under independent summation. Consequently sampling $X$ from $P_Z$ produces a real solution of (2). Write $D= t/X$ and $d_E$ for its density; thus $D$ has the law of $V-E-t^2\sum 1/D_j$. Denote by $q_E$ the density of the real side variable $a=B-\sum_{j=1}^{K-1}X_j$.

Here are needed regularity details. In the norm $\|f\|_*=\|f\|_1+\|f\|_\infty$ put

$$ T_{n,E}(f)(v)=\int \rho(v+E+t^2\textstyle\sum 1/u_j)\prod_{j=1}^n f(u_j)\,du_j . $$

On probability densities the result has supremum at most $\|\rho\|_\infty$. Replacing a single factor by a zero-integral difference $h$ allows subtraction of the integrand's Gaussian with that shift omitted. The cost in $\|\cdot\|_*$ is at most

$$ C\int \min(1,t^2/|u|)|h(u)|\,du\le C t^2\log(1/t)\|h\|_* $$

for small $t$, by the derivative bound in both norms. This holds also for the Gaussian derivative. Thus $T_{K,E}$ is a contraction for large $K$; $d_E$ is unique. The map is continuously differentiable in $E,f$ on the affine space of integral one (a bounded multilinear integral in the density factors, with differentiable Gaussian translation). At $d_E$ its density derivative on directions of integral zero has norm $O(Kt^2\log(1/t))$. The implicit function theorem gives continuous differentiability and $\|\partial_E d_E\|_*\le C$. For $p_E=T_{K-1,E}(d_E)$ this proves

$$ q_E(a)=t p_E(ta),\qquad
 \|p_E-\rho(\cdot+E)\|_*+\|\partial_E p_E-\rho'(\cdot+E)\|_*\le C Kt^2\log(1/t). \tag{3} $$

Indeed one can omit the shifts one at a time at the same cost, since $d_E$ has bounded norm. These constants are independent of large $K$. In particular $p_E$ is bounded below on every fixed compact interval for all sufficiently large $K$, and $\partial_E p_E\le-c$ on $[-1/10,1/10]$.

For fixed $K$, $q_E$ is strictly positive with $q_E(a)+|q'_E(a)|\le C/(1+a^2)$, where the prime denotes spatial derivative. The same tail bound holds for the density of $D$. Indeed $1/D$ has density at most $C/u^2$ at $u\ne0$; in a convolution at a large argument some summand has magnitude at least that argument divided by the number of summands. Bound its density there and integrate the others, using the absolute Gaussian derivative instead of the Gaussian when needed. Also $d_E(v)\ge c/(1+v^2)$: on compact sets use the Gaussian and uniform tightness of shifts; at large arguments use one reciprocal summand (its density there is bounded below by $c/v^2$) with the rest in a fixed compact set. Thus the law of $X$ has density bounded above and below by positive constants relative to projective angle measure $dx/(1+x^2)$.

## 2. The projective transfer family

On the real projective circle put $r(x)=\sqrt{1+x^2}$,

$$ f_a(x)=1/(a-x),\qquad d_a(x)=r(x)/r(a-x),\qquad
 P_s h(x)=\int q_E(a)d_a(x)^s h(f_a(x))\,da . $$

The symbol $P_s$ with a moment subscript denotes this operator; $P_z$ with a spatial subscript in harmonic averages denotes Cauchy law. The angular Jacobian is $d_a^2$. At infinity $d_a=1$, $f_a=0$. For $s$ close to 1 the family on continuous functions is analytic in $s$, continuous in $E$, and its square is compact. We give details including uniform estimates used later.

For $0<p<2$ one has $\sup_x\int q_E(a)d_a(x)^p da<\infty$. For large $|x|$ split off $|a-x|<|x|/2$; its contribution is at most $C |x|^{p-2}\int_{|v|<|x|/2}r(v)^{-p}dv$, and elsewhere the ratio is bounded. This proof also works with $|q'_E|$. Taking a slightly larger moment gives uniform integrability and operator-norm analyticity near 1 (powers of $|\log d_a|$ are absorbed by nearby powers). Truncation in $a$ and (3) give continuity in $E$. After substituting $v=a-x$, the derivative at finite $x$ is bounded by $C\|h\|_\infty$ using the preceding estimates. For $g=P_s h$, $\|h\|_\infty\le1$, $P_s g(x)=g(0)+O(|x|^{-1/2})$ uniformly when $|s-1|\le1/4$. Indeed on $|a|\le |x|/2$ use $|f_a(x)|\le 2/|x|$ and $|d_a^s-1|\le C |a|/|x|$; on the rest use the preceding split and the tail bound. These estimates give a uniform positive Hölder exponent in chordal distance for $P_s^2 h$: for distance $\delta$ use the finite-coordinate Lipschitz bound when both magnitudes are at most $2\delta^{-1/4}$, and the infinity estimate otherwise (then both are $\gtrsim\delta^{-1/4}$ for small $\delta$). This proves compactness.

For real $s$, $P_s^2$ is strongly positive: from a finite point all open arcs are accessible in one step and infinity moves first to zero. By the compact positive-operator Perron theorem and simple-eigenvalue perturbation, the leading eigenvalue $\lambda(s,E)>0$ of $P_s$ is simple, with positive eigenfunction $h_s$, normalized by $h_s(0)=1$. Indeed apply the theorem to the square and use commutation. Both extend analytically in $s$ near 1 and continuously in $E$ there (one may use the rank-one contour projection of the square). On a compact energy neighborhood of the edge there is a common disk about 1, with $h_s$ uniformly bounded and bounded away from zero, and $\log h_s$ chosen real for real $s$. These functions are uniformly Hölder in space by the square estimate. We shrink the disk as needed below.

Let $Jx=1/x$, also writing $J$ for composition. Since $f_a^{-1}=J f_a J$, angle-measure transposition gives $P_s^{\rm tr}=J P_{2-s} J$. Pairing positive eigenvectors proves $\lambda(s,E)=\lambda(2-s,E)$, extending analytically. In particular $\lambda(1+i\tau,E)$ is real for real small $\tau$. Moreover

$$ \partial_s^2\lambda(1,E)>0 . \tag{4} $$

To see this, tilt the transitions by $R_s(x,a)=d_a(x)^s h_s(f_a x)/(\lambda(s,E)h_s(x))$ at $s=1$; they integrate to one. The stationary measure has density proportional to $h_1 J h_1$ in angle. Differentiate $\int q_E R_s=1$ twice, then integrate in stationarity. The second derivative of $\log h_s$ cancels by stationarity and one gets $(\log\lambda)''(1)=\mathbb E[(\partial_s\log R_s|_1)^2]$. Vanishing would imply $\log d_a(x)+k(f_a x)-k(x)=0$ everywhere by continuity and full support, with $k=\partial_s\log h_s|_1$. At either fixed point of $f_a$ for $a>2$ this is false since $d_a(x)=|x|\ne1$.

**Identification with AL.** For real $s<1$ near 1 the operator (2.9) of AL on densities, in variable $-t x$, is the pushforward under $f_a$ with multiplier $|f_a(x)|^s$ averaged over $q_E$. This follows by changing variables: the output at $y$ in scaled coordinates is $|y|^{s-2}\int q_E(x+1/y)u(x)dx$. Since $|f_a(x)|=d_a(x)r(f_a(x))/r(x)$, its positive eigenfunction is $r(x)^{s-2}(J h_{2-s})(x)$, by angle transposition. This belongs to the space of AL Definition 2.9, so Lemma 2.10 identifies the eigenvalue. The real law used here is unique by Section 1. On the pure-point side AL Lemmas 2.5(6), 2.11 and 2.7(1) therefore give

$$ K\lambda(1,E)\le1 \quad\text{a.e. on that side}. \tag{5} $$

Indeed $\Im G(E+i\eta)\to0$ in probability there, so the limiting free energy for $s<1$ is $\log K+\log\lambda(s,E)$; positive limiting free energy at 1 would imply positive imaginary part. Taking a countable sequence $s\uparrow1$ suffices.

**Energy slope.** Put $H(x)=h_1(x)/r(x)$, $W(x)=H(1/x)/|x|$, rescaling $H$ here so $\sup H=1$. Then

$$ \lambda H(x)=\int q_E(x+u)W(u)\,du,\quad \lambda=\lambda(1,E). $$

The left eigenfunction for the equation on $H$ relative to $dx$ is $W$ by inversion: $\int W(x)q_E(x+1/y)dx/|y|=\lambda H(1/y)/|y|$. Subtract the equations at two energies, pairing with the left eigenfunction at the second. This yields

$$ (\lambda_2-\lambda_1)\int W_2 H_1=\iint W_2(x)W_1(u)(q_2-q_1)(x+u)\,dx\,du . $$

For fixed $K$, $W,H$ vary continuously in $L^2$ by the circle bounds; the convolution is bounded by the product of the two $L^2$ norms. Thus (3) justifies differentiation, replacing the difference of densities by $\partial_E q_E$ and both indices by the same energy.

For the sign, the following bounds have constants independent of large $K$. By taking the minimum of $H$ on $[t,1]$ and integrating over $1\le u\le 1/t$ one has $\lambda\ge c t\log(1/t)$. Let $M=\int_{|u|\le1/t}W(u)du$. The bound $W(u)\le1/|u|$ and the equation at the supremum give $\lambda\le Ct M+t$, so $M\gtrsim\log(1/t)$. In the derivative numerator, on $|x|,|u|\le1/(20t)$ the derivative is at most $-ct$ and each $W$ mass is at least $M-O(1)$. The remaining part with both coordinates at most $1/t$ in magnitude costs at most $CtM$ since the intervening annulus has bounded mass. With one coordinate larger than $1/t$ and the other inside, use $W\le t$ outside and $\|\partial_E q_E\|_1\le C$, for cost $Ct M$. With both outside, Cauchy-Schwarz and $\int_{|u|>1/t}W^2\le 2t$ give cost $Ct$. Hence

$$ \partial_E\lambda(1,E)<0. \tag{6} $$

## 3. A positive defect with an analytic continuation

Work on the absolutely continuous side. Compactify the upper half-plane by the closed disk coordinate $w=(z-i)/(z+i)$. Put

$$ b(z)=\sqrt{\Im z}/|z+i|=\tfrac12\sqrt{1-|w|^2},\qquad
 U_s(z)=\exp\!\int \log h_s(x)\,P_z(dx),\qquad F_s(z)=b(z)^s U_s(z). $$

Use the defining integral for $\log U_s$. The extensions $U_s$ and their logarithms are uniformly Hölder on the closed disk, possibly decreasing the exponent. For instance the harmonic measure at $w$ has mean $w$ and mean square distance $1-|w|^2$ from $w$, giving a power bound for approximation by the nearest boundary value. In the interior the Poisson formula gives a gradient bound $C/(1-|w|)$. Splitting two points at distance $\delta$ according to whether the nearer boundary distance is below $\sqrt\delta$ gives the claim. Also $|\Im\log U_{1+i\tau}|\le C |\tau|$.

For real $a$ define

$$ D_a(z)=\frac{|z+i|}{|a-z-i|},\qquad
 L_s(z,a)=s\log D_a(z)+\log U_s(f_a z),\qquad T_s(z,a)=e^{L_s(z,a)}. $$

Then $b(f_a z)=D_a(z)b(z)$ and

$$ L_s(z,a)=\int \log[d_a(x)^s h_s(f_a x)]\,P_z(dx), $$

where the logarithm means the sum of the specified logs. This follows from Möbius covariance and the Poisson integral of $\log |x+i|$ being $\log|z+i|$ (or take the bounded harmonic difference of the two logs defining $D_a$). In particular, by Jensen for real $s$ near 1,

$$ A_s(z):=\lambda(s,E)U_s(z)-\int q_E(a)T_s(z,a)\,da\ge0. \tag{7} $$

Indeed divide the integrand by $\lambda U_s$; the resulting geometric average of $R_s(x,a)$ is at most its arithmetic average, whose $a$-integral is one. At $s=1$ the inequality is strict in the open disk: otherwise for almost every $a$, $R_1(\cdot,a)$ would be constant everywhere, which fails at the two fixed points for $a>2$. The defect vanishes on the boundary. For any $0<p<2$, $\int q_E D_a(z)^p\le C_p$ uniformly on the disk by the same arithmetic-geometric inequality and Section 2. Consequently (7) is jointly continuous on the closed disk in $z,E,s$ by truncation, including complex $s$ near 1, and analytic in $s$.

Fix the first child at $z=u+iy$ with $y>0$; let the other children and $B$ be random as in (2). Write $Y_*=y+\sum_{j>1}Y_j$, $p=y/Y_*$ and $z_*=1/(B-z-\sum_{j>1}Z_j)$. Conditionally sample independent $X_j$ with laws $P_{Z_j}$ for $j>1$, and put $a=B-\sum_{j>1} X_j$. Denote expectation only over this sampling by $\mathbb E_X$. The unconditional density of $a$ is $q_E$. Cauchy addition and inversion give the exact identity

$$ \frac{p F_s(z_*)}{b(z)^s}=p^{1-s/2}\exp(\mathbb E_X L_s(z,a)). \tag{8} $$

For the logarithm of $U_s$ this is just iterated harmonic averaging. For the scale, $\mathbb E_X\log|a-z-i|=\log|B-z-\sum_{j>1}Z_j-i|$ by the Cauchy log integral, giving (8). In particular, for real $s$ near 1 its right side is no larger than $\mathbb E_X T_s(z,a)$.

Define the normalized total defect

$$ R(s,z)=K\Big[\lambda(s,E)U_s(z)-\mathbb E\big[p^{1-s/2}\exp(\mathbb E_X L_s(z,a))\big]\Big]. $$

It is nonnegative for real $s$ near 1 and at least $K A_s$. It is analytic and uniformly bounded on a common complex disk about 1: the second term in brackets is bounded in absolute expectation by $C\mathbb E D_a(z)^{\Re s}$, using Jensen; the same domination on a slightly larger disk justifies integration. By symmetry of the children and $\sum Y_j/Y_*=1$, we obtain

$$ \mathbb E[b(Z)^s R(s,Z)]=(K\lambda(s,E)-1)\mathbb E F_s(Z). \tag{9} $$

In particular $K\lambda(1,E)>1$ on this side by strictness in (7). Together with (5) and continuity this proves $K\lambda(1,E_c)=1$. Write $\Delta=E_c-E$, $g_E=K\lambda(1,E)-1\asymp\Delta$. By (4), (6), symmetry and uniform analyticity there is a positive small root $\tau=\tau_E$ with

$$ K\lambda(1+i\tau,E)=1,\qquad
 \tau^2\sim \frac{-2\partial_E\lambda(1,E_c)}{\partial_s^2\lambda(1,E_c)}\Delta . \tag{10} $$

For each fixed $0<\epsilon<1/2$ and $\sigma=(1-\epsilon)\tau$ we have $K\lambda(1+i\sigma,E)\ge 1+c_\epsilon\tau^2$.

## 4. The half-period obstruction

Put $m=\mathbb E b(Z)$ and let $\widehat{\mathbb P}$ weight the law of $Z$ by $b(Z)/m$. Equation (9) gives

$$ \widehat{\mathbb E} R(1,Z)=g_E\widehat{\mathbb E}U_1(Z)\asymp\tau^2 . \tag{11} $$

By strictness and compactness in (7), $b(Z)\to0$ in weighted probability. This implies $m\to0$ by splitting at any fixed small $b$. In the original law $Z$ is tight by its uniform tail, so $Y\to0$ in probability.

We record carefully why the analytic continuation of the defect has negligible variation at the scale needed:

$$ \widehat{\mathbb E}|R(1+i\tau,Z)-R(1,Z)|=o(\tau^2). \tag{12} $$

First, for any fixed real $s$ close to 1 the difference between the arithmetic and geometric terms

$$ \mathbb E[\mathbb E_X T_s(z,a)-\exp(\mathbb E_X L_s(z,a))] $$

is $o(1)$ uniformly in $z$. Indeed, with probability approaching one up to arbitrarily small fixed tails, $B$ and the other children are bounded, and the sum of the other imaginary parts tends to zero. On such bounded parameter sets the Cauchy variable $a$ concentrates at $a_0=B-\sum_{j>1}\Re Z_j$. The logs $L_s$ are uniformly continuous in $a$ on compact sets uniformly over the closed disk and nearby energies, and bounded by $C+C\log(1+|a|)$, since $D_a$ and its reciprocal are at most $1+|a|$. Hence $\mathbb E_X L_s-L_s(z,a_0)\to0$ in probability, uniformly (the Cauchy log tails are uniformly integrable on bounded centers and scales). Also $T_s(z,a)-T_s(z,a_0)\to0$ in probability. Both $T_s(z,a)$ and the geometric term are bounded in $L^{1+c}$ for some $c>0$ by the uniform $D_a$ moments and Jensen. This proves the assertion.

Under the weighted law of the first child, leaving all other variables independent with their original laws, $p\to1$ in probability. In fact (11) bounds the expectation of $(1-\sqrt p)\exp(\mathbb E_X L_1)$ by $O(\tau^2)$ using (7) and (8). The exponential is bounded away from zero on each bounded parameter set just considered, uniformly in $z$, by the logarithmic bound. This proves the claim. Thus the additional factor $1-p^{1-s/2}$ also costs $o(1)$ in weighted expectation by uniform integrability. Together with (7) at the boundary we have $\widehat{\mathbb E}|R(s,Z)|\to0$ for every fixed real $s$ near 1.

By uniform complex boundedness, on a smaller closed disk the supremum of $|\partial_s^2 R(s,Z)|$ has weighted expectation $o(1)$. For clarity, the preceding convergence in probability on a countable dense real set implies uniform convergence in probability of the derivatives on smaller disks: otherwise normal-family compactness would supply functions bounded away from zero in that derivative norm but tending to zero on the dense set, contradicting the identity theorem. Boundedness gives the expectation claim. Write $M$ for this supremum. Taylor's inequality and nonnegativity at real points on either side of 1 give

$$ |\partial_s R(1,Z)|\le C R(1,Z)+C\sqrt{R(1,Z)M} $$

by choosing the smaller of a fixed radius and $\sqrt{R(1,Z)/M}$, with zero cases obtained by limits. Cauchy-Schwarz and (11) give weighted expectation $o(\tau)$ for this derivative; Taylor expansion proves (12).

Evaluate (9) at $s=1+i\tau$. By (12),

$$ \widehat{\mathbb E}[e^{i\tau\log b(Z)}R(1,Z)]=o(\tau^2). $$

The nonnegative mass in (11) coming from $b<m\tau^4$ is $O(\tau^4)$ by boundedness of $R$. On the rest the phases span at most $\tau\log(1/(m\tau^4))$. If this were below $\pi$ by a fixed amount on a sequence, rotation to the center of the arc and taking the real part would contradict (11). Consequently

$$ \liminf_{E\uparrow E_c}\tau(-\log m)\ge\pi. \tag{13} $$

In particular Jensen gives the same lower bound for $\tau\mathbb E[-\log b(Z)]$.

## 5. A single positive half-period

Fix $0<\epsilon<1/2$ and write $s=1+i\sigma$, $\sigma=(1-\epsilon)\tau$ as in (10). Define

$$ \ell=e^{-(\pi+\epsilon)/\sigma},\quad u_*=e^{-\epsilon/\sigma},\quad
 \theta(z)=\sigma\log(b(z)/\ell)+\Im\log U_s(z),\quad
 \psi(z)=b(z)|U_s(z)|\,S(\theta(z)), $$

where $S(v)=\sin v$ for $0<v<\pi$ and zero otherwise. This is a nonnegative test. At every active point ($\psi(z)>0$),

$$ c\ell\le b(z)\le C u_* . \tag{14} $$

We prove

$$ \Pr(Y>\ell^{2+\epsilon})>\tau^{24} \tag{15} $$

for energies sufficiently close to the edge. The proof uses a block of three steps so that the height of *every* boundary direction, even infinity, can be amplified or reduced by a prescribed factor.

### Real side branches

For independent $a_1,a_2,a_3$ with density $q_E$, let $z_0=z$, $z_j=f_{a_j}(z_{j-1})$ and $D=b(z_3)/b(z)$. Uniformly in $z$, $\mathbb E D^{3/2}\le C$ by successive conditioning. The same bound holds for partial products. The product notation here and below extends to the boundary by multiplying the continuous factors $D_{a_j}(z_{j-1})$, not by taking a ratio of zero heights. For some $\gamma>0$ we have

$$ \left|\mathbb E F_s(z_3)-\lambda(s,E)^3 F_s(z)\right|\le C b(z)^{1+\gamma}. \tag{16} $$

Here are details of the approximation and of the geometric estimates we will use. In disk coordinates the map $f_a$ and the functions $D_a,\log D_a$ have Lipschitz constants at most polynomial in $1+|a|$. Indeed substituting $z=i(1+w)/(1-w)$ gives the output coordinate $(1-i(a-z))/(1+i(a-z))$; after multiplying by $1-w$ the denominator has modulus $2/D_a\ge 2/(1+|a|)$ and all coefficients are $O(1+|a|)$. This also proves polynomial Lipschitz bounds in $a$. The same argument holds for complex $a$ of nonpositive imaginary part, with $D_a=|z+i|/|a-z-i|$: the denominator $|a-z-i|\ge1$ gives $1/(1+|a|)\le D_a\le1+|a|$. For real $a$, $T_s(z,a)$ is therefore uniformly Hölder in the disk with constant at most polynomial in $1+|a|$. In (7) compare at the nearest boundary point, a distance $O(b(z)^2)$ away. Truncation at $|a|\le b(z)^{-\kappa}$ for a sufficiently small fixed $\kappa>0$ gives a positive power error; on the tail use Hölder's inequality, the $3/2$ moment and $\Pr(|a|>R)\le C/R$. Thus $|A_s(z)|\le C b(z)^\gamma$ on the vertical line used here, with $0<\gamma<1/2$. The one-step estimate follows upon multiplying by $b^s$; iterate it using the partial-product moments to get (16).

On active points we claim

$$ K^3\mathbb E\psi(z_3)\ \ge\ (K\lambda(s,E))^3\psi(z)
   +c b(z)\sigma\,\mathbf 1_{\{\min(\theta,\pi-\theta)\le\sigma\}}-o(\tau^3)b(z). \tag{17} $$

Take the imaginary part in (16) after multiplication by $\ell^{-i\sigma}$. The initial signed sine equals the test, and the error is exponentially small by (14). At the endpoint discarding the other positive lobes costs at most $o(\tau^3)b(z)$: reaching one requires $|\log D|\ge \pi/\sigma-C$ by the phase bound from Section 3. The small-product tail then costs exponentially little, and the large one does too by the $3/2$ moment.

For the positive correction when the initial phase is within $\sigma$ of either endpoint, use the event $\log D\in[-A',-A]$ near zero and $\log D\in[A,A']$ near $\pi$, moving the phase *out* of the interval. Both events have probability bounded below by a positive constant. Here $A$ is any sufficiently large fixed number and $A'>A$ is fixed suitably. To verify this, on the real boundary represent $x$ by a unit vector proportional to $(x,1)$; the reciprocal of the product of the $d_a$ is the norm after applying the matrices

$$ M_a=\begin{pmatrix}0&1\\-1&a\end{pmatrix}. $$

From any direction choose the first matrix so the resulting vector $(v,w')$ has $w'\ne0$. The second can map this to $(w',h)$ for any chosen small nonzero $h$. The third can map that to $(h,0)$, or to a vector of arbitrarily large norm. Continuity, a finite subcover of the boundary, and the positive uniform lower density on fixed compact sets give the two probability bounds in a neighborhood of the boundary. By (14) this suffices. Since $|\Im\log U_s|\le C\sigma$, taking $A>2C+3$ places the signed sine in the adjacent negative lobe with magnitude at least $c\sigma$ on the chosen event for small $\sigma$. Clipping it contributes at least $c b(z)\sigma$. This proves (17).

### Replacing the real side variables by the actual subtrees

Suppose instead of (15) that $\Pr(Y>\eta)\le\tau^{24}$, where $\eta=\ell^{2+\epsilon}$. In a block of depth three distinguish one leaf with fixed value $z$. Require all off-path vertices of the block (including all other leaves) to have imaginary parts at most $\eta$; call this event $\mathcal G$. It depends only on subtrees independent of the distinguished leaf, and fails with probability at most $C\tau^{24}$ by the union bound, regardless of dependencies among those vertices. Write $Z_{\rm top}$ for the actual value computed by (2).

Couple to the preceding three real steps by independently sampling the off-path child values from their Cauchy laws, using the same three on-path Gaussian potentials. The real parameters are independent with density $q_E$, since the side trees used at successive steps are disjoint. Except for a set of probability $O(\tau^{24})$, $\mathcal G$ holds, all three $|a_j|\le \tau^{-24}$, and each Cauchy sample differs from its center by at most $\ell$. Indeed on $\mathcal G$ the probability of any such deviation is at most $C\eta/\ell$ conditionally on the trees. On this good set the actual complex parameters $a'_j$ differ from $a_j$ by at most $C\ell$, with $0\le-\Im a'_j\le K\eta$.

For clarity, the resulting estimate, uniformly for active $z$, is

$$ \mathbb E[\mathbf 1_{\mathcal G}\psi(Z_{\rm top})\mid z]\ \ge\ \mathbb E\psi(z_3)-o(\tau^3)b(z). \tag{18} $$

On the exceptional set the ideal test costs at most $C b(z)(\tau^{24})^{1/3}$ by its product moment. On the good set, the disk-coordinate discrepancy at each step is at most a fixed polynomial in $\tau^{-1}$ times $\ell$, by the rational bounds above. For a complex parameter the exact height update is

$$ b(f_{a'}v)=b(v)D_{a'}(v)\sqrt{1+(-\Im a')/\Im v}. $$

The actual intermediate heights are at least $c\ell(1+C\tau^{-24})^{-3}$ by (14), and $\Im v\ge b(v)^2$. Thus the log-height discrepancy after three steps is bounded by a polynomial in $\tau^{-1}$ times $\ell+\eta/\ell^2$, using the Lipschitz bounds on $\log D_a$. This tends to zero faster than any power. The Hölder estimates on $\log U_s$, the Lipschitz property of $S$, and the polynomial upper bound on the ideal product now give a test discrepancy $o(\tau^3)b(z)$ as claimed.

On the central part of the active interval ($\min(\theta,\pi-\theta)>\sigma$), $\psi(z)\ge c\sigma b(z)$ and $(K\lambda(s,E))^3-1\ge c_\epsilon\tau^2$. Near the endpoints use the reserve in (17). Hence (17) and (18) give, for all active $z$,

$$ K^3\mathbb E[\mathbf 1_{\mathcal G}\psi(Z_{\rm top})\mid z]\ge\psi(z)+c_\epsilon\tau^3 b(z). $$

The events that a given leaf is active and its off-path condition holds are disjoint over the $K^3$ leaves: an active leaf has $Y\ge b^2\ge c^2\ell^2>\eta$. Integrating and summing therefore contradicts stationarity if the test is positive with positive probability.

This last condition holds. In (2), conditional on the children, $Y=Y_*/((B-\sum\Re Z_j)^2+Y_*^2)$ has support containing $(0,1/Y_*)$ since $B$ has full support. Thus $Y$ can be arbitrarily small with positive probability, and by independence $Y_*$ can be arbitrarily small. Consequently $Y$ charges every positive open interval. Take all children with imaginary parts near $1/K$, so $Y_*$ is near one. Varying $B$ gives $b(Z)=\sqrt{Y_*}/|B-\sum Z_j-i|$ ranging up to a value bounded below. It therefore reaches an open interval around $\ell\exp(\pi/(2\sigma))$, on which the phase is interior for sufficiently small $\sigma$. This finishes the contradiction proving (15).

## 6. From a probability bound to the typical density

By $\Pr(|Z|>R)\le C/R$, (15) implies

$$ \Pr(-\log b(Z)\le L)\ge \tau^{24}/2,\qquad
 L=(1+\epsilon/2)(\pi+\epsilon)/\sigma+O(\log(1/\tau)), $$

using $|Z|\le\tau^{-26}$ in this event. For a fixed downward path, the actual complex parameters $a'=B-\sum_{\rm side} Z_j$ are independent along the path and satisfy $\mathbb E(1+|a'|)^{1/2}\le C$. The complex update in Section 5 implies $b(\text{parent})\ge b(\text{child})/(1+|a'|)$. By the exponential Markov inequality and a union bound, the probability that any of the $K^n$ paths costs more than $C_0 n$ in log height is at most $e^{-n}$ for suitably large $C_0$. Leaf values are independent, so

$$ \Pr(-\log b(Z)>L+C_0 n)\le e^{-n}+\exp(-K^n\tau^{24}/2). $$

Summing tails gives $\mathbb E[-\log b(Z)]\le L+O(1+\log(1/\tau))$. Together with (13) and then $\epsilon\downarrow0$ this proves $\tau\mathbb E[-\log b(Z)]\to\pi$. Finally

$$ -\log\rho_{\rm typ}=2\mathbb E[-\log b(Z)]-2\mathbb E\log|Z+i|+\log(\pi t). $$

The second expectation is bounded by the tail estimate. This proves (1) by (10), including finiteness of the logarithmic moment. The argument uses only infinite-tree boundary values. A positive finite limiting constant gives both powers with arbitrary exponent slack, as well as both stated milestones.

## 7. The inverse participation ratio on the localized side

Here we prove, independently of Sections 3–6, that $\nu_2\ge c\nu_1$ in an open one-sided neighborhood above $E_c$. We use (5) and the uniform projective estimates of Sections 1–2. The point is to control the sum of squared amplitudes without losing a factor diverging as $K\lambda\uparrow1$.

Fix an admissible energy on the pure-point side; the forward values $X_v=tG_v$ are real. On an edge from a parent to a child set $d=d_a(X_{\rm child})$ with $a$ the real side parameter excluding that child. On a downward path write $S_n=\sum_{j=1}^n\log d_j$, $S_0=0$. Read upward, a fixed path is a stationary Markov chain with transition $f_a$ at independent $q_E$ parameters. Write $p_0$ for its one-point density in angle measure, bounded above and below uniformly by Section 1. Read downward, the transition with multiplier $d^s$ is

$$ Q_s f=p_0^{-1} J P_{2-s}J(p_0 f) $$

by angle transposition. This formula holds almost everywhere and the two endpoints determine $a$ almost surely. It has bounded, uniformly positive eigenfunction $g_s=(J h_{2-s})/p_0$ of eigenvalue $\lambda(s,E)$. Tilt the downward chain by $d g_1(\mathrm{child})/(\lambda(1,E)g_1(\mathrm{parent}))$; denote tilted expectation, with unchanged starting law, by $\mathbb E^*$. At any length $n$, for a nonnegative path functional $F$ common to all paths, the expected sum over depth-$n$ vertices is

$$ (K\lambda(1,E))^n\mathbb E^*\left[e^{-S_n}\frac{g_1(X_0)}{g_1(X_n)}F\right]\le C\mathbb E^*[e^{-S_n}F]. \tag{19} $$

No independence between paths is used.

Choose $0<\alpha<\beta<1$ small. By (4) and continuity, shrinking the neighborhood if needed, $g=g_{1+\alpha}/g_1$ satisfies

$$ \mathbb E_x^* d^\alpha g(X_1)\ge (1+c)g(x),\qquad \mathbb E_x^* d^\beta\le C $$

almost everywhere. The first ratio is $\lambda(1+\alpha,E)/\lambda(1,E)$; the second bound follows from $Q_{1+\beta}$ and the uniform projective moment estimate. For a barrier $B_0>0$ use the function

$$ U(x,v)=\begin{cases}M-e^{\alpha v}g(x)&v\le0,\\0&v>0,\end{cases}\qquad v=S_n-B_0. $$

Take $M$ large independently of $E,B_0$. At $v\le0$ the uncut expression has expected decrease at least $c e^{\alpha v}g(x)$. Cutting it to zero above the barrier increases the expected next value by at most

$$ C\,e^{\beta v} (M/\|g\|_\infty)^{-(\beta-\alpha)/\alpha} $$

by the $\beta$ moment on $e^{\alpha v}d^\alpha\|g\|_\infty>M$. Thus the nonnegative function has expected decrease at least $c' e^v$ up to the first crossing $T=\inf\{n:S_n>B_0\}$. Stopping at finite times and summing gives $\sum_{n\ge0}\mathbb E^*[e^{S_n-B_0};T>n]\le C$.

Apply (19) first to first crossings and sum: the probability any tree path crosses is at most $C e^{-B_0}\sum_n\Pr^*(T=n)\le C e^{-B_0}$. Next apply it to $e^{2S_n}\mathbf 1_{T>n}$ and sum: the total expected squared product before crossing is at most $C e^{B_0}$. These two estimates show that

$$ \mathcal S=\sum_{v}e^{2S_{|v|}(v)} $$

is uniformly tight and finite almost surely, by taking $B_0$ large and then applying Markov's inequality.

Define $u(0)=X_0/t$ and $u(v)=X_v u(\mathrm{parent})$. For any child $w$ of $v$, the identity $d_a(X_w)=|X_v|r(X_w)/r(X_v)$ telescopes to

$$ |u(v)|=\frac{r(X_0)}{t\,r(X_w)}e^{S_{|w|}(w)}. $$

Choosing one child for each vertex gives $\|u\|_2^2\le t^{-2}r(X_0)^2\mathcal S$. The recursion gives $(H-E)u=\delta_0$ pointwise. Since adjacency is bounded, this also puts $u$ in the domain of the potential and hence of $H$. By the spectral theorem

$$ D_0(E)=\int (x-E)^{-2}\mu_0(dx)\le\|u\|_2^2. $$

Thus $D_0(E)$ is uniformly tight. The same holds for the corresponding $D_j(E)$ of the child subtrees.

Finally condition on the subtrees. For almost every such environment, at Lebesgue-a.e. energy in this interval put

$$ m_0(E)=E+t^2\sum_j G_j(E),\qquad m'_0(E)=1+t^2\sum_j D_j(E)<\infty. $$

Here the prime denotes the vertical difference quotient limit of $z+t^2\sum_j G_j(z)$, by dominated convergence in the spectral integral. The conditional root measure averaged over the root potential $v$ has density $\rho(m_0(E))$ by the conditional averaging argument in Section 1. Thus for almost every $v$ its measure gives no mass to the exceptional energy set. This measure is pure point on the interval for almost every $v$ by AL and Fubini. At every good energy its atom size is zero unless $v=m_0(E)$, and then it is $1/m'_0(E)$ by taking $\lim_{\eta\downarrow0}\eta\Im(v-m_0(E+i\eta))^{-1}$. Consequently, averaging the atom-weighted measure is just multiplying the averaged measure by $1/m'_0(E)$. This proves

$$ \frac{d\nu_2}{dE}=\mathbb E\frac{\rho(m_0(E))}{m'_0(E)},\qquad
 \frac{d\nu_1}{dE}=\mathbb E\rho(m_0(E)). $$

Both $|m_0|$ and $m'_0$ are uniformly tight by the real tail bound and the preceding argument. With probability at least $1/2$ both are bounded by a fixed constant. The Gaussian minimum on that compact set is positive, so the first density is bounded below uniformly while the second is bounded above. This proves the requested measure inequality on every Borel subset of the interval. On the absolutely continuous side $\nu_2=0$ by absence of atoms.
