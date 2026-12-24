# A temperature-uniform nodal estimate for the total-current stiffness

**Result.** In the model of the question at $\theta=45^\circ$, for every $0<\eta\le1/2$ and $0<\tau\le1/5$,

$$
 |\delta\rho_s-\delta\rho_{\rm node}|<8\eta^2\tau.
$$

This is a computer-assisted proof of C at one angle. The vanishing of the odd harmonics at this angle also follows below. A is left open at both angles, as are B and C at $40^\circ$.

The issue at small temperature is not the accuracy of an individual thermal integral: after normalization even small absolute errors can become unbounded. We remove a continuum cone **before** summation, then write the sum as its midpoint-rule error against a zero integral. Its kernel has a fixed integrable majorant in frequency divided by temperature. This leaves a compact interpolation problem independent of temperature.

## 1. Determinant and cone

Write $h=\eta^2$, $u=\cos\phi$, $w=\omega^2$, $z=\xi^2$, $r=\sqrt{w+z}$. At this angle $\Delta_1^2+\Delta_2^2=1$ and $2\Delta_1\Delta_2=\sin(4\theta_k)=s$. The determinant is

$$
 (w+E_+^2)(w+E_-^2)=G_*+s^2/4+hsu,
 \qquad G_*=r^2+r^4+2h(w-z)+h^2.
$$

The symmetry $s\mapsto-s$ makes the free energy even in $u$, including at zero temperature. Hence $J_1=R_1=0$. For positive temperature the energy is strictly convex in $u$: up to phase-independent terms it is the integral of $-\tau$ times the sum of the logarithms of these determinants at $\omega=(2j+1)\pi\tau$, $j\ge0$. This follows from the Euler product $\cosh y=\prod_{j\ge0}(1+4y^2/((2j+1)^2\pi^2))$ and $E/2+\tau\log(1+e^{-E/\tau})=\tau\log(2\cosh(E/(2\tau)))$. Differences of logs decay as $O(r^{-4})$ at infinity; the determinants are strictly positive and the affine term is nonzero almost everywhere in angle. Thus $u_{\rm eq}=0$ and $M_{\rm eq}=h$.

At equilibrium let $L_h$ be the angular mean of the log determinant. Differentiating the angular integral with respect to $G_*$, using the tangent substitution, gives $2/\sqrt{G_*(1+4G_*)}$. Consequently, up to an additive constant,

$$
 L_h=2\operatorname{arsinh}(2\sqrt{G_*}).
$$

Use the cone $N_h=4\sqrt{r^2+h^2}$ and set

$$
 H=(L_h-L_0-N_h+N_0)/h,\qquad
 F(\omega)=\int_0^\infty \partial_\omega^2 H(\omega,\xi)\,d\xi.
$$

With $\lambda=\pi\tau$, the precise normalization is

$$
 \frac{\delta\rho_s-\delta\rho_{\rm node}}{h\tau}
 =\sum_{j\ge0}F((2j+1)\lambda). \tag{1}
$$

Indeed, at one energy $E$ the sum over positive frequencies of $\partial_\omega^2\log(w+E^2)$ equals $-\operatorname{sech}^2(E/(2\tau))/(4\tau^2)$, by twice differentiating the same product in $E$ and using $\partial_\omega^2=-\partial_E^2$ on the log. The half-line integral in $\xi$ then has exactly the stiffness normalization after division by $\tau$. Also

$$
 N_h-N_0=\frac2\pi\int_{\mathbb R}\log\frac{r^2+y^2+h^2}{r^2+y^2}\,dy
$$

by differentiation in $h^2$. Its summed second derivatives integrated over $\xi>0$ equal

$$
 \frac1{2\tau^2}\int_0^\infty v\left[\operatorname{sech}^2\frac v{2\tau}-\operatorname{sech}^2\frac{\sqrt{v^2+h^2}}{2\tau}\right]dv
 =\delta\rho_{\rm node}/\tau
$$

by polar coordinates and elementary integration. These interchanges for differences are absolutely convergent: for large radii the second derivatives of the log differences are $O_h(r^{-4})$ (use the three-dimensional radius in the cone integral), and the frequencies stay away from zero for each fixed $\tau>0$.

## 2. A kernel for the entire temperature range

For fixed $h>0$, $L_h$ and $N_h$ are smooth near the origin, and $L_0-N_0=O(r^3)$ there with derivatives of order $m$ bounded by $O(r^{3-m})$ for $m\le4$, by their radial power series. At infinity $H$ and its derivatives of order $m\le4$ are $O_h(r^{-1-m})$ by the displayed formulas. This proves $F\in L^1(0,\infty)$ and

$$
 \int_0^\infty F(\omega)d\omega=0,
$$

by integration in $\omega$ first (the primitive $\partial_\omega H$ vanishes at both ends for $\xi>0$). Also $F''$ is the integral of $\partial_\omega^4 H$ for positive $\omega$ and is locally integrable up to zero, since $1/r$ is locally integrable in the plane. In particular the twice-integrated Taylor formula extends to the first cell by a limit.

Define $Q(\omega,h)=\omega^2 F''(\omega)$. Subtract from each summand in (1) the mean of $F$ on the cell $[2j\lambda,(2j+2)\lambda]$. Taylor expansion with integral remainder about the midpoint shows that the resulting sum is

$$
 -\int_0^\infty \frac{\operatorname{dist}(y,2\mathbb Z)^2}{4y^2}\,Q(\lambda y,h)\,dy .\tag{2}
$$

Indeed the kernel for the mean minus the midpoint value is the squared distance to the nearer cell endpoint divided by $4\lambda$, before the change $\omega=\lambda y$. Below we bound $Q$ uniformly. The integrable weight in (2) is why the joint limit needs no cutoff.

## 3. Compact charts for the curvature

Put $p=\xi/r$, $x=1-p^2=\omega^2/r^2$ and $d=2x-1$. Initially use

$$
 R=r^2,\quad A=1+2R+2h,\quad G=1+R+2hd+(h/r)^2,\quad C=1+4RG,
$$

$$
 U=\frac A{\sqrt{GC}},\qquad V=\frac AG,\qquad W=\frac{4RA}{C},\qquad T=\frac RA,\qquad B=(1+(h/r)^2)^{-1/2}.
$$

The subscript 0 on $U,V,W,T$ denotes setting $h=0$ at the same $r$. With $Y=V+W$, $Z=VW$ define

$$
 \begin{aligned}
 \mathcal L(U,V,W,T;x)=U\big[&4T-Y+x(6Y^2-24TY-8Z)\\
 &+x^2(-5Y^3+24TY^2+12YZ-32TZ-16T^2Y)\big].
 \end{aligned}
$$

Suppress the common $x$ argument. Then

$$
 Q(\omega,h)=\int_0^1 f\,dp,\quad
 f=\frac{12}h\big[\mathcal L(U,V,W,T)-\mathcal L(U_0,V_0,W_0,T_0)
 -\mathcal L(B,B^2,0,0)+\mathcal L(1,1,0,0)\big]. \tag{3}
$$

To verify this, shift $w$ by $r^2 t$ keeping the original $r$ as scale. The shifted $\partial_w L_h$ equals

$$
 \frac{2U}r(1+2Tt)(1+Vt+VTt^2)^{-1/2}(1+Wt+WTt^2)^{-1/2}.
$$

For $N_h$ replace $(U,V,W,T)$ by $(B,B^2,0,0)$. Taking the coefficients of $t,t^2,t^3$ gives (3) by $\partial_\omega^4=12\partial_w^2+48w\partial_w^3+16w^2\partial_w^4$ and $\omega^2d\xi=r^3dp$.

We use three closed unit cubes with coordinates $(a,b,x)$. Only the physical subdomain is needed, but the extension to the whole cubes permits uniform interpolation.

* Chart 0 ($r\le1/2, h\le r$): $r=a/2$, $h=ab/2$. Use the original formulas with $h/r=b$.
* Chart 1 ($r\le h$): $h=b/4$, $r=ah$. Use $R=r^2$, $A=1+2R+2h$, $G=1+a^2(1+R+2hd)$, $C=1+4h^2G$. Use $U=aA/\sqrt{GC}$, $V=a^2 A/G$, $W=4RA/C$, $T=R/A$, $B=a/\sqrt{1+a^2}$.
* In these first two charts $U_0=1/\sqrt{1+R}$, $V_0=(1+2R)/(1+R)$, $W_0=4R/(1+2R)$, $T_0=W_0/4$.
* Chart 2 ($r\ge1/2$): $h=b/4$, $r=1/(2a)$. Here redefine $R=4a^2$, $A=2+R(1+2h)$, $G=1+R(1+Rh^2+2hd)$, $C=R^2+4G$. Use $U=2aA/\sqrt{GC}$, $V=A/G$, $W=4A/C$, $T=1/A$, $B=1/\sqrt{1+Rh^2}$, $U_0=2a/\sqrt{1+R}$, $V_0=(2+R)/(1+R)$, $W_0=4/(2+R)$, $T_0=W_0/4$.

In every chart the bracket in (3) vanishes identically at $b=0$; in chart 0 it vanishes also at $a=0$. These cancellations give removable analytic singularities, not just directional limits.

## 4. Rigorous interpolation, including the faces at zero

In each coordinate of the cube use $v=(1-\cos\gamma)/2$. Take a periodic grid in $\gamma$ with step $\delta=\pi/224$ and half-step offset. By even reflection we need only 224 nodes per coordinate. We prove that throughout each grid cell, $f$ lies between the minimum and maximum **stored** values at its eight corners, enlarged by $0.300$ on each side. A stored value means the integer in `value` divided by 16000.

### Analyticity check

Take one $\gamma$ complex with $|\Im\gamma|\le3/5$ and keep the other two angles real. The corresponding coordinate lies in the rectangle

$$
 [-13/128,141/128]+i[-41/128,41/128]
$$

by the bounds on $\cosh$ and $\sinh$ checked in `constants`. The remaining two coordinates lie in $[0,1]$. Enlarge all three coordinate sets by a complex square of half-side $1/1024$. Over these sets `strip` and `good` verify:

* $G,C,1+R,A$ and the denominator of $W_0$ have positive real parts. So does $J$, the quantity under the radical in the denominator of $B$, with $|J|>1/10$.
* The first four inputs to each $\mathcal L$ in (3) have moduli below 20. For example `good` bounds $|U|$ using $|k||A|<20\sqrt{|G||C|}$, with $k=1,a,2a$ in the three charts respectively. For the cone inputs use $|a|<1.2$ and the bound on $J$.

This finite check bisects the longest of four real sides before padding, requiring the inequalities on the entire padded interval box with Arb complex balls; subdivision uses exact dyadics. The analytic continuation uses $\sqrt G\sqrt C$ with each radical principal. Since $|x|<2$, $|Y|\le40$, $|Z|\le400$, direct substitution gives $|\mathcal L|<2\cdot10^8$. Division by the vanishing factors is harmless. For instance in chart 0 divide the bracket by $ab$ by integrating its mixed derivative along the segments from zero to $a,b$; on each such segment the unpadded sets still apply. Cauchy's estimate with radii $1/1024$ bounds the mixed derivative by $1024^2$ times the bound on the bracket. In charts 1 and 2 only one derivative is needed. Thus in all cases the analytic extension has $|f|<10^{17}$ on the stated one-angle strip.

### Spectral tail and second differences

Let $q$ be the rectangular Fourier truncation through degree $n=86$ in each angle. Each one-coordinate truncation has error at most $2\cdot 10^{17}\exp(-3(n+1)/5)/(1-\exp(-3/5))$ by shifting the Fourier coefficient contours. Its operator norm is at most $1+\log(2n+1)<7$: integrate the bound $\min(2n+1,\pi/|t|)$ on the Dirichlet kernel with normalized measure on $[-\pi,\pi]$. Telescoping in the three coordinates costs a factor at most $1+7+49=57$, so $\|q-f\|_\infty<0.001$ on the real torus. This uses only one-angle strips, not simultaneous complex perturbations of all angles.

As checked by `grid.cc` and justified below, the stored values differ from $f$ at the nodes by at most $0.0003$ and their coordinate second differences have absolute values at most $4048/16000=0.253$. Thus the second differences of $q$ there are bounded by $D=0.253+4(0.0013)$.

Set $M=\max_j\|\partial_j^2 q\|_\infty$. All $\partial_i^2\partial_j^2 q$ have norm at most $n^2 M$, by the trigonometric Bernstein inequality twice. To recall the elementary argument: if a real trigonometric polynomial of degree at most $n$ and norm strictly below 1 has slope greater than $n$ at a point, compare it with a cosine of frequency $n$ rising through the same value there. Their difference changes sign between each two consecutive cosine extrema, and the interval containing the point has two extra zeros by the slope direction, impossible since a nonzero difference has at most $2n$ zeros per period. Scaling and changing sign give the general inequality.

The centered second difference of $q$ divided by $\delta^2$ approximates the corresponding second derivative at a node with error at most $n^2 M\delta^2/12$ by Taylor's formula. Going from nodes to the full torus for any second derivative costs at most $3n^2 M\delta^2/8$ by trilinear interpolation (one-dimensional linear interpolation error is bounded by step squared times the second-derivative supremum over 8; the interpolation operators have norm 1). Therefore

$$
 \delta^2 M\le \frac{D}{1-(11/24)n^2\delta^2}.
$$

Interpolating $q$ itself now costs at most $3\delta^2M/8$. Including $0.001$ for the spectral tail at the evaluation point and $0.0013$ at the corners gives a total below $0.300$, with positive denominator, checked in `constants`. At 0 and $\pi$ the cells crossing these angles use the two reflected equal samples.

### Arithmetic of the grid check

The C++ calculation requires IEEE binary arithmetic, nearest rounding, at least 64 significand bits for `long double`, and correctly rounded basic operations including square root. The supplied build disables contraction and fast math. Grid coordinates and their square roots enter as floors in units of $2^{-62}$, uniquely checked by Arb; they are assigned a radius of one unit. All arguments in the chart evaluation use midpoint-radius intervals.

For clarity, in exact arithmetic the radius rules for sum and difference add radii. For product they give $r_a(|m_b|+r_b)+|m_a|r_b$; for quotient they give $(r_a+|m_a/m_b|r_b)/(m_b-r_b)$; for square root they use $r_a/\sqrt{m_a}$. These follow by subtraction of midpoint values and rationalization. Denominators and radicands have midpoint greater than twice their radius, checked at runtime.

Here is a roundoff audit of `ball`. With unit roundoff $u_*=2^{-64}$ or smaller, the rounded midpoint operation costs at most $2u_*$ times the absolute computed midpoint, barring underflow. In the radius formulas all sums of terms are nonnegative, with the single denominator subtraction also a correctly rounded operation on the two stored inputs. Each radius expression before `ball` thus underestimates its exact rule by at worst a relative factor $(1-u_*)^8$: this allows one rounding for the midpoint used inside the rule, a product, a sum, a denominator subtraction and a division, with reciprocal factors $1/(1+u_*)\ge1-u_*$. The code adds $2^{-60}|m|$ and inflates by $1+2^{-56}$, more than compensating also for the three final roundings. The extra $10^{-45}$ term covers underflow: even on binary64 the absolute rounding error in the subnormal range is below $10^{-300}$, and all divisors in the grid evaluation exceed $10^{-11}$ (the smallest node exceeds $10^{-5}$, $h\ge (10^{-5})^2/2$; the other denominators follow directly from the real chart formulas). No nonfinite final interval is accepted. The check on the maximal returned radius is $0.00021$; truncation of the midpoint times 16000 to an integer adds at most $1/16000$ plus a rounding of a value of modulus less than 200 in original units. This gives the $0.0003$ allowance used above. The second differences of stored integers are exact and well within signed 32-bit range.

## 5. Angular and frequency transfer

These steps are given explicitly so that the domain coverage and the role of each finite table can be checked without relying on any physical sampling assumption.

### Integrating (3)

Classify $\omega>0$ by $i=\min(160,\lfloor160\omega\rfloor)$. Use a second index in $\{0,\ldots,15\}$:

$$
 m=\begin{cases}
 \min(15,\lfloor 6h/\omega\rfloor),&i<12,\\
 \min(15,\lfloor64h\rfloor),&i\ge12.
 \end{cases}
$$

For each cube cell `cover` uses its eight stored corner values. It sends their hull to **all** compatible $(i,m)$ bins, keeping the $x$ cell index as well. It suffices to use independent interval ranges; this can only enlarge the hull. The formulas for $\omega$ and $h/\omega$ in charts 0, 1, 2 are respectively

$$
 (a\sqrt x/2,\ b/\sqrt x),\qquad
 (ab\sqrt x/4,\ 1/(a\sqrt x)),\qquad
 (\sqrt x/(2a),\ ab/(2\sqrt x)).
$$

These monomials are monotone in every argument. A zero in an upper-bound denominator means the last bin is included. The endpoint values 0 and 1 used to cap the grid are exact and correspond to the reflected cells. Only cells entirely above $h=1/4$ can be skipped.

The bin calculations use midpoint coordinates with $10^{-9}$ outward padding in bin units. To see the sufficiency directly, every nonzero input is at least $10^{-5}$, hence its relative error is below $3\cdot10^{-14}$. Products and ratios involve at most three such factors, powers of two, and an integer multiplier at most 160. Relative error is below $2\cdot10^{-13}$ including rounding. For scaled values below 200 this costs below $4\cdot10^{-11}$ absolute; larger values safely clamp to the top bin. The skip comparison uses $10^{-9}$ padding as well.

At fixed $\omega,h$ the same indices apply throughout $0<p<1$. The length in $p$ of an $x$ cell $[x_j,x_{j+1}]$ is $\sqrt{1-x_j}-\sqrt{1-x_{j+1}}$. By symmetry these are the reversed square-root grid increments in the code. `grid.cc` sums the upper hulls and the negatives of the lower hulls separately with these weights by ball arithmetic. The final truncation in thousandths adds two units to cover rounding and truncation toward zero (the scaled magnitudes are below $201000$). `transfer` adds 300 thousandths for the interpolation allowance, and clips any negative upper bound to zero. Thus the two tables bound $Q$ and $-Q$ respectively. Below frequency index 12 the code takes the maximum over all ratio bins; above it, the same $h$ bin can be used at all frequencies.

### Integrating (2)

For each sign separately, `transfer` partitions $\lambda$ into intervals $[j,j+1]/160$ for $0\le j\le100$, covering $0<\lambda\le\pi/5$. Put $K=64$. On $[i,i+1]/K$ in the $y$ variable all frequency indices from $\lfloor ij/K\rfloor$ to $\lfloor(i+1)(j+1)/K\rfloor$, capped at 160, are included. Use the largest compatible entry in each fixed $h$ bin. On each interval the maximum of $\operatorname{dist}(y,2\mathbb Z)/y$ is at the right endpoint on a rising distance segment and the left endpoint on a falling one, with value 1 on the first segment. The integral weight is bounded by that maximum squared divided by $4K$, rounded up in units of $10^{-10}$ by integer arithmetic. This covers $0<y\le16$. For the remaining tail use the table maximum times

$$
 \int_{16}^{\infty}\frac{\operatorname{dist}(y,2\mathbb Z)^2}{4y^2}dy
 \le \frac1{24}\sum_{k=8}^\infty k^{-2}\le \frac9{24\cdot64},
$$

using the integral $2/3$ of squared distance on each length-two cell. The code maximizes over temperature and coupling bins and rounds up in thousandths. The two results are 7418 and 1382, respectively for the integrals with $Q$ and $-Q$. In particular, taking account of the minus sign in (2),

$$
 -7.418\le \frac{\delta\rho_s-\delta\rho_{\rm node}}{\eta^2\tau}\le 1.382.
$$

This proves the stated bound.
