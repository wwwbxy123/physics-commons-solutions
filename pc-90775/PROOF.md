# The logarithmic half-life for a driven one-dimensional point interaction

## 1. Statement and reduction

Consider $-\partial_x^2/2-\delta(x)+F x\cos(\omega t)$, with normalized initial state $\psi(x)=e^{-|x|}$, defined via the velocity gauge. Put $h=\omega$, $a=F/\omega=1/\gamma$, $A(\theta)=a\sin\theta$, $I=1/2$. Throughout, $0<a<\infty$ is fixed. Write

$$
f(t)=a^2\sinh^2(t)/2,\qquad T(d)=f^{-1}(d)\quad(t,d\ge0),\qquad
S(d)=dT(d)-\int_0^{T(d)} f(t)\,dt,\qquad S=S(I).
$$

**Theorem.** For the first crossing of $1/2$ by the time average from zero of the squared length-gauge survival amplitude,

$$
\lim_{h\downarrow0}h\log t_{1/2}=2S.
$$

Indeed $2S=(1+a^2/2)\operatorname{arsinh}(1/a)-\sqrt{1+a^2}/2$; division by $\gamma$ gives the claimed $2g(\gamma)/3$ for $F\log t_{1/2}$. There is no restriction on distances to thresholds. This theorem concerns the point interaction only.

Use normalized circle measure $d\theta/(2\pi)$, $D=-i\partial_\theta$, $P=-i\partial_x$. On circle times line the velocity-gauge Floquet operator is

$$
K=hD+H_A,\qquad H_A=(P-A)^2/2-\delta(x).
$$

Here and below the delta means continuity and derivative jump $-2$ times the trace. We use the self-adjoint generator of the unitary group translating phase by $ht$ and evolving from the earlier phase to the later one by the propagator of the question. Strong continuity follows first on continuous sections and then by density. On continuously differentiable, periodic sections continuous in the common graph domain the generator has the displayed expression, by differentiation. Inner products are linear in the second slot.

Set $b_0(\theta,x)=e^{iAx}\psi(x)$. Uniformly for **all** $t\ge0$, the physical survival amplitude differs from $\langle b_0,e^{-itK} b_0\rangle$ by $O(h)$. To see this, on any interval of length at most $2\pi/h$ the transported $b_0$ agrees with the final $b_0$ times $e^{iIt}$ up to $O(h)$. A direct comparison section after removing this phase is

$$
e^{iAx}(\psi-h A'(\theta)\xi),\qquad (H_0+I)\xi=x\psi,
\quad \xi(x)=\tfrac12\operatorname{sgn}(x)(|x|^2+|x|)e^{-|x|}.
$$

Its defect is $O(h^2)$ by differentiation, so integration gives the estimate. Shift both endpoints of any evolution by the same $s\in[0,2\pi/h]$. The two short transports of length $s$ at its endpoints have cancelling phases, by composition and unitarity. Averaging the shifted overlaps proves the assertion, since at phase zero the velocity-gauge overlap with the final $b_0$ is precisely the length-gauge amplitude.

We shall construct a normalized section $b=b_0+o(1)$ and a real $E_0=-I+O(h^2)$ with defect $R=(K-E_0)b$. Write

$$
L_*=\sqrt h\exp(-S/h).
$$

All constants may depend on $a$. In estimates, $\mathrm{poly}$ denotes a bound $C h^{-N}$ with fixed finite $N$ (which may vary), and $O(h^\infty)$ means $O_N(h^N)$ for every fixed $N$. Exponents on the latter notation refer to powers of $h$, not exponentially small errors. In particular we keep track of factors such as $L_*$ explicitly.

We also use accelerated coordinates and the corresponding unitary transformation:

$$
U=a^2/4,\quad r=-a\cos\theta,\quad s=(U/2)\sin 2\theta,
\quad y=x+r/h,\quad Y=hy,\quad u(\theta,x)=e^{is/h}\widetilde u(\theta,y).
$$

Since $r'=A$, $s'=U-A^2/2$, the operator away from the wall $Y=r(\theta)$ becomes $hD+P_y^2/2+U$, $P_y=-i\partial_y$. Put $D_*=a\cosh T(I)=\sqrt{1+a^2}>a$. The point of the construction is to locate the entire significant defect near $Y=\pm D_*$, **outside** the sweep of the wall.

Here is the strategy. In Section 2 a vertical inverse in complex phase builds the bound section, including its trace corrections. A single power of its defect only gives half the desired exponent by direct comparison. Instead, for the resolvent with that section as input, subtract its component along the section. Sections 3–6 bound the remaining wall data by the outgoing defect scale plus the square root of the spectral resolution. The key ingredients are one-sided continuation at the closing channel, and a positive combination of free momentum stresses. Section 7 tests the defect at just one exit, using a cutoff whose transition lies inside the sweep. This rules out spectral concentration at resolutions exponentially finer than the square of the defect. Section 8 proves concentration at coarser resolutions and converts both statements to the first-crossing result.

## 2. An exponentially accurate trace construction

Use spatial Fourier transform $\widehat u(p)=\int e^{-ipx}u(x)\,dx$, inverse measure $dp/(2\pi)$. For $e=I+O(h^2)$ put $d_m=e+hm$. Fix a sufficiently small constant $d_*>0$ below $I/4$; retain the indices $m$ with $I+hm\ge 2d_*$. In particular $d_m\ge d_*$. Set $t_m=T(\min(d_m,e))$, and define

$$
V_m(p,\theta)=\frac1h\int_0^{t_m}\exp\left\{-\frac1h\int_0^\sigma [d_m+(p-A(\theta+iv))^2/2]\,dv\right\}d\sigma,
$$

with $W_m$ denoting the exponential **at** $\sigma=t_m$. Differentiating the vertical integral (or differentiating both endpoints after translation) gives

$$
[hD+(p-A)^2/2+e] e^{im\theta}V_m=e^{im\theta}(1-W_m).
$$

Let $B_{nm}$ be Fourier coefficient $n$ of $e^{im\theta}\int V_m\,dp/(2\pi)$, allowing any integer output. The Gaussian integration gives the trace integrand

$$
(2\pi h\sigma)^{-1/2} e^{-d_m\sigma/h}
\exp[-\operatorname{Var}_\sigma A/(2h)],\qquad
\operatorname{Var}_\sigma A=\int_0^\sigma(A(\theta+iv)-\overline A_\sigma)^2\,dv,
$$

where the bar here means the interval mean, **without** complex conjugation. Entries are real by $\theta\mapsto-\theta$ and conjugation.

Extend the convex function $S(d)$ by zero for $d\le0$ and by its tangent line at $e$ for $d>e$; call this extension $S_e$. Equivalently it is the supremum of $dt-\int_0^t f$ for $0\le t\le T(e)$. The following entry bounds hold for some $k=c_a\sqrt{d_*}>0$, with $c_a$ independent of sufficiently small $d_*$:

$$
\left|B_{nm}-(2d_m)^{-1/2}\mathbf 1_{n=m}\right|
\le C_{d_*} h^2 e^{-k|n-m|},
\tag{1}
$$

and the same bound holds after multiplication of the left side by $\exp[(S_e(d_m)-S_e(d_n))/h]$.

Here are details of the uniform gain in (1). At imaginary shift $\rho$ of $\theta$, the logarithmic growth of the variance exponential, multiplied by $h$, is bounded by

$$
G(\rho,\sigma)=\int_\rho^{\rho+\sigma} f(t)dt-\tfrac{a^2}2\sigma
\left(\operatorname{avg}_{[\rho,\rho+\sigma]}\sinh\right)^2.
$$

Indeed only the variance of the imaginary part can increase the modulus. For the weighted bound choose $\rho=t_m-\sigma$. The total exponent numerator is at most

$$
-d_m\sigma+(d_n-d_m)\rho+S_e(d_m)-S_e(d_n)+G(\rho,\sigma)
\le-\tfrac{a^2}2\sigma(\operatorname{avg}\sinh)^2\le -a^2\sigma t_m^2/8.
$$

For the unweighted bound take $\rho=0$; $\int_0^\sigma f\le\sigma f(\sigma)/3$ by convexity of $\sinh$ on the positive half-line. This gives a loss at least $2d_m\sigma/3$. In either case perturb $\rho$ by $-k\operatorname{sgn}(n-m)$. The variance bound changes by at most $C_a k\sigma(t_m+k)$ by the mean value theorem on a fixed interval. Thus half the gain is preserved for small enough $c_a$, while the Fourier factor contributes $e^{-k|n-m|}$. For the difference of the variance exponential from one use $|\operatorname{Var}_\sigma A|\le C_a\sigma^3$ and integrate the exponential along the segment from zero to its exponent. The same bounds then apply with additional factor $C_a\sigma^3/h$, giving $O_{d_*}(h^2)$ upon integration. The missing diagonal tail from $t_m$ to infinity is exponentially small. This proves (1).

Solve $Bc=c$ on the retained rows, $c_0=1$, varying $e$. For $|e-I|\le C_0h^2$ the diagonal $1-(2d_m)^{-1/2}$ on nonzero retained modes has inverse bounded by $C/h$. Thus their equations are solved by a geometric series, in both weighted and unweighted $\ell^1$ with the additional factor $e^{k|m|/2}$. The same series gives

$$
\sum_{m\ne0}|c_m|e^{k|m|/2}
\left(1+e^{(S(e)-S_e(d_m))/h}\right)\le C_{d_*}h.
\tag{2}
$$

The remaining scalar equation is real, continuous in $e$ (by the uniformly converging series and entry bounds), and is $1-(2e)^{-1/2}+O_{d_*}(h^2)=0$. The constant in this error is independent of fixed $C_0$ for small enough $h$. The intermediate value theorem gives a root for sufficiently large $C_0$. Take $E_0=-e$. For omitted rows $n$ we have $S_e(d_n)\le C_a d_*^{3/2}$ and $|n|\ge I/(2h)$. Hence (1),(2), with $d_*$ chosen sufficiently small once and for all, give for the omitted trace $l(\theta)$

$$
\|l\|_{C^j}\le C_j e^{-(S+\epsilon_0)/h}\qquad(j\ge0)
\tag{3}
$$

for some $\epsilon_0>0$. In particular the extra exponential in the mode index is essential here.

Let $\widehat Q=\sum c_m e^{im\theta} V_m$ and $\widehat W=\sum c_m e^{im\theta} W_m$, summing over retained modes. Then $Q(0)=\sum c_m e^{im\theta}+l$, with the argument zero referring to space. The distributional free equation gives derivative jump $-2\sum c_m e^{im\theta}$. Subtract $l(\theta)\chi(x)$ with a smooth compactly supported $\chi(0)=1$ and normalize to get $b$. The defect $R$ is $-W$ divided by the same normalization, plus an error supported on fixed compact $x$ satisfying (3) with a possibly smaller $\epsilon_0$, also for any fixed number of space derivatives.

For clarity, all regularity and localization estimates used below are recorded here.

* For real $p,\theta$, the exponent in the integrand of $V_m$ has real part at most $[-d_m\sigma+\int_0^\sigma f-\int_0^\sigma(p-\Re A)^2/2]/h$, hence at most $-c_a(1+p^2)\sigma/h$ with a constant also depending on $d_*$. Derivatives in $\theta,p$ of fixed order cost only polynomials in $(1+|p|)\sigma/h$ and $\sigma/h$, before integration. Thus $V_m$ and those derivatives are bounded by $C_j/(1+p^2)$. With (2), rescaling $\sigma$ by $h$ and dominated convergence give $Q\to b_0$ in $L^2$ (the limiting transform is $2/(1+(p-A)^2)$). The normalization tends to one. The same bounds give uniformly bounded temporal derivatives of $Q$ in spatial $H^1$; higher space derivatives separately on the half-lines follow recursively from the equation. In particular $b$ is a smooth section of the common graph domain. For $|hx|\ge c>0$ all fixed-order derivatives have exponentially small $L^2$ tails, even with fixed polynomial weights in $x$. Indeed the inverse Fourier Gaussian at length $\sigma$ has modulus bounded by

$$
C\sqrt{h/\sigma}\exp\left\{\frac{-d_m\sigma+\int_0^\sigma f-(hx+\int_0^\sigma\Im A(\theta+iv)dv)^2/(2\sigma)}{h}\right\}.
$$

  Use the $-2d_m\sigma/3$ bound for $\sigma$ bounded below, and the spatial square for small $\sigma$; derivatives introduce only polynomial factors, including inverse powers of $\sigma$ absorbed there. The exponent of tail decay grows without bound as $c\to\infty$.
* For $W_m$ the same Gaussian has center $Y=-a\cos\theta\cosh t_m$. Its exponent contains in addition the loss $-\sin^2\theta\int_0^{t_m}f/h$ (keep the exact imaginary part instead of its upper bound), and the constant factor $e^{-S_e(d_m)/h}$. Explicitly the position-space modulus for each unweighted endpoint, before multiplying by $c_m$, is bounded by

$$
C\sqrt h\exp\left[-\frac1h\left(S_e(d_m)+\sin^2\theta\int_0^{t_m} f(t)dt+\frac{(Y+a\cos\theta\cosh t_m)^2}{2t_m}\right)\right].
$$

  This follows by completing the same spatial Fourier square, dropping the nonnegative variance of $\Re A$. Consequently $\widetilde R$ is exponentially smaller than $L_*$ outside any fixed neighborhoods of $(0,-D_*)$ and $(\pi,D_*)$, including in fixed derivative norms with polynomial weights. To see this, split $|hm|$ at a sufficiently small fixed constant and use (2) for the tail. At all $m$ the spatial oscillation frequency of the Gaussian is the mean of $\Re A$, of size $O(|\sin\theta|)$. Differentiating in $y$ therefore gives

$$
\int\!\int |P_y^j\widetilde R|\,dy\,\frac{d\theta}{2\pi}\le C_j h^{j/2} L_*,\qquad
\int\|P_y^j\widetilde R(\cdot,y)\|_{L^2_\theta}\,dy\le C_j h^{j/2-1/4}L_*.
\tag{4}
$$

  For the second estimate one may use Cauchy–Schwarz in $y$ with the weight $1+(Y\mp a\cosh t_m)^2/h$ on each half of the circle, then sum the bounds. All fixed-order derivative norms are at most $\mathrm{poly}\,L_*$. Outside $|Y|\le B$ the bounds may be taken smaller than $e^{-10S/h}$, by fixing $B$ sufficiently large, for both $b$ and $R$ (the compact correction is inside).
* A single outgoing test at the right exit is enough. Let $E=E_0+o(h)$, $0<\eta\le e^{-c/h}$ for fixed $c>0$, and choose $n=\lfloor(E-U)/h\rfloor-1$, $p=\sqrt{2(E+i\eta-U-hn)}$ with positive imaginary part. For any smooth bounded cutoff $g(Y)$ equal to one near $D_*$ and zero near $-D_*$, supported in a right half-line,

$$
\left|\int\!\int g(Y)e^{ipy-in\theta}\widetilde R(\theta,y)\,dy\,\frac{d\theta}{2\pi}\right|\ge c_a L_*.
\tag{5}
$$

  The other modes $m\ne0$ cost $O(h L_*)$ by (2),(4). At $m=0$ restrict to $\theta$ near $\pi$ and integrate the whole spatial Gaussian, losing only exponentially small errors. Replacing $p$ by its real part costs $o(L_*)$ by localization. Put $\theta=\pi+\sqrt h\,t$, $k=-\Re p/\sqrt h$, so $|k|\in[\sqrt2,2]+o(1)$. The integrand after spatial transformation is $e^{-in\theta-is/h-i\sqrt h k r/h}W_0(\sqrt h k,\theta)$. In the integral in the exponent of $W_0$ the expansion is

$$
S(e)+i\sqrt h\,[a k(\cosh T-1)+et]+h[Tk^2/2+a k\sinh(T)t+a^2\sinh(T)\cosh(T)t^2/2]+O(h^{3/2}),
$$

  uniformly for bounded $t$, with $T=T(e)$. The linear phase in $t$ cancels to $o(1)$ in the exponential since $hn+U+e=O(h)$. After removal of a constant phase the limit along any converging $k$ is a positive Gaussian integral times $L_* /(2\pi)$, using $S(e)=S+O(h^2)$. Gaussian domination follows from the $\sin^2\theta$ bound. This proves (5).

## 3. The resolvent and its local control

For the rest of the estimates assume

$$
|E-E_0|\le h/3,\qquad z=E+i\eta,\qquad 0<\eta\le e^{-S/h}.
$$

Set

$$
u=\eta(K-z)^{-1}b,\quad \alpha=\langle b,u\rangle,\quad v=u-\alpha b,
\quad (K-z)v=G=\beta b-\alpha R,\quad \beta=\eta+\alpha(z-E_0).
$$

Here $\|u\|\le1$, $\|v\|\le2$, $\langle b,v\rangle=0$. Denote the velocity-gauge trace of $v$ at zero by $c$, and its mean **covariant derivative** there by $d=(v_x(0+)+v_x(0-))/2-iA c$. From now on $c,d$ are these new traces, not the profile coefficients or their energy arguments.

We justify the regularity needed for integrations by parts. For each fixed $h,\eta$ the resolvent section is continuous in the common graph domain: in the Laplace representation by the unitary evolution the graph norm of a transported initial section grows at most quadratically in elapsed time. Indeed the form energy plus a large constant times squared norm controls the spatial $H^1$ norm, by the one-dimensional trace inequality $|w(0)|^2\le 2\|w\|\|w'\|$. Its derivative is the expectation of $-\dot A(P-A)$, so the $H^1$ norm grows at most linearly. This differentiation follows by polarizing the form difference at two times, using graph continuity and the strong evolution equation. For the derivative of the solution in time, compare the time-shifted and unshifted equations by variation of constants, divide by the shift and let it go to zero: the norm is bounded by the initial derivative norm plus the integral of $\|\dot A(P-A)w\|$. This gives the graph bound uniformly in initial phase. The equation then gives continuous first phase derivative in $L^2$.

For more derivatives use the free equation with source $\delta c+G$ for $v$. In spatial Fourier variables its exact solution is

$$
i\int_0^\infty e^{izt-i\int_0^t(p-A(\theta-hs'))^2ds'/2}
[c(\theta-ht)+\widehat G(\theta-ht,p)]\,dt .
\tag{6}
$$

This follows from the scalar periodic equation for each $p$; the homogeneous periodic solution is zero. For the trace, integrate in $p$. The part multiplying $c(\theta-ht)$ has kernel

$$
i(2\pi i t)^{-1/2}e^{izt}\exp\left[-\frac i2\int_0^t(A(\theta-hs')-\operatorname{avg} A)^2ds'\right].
$$

For comparison, in the original initial-value problem, if $C(t)$ is the trace at zero (unchanged by the gauge), $A_t=A(ht)$, and $C_{\rm free}(t)$ is the corresponding trace without the point interaction, the same Fourier calculation gives the exact Duhamel equation

$$
C(t)=C_{\rm free}(t)+i\int_0^t\frac{\exp[-\tfrac i2\int_s^t(A_u-\operatorname{avg}_{[s,t]}A)^2du]}{\sqrt{2\pi i(t-s)}}C(s)\,ds.
$$

Indeed the Fourier equation has source $-C(t)$ in the Hamiltonian, and the free evolution multiplies by $\exp[-\tfrac i2\int_s^t(p-A_u)^2du]$. For both trace formulas one can insert $e^{-\epsilon p^2}$ first and use the Gaussian bound $C t^{-1/2}$ before passage to the limit. The $G$ part is smooth in phase: shift $p$ by the mean of $A$ and use the integrable bounds on phase and momentum derivatives of $\widehat G$ from Section 2 (constants here may depend on $h,\eta$). The trace kernel gains half a phase derivative in every Sobolev order. In fact its action on input mode $m$ is that mode times a function whose every fixed phase derivative is $O_{h,\eta}((1+|m|)^{-1/2})$: split at $1/|m|$ and integrate by parts once against $e^{-imht}$ on the longer interval, using exponential decay and the $t^{-1/2}$ singularity. Fourier expansion of the multiplier then gives the gain by summable convolution. Iteration gives smooth $c$. In (6), for large $|p|$, integrate by parts in $t$ with inverse phase derivative $O(p^{-2})$ to get $O_{h,\eta}((1+p^2)^{-1})$ for every fixed number of phase derivatives: after differentiation the amplitude costs a polynomial in $p,t$; repeat the integration sufficiently many times, noting that factors from differentiating the phase in $\theta$ are $O(t(1+|p|))$ and vanish at the lower endpoint (each lost factor $t$ costs one integration). Equivalently first expand by repeated integration by parts in $t$ and then differentiate, with each endpoint coefficient and its derivatives $O(p^{-2})$. The equation on the separate half-lines now gives arbitrary piecewise spatial regularity. These facts also justify all trace and Fourier operations below by ordinary approximation.

### A polynomial boundary norm

Choose an odd integer $J=2M-1\ge3$ and positive constants $b_j$ ($0\le j\le J$) such that the odd polynomial

$$
B_1(p)=\sum_{j=0}^J b_j p^{2j+1}
$$

satisfies the following: for $|V|\le a$, $q\ge0$, write

$$
B_- =\frac{B_1(V+q)-B_1(V-q)}{2q},\qquad
B_+ =\frac{B_1(V+q)+B_1(V-q)}{2}.
$$

We require $B_->0$ and $B_-\sqrt{1+q^2}>|B_+|$. At zero use continuity. To construct it take a sufficiently long Taylor polynomial of $\sinh(2p)$. On $0\le q\le a+1$ the strict inequalities for the entire function follow from $\tanh(2q)>q/\sqrt{1+q^2}$ for $q>0$, and from the derivative at zero. Convergence in $C^1$ on a compact interval preserves them. For larger $q$ the two arguments have opposite signs and monotonicity suffices. All expressions $B_\pm$ are polynomials in $V,q^2$.

Use $\Lambda=(1+(hD)^2)^{1/2}$, and define

$$
L^2=\|\Lambda^M c\|^2+\|\Lambda^{M-1/2}d\|^2,
\qquad Z=L+|\beta|+|\alpha| L_*.
$$

The norm on traces is on the circle. Put $w_j=P_y^j\widetilde v$ and $G_j=P_y^j\widetilde G$, **piecewise**, without surface distributions. Let $X_j^\pm=e^{is/h}w_j(\theta,r/h\pm)$. Then

$$
X_0^\pm=c,\quad X_1^\pm=A c-i(d\mp c),\quad
X_{j+2}^\pm=2A X_{j+1}^\pm+[2(z-hD)-A^2]X_j^\pm+2e^{is/h}G_j(\theta,r/h\pm).
\tag{7}
$$

This follows by differentiating along the moving wall. The last term and its fixed scaled derivatives are bounded by $\mathrm{poly}\,(|\beta|+|\alpha| L_*e^{-c_1/h})$ for some $c_1>0$, by separation of the exits. In the full distributional equation for $w_j$ the extra sources at $y=r/h$ are

$$
e^{-is/h}(C_j\delta_{r/h}+D_j\delta'_{r/h}),\qquad
C_j=iA[X_j]-\tfrac i2[X_{j+1}],\quad D_j=-\tfrac12[X_j],
\tag{8}
$$

where $[X_j]=X_j^+-X_j^-$. This includes the time derivative of the moving step. For $j\le J+1$, both coefficients have circle norm at most $C L+\mathrm{poly}\,(|\beta|+|\alpha|L_*e^{-c_1/h})$. Indeed the jump starts with $[X_0]=0,[X_1]=2ic$, so the trace part of $[X_j]$ uses at most $\lfloor(j-1)/2\rfloor$ scaled derivatives of $c$ and no $d$. For $j\le J$ we also have the stronger bounds

$$
\|\Lambda^{1/2} C_j\|+\|\Lambda D_j\|
\le C L+\mathrm{poly}\,(|\beta|+|\alpha|L_* e^{-c_1/h}).
\tag{9}
$$

### Local estimate without a threshold divisor

For every fixed $B$ we claim

$$
\sum_{j=0}^{J+1}\|w_j\|_{|Y|\le B}\le \mathrm{poly}\, Z.
\tag{10}
$$

Use the temporal modes of the free equation in accelerated variables and set

$$
p_n=\sqrt{2(z-U-hn)},\quad \Im p_n>0,\quad k_n^2=2(E-U-hn).
$$

The full-line kernel is $i e^{ip_n |y-y'|}/p_n$; its first derivative has modulus at most one away from the origin. For $|hn|$ bounded and $|p_n|\ge h$, all bounds are polynomial by (8), Cauchy–Schwarz on the circle and $\int\|G_j(\cdot,y)\|\,dy\le\mathrm{poly} (|\beta|+|\alpha|L_*)$. For $hn$ large positive, take spatial Fourier transform as well. The denominator has modulus at least $c(1+p^2)$, and at each real $p$ the sum of squares over temporal modes of the transformed boundary sources is at most $2(\|C_j\|^2+p^2\|D_j\|^2)$ by Parseval. This proves the required bound there.

For large negative $hn$ use the following elementary estimate. For $k_n\ge N$ (positive real square root, $N$ a sufficiently large fixed constant), either sign, and any interval or measurable subset $\mathcal E$ of the circle independent of $n$, the coefficients

$$
T_n(g)=\int_\mathcal E e^{-in\theta-is/h\,\pm i p_n r/h}g(\theta)\,\frac{d\theta}{2\pi}
$$

satisfy $\sum |T_n(g)|^2\le C\|g\|^2$ with constant independent of $N$. For the full circle also

$$
\sum_{k_n\ge N}|T_n(g)|^2\le C N^{-2}\|\Lambda^{1/2}g\|^2+O_N(h^\infty)\|g\|^2,
\quad
\sum_{k_n\ge N}|p_n T_n(g)|^2\le C N^{-2}\|\Lambda g\|^2+O_N(h^\infty)\|g\|^2.
\tag{11}
$$

For the first assertion absorb the set in $g$. The full-circle row Gram matrix has entries bounded by $C(1+|n-m|)^{-2}$: the difference of the real momentum phases has derivative bounded by $2a|n-m|/N$ since $p_n-p_m=2h(m-n)/(p_n+p_m)$; all higher derivatives have the same type of bound. The imaginary amplitudes and two derivatives are uniformly bounded. Integrate by parts twice, then sum rows and columns. For (11) split the output into dyadic bands of $|n|$. Input modes with $|m-n|\ge |n|/2$ have matrix entries $O_j((1+|n|+|m|)^{-j})$ for arbitrary $j$ by the same integration by parts, since $|s'|+|p_n r'|\ll |hn|$ at large $N$. More precisely, on each band retain an enlarged input band $|m|$ within a factor four of the output band, and estimate its complement this way. The retained bands have bounded overlap and $|p_n|^2\asymp |hn|\gtrsim N^2$ there. Applying the first assertion on each band proves (11). For (10), split the kernel at $r=Y$, use the unweighted estimate on the two sets and integrate over $|Y|\le B$; outside phase factors are bounded there. The volume term is bounded by Minkowski's inequality and Parseval.

Finally there is at most one mode with $|p_n|<h$. For this mode first extend $\widetilde v$ on the right of the wall by zero on the left, and conversely. Formula (8) for $j=0$ holds for each extension with the corresponding one-sided jumps, controlled by $L$. The right extension vanishes for $Y<-a$; solve its scalar mode equation by the initial-value kernel $-2\mathbf 1_{y>y'}\sin(p_n(y-y'))/p_n$ and its first derivative, using zero data there. These kernels are bounded by $C_B/h$ on the compact scaled interval, including as $p_n\to0$. Use the reversed direction on the left. This proves (10) for this mode of $w_0$. On a fixed scaled interval wholly to the left of the wall the mode of $w_j$ is $P_y^j$ of that of $w_0$; the equation and elementary interior differentiation bound it and its first derivative there by $\mathrm{poly}\, Z$. Explicitly the second derivative is $-p_n^2$ times the function minus twice the forcing; on an interval of unit length the first derivative on its middle half is bounded in $L^2$ by the function and its second derivative by integration by parts with a cutoff. Repeat with differentiated forcing. Starting at a point there with those bounds, continue the full $w_j$ mode by the initial-value kernel with the jumps (8). This proves (10) in all cases.

Testing $(K-z)v=G$ against $b$ gives $\beta=\langle R,v\rangle+\alpha\langle b,R\rangle$. By (10), Section 2, and $\|v\|\le2$,

$$
|\beta|\le \mathrm{poly}\,L_* (L+|\alpha|L_*)+O(e^{-c_2/h})|\alpha|L_*+O(e^{-9S/h})
\tag{12}
$$

for some $c_2>0$. Here the term proportional to $|\beta|$ on the right was absorbed, and $\langle b,R\rangle$ gains an exponential by spatial separation. In particular $Z\le C(L+|\alpha| L_*+e^{-9S/h})$. In what follows errors bounded by $O(h^\infty)Z$ or by $O(e^{-8S/h})$ will both be allowed.

## 4. Elimination of the negative local kinetic energies

For every sufficiently small **fixed** $\delta>0$ one has

$$
\|\mathbf 1_{hD\ge-I+\delta}\Lambda^M c\|+
\|\mathbf 1_{hD\ge-I+\delta}\Lambda^{M-1/2}d\|
\le O(h^\infty)Z+O(e^{-8S/h}).
\tag{13}
$$

This step removes the bound state from the stress estimate. We give the details because estimates with an uncompensated power of $h$ multiplying $\|v\|$ would not suffice.

Use velocity coordinates, a smooth spatial cutoff $\chi(hx)$ equal to one near zero and supported in $|hx|<(D_*-a)/2$, and a smooth high-pass multiplier $T=T(hD)$ equal to one above $-I+\delta$ and zero below $-I+\delta/2$. In intermediate steps these cutoffs may be enlarged a finite number of times, keeping a positive fixed gap above $-I$ and a positive fixed gap from the exits. Put $F_1=T\chi v$, $r_1=(K-E)F_1$. For any such section use the norm

$$
\mathcal N(F_1)=\|\Lambda^{M+1/2} F_1\|+\|\Lambda^{M-1/2}H_0 F_1\|.
$$

One has

$$
\mathcal N(F_1)\le C(\|F_1\|+\|\Lambda^{M-1/2}r_1\|).
\tag{14}
$$

In fact in each retained Fourier mode the norms of $(1+|hn|)F_{1,n}$ and $H_0 F_{1,n}$ are bounded by the norm of $(hn+H_0-E)F_{1,n}$ and a constant times $\|F_{1,n}\|$, because $hn$ is bounded below and $H_0\ge-I$. The latter follows by completing the square with $\partial_x+\operatorname{sgn}(x)$. The terms $-AP+A^2/2$ are absorbed after summing with weights: $P$ is infinitesimally bounded relative to $H_0$ by the trace inequality and the form identity; $A,A^2$ shift at most two modes. Use $\Lambda^{M-1/2}\le\epsilon\Lambda^{M+1/2}+C_\epsilon$ for the remaining lower order term. This proves (14). The norm controls $\Lambda^{M+1/2}$ of the section in $L^2_x$, $\Lambda^M$ in $H^1_x$, and $\Lambda^{M-1/2}$ in piecewise $H^2_x$, by interpolation in each mode or the form inequality.

Here are explicit bounds on $r_1$. Its source $T\chi(G+i\eta v)$ is $O(h^\infty)Z+O(e^{-8S/h})$ in the weighted norm by (10),(12) and separation. To verify the derivative bounds involved, (10) implies a $\mathrm{poly}\,Z$ bound on all local mixed derivatives $(hD)^l P^j v$ with $2l+j\le 2M$, on either half-line in velocity coordinates. Use the equation to replace $hD$ recursively by at most two space derivatives, with bounded coefficients and the differentiated source. This also controls $\Lambda^{M-1/2}P\chi v$ by interpolation of $\Lambda^M\chi v$ and $\Lambda^{M-1}P^2\chi v$ on the half-lines. For example the half-line first-derivative interpolation follows by extending across zero by $3w(-x)-2w(-2x)$ and integrating by parts. For the commutator $[K,T\chi]v$, every term carries $O(h)$ and at most one spatial derivative: $[A,T]$ and $[A^2,T]$ are finite shifts with differences of the multiplier, and $[P,\chi]$ differentiates the spatial cutoff. Thus initially $\|\Lambda^{M-1/2}r_1\|\le\mathrm{poly}\,Z+O(e^{-8S/h})$. More precisely with $F_2$ using enlarged cutoffs equal to one on the respective supports, including the shifted modes,

$$
\|\Lambda^{M-1/2}r_1\|\le Ch\mathcal N(F_2)+O(h^\infty)Z+O(e^{-8S/h}).
\tag{15}
$$

Project $F_1=b_0 g+q_1$ pointwise onto the instantaneous ground state and its orthogonal complement. On that complement $H_A\ge0$: the form is nonnegative on the codimension-one subspace of functions vanishing at zero, and one negative eigenvector is already accounted for. The Fourier tail of $q_1$ below the lower support limit of $T$ by any fixed margin is $O(h^\infty)\|F_1\|$ even with one $\Lambda$ weight, by smoothness in operator norm of the pointwise projection and summable convolution of Fourier coefficients. Thus taking the inner product of the equation with $q_1$ gives

$$
\|q_1\|\le C(\|r_1\|+h\|F_1\|).
$$

Indeed $hD-E$ has a fixed positive gap there up to the indicated tail, and only $h(Db_0)g$ couples in. The scalar equation is

$$
(hD-I-E)g=\langle b_0,r_1\rangle_x+O_{L^2}(h\|q_1\|),
$$

since $\langle b_0,Db_0\rangle_x=0$. On modes $|hn|\le c_0$ for sufficiently small fixed $c_0$ the first term on the right is $O(h^\infty)Z+O(e^{-8S/h})$: spatial commutators are separated from the ground state in space, and multiplier commutators are separated from these modes in frequency before multiplication by $\overline b_0$. Use the local polynomial bounds above. On nonzero modes in this range the scalar inverse costs at most $2/h$, and outside it is bounded. Finally

$$
|g_0|\le o(1)\|F_1\|+O(h^\infty)Z+O(e^{-9S/h}),
$$

because $b_0-b=o(1)$ and $\langle b,v\rangle=0$. Indeed the difference $\langle b,v\rangle-\langle b,F_1\rangle$ is $\langle (1-T)b,\chi v\rangle+\langle(1-\chi)b,v\rangle$. Use the uniformly smooth temporal $L^2_x$ bounds of Section 2 on $b$ for $1-T$, its spatial tails for $1-\chi$, (10) on a large compact scaled interval and the $e^{-10S/h}$ bound beyond it. In particular, splitting $g$ into these three ranges gives $\|g\|\le o(1)\|F_1\|+C(\|r_1\|+\|q_1\|)+O(h^\infty)Z+O(e^{-8S/h})$. Absorbing first in this bound combined with the $q_1$ estimate, then using (14), gives (15) also with $\mathcal N(F_1)$ on the left (exponentially small remainders here and below may be enlarged from $e^{-9S/h}$ to $e^{-8S/h}$ to absorb any fixed powers). Iterating through arbitrarily many nested cutoffs, ending with the polynomial estimate from (14), proves (13) by the half-line trace inequality. In taking the trace for $d$, enlarge the multiplier plateau to include the finitely many shifts by $A$.

## 5. Positive integrated stress at the wall

For a free-side section $w$ define the real stress

$$
\mathcal J(w)=\tfrac12 |w_y|^2+(E-U)|w|^2+\Re(ih\overline w w_\theta).
$$

Writing $\mathcal B=\Re(ih\overline w w_y)$, direct differentiation for $w=w_j$ gives

$$
-\partial_y\mathcal J(w)+\partial_\theta\mathcal B=2\Re\{\overline{w_y}(G_j+i\eta w)\}.
$$

On integrating on either side of the moving wall the wall stress is $\mathcal J+(A/h)\mathcal B$, so the time derivative in $\mathcal J$ there becomes the total derivative along the wall. Add the two wall stresses (reverse the sign of the left-side equation). Their integrated weighted sum is therefore

$$
\mathcal P=\tfrac12\sum_{j=0}^J b_j\sum_{\pm}
\left[\|X_{j+1}^\pm\|^2+
\langle X_j^\pm,[2(E-hD)-A^2]X_j^\pm\rangle\right].
\tag{16}
$$

For any fixed $a<B_1'<B_2'<D_*$, the same sum of integrated stresses at $Y=\pm b'$ for $B_1'\le b'\le B_2'$ differs from $\mathcal P$ by at most

$$
O(h^\infty) Z^2+O(e^{-7S/h}).
\tag{17}
$$

Indeed the volume integrals use (10), separation from the exits, (12), and $\eta\le e^{-S/h}$; terms linear in $Z$ with exponentially small absolute factor use the elementary quadratic inequality.

We claim for a fixed $c_3>0$ that

$$
\mathcal P\ge c_3 L^2-O(h^\infty) Z^2-O(e^{-7S/h}).
\tag{18}
$$

First freeze $A=V$, $hD=\lambda$, $z=E$, omit the source in (7) and let $q^2=2(E-\lambda)$. For real $q>0$ the two roots of (7) are $V\pm q$. In either side's sequence their coefficients are $(c\pm(-i d_{\rm side})/q)/2$, with $d_{\rm side}=d\mp c$ according to side. In (16) the mixed terms between roots vanish because the product of roots is $V^2-q^2$. The two pure coefficients are multiplied by $q B_1(V+q)$ and $-q B_1(V-q)$ respectively. Summing sides gives the form

$$
B_-[(1+q^2)|c|^2+|d|^2]+2B_+\Re(\overline c(-i d)).
\tag{19}
$$

This polynomial identity extends to $q^2=0$ and negative $q^2$. By the choice of $B_1$ the form is positive definite on $q^2\ge0$ and remains so on $q^2\ge-\delta_1$ for some fixed $\delta_1>0$. Its lower bound there is a fixed positive multiple of $\langle\lambda\rangle^{2M}|c|^2+\langle\lambda\rangle^{2M-1}|d|^2$, where $\langle\lambda\rangle=\sqrt{1+\lambda^2}$: at infinity divide by the weights and the matrix tends to a positive diagonal matrix.

For detail on passing to the operators, expand the finite expression (16),(7) and commute $hD$ past each coefficient to the right using $[hD,A]=-ih A'$. The total differential orders of the $cc,dd,cd$ entries are at most $2M,2M-1,2M-1$, respectively (each $X_j$ uses at most $\lfloor j/2\rfloor$ derivatives on $c$ and $\lfloor(j-1)/2\rfloor$ on $d$). Thus commutation errors cost $O(h)L^2$ by redistribution of weights between the two inputs. The same holds for replacing $z$ by $E$, and the omitted sources cost the errors in (18) by (12). In the variables $\Lambda^M c,\Lambda^{M-1/2}d$ the result up to $O(h)L^2$ is a finite sum of multipliers in $hD$ on the right times trigonometric monomials on the left, with matrix symbol the normalized (19). Moving weights through a finite shift costs $O(h)$ in these normalized entries by the mean value theorem. All multiplier coefficients are bounded with bounded derivatives. By (13) discard frequencies above $-I+\delta$ with $\delta$ small compared with $\delta_1$. To check the lower bound on the remaining modes, partition the real frequency axis by smooth translates of a fixed small-width cutoff with squares summing to one and bounded overlap (normalize translates of a bump by the square root of their summed squares). Localizing both inputs by these cutoffs changes a finite-shift quadratic form by $O(h)L^2$ for fixed width, since each shift changes frequency by $O(h)$. Within each band freeze the multiplier at a point in that band meeting the retained set: the error is bounded by a constant times the band width times the squared localized norm. The frozen matrix is multiplication in phase and has the stated uniform lower bound. Choose the width small, then $h$ small. This proves (18). In particular the velocity cross term in (19) has not been discarded; the ordinary first momentum stress alone would not give this argument for large $a$.

## 6. Exterior stress, including a closing channel

We show

$$
L\le C |\alpha| L_*+\mathrm{poly}\sqrt\eta+O(e^{-3S/h}).
\tag{20}
$$

We work at the right cut $y_0=b'/h$ of (17); the left cut is identical after spatial reflection (the sign of odd spatial derivatives does not affect the stress). For mode $n$ let $w=w_{j,n}$ denote the temporal coefficient of $w_j$, and let $g=G_{j,n}$. Define the two data

$$
V_n=w'-ip_n w,\qquad H_n=w'+ip_n w
$$

at the cut. Outside the sweep $w''+p_n^2 w=-2g$. In particular

$$
V_n(y_0)=2\int_{y_0}^\infty e^{ip_n(y-y_0)}g(y)\,dy,
\qquad H_n'=ip_n H_n-2g.
\tag{21}
$$

The first formula follows from the outgoing kernel, or from square integrability at infinity. In the full-line formula for $H_n$ the volume part is $-2\int_{-\infty}^{y_0} e^{ip_n(y_0-y)}g(y)dy$ and the wall part is the same functional applied to (8), hence has absolute value bounded by the sum of twice the moduli of the integrals with amplitudes $C_j$ and $p_n D_j$ and phase $-in\theta-is/h+ip_n(y_0-r/h)$. We will not divide either datum by $p_n$.

Call modes with $k_n^2\ge0$ open (including equality). Their stress at the cut is

$$
\tfrac12(|w'|^2+k_n^2|w|^2)\le (|V_n|^2+|H_n|^2)/4.
$$

For $k_n^2<0$ use instead

$$
\tfrac12(|w'|^2+k_n^2|w|^2)
=\tfrac12\Re(\overline V_n H_n)+\tfrac12(|p_n|^2+k_n^2)|w|^2
\le \tfrac12|V_n H_n|+\eta |w|^2.
\tag{22}
$$

The last term is negligible after averaging the cuts in $b'$ by (10). We give the estimates for the remaining terms; in norm estimates in this section write $\mathcal E=O(h^\infty)Z+O(e^{-8S/h})$, which includes $\mathrm{poly}\,|\beta|$ by (12). All bounds are uniform in the cut.

**Open, bounded momenta, $0\le k_n\le N$.** Here $N$ is any fixed large number. For either sign of the exponential in (21), the integral over $y_0\le y\le B/h$ of the $R$ part has absolute value bounded, before multiplication by $|\alpha|$, by

$$
C_l h^{j/2}L_*(1+k_n/\sqrt h)^{-l}+O_l(e^{-c_4/h}) L_*
\tag{23}
$$

for any fixed $l$, with a positive $c_4$. Indeed $\Im p_n\le\sqrt\eta$, so the exponentials are bounded on this interval. Use (4) directly for small momentum and integrate by parts $l$ times in $y$ for $k_n\ge\sqrt h$, using the derivative estimates there and exponential smallness at both ends. These bounds have $\ell^2_n$ norm $O_N(L_*)$ since $k_n^2/h$ has spacing two. The right tail for the decaying sign is negligible by the choice of $B$ in Section 2. Thus $\|V\|_{\ell^2}$ on this set is at most $C_N|\alpha|L_*+\mathcal E$.

For $H_n$ we need the exterior value at $B/h$. Write $p=p_n$, $b_p=\Im p$, and use the equation for $H_n$ on $y\ge B/h$. Multiply $H_n(y)e^{-ip(y-B/h)}$ by a smooth unit-integral averaging function $b_p\rho(b_p(y-B/h))$, where $\rho$ is supported in $(0,1)$. Its average differs from $H_n(B/h)$ by at most $2\exp(1)\int_{B/h}^\infty |g|$. In the average, $w=P_y^j\widetilde v_n$ since there is no wall. Integrating by parts onto the test gives a bound $C_j\sqrt{b_p}|p|^{j+1}\|\widetilde v_n\|_{L^2_y}$ using $b_p\le |p|$. Since $\Re p\ge b_p$ and $(\Re p)b_p=\eta$, this is at most $C_N\sqrt\eta\|\widetilde v_n\|$. Propagate back to the cut by (21) using (23). We obtain

$$
\|H\|_{\ell^2}\le C_N(|\alpha|L_*+\sqrt\eta)+\mathcal E.
\tag{24}
$$

This argument uses no real lower bound on $k_n$.

**Open, $k_n>N$.** In $H_n$ use the full-line formula. The wall terms have $\ell^2$ norm $\le C N^{-1} L+\mathcal E$ by (9),(11), with $C$ independent of large $N$. In both data the $R$ part of the volume terms has norm $O(|\alpha|L_*)$. For $j\ge1$ this follows from Minkowski's inequality and the second estimate of (4), since each propagation factor has modulus at most one. For $j=0$ integrate once by parts in space to use the same bound with $j=1$ and $|p_n|^{-1}\le 1/N$, with the endpoint term controlled by the circle norm of the exponentially small $R$ at the cut. The $\beta b$ terms are bounded by $\mathcal E$ by the same integral inequality without integration by parts.

**Closed.** Put $\kappa_n=\sqrt{-k_n^2}$. For $\kappa_n\ge\sqrt h$ the $\ell^2$ norms of both data are $\mathcal E$: $\Im p_n\ge\kappa_n$, and the wall and the exits are separated by fixed scaled distances from the cut. For the wall estimate sum the bounds $C(1+|p_n|)e^{-c\kappa_n/h}(L+\mathcal E)$ using spacing $2h$ in $\kappa_n^2$; for the volume use Minkowski's inequality as above, separating a fixed scaled neighborhood of the cut where the source is exponentially smaller. For the at most one mode $0<\kappa_n<\sqrt h$, (4),(8),(21) give

$$
|V_n|\le C|\alpha| L_*+\mathcal E,\qquad
|H_n|\le C(L+|\alpha|L_*)+\mathcal E.
$$

In particular it is the **product** in (22) that matters. A large undifferentiated evanescent wave from the wall alone is not charged as positive pressure at this cut.

Together with (17),(18), averaging in the cut and summing the finitely many weighted stresses on both sides now gives (20): choose $N$ large enough to absorb the $C N^{-2}L^2$ term, bound $C|\alpha|L_* L$ by a small multiple of $L^2$ plus a fixed multiple of $|\alpha|^2 L_*^2$, and use (12) to absorb negligible errors. Neither (20) nor its constants require that the nearest threshold be farther away than $\eta$.

## 7. A near-zero momentum test cannot be cancelled

For any fixed $\epsilon>0$, set $\eta=\exp[-(2S+\epsilon)/h]$. We prove

$$
\sup_{|E-E_0|\le h/3}|\alpha|\longrightarrow0.
\tag{25}
$$

If not, pass to a sequence with $|\alpha|$ bounded below. By (20),(12), $L+Z\le C |\alpha| L_*$, $\beta=O(h^\infty)|\alpha| L_*$, and $E=E_0+o(h)$ by the definition of $\beta$. Use $p,n$ of (5), so $|p|=O(\sqrt h)$. We explain why a truncated plane-wave test has a small cutoff error, even though (10) alone loses powers of $h$.

Let $\varphi=e^{ipy-in\theta}$. For any fixed smooth $q(Y)$ compactly supported in $(-a,a)$,

$$
\left|\int\!\int \varphi\, q(Y)\widetilde v\,dy\,\frac{d\theta}{2\pi}\right|\le C_q |\alpha| L_*/h.
\tag{26}
$$

To prove it, treat the two zero extensions of $\widetilde v$ from the moving half-lines separately. The distributional equation for each extension was given at the end of Section 3. With a bilinear integral (no conjugate), the transpose of the free operator minus $z$ applied to $\varphi T(\theta,Y)$ gives

$$
h\varphi\left(i\partial_\theta-i p\partial_Y-\tfrac h2\partial_Y^2\right)T.
$$

On the right domain $Y>r(\theta)$ with $Y\in\operatorname{supp}q$, phases stay uniformly away from $\pi$; on the left they stay uniformly away from zero. Use a phase branch cut at the respective excluded point and integrate $i\partial_\theta$ by an ordinary primitive $J_0$ starting at a fixed point of that branch. Put $B_0=-ip\partial_Y-(h/2)\partial_Y^2$. On the branch use

$$
T=\sum_{l=0}^{m} J_0(-B_0 J_0)^l q.
$$

Multiply by a smooth periodicizing cutoff equal to one on a neighborhood of all the relevant phases on that side, including the wall. The transformation gives $q+O_{m,q}(h^{(m+1)/2})$ inside the domain after removing $h\varphi$; all fixed derivatives of $T$ are bounded independently of $h$ for fixed $m$. Test the extension equation and divide by $h$. The wall pairings are bounded by $C_{m,q} L/h$, and the volume source is negligible by (12) and separation. The error after removal of $h\varphi$ is bounded by $C_{m,q}h^{(m+1)/2} h^{-1/2}\mathrm{poly}\,Z$ using (10); choose $m$ larger than twice the fixed polynomial loss plus two. This proves (26). The factor $1/h$ is harmless because the plane-wave cutoff error below includes $hp$ or $h^2$.

Fix $0<\ell<a/2$ and choose $0\le g\le1$ equal to zero for $Y\le a-2\ell$ and one for $Y\ge a-\ell$, smoothly interpolating with derivatives supported strictly between those points. Test the full distributional equation of $\widetilde v$ against $\varphi g(Y)$. This is permissible since $\Im p>0$ and $g$ cuts off the left end; alternatively approximate by compact tests at fixed $h,\eta$. The free transpose gives only

$$
\varphi(-ihp g'-h^2 g''/2).
$$

By (26) its integral against $\widetilde v$ is $O_\ell(\sqrt h)|\alpha| L_*$. The wall term of the full equation is simply $e^{-is/h}c\delta_{r/h}$, so the absolute value of its pairing is at most

$$
C\|c\|\,\operatorname{meas}\{\theta:r(\theta)>a-2\ell\}^{1/2}\le C_a\ell^{1/4} L,
$$

with constant independent of $\ell$. The $\beta b$ pairing is negligible by (12). But the remaining source $-\alpha\widetilde R$ has pairing of modulus at least $c_a |\alpha| L_*$ by (5), with lower bound independent of fixed $\ell$ for small enough $h$. First choose $\ell$ small using (20), then let $h$ decrease: this is impossible. Thus (25) holds. In particular the argument used the first channel **one spacing beyond** the potentially closing channel, not any hypothesis of a nonzero distance to the latter.

## 8. From the resolvent to the first crossing

Let $\mu$ be the spectral probability measure of $b$ for $K$, and $E_b=\langle b,Kb\rangle$. Then

$$
\alpha=\int\frac{\eta}{\lambda-E-i\eta}\,d\mu(\lambda),\qquad
\int(\lambda-E_0)^2\,d\mu=\|R\|^2\le\mathrm{poly}\, L_*^2.
$$

In particular $|E_b-E_0|=o(h)$. At $E=E_b$ the exact identity for $\beta$ in Section 3 simplifies to

$$
\eta+i\eta\alpha=\langle R,v\rangle.
$$

Take any $0<\epsilon<S$ and $\eta=\exp[-(2S-\epsilon)/h]$. Equations (10),(12),(20) and the far tails of $R$ bound the right side by $\mathrm{poly}\, L_*(L_*+\sqrt\eta)+O(e^{-8S/h})=o(\eta)$. Thus $\Im\alpha\to1$. The mass outside $[E_b-\eta,E_b+\eta]$ tends to zero, since the imaginary part of the integrand is at most $1/2$ there and at most one everywhere. For $0\le t\le 1/(10\eta)$, the spectral amplitude, after multiplication by $e^{itE_b}$, consequently has real part at least $\cos(1/10)-o(1)$. By Section 1, changing back to the physical amplitude costs uniformly $o(1)$ (use $\|b-b_0\|=o(1)$). This gives a lower bound on the first crossing, not just on occupation at a single time.

Conversely, with $\eta=\exp[-(2S+\epsilon)/h]$, the supremum of $\mu([E-\eta,E+\eta])$ over all real $E$ tends to zero: inside the specified zone use $2\Im\alpha$ and (25); outside it use the second moment about $E_0$. For $T_0=10/\eta$ the time average of the squared spectral amplitude is bounded by

$$
\iint\min\{1,2/(T_0|\lambda-\lambda'|)\}\,d\mu(\lambda)d\mu(\lambda')\le o(1)+1/5,
$$

by integrating the exponential in time and splitting at separation $\eta$. The physical time average is then below $1/2$ for all sufficiently small $h$. The two estimates, followed by $\epsilon\downarrow0$, prove the theorem.
