# A sharp stochastic bound for the response of the pure spherical model

## Result and scope

Use the CK system, positivity and compact-time finite-size convergence in the question, with generator $\Delta_S+\beta\nabla_S H_N\cdot\nabla_S$. Write
$$
m=p-1,\quad B=p\beta^2,\quad q=q_\beta,\quad d=1-q,\quad x=(m-1)d/q,
\qquad \nu_* = x\,1_{(0,q)}dy+1_{(q,1)}dy.
$$
At $\beta=\beta_d$ take $q=q_d$. Put $M_k(t)=\int y^k\,d\nu_t$, $M_k^*=\int y^k\,d\nu_*$, counting the entire mass for $k=0$.

**Theorem.** For every $p\ge3$ and $\beta\ge\beta_d$, the measures $\mu_t=y^m\nu_t$ have masses tending to that of $\mu_*=y^m\nu_*$ and satisfy
$$
\limsup_{t\to\infty}\mu_t([z,1])\le \mu_*([z,1])\qquad(0<z\le1). \tag{1}
$$
Thus every subsequential weak limit is stochastically dominated by $\mu_*$ (equal masses). In particular,
$$
\liminf M_k(t)\ge M_k^*\quad(0\le k<m),\qquad
\limsup M_k(t)\le M_k^*\quad(k>m).
$$
This gives $\liminf\chi(t,0)\ge m d$ for **all** arities. For **each single** real $k\in[0,m-1]$ we have the equivalence
$$
\limsup_{t\to\infty} M_k(t)\le M_k^*\quad\Longleftrightarrow\quad \nu_t\Rightarrow\nu_* . \tag{2}
$$
In particular in the cubic case Milestone 1 implies Milestone 2 at the same temperature; the analogous upper bound on the first moment alone also suffices. We prove non-vacuity in the Task. This is a partial result: we do not establish the left side of (2) or the chronological slow FDR.

The tree realization, reflection and threshold strategy below are adapted from *Aging in Spherical Spin Glass Dynamics*, hexagon:2610.00190v1, Sections 7–9 and 13–14. No theorem from that manuscript is assumed. The main devices here are an all-arity weighted square estimate, a positive test on a selected height band, and a scalar closure using the backward equation. In particular the height test avoids any assumption that $\chi$ is bounded.

## 1. A causal realization

Put $\Sigma(t,u)=Bm C(t,u)^{m-1}R(t,u)$. For fixed coefficients the response kernel is the propagator of $f'=-\lambda f+\Sigma f+g$, where the kernel acts by integration over the past. Indeed differentiating the variation of constants formula verifies it; uniqueness on compact intervals follows by Gronwall. Starting at $s$ and treating the part before $s$ as forcing in the correlation equation gives $C(t,s)\ge R(t,s)$ by positivity. Also
$$
\partial_s R(t,s)=\lambda(s)R(t,s)-\int_s^t R(t,u)\Sigma(u,s)\,du. \tag{3}
$$
To see this, apply variation of constants starting at zero to any differentiable $f$ with $f(0)=0$, using $g=f'+\lambda f-\Sigma f$. Fubini and testing against compactly supported $f$ give (3) distributionally; its right side is continuous up to the endpoints.

The covariance identity is
$$
C(t,s)=R(t,0)R(s,0)+2\int_0^{t\wedge s} R(t,u)R(s,u)du
+B\int_0^t\!\int_0^s R(t,u)R(s,v) C(u,v)^m\,dv\,du. \tag{4}
$$
Indeed call the right side $G$. Differentiation for $t>s$ gives the CK correlation equation with $G$ in the linear terms and the source $B\int_0^s C(t,u)^m R(s,u)du$ unchanged. On the diagonal $dG(t,t)/dt$ is twice this right side at $s=t$ plus 2 (the moving noise endpoint). The same diagonal equation holds for $C$ by its multiplier formula. Since $G(0,0)=1$, integration first on the diagonal then at fixed earlier time bounds the supremum of $|G-C|$ on $[0,t]^2$ by a compact-interval constant times its time integral. This proves (4).

Use the orthogonal sum over finite ordered full $m$-ary trees of tensor powers of $E=\mathbb R\oplus L^2(0,\infty)$, one factor per leaf. Write $I$ for the isometry grafting $m$ trees to a new root; its range is the complement of the single-leaf space. Define
$$
v_t=\big(R(t,0),\sqrt2\,1_{[0,t]}R(t,\cdot)\big)_{\rm leaf}
+\sqrt B\, I\int_0^t R(t,u)v_u^{\otimes m}\,du . \tag{5}
$$
This defines each tree recursively with nonnegative coordinates. Truncations through height $j$ have Gram kernels given by iteration of (4) starting at zero, hence increasing and bounded by $C$. The limit equals $C$: it solves (4) by bounded convergence, and uniqueness follows by the same supremum Gronwall bound using $|a^m-b^m|\le m|a-b|$ on $[0,1]$. Thus the vectors are unit, continuous by their Gram kernel, and (5) holds in norm. For $P_T$ restricting every noise label to $[0,T]$ and leaving the initial label intact, $P_T v_u=v_u$ if $u\le T$, and $P_T I=I P_T^{\otimes m}$. Define $f(w)=\langle I^*w,w^{\otimes m}\rangle$. Then
$$
\lambda(t)=1+p\sqrt B f(v_t),\qquad f(v_t)=\sqrt B M_m(t). \tag{6}
$$
In particular $\lambda$ is bounded. Nonnegative memory gives $1\ge C(t,s)\ge R(t,s)\ge e^{-(1+p\sqrt B)(t-s)}$. Thus $v_t$ and by (6) also $\lambda$ are uniformly Hölder of order $1/2$. Both equations for $R$ give equicontinuity on bounded lag strips.

## 2. Stationarity on bounded windows

We supply the entropy argument because only compact-time convergence, not a long-time result, is used as input. All expectations here include disorder unless conditional. Given disorder let $L$ be the stated generator, $S_h$ its semigroup, $\pi$ the probability proportional to $e^{\beta H_N}$ times uniform measure and $\rho_s$ the density relative to $\pi$ at time $s$. The following estimates use $N\ge2$.

There are random $K_N\ge1$ with $\sup_N\mathbb E e^{a K_N}<\infty$ for each fixed $a>0$, such that $|H_N|\le N K_N$, $|\nabla H_N|\le\sqrt N K_N$, $\|\nabla^2 H_N\|\le K_N$ on the ball of radius $\sqrt N$. Indeed take a constant depending on $p$ times one plus the norm of the Gaussian multilinear form $J/\sqrt N$ on products of unit spheres. Nets of radius $1/(2p)$ of size at most $(1+4p)^N$ (by disjoint-ball packing) in each factor capture at least half the norm by telescoping. Their Gaussian union bound is $2(1+4p)^{pN} e^{-N u^2/8}$ for norm above $u$, giving the claim by scaling and differentiation.

Write $A_N(s)=N^{-1}\mathbb E|\nabla_S\log\rho_s(X_s)|^2$. Integration by parts, $\int g Lh\,d\pi=-\int\nabla_Sg\cdot\nabla_Sh\,d\pi$, shows that $\partial_s\int\rho_s\log\rho_s\,d\pi=-\int |\nabla_S\log\rho_s|^2\rho_s\,d\pi$. This uses the smooth positive density of a smooth elliptic diffusion on a compact sphere with smooth positive initial data. The initial relative entropy is at most $2\beta N K_N$. Hence $\int_0^\infty A_N\le K$ uniformly. Select a subsequence on which $\int_j^{j+1} A_N\to a_j$ for all integers $j\ge0$; then $\sum a_j\le K$. Set $e(J)=\sum_{j\ge J}a_j$.

For fixed $t$, put $F_s=S_{t-s}{\rm id}$. The martingale $F_s(X_s)$ has Brownian coefficient $\sqrt2\,\nabla_S F_s$ in ambient coordinates. Its terminal dot-product covariance with $B_b-B_a$, divided by $\sqrt2 N$, is the integral over $[a,b]$ of
$$
D_N(t,s)=N^{-1}\mathbb E\sum_i \nabla_S x_i\cdot\nabla_S F_{s,i}(X_s).
$$
Here the terminal martingale value is $X_t$. The derivative of $N^{-1}\mathbb E[X_s\cdot X_t]$ in $s$ is $2D_N+N^{-1}\mathbb E[F_s(X_s)\cdot L{\rm id}(X_s)]$ by the product rule. Integration by parts with density $\rho_s$ makes the last term $-D_N$ plus an error bounded by $\sqrt{A_N(s)}$, since $|F_s|\le\sqrt N$. Passing to the limit by the stated convergence (Brownian products are uniformly integrable by their second moment bound) gives, for every integer $J\le a\le b\le t$,
$$
|C(t,b)-C(t,a)-\int_a^b R(t,u)du|\le\sqrt{(b-a)e(J)}. \tag{7}
$$
These differentiation identities can first be integrated conditional on the disorder and then averaged: the martingale coefficient is square integrable by boundedness of the terminal vector, the drift has the displayed disorder bound and the remaining error is integrable by the entropy estimate. The times here can be arbitrary finite real numbers: the bound uses only the finitely many unit intervals through $b$ before passing to the limit.

For a fixed lag $h$ the two-time expectation is the expectation at $s$ of $g(x)=x\cdot S_h{\rm id}(x)/N$. For $0\le h\le H$ its spatial gradient has norm at most $(1+e^{c_H K_N})/\sqrt N$. Indeed the ambient drift on the sphere is Lipschitz with constant $O_{p,\beta}(K_N)$ by the preceding bounds and $\|P_x-P_y\|_{\rm HS}\le2|x-y|/\sqrt N$. The synchronous coupling and Itô's formula for squared distance therefore bound the mean squared distance at lag $h$ by $e^{2c_H K_N}|x-y|^2$ conditional on disorder. This bounds the Lipschitz constant of $S_h{\rm id}$ as asserted. Integrating $\mathbb E Lg(X_s)$ by parts now bounds the absolute time derivative by $C_H\sqrt{A_N(s)}$ after Cauchy–Schwarz over disorder. Thus $|C(b+h,b)-C(a+h,a)|\le C_H\sqrt{(b-a)e(J)}$.

Along any sequence of times tending to infinity extract a locally uniform translated limit on fixed forward windows using Section 1. The last estimate makes the correlation stationary $c(t-s)$; (7) gives response $r(t-s)=-c'(t-s)$. The response equation passes to the limit, and its right derivative at zero lag makes the translated multiplier a constant $\ell$. Consequently
$$
r'=-\ell r+\sigma*r,\quad \sigma=-B(c^m)',\quad c(0)=r(0)=1.
$$
Write $Q=\lim c\in[0,1)$; $r>0$ is integrable. Integration gives $c'(t)=-1+\int_0^t\phi(c(t-u))r(u)du$ with $\phi(y)=\ell-B+By^m$. The limit of this derivative exists by dominated convergence, hence is zero. Since $c$ is decreasing and $\phi$ increasing, $0>c'(t)\ge -1+\phi(c(t))(1-c(t))$. Together these give
$$
\ell=(1-Q)^{-1}+B(1-Q^m),\qquad F(y):=\phi(y)(1-y)-1<0\quad(Q<y<1). \tag{8}
$$
In particular $Q=0$ is excluded by testing $y=q_d$, for then $F(q_d)=q_d(\beta^2/\beta_d^2-1)$.

## 3. A height estimate for every arity

For a unit vector $w$, let $w_i$ denote its height-$i$ component (a leaf has height zero, a graft one plus the maximum child height), $b_i=\|w_i\|^2$, $D_i=\sum_{j\le i} b_j$, $D_{-1}=0$, $\alpha=(m-1)/2$ and $l(x)=\sqrt m\,x^\alpha$. Separate $w^{\otimes m}$ into blocks $g_i$ with maximum child height $i$. Then $\|g_i\|^2=D_i^m-D_{i-1}^m$ and $h_i=I^*w_{i+1}$ is in the same block. For $D_i>0$ use
$$
2\langle h_i,g_i\rangle=l(D_i)b_{i+1}+\|g_i\|^2/l(D_i)-l(D_i)\|h_i-g_i/l(D_i)\|^2 . \tag{9}
$$
For $D_i=0$ omit the block. The first positive sum is bounded by $\int_0^1 l$ by left rectangles; the second by the same integral since $\|g_i\|^2=\int_{D_{i-1}}^{D_i} l(x)^2 dx$. Thus
$$
f(w)\le f_*:=2\sqrt m/(m+1).
$$
Call a sequence of unit vectors saturated if $f(w)\to f_*$. Then $\max b_i\to0$ (the left-rectangle error for any interval of length at least $\epsilon$ is uniformly positive by strict increase, including the initial interval). Moreover
$$
\|I^*w-A_w\|\to0,\qquad A_w=\sum_{D_i>0}g_i/l(D_i). \tag{10}
$$
Indeed (9) controls the squared error above any fixed $D_i\ge\epsilon$; below it the squared norms sum separately to at most $\epsilon+\max b_i$ for $h$ and $\epsilon$ for $A$, using $\|g_i\|^2\le b_i l(D_i)^2$.

## 4. Reflection and saturation of old states

For a stationary cluster translated by $T\to\infty$, let $K_T(t,s)=\langle P_Tv_t,P_Tv_s\rangle$. On fixed $a,b\ge0$ windows,
$$
K_T(T+a,T+b)\longrightarrow c(a+b) \tag{11}
$$
uniformly. Here are details. Subtracting the projected version of (4) from (4), the difference at $T+a,T+b$ is
$$
2\int_0^{a\wedge b} R(T+a,T+u)R(T+b,T+u)du
+B\int_0^a\!\int_0^b R(T+a,T+u)R(T+b,T+v)
(C^m-K_T^m)(T+u,T+v)dv\,du,
$$
since any earlier argument kills the difference. The projected kernels are equicontinuous by the vector estimate. The limit equation has at most one $[0,1]$-valued solution by the rectangle supremum Gronwall bound. To verify (11), put $D_f(a,b)=f(|a-b|)-f(a+b)$. Splitting at $a=b$ and changing variables gives the double Laplace transform
$$
\widehat D_f(z,w)=2(z\hat f(z)-w\hat f(w))/(z^2-w^2),\quad z,w>0,\ z\ne w.
$$
Using $z\hat c=1-\hat r$, $Bz\widehat{c^m}=B-\hat\sigma$, $1/\hat r=z+\ell-\hat\sigma$, one obtains $\widehat D_c=\hat r(z)\hat r(w)(2/(z+w)+B\widehat D_{c^m})$. This is precisely the transform of the difference equation. Uniqueness here follows also by changing variables $x=e^{-a}, y=e^{-b}$ at positive integer transform parameters (including equal ones by continuity) and polynomial density.

Take $W=P_Tv_{T+L}$. In (5) applied to $f(W)$, the integral before $T$ is unchanged from $f(v_{T+L})$. Hence for fixed $L$, along this cluster,
$$
\|W\|^2\to c(2L),\quad f(W)\to (\ell-1)/(p\sqrt B)
+\sqrt B\int_0^L r(u)\big[c(2L-u)^m-c(u)^m\big]du . \tag{12}
$$
Letting $L\to\infty$, using (8), $\int r c^m=(1-Q^p)/p$, the limiting normalized value $f(W)/\|W\|^p$ is
$$
\frac{Q/(1-Q)+Bm Q^m(1-Q)}{p\sqrt B\,Q^{p/2}}
=\frac{\sqrt m}{p}(Z+Z^{-1}),\qquad Z=\sqrt{Bm}\,Q^\alpha(1-Q).
$$
The ceiling forces $Z=1$ and saturation. Thus $F(Q)=F'(Q)=0$, and $F''(Q)=Bm Q^{m-2}[(m-1)-(m+1)Q]\le0$ by (8). This selects $Q=q$ by the marginality equation. All cluster multipliers agree by (8), and the integrated scalar equation together with $c'= -r$ determines the pair uniquely (differences of $r$ are bounded on each compact interval by a constant times the integral of their running supremum). Therefore the stationary limits and (11)–(12) hold without extraction.

For any $t_n\to\infty$, choose $L_n\to\infty$ sufficiently slowly, $T_n=t_n-L_n\to\infty$. We can and do require errors in the translated uniform limits for $C,R,K_{T_n}$ on $[0,L_n]^2$ to be $o(1/L_n)$, by taking successive integer windows only after sufficiently large times. Then $U_n=P_{T_n}v_{t_n}/\|P_{T_n}v_{t_n}\|$ is saturated, the denominator tends to $\sqrt q$, and
$$
\int_0^{T_n} R(t_n,u)^2du\to0,\qquad C(t_n,u)=\|P_{T_n}v_{t_n}\|\langle U_n,v_u\rangle\quad(u\le T_n). \tag{13}
$$
The first statement follows from the vanishing leaf mass and (5). The second implies $C(t,s)\to0$ uniformly on bounded $s$ by saturation, since $\{v_s:0\le s\le S\}$ is compact and finite-height truncations approximate it uniformly. This conclusion holds along every sequence. To obtain non-vacuity, take $s_n\to\infty$ and lags tending to infinity sufficiently slowly for the initial pair to have correlation tending to $q$. For each fixed $s_n$, increasing the later time far enough makes the correlation smaller than any prescribed $c_0\in(0,q)$. Continuity gives the required pairs.

## 5. A positive band test

For a saturated sequence $U$ of nonnegative unit vectors, let $U[y]$ retain exactly the heights for which $D_i\le y$, with $D_i$ computed from $U$. Thus $\|U[y]\|^2\to y$ for each $0<y<1$. For $0<a<b<1$ set
$$
Z_{a,b}=U-U[a]+\frac a{b-a}(U[b]-U[a]). \tag{14}
$$
This vector is nonnegative and bounded in norm for a fixed band. We need two facts.

**Pair test.** If $V$ is also a nonnegative saturated sequence and $\liminf\langle U,V\rangle>\sqrt b$, then
$$
\langle Z_{a,b},V\rangle=\langle U,V\rangle+o(1). \tag{15}
$$
Indeed denote the cumulative squared masses by $D_i,E_i$ and put $d_i=\langle U_i,V_i\rangle\ge0$, $J_i=\sum_{j\le i}d_j$. By (10) and vanishing leaf mass,
$$
\langle U,V\rangle+o(1)=\langle A_U,A_V\rangle
=\sum_i\frac{J_i^m-J_{i-1}^m}{m(D_i E_i)^\alpha}
\le\sum_i d_i\left(\frac{J_i}{\sqrt{D_iE_i}}\right)^{m-1}\le\langle U,V\rangle,
$$
with zero terms for vanishing denominators. Therefore the total $d_i$-mass where the ratio is bounded away from one tends to zero. Choose $i$ with $J_i=\langle U,V\rangle-o(1)$ and ratio tending to one: for any small fixed $\epsilon$, the indices with $J_i\ge\langle U,V\rangle-\epsilon$ have mass at least $\epsilon$, and one can diagonalize. Then $D_i\ge J_i^2>b$ eventually. The two prefixes through $i$, divided by their norms, differ by $o(1)$ in norm. Thus for $y=a,b$,
$$
\langle U[y],V\rangle=\sqrt{E_i/D_i}\,y+o(1).
$$
The two prefix terms in (14) cancel, proving (15).

**Root test.** With $Z=Z_{a,b}$,
$$
\limsup\left\langle Z\otimes U^{\otimes(m-1)},\sqrt m\, I^*U-U^{\otimes m}\right\rangle
\le (m-1)\int_{\sqrt a}^1 v^m dv . \tag{16}
$$
In (10) associate height $i$ with the interval $(D_{i-1},D_i]$ of length $b_i$. The contraction with $\sqrt m\, A_U-U^{\otimes m}$ is the integral on the unit $m$-cube of the step version of
$$
 z(y_1)\big[(\max_j y_j)^{-\alpha}-1\big],\qquad
 z(y)=1_{y>a}+\frac a{b-a}1_{a<y\le b},
$$
where each variable is replaced by the right endpoint of its interval. This follows from the tensor blocks of (10), with squared masses as the integration weights. The mesh tends to zero, so dominated convergence applies (wherever the step integrand is nonzero, $y_1>a/2$ eventually). Use
$$
 (\max_j y_j)^{-\alpha}-1=(m-1)\int_0^1 v^{-m}\prod_j 1_{y_j\le v^2}\,dv.
$$
Since $\int_0^r z(y)dy$ vanishes for $r\le a$ and never exceeds $r$ (it equals $r$ for $r\ge b$), this gives (16).

## 6. Testing the response

Continue with the sequence in (13), abbreviating $U=U_n$, $t=t_n$, $T=T_n$, $D=\|P_T v_t\|$. By (5),
$$
\sqrt m\,I^*U=\frac{\sqrt{mB}}{D}\int_0^t R(t,u)(P_Tv_u)^{\otimes m}du. \tag{17}
$$
The part $u>T$ differs from $U^{\otimes m}$ by $o(1)$ in norm. Indeed for each bounded lag $w$, $P_Tv_{t-w}-\sqrt q U\to0$ uniformly by (11) on the chosen windows, expanding the squared norm. The response integrated over these recent windows tends to $d$, with arbitrarily small mass beyond a large fixed lag within them, by the uniform error choice and $\int r=d$. Finally $\sqrt{mB}\,q^{(m-1)/2}d=1$.

Fix $0<h<1$, $0<a<b<h^2$. We claim uniformly for $u\le T$ with $C(t,u)\ge qh$ that
$$
\langle Z_{a,b},v_u\rangle\ge\langle U,v_u\rangle-o(1). \tag{18}
$$
Take any sequence of such $u$; by forgetting, $u\to\infty$. Choose $H\to\infty$ sufficiently slowly so that $u-H\to\infty$ and the window limits used in (13) hold also at terminal time $u$ with age $H$. Write $W=P_{u-H}v_u$. Then $\|W\|\to\sqrt q$, $V=W/\|W\|$ is saturated and
$$
\left\|W-H^{-1}\int_{u-H}^u v_w dw\right\|\to0.
$$
Indeed the squared norm of the average tends to $q$ by averaging $c(|a'-b'|)$ on $[0,H]^2$; its inner product with $W$ tends to $q$ by averaging $c(H+a')$ on $[0,H]$ via (11). In both cases the errors tend to zero. By (7) and (13), the variation from $C(t,u)$ anywhere on this interval is bounded by
$$
\sqrt{H e(\lfloor u-H\rfloor)}+\left(H\int_0^T R(t,w)^2 dw\right)^{1/2}=o(1)
$$
by slowing $H$ further. From (13), $\langle U,W\rangle=\langle U,v_u\rangle+o(1)$ and $\langle U,V\rangle=C(t,u)/q+o(1)$. Hence (15) applies. Since $0\le W\le v_u$ coordinatewise and the band test is nonnegative, (18) follows. The same argument shows $C(t,u)\le q+o(1)$ for these pairs. The sequential argument proves uniformity without a common choice of $H$.

Contract (17) against $Z_{a,b}\otimes U^{\otimes(m-1)}$. Discard the nonnegative old contributions with $C(t,u)<qh$ and apply (18) to the rest. Their unweighted response mass is bounded by $(qh)^{-m} M_m(t)$, uniformly bounded by (6), so the uniform error integrates to $o(1)$. By (13), (16), and the recent part of (17),
$$
\limsup_n\frac{1}{d q^m}\int_0^{T_n}1_{C(t_n,u)\ge qh}\, C(t_n,u)^m R(t_n,u)du
\le (m-1)\int_{\sqrt a}^1 v^m dv . \tag{19}
$$
Here $\sqrt{mB}/D^{m+1}\to1/(dq^m)$. Taking $a,b\uparrow h^2$ gives precisely the predicted old tail $x\int_{qh}^q y^m dy$ after undoing the normalization. Thresholds at or above $q$ have zero old tail in the limit by $h\uparrow1$. On $[T_n,t_n]$ the response-weighted law converges to $1_{(q,1)}dy$ by the stationary limits and the substitution $r=-c'$, hence so do its tails at all thresholds. Finally (6), (8) and marginality give
$$
M_m(t)\to (\ell-1)/(pB)=(1-q^{m+1}+xq^{m+1})/(m+1).
$$
This proves the asserted mass limit and (1) along an arbitrary sequence.

## 7. Scalar closure

For any weak subsequential limit $\mu$ of $\mu_t$ (compactness follows from bounded masses), the open tails $(z,1]$ have mass at most $\mu_*([z,1])$ by (1) and the open-set bound. The reference law is atomless. With equal total masses this gives the stated stochastic domination, for instance by coupling the normalized measures by their increasing quantile functions. Thus increasing powers of $y$ integrate to at most their reference values. For $0\le k<m$, use the decreasing function $y^{k-m}$, infinite at zero, by continuous truncation from above. Its integral against $\mu_t$ is at most $M_k(t)$ even for $k=0$. This gives the lower bounds and proves the moment claims. Moreover if $\limsup M_k(t)\le M_k^*$ for one such $k$, every subsequential limit must be $\mu_*$: a strict quantile inequality on a set of positive length would give a strictly larger integral. Thus $\mu_t\Rightarrow\mu_*$. For $k<m-1$ the missing small levels in $M_{m-1}$ are bounded by $\epsilon^{m-1-k}M_k(t)$ on $[0,\epsilon]$. Consequently for every $k$ in (2) we have $M_{m-1}(t)\to M_{m-1}^*$, also directly for $k=m-1$ by its lower bound.

Integrating (3) from zero to $t$ yields
$$
1-R(t,0)=\int_0^t R(t,u)\big[\lambda(u)-Bm M_{m-1}(u)\big]du.
$$
The bracket tends to $\ell-B(1-q^m+xq^m)=1/(md)>0$ by marginality. On every fixed initial interval the integral tends to zero by $R\le C$ and forgetting. Bounding the bracket above and below by its limit plus or minus any small fixed error on the remaining interval shows $\chi(t,0)\to md$. Now $\nu_t$ has bounded masses and each subsequential limit agrees with $\nu_*$ away from zero by convergence of $y^m\nu_t$. Equality of total masses excludes an atom at zero. This proves (2), its reverse implication being immediate.

In fact (1) and the lower moment bounds alone imply $\limsup_{u\to\infty}[\lambda(u)-BmM_{m-1}(u)]\le1/(md)$, the opposite direction from what a direct upper bound on susceptibility would need. The argument does not assume equality there.
