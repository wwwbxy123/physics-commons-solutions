# A two-sided analytic profile for the Eggers similarity equations

**Claim (Milestone 1, part (a)).** There are real analytic functions $\varphi>0$ and $\psi$ on $\mathbb R$ satisfying

$$
\frac{\psi}{2}+\left(\frac{\xi}{2}+\psi\right)\psi'
 = \frac{\varphi'}{\varphi^2}+3\psi''+6\psi'\frac{\varphi'}{\varphi},
\qquad
-\varphi+\left(\frac{\xi}{2}+\psi\right)\varphi'=-\frac{\psi'\varphi}{2}.
\tag{E}
$$

Both limits of $\varphi(\xi)/\xi^2$ at the two infinities exist and are strictly positive and finite. Both limits of $\xi\psi(\xi)$ exist and are finite. Moreover,

$$
0.0304256713 < \min_{\mathbb R}\varphi < 0.0304256714.
$$

These dimensionless equations do not depend on the positive physical parameters. This is a computer-assisted existence proof, **not** a proof of attraction, stability, uniqueness, or pinch-off for the free-boundary equations in part (b).

The finite interval inequalities in this proof are certified by `verify.py` using Arb real balls. The argument constructs analytic data at the stagnation point, constructs genuine solutions at each infinity without assuming convergence of a far-field series, and integrates from these four starts to two matching points. Only six real parameters are needed. We use Brouwer's theorem for a continuous matching map; in particular we need no derivative estimate on the errors of either infinite-dimensional construction.

## 1. Regular coordinates and the matching box

Use $x=\sigma\xi$, $v(x)=\sigma\psi(\sigma x)$, $f(x)=1/\varphi(\sigma x)$ and $w=v'$, with $\sigma=1$ on the right of the stagnation point and $\sigma=-1$ on its left. Thus $x$ increases outward in either description, but need not be positive near the center. With $d=x+2v$, (E) for $d\ne0$ is equivalent to

$$
 f'=fq,\qquad v'=w,\qquad
 w'=\frac{v+dw}{6}+(f/3+2w)q,\qquad q=\frac{w-2}{d}.
\tag{1}
$$

Indeed the second equation of (E) gives $f'/f=q$; substitution gives the last differential equation. Reflection preserves this form. We prescribe $\xi=s$ as the stagnation point, so in these coordinates it is $x=S=\sigma s$. There we set $f=F$, $v=-S/2$, $w=2$.

The parameters are $p=c+\operatorname{diag}(r)\theta$, $\theta\in[-1,1]^6$, with the following exact decimal constants. The parameters $a_\sigma,b_\sigma$ will be the limits of $x^2 f,xv$ (thus $a_\sigma$ is the **reciprocal** of the requested profile coefficient).

| Parameter | Center $c$ | Radius $r$ |
|---|---:|---:|
| $s$ | -1.56991972970571511532653 | 1e-12 |
| $F$ | 32.85977875636584015757151 | 1e-13 |
| $a_+$ | 0.21571535495262324885673 | 1e-11 |
| $b_+$ | 0.07232283132531578172025 | 1e-11 |
| $a_-$ | 1653.690876490738746412437 | 1e-8 |
| $b_-$ | 57.043087802680547939052 | 1e-9 |

The central construction will be evaluated at the fixed $x_0$ below; each far-field construction at $X=40$. The intervening integrations use (1).

| Side | $x_0$ | Matching point $x_m$ | Steps from $x_0$ | Steps from $X$ |
|---|---:|---:|---:|---:|
| Right | $-93/64$ | $3/2$ | 378 | 656 |
| Left | $27/16$ | $4$ | 104 | 576 |

Throughout, $[p]_j$ denotes a power series coefficient and $|p|_{\ge j}$ the sum of absolute values of the coefficients of a polynomial from degree $j$ up, with $|p|_* = |p|_{\ge0}$. These norms bound the corresponding sums on the closed unit disk. In polynomial bounds, the verifier encloses each coefficient over the entire relevant two-parameter box.

## 2. Analytic passage through the singularity

Let $H=1/8$, $t=x-S=Hz$, $\mathcal E=z\partial_z$. Given $w$, use

$$
 V(w)=-S/2+t\int_0^1w(\rho z)\,d\rho,\qquad
 D(w)=1+2\int_0^1w(\rho z)\,d\rho.
$$

Then $v=V(w)$ solves $v'=w$, and $d=tD(w)$. The equations for $f,w$ become

$$
 \mathcal E(f,w)=\mathcal G(f,w)=
 \left(\frac{f(w-2)}{D},\quad
 \frac{t(V+tDw)}6+\frac{(f/3+2w)(w-2)}{D}\right).
\tag{2}
$$

### Polynomials and residuals

Take $P,Q$ of degree at most 32 for $f,w$, respectively, with $P_0=F,Q_0=2$. In this section use $L=D(Q)$ and $V=V(Q)$. Set to zero the coefficients through degree 32 of

$$
 R_1=L\mathcal EP-P(Q-2),\qquad
 R_2=L\mathcal EQ-Lt(V+tLQ)/6-(P/3+2Q)(Q-2).
$$

This defines the coefficients recursively. At order $k\ge1$, first use $R_2$: the coefficient multiplying $Q_k$ is $5k-F/3-4$, and $P_k$ does not enter. Indeed $L_0=5$, $[\mathcal EQ]_0=0$, $[Q-2]_0=0$ and the term containing $V$ carries $t$. Next $R_1$ has coefficient $5k$ for $P_k$, with $Q_k$ already found. These divisors are nonzero at **all** positive integer orders since $32.8<F<32.9$. In `core`, missing coefficients in convolutions are zero; the right sides for the new coefficients are the negatives of the residual coefficients with the unknowns omitted. The integration formulas use $L_k=2Q_k/(k+1)$ for $k\ge1$ and $V_{k+1}=H Q_k/(k+1)$, including the degree-33 term of $V$.

For both signs the following inequalities are checked:

$$
 |P|_{\ge1}<0.25,\quad |Q-2|_*<0.09,\quad
 |L-5|_*<0.1,\quad |V|_*<2,\quad
 |R_i|_{\ge33}<\epsilon_c=10^{-24}.
\tag{3}
$$

Low coefficients are zero by construction, not by a test for intervals containing zero. The residual bounds use **untruncated** polynomial products after the coefficients have been computed.

### Analytic corrections

Use the Banach space of pairs $e(z)=z^{33}g(z)$ with $g$ continuous on the closed complex unit disk and holomorphic inside, normed by the supremum of the componentwise maximum of $|g|$. On the closed ball of radius $\epsilon_c$, define

$$
 \mathcal T(e)(z)=\int_0^1\left[\mathcal G((P,Q)+e)-\mathcal E(P,Q)\right](\rho z)\,\frac{d\rho}{\rho}.
$$

By (3) the corrected functions have $|f|<34$, $|w-2|<0.1$, $|w|<3$, $4<|D|<6$, $|V|<3$. If $\delta=\|e-\tilde e\||z|^{33}$, then the changes in $D,V$ at $z$ are bounded by $2\delta,H\delta$ respectively. Thus the change in $(w-2)/D$ is at most $(1/4+0.2/16)\delta\le0.27\delta$. Both components of $\mathcal G$ change by less than or equal to $10\delta$: for the first, use $0.1/4+34(0.27)<10$; for the second use

$$
 H(H+12H)/6+(7/3)(0.1/4)+18(0.27)<10.
$$

At zero correction the integrand before the factor $1/\rho$ is bounded by $\epsilon_c|\rho z|^{33}/4$ by (3). Hence the integral is well defined in the space, has Lipschitz constant at most $10/33$ and maps the ball into itself. For a holomorphic $h$ vanishing at zero, applying $\mathcal E$ to $\int_0^1 h(\rho z)\,d\rho/\rho$ recovers $h(z)$ by termwise integration in the open disk. Thus the fixed point gives (2). It is real on real arguments, by iteration from zero, and varies continuously with the parameters by uniform contraction. In $v$ the error relative to $V(Q)$ is at most $H\epsilon_c$.

In particular $f>0$ for real $|z|\le1$, and $D>4$ there. Off $z=0$ this solves (1); at $z=0$ the original equations (E) hold by continuity. The two sign choices give the **same analytic germ** in $\xi$: reflection takes one germ to a solution in the opposite coordinates with the stated initial data, and the coefficient recursion is unique to all orders. The check $1/2<(x_0-S)/H<1$ ensures the starts are inside these disks. This construction does not glue arbitrary one-sided smooth solutions at a singular point.

## 3. Solutions at infinity

Use new variables, separately on each side:

$$
 y=\log(x/X),\quad z=e^{-2y},\quad u=x^{-2}=\lambda z,\quad \lambda=X^{-2},
 \qquad (A,B,C)=(x^2 f,xv,x^2w),\qquad D=1+2uB.
$$

Now $y\ge0$, a dot denotes $d/dy$, and $d=xD$. Direct substitution in (1) gives

$$
 \dot A=U:=\frac{Au(C+4B)}D,\qquad \dot B=B+C,
 \qquad \dot C=\beta(B+C)+W,
\tag{4}
$$

$$
 \beta=\frac1{6u},\qquad W=(2+B/3)C+(A/3+2C)\frac{uC-2}{D}.
$$

In particular the large positive coefficient $\beta$ must not be treated as a forward stable term.

### Finite approximants

In this section let $P,Q,T$ approximate $A,B,C$ by polynomials in $z$ of degree at most 60. Use $P_0=a_\sigma$, $Q_0=b_\sigma$, $T_k=-(2k+1)Q_k$ for $0\le k\le60$, so $\dot Q=Q+T$ exactly. On polynomials $\dot P=-2zP_z$, and similarly for the others. Put $L=1+2uQ$. The two cleared residuals are

$$
 R_A=L\dot P-Pu(T+4Q),
$$

$$
 R_C=L(\dot T-2T-QT/3)-L\frac{Q+T}{6u}-(P/3+2T)(uT-2).
$$

These are polynomials because $[Q+T]_0=0$. For $k=1,\ldots,60$, set $[R_A]_k=[R_C]_{k-1}=0$. Explicitly, with $j=k-1$,

$$
 P_k=\frac{\lambda}{2k}[2Q\dot P-P(T+4Q)]_j,
$$

$$
 Q_k=\frac{\lambda}{2k}
 [2Q(Q+T)+2LQT+(2P+12T)(uT-2)-6L(\dot T-2T)]_j.
$$

For the second recursion use $[Q+T]_k=-2kQ_k$ in the term with $1/u$. Only earlier coefficients occur on the right. In `tail`, division of $Q+T$ by $z$ shifts the coefficients down one place. The verified bounds are

$$
 a_\sigma>0.1,\quad |P|_*<1900,\quad |Q|_*<74,\quad |T|_*<99,
 \quad |P|_{\ge1}<a_\sigma/2,
 \qquad |R_i|_{\ge60}<\epsilon_t=10^{-21}.
\tag{5}
$$

No infinite asymptotic series is summed. The exact errors of (4) at the polynomial triple are $r_A=R_A/L$, $0$, $r_C=R_C/L$, with $|r_i|\le 2\epsilon_t e^{-120y}$.

### Tail correction and elimination of the growing mode

Write $(A,B,C)=(P,Q,T)+e$. Work in the complete space of continuous real triples on $[0,\infty)$ with finite norm

$$
 \|e\|=\sup_{y\ge0}e^{120y}\max(|e_A(y)|,10|e_B(y)|,|e_C(y)|).
$$

Restrict to the ball of radius $\epsilon_t$. Throughout this ball, $|A|<2000$, $|B|<75$, $|C|<100$, $D>0.9$ by (5). For two corrections let $\delta=\|e-\tilde e\|e^{-120y}$. At the same $y$, the input changes are bounded by $\delta,\delta/10,\delta$, so $|\Delta D|\le\delta/8000$, $|\Delta(1/D)|\le\delta/6000$. The changes in $U,W$ are bounded by $3\delta,40\delta$ respectively. Explicit upper bounds for the two multipliers are

$$
 \frac{400/0.9+2000(1.4)/0.9+2000(400)/6000}{1600}<3,
$$

$$
 27+100/30+\frac{(7/3)2.1}{0.9}+\frac{867}{1600(0.9)}+\frac{867(2.1)}{6000}<40.
$$

Denote differences from the polynomial values by $\Delta_e U,\Delta_e W$. Define an operator by

$$
 (\mathcal T e)_A(y)=-\int_y^\infty (\Delta_e U-r_A)(s)\,ds,
 \qquad (\mathcal T e)_B(y)=-\int_y^\infty(e_B+e_C)(s)\,ds,
$$

$$
 (\mathcal T e)_C(y)=-\int_y^\infty K(y,s)(\beta e_B+\Delta_e W-r_C)(s)\,ds,
 \qquad K(y,s)=\exp\left(-\int_y^s\beta(h)\,dh\right).
$$

We have $0<K\le1$ and $\int_y^\infty K(y,s)\beta(s)\,ds=1$ by differentiating in $s$. The weighted bounds on the three outputs, in units of $\epsilon_t$, are at most

$$
 (3+2)/120,\qquad 11/120,\qquad 1/10+(40+2)/120.
$$

The Lipschitz estimates are the same with the two residual contributions $+2$ deleted. The map is thus a contraction into the ball. Differentiating the fixed point equations gives (4), including $+\beta e_C$ in the third correction equation. This terminal integration removes the exponentially growing homogeneous mode. Iterates from zero are continuous in the parameters at each $y$ by the bounds on the integrands, and convergence is uniform, hence the solution data at $X$ vary continuously. Real analyticity at finite $x$ follows from the analytic ODE (1) since $d>0$.

We obtain $A>a_\sigma/2-\epsilon_t>0$, $0<f<2000/X^2$, $d>0$ and $(A,B)\to(a_\sigma,b_\sigma)$. Thus the far-field conditions hold, and $\varphi$ tends to infinity on each end. At $X$ the polynomial starting values for $(f,v,w)$ are $(P(1)/X^2,Q(1)/X,T(1)/X^2)$ with absolute errors at most

$$
 (\epsilon_t/X^2,\ \epsilon_t/(10X),\ \epsilon_t/X^2).
$$

## 4. Finite interval enclosures

Here are the details justifying the remaining computations. Write $Y=(f,v,w)$, and $\mathcal F(x,Y)$ for the vector field in (1). All box operations described below are inclusions, not estimates based on samples. Ball matrices can be viewed as entrywise boxes. The symbols $m(\cdot)$ below denote componentwise ball midpoints.

### Input boxes retaining parameter dependence

Each of the four starts depends on two unit variables $\alpha$ from $\theta$: the first pair for the two central starts and the corresponding last pairs for the two tails. Maintain an enclosure

$$
 Y(\alpha)\in c_0+S_0\alpha+E_0,\qquad \alpha\in J_2=[-1,1]^2.
\tag{6}
$$

The quantities $c_0,S_0$ are allowed to be interval arrays. Initially $c_0$ encloses the polynomial value at the box center, $S_0$ encloses its two partial derivatives on the whole box, and $E_0$ is the symmetric error box from Section 2 or 3. This inclusion follows by integrating along the straight segment from $0$ to $\alpha$. The four entries of `Jet` are the value at zero, the range, and the two derivatives of the **polynomial construction** with respect to the normalized parameters; the program uses the sum, product and quotient rules, including the parameter dependence of $(x_0-S)/H$. No derivative of an unknown correction is taken.

### A single step

The forward mesh uses $h=1/128$ at $x<2$ and $h=1/32$ thereafter; backward it uses $h=-1/16$ at $x>4$ and $h=-1/32$ otherwise. All mesh abscissae are exact dyadics. Let $Y_0=c_0+S_0 J_2+E_0$, $I=x+h[0,1]$. The function `tube` finds a box $Z$ and checks

$$
 Y_0+h[0,1]\mathcal F(I,Z)\subset\operatorname{int}Z,
 \qquad d>0,\quad 0<f,\quad f\cdot 0.0304256713<1
 \quad\text{on } I\times Z.
\tag{7}
$$

The inclusion itself suffices: $Y_0$ lies inside $Z$ and the integral equation precludes a first exit; compactness and regularity then give existence through the step. In particular the entire true graph is covered, not only the grid values.

For start $Y$ at abscissa $x$ use the Taylor variable $\zeta$ with abscissa $x+h\zeta$. The procedure `ode` computes Taylor coefficients $Y_k$ at $\zeta=0$ using $(k+1)Y_{k+1}=h[\mathcal F]_k$. More explicitly $d=x+h\zeta+2v$, and

$$
 q_k=\frac{w_k-2\mathbf1_{k=0}-\sum_{j=1}^k d_jq_{k-j}}{d_0};
$$

the other products follow (1) by convolution. Let $P_h(Y)=\sum_{k=0}^{23}Y_k(x,Y)$, suppressing $x$ from the notation for the map. By real Taylor's theorem the endpoint belongs to

$$
 P_h(Y)+Y_{24}(I,Z).
$$

Indeed each component's remainder is the scaled derivative of order 24 at some point of the step, which is enclosed by the same recurrence started there, with the same $h$. No convergence assumption about an infinite time series is needed.

To avoid losing the signs of linear effects, `jac` bounds $J=\partial_Y P_h(Y_0)$ by formal differentiation. Along the time series let $b=f/d$, $r=(f/3+2w)/d$; then

$$
 \partial_Y\mathcal F=
 \begin{pmatrix}
 q & -2qb & b \\
 0 & 0 & 1 \\
 q/3 & (1+2w)/6-2qr & d/6+2q+r
 \end{pmatrix}.
$$

Let $L_k$ be the coefficients of $h\partial_Y\mathcal F$ through order 22, evaluated with the initial box $Y_0$. The derivative coefficients satisfy

$$
 T_0=I_3,\qquad (k+1)T_{k+1}=\sum_{j=0}^k L_{k-j}T_j,\qquad J=\sum_{k=0}^{23}T_k.
$$

This follows by differentiating the Taylor recurrence with respect to the initial state, or equating coefficients of the variational equation. It bounds the derivative of the **finite Taylor polynomial**, not the derivative of the full flow, so no derivative remainder is needed.

The program checks that $m(c_0)\in Y_0$. Form the intervals

$$
 V=P_h(m(c_0))+Y_{24}(I,Z),\qquad L=J S_0.
$$

The update in `flow` is

$$
 c_1=m(V),\qquad S_1=m(L),\qquad
 E_1=(V-m(V))+(L-m(L))J_2+J(E_0+c_0-m(c_0)).
\tag{8}
$$

To see (6) propagated, apply the mean-value integral for $P_h$ from $m(c_0)$ to the true start. The averaged derivative lies in the convex box $J$; splitting the result into its constant, linear and remaining parts yields (8). This proves the enclosure by induction for all steps. Interval endpoints and errors include rounding.

## 5. Simultaneous matching

Let $\mathcal H(\theta)\in\mathbb R^6$ be the differences between the states coming from the center and from infinity at the indicated matching points, three entries per side. This is a **continuous** function on the entire cube by Sections 2–4 and continuous dependence for the regular equation. The final enclosures have exact midpoint linear coefficients. `main` assembles

$$
 \mathcal H(\theta)\in v_0+G\theta+E,
$$

where $G$ places the two central columns in positions 1–2 and the negated outer columns in positions 3–4 or 5–6; $v_0,E$ are the differences of the corresponding constant and error boxes. A dyadic $6\times6$ matrix $Q$ is proposed by taking the midpoint of an approximate inverse of $G$. No accuracy assumption on the inversion is required: with $J_6=[-1,1]^6$ the independent checks are

$$
 (I_6-QG)J_6\subset(-10^{-18},10^{-18})^6,
 \qquad
 (I_6-QG)J_6-Q(v_0+E)\subset(-10^{-5},10^{-5})^6.
\tag{9}
$$

The first bound implies $\|I_6-QG\|_{\infty}<1$ in the induced operator norm, so $QG$, and hence $Q$, is invertible. The second shows that $\theta\mapsto\theta-Q\mathcal H(\theta)$ maps the cube into itself. Brouwer gives a fixed point, at which $\mathcal H=0$.

At that parameter, each match identifies all three components at a regular point, so uniqueness for (1) joins the solutions analytically. At $s$ the analytic germs already agree. In the outward coordinates $d>0$ everywhere except at the center, by Sections 2–4. Thus the original solution has exactly one stagnation point. The required far-field limits are $1/a_\sigma$ and $b_\sigma$ on the respective sides.

## 6. The global minimum and reproducibility

Write $m_-=0.0304256713$, $m_+=0.0304256714$. Bounds (5), (7) already imply $0<f<1/m_-$ outside the central pieces. On each central disk's real diameter `minimum` covers $[-1,1]$ by $4096$ equal intervals, each with midpoint $m$ and radius $r=1/4096$. For $z$ in any such interval we have

$$
 f(z)\in P(m)+P'(m+[-r,r])[-r,r]+[-\epsilon_c,\epsilon_c]
$$

by the real mean-value theorem and Section 2. The test checks positivity and $f m_-<1$ for these boxes. It also checks $f m_+>1$ at $z=0.27$ on the left, using $P(0.27)+[-\epsilon_c,\epsilon_c]$. This point is inside the portion used, since the outward integration begins at $z>1/2$. The profile tends to infinity at both ends and is continuous, so it attains its minimum. The strict bounds above give the claimed enclosure.

Run `python -I -B -W error verify.py` with `python-flint` 0.9.0. `check_output.txt` records the output. The computation uses 168-bit Arb arithmetic, enclosing decimal input strings as balls, and no unverified floating-point step. All comparisons used as bounds must succeed as interval inequalities. `residual` additionally checks low-order coefficients for consistency with zero; their exact cancellations were proved above. The numerical constants used to locate the initial parameter cube have no separate evidentiary role. The computational assumptions are the correctness of Python integer operations and the interval, polynomial, series and matrix operations in the indicated library.
