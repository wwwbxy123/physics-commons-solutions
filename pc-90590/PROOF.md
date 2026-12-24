# Quantum diffusion by centered trace estimates

## Statement

Let $d=2$ or $3$. On $\ell^2(\mathbb Z^d)$ take

$$
 H=\Delta+\lambda V,\qquad (\Delta f)(x)=\sum_{|y-x|=1} f(y),
$$

with independent real standard normal $V(x)$ acting by multiplication. Write $p_t(x)=|(e^{-itH})_{0x}|^2$. The operator is self-adjoint on the multiplication domain, since the hopping is bounded. Set

$$
 \kappa_2=1/3,\qquad \kappa_3=1/2.
$$

**Theorem.** For every $\delta>0$ there are $c_\delta,C_\delta>0$ such that for sufficiently small $\lambda>0$, with probability at least $1-C_\delta\lambda^{1000}$, simultaneously for

$$
 C_\delta\lambda^{-2}\le T\le \lambda^{-2-\kappa_d+\delta},
$$

one has

$$
 \frac1T\int_0^T\sum_x |x|^2p_t(x)\,dt\ge c_\delta\lambda^{-2}T,
 \qquad
 \frac1T\int_0^T\sum_{|x|\ge C_\delta\lambda^{-1}\sqrt T}p_t(x)\,dt\le\delta.
$$

There is no energy filter. The proof uses positivity to discard a small exceptional energy set only after estimating the resolvent of the original point mass.

### Method and comparison

We use the resolvent strategy of Black, Drogin and Hernández [BDH], with the same hopping and disorder conventions. Their v2 preprint gives exponents $2/13$ and $2/9$ in the corresponding error estimates. For $s=\lambda^2/\eta\ge1$ the errors in their Theorem 5.2 are $\lambda^{1/2}s^{13/4}$ and $\lambda^{3/4}s^{27/8}$. See also their estimates (5.6), (5.8) term II, and (5.12). We derive all estimates needed here, including the free restriction bound, without assuming a result of that preprint.

We first use a resolvent identity at a width just above $\lambda^2$ to gain a square root of $s$ in the column estimate at the restriction exponent. We then test the equation for the squared resolvent with characters. Translation invariance converts a diagonal expectation into a normalized trace. Cycling the trace puts a centered diagonal next to a second diagonal that can also be centered. A first application bounds the mean resolvent in normalized trace norm. This gives a better averaged Ward bound for columns with a deterministic multiplier on the right. Applying the centering argument again yields an error of order $\lambda^{2a}s^2$ up to logarithms, with $a=1/2,3/4$ respectively, before inversion of the scalar equation. The inversion costs $s$, giving $\kappa_d=2a/3$.

## 1. Setup and free estimates

Work first on the torus $\Lambda=(\mathbb Z/L\mathbb Z)^d$ with $L$ odd, $L\asymp\lambda^{-40}$, identified with centered representatives. Use counting measure in space, and let $\tau$ be the trace divided by $n=L^d$. Norms of matrices without subscripts are $2\to2$ norms. Write $e_x$ for the unit vector at $x$. The finite Hamiltonian has periodic hopping and independent standard normals. Its resolvent is $R=(H_L-E-i\eta)^{-1}$. The free dispersion on the frequency torus is

$$
 \omega(p)=2\sum_{j=1}^d\cos p_j.
$$

Let $K$ be a finite union of closed nondegenerate intervals inside $(-2d,2d)$ avoiding $0$ and the critical values $2d-4j$, $0\le j\le d$. All estimates are uniform on $K$ with constants allowed to depend on $K$. We may use slightly larger such intervals in free estimates. Let $\rho$ be the density of the pushforward of normalized Lebesgue measure $dp/(2\pi)^d$ by $\omega$. It is smooth and strictly positive near $K$ by the submersion theorem, with surface measure weighted by $(2\pi)^{-d}/|\nabla\omega|$. The omitted levels have zero volume, so $K$ can be chosen with $\int_K\rho$ arbitrarily close to one.

Let $g(w)=\int (t-w)^{-1}\rho(t)\,dt$ for $\Im w>0$. Uniformly near $K$ it extends continuously from above with $\Im g(E+i0)=\pi\rho(E)$. Indeed, on a fixed small symmetric interval about $\Re w$, subtract the constant density at its center; the difference quotient is bounded and converges under integration, and the constant integrates explicitly. The complementary integral is continuous. The free torus diagonal $g_L(w)=\tau(\Delta_L-w)^{-1}$ differs from $g(w)$ by $O(L^{-1}(\Im w)^{-2})$ by a grid Riemann sum using the first derivative.

Put $\ell=1+|\log\lambda|$. The symbol $\lesssim_{\log}$ allows a factor $C\ell^C$ with fixed $C$, also depending on any fixed moment or tail order under consideration. We say an event has overwhelming probability if its complement has probability $O_D(\lambda^D)$ for every fixed $D$. This terminology for a family of parameters refers first to each deterministic parameter with uniform constants. Polynomially many such events can be intersected. All random resolvent expressions used below have deterministic polynomial bounds since $\eta\ge\lambda^3$; thus overwhelming exceptions in bounds for fixed moments are negligible.

### Surface decay

Define $\beta=1/2$ in dimension two and $\beta=3/4$ in dimension three. For the level measure $\mu_t$ with the coarea weight above, uniformly on regular intervals as specified for $K$,

$$
 |\widehat\mu_t(x)|\le C(1+|x|)^{-\beta},\qquad x\in\mathbb Z^d. \tag{1}
$$

Here are details of the finite type calculation. At a stationary point of a linear phase on the surface, its Hessian in tangent coordinates is a nonzero multiple of $\operatorname{diag}(c_j)$ restricted to $s^\perp$, where $c_j=\cos p_j$, $s_j=\sin p_j$. This follows by twice differentiating the level equation. In dimension two the tangent quadratic form on $(s_2,-s_1)$ equals $(c_1+c_2)(1-c_1c_2)$, nonzero on the indicated levels.

In dimension three, a nonsingular tangent Hessian gives decay of order $|x|^{-1}$. With exactly one zero $c_i$, the form is nonsingular since the other two coordinates parameterize the tangent plane. If all $c_i$ are nonzero, degeneracy requires that the null direction be $v=(s_i/c_i)_i$ and $\sum s_i^2/c_i=0$: the image of a null vector under the diagonal matrix must be normal. The rank is then one. The cubic in the null direction is a nonzero multiple of $\sum_i s_i v_i^3$. To see this use a surface graph over the tangent plane; the graph height has zero first and zero pure null second derivative there, and differentiate the level equation three times. With $u_i=1/c_i$, $S=\sum u_i=\sum c_i=t/2$ and $P=\prod u_i$, we get

$$
 \sum_i s_i v_i^3=\sum_i(u_i^3-2u_i+1/u_i)=(S^2-1)(S-3P).
$$

Indeed $\sum_{i<j} u_i u_j=SP$. Here $S^2=1$ is excluded, and $S/P=\sum_{i<j}c_i c_j=3$ would force a critical point. The cubic is nonzero.

With two zero cosines, use permutations and sign changes to write the point as $(\pi/2,\pi/2,z_0)$. Write the coordinates nearby as $(\pi/2+w+u,\pi/2+w-u,z_0+v)$ where

$$
 w=\arcsin\frac{\cos(z_0+v)-\cos z_0}{2\cos u}.
$$

The stationary phase up to scaling and an additive constant is $F=2w+(\sin z_0)v$. At zero, $F_{vv}=-\cos z_0\ne0$, $F_{uv}=0$, $F_{uuv}=-\sin z_0\ne0$ and $F(u,0)=0$. The two nonvanishings use $t\notin\{0,\pm2\}$. Eliminating $v$ by $F_v(u,v(u))=0$ gives fourth derivative $-3F_{uuv}^2/F_{vv}\ne0$ in $u$ at zero, by Taylor expansion. Three zero cosines are excluded.

For clarity, the oscillatory integral argument behind (1) is local in the point, level and unit phase direction. Off stationary points integrate by parts. In two variables choose the second coordinate $v$ with nonzero phase second derivative, and at the base point diagonalize the Hessian. The implicit function theorem and Taylor expansion in $v$ about its critical point give a smooth coordinate change making the phase $f(u)\pm y^2$. In the nonsingular case $f''\ne0$; in the cubic case $f'''\ne0$ since eliminating $v$ does not change the pure null cubic; the last case above gives $f^{(4)}\ne0$. These lower bounds persist on small neighborhoods, also in the parameters. The one-dimensional oscillatory integral bound for a phase with $|f^{(k)}|\ge c$ gives $O(r^{-1/k})$ at frequency $r\ge1$ for uniformly smooth compactly supported amplitudes. One proof for $k\ge2$ is to remove $|f'|\le b$, of length $O(b^{1/(k-1)})$ by divided differences of $f'$ on $k$ separated points of that set (one can choose separation at least its length divided by $2k$). Integrate by parts on the remaining bounded number of monotonicity pieces of $f'$ for $O((rb)^{-1})$, then choose $b=r^{-(k-1)/k}$. The number of pieces is bounded by Rolle's theorem. Apply this first in $y$ with $k=2$, also to the derivative of the amplitude in $u$, then in $u$. The one-variable surface case needs only $k=2$. A finite smooth partition on the compact parameter and surface sets proves (1).

### A square root of a free multiplier

Set

$$
 p=2(1+\beta)/\beta,\qquad \eta_0=\lambda^2\ell^8,
 \qquad D=|\Delta_L-E-i\eta_0|^{-1/2}.
$$

We need

$$
 \|D\|_{2\to p}\lesssim_{\log}1,\qquad \|D e_x\|_2^2\le C\ell. \tag{2}
$$

The second follows by integrating $|\omega-E-i\eta_0|^{-1}$ with the bounded local density and using the grid error $O(L^{-1}\eta_0^{-2})$. For the first, consider the continuous-frequency multiplier $m_0=|\omega-E-i\eta_0|^{-1}$ on the infinite lattice, split by a smooth energy cutoff equal to one near $K$ and supported in the larger regular intervals. Away from the cutoff region the complementary multiplier is bounded and maps $\ell^{p'}$ to $\ell^p$ by $\ell^2$ inclusion, where $p'=p/(p-1)$. The kernel of the near part is the integral of $\widehat\mu_t$ times the cutoff and $|t-E-i\eta_0|^{-1}$. Localize it in space by a smooth dyadic partition in $|x|$ at scales $J\ge1$ (including a central piece). The $1\to\infty$ norm at scale $J$ is $O(\ell J^{-\beta})$ by (1). The $2\to2$ norm is $O(\ell J)$: the Fourier series of the spatial cutoff is bounded by $C_N J^d(1+J\operatorname{dist}(p,0))^{-N}$ by summation by parts, and its convolution with $\mu_t$ is $O(J)$ since $\mu_t(B(p,r))\le C r^{d-1}$ by the regular charts. Interpolation with weight $2/p$ on the second bound gives $O(\ell)$ from $p'$ to $p$ because $-\beta(1-2/p)+2/p=0$.

For the passage to finite volume keep scales $J\le\lambda^{-10}$. The kernel of the near part is bounded by $C_N\eta_0^{-N-1}(1+|x|)^{-N}$ by ordinary differentiation of the multiplier and integration by parts. Thus the remaining tail has $\ell^1$ norm $o(1)$, for example with $N=20$. Periodization gives exactly the sampled multiplier by absolute convergence. The periodized retained sum has the same $p'\to p$ bound up to a dimensional factor: on the central cube it acts by ordinary convolution on the input copied to the $3^d$ adjacent and central cubes, since the retained kernel has radius less than $L/2$. The complementary multiplier is still bounded. Thus $\|D^2\|_{p'\to p}\lesssim_{\log}1$, which gives (2) by duality and $\|Df\|_2^2=\langle f,D^2 f\rangle$.

## 2. Resolvent columns and fluctuations

Let $R_0=(H_L-E-i\eta_0)^{-1}$, which here denotes a **random** resolvent. With overwhelming probability,

$$
 \|\lambda D V D\|\le \ell^{-2}.
$$

Indeed for a Gaussian sum $X=\sum_j g_j A_j$ of Hermitian matrices with independent standard normals and $\sigma^2=\|\sum A_j^2\|$, integration by parts gives

$$
 \mathbb E\tau X^{2k}=\sum_{j}\sum_{l=0}^{2k-2}
 \mathbb E\tau A_j X^l A_j X^{2k-2-l}
 \le (2k-1)\sigma^2\mathbb E\tau X^{2k-2}.
$$

In an eigenbasis of $X$ use the weighted arithmetic-geometric mean on the two absolute eigenvalue powers and symmetry of $|(A_j)_{ab}|^2$; for $k=1$ the inequality is direct. For $A_x=\lambda D e_x e_x^*D$, (2) gives $\sigma^2\le C\lambda^2\ell/\eta_0=C\ell^{-7}$. Iteration and Markov with $k=\lceil\ell\rceil$ bound the failure probability by $n[(2k-1)\sigma^2\ell^4]^k\le n(C\ell^{-2})^k$, smaller than every power of $\lambda$.

Writing $U=D(\Delta_L-E-i\eta_0)D$ (unitary), we have $R_0=D(U+\lambda DVD)^{-1}D$. On this event (2) gives

$$
 \|R_0\|_{2\to p}\lesssim_{\log}\lambda^{-1},\qquad
 \|R_0e_x\|_p\lesssim_{\log}1,\qquad
 |(R_0)_{xx}-g_L(E+i\eta_0)|\le C\ell^{-1}. \tag{3}
$$

The last inequality uses the difference of the two middle inverses bounded by $2\ell^{-2}$. Interpolating the first with $\|R_0\|\le\eta_0^{-1}$ gives $\|R_0\|_{2\to4}\lesssim_{\log}\lambda^{-1-\gamma}$ where

$$
 \frac14=\frac{\gamma}{2}+\frac{1-\gamma}{p},\qquad a=1-2\gamma.
$$

For $d=2$ these parameters are $(p,\gamma,a)=(6,1/4,1/2)$ and for $d=3$ they are $(14/3,1/8,3/4)$.

Fix $0<\epsilon<\kappa_d$. Throughout the estimates take

$$
 \lambda^{2+\kappa_d-\epsilon}\le\eta\le\eta_0,
 \qquad s=\max(1,\lambda^2/\eta),\qquad r=\lambda^a s.
$$

In particular $s r^2\le\lambda^{3\epsilon}$ since $3\kappa_d=2a$. For $G=R$ or $R^*$, the identity $R=R_0+i(\eta-\eta_0)R_0R$ and its conjugate imply, on the event of (3),

$$
 \begin{aligned}
 \|Gv\|_4 &\lesssim_{\log}\lambda^{-1-\gamma}(\|v\|_2+\lambda^2\|Gv\|_2),
 &\|G\|_{2\to4}&\lesssim_{\log}\lambda^{-1-\gamma}s,\\
 \|G e_x\|_p &\lesssim_{\log}1+\lambda\|G e_x\|_2,
 &\|G e_x\|_2^2&=\eta^{-1}\Im R_{xx}.
 \end{aligned} \tag{4}
$$

The last equality is the Ward identity $\Im R=\eta R^*R=\eta RR^*$. In particular the $2$-norm of the column is bounded by $\lambda^{-1}\sqrt{s}\,|R_{xx}|^{1/2}$, and the $p$-norm by $C\ell^C\sqrt{s}(1+|R_{xx}|^{1/2})$. Interpolating the column bounds gives

$$
 \|G e_x\|_4\lesssim_{\log}\lambda^{-\gamma}\sqrt{s}\,(1+|R_{xx}|^{1/2}). \tag{5}
$$

### Continuity hypothesis

Let $\theta=\mathbb E R_{00}=\mathbb E R_{xx}$ by translation symmetry. Assume temporarily that

$$
 |\theta-g(E+i0)|\le c_K, \tag{6}
$$

with $0<c_K<\tfrac12\min_K\pi\rho$. In particular $|\theta|\le C_K$ and $\Im\theta$ is bounded below. This holds strictly at $\eta_0$ by (3) and the free estimates. We will close (6) by continuity.

For any fixed $k\ge2$, smooth scalar $F$ of the Gaussian vector satisfies

$$
 \|F-\mathbb EF\|_{L^k}\le C_k \big\|\,|\nabla F|\,\big\|_{L^k}. \tag{7}
$$

Indeed subtract an independent copy using Jensen and integrate the derivative along $g\cos u+g'\sin u$, $0\le u\le\pi/2$. The velocity is an independent standard Gaussian at each $u$, so Minkowski and scalar Gaussian moments give (7), also for complex $F$.

Writing $P_y=e_y e_y^*$ we have $\partial_y R=-\lambda R P_y R$, with $\partial_y$ differentiation in $V(y)$. Thus $|\nabla R_{xx}|\le\lambda\|R^* e_x\|_4\|R e_x\|_4$. By (5) and (7),

$$
 \|R_{xx}-\theta\|_{L^k}\lesssim_{\log} r(1+\|R_{xx}\|_{L^k}).
$$

Here and below the exceptional event of (3) contributes less than any prescribed power by the polynomial bounds. Since $r$ is power-small we absorb the rightmost norm using (6), obtaining $\|R_{xx}-\theta\|_{L^k}\lesssim_{\log} r$. Taking sufficiently high fixed moments and a union bound yields $\max_x |R_{xx}|\le C_K$ with overwhelming probability. Call its intersection with the event of (3) the good event.

For a deterministic matrix $A$ with $\|A\|\le1$ write $B=\eta R A R^*$. On the good event every row and column of $R,R^*,B$ has fourth norm $\lesssim_{\log}\lambda^{-\gamma}\sqrt s$. For $B$ this follows from (4) and $\eta\lambda^{-1-\gamma}s\eta^{-1/2}\lesssim_{\log}\lambda^{-\gamma}\sqrt{s}$, also using $A^*$ for the rows. Since

$$
 \partial_y B=-\lambda(RP_y B+B P_y R^*),
$$

Hölder and (7) now give, for $F=R,R^*,B$,

$$
 \|(F-\mathbb EF)_{xx}\|_{L^k}\lesssim_{\log}r. \tag{8}
$$

## 3. Twice-centered estimates

Use $\mathcal D(F)$ for diagonal extraction as a diagonal matrix and write $D_F=\mathcal D(F-\mathbb EF)$. Define deterministic matrices

$$
 M=(\Delta_L-E-i\eta-\lambda^2\theta)^{-1},\qquad m=\lambda^2 M.
$$

Under (6), $\|m\|\le C$, $\tau(m^*m)\le C\lambda^2$ by Ward for $M$ and the free diagonal estimate. The exact identity $R=M-M(\lambda V+\lambda^2\theta)R$ and Gaussian integration by parts yield

$$
 \mathbb E R-M=m\,\mathbb E(D_R R). \tag{9}
$$

Indeed $\mathbb E(VR)=-\lambda\mathbb E[\mathcal D(R)R]$. The centering in (9) uses only translation invariance.

For deterministic $N$ with $\|N\|\le C$ and $\tau N^*N\le C\lambda^2$, put

$$
 W(F,N)^2=\frac1n\sum_x\mathbb E|((F-\mathbb EF)N)_{xx}|^2,
 \qquad Q(F,N)^2=\frac1n\sum_x\mathbb E\|FN e_x\|_4^2.
$$

The derivative formulas and (7), with the row bounds on the good event, give for $F=R,R^*,B$ and any fixed large $J$

$$
 W(F,N)\lesssim_{\log}
 \lambda^{1-\gamma}\sqrt{s}\,[Q(R,N)+Q(R^*,N)+Q(B,N)]+O(\lambda^J). \tag{10}
$$

For example each component of the gradient for $BN$ is $-\lambda[R_{xy}(BN)_{yx}+B_{xy}(R^*N)_{yx}]$ for the $xx$ entry. Take its Euclidean norm over $y$, use Hölder, then take the joint second norm over $x$ and randomness. For $R,R^*$ only the corresponding $Q$ is needed. The exception is negligible uniformly for these bounded deterministic inputs.

First, (4) and $\tau N^*N\le C\lambda^2$ give $Q(G,N)\lesssim_{\log}\lambda^{-\gamma}s$ for $G=R,R^*$. This gives $W(G,N)\lesssim_{\log}r\sqrt{s}$. For any deterministic $X$ with $\|X\|\le1$, use (9), cyclicity and centering:

$$
 \tau X(\mathbb E R-M)
 =\mathbb E\tau D_R(R-\mathbb E R)X m.
$$

The diagonal $D_R$ has zero expectation entrywise, which justifies the second subtraction. Cauchy-Schwarz in space and randomness with (8) and $N=Xm$ now yields

$$
 |\tau X(\mathbb E R-M)|\lesssim_{\log} r^2\sqrt{s}=o(1). \tag{11}
$$

This holds for every such $X$ with the same constants, and by adjoints for $R^*,M^*$ as well.

Next, (11) gives an averaged Ward estimate for the same class of $N$:

$$
 \frac{\eta}{n}\sum_x\mathbb E\|G N e_x\|_2^2
 =\tau NN^*\Im\mathbb E R
 \le \|M\|\tau NN^*+o(1)\le C,\qquad G=R,R^*. \tag{12}
$$

This is where the small squared column norm on average and the bounded operator norm of $N$ play different roles. Applying the first inequality in (4) to $N e_x$, and using (12), gives

$$
 Q(G,N)\lesssim_{\log}\lambda^{-1-\gamma}(\lambda+\lambda^2\eta^{-1/2})
 \lesssim_{\log}\lambda^{-\gamma}\sqrt{s}.
$$

For $B$ use $\|B N e_x\|_4\le \eta\|R\|_{2\to4}\|R^*N e_x\|_2$ and (12) to obtain $Q(B,N)\lesssim_{\log}\eta^{1/2}\lambda^{-1-\gamma}s\lesssim_{\log}\lambda^{-\gamma}\sqrt s$. Inserting in (10) and repeating the trace argument proves

$$
 W(F,N)\lesssim_{\log}r\quad(F=R,R^*,B),\qquad
 |\tau X(\mathbb E R-M)|\lesssim_{\log} r^2\quad(\|X\|\le1). \tag{13}
$$

In particular $|\theta-M_{00}|\lesssim_{\log}r^2$ by $X=I$. Under (6), $M_{00}=g_L(E+i\eta+\lambda^2\theta)=g(E+i0)+o(1)$ uniformly by the grid estimate and continuity. Hence (6) implies the strict improvement $|\theta-g(E+i0)|\le c_K/2$ throughout the stated range for small $\lambda$. Since $\theta$ is continuous in $\eta>0$ and the hypothesis holds at $\eta_0$, it holds down to $\lambda^{2+\kappa_d-\epsilon}$. This proves all estimates without the temporary hypothesis.

## 4. A scalar equation at each frequency

Restrict now to $\eta\le\lambda^2$ and write $h=\eta/\lambda^2=1/s$. For any torus frequency $q$ let $A$ denote multiplication by $e^{iq\cdot x}$, and $B=\eta R A R^*$ as above. Set

$$
 b(q)=\mathbb E B_{00}=\eta\sum_x e^{iq\cdot x}\mathbb E|R_{0x}|^2,
 \qquad k(q)=\lambda^2\sum_x e^{iq\cdot x}|M_{0x}|^2.
$$

Translation invariance gives $\mathcal D(\mathbb EB)=b(q)A$, hence $b(q)=\tau A^*\mathbb E B$. Also $|b(q)|\le b(0)=\Im\theta\le C$. The identity for $R$ before (9) and the derivative of $B$ give

$$
 \mathbb E B=\eta M A\mathbb E R^*+m\mathbb E[D_R B+\mathcal D(B)R^*].
$$

Taking the trace against $A^*$, and using $k(q)=\tau A^* m A M^*$, yields

$$
 b(q)=(h+b(q))k(q)+e(q),\quad |e(q)|\lesssim_{\log}r^2. \tag{14}
$$

Indeed the three errors are

$$
 \begin{aligned}
 &(h+b(q))\tau A^* m A(\mathbb E R^*-M^*),\\
 &\mathbb E\tau D_R(B-\mathbb E B)A^*m,\\
 &\mathbb E\tau D_B(R^*-\mathbb E R^*)A^*m.
 \end{aligned}
$$

The first is bounded by (13) and adjunction. In the last two use (8), Cauchy-Schwarz and (13) with $N=A^*m$. Both second centerings hold because the diagonal factors have zero mean. All of these estimates are independent of $q$.

By reflection symmetry $k(q)$ is real and $k(q)\le k(0)$. By Ward for $M$,

$$
 1-k(0)=\frac{h+\Im(\theta-M_{00})}{h+\Im\theta}\asymp h, \tag{15}
$$

since $r^2/h\le\lambda^{3\epsilon}$ absorbs the logarithms in (13). Consequently

$$
 b(q)=\frac{h k(q)}{1-k(q)}+o(1),\qquad
 b(0)-\Re b(q)=\frac{h(k(0)-k(q))}{(1-k(0))(1-k(q))}+o(1). \tag{16}
$$

The errors are uniform. We only need a quadratic comparison for $q$ parallel to a coordinate axis, $|q|\le 2\lambda^2$:

$$
 c_K' |q|^2\lambda^{-4}\le k(0)-k(q)\le C_K'|q|^2\lambda^{-4}. \tag{17}
$$

In fact if $m_p'=(\omega(p)-E-i\eta-\lambda^2\theta)^{-1}$, Plancherel on the grid gives

$$
 k(0)-k(q)=\frac{\lambda^2}{2n}\sum_p|m_p'-m_{p+q}'|^2
 =\frac{\lambda^2}{2n}\sum_p|m_p'm_{p+q}'|^2|\omega(p+q)-\omega(p)|^2.
$$

The upper bound follows from $\max|m_p'|\le C\lambda^{-2}$, $n^{-1}\sum |m_p'|^2\le C\lambda^{-2}$. For the lower bound a fraction at least $c\lambda^2$ of the grid has $|\omega(p)-E|\le\lambda^2$ and $|\sin p_j|\ge c$ for the selected direction $j$. To see this, start at the point with all coordinates $\arccos(E/(2d))$, vary the other coordinates in a fixed small box and solve for $p_j$ by the implicit function theorem. The interval of width comparable to $\lambda^2$ about each solution contains at least $cL\lambda^2$ grid points, uniformly by compactness. There both multipliers have absolute value at least $c\lambda^{-2}$, and the dispersion difference is at least $c|q|$. This proves (17).

## 5. From Fourier tests to spread

Let $\mathcal R=\lambda^{-1}\eta^{-1/2}=\lambda^{-2}h^{-1/2}$. For each $E$ define the positive measure on $\Lambda$

$$
 \nu_E(x)=\eta |R_{0x}|^2,\qquad \nu_E(\Lambda)=\Im R_{00}.
$$

For every fixed admissible $\eta$ the following estimates hold with overwhelming probability uniformly in $E\in K$ and all grid frequencies:

$$
 \sum_x e^{iq\cdot x}\nu_E(x)=b(q)+o(1),\qquad
 \nu_E(\Lambda)=\pi\rho(E)+o(1). \tag{18}
$$

Indeed the first follows from (8) at the origin for each $A$, taking the deviation threshold $\lambda^{(a-\kappa_d)/2}$ and sufficiently high fixed moments. There are only polynomially many frequencies. Use an energy net of spacing at most $\lambda^{20}$ in $K$ and the bound $2\eta^{-2}$ for the energy derivative of $B$ and of its expectation. The second follows at $q=0$ from the proved estimate for $\theta$. All $o(1)$ bounds here can be taken deterministic on the event, uniform in admissible widths. We will need only logarithmically many widths.

For $q$ parallel to an axis, $|q|\le 2/\mathcal R$, (15)–(18) imply

$$
 c(|q|\mathcal R)^2-o(1)\le
 \sum_x(1-\cos(q\cdot x))\nu_E(x)
 \le C(|q|\mathcal R)^2+o(1), \tag{19}
$$

because $1-k(q)\asymp h$ in this range. Choose a grid frequency between $1/\mathcal R$ and $2/\mathcal R$ on the first axis, possible since $\mathcal R\ll L$. On $|x|<u\mathcal R$ the integrand is at most $2u^2$ and everywhere it is at most $2$. As the total mass is bounded, some fixed $u,c_0>0$ give

$$
 \nu_E\{|x|\ge u\mathcal R\}\ge c_0. \tag{20}
$$

For the upper tail, fix $0<\alpha<1$ and average the upper bound in (19) over $q=(2\pi l/L)e_j$, $1\le l\le m_1=\lfloor\alpha L/(2\pi\mathcal R)\rfloor$. Here $e_j$ denotes a coordinate direction. For $0<|x_j|\le L/2$ the absolute value of the average of the complex exponentials is bounded by $1/(m_1|\sin(\pi x_j/L)|)\le L/(2m_1|x_j|)$ by the geometric series. Thus the average of $1-\cos$ is at least $1/2$ when $|x_j|\ge L/m_1$. Summing over the axes, for a dimensional $C_d$ sufficiently large,

$$
 \nu_E\{|x|\ge C_d\alpha^{-1}\mathcal R\}\le C_K\alpha^2+o(1). \tag{21}
$$

## 6. Time averages and removal of finite volume

Write $P_t(S)=\sum_{x\in S}|(e^{-itH_L})_{0x}|^2$. For any $S\subseteq\Lambda$, half-line Plancherel applied to $1_{t\ge0} e^{-\eta t}(e^{-itH_L})_{0x}$ gives

$$
 \mathcal P_\eta(S):=2\eta\int_0^\infty e^{-2\eta t}P_t(S)\,dt
 =\frac1\pi\int_{\mathbb R}\nu_E(S)\,dE. \tag{22}
$$

In particular $\mathcal P_\eta(\Lambda)=1$. Given $0<\xi<1$, choose $K$ with $\int_K\rho>1-\xi/4$. Then (18) and (22) bound the contribution of its complement for every $S$ by $\xi/4+o(1)$. Choose $\alpha$ small depending on $K,\xi$ in (21); integrating (20) and (21) gives constants $u,c_1,U>0$, independent of $\lambda,\eta$, such that

$$
 \mathcal P_\eta\{|x|\ge u\mathcal R\}\ge c_1,
 \qquad \mathcal P_\eta\{|x|\ge U\mathcal R\}\le\xi. \tag{23}
$$

Take $c_1<1$ and a fixed $K_0\ge1$ so large that $e^{-2K_0}\le c_1/2$. At a time $T$ with both widths $1/T,K_0/T$ admissible and at most $\lambda^2$, (23) with $1/T$ bounds the ordinary average outside $U\lambda^{-1}\sqrt T$ by $e^2\xi/2$. With $K_0/T$, the part of (22) from $t>T$ is at most $e^{-2K_0}$, and the weight on $[0,T]$ is bounded by $2K_0/T$. Hence the ordinary average outside $(u/\sqrt{K_0})\lambda^{-1}\sqrt T$ is at least $c_1/(4K_0)$.

Fix $\xi$ so small that $e^2\xi<\delta/2$, and take $\epsilon=\min(\delta/2,\kappa_d/2)$. Use the preceding estimates at dyadic times starting at $K_0\lambda^{-2}$ and doubling through the first time at least $\lambda^{-2-\kappa_d+\delta}$, when the interval is nonempty. The last time is at most twice that upper endpoint, so for small $\lambda$ both widths remain at least $\lambda^{2+\kappa_d-\epsilon}$. Intersect the events for these widths. For intermediate times use the next dyadic time for the upper bound, and the previous one for the lower bound, using positivity of the time integrands. This costs factors of at most two in the averages and $\sqrt2$ in the radii (enlarge for the upper bound, shrink for the lower bound).

Finally couple the torus to the restriction of the infinite potential. Embed its vectors by zero extension from the central cube. The two evolutions of the point mass differ in $\ell^2$ norm by at most

$$
 2\sum_{j\ge\lfloor L/2\rfloor}(2dt)^j/j!
$$

for $t\ge0$. Indeed the interaction expansion about the diagonal unitary group has terms bounded by $(2dt)^j/j!$ by ordered integration, with every term of smaller order identical since fewer than $\lfloor L/2\rfloor$ hops cannot see the boundary. This expansion is valid for the unbounded diagonal as the interaction is strongly continuous and bounded in norm by $2d$. The displayed bound is smaller than every power of $\lambda$ uniformly for $t\le\lambda^{-3}$. Both real Hamiltonians give symmetric propagator kernels by complex conjugation and self-adjointness, so the column comparison applies to the stated rows. The change in mass of any set is at most twice the vector norm difference.

This proves the desired upper bound after enlarging $C_\delta$. The lower bound on the ordinary average mass outside a fixed positive multiple of $\lambda^{-1}\sqrt T$ gives the stated second moment lower bound by multiplication by the squared radius. The probability loss over all chosen widths is $O_\delta(\lambda^{1000})$ by overwhelming probability. One can take a common $C_\delta$ for the radius, lower time endpoint and failure probability by increasing it. This completes the proof.

## Reference

[BDH] Adam Black, Reuben Drogin and Felipe Hernández, *Self-consistent equations and quantum diffusion for the Anderson model*, [arXiv:2506.06468v2](https://arxiv.org/abs/2506.06468v2), 6 November 2025. Cited as a preprint for method and comparison; peer review was not verified. The time interval here starts on the kinetic scale, not at a coupling-independent lower endpoint.
