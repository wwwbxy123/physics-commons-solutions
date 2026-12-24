# Pressure supplement: the isotropic transfer matrix

## 1. One real equality

This supplement is part of the proof for PC-90701. It adapts the scalar-projection and continuation argument of the companion solution to PC-90717, Sections 2–5. We include those details here so that no external pressure formula or spectral hypothesis is needed. We require only the point $t=\gamma/2$, and prove it by midpoint summation with the singular logarithm removed. Labels and equation numbers in this supplement are local. The references [P] and [D] are those in the main proof.

Use **original, not staggered**, arrows, with local tensor (inputs west and south, outputs east and north, basis $++, +-, -+, --$)

$$
 R(a,b,c,d)=\begin{pmatrix}a&0&0&d\\0&b&c&0\\0&c&b&0\\d&0&0&a\end{pmatrix}.
$$

**Proposition 1.** At fixed $0<\gamma<P$, $x=e^{-\gamma}$, $q=e^{-2P}$, and $t=g=\gamma/2$, let $\lambda_N^+$ be the Perron value in the even parity block of the homogeneous periodic row matrix of width $N\in 4\mathbb N$, with $c=1$ and other weights as in [P]. Then

$$
\lim_{N\to\infty,\ 4\mid N}\frac1N\log\lambda_N^+
=\sum_{m\ge1}\frac{(x^{2m}-q^m)^2(x^m+x^{-m}-2)}{m x^m(1-q^{2m})(1+x^{2m})}.
\tag{1}
$$

The even block refers to the number of minus arrows in a row of vertical edges. This result supplies the lower bound needed for the square torus, since the matrix at $t=g$ in the original arrows is symmetric ($a=b$ makes the two diagonal weights equal; transposing the vertical legs exchanges $c,d$, so for the symmetry one may instead use simultaneous horizontal spin reversal in the auxiliary trace after this transposition, which restores the original weights). Equivalently transposing the vertical legs and flipping both horizontal labels sends $(a,b,c,d)$ to $(b,a,c,d)$. Therefore the trace of the $N$th power for even $N$ is at least $(\lambda_N^+)^N$.

## 2. Elliptic notation and elementary identities

Use dimensionless variables

$$
 P=-\tfrac12\log q=\frac{\pi I'}{2I},\qquad
 \gamma=-\log x=\frac{\pi\lambda}{2I},\qquad g=\gamma/2,
 \qquad t=\frac{\pi u}{2I}=g+y.
$$

Thus $0<\gamma<P$, $-g<y<g$, $z=e^{-2y}$. Define

$$
 B(v)=\theta_4(iv,q),\quad H(v)=-i\theta_1(iv,q),\quad h(v)=H(v)B(v),
 \qquad E(v)=H(v)/B(v)=\sqrt{k}\operatorname{snh}(2Iv/\pi).
$$

We recall the classical Jacobi formulas in the nome convention of [D, §§20.5, 22.2, 22.6, 22.8]. With $C_q=\prod_{j\ge1}(1-q^{2j})$,

$$
\begin{aligned}
 H(v)&=q^{1/4} C_q(e^v-e^{-v})\prod_{j\ge1}(1-q^{2j}e^{2v})(1-q^{2j}e^{-2v}),\\
 B(v)&=C_q\prod_{j\ge1}(1-q^{2j-1}e^{2v})(1-q^{2j-1}e^{-2v}).
\end{aligned} \tag{2}
$$

These entire functions have real Taylor coefficients; $H$ is odd and $B$ even. Under $v\mapsto v+i\pi$, $H$ changes sign and $B$ is invariant. Direct shifts in (2) give

$$
 H(v+P)=e^{P/2+v}B(v),\qquad B(v+P)=-e^{P/2+v}H(v),
 \qquad h(v+P)=-e^{P+2v}h(v). \tag{3}
$$

In particular
$$
 E(v+P)=-1/E(v),\qquad \{v:h(v)=0\}=P\mathbb Z+i\pi\mathbb Z. \tag{4}
$$
All zeros of $h$ are simple. Both factors in $h(v)$ are positive for real $0<v<P$.

### 2.1. Three local identities

For generic arguments, and elsewhere as meromorphic identities,

$$
 E(v+w)E(v-w)=\frac{E(v)^2-E(w)^2}{1-E(v)^2E(w)^2}, \tag{5}
$$
$$
 B(0)^2 B(v+w)B(v-w)=B(v)^2B(w)^2-H(v)^2H(w)^2, \tag{6}
$$
$$
 E(l+j)E(m+j)[1+E(l)E(m)E(j)E(l+m+j)]
 =E(l)E(m)+E(j)E(l+m+j). \tag{7}
$$

To see (7), fix generic $l,m$ and subtract its sides. This gives an elliptic function of $j$ with periods $2P,i\pi$. Possible poles are simple, at $P,P-l-m,P-l,P-m$ modulo periods. At the first two the coefficient $E(l+j)E(m+j)E(l)E(m)-1$ vanishes by (3) and oddness; at the other two the square bracket vanishes. The function is constant and is zero at $j=0$. This proves (7) by continuation. Setting $(l,m,j)=(v+w,v-w,-v)$ gives (5).

For (6), divide the left side by $B(v)^2 B(w)^2$ and fix generic $w$. The result is even elliptic in $v$ with periods $2P,i\pi$ and at most a double pole at $v=P$ modulo periods. Its Laurent principal part is a multiple of that of $E(v)^2$ (evenness about $P$). It therefore equals $1+\beta E(v)^2$, the constant fixed at $v=0$. At $v=P-w$ it vanishes, so $\beta=-E(w)^2$, as asserted.

## 3. A commuting family and a scalar functional equation

For the moment normalize the weights as

$$
 R(t)=R(A,B_*,C,AB_*C),\qquad A=E(\gamma-t),\quad B_*=E(t),\quad C=E(\gamma).
$$

Let $T_N(t)$ be its periodic row transfer matrix on vertical labels, obtained by tracing the auxiliary (horizontal) space after passing successively through sites $1,\ldots,N$. The following derivation fixes conventions; neither completeness nor any spectrum theorem for the eight-vertex model is needed.

### 3.1. Commutation and the Perron functional

The Yang–Baxter equation is

$$
 R_{12}(t-s)R_{13}(t)R_{23}(s)=R_{23}(s)R_{13}(t)R_{12}(t-s). \tag{8}
$$

Here a subscript indicates the tensor positions acted on. For clarity put $(a,b)=(E(\gamma-t),E(t))$, $(p,r)=(E(\gamma-s),E(s))$, $(A_0,B_0)=(E(\gamma-t+s),E(t-s))$, and $D=1+B_0arC$. The six independent off-diagonal differences in (8) vanish by

$$
 A_0 b D=B_0 a+Cr,\quad A_0 p D=B_0 r+a C,\quad bp D=ar+B_0 C. \tag{9}
$$

Indeed the difference is skew-symmetric (all local matrices are symmetric), preserves parity, and the two parity blocks are conjugate by global reversal. Multiplying in the even block, the six upper-triangular entries, up to sign and scalar factors, are the three differences in (9) and

$$
 b(B_0r+a C)-p(B_0a+Cr),\quad
 A_0(ar+B_0 C)-b(B_0r+a C),\quad
 A_0(ar+B_0 C)-p(B_0a+Cr).
$$

The last three vanish by the first three. Explicitly, if the displayed differences (left minus right in (9), then the next three expressions) are $e_1,\ldots,e_6$, the six entries in the order of pairs $03,05,06,35,36,56$, coding tensor position 1 as the least significant bit, are $C(A_0e_4,b e_6,p e_5,e_1,e_2,e_3)$. The three identities (9) are (7) with $l,m,j$ the three choices of singled-out argument $j$ in $\{\gamma-t,t-s,s\}$. Hence (8) holds. Multiplying (8) through the row intertwines the product of the two auxiliary monodromies with its reverse. Since $R(0)=C$ times the swap, $R(t-s)$ is generically invertible. Taking the two auxiliary traces gives $[T_N(t),T_N(s)]=0$, first generically and then meromorphically.

For real $0<t<\gamma$, $T_N(t)$ preserves the parity of the number of down arrows. Given the bottom and top words, $R=LDU$ determines the horizontal word from the initial horizontal label. It closes precisely for equal parities and then has two choices. Thus each parity block is strictly positive.

From now on take $N=2n$ with $n$ **even**. Let $\ell$ be the positive left Perron functional on the **even** block of $T_N(g)$, extended by zero to the other block and normalized by summing its entries to one. It is invariant under cyclic shift of sites and global spin reversal, since these operations preserve the block and commute with $T_N(g)$. It is a simultaneous left eigenvector by commutativity and simplicity in that block; at every physical $t$ its eigenvalue is the even-block Perron value by positivity. Let $\widehat T_N(y)$ use the scalar multiple of $R(t)$ obtained by multiplying each vertex by

$$
 \sigma(t)= B(\gamma) B(t) B(\gamma-t)/B(0).
$$

All four entries are then entire functions of $y=t-g$. Denote the eigenvalue on $\ell$ by $\Lambda_N(y)$; this too is entire, e.g. by contracting with the column of ones. The normalized $c$-weight is

$$
 \widehat c(y)=H(\gamma)B(g+y)B(g-y)/B(0). \tag{10}
$$

### 3.2. One product vector suffices

Let $Z=\operatorname{diag}(1,-1)$, $X=\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$, and define

$$
 v_+(y)=\binom{B(g-y)}{H(g-y)},\qquad
 v_-(y)=\binom{B(g+y)}{-H(g+y)},\quad
 V(y)=(v_+(y)\otimes v_-(y))^{\otimes n},\qquad Q_N(y)=\ell V(y).
$$

This is an entire function, nonzero at $y=-g$ since $H(0)=0$, all remaining coefficients of $V(-g)$ are nonnegative and the all-up coefficient is positive. The functional equation is

$$
 \Lambda_N(y) Q_N(y)=h(g-y)^N Q_N(y+\gamma)+h(g+y)^N Q_N(y-\gamma). \tag{11}
$$

Here is a direct verification. For $S_s=\left(\begin{smallmatrix}1&0\\s&1\end{smallmatrix}\right)$ change auxiliary basis across each vertex by $S_{s'}^{-1} R(t) S_s$, with $(s,s')$ alternating between $(0,C)$ and $(C,0)$. These changes telescope in the periodic trace. Write $a=E(\gamma-t)$, $b=E(t)$ and $d=abC$. For an input spin column the lower-left auxiliary block is

$$
 \begin{pmatrix}bs-s'a&C-s'ds\\d-s'Cs&as-s'b\end{pmatrix},
$$

and the diagonal blocks are $\left(\begin{smallmatrix}a&ds\\Cs&b\end{smallmatrix}\right)$ and $\left(\begin{smallmatrix}b&-s'd\\-s'C&a\end{smallmatrix}\right)$. In the first case the lower-left block kills $\binom{1}{a}$; in the second it kills $\binom{1}{-b}$. The respective diagonal outputs on these inputs are

$$
\begin{array}{c|cc}
 & (1,1) & (2,2)\\ \hline
 (0,C) & a\binom{1}{b} & b(1-C^2a^2)\binom{1}{-E(2\gamma-t)}\\
 (C,0) & a(1-C^2 b^2)\binom{1}{E(\gamma+t)} & b\binom{1}{-a}.
\end{array}
$$

For example $(C^2-b^2)/(a(1-C^2b^2))=E(\gamma+t)$ by (5). Only the two constant diagonal paths survive in the trace. Restoring the $B$ factors of the inputs, these paths produce $Z^{\otimes N}V(y+\gamma)$ and $Z^{\otimes N}V(y-\gamma)$ respectively. Including $\sigma^2$ per pair the first coefficient per pair is

$$
 \sigma^2 a^2(1-C^2 b^2) B(\gamma-t)/B(\gamma+t)=h(\gamma-t)^2
$$

by (6); the second is its $t\leftrightarrow\gamma-t$ counterpart $h(t)^2$. These identities extend through any intermediate zero denominator. Since $\ell Z^{\otimes N}=\ell$, this proves (11).

The same symmetries and (3) give

$$
 Q_N(-y)=Q_N(y),\quad Q_N(\bar y)=\overline{Q_N(y)},\quad
 Q_N(y+i\pi)=Q_N(y),\qquad Q_N(y+P)=e^{n(P+2y)}Q_N(y). \tag{12}
$$

For the first, interchange the two site types by translation and apply $Z$ on all spins. For the last, the two columns transform by $ZX$ multiplied by $e^{P/2-(g-y)}$ and $e^{P/2+(g+y)}$, respectively; both global $Z$ and global $X$ preserve $\ell$.

A consequence that needs no general theta factorization theorem: if $Q_N$ has $n$ distinct zeros $i\theta_j$ modulo $P,i\pi$, with real $\theta_j$ summing to zero, then

$$
 Q_N(y)=\mathrm{const}\cdot\prod_{j=1}^n h(y-i\theta_j). \tag{13}
$$

In fact the quotient is entire, by the known simple zeros of $h$ and (12), and doubly periodic by (3), (12), $n$ even and $\sum_j\theta_j=0$. Liouville's theorem gives the result.

## 4. The logarithmic equations and their uniform solution

The parameter held fixed along our continuation is

$$
 D_0=q/x^2\in(0,1).
$$

Choose any $x_*<1$ larger than the desired $x$. In this section let $x$ vary over $[0,x_*]$ with $q=D_0x^2$. The endpoint $x=0$ in the root equations means the continuous extension of their coefficients, not a physical elliptic model.

### 4.1. Phases and the choice of integers

For $0<v<P$, (2) yields

$$
 h(v+i\theta)=q^{1/4}C_q^2 e^{v+i\theta}
 (1-e^{-2v-2i\theta})\prod_{j\ge1}(1-q^j e^{2v+2i\theta})(1-q^j e^{-2v-2i\theta}).
$$

Consequently $h(v+i\theta)/h(v-i\theta)=\exp(2i p_v(\theta))$, with a continuous odd phase

$$
 p_v(\theta)=\theta+\sum_{m\ge1}\frac{e^{-2mv}-q^m e^{2mv}}{1-q^m}\frac{\sin(2m\theta)}{m}.
$$

Write $p=p_g$, $K=p_\gamma$ (here $K$ is a phase, not the complete integral). Their sine coefficients, before division by $m$, are

$$
 \alpha_m=\frac{x^m(1-D_0^m)}{1-q^m},\qquad
 \beta_m=\frac{x^{2m}-D_0^m}{1-q^m}. \tag{14}
$$

These series and all their real derivatives of each fixed order converge uniformly on the path (for the undifferentiated phases take bounded angles). They extend analytically to a neighborhood of the real parameters and angles there, by geometric decay.

If (13) holds, substituting $y=i\theta_j$ into (11) gives

$$
 \exp\left(2i\left[N p(\theta_j)-\sum_{l=1}^n K(\theta_j-\theta_l)\right]\right)=-1.
$$

Indeed $Q_N(i\theta_j+\gamma)/Q_N(i\theta_j-\gamma)$ gives the product of $n$ phase ratios, with sign $(-1)^n=1$ and no vanishing denominator. We will use the following definite choice of lifts:

$$
 F_{n,x}(\theta)_j:=2p(\theta_j)-\frac1n\sum_{l=1}^n K(\theta_j-\theta_l)-s_j=0,
 \qquad s_j=\frac{\pi}{n}\left(j-\frac{n+1}2\right),\quad 1\le j\le n. \tag{15}
$$

For even $n$, $ns_j$ are odd multiples of $\pi/2$. We have not asserted that every logarithmic lift is (15) or that the Perron zeros are imaginary. Those points for the branch used here are addressed in Section 5.

### 4.2. The continuum quantiles

Let $J=[-\pi/2,\pi/2]$. Define

$$
 r_m=\frac{2x^m}{1+x^{2m}},\qquad
 \rho_x(v)=\frac1\pi\left(1+2\sum_{m\ge1}r_m\cos(2mv)\right).
 \tag{16}
$$

This is an even probability density on $J$ and is bounded below by a positive number uniformly on the path. To verify positivity, for $x>0$ we have $r_m=\operatorname{sech}(m\gamma)$ and

$$
 \rho_x(v)=\frac1\gamma\sum_{j\in\mathbb Z}\operatorname{sech}\left(\frac{\pi(v+j\pi)}{\gamma}\right)>0.
$$

Indeed the Fourier coefficients of this periodization are $r_{|m|}/\pi$ with $r_0=1$, by $\int_{\mathbb R} e^{-i\xi t}/\cosh t\,dt=\pi/\cosh(\pi\xi/2)$ (substitute $w=e^{2t}$ and use Euler's beta integral). At $x=0$ the density is $1/\pi$, and the uniform claim follows by continuity on the compact rectangle. All fixed-order derivatives in $v$ are uniformly bounded by (16).

Put $s_x(v)=\pi\int_0^v\rho_x(w)\,dw$, an odd increasing bijection $J\to J$, and $v_x=s_x^{-1}$. The continuum equation is

$$
 2p(v)-\int_J K(v-w)\rho_x(w)\,dw=s_x(v). \tag{17}
$$

Both sides are odd and their derivatives agree: the constant coefficient on the left is $2-1=1$, and the remaining coefficients agree by $2\alpha_m-\beta_m r_m=r_m$. Set $v_j=v_x(s_j)$, suppressing the dependence on $n,x$. The derivatives of $v_x$ up to order two are uniformly bounded by the lower bound and derivative bounds for $\rho_x$. Thus for any uniformly $C^2$ family $G$ on $J$ the midpoint rule yields

$$
 \frac1n\sum_j G(v_j)=\frac1\pi\int_J G(v_x(s))\,ds+O(n^{-2})
 =\int_J G(v)\rho_x(v)\,dv+O(n^{-2}). \tag{18}
$$

In particular $\|F_{n,x}(\mathbf v)\|_\infty=O(n^{-2})$ uniformly, using $G(w)=K(v_j-w)$.

### 4.3. Invertibility without assuming the interaction kernel has one sign

**Lemma 2.** For each fixed $D_0\in(0,1)$ and $x_*<1$, there is a constant $C_1$ such that for all sufficiently large $n$ and all $x\in[0,x_*]$, the derivative $J_{n,x}=F'_{n,x}(\mathbf v)$ is invertible and $\|J_{n,x}^{-1}\|_{\infty\to\infty}\le C_1$.

*Proof.* Differentiating (15) gives

$$
 (J_{n,x}\mathbf f)_j=d_j f_j+\frac1n\sum_l K'(v_j-v_l) f_l,
 \qquad d_j=2p'(v_j)-\frac1n\sum_l K'(v_j-v_l)=\pi\rho_x(v_j)+O(n^{-2}),
$$

where (17) and (18) give the last assertion uniformly. In particular $d_j$ stay bounded away from zero.

If the lemma fails there is a sequence $n\to\infty$, $x\to x_0\in[0,x_*]$ (after subselection), with $\|\mathbf f\|_\infty=1$ and $\|J_{n,x}\mathbf f\|_\infty\to0$. Form functions

$$
 G_n(v)=\frac1n\sum_l K'_x(v-v_l) f_l
$$

where the subscript displays the parameter dependence of the phase. Uniform bounds on $K'$ and $K''$ give an equibounded equicontinuous family, so a further subsequence converges uniformly to $G$. Set $f(v)=-G(v)/(\pi\rho_{x_0}(v))$. The equation for $J_{n,x}\mathbf f$ gives $\max_j|f_j-f(v_j)|\to0$. Thus $f$ is continuous and not identically zero. The empirical quantiles converge weakly to $\rho_{x_0}(w)\,dw$ by (18) and uniform approximation of continuous tests by smooth ones. Passing to the limit in $G_n$ yields

$$
 \pi\rho_{x_0}(v)f(v)+\int_J K'_{x_0}(v-w)\rho_{x_0}(w) f(w)\,dw=0.
$$

Taking Fourier coefficients on $J$ shows that those of $\rho_{x_0}f$ are annihilated by the multipliers $2$ at zero and $1+\beta_{|m|}$ at $m\ne0$. But

$$
 1+\beta_m=\frac{(1+x^{2m})(1-D_0^m)}{1-q^m}>0.
$$

Fourier uniqueness and continuity contradict $f\ne0$. This proves the uniform lower bound on $\|J_{n,x}\mathbf f\|_\infty$ for unit vectors, hence the lemma. $\square$

**Lemma 3.** For all sufficiently large even $n$ there is a continuous family of solutions $\boldsymbol\theta(x)$ of (15) over $[0,x_*]$, real analytic in $0<x<x_*$. Uniformly in $x$,

$$
 \max_j|\theta_j-v_j|=O(n^{-2}),\qquad
 -\pi/2<\theta_1<\cdots<\theta_n<\pi/2,\qquad
 \theta_{n+1-j}=-\theta_j.
 \tag{19}
$$

At $x=0$, $\theta_j=s_j$.

*Proof.* In the maximum norm the derivative of $F_{n,x}$ is uniformly Lipschitz in the angles, with constant at most $2\|p''\|_\infty+4\|K''\|_\infty$; use $|(f_j-f_l)|\le2\|\mathbf f\|_\infty$ in the differentiated sum. Choose $C_2>0$ with $\|F_{n,x}(\mathbf v)\|_\infty\le C_2/n^2$. The map

$$
 \mathbf w\longmapsto \mathbf w-J_{n,x}^{-1} F_{n,x}(\mathbf v+\mathbf w)
$$

has norm at most $C_1 C_2/n^2$ at zero and derivative norm at most $1/2$ throughout the ball of radius $2C_1 C_2/n^2$ about zero, for large $n$. It contracts the ball into itself. Its unique fixed point depends continuously on $x$ by uniform convergence of the iteration; the derivative of $F_{n,x}$ there is invertible by the same estimate, so the analytic implicit-function theorem applies. The quantile separations and distances from the endpoints are bounded below by a constant times $1/n$ since $\rho_x$ is bounded above. This gives the strict inequalities. Reversing and negating all angles preserves both the equations and the ball about $\mathbf v$, so uniqueness gives the symmetry. At $x=0$, $p(v)=v$, $K(v)=v-\sum_{m\ge1}D_0^m\sin(2mv)/m$. On the uniform grid $s_j$, $\sum_l s_l=0$ and $\sum_l\sin(2m(s_j-s_l))=0$ for every $m$ by symmetry modulo $\pi$. Thus $\mathbf s=\mathbf v$ solves (15) exactly at zero. $\square$

## 5. Identification with the Perron eigenvalue

Fix any even $n$ large enough for Lemmas 2–3. We first identify the branch at sufficiently small positive $x$, a neighborhood allowed to depend on $n$.

At $t=g$ divide every vertex by its $c$-weight. From (2), as $x\downarrow0$ with $q=D_0 x^2$,

$$
 B(g\pm y)\to1,\qquad H(g\pm y)\to D_0^{1/4}e^{\pm y},\qquad
 B(\gamma)\to 1-D_0,\qquad H(\gamma)\sim D_0^{1/4} x^{-1/2}.
$$

The first two limits are locally uniform in complex $y$ (the factors beyond the displayed leading terms have summable deviations tending to zero). Thus the normalized weights at $y=0$ tend to $(0,0,1,\sqrt{D_0})$. In that limit every vertex must flip both arrows. A bottom word is sent to its spin reverse, with coefficient $r^m+r^{N-m}$, $r=\sqrt{D_0}$, where $m$ is the Hamming distance to one alternating word: the two choices of alternating horizontal arrows exchange $c$ and $d$ at each position. For $0<m<N$, this coefficient is strictly smaller than $1+r^N$ because $(1-r^m)(1-r^{N-m})>0$. Both alternating words belong to the even block. Consequently $1+r^N$ is simple in that block, with normalized left eigenvector equal to the half sum of the two alternating coordinate functionals. The positive Perron functional converges to it by continuity of the spectral radius and simplicity (the negative eigenvalue of equal modulus at the endpoint does not affect this argument).

It follows that

$$
 Q_N(y)\longrightarrow D_0^{n/4}\cosh(n y)
$$

locally uniformly; the sign from the $n$ minus columns is positive because $n$ is even. On $iJ$ this limit has the $n$ distinct simple interior zeros $i s_j$. Take disjoint small disks around them inside $|\operatorname{Im} y|<\pi/2$. Each contains exactly one zero of $Q_N$ for small positive $x$, by Rouché's theorem. The disks are invariant under $y\mapsto-\bar y$, so by (12) those zeros are purely imaginary. They occur in opposite pairs and tend to the indicated zeros. Since $P\to\infty$, they are distinct modulo the periods. This proves (13) there, with angles denoted temporarily by $\widetilde\theta_j$.

By (11), $N p(\widetilde\theta_j)-\sum_l K(\widetilde\theta_j-\widetilde\theta_l)$ belongs to $\pi(\mathbb Z+1/2)$. Its limit is $n s_j$ by the exact uniform-grid calculation at the end of Lemma 3. Hence it equals $ns_j$ for all sufficiently small positive $x$. The angles solve (15) and, for fixed $n$, enter its uniqueness ball about $\mathbf v$ as $x\downarrow0$. Therefore $\widetilde\theta_j=\theta_j(x)$ there.

For $0<x<x_*$, the normalized positive left functional $\ell$ is real analytic in $x$: it comes from the simple eigenvalue of a real-analytic positive block, with its normalization fixed. Hence $Q_N(i\theta_j(x))$ is real analytic in this connected interval. It vanishes on a nonempty initial subinterval, and therefore *identically*. Lemma 3 and the quotient argument of Section 3 prove (13) for every $0<x<x_*$ with the angles (19). In particular this establishes the relevant imaginary-root property, rather than imposing it as a hypothesis. No information on the other eigenvalues or the possible zeros of $\Lambda_N$ away from the physical line is required.

## 6. Evaluating at the symmetric point

In (13) drop the constant, writing $Q(y)=\prod_j h(y-i\theta_j)$. Both $Q(0)$ and $Q(\gamma)$ are positive since the angles occur in opposite pairs, no angle is zero and $0<\gamma<P$. Define

$$
 \mathcal J(v)=C_h+v-\sum_{m\ge1}\frac{r_m(e^{-2mv}+q^m e^{2mv})}{m(1-q^m)},\quad
 C_h=\log(q^{1/4}C_q^2),\qquad 0\le v<P.
$$

For $0<v<P$, $\mathcal J(v)=\int_J\log|h(v-iw)|\rho_x(w)\,dw$ by (2), (16) and the absolutely convergent log product. This holds also at $v=0$ by dominated convergence: the simple zero at zero contributes $\log|v-iw|$ plus a bounded term near zero, dominated in absolute value by a constant plus $|\log|w||$. The series itself converges uniformly down to zero by $r_m\le2x^m$.

For $v=\gamma$, (18)–(19) give $n^{-1}\log Q(v)\to\mathcal J(v)$. For $v=0$, first replace $\theta_j$ by $v_j$. The log difference at any site is $O(n^{-1})$: the change in angle is $O(n^{-2})$, each $|v_j|$ is at least a constant times $1/n$ by the upper bound on $\rho_x$ and even $n$, and the derivative of the logarithm is $O(1/|w|)$ there. On the quantile grid,

$$
\log|h(-iv_x(s))|-\log|2\sin s|
$$

extends continuously across zero, by the simple zero and $v'_x(0)>0$. Its midpoint sums converge. The midpoint average of $\log|2\sin s|$ equals $\log(2)/n$ since the $e^{2is_j}$ are all roots of $z^n+1$ for even $n$ and $|1-e^{2is_j}|=|2\sin s_j|$. The integral average is zero: $\int_0^{\pi/2}\log\sin s\,ds=\int_0^{\pi/2}\log\cos s\,ds$, and adding them and using $2\sin s\cos s=\sin(2s)$ gives $-(\pi/2)\log 2$ for either integral. This proves the same limit for $v=0$.

Now $Q(-\gamma)=Q(\gamma)$ and (10)–(11) give

$$
 \lim\frac1N\log\lambda_N^+
=\log\frac{H(g)}{H(\gamma)}+\log\frac{B(0)}{B(g)}+\tfrac12[\mathcal J(\gamma)-\mathcal J(0)].
$$

Indeed the two equal terms in (11) give an additional $\log(2)/N$, tending to zero, and one subtracts $\log\widehat c(0)$ to set $c=1$. By (2) the terms outside the log-series cancel, $g-\gamma+\gamma/2=0$. At index $m$ put $X=x^m$, $U=q^m$. After multiplication by $m(1-U^2)$ the three contributions are respectively

$$
 X^2+U^2/X^2-X-U^2/X,\qquad U(X+1/X-2),\qquad
 -\frac{X(1+U)}{1+X^2}\big[X^2-U+U/X^2-1\big].
$$

Their sum, on putting over denominator $X^2(1+X^2)$, has numerator $(X^2-U)^2(X-1)^2$. This is (1), proving Proposition 1. $\square$
