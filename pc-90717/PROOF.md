# The principal-regime pressure of the zero-field eight-vertex model

## 1. Statement and strategy

We use the conventions of Physics Commons PC-90717 [1]. In particular, in the order $++, +-, -+, --$ on a pair of arrows, the local matrix with column $(L,D)$ and row $(R,U)$ is

$$
 R(a,b,c,d)=\begin{pmatrix}a&0&0&d\\0&b&c&0\\0&c&b&0\\d&0&0&a\end{pmatrix}.
$$

The torus partition function $Z_{M,N}$ contracts these matrices, matching the two labels on each edge and summing over all edge labels. We use $N$ for the circumference of a row and $M$ for the number of rows; both are even. Rotating the names of the dimensions does not affect the joint-limit assertion.

**Theorem 1.** Let $a,b,c,d>0$ with $c>a+b+d$. Take $I=K(k)$, $I'=K(\sqrt{1-k^2})$, $\operatorname{snh}w=-i\operatorname{sn}(iw,k)$, and the parameters $0<k<1$, $0<u<\lambda<I'$ specified by

$$
 a:b:c:d=\operatorname{snh}(\lambda-u):\operatorname{snh}u:\operatorname{snh}\lambda:
 k\operatorname{snh}\lambda\operatorname{snh}u\operatorname{snh}(\lambda-u).
$$

Put $q=e^{-\pi I'/I}$, $x=e^{-\pi\lambda/(2I)}$, $z=e^{-\pi(2u-\lambda)/(2I)}$. Then

$$
\boxed{\displaystyle
 \lim_{\substack{M,N\to\infty\\ M,N\ \mathrm{even}}}\frac{\log Z_{M,N}}{MN}
 =\log c+\sum_{m=1}^\infty
 \frac{x^{-m}(x^{2m}-q^m)^2(x^m+x^{-m}-z^m-z^{-m})}
 {m(1-q^{2m})(1+x^{2m})}.}
 \tag{1}
$$

The dimensions may tend to infinity independently. The iterated limits give the same value. This pressure is real analytic throughout the principal regime.

Section 7 extends the answer to arbitrary strictly positive weights and discusses the six-vertex, Ising and supersymmetric cases. Section 8 gives the one-sided critical expansion, including the logarithm at an even integral exponent and the cancellation at an odd integral exponent.

**Strategy.** Only one block at widths divisible by four is needed. We construct a *scalar* entire $Q$ by contracting one alternating product vector against a positive left Perron eigenvector. This gives the functional equation without any invertible $Q$-matrix or Bethe eigenvector construction. The key parameter path is $x\downarrow0$ with $q/x^2$ fixed and strictly between zero and one. At this end the scalar $Q$ has a nonzero limit with explicitly spaced simple zeros. Independently we solve the logarithmic root equations, for all sufficiently large widths along the whole path, by a uniform implicit-function argument around quantiles. The limiting Jacobian reduces to a convolution whose multipliers do not vanish. The two constructions agree near the explicit end and hence throughout the path by finite-dimensional analytic continuation. In the final logarithmic calculation it matters that a shifted argument can cross a theta quasi-period. We account for this explicitly.

The proof is analytic. No numerical result or computer algebra output is an input to it.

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

We recall the classical Jacobi formulas in the nome convention of [2, §§20.2, 20.5, 22.2, 22.6, 22.8]. With $C_q=\prod_{j\ge1}(1-q^{2j})$,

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

In particular $E(v+P)=-1/E(v)$, and $h$ has precisely the simple zeros $P\mathbb Z+i\pi\mathbb Z$. Both factors in $h(v)$ are positive for real $0<v<P$. As $v$ runs from $0$ to $P$, $E(v)$ increases from zero to infinity: in the original variable $w=2Iv/\pi$, $\operatorname{snh}w=\operatorname{sc}(w,k')$ with $k'=\sqrt{1-k^2}$, and $\operatorname{sc}=\operatorname{sn}/\operatorname{cn}$ increases on $(0,I')$ with those endpoint limits. The nome parametrizes $0<k<1$ bijectively because $K(k)$ increases strictly from $\pi/2$ to infinity, with positive derivative in the open interval, by its defining integral.

### 2.1. Range and inverse of the parametrization

Write $A=E(\gamma-t)$, $B_*=E(t)$, $C=E(\gamma)$. The weight ratios are $A:B_*:C:AB_*C$. For $v\ge0$ put $S(v)=\sqrt{1+(k+k^{-1})v^2+v^4}$. The Jacobi addition formula for $\operatorname{sn}$ at imaginary arguments, rationalized, gives

$$
 A=\frac{C S(B_*)-B_* S(C)}{1-C^2 B_*^2}
  =\frac{C^2-B_*^2}{C S(B_*)+B_* S(C)}. \tag{4}
$$

The second expression includes $CB_*=1$ by continuity. In particular $AB_*<1$ since $S(C)>C^2$. Squaring the first relation, or multiplying the second by its denominator and using $S^2$, gives

$$
 \mathcal K:=\frac{cd}{ab}=C^2,\qquad
 \mathcal D:=\frac{c^2+d^2-a^2-b^2}{2ab}=S(C)>1+C^2.
$$

This last inequality is $(c-d)^2>(a+b)^2$, and $c>d$ follows from $AB_*<1$.

Conversely for any principal quadruple $\mathcal D>1+\mathcal K$, so $k+k^{-1}=(\mathcal D^2-1-\mathcal K^2)/\mathcal K>2$ determines a unique $0<k<1$. Set $C=\sqrt{\mathcal K}$, $B_*=Cb/c$, and invert $E$ to get $0<t<\gamma<P$. The number $Ca/c$ solves

$$
 (1-C^2 B_*^2)A^2+2\mathcal D B_* A+B_*^2-C^2=0
$$

and satisfies $AB_*<1$ since $d<c$. The polynomial is strictly increasing on $0\le A<1/B_*$: its derivative divided by two is $A+B_*(\mathcal D-C^2AB_*)>0$. Thus (4) gives exactly $Ca/c$. The inverse is real analytic by these formulas and the nonvanishing derivative of $E$ in this interval.

### 2.2. Three local identities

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

From now until Section 6 take $N=2n$ with $n$ **even**. Let $\ell$ be the positive left Perron functional on the **even** block of $T_N(g)$, extended by zero to the other block and normalized by summing its entries to one. It is invariant under cyclic shift of sites and global spin reversal, since these operations preserve the block and commute with $T_N(g)$. It is a simultaneous left eigenvector by commutativity and simplicity in that block; at every physical $t$ its eigenvalue is the even-block Perron value by positivity. Let $\widehat T_N(y)$ use the scalar multiple of $R(t)$ obtained by multiplying each vertex by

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

## 6. Evaluating the pressure and removing the width restriction

### 6.1. Which shifted product contributes?

Now fix the physical $q,x$, let $n\to\infty$ through even integers, and drop the constant in (13), writing $Q(y)=\prod_j h(y-i\theta_j)$. On the real axis $Q$ is strictly positive: the roots are paired oppositely, and none of the angles is zero or a multiple of $\pi$. By (18)–(19), for $0<v<P$,

$$
 \frac{1}{n}\log Q(v)\ \longrightarrow\ J(v):=\int_J \log|h(v-iw)|\rho_x(w)\,dw
 =C_h+v-\sum_{m\ge1}\frac{r_m(e^{-2mv}+q^m e^{2mv})}{m(1-q^m)}, \tag{20}
$$

where $C_h=\log(q^{1/4}C_q^2)$. Here $J(v)$ denotes the integral, not its interval of integration $J$. The logarithm is continuous in $w$ and the Fourier series follows from (2) and (16). Write $\mathcal J(v)$ for the series on the right, which in fact converges for $-g<v<P+g$, as $r_m\le 2e^{-m\gamma}$. For $0<v<P$ we have $J(v)=\mathcal J(v)$. For $0<s<g$, (3) gives the actual limit at $P+s$ as

$$
 J(P+s)=P+2s+\mathcal J(s)=\mathcal J(P+s)+2W(s),\qquad
 W(s)=s+\sum_{m\ge1}\frac{r_m}{2m}(e^{2ms}-e^{-2ms}). \tag{21}
$$

This last equality follows by inserting the two series. $W$ is strictly increasing on $[0,g)$ with $W(0)=0$.

Take first $0<y<g$ and $\gamma+y\ne P$. In (11) the second summand, divided by $Q(y)$, has limiting logarithm per site

$$
 L_+(y)=\log h(g+y)+\tfrac12[\mathcal J(\gamma-y)-\mathcal J(y)]. \tag{22}
$$

The first one gives $L_-(y)=\log h(g-y)+[J(\gamma+y)-\mathcal J(y)]/2$. If $J(\gamma+y)$ were replaced by $\mathcal J(\gamma+y)$, their difference $L_+-L_-$ would be $W(y)$: the $\log h$ difference contributes $2y$ and coefficients $\alpha_m$ of $(e^{2my}-e^{-2my})/m$, and the half-difference of the two series contributes $-y$ and coefficients $-r_m\beta_m/2$; use $2\alpha_m-\beta_m r_m=r_m$. Thus the actual difference is

$$
 L_+(y)-L_-(y)=W(y)-W\bigl(\max\{0,\gamma+y-P\}\bigr)>0, \tag{23}
$$

since $\gamma<P$. This accounts also for the case $\gamma+y>P$, where the uncorrected logarithmic formula on the initial strip would not give the actual limit. Both summands are positive, so $N^{-1}\log\Lambda_N(y)\to L_+(y)$.

### 6.2. Simplifying the series

Changing from (10) to the prescribed $c$ adds $\log c-\log\widehat c(y)$ per vertex. Thus the correction to $\log c$ in the limiting pressure is

$$
 L_+(y)-\log\widehat c(y)=
 \log\frac{H(g+y)}{H(\gamma)}+\log\frac{B(0)}{B(g-y)}
 +\tfrac12[\mathcal J(\gamma-y)-\mathcal J(y)]. \tag{24}
$$

For $0<v<P$, the product (2) yields

$$
\begin{aligned}
 \log H(v)&=\log(q^{1/4}C_q)+v-\sum_{m\ge1}\frac{e^{-2mv}+q^{2m}e^{2mv}}{m(1-q^{2m})},\\
 \log B(v)&=\log C_q-\sum_{m\ge1}\frac{q^m(e^{-2mv}+e^{2mv})}{m(1-q^{2m})}.
\end{aligned}
$$

The second also holds at zero. The non-series terms in (24) cancel. For an index $m$ write $X=x^m$, $U=q^m$, $V=e^{2my}=z^{-m}$. After multiplication by $m(1-U^2)$ the three contributions in (24) are

$$
\begin{aligned}
 & X^2+U^2/X^2-X/V-U^2 V/X,\\
 & U(XV+1/(XV)-2),\\
 & -\frac{X(1+U)}{1+X^2}\left[(X^2-U)V+(U/X^2-1)/V\right].
\end{aligned}
$$

Their sum is $(X^2-U)^2(X+X^{-1}-V-V^{-1})/[X(1+X^2)]$, proving (1) for the even-sector eigenvalue at the indicated $y$. The right side is even in $y$; the eigenvalue is too by (11)–(13). For the missing points $y=0$ or $|y|=P-\gamma$ in the physical interval, no logarithmic estimate on individual near-zero factors is needed: if all four positive weights have logarithms changed by at most $\delta$, every row entry changes by a factor between $e^{-N\delta}$ and $e^{N\delta}$, and so does the even-sector Perron value by monotonicity. This gives equicontinuity of its log divided by $N$ at each physical point. The series in (1) is continuous there, so the result extends by density. In fact the series converges normally in a complex neighborhood of every physical point: $q/x^2$, $x^2$, $x^3 z$ and $x^3/z$ all have modulus $<1$ there. Together with Section 2 this gives the claimed real analyticity.

### 6.3. The joint limit

Denote by $Z^+_{M,N}$ the contribution with even vertical parity, which is constant over rows, and by $\lambda_N^+$ the even-block Perron value in the *given* weights. For $w=\min(a,b,c,d)>0$, $W_0=\max(a,b,c,d)$, the even block $T$ has entries in $[2w^N,2W_0^N]$. Hence

$$
 2w^N(\lambda_N^+)^{M-1}\ \le\ Z^+_{M,N}=\operatorname{tr}(T^M)\ \le\ 2^{N-1}(\lambda_N^+)^M.
$$

For the lower bound use $\operatorname{tr}(T T^{M-1})\ge2w^N\sum_{ij}(T^{M-1})_{ij}$ and that the sum dominates the spectral radius of the nonnegative matrix. The upper bound follows by summing powers of eigenvalues. Also $2^N w^N\le\lambda_N^+\le 2^N W_0^N$ by row sums. Consequently $\log Z^+_{M,N}/(MN)=\log\lambda_N^+/N+O(1/M)$ uniformly in $N$.

For any $l\ge1$ insert $l$ columns across a fixed vertical seam. Continue each cut horizontal arrow straight across the new columns, and take each new vertical column to be uniformly up or uniformly down. These new vertices are all of types $a,b$, and a single choice of the first new vertical sign puts the extended configuration in the even block. This is an injection, since deleting the columns recovers the original arrows. Thus $Z^+_{M,N+l}\ge w^{lM} Z_{M,N}$. Take multiples of four $N_-<N<N_+$ at distance at most four from $N$. For $N$ large,

$$
 w^{(N-N_-)M} Z^+_{M,N_-}\le Z_{M,N}\le w^{-(N_+-N)M} Z^+_{M,N_+}.
$$

This proves the joint limit, with the same value (1). For fixed circumference, each positive parity block has a Perron limit under powers, so the inner infinite-length limit exists. The same applies in the other direction, by reading the local array along columns (the horizontal and vertical interchange preserves all four types). The joint limit therefore also gives both iterated limits. This finishes the proof of Theorem 1. $\square$

## 7. Other regimes and three checks

### 7.1. Every strictly positive quadruple

The following prescription uses only identities on the finite even tori and (1). It does not require a logarithm of a signed partition function. First, componentwise multiplication of an arrow configuration by any fixed allowed configuration is a bijection and acts locally by multiplication in the group of allowed sign patterns modulo simultaneous negation. This is the four-group with identity type $a$. Each constant type can be realized: use all plus for $a$, all horizontal plus and vertical minus for $b$, and alternating patterns for $c,d$ (for $c$ the outgoing right and up signs at $(i,j)$ are $-(-1)^{i+j},(-1)^{i+j}$; reverse all vertical signs for $d$). This moves any chosen weight into the $c$ position by a uniform permutation.

Every count is even. Indeed the two type $d$ patterns are all-in and all-out, so occur equally often by total flux conservation; then apply the constant-type bijections. Thus signs of arbitrary weights may be discarded in $Z$. Conjugating the matrix $R$ on both tensor factors by $2^{-1/2}\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)$ gives the same form $R$ with transformed weight vector

$$
 \mathcal H w=\frac12\begin{pmatrix}
 1&1&1&1\\1&1&-1&-1\\1&-1&1&-1\\1&-1&-1&1
 \end{pmatrix} w,\qquad w=(a,b,c,d)^T. \tag{25}
$$

At each contracted edge the two orthogonal changes cancel. In particular $Z(w)=Z(|\mathcal H w|)$.

If one weight exceeds the sum of the others we permute and use (1). If all four are less than the sum of the others, put $S=(a+b+c+d)/2$. The sum of the absolute values of coordinates $2,3,4$ of $\mathcal H w$ is $\max_i |2w_i-S|$: take the maximum of the eight signed sums. It is strictly less than $S$ since $0<w_i<S$. Thus after taking absolute values there is a strictly dominant coordinate. If the other coordinates are nonzero use the preceding case. Otherwise take the continuous extension of this prescription. More precisely, for *any* positive $w$ on the exceptional hyperplanes (including a weight equal to the sum of the others), take $w_\epsilon=w+\epsilon(1,2,4,8)^T$ for sufficiently small $\epsilon>0$. No relevant linear hyperplane contains this direction. The answer is the limit of the already specified formula at $w_\epsilon$. This is an effective prescription with error at most $\max_i|\log((w_\epsilon)_i/w_i)|$, by the same termwise comparison for $Z$ as in Section 6. It proves existence and uniqueness of this extension and the joint limit there. Finally (25) also gives existence and the same value for its signed image on even tori.

### 7.2. Six-vertex, Ising, supersymmetric

**Six-vertex.** For $d=0$, $c>a+b>0$ with $a,b>0$, the absolute image under (25) has four strictly positive coordinates. The pressure is therefore continuous from $d>0$ at this boundary, by applying the comparison to the transformed weights. At fixed $\gamma,t$ and $q\downarrow0$, (2) gives $a:b:c:d\to\sinh(\gamma-t):\sinh t:\sinh\gamma:0$ in ratios, and (1) converges to its $q=0$ specialization by geometric domination. These ratios exhaust the boundary: choose $\cosh\gamma=(c^2-a^2-b^2)/(2ab)>1$ and $\sinh t=(b/c)\sinh\gamma$, then the subtraction formula gives $\sinh(\gamma-t)=(a/c)\sinh\gamma$. For $a\ge b$ the specialization is equivalently

$$
 \log a+t+\sum_{m\ge1}\frac{e^{-m\gamma}\sinh(2mt)}{m\cosh(m\gamma)},
$$

by expanding $\log(a/c)=\log[\sinh(\gamma-t)/\sinh\gamma]$. This is the antiferroelectric formula of [4, Theorem 1, (4), (6)] with $\zeta=\gamma$ and $\theta=\pi t/\gamma$.

**Decoupled Ising.** By (3), $E(P-v)=1/E(v)$, so $ab=cd$ iff $C=E(\gamma)=1$ iff $\gamma=P/2$, i.e. $q=x^4$. In this case the summand of (1) reduces to

$$
 \frac{X^3(1-X^2)(X+X^{-1}-V-V^{-1})}{m(1+X^2)^2(1+X^4)},\qquad X=x^m,\quad V=e^{2my}.
$$

To identify the decoupling directly, multiply arrows by the constant-$c$ pattern. The new signs are products of spins on the two adjacent faces, possibly with boundary twists on the two cycles: the vertex constraint means the product around each elementary dual square is one. On the lifted plane fix one spin and integrate the signs along paths; the two periods give the twists. There are two spin lifts per configuration. If the two diagonal spin products at one vertex are $s_1,s_2$, its four weights in the new variables are $c$ for $(+,+)$, $a,b$ for the two single minuses, and $d$ for $(-,-)$, by multiplication of incident signs. For example with faces NW, NE, SE, SW in cyclic order, the two products NW·SE and NE·SW are respectively $UR$ and $LU$ in the new signs. Thus the weight factors as $c$ times powers of $a/c$ and $b/c$ for disagreements on the two diagonals, since $d/c=ab/c^2$. The two checkerboard sublattices of faces are independent Ising graphs with the two diagonal directions as axes. Twists alter only $O(M+N)$ bonds, and all factors are positive, so they give the same pressure. This identifies (1) directly with the pressure of the two Ising systems in this normalization.

**Supersymmetric.** For $q=x^6$ the answer is $\log(c+d)$. Indeed $1+d/c=1+E(g-y)E(g+y)$. The numerator

$$
 U(y)=B(g-y)B(g+y)+H(g-y)H(g+y)
$$

is $i\pi$-periodic, entire, and has multiplier $-e^{P+2y}$ under $y\mapsto y+P$ by (3). It is proportional to $\theta_4(iy,\sqrt q)$: for a Laurent expansion in $e^{2y}$ this multiplier determines every coefficient from the constant one, and the indicated theta function satisfies that law. Fix the constant by $U(g)=B(0)B(2g)$. Expanding the logarithm with (2) gives

$$
 \log(1+d/c)=\sum_{m\ge1}\left[\frac{\sqrt U}{1-U}-\frac{U(X+X^{-1})}{1-U^2}\right]
 \frac{X+X^{-1}-V-V^{-1}}{m},\qquad U=q^m.
$$

At $U=X^6$ the bracket equals $(X^2-U)^2/[X(1-U^2)(1+X^2)]$, as required.

## 8. Critical expansion from the principal side

We make precise the temperature and anisotropy variables for the one-sided critical assertion. Fix

$$
 r=\lambda/I'=\mu/\pi\in(0,1),\qquad \nu=1/r=\pi/\mu>1,\qquad
 s=2u/\lambda-1\in(-1,1),\qquad T=\exp(-\pi^2/P).
$$

Here $T$ is a dimensionless distance variable, not a transfer matrix. The limit is $P\downarrow0$, with $\gamma=rP$ and $2y=srP$. Results below are locally uniform for $s$ in the open interval. We state them for $F=\psi-\log c$, so changing the overall weight scale contributes no spurious singularity.

**Theorem 4.** If $\nu$ is not an integer, there is a real analytic background $F_{\rm reg}(T,s)$ at $T=0$ such that

$$
 F=F_{\rm reg}-4\cot(\pi\nu/2)\cos(\pi s/2)\,T^\nu+o(T^\nu).
 \tag{26}
$$

If $\nu$ is an even integer there is an analytic background with

$$
 F=F_{\rm reg}-\frac8\pi\cos(\pi s/2)\,T^\nu\log T+o(T^\nu). \tag{27}
$$

If $\nu$ is an odd integer, $F$ is real analytic in $T$ at zero (with $s$ fixed, and locally jointly with $s$). In particular the leading singular amplitude vanishes. These expansions also give the same powers and logarithm in $\delta=(c-a-b-d)/c$, since

$$
 \delta=32\cos C_*\sin A_*\sin B_*\,T+O(T^2),\qquad
 C_*=\mu/2,\quad A_*=(1-s)C_*/2,\quad B_*=(1+s)C_*/2. \tag{28}
$$

Thus in a regular transverse temperature coordinate the nonzero singularities have exponent $2-\alpha=\pi/\mu$, with the logarithmic exception in (27).

*Proof.* To check (28), the complementary nome is $q'=e^{-\pi I/I'}=\sqrt T$. The imaginary transformation and theta formulas [2, Table 22.6.1 and §22.2] give

$$
 \sqrt k\operatorname{snh}w=\sqrt k\operatorname{sc}(w,k')
 =\theta_1(v,q')/\theta_2(v,q'),\qquad v=\pi w/(2I').
$$

By the product expansions this is $\tan v\,(1-4T\cos(2v)+O(T^2))$, analytic in $T$ near zero at $0<v<\pi/2$. Write this function as $E_T(v)$. The distance is

$$
 1-\frac{E_T(A_*)+E_T(B_*)}{E_T(C_*)}-E_T(A_*)E_T(B_*).
$$

Its constant vanishes by tangent addition. For the linear term put $U=\tan A_*$, $V=\tan B_*$. Divided by four it is

$$
 \frac{U\cos(2A_*)+V\cos(2B_*)-(U+V)\cos(2C_*)}{\tan C_*}
 +UV(\cos(2A_*)+\cos(2B_*)).
$$

Using $\tan v\cos(2v)=\sin(2v)-\tan v$ and $(U+V)/\tan C_*=1-UV$ gives $2\cos C_*[(1+UV)\cos(A_*-B_*)-(1-UV)\cos C_*]=8\cos C_*\sin A_*\sin B_*$. This proves (28) with nonzero derivative. The parameters cover the positive critical face: for prescribed $a/c,b/c>0$ of sum less than one, solve $1-(a+b)/c=(ab/c^2)\tan^2 C_*$, then $\tan A_*=(a/c)\tan C_*$ and $\tan B_*=(b/c)\tan C_*$ yield $A_*+B_*=C_*$ by the addition formula. This also identifies the critical pressure by continuity.

Substituting $q=e^{-2P}$, $x=e^{-rP}$, $z=e^{-srP}$ into (1) gives

$$
 F=P\sum_{m\ge1}G(mP),\qquad
 G(v)=\frac{2\sinh^2((1-r)v)}{v\sinh(2v)}
 \left(1-\frac{\cosh(srv)}{\cosh(rv)}\right). \tag{29}
$$

This is even, analytic at zero with $G(0)=0$, and rapidly decreasing on the real line with all derivatives. Poisson summation gives

$$
 F=\tfrac12\widehat G(0)+\sum_{p\ge1}\widehat G(2\pi p/P),\qquad
 \widehat G(\xi)=\int_{\mathbb R}G(v)e^{i\xi v}\,dv.
$$

To keep the contour argument valid also for irrational $\nu$ we need only a **finite** upward shift. Choose $h_*>\nu$ strictly below both $3\nu$ and the next integer greater than $\nu$. Move to $\operatorname{Im}v=\pi h_*/2$. Along any fixed such line the integrand before $e^{i\xi v}$ is integrable, with tails bounded by a constant times $e^{-2r|\operatorname{Re}v|}/|v|$; the vertical sides vanish. The sum of the shifted integrals for $p\ge1$ is $O(T^{h_*}/(1-T^{h_*}))$. For $1\le j<\nu$ the possible poles $v_j=i\pi j/2$ from $\sinh(2v)$ are at most simple. Their contributions are $2\pi i\operatorname{Res}_{v_j}G\cdot T^j/(1-T^j)$, analytic at zero. Along with $\widehat G(0)/2$ these are analytic also in $s$ locally, by uniform integrability for $|\operatorname{Re}s|<1$ on compact subsets.

The remaining possible pole is at $v_*=i\pi\nu/2$ from $\cosh(rv)$. When $\nu$ is not integral,

$$
 2\pi i\operatorname{Res}_{v_*}G
 =2\pi i\frac{2\cos^2(\pi\nu/2)\cos(\pi s/2)}{(i\pi\nu/2)i\sin(\pi\nu)ir}
 =-4\cot(\pi\nu/2)\cos(\pi s/2).
$$

Multiplying by $T^\nu/(1-T^\nu)$ proves (26). When $\nu$ is even the pole is double. Its quadratic Laurent coefficient is $b_{-2}=-(2/\pi)\cos(\pi s/2)$, since the product of $v_*$ with the derivatives of $\sinh(2v)$ and $\cosh(rv)$ there is $-\pi$. The simple Laurent coefficient gives another analytic term. The quadratic one gives

$$
 \sum_{p\ge1}2\pi i\,i(2\pi p/P)b_{-2}T^{p\nu}
 =-\frac8\pi\cos(\pi s/2)\log T\,\frac{T^\nu}{(1-T^\nu)^2}.
$$

This proves (27).

For odd integral $\nu$, every zero of $\cosh(rv)$ in the upper half-plane occurs at $i\pi j/2$ with $j=(2l+1)\nu$ and is canceled together with the zero of $\sinh(2v)$ by the double zero of $\sinh^2((1-r)v)$. All other poles are at most simple on the integer grid. We can now move to $h_*=m+1/2$ for arbitrarily large integers $m$. On these lines $|\sinh(2v)|=\cosh(2\operatorname{Re}v)$ and $|\cosh(rv)|\ge c_\nu\cosh(r\operatorname{Re}v)$ for a fixed $c_\nu>0$ by periodicity and avoidance of its zeros. For real $s$, $|\cosh(srv)|\le\cosh(sr\operatorname{Re}v)$, so the shifted integrals before the exponential factor are bounded in $L^1$ uniformly in $m$. Letting $m\to\infty$ leaves a convergent sum of the integer-grid residue terms. Their coefficients are $O_\nu(1/j)$ for real $s$, since the nonzero $|\cos(r\pi j/2)|$ are bounded below. Locally for complex $s$ the same coefficients grow at most exponentially in $j$, which gives a holomorphic extension of that series around $T=0$ and each real $-1<s<1$. This proves the last assertion. $\square$

## 9. Relation to earlier work and scope

The weights, the principal-regime question and the proposed answer (1) are those in [1], credited there to R. J. Baxter. The formula is not proposed here as new. For the historical provenance and the precise passages of Baxter's book discussed in the problem we rely on [1]. Baxter's later account [3, Section 7, especially (116)–(125) and (133)] discusses the functional equation, gauge conventions, root constraints and the distinction between eigenvector and eigenvalue constructions. Our approach uses the functional-equation idea, not any assumption of completeness from that literature. The commuting-transfer formalism is also described in [5, Section 2]; the results on other boundary conditions in that work are not used to infer the even periodic spectrum.

The ideas of comparing Bethe roots to quantiles and identifying a Perron branch by analyticity have precedents in the rigorous six-vertex analysis [4, especially Theorems 4–5, Definition 7 and Lemma 9]. The proof above specializes to the elliptic half-filled root equation, despite the absence of fixed arrow number. Its decisive points are the one-column scalar projection, the path $q=D_0x^2$ on which the limiting projection is nonzero with explicitly labeled roots, the sup-norm inverse bound for the discretized Jacobian, and the continuation of the *zeros of the projected function*. These suffice without a string hypothesis, an analytic invertible $Q$-operator, a zero-free strip for $\Lambda_N$, or a passage from the ideal Bethe equations to nonvanishing Bethe vectors. The last logarithmic calculation explicitly handles the shift through $P$. Section 7.2 also agrees with the special supersymmetric pressure described in [1] using [6, Theorems 1.1 and 3.6]; our reduction there is a direct series identity.

The claims are about pressure, not the whole transfer spectrum, order parameters or the equivalence of boundary conditions for a polarization observable. The expansion in Section 8 is from the principal side, at fixed $\mu$ and nonsingular anisotropy. A path with an independently nonanalytic overall scale or varying singular anisotropy need not have that same expansion for the unnormalized pressure.

### References

1. Yue Ma, Physics Commons PC-90717, [Baxter's free energy of the eight-vertex model as a theorem: the whole principal regime](https://github.com/OpenRSI-Foundation/physics-commons/issues/5697), problem statement and discussion of prior work.
2. NIST Digital Library of Mathematical Functions, [§20.2](https://dlmf.nist.gov/20.2), [§20.5](https://dlmf.nist.gov/20.5), [§22.2](https://dlmf.nist.gov/22.2), [§22.6](https://dlmf.nist.gov/22.6), [§22.8](https://dlmf.nist.gov/22.8), theta and Jacobi function conventions and identities.
3. R. J. Baxter, [Completeness of the Bethe ansatz for the six and eight-vertex models](https://arxiv.org/abs/cond-mat/0111188v2), Section 7.
4. H. Duminil-Copin, K. K. Kozlowski, D. Krachun, I. Manolescu and T. Tikhonovskaia, [On the six-vertex model's free energy](https://arxiv.org/abs/2012.11675v2).
5. G. Niccoli and V. Terras, [The 8-vertex model with quasi-periodic boundary conditions](https://arxiv.org/abs/1508.03230v1), Section 2.
6. C. Hagendorf and J. Liénardy, [On the transfer matrix of the supersymmetric eight-vertex model. I. Periodic boundary conditions](https://arxiv.org/abs/1711.04397v2).
