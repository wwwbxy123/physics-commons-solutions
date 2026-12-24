# A right-endpoint bound for the mixed-field Ising chain (partial only)

This does **not** prove Milestone 1 or 2. It rules out sufficiently fast exponential localization and gives an exponential lower bound on the smallest commutator on a finite interval. The arguments are on the infinite chain.

## Result

On-site rotations permit writing $g=|g|>0$, $h=|h|>0$. Set $K=[H,\cdot]/(2i)$. On centered Pauli polynomials let $R$ be the rightmost occupied site, a diagonal operator. Choose a real $q>1$ satisfying

$$
 qg>\sqrt{3/2},\qquad g(q+1/q-2)>2h(h+1)+\frac{h^2}{q^2 g^2-1},\qquad
 (q-g)(g+1/q)>2h. \tag{1}
$$

For example $q=2+g+(2+2h+3h^2)/g$ satisfies (1). Alternatively, at $g=h=1$, one can take $q=3/2$ by the integer certificate below, despite (1) failing there. There is $c=c(g,h,q)>0$ such that for every centered local $A$ and every real $\lambda$,

$$
 \|q^R (K-i\lambda) A\|_2\ge c\|q^R A\|_2. \tag{2}
$$

Consequently a conserved $A$ as in Milestone 1 with $\mu\ge\log q$ is scalar. In fact let $A$ be any nonzero centered $L^2$ solution of $(K-i\lambda)A=0$ coefficientwise. This includes centered fixed vectors for $\lambda=0$, by pairing with local strings and differentiating. Denote by $a_j$ the norm of the right endpoint $j$ component. Then for every integer $n$,

$$
 c^2\sum_{j\le n}q^{2j}a_j^2\ \le\ q^{2(n+1)}a_n^2+q^{2n}a_{n+1}^2. \tag{2a}
$$

Indeed truncate $A$ to the strings in $[-m,n]$, by the coordinate projection $P_{m,n}$. The residual $(K-i\lambda)P_{m,n}A=[K,P_{m,n}]A$ has contributions only from the two crossing bonds: each bond commutator divided by $2i$ is a signed partial permutation, and terms inside or outside commute with the projection. At the right cut only the moves from endpoint $n$ to $n+1$ or back cross the projection, with orthogonal images; this gives the right side of (2a) as an upper bound on that contribution's squared weighted norm. The left cut has weighted norm at most $q^n$ times the norm on strings of left endpoint $-m$ or $-m-1$; this tends to zero as $m\to\infty$. Now use (2). No decay assumption on the opposite side is needed.

By fixing one nonzero $a_j$ on the left, (2a) implies $a_n^2+a_{n+1}^2\ge C_A q^{-2n}$ for all sufficiently large $n$. Thus $\|q^R A\|_2=\infty$. For Milestone 1, subtract the trace and choose $1<q'<q$ sufficiently close to $q$ so (2) also holds at $q'$: (1) is open, and at the certified point $K_{q'}-K_q$ in the formula below is bounded with norm tending to zero. If $\mu\ge\log q$, then $\|(q')^R A\|_2<\infty$, since for $I=[a,b]$ one has $b\le |I|+\operatorname{dist}(I,0)$ and only polynomially many intervals at each value of the latter. This is impossible for a nonzero centered vector.

For a centered polynomial on $[a,b]$, applying (2) at $\lambda=0$ and its reflected version and splitting at the midpoint gives

$$
 \|[H,A]\|_2\ge \sqrt 2\, c\, q^{-1-(b-a)/2}\|A\|_2. \tag{3}
$$

In fact at least half the squared mass has right endpoint at least $(a+b)/2$ or left endpoint at most $(a+b)/2$, and $KA$ is supported within $[a-1,b+1]$.

## Right-boundary calculation

Identify a nonempty string with its last letter $x,y,z$, its right endpoint $j\in\mathbb Z$, and the word on sites $j-1,j-2,\ldots$ (eventually $i$, the identity). Write $\psi=q^R A=(x,y,z)$, using lowercase letters also for the three coefficient vectors in the common Hilbert space of the endpoint and word. Inner products below mean their real parts. Write $W_s$ for increasing $j$ by one and prefixing $s$ to the word, for $s=i,x,y,z$. These are isometries, $W_s^*W_t=\delta_{st}$ and $\sum_s W_s W_s^*=1$. Set

$$
 N=W_zW_i^*+W_iW_z^*,\quad B=h+N,\quad P=W_xW_x^*+W_yW_y^*,\quad \xi=W_y x-W_x y.
$$

Let $T$ be $K$ restricted to the half-chain of the word, leaving $j$ untouched, minus $i\lambda$. All computations are on finite linear combinations; $T$ is skew-symmetric for the real inner product. Directly from $[Z,X]/(2i)=Y$, $[Z,Y]/(2i)=-X$, and cyclic permutations,

$$
 (a,b,c')=K_q\psi:=q^R (K-i\lambda)q^{-R}\psi=
 (Tx-By-q^{-1}W_y^*z,\ Ty+Bx-gz+q^{-1}W_x^*z,\ Tz+gy+q\xi).
$$

Indeed the exterior $ZZ$ bond creates a new endpoint $Z$ from $X,Y$, with the reverse operation having opposite sign. The interior bond acts on a transverse endpoint by toggling the nearest word letter $i\leftrightarrow z$. Moreover $[T,W_x]=W_y B$ and $[T,W_y]=-W_x B+gW_z$. In particular

$$
 T\xi=q^{-1}Pz+g(W_z x-W_x z)+W_y a-W_x b.
$$

Use $X=\|x\|$, $Y=\|y\|$, $Z=\|z\|$, $p^2=X^2+Y^2$, $d=\|\xi-y\|$, $w=\|(1-P)z\|$, $v=\|Pz+W_x z\|$, $r=\langle W_xz,z\rangle$. Three exact identities, obtained by moving $T$ in pairings, are

$$
\begin{aligned}
 F_1&=\langle \xi,c'\rangle+\langle W_y a-W_x b,z\rangle
 =qp^2+g\langle\xi,y\rangle-q^{-1}\|Pz\|^2+gr-g\langle W_zx,z\rangle,\\
 F_2&=-\langle z,b\rangle-\langle y,c'\rangle
 =gZ^2-q\langle\xi,y\rangle-gY^2-\langle Bx,z\rangle-q^{-1}r,\\
 F_3&=\langle x,b\rangle+\langle y,a\rangle
 =\langle Bx,x\rangle-\langle By,y\rangle-(g+q^{-1})\langle x,z\rangle
 +q^{-1}\langle W_x x-W_y y,Pz+W_x z\rangle.
\end{aligned}
$$

Put $k=h/(g+q^{-1})$, $F=F_1+F_2-kF_3$. Using $2(p^2-\langle \xi,y\rangle)=X^2+d^2$ and $2(Z^2+r)=v^2+w^2$ gives

$$
\begin{aligned}
 2F\ \ge{}&(q+g)X^2+(q-g)d^2+(g+q^{-1})w^2+(g-q^{-1})v^2-2(g+1)Xw\\
 &-2k\left((h+1)X^2-hY^2+d^2+q^{-1}pv\right).
\end{aligned}
$$

Here $N$ is a contraction supported on $1-P$, and $\|(1-P)y\|\le d$ since $P\xi=\xi$. Complete the squares in $w,v$, discard the squares, and multiply by $g+q^{-1}$. The resulting lower bound for $2(g+q^{-1})F$ is

$$
 \left(g(q+q^{-1}-2)-2h(h+1)-\frac{h^2}{q^2g^2-1}\right)X^2
 +h^2\left(2-\frac1{q^2g^2-1}\right)Y^2
 +\left((q-g)(g+q^{-1})-2h\right)d^2.
$$

By (1) these three coefficients are positive. Let $m$ be the smaller coefficient on $X^2,Y^2$, and $L=2(g+q^{-1})(4+k)/m$. Normalize $\|\psi\|=1$ and write $\varepsilon=\|K_q\psi\|$. The pairing formulas give $|F_1|,|F_2|\le 2\varepsilon$, $|F_3|\le\varepsilon$, hence $p^2\le L\varepsilon$. But $F_2\ge(g-q^{-1})Z^2-(q+g)p^2-(h+1)p$, so for $\varepsilon\le1$,

$$
 g-q^{-1}\le \left((q+2g)L+(h+1)\sqrt L+2\right)\sqrt{\varepsilon}.
$$

This gives (2), uniformly even in $\lambda$. It requires $g>0$ and degenerates at $g=0$, as it must.

## Exact certificate at $g=h=1$, $q=3/2$

The accompanying integer checker is self-contained. Here is its interpretation. For $a=(s,u)$, a component $s=x,y,z$ and a word $u$ of length at most two, let $E_a$ insert $W_u$ in component $s$ ($W_{uv}=W_u W_v$). For each length $l$, $\sum_{|u|=l,s} E_a E_a^*=1$. Write $a t=(s,u t)$. Form a real symmetric operator $Q$ from the first 54 integers in `COEFF`, in the order in `make`: each integer $m$ contributes $m(E_a E_b^*+E_b E_a^*)$ for an even-$Y$ index $a$ and odd-$Y$ index $b$ of lengths at most one. Thus $\|Q\|\le 28467824$.

Since $K_q^*=-K_{1/q}$ on polynomials, expand

$$
 6(K_{1/q} Q-Q K_q)=\sum_{a,b} M_{ab} E_a E_b^* .
$$

For each term $E_a E_b^*$ in $Q$, `half` adds $6(K_{1/q}E_a-E_a T)E_b^*$ and its adjoint. The omitted $T$ cancels since both orders of $a,b$ occur. `D` lists the off-diagonal entries of $6K_{1/q}$; `COMM` lists $[T,W_s]$. Besides the two transverse identities above, the latter uses $[T,W_i]=W_z J$ and $[T,W_z]=-W_y+W_i J$ for $J=W_yW_x^*-W_xW_y^*$, by the same bond rule. A triple $(d,r,l)$ denotes $dW_r W_l^*$. The remaining integers add multiples of the zero identities $E_a E_b^*-\sum_t E_{a t}E_{b t}^*=0$ and their adjoints. The checker verifies all leading principal minors of $M-12000 I$ are positive by fraction-free elimination. Therefore $6(K_{1/q}Q-QK_q)\ge 36000 I$, as the three word lengths each sum to the identity. Pairing with $\psi$ gives (2) with $c=36000/341613888$.

## Gap

There is no control here for arbitrarily small $\mu$. A positive certificate at fixed $q>1$ does not give one at $q=1$, nor does it exclude slowly decaying eigenvectors by truncation. In particular this does not establish relaxation at any parameter pair.
