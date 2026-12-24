# A boundary spin and the absence of ballistic transport in the easy-axis XXZ chain

## 1. Statement

This is a partial answer to PC-90766 (issue #5813) at infinite temperature and zero mean magnetization. We prove **Milestone 1 for every finite anisotropy $\Delta>1$**. We also give bounds toward Milestone 2, not a proof of diffusive scaling.

Use spin $1/2$, $S^a=\sigma^a/2$, $q_x=S^z_x$, and the product normalized trace $\omega$ on the line. Put
$$
 h_{x,x+1}=S^x_x S^x_{x+1}+S^y_x S^y_{x+1}+\Delta q_xq_{x+1},
 \qquad j_x=S^x_x S^y_{x+1}-S^y_x S^x_{x+1}.
$$
Write $\alpha_t$ for Heisenberg evolution by the sum of the $h$'s, with derivative $i[H,\cdot]$. Define
$$
 I_x(t)=\int_0^t\alpha_u j_x\,du,\quad A(t)=\omega(I_0(t)^2),\quad
 C(t)=\sum_x\omega((\alpha_t j_x)j_0),\quad
 W(t)=\sum_x x^2\omega((\alpha_t q_x)q_0).
$$

**Theorem.** At fixed $\Delta=\cosh\eta$, $\eta>0$, with constants depending only on $\Delta$, for all sufficiently large $t$,
$$
 \left|\frac1t\int_0^t C(u)\,du\right|\le C_1t^{-1/5},\qquad
 c_1t\le W(t)\le C_2t^{8/5} .                                      \tag{1}
$$
In particular $\mathcal D_{\mathrm w}(\Delta)=0$ in the normalization of the question. The variance $A(t)=\langle Q_t^2\rangle$ satisfies
$$
 A(t)\le C_3t^{4/5},\qquad
 \frac1t\int_0^t A(u)\,du\ge c_2\left(\frac{t}{\log(2+t)}\right)^{1/3},\qquad
 \limsup_{t\to\infty}\frac{A(t)\log^{3/2}(2+t)}{\sqrt t}>0 .          \tag{2}
$$
Here $c_1,c_2,C_1,C_2,C_3$ are positive, and positive constants denoted $c,C$ below can change between estimates. No sign assumption on the spatial spin correlation is used.

The proof of the Drude claim ends in Section 5. Its main step is to pass a spin-$s$ auxiliary system through a finite chain with unitary gates. This moves a Hamiltonian term from one boundary to the other. In the bulk it changes the spin current by a time derivative. On the other hand, at large $s$ the gates nearly reverse the current in normalized Hilbert–Schmidt norm. A two-site partial trace makes this last statement useful even for a spatial sum. We retain the auxiliary system, without taking a transfer-matrix trace or asserting completeness of conserved quantities.

## 2. Thermodynamic limits and spatial sums

Use normalized trace also on finite systems, including any auxiliary space, and write $\|X\|_p$ for the corresponding Schatten norm, with $\|X\|_\infty$ the operator norm. The continuity equation is
$$
 \frac{d}{dt}\alpha_t q_x=\alpha_t(j_{x-1}-j_x).                    \tag{3}
$$
Indeed $i[h_{x,x+1},q_{x+1}]=j_x=-i[h_{x,x+1},q_x]$. On the finite open chain in the question, with sites $-L+1,\ldots,L$, the derivative of $N_R$ is the current at the central cut. Expanding the square in the two-measurement formula and using trace cyclicity gives exactly $\omega((N_R(t)-N_R)^2)$: the two square terms give the two single-time moments and the cross term is $-2\omega(N_R(t)N_R)$. Thus the finite variance is the squared normalized Hilbert–Schmidt norm $\|I_0(t)\|_2^2$ for that open dynamics. This uses $q_x$ with eigenvalues $\pm1/2$, so moving one up spin across a cut transfers one unit.

We recall the finite-speed estimates used here. Restrict the evolution of an observable supported on an interval to an enlarged open interval with at least $r$ more sites at each end. The operator norm error compared to any larger chain is bounded by
$$
 C\|X\|_\infty \exp(v|t|-r).                                       \tag{4}
$$
For the estimate, expand by Duhamel around evolution inside the current interval, using only the two crossing bonds in the commutator that enlarges it. Iterate, growing by one site on the selected side each time. Up to $r-1$ enlargements the two expansions agree; the remainder for each is bounded by $\|X\|_\infty(4\|h\|_\infty|t|)^r/r!$ using unitary evolution between enlargements and for the final remainder. This implies (4) after increasing $v$. The same comparison applies to a ring while the enlargement fits without wrapping, or to an extra boundary interaction outside the enlarged interval: the estimate only uses the traversed bonds. In particular it gives the infinite-chain limits, including $A(t)$ at fixed $t$, also when distant boundary terms are present. The tracial dynamics preserves all the norms used below. By truncating the time-dependent factor before it reaches the other factor, spatial pairings of centered one- or two-site operators have exponentially small tails, uniformly on compact time intervals. The same argument applies to their local time derivatives.

For consecutive bonds in a window $F$ of length $\ell$ put $J_F=\sum_{x\in F}j_x$, $I_F(t)=\sum_{x\in F}I_x(t)$. Translation invariance, stationarity and the preceding summability give
$$
 \begin{aligned}
 \ell^{-1}\|J_F\|_2^2&=1/8,\\
 \lim_{\ell\to\infty}\ell^{-1}\omega(I_F(t)J_F)&=\int_0^t C(u)\,du,\\
 \lim_{\ell\to\infty}\ell^{-1}\|I_F(t)\|_2^2
   &=2\int_0^t(t-u)C(u)\,du=W(t).
 \end{aligned}                                                     \tag{5}
$$
For the first identity use the traceless Pauli factors on each site of $j_x$ and $\omega(j_x^2)=1/8$. In the limits each separation $r$ has weight $(1-|r|/\ell)_+$. The last equality follows by differentiating the spin correlation twice, moving one derivative to the other factor with a minus sign, and using (3). This gives the discrete spatial Laplacian of the current correlation, hence $W''=2C$; $W(0)=W'(0)=0$ by the product trace. In particular a second-moment bound in this proof concerns a signed correlation sum, not a probability moment.

## 3. The unitary gate and the moving boundary

Let $s\in\{1/2,1,3/2,\ldots\}$, $d=2s+1$, and use an auxiliary basis $|m\rangle$, $m=-s,-s+1,\ldots,s$, with $M|m\rangle=m|m\rangle$. For $-s-1\le m\le s$ in steps of one set
$$
 a_m=\frac{\sinh((m+1/2)\eta)}{\sinh((s+1/2)\eta)},\quad
 c_m=\frac{\cosh((m+1/2)\eta)}{\sinh((s+1/2)\eta)},\quad
 b_m=\sqrt{1-a_m^2},\qquad \kappa=\frac{\sinh\eta}{2}.             \tag{6}
$$
On the auxiliary space and one physical site define $U,G$ by their matrices on the ordered pair $|m,\uparrow\rangle,|m+1,\downarrow\rangle$:
$$
 U=\begin{pmatrix}a_m&b_m\\ b_m&-a_m\end{pmatrix},\qquad G=c_m\mathbf{1},
 \qquad B=\kappa U G.                                               \tag{7}
$$
At either end use just the existing row and column: $a_s=1$, $a_{-s-1}=-1$, $b_s=b_{-s-1}=0$, so $U=1$ on both singleton blocks. In particular $U^*=U=U^{-1}$, $[U,G]=0$, $B=B^*$, and both $U,B$ preserve $M+q$. This gate is a normalized spin-$s$ XXZ Lax operator; see the references below for background. We prove the needed identity directly.

With subscripts indicating physical sites and a common auxiliary space,
$$
 [h_{12},U_2U_1]=\kappa(U_2G_1-G_2U_1)
                    =U_2U_1B_1-B_2U_2U_1 .                         \tag{8}
$$
Here are details to check orientations and normalization. Denote kets by $|m,++\rangle$, etc. For input $|m,++\rangle$, the only outputs of the commutator are $|m+1,+-\rangle$, $|m+1,-+\rangle$ with coefficients
$$
 \tfrac12 b_m(a_{m+1}-\Delta a_m),\qquad
 \tfrac12 b_m(a_m-\Delta a_{m+1}),
$$
which are $\kappa b_m c_m,-\kappa b_m c_{m+1}$. For input $|m,+-\rangle$, the outputs $|m,+-\rangle$, $|m-1,++\rangle$, $|m+1,--\rangle$ have coefficients
$$
 \tfrac12(b_m^2-b_{m-1}^2),\qquad
 \tfrac12(\Delta a_m-a_{m-1})b_{m-1},\qquad
 -\tfrac12(\Delta a_m-a_{m-1})b_m .
$$
They equal $-\kappa(a_{m-1}c_m+a_m c_{m-1})$, $\kappa c_m b_{m-1}$ and $-\kappa c_m b_m$ by the hyperbolic addition formulas. These are precisely the coefficients on the first right side of (8). Out-of-range outputs are omitted, not evaluated. Simultaneous reversal $m\mapsto-m$, $+\leftrightarrow-$ preserves the gates and $h$, giving the other inputs. The second equality in (8) uses $U^2=1$.

On $N$ sites let $H_{\rm op}=\sum_{x=1}^{N-1}h_{x,x+1}$ and
$$
 T_x=U_x\cdots U_1,\quad T=T_N,\quad
 H_{\rm l}=H_{\rm op}+B_1,\qquad H_{\rm r}=H_{\rm op}+B_N .
$$
In the commutator with $T$, (8) telescopes, as each insertion of $B_x$ at an interior site cancels the one from its other bond. Thus
$$
                     H_{\rm r}T=T H_{\rm l}.                       \tag{9}
$$
For $1\le x<N$ define
$$
 P_x=T_x^* M T_x,\qquad j'_x=T^*j_x T=T_{x+1}^* j_x T_{x+1},\qquad R_x=j'_x+j_x.
$$
Writing $Q_x=\sum_{i=1}^x q_i$, we have $T^* Q_x T=Q_x+M-P_x$, since the later gates commute with $Q_x$ and $T_x$ preserves $Q_x+M$. Now $i[H_{\rm r},Q_x]=-j_x$ and $i[H_{\rm l},Q_x+M]=-j_x$. Conjugating the first equation by $T$ and using (9) proves
$$
              i[H_{\rm l},P_x]=j'_x-j_x=R_x-2j_x .                 \tag{10}
$$
The Hamiltonian in (10) includes the left boundary term. Dropping it directly in this nonlocal commutator would not be justified.

## 4. Spatial trace estimates

**Current reversal.** Consider first two sites and the auxiliary space. On the two anti-aligned physical states $|+-\rangle,|-+\rangle$, the block of $U_2U_1$ between equal auxiliary indices $m$ is
$$
 D_m=\begin{pmatrix}-a_ma_{m-1}&b_{m-1}^2\\ b_m^2&-a_ma_{m-1}\end{pmatrix},
 \qquad \det D_m=-1+a_m^2+a_{m-1}^2 .                              \tag{11}
$$
The current is zero off these physical states and there equals $\tfrac i2\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$. Conservation of the total $z$ component forces the auxiliary indices to match between anti-aligned states. Since $D^{\mathsf T}jD=(\det D)j$ for any real two-by-two matrix $D$ and the indicated current block $j$, tracing gives $\omega(j'_xj_x)=\frac1{8d}\sum_m\det D_m$ on the enlarged finite system. The gates before $x$ drop out here by trace cyclicity as they commute with $j_x$. Hence
$$
 \|R_x\|_2^2=\frac1{4d}\sum_{m=-s}^{s}(a_m^2+a_{m-1}^2)\le C/d .   \tag{12}
$$
Indeed $|a_m|\le\exp(-\eta((s+1/2)-|m+1/2|))$, so only two bounded geometric sums are needed.

A local bound on $R_x$ alone would not control a long sum. But the partial trace of $(U_{x+1}U_x)^*j_x(U_{x+1}U_x)$ over sites $x,x+1$ vanishes. It commutes with $M$ by conservation of the total $z$ component, so is diagonal in the auxiliary basis; it is also Hermitian and purely imaginary since the gates are real. Earlier gates act outside the sites traced out. Thus the partial trace of $R_x$ over its last two sites vanishes as well. Since $R_y$ is supported on the auxiliary space and sites up to $y+1$, the trace pairing of $R_x,R_y$ vanishes for $|x-y|\ge2$. By Cauchy–Schwarz on the remaining pairs,
$$
             \left\|\sum_{x\in F} R_x\right\|_2\le C\sqrt{\ell/d}.  \tag{13}
$$

**Transported auxiliary spin.** A single $P_x$ satisfies $\|P_x\|_2\le s$. For a spatial sum one has
$$
             \left\|\sum_{x\in F} P_x\right\|_2\le C d^2\sqrt\ell . \tag{14}
$$
To see this, the map on diagonal auxiliary matrices $f(M)\mapsto\operatorname{tr}_{\rm site}(U^* f(M) U)$, with normalized site trace, corresponds to the symmetric transition matrix
$$
 (Kf)(m)= f(m)+\tfrac12 b_m^2(f(m+1)-f(m))
              +\tfrac12 b_{m-1}^2(f(m-1)-f(m)).                   \tag{15}
$$
The vanishing end terms are omitted. In $\omega(P_xP_y)$ for $y\ge x$ the common prefix $T_x$ cancels under the trace. Trace out the sites $y,y-1,\ldots,x+1$ successively. This gives
$$
        \omega(P_xP_y)=\langle f,K^{y-x} f\rangle_d,
        \qquad f(m)=m,                                             \tag{16}
$$
where $\langle\cdot,\cdot\rangle_d$ uses uniform probability on the $d$ auxiliary indices.

The gap below $1$ is at least $c/d^2$. In fact $b_m^2\ge1-e^{-2\eta}$ on internal edges, so $\langle g,(1-K)g\rangle_d\ge c d^{-1}\sum_{m=-s}^{s-1}|g(m+1)-g(m)|^2$. The variance of $g$ is bounded by $d\sum_m|g(m+1)-g(m)|^2$ by telescoping any difference and applying Cauchy–Schwarz. For each eigenvalue $z\ne1$ of $K$,
$$
 \ell+2\sum_{k=1}^{\ell-1}(\ell-k)z^k\le C\ell d^2 :
$$
use a geometric sum if $0\le z<1$ and the alternating signs if $-1\le z<0$. The function $f$ is centered and $\|f\|_{2,d}\le s$. Summing (16) and using the spectral decomposition proves (14).

## 5. Upper bounds and order of limits

In the system with Hamiltonian $H_{\rm l}$, integrate (10) and sum over $F$. Denote that evolution by $\alpha^{\rm l}$ and the current integral by $I_F^{\rm l}$. Exactly,
$$
 2 I_F^{\rm l}(t)=\int_0^t\alpha^{\rm l}_u\Big(\sum_{x\in F}R_x\Big)du
             - (\alpha^{\rm l}_t-1)\Big(\sum_{x\in F}P_x\Big).
$$
Unitary invariance of the trace, (13), (14), and alternatively $\|\sum P_x\|_2\le \ell s$, give the following estimate for the **original infinite chain**:
$$
 \|I_F(t)\|_2\le C\left(t\sqrt{\ell/d}+\min\{d^2\sqrt\ell,\ell d\}\right).\tag{17}
$$
Indeed the right side is uniform in $N$ and the position of the window. At each fixed $t,\ell,d$, place $F$ increasingly far from both ends as $N\to\infty$. On the left only integrals of *physical local currents* are being compared, so (4) gives convergence to the original infinite-chain norm. Neither a limit of the nonlocal operators $P_x$ nor any equilibration of an auxiliary spin is required.

Divide (17) by $\sqrt\ell$ and send $\ell\to\infty$ at fixed $d,t$. By (5) and Cauchy–Schwarz we have
$$
 \sqrt{W(t)}\le C(t/\sqrt d+d^2),\qquad
 \left|\int_0^t C(u)\,du\right|\le\sqrt{W(t)/8}.                    \tag{18}
$$
Now take $d=\max\{2,\lceil t^{2/5}\rceil\}$. This proves both upper bounds in (1), including the asserted Cesàro limit. In particular we did not exchange time and volume limits or pass from finite-volume Drude weights to the line.

For the single cut, (3) gives $I_0(t)-I_x(t)=(\alpha_t-1)\sum_{i=1}^x q_i$ for $x\ge1$, of norm at most $\sqrt x$ by static orthogonality. With $F=\{0,\ldots,\ell-1\}$, (17) therefore gives
$$
 \sqrt{A(t)}\le\sqrt\ell+\ell^{-1}\|I_F(t)\|_2
                  \le C\left(\sqrt\ell+d+\frac{t}{\sqrt{d\ell}}\right).\tag{19}
$$
Take $d$ as in (18) and $\ell=\lceil t^{4/5}\rceil$ to get the upper bound in (2).

### Why the hypotheses matter

At nonzero polarization, the invariant product weight with field $\lambda\ne0$ uses the physical one-site density proportional to $e^{\lambda q}$ and the corresponding auxiliary density proportional to $e^{\lambda M}$. Both the gates and the boundary Hamiltonians then preserve the full weight. If the up probability is $p$, the calculation in (11)–(12) now gives
$$
 \omega_\lambda(R_x^2)=p(1-p)\,\mathbb E_{\lambda}(a_m^2+a_{m-1}^2).
$$
The favored endpoint has probability at least $1-e^{-|\lambda|}$ and contributes at least one inside the expectation. Thus (12) fails for fixed finite nonzero field. Using a uniform auxiliary weight with biased physical sites instead would not give the trace-invariance argument.

For $|\Delta|<1$, write $\Delta=\cos\theta$ with $0<\theta<\pi$. The analogous coefficients have sines in place of hyperbolic sines. A denominator may vanish or a reflection may cease to be real orthogonal. Even on any sequence where all gates are real orthogonal, the mean of $\sin^2((m+1/2)\theta)$ over the $d$ successive indices tends to $1/2$ by a geometric sum, and the denominator squared is at most one. There is no decay in (12), including at roots of unity. At $\Delta=1$ the limiting linear coefficients also fail (12). Our argument gives no vanishing theorem in those regimes.

## 6. A conserved product and the lower bound for the signed second moment

For the lower bounds we work on periodic rings of length $n$ using periodic indices. The ring is an approximation **at finite times** with explicit error. Define
$$
 e_x=i[h_{x-1,x},h_{x,x+1}],\qquad E=\sum_x e_x,\quad Q=\sum_x q_x,
 \quad J=\sum_x j_x.
$$
Here $E$ is the total energy current. With $j_{a,b}=S^x_a S^y_b-S^y_a S^x_b$, direct expansion gives
$$
 e_x=\Delta(q_{x-1}j_x+j_{x-1}q_{x+1})-q_x j_{x-1,x+1}.             \tag{20}
$$
Both $Q$ and $E$ commute with the periodic Hamiltonian, and with one another. To verify the energy-current assertion, use the local identity
$$
 \begin{aligned}
 [h_{12}+h_{23},[h_{12},h_{23}]]&=V_{23}-V_{12},\\
 V_{12}&=\tfrac{1+\Delta^2}{4}(S^x_1S^x_2+S^y_1S^y_2)
                         +\tfrac\Delta2 q_1 q_2 .
 \end{aligned}                                                     \tag{21}
$$
For example, set $(g_1,g_2,g_3)=(1,1,\Delta)$ and expand the inner commutator as $i\sum_{abc}g_ag_b\epsilon_{abc}S_1^a S_2^c S_3^b$. Commuting with $h_{12}$ gives a coefficient $g_b\sum_{a\ne b}g_a^2/4$ on $S_2^bS_3^b$ and $-g_1g_2g_3/2$ on $S_1^bS_3^b$, using $\{S^a,S^b\}=\delta_{ab}/2$. Commuting with $h_{23}$ gives the negative reflection, proving (21). The sum telescopes. The four-site contributions cancel by Jacobi since the two outer bonds commute. Finally $[Q,h]=0$ implies $[Q,E]=0$.

Use $\omega_n$ for the ring trace. For $n\ge 8$ and any interval $\Lambda$ containing $-1,0,1,2$ we have
$$
 \omega_n\left(Ej_0\sum_{i\in\Lambda}q_i\right)=\frac{\Delta}{16},
 \qquad \omega_n(J Q E)=n\frac{\Delta}{16}.                          \tag{22}
$$
Indeed the two transverse sites in (20) must coincide with $0,1$, and the third must match $q_i$. Each surviving term gives $\Delta(1/4)(1/8)$. Also, for $p\ge2$ and a set $D$ of centers,
$$
 \left\|\sum_{x\in D}e_x\right\|_p+\left\|\sum_{x\in D}q_x\right\|_p
                     \le C\sqrt{p|D|}.                             \tag{23}
$$
Partition the triples into at most five classes with disjoint support in each, by greedy coloring. Within each class these are independent, centered, bounded variables under the trace. For each variable bounded by $K$ convexity bounds its exponential moment by $\cosh(Kz)\le e^{K^2z^2/2}$ for real $z$. Multiply the bounds and integrate the resulting Gaussian tail to get (23), summing norms over classes. In particular $\|Q E\|_2\le C n$ by Hölder.

Take $n=\lceil D_0 t\rceil$ with a sufficiently large fixed $D_0$. Write $I_x^{(n)}(t)$ for the ring integral. Then
$$
 \left|W(t)-\frac1n\left\|\sum_x I_x^{(n)}(t)\right\|_2^2\right|
                    \le C e^{-c t}.                              \tag{24}
$$
To check this, use (5) and its finite ring integral formula with the current correlation summed over one period. For $0\le u\le t$, truncate each evolved current to radius $\lfloor n/8\rfloor$ about its bond. The ring and line expressions then agree for separations of magnitude at most $n/2$ represented once, because the open evolutions match and the trace factors; the truncated terms already vanish beyond radius $n/8+2$. Errors on these separations cost at most $C n e^{vt-n/8}$ by (4). The remaining line tail is bounded by summing (4) with radius $\lfloor|x|/2\rfloor$. Polynomial factors, including the two time integrations, are absorbed in (24) by the choice of $D_0$.

By (22) and conservation, $\omega_n((\sum_x I_x^{(n)}(t))Q E)=tn\Delta/16$. Cauchy–Schwarz and (23) thus bound the norm in (24) below by $ct$. Since $n\asymp t$, this proves the lower bound in (1).

## 7. Lower bounds for transfer at one cut

The following use of time subdivisions is motivated by the Hubbard-chain window argument in the references. Here the test observable is the product of an interval magnetization and the conserved energy current. The key point is that a refinement on time scale $u$ needs only order $u$ energy-current densities, not order $t$.

Keep the same ring, increasing $D_0$ if needed. For this section denote the ring evolution by $\beta_u$, and put $Y=\sum_{i=-r}^r q_i$ with integer $t^{1/4}\le r\le t^{3/4}$. By invariance of $E$ and (22),
$$
 t\Delta/16=\int_0^t\omega_n\big(E(\beta_v j_0)(\beta_v Y)\big)\,dv .\tag{25}
$$
On dyadic partitions freeze the last factor at each left endpoint and integrate the current exactly. The sums converge by finite-dimensional continuity. The coarsest term is $\omega_n(E I_0^{(n)}(t)Y)$, of magnitude at most
$$
                 C\sqrt{tr}\left(\sqrt{A(t)}+e^{-ct}\right)        \tag{26}
$$
by (23), Hölder, and (4) applied to the current integral on the ring and line. Bisecting every interval of length $2u$ adds $t/(2u)$ copies of
$$
 F(u)=\omega_n\!\left(E(\beta_u I_0^{(n)}(u))
               (I_{-r-1}^{(n)}(u)-I_r^{(n)}(u))\right),
 \qquad u=t/2^k,\ k\ge1 .                                         \tag{27}
$$
Indeed shift the start of each interval to zero by stationarity and use (3) for $\beta_u Y-Y$.

For $u<\delta r$ with fixed small $\delta>0$, truncate each integral in (27) to open dynamics of radius $\lfloor r/8\rfloor$ about its own bond. The late integral is integrated over $[u,2u]$ in that open system. Each truncated integral is centered and, in each product, the two supports are separated by more than a triple length. Every $e_x$ therefore misses at least one of the two and the trace vanishes. Since the operator norm errors are at most $C u e^{-cr}$ by (4),
$$
                |F(u)|\le C n u^2 e^{-cr}\quad (u<\delta r).         \tag{28}
$$

For $u\ge\delta r$, truncate in the same manner to radius $\lceil D_1u\rceil$ with $D_1$ large compared with $v$, and $D_0$ chosen still larger. The error in $F$ is at most $C n u^2 e^{-cu}$. Each truncated factor $X$ satisfies
$$
 \|X\|_\infty\le Cu,\qquad \|X\|_2\le\sqrt{A(u)}+Ce^{-cu} .
$$
For the second inequality compare to the line by (4); a time shift within the open interval preserves the norm. Only triples meeting the union of the two supports can contribute to the truncated pairing, so $E$ can now be replaced by a sum $E_D$ on at most $C u$ centers. Set $p=4+4\log(2+u)$, $p'=2p/(p-2)$. For either product of truncated factors $X_1,X_2$, Hölder, (23), and interpolation give
$$
 \begin{aligned}
 |\omega_n(E_D X_1 X_2)|
 &\le C\sqrt{up}\,\|X_1\|_2\|X_2\|_2^{1-2/p}\|X_2\|_\infty^{2/p}\\
 &\le C\sqrt{u\log(2+u)}\,(1+A(u)).
 \end{aligned}                                                     \tag{29}
$$
Here $1/p+1/2+1/p'=1$, and $(Cu)^{2/p}$ is bounded. No independence of a current integral and the energy current is needed.

Divide the expansion of (25) by $t$. Equations (26)–(29) give, for large $t$,
$$
 1\le C\sqrt{rA(t)/t}
    +C\sum_{k\ge1:\,u=t/2^k\ge\delta r} A(u)\sqrt{\frac{\log(2+u)}u} .\tag{30}
$$
Indeed the errors from (28) sum to at most $Cnr e^{-cr}$ after division by $t$, those from the longer times are exponentially small in $r$ up to polynomial factors in $t$, and the sum from the $1$ in (29) is $O(\sqrt{\log(2+r)/r})$. They may be absorbed uniformly for the stated range of $r$.

Put $A_*(t)=\sup_{0\le u\le t}A(u)$. The sum in (30) is at most $C A_*(t)\sqrt{\log(2+t)/r}$. Take $r$ the nearest integer to $t^{2/3}\log^{1/3}(2+t)$. One of the two terms on the right must be bounded below by $1/2$, hence $A_*(t)\ge c(t/\log(2+t))^{1/3}$. For any $u,v\in[0,t]$, splitting the current integral at either endpoint and using stationarity gives $A(u)\le2A(v)+2A(|u-v|)$. Averaging in $v$ shows that $A_*(t)$ is at most six times the time average. This proves the middle assertion in (2).

Finally, if $A(u)=o(\sqrt u/\log^{3/2}(2+u))$, take $r$ the nearest integer to $t^{1/3}$. The first term of (30) tends to zero, and there are $O(\log t)$ terms in the sum, each uniformly $o(1/\log t)$ since $u\ge\delta r$. This contradicts (30) and proves the last assertion in (2).

## 8. Scope and references

The bounds neither prove nor refute the two-sided $\sqrt t$ law for all large times. In particular they do not determine the coefficient involving the Gopalakrishnan–Vasseur diffusion constant. No step uses generalized hydrodynamics, assumptions on form factors, or an ansatz for the energy eigenstates.

- Physics Commons, PC-90766, issue #5813, *Spin diffusion in the easy-axis XXZ chain: prove the variance law of spin transfer with the Gopalakrishnan–Vasseur diffusion constant*. Definitions, milestones and conventions.
- E. Ilievski, M. Medenjak, T. Prosen and L. Zadnik, *Quasilocal charges in integrable lattice systems*, arXiv:1603.00440v2, Section 2.2.1. Background on the higher-spin trigonometric Lax matrix. Our conventions and all matrix identities needed here are specified in (6)–(8).
- B. Doyon, *Hydrodynamic projections and the emergence of linearised Euler equations in one-dimensional isolated systems*, arXiv:2011.00611v2, Theorem 3.2.I. Background on the Cesàro Drude weight. Here the limit follows directly from (18).
- fykuang02, *Spin and eta transport in the half-filled Hubbard chain*, PC-3087, version 1, sections on the upper bound and on a single-cut window bound. The finite-time spatial norm viewpoint and dyadic treatment of an interval-charge increment are antecedents for Sections 2 and 7. The moving boundary construction here uses the particular XXZ gate and the product trace.
