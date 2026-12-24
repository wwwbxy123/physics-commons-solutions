# Fisher's magnetization exponent of the random transverse-field Ising chain: a proof of β = (3 − √5)/2

## 0. Setting and result

The model, the laws $\mu,\nu$ and $\lambda_c=\exp(\mathbb E\ln J_0-\mathbb E\ln h_0)$ are those of the problem. Throughout $\frac12\lambda_c\le\lambda<\lambda_c$, and **we write $h_i$ for the transverse field $\lambda h_i$ of the site $i$.** So all $J_i,h_i$ lie in a fixed interval $[\kappa^{-1},\kappa]$. Put

$$\varepsilon:=\ln(\lambda_c/\lambda)>0,\qquad\beta:=\frac{3-\sqrt5}2,\qquad\beta^2-3\beta+1=0,\quad0<\beta<\tfrac12 .$$

> **Theorem.** $\displaystyle\lim_{\lambda\uparrow\lambda_c}\frac{\ln m_-(\lambda)}{\ln(\lambda_c-\lambda)}=\lim_{\lambda\uparrow\lambda_c}\frac{\ln m_+(\lambda)}{\ln(\lambda_c-\lambda)}=\frac{3-\sqrt5}2 .$

Since $\varepsilon\sim(\lambda_c-\lambda)/\lambda_c$, this says $m_\pm(\lambda)=\varepsilon^{\beta+o(1)}$. The theorem contains Milestones 1–4 of the problem: for every $\eta>0$, $\varepsilon^{\beta+\eta}\le m_\pm(\lambda)\le\varepsilon^{\beta-\eta}$ near $\lambda_c$, and $m(\lambda_c)=\lim_{\lambda\uparrow\lambda_c}m(\lambda)=0$ by the left-continuity explained in the problem.

**Idea.** The magnetization is a determinant $\det(1-A^{\mathsf T}A)^{1/2}$ built from the polar factor of a bidiagonal matrix. The entries of $A$ are integrals over transition probabilities of a one-dimensional random walk in a random potential $V$, whose increments are $\ln(J_{i-1}/h_i)$. This gives upper and lower bounds on the magnetization in terms of the landscape $V$, with errors that are polynomial in the length and exponentially small in the height differences: the magnetization at $0$ is of order one if $0$ never leaves an ascending stretch of $V$ when the small fluctuations of $V$ are removed scale by scale, and it is very small otherwise. For Brownian motion the height of the ascending stretch around $0$ is an explicit Markov jump process, and the probability that $0$ stays in it is governed by the martingale $(1-\Gamma\partial_H)^2H^\beta$, which vanishes at $H=\Gamma$ exactly when $\beta^2-3\beta+1=0$.

**Conventions.** $C,c>0$ depend only on $\mu,\nu$ (in Sections 5 and 7 also on the parameters $\eta,q$ fixed there) and change from line to line. $\|\cdot\|_2$ is the Hilbert–Schmidt norm. The *potential* is

$$V_0=0,\qquad V_i-V_{i-1}=\ln(J_{i-1}/h_i). \tag{0.1}$$

It is a two-sided random walk with independent, identically distributed increments of mean $\varepsilon$; the centred increments are bounded and their law does not depend on $\lambda$; their variance is $\sigma^2=\operatorname{Var}\ln J_0+\operatorname{Var}\ln h_0>0$. $K$ denotes a bound for $|V_i-V_{i-1}|$.

## 1. An exact formula

**1.1 Matrices.** Consider sites $-L-1,\dots,L+1$, and put $h_{-L-1}=h_{L+1}=0$ (the two boundary spins). Let $M$ be the matrix with $M_{ii}=h_i$, $M_{i+1,i}=-J_i$ and all other entries $0$. $M$ has rank $2L+2$; $\ker M=\mathbb Re_{L+1}$, $\ker M^{\mathsf T}=\mathbb Re_{-L-1}$. Let $U$ be the polar partial isometry, $M=(MM^{\mathsf T})^{1/2}U$. For a bidiagonal $M$ of this form, the ground state correlations of $-\sum J_i\sigma^x_i\sigma^x_{i+1}-\sum h_i\sigma_i^z$ are minors of $U$ (Lieb, Schultz and Mattis; see [2, Section 8], and the remark on self-dual laws in the problem): $\langle\sigma^x_k\sigma^x_l\rangle=|\det U_{[k+1,l],[k,l-1]}|$ (rows, columns), $k<l$.

**Lemma 1.1.** For every realisation the magnetization $m_L(0):=\langle\psi^+_{L,\lambda},\sigma^x_0\psi^+_{L,\lambda}\rangle$ satisfies

$$m_L(0)^2=\det(1-A^{\mathsf T}A),\qquad A:=(U_{rc})_{-L\le r\le0\le c\le L}. \tag{1.1}$$

*Proof.* In the chain with $h_{\pm(L+1)}=0$ the spins $\sigma^x_{\pm(L+1)}$ are conserved. The sector $(+,+)$ is the chain with $+$ boundary spins; $(-,-)$ is its image under the global flip. $M$ has exactly one zero singular value, so the ground state is exactly twofold degenerate; since by the Griffiths inequalities the partition function with boundary spins $(+,-)$ is at most that with $(+,+)$, the ground space is spanned by the ground states of the sectors $(+,+)$ and $(-,-)$. In each of them $\langle\sigma^x_0\sigma^x_{L+1}\rangle=m_L(0)$. So $m_L(0)=|\det U_{[1,L+1],[0,L]}|$; the zero mode only enters through the entry $(-L-1,L+1)$ and does not matter. The vectors $Ue_c$, $c\in[0,L]$, are orthonormal, $U$ vanishes on the row $-L-1$ and the minor is square, so its square is $\det\bigl(\sum_{r\ge1}U_{rc}U_{rc'}\bigr)=\det(1-A^{\mathsf T}A)$. $\square$

(Example $L=0$: $U_{1,0}=-(J_{-1}+J_0)/\sqrt{(J_{-1}+J_0)^2+h_0^2}$, which is the magnetization of one spin.)

**1.2 Random walk.** Let $X$ be the continuous-time Markov chain on $\{-L-1,\dots,L+1\}$ with the jump rates $J_c^2$ from $c$ to $c+1$ and $h_c^2$ from $c$ to $c-1$. It is reflected at $-L-1$ and absorbed at $L+1$, and reversible with respect to $\pi_c=e^{2V_c}$ on $c\le L$, since $J_c^2e^{2V_c}=h_{c+1}^2e^{2V_{c+1}}$. For $s>0$ let $\tau$ be an exponential time with rate $s^2$, independent of $X$, and $\mathbf B_s:=M(M^{\mathsf T}M+s^2)^{-1}$.

**Lemma 1.2.** For $-L\le r\le c\le L$: $\quad\mathbf B_s(r,c)=h_r^{-1}e^{V_c-V_r}\,\mathbb P_c(X_\tau<r).$ Moreover

$$U_{rc}=\frac2\pi\int_0^\infty\mathbf B_s(r,c)\,ds=\frac2\pi\int_{-\infty}^\infty\bigl(s\mathbf B_s(r,c)\bigr)_{s=e^{-\Gamma}}d\Gamma,\qquad\|s\mathbf B_s\|\le\tfrac12 . \tag{1.2}$$

*Proof.* On the columns $c\le L$ the matrix $M^{\mathsf T}M$ has the entries $h_c^2+J_c^2$ and $-J_ch_{c+1}$. By (0.1) $-e^{-V_c}(M^{\mathsf T}M)_{cc'}e^{V_{c'}}$ is the generator of $X$ (killed at $L+1$). Hence $(M^{\mathsf T}M+s^2)^{-1}(i,c)=s^{-2}e^{V_c-V_i}\mathbb P_c(X_\tau=i)$ and

$$\mathbf B_s(r,c)=h_r(\cdot)(r,c)-J_{r-1}(\cdot)(r-1,c)=\frac{e^{V_c-V_r}}{h_rs^2}\bigl[h_r^2\,\mathbb P_c(X_\tau=r)-J_{r-1}^2\,\mathbb P_c(X_\tau=r-1)\bigr].$$

The bracket is $\mathbb E_c[(\mathcal Lf)(X_\tau)]$ for $f=1_{\{\cdot<r\}}$ and the generator $\mathcal L$, that is $s^2(\mathbb E_cf(X_\tau)-f(c))=s^2\,\mathbb P_c(X_\tau<r)$. The second statement follows from $\frac2\pi\int_0^\infty\frac{\sigma\,ds}{\sigma^2+s^2}=1$ and $\frac{s\sigma}{\sigma^2+s^2}\le\frac12$ for the singular values $\sigma$. $\square$

**1.3 Reflection.** Let $\hat h_i=h_{-i}$, $\hat J_i=J_{-i-1}$. The matrix $\hat M$ of this chain is $M^{\mathsf T}$ with the order of the sites reversed. So $\mathbf B_s(r,c)=\hat{\mathbf B}_s(-c,-r)$, and by (0.1) $\hat V_i=-V_{-i}+\ln(h_0/h_{-i})$. Up to a bounded error the reflection changes $V_i$ into $-V_{-i}$.

**1.4 Hitting estimates.** $T_i$ is the hitting time of $i$. The network of $X$ has the resistances $1/(J_j^2e^{2V_j})$ on the edges $(j,j+1)$. Hence for $u<c<v$

$$\mathbb P_c(T_u<T_v)\le C\sum_{j=c}^{v-1}e^{-2V_j}\Big/\max_{u\le j<v}e^{-2V_j}, \tag{1.3}$$

and for $u<v$, since the time spent at $v$ before $\tau$ has mean at most $s^{-2}$ and the rate of excursions from $v$ that reach $u$ is $1/(\pi_vR_{\rm eff}(u,v))$,

$$\mathbb P_v(T_u<\tau)\le Cs^{-2}\exp\bigl(-2(V_v-\min_{u\le j<v}V_j)\bigr). \tag{1.4}$$

By reversibility $\mathbb P_c(X_\tau=i)=e^{2(V_i-V_c)}\,\mathbb P_i(X_\tau=c)$, also for the walk killed on a set. By the lack of memory of $\tau$, for $r\le u\le c$, $\mathbb P_c(X_\tau<r)=\mathbb P_c(T_u<\tau)\,\mathbb P_u(X_\tau<r)$, that is

$$s\mathbf B_s(r,c)=e^{V_c-V_u}\,\mathbb P_c(T_u<\tau)\cdot s\mathbf B_s(r,u)\qquad(r\le u\le c). \tag{1.5}$$

Finally, with $\mathbf G=(M^{\mathsf T}M+s^2)^{-1}$, $e^{V_c-V_v}\,\mathbb P_c(T_v<\tau)=\mathbf G(v,c)/\mathbf G(v,v)$, and because $\|\mathbf Ge_v\|^2\le s^{-2}\mathbf G(v,v)$ and $\mathbf G(v,v)\ge1/(C+s^2)$,

$$\sum_c\bigl(e^{V_c-V_v}\,\mathbb P_c(T_v<\tau)\bigr)^2\le s^{-2}(C+s^2). \tag{1.6}$$

## 2. Correlation inequalities

The ground state of the chain is a limit of classical ferromagnetic Ising models (Trotter formula). So the Griffiths inequalities (GKS) and the GHS inequality hold: $\langle\sigma_x\rangle$ is nondecreasing in the $J_i$ and in longitudinal fields $\ge0$, nonincreasing in the $h_i$, and concave in the longitudinal fields with $\partial^2\langle\sigma_x\rangle/\partial H_1\partial H_2\le0$.

**Lemma 2.1.** Let $-L-1\le a'<x<b''\le L+1$. Then $m_L(x)\le m^{\rm l}(x)+m^{\rm r}(x)$, where $m^{\rm l}$ is the magnetization in the chain on $a',\dots,b''-1$ whose spin $a'$ is fixed to $+$ and whose right end is free, and $m^{\rm r}$ that in the chain on $a'+1,\dots,b''$ whose spin $b''$ is fixed to $+$ and whose left end is free.

*Proof.* Fixing the spins at $a',b''$ to $+$ increases $\langle\sigma_x\rangle$ and decouples the rest. The two fixed spins act as longitudinal fields $J_{a'}$ and $J_{b''-1}$ on their neighbours. By the GHS inequality $\langle\sigma_x\rangle(H_1,H_2)\le\langle\sigma_x\rangle(H_1,0)+\langle\sigma_x\rangle(0,H_2)$. $\square$

**Lemma 2.2.** Let $M$ be the matrix of the chain on $a',\dots,e$ with $h_{a'}=0$ and free right end $e$. Then $\ker M=\mathbb R\,e^{V}$, $\ker M^{\mathsf T}=\mathbb Re_{a'}$. Let $\hat\varphi=e^V/\|e^V\|$ and $U$ the polar partial isometry. For every $x\in(a',e]$ and every $f\ne0$ supported in $[x,e]$

$$m^{\rm l}(x)\le\|f\|^{-1}\Bigl(|\langle\hat\varphi,f\rangle|+\Bigl(\sum_{r=x+1}^e(Uf)_r^2\Bigr)^{1/2}\Bigr),\qquad\text{and}\quad m^{\rm l}(e)=\hat\varphi_e=\Bigl(\sum_{i=a'}^ee^{2(V_i-V_e)}\Bigr)^{-1/2}.$$

*Proof.* By (0.1) $h_ie^{V_i}=J_{i-1}e^{V_{i-1}}$; this gives the kernel. $m^{\rm l}(x)=\langle\sigma_{a'}\sigma_x\rangle=|\det U_{[a'+1,x],[a',x-1]}|$. The matrix $\tilde U=U+e_{a'}\hat\varphi^{\mathsf T}$ is orthogonal and has the same rows except for the row $a'$. By Jacobi's identity for complementary minors the determinant equals $|\det\tilde U_{\{a'\}\cup[x+1,e],[x,e]}|$, and the modulus of the determinant of a contraction is at most $\|\tilde U_{\cdot,\cdot}f\|/\|f\|$. For $x=e$ the matrix is $1\times1$. $\square$

## 3. The upper bound in terms of the landscape

**Proposition 3.1.** Let $a'<a\le x\le b<b''$ be sites in $[-L,L]$, $n=b''-a'$, $\mathsf H:=V_b-V_a$ and $g\ge1$ with

1. $V_i\le V_b+g$ for $a\le i<b''$ and $V_i\ge V_a-g$ for $a'<i\le b$;
2. $V_r-V_j\le\mathsf H+g$ for $x<j\le r<b''$ and for $a'<j\le r<x$;
3. $V_{a'}\ge V_b+10g$ and $V_{b''}\le V_a-10g$.

Then $m_L(x)\le Cn\,e^{-g}$.

*Proof.* By Lemma 2.1 and the reflection 1.3, which exchanges the two parts of the hypotheses up to bounded errors (these change only $C$), it is enough to bound $m^{\rm l}(x)$. Let $e=b''-1$. By GKS we may increase couplings: we replace $V$ by $\tilde V=V+\mathsf s$ with a nondecreasing function $\mathsf s$, by means of $\tilde J_{i-1}=J_{i-1}e^{\mathsf s(i)-\mathsf s(i-1)}$. Take

$$\mathsf s(i)=0\ (i<x),\qquad\mathsf s(x)=4g,\qquad\mathsf s(i)=8g+\max_{x<j\le i}(V_a-V_j)_+\ (i>x).$$

Then $\tilde V_i\ge V_a+8g\ge\tilde V_a+4g$ for $i>x$, and by 1 and 2 $\tilde V_i\le V_b+9g$ for $a\le i\le e$. Let $\bar V=\max_{[a,e]}\tilde V$. As $x\le b\le e$, $\bar V\ge V_b+4g$, the maximum is attained in $[x,e]$, and $V_i\le\bar V-3g$ for $a\le i<x$. Let

$$\varphi_i:=e^{\tilde V_i-\bar V}\ (a\le i\le e),\quad\varphi_i:=0\ (i<a),\qquad f:=\varphi1_{[x,e]},\qquad\|f\|\ge1,\quad\|\varphi-f\|\le\sqrt n\,e^{-3g}.$$

By 3 $|\langle\hat\varphi,f\rangle|\le e^{-V_{a'}}\sum_{i\ge x}e^{\tilde V_i}\varphi_i\le n\,e^{\bar V-V_{a'}}\le n\,e^{-g}$. Next, $h_i\varphi_i=\tilde J_{i-1}\varphi_{i-1}$ for $i>a$, so $\tilde M\varphi=\alpha e_a$ with $\alpha=h_ae^{\tilde V_a-\bar V}$. Let $N=\tilde M\tilde M^{\mathsf T}$ on the rows $a'+1,\dots,e$, where it is invertible. There $U\varphi=N^{-1/2}\tilde M\varphi=\alpha\frac2\pi\int_0^\infty(N+s^2)^{-1}e_a\,ds$.

Put $\psi_r=e^{-\tilde V_r}/h_r$; then $h_r\psi_r=\tilde J_r\psi_{r+1}=e^{-\tilde V_r}$. So $\psi^{-1}N\psi$ is minus the generator of a random walk that is killed at the two ends, and $(N+s^2)^{-1}(r,a)=(\psi_r/\psi_a)\,p_r\,(N+s^2)^{-1}(a,a)$ with a hitting probability $p_r\le1$. For $r>x$ we get $\psi_r/\psi_a\le Ce^{-4g}$, hence $0\le(N^{-1/2}e_a)_r\le Ce^{-4g}N^{-1/2}(a,a)\le Ce^{-4g}N^{-1}(a,a)^{1/2}$. Finally for $v=\psi u$, with $u_{e+1}:=0$,

$$\langle v,Nv\rangle=\|\tilde M^{\mathsf T}v\|^2\ge\sum_{i=a}^ee^{-2\tilde V_i}(u_i-u_{i+1})^2\ge u_a^2\Big/\sum_{i=a}^ee^{2\tilde V_i}\ge\frac{v_a^2}{\psi_a^2\,n\,e^{2\bar V}},$$

so $N^{-1}(a,a)\le n\psi_a^2e^{2\bar V}$ and $\alpha\,N^{-1}(a,a)^{1/2}\le\sqrt n$. Therefore $(\sum_{r>x}(U\varphi)_r^2)^{1/2}\le Cn\,e^{-4g}$. As $U$ is a contraction, Lemma 2.2 gives $m^{\rm l}(x)\le Cne^{-g}$. $\square$

## 4. Brownian motion: the height of the ascending stretch

Let $w$ be a two-sided Brownian motion with $w_0=0$ and variance $\sigma^2$ per unit time. For $\Gamma>0$ let

$$\rho_\Gamma:=\inf\{t>0:\max_{[0,t]}w-w_t\ge\Gamma\},\quad S_\Gamma:=\max_{[0,\rho_\Gamma]}w=w_{b_\Gamma},\qquad\lambda_\Gamma:=\inf\{t>0:w_{-t}-\min_{[-t,0]}w\ge\Gamma\},\quad-I_\Gamma:=\min_{[-\lambda_\Gamma,0]}w=w_{a_\Gamma},$$

with $a_\Gamma\le0\le b_\Gamma$, and $H_\Gamma:=S_\Gamma+I_\Gamma=w_{b_\Gamma}-w_{a_\Gamma}$.

**Lemma 4.1.** $S_\Gamma$ and $I_\Gamma$ are exponential variables with mean $\Gamma$. As a process in $\Gamma\ge\Gamma_0$, given the path on $[-\lambda_{\Gamma_0},\rho_{\Gamma_0}]$, $H$ is a pure jump Markov process: it jumps at the rate $2/\Gamma$ (per unit of $\Gamma$), and the jump at $\Gamma$ is an independent exponential variable with mean $\Gamma$.

*Proof.* The maximum of Brownian motion before its first drawdown of size $\Gamma$ is exponential with mean $\Gamma$. At $\rho_\Gamma$ the path is at the level $S_\Gamma-\Gamma$. Let $D$ be the depth below $S_\Gamma$ that it reaches before it returns to $S_\Gamma$. $\mathbb P(D\ge\Gamma')=\Gamma/\Gamma'$, so $D$ has the hazard rate $1/\Gamma'$. $S$ is constant on $[\Gamma,D]$; after the return to the level $S_\Gamma$ the path starts afresh, and $S$ increases at $D$ by the maximum before a drawdown of size $D$. The same holds for $I$, independently. $\square$

**Lemma 4.2.** Let $\varphi(\Gamma,H):=(1-\Gamma\partial_H)^2H^\beta=H^{\beta-2}(H-\Gamma)\bigl(H+(1-2\beta)\Gamma\bigr)$. Then $\varphi(\Gamma,\Gamma)=0$, $\varphi>0$ for $H>\Gamma$, $\varphi\le2H^\beta$, $\varphi\ge\frac12H^\beta$ for $H\ge2\Gamma$, and $\varphi(\Gamma,H_\Gamma)$ is a martingale in $\Gamma$ up to the first $\Gamma$ with $H_\Gamma=\Gamma$.

*Proof.* $(1-\Gamma\partial_H)^2H^\beta=H^\beta-2\beta\Gamma H^{\beta-1}+\beta(\beta-1)\Gamma^2H^{\beta-2}$, and $\beta(\beta-1)=2\beta-1$ because $\beta^2=3\beta-1$; this gives the product formula and the bounds. For $\mathsf e$ exponential with mean $\Gamma$ and smooth $F$ of polynomial growth, integration by parts gives $\mathbb E[((1-\Gamma\partial)F)(H+\mathsf e)]=F(H)$. So

$$\partial_\Gamma\varphi+\frac2\Gamma\bigl(\mathbb E\varphi(\Gamma,H+\mathsf e)-\varphi(\Gamma,H)\bigr)=-2\partial_H(1-\Gamma\partial_H)H^\beta+\frac2\Gamma\bigl[(1-\Gamma\partial_H)-(1-\Gamma\partial_H)^2\bigr]H^\beta=0. \qquad\square$$

We say that $H$ is *alive* on $[\Gamma_0,\Gamma_1]$ if $H_\Gamma>\Gamma$ for all $\Gamma$ in this interval.

**Lemma 4.3.** Let $H_{\Gamma_0}=H_0\ge\Gamma_0$.

(a) $\mathbb P(H\text{ alive on }[\Gamma_0,\Gamma_1])\le C\,\frac{H_0}{\Gamma_0}\bigl(\frac{\Gamma_0}{\Gamma_1}\bigr)^\beta$.

(b) There is $\kappa_2>0$, and for every $\eta>0$ there is $c_\eta>0$, such that for $2\Gamma_0\le H_0\le10\Gamma_0$, $\Gamma_1\ge\Gamma_0$: $\mathbb P(H\text{ alive on }[\Gamma_0,\Gamma_1],\ H_{\Gamma_1}\ge(1+\kappa_2)\Gamma_1)\ge c_\eta\bigl(\frac{\Gamma_0}{\Gamma_1}\bigr)^{\beta+\eta}$.

*Proof.* (a) Let $\Gamma_1\ge2\Gamma_0$ and let $\Gamma^*$ be the first jump after $\Gamma_1/2$. If $H$ is alive on $[\Gamma_0,\Gamma_1]$ and $\Gamma^*>\Gamma_1$, then $H_{\Gamma_1/2}=H_{\Gamma_1}\ge\Gamma_1$, so $\varphi(\Gamma_1/2,H_{\Gamma_1/2})\ge\frac12\Gamma_1^\beta$. If $\Gamma^*\le\Gamma_1$ and $H$ is alive up to $\Gamma^*$, then with conditional probability $e^{-1}$ the jump is at least $\Gamma^*$, and then $\varphi(\Gamma^*,H_{\Gamma^*})\ge\frac12\Gamma_1^\beta$. By optional stopping both events have probability at most $C\varphi(\Gamma_0,H_0)\Gamma_1^{-\beta}\le CH_0^\beta\Gamma_1^{-\beta}$.

(b) By the martingale property $\mathbb E[\varphi(\Gamma_1,H_{\Gamma_1});\text{alive}]=\varphi(\Gamma_0,H_0)\ge\frac12\Gamma_0^\beta$. The part with $H_{\Gamma_1}\le(1+\kappa_2)\Gamma_1$ is at most $3\kappa_2\Gamma_1^\beta\,\mathbb P(\text{alive})\le C\kappa_2\Gamma_0^\beta\le\frac14\Gamma_0^\beta$ by (a), if $\kappa_2$ is small. So for $q>1$ Hölder's inequality gives $\frac14\Gamma_0^\beta\le2\,\mathbb P(\dots)^{1-1/q}\,\mathbb E[H_{\Gamma_1}^{\beta q}]^{1/q}$. By Lemma 4.1 the jumps in $(2^{-j-1}\Gamma_1,2^{-j}\Gamma_1]$ have a sum whose moments are those of $2^{-j}\Gamma_1$ times a fixed variable, so $\mathbb E[H_{\Gamma_1}^{\beta q}]^{1/q}\le C_q(H_0+\Gamma_1)^\beta\le C_q\Gamma_1^\beta$. Take $q$ large. $\square$

**4.4 Phases.** A time $t$ is a $\Gamma$-minimum of $w$ if there are $u<t<v$ with $w_t=\min_{[u,v]}w$ and $w_u,w_v\ge w_t+\Gamma$; $\Gamma$-maxima are defined in the same way. Almost surely the $\Gamma$-extrema are discrete, unbounded on both sides and alternating (Neveu and Pitman [3]). $0$ is in the *ascending phase* at $\Gamma$ if the last $\Gamma$-extremum before $0$ is a minimum, otherwise in the *descending phase*. In the ascending phase the neighbouring extrema are $a_\Gamma,b_\Gamma$, $w_{a_\Gamma}\le w\le w_{b_\Gamma}$ on $[a_\Gamma,b_\Gamma]$, and $H_\Gamma\ge\Gamma$. In the descending phase the same holds for $-w$; its quantities are denoted by $\tilde\rho,\tilde\lambda,\tilde H$. Let $\sigma^\pm_\Gamma$ be the first times at which the range of the path to the right, respectively left, of $0$ reaches $\Gamma$. The path on $[-\sigma^-_\Gamma,\sigma^+_\Gamma]$ determines the phase: if both ends are high (low), the position of its minimum (maximum) relative to $0$ decides; if the left end is low and the right end is high, the phase is descending if and only if (maximum on the left) − (minimum on the right) $\ge\Gamma$; in the remaining case the phase is ascending if and only if (maximum on the right) − (minimum on the left) $\ge\Gamma$. Let $\mathcal G_\Gamma$ be generated by the phase and the path on $[-\lambda_\Gamma,\rho_\Gamma]$ in the ascending, $[-\tilde\lambda_\Gamma,\tilde\rho_\Gamma]$ in the descending phase. These intervals contain $[-\sigma^-_\Gamma,\sigma^+_\Gamma]$ and their ends are stopping times once the phase is known, so given $\mathcal G_\Gamma$ the path outside is a fresh Brownian motion on both sides. $\mathcal G_\Gamma$ increases with $\Gamma$: this is clear within a phase, and if a phase ends at $\Gamma_*<\Gamma'$, then the path on the interval explored by then has the range $\Gamma_*$, so that this interval is contained in $[-\sigma^-_{\Gamma'},\sigma^+_{\Gamma'}]$.

If $0$ is in the ascending phase at $\Gamma_0$, it stays in it as long as $H$ is alive. If the descending phase ends at $\Gamma$ (that is $\tilde H_\Gamma=\Gamma$), then the explored path ends on the right at the level of the maximum and on the left at the level of the minimum of the stretch; so afterwards $0$ is in the ascending phase with $H=\Gamma+\mathsf e_1+\mathsf e_2$, where $\mathsf e_1,\mathsf e_2$ are independent exponential variables with mean $\Gamma$.

## 5. The upper bound

Fix a small $\eta=1/N_0$, $5\le N_0\in\mathbb N$, and $q>1$. (Here and in Section 7 the lengths $n_0,L,\mathsf N,\mathsf N_1$ stand for their integer parts.) Let $\Lambda:=\ln(1/\varepsilon)$, $M_*:=\varepsilon^{-\eta}$, $\Gamma_k:=M_*^k$ for $1\le k\le\mathsf K:=N_0-2$, so that $\Gamma_{\mathsf K}=\varepsilon^{-1+2\eta}$. Let $n_0:=\varepsilon^{-2+\eta}$, $L=2n_0$ and $g:=C_1\Lambda$.

**5.1 Coupling.** By the theorem of Komlós, Major and Tusnády (see [4, Theorem 1.1]) there is a Brownian motion $w^0$ with variance $\sigma^2$ such that $w_t:=w^0_t+\varepsilon t$ satisfies $|V_i-w_t|\le\eta_0:=C\Lambda$ for all $|i|\le n_0$, $|t-i|\le1$, with probability at least $1-\varepsilon^{2}$. We choose $C_1$ so large that $g\ge8\eta_0+8K$. The law $\mathbb P_\varepsilon$ of $w$ on $[-n_0,n_0]$ has a density $\mathsf Z$ with respect to the law $\mathbb P_0$ of $w^0$, and $\mathbb E_0[\mathsf Z^q]\le\exp(q^2\varepsilon^2n_0/\sigma^2)\le2$ for small $\varepsilon$. So for all events $E$

$$\mathbb P_\varepsilon(E)\le2\,\mathbb P_0(E)^{1-1/q},\qquad\mathbb P_\varepsilon(E)\ge\bigl(\tfrac12\mathbb P_0(E)\bigr)^{q/(q-1)}, \tag{5.1}$$

the second because the same moment bound holds for $\mathsf Z^{-1}$ under $\mathbb P_\varepsilon$.

**5.2 Straddling.** Suppose that $0$ is in the ascending phase of $w$ and that $H$ dies at $\Gamma=H_\Gamma$; let $a=a_\Gamma$, $b=b_\Gamma$. Then $w_{\rho_\Gamma}=w_a$ and $w_{-\lambda_\Gamma}=w_b$. We call the death *clean* if after $\rho_\Gamma$ the path to the right hits $w_a-20g$ before $w_b-20g$, at a time $b''$, and if after $\lambda_\Gamma$ the path to the left hits $w_b+20g$ before $w_a+20g$, at a time $a'$. In this case, on $[0,b'']$ we have $w\le w_b$, and a rise $w_r-w_j$, $j\le r$, is at most $w_b-w_a$: for $j\le\rho_\Gamma$ because $w_j\ge w_a$, for $j>\rho_\Gamma$ because $w_j\ge w_a-20g$ and $w_r\le w_b-20g$. The same holds on $[a',0]$, with $w\ge w_a$ there. By 5.1 $V$ satisfies the hypotheses of Proposition 3.1 with $x=0$ at the integers next to $a',a,b,b''$, and $m_L(0)\le Cn_0e^{-g}\le\varepsilon$. A death at $\Gamma$ is not clean with conditional probability at most $40g/\Gamma$.

**5.3 Blocks.** Let $\mathcal N_k$ be the event that there is no clean death in the ascending phase at a $\Gamma\in(\Gamma_k,\Gamma_{k+1}-40g)$. It is $\mathcal G_{\Gamma_{k+1}}$-measurable, since the path has the range $\Gamma+20g<\Gamma_{k+1}$ on $[0,b'']$ and on $[a',0]$. We claim that under $\mathbb P_0$

$$\mathbb P_0(\mathcal N_k\mid\mathcal G_{\Gamma_k})\le C\Lambda\,\frac{\mathsf H_k}{\Gamma_k}\,M_*^{-\beta}+\frac{Cg}{\Gamma_k}, \tag{5.2}$$

where $\mathsf H_k\ge\Gamma_k$ is the height ($H$ or $\tilde H$) of the stretch around $0$ at $\Gamma_k$. In the ascending phase either $H$ is alive up to $\Gamma_{k+1}-40g$, or it dies and this death is not clean; use Lemma 4.3(a). In the descending phase either $\tilde H$ is alive up to $\Gamma_{k+1}-40g$, or the phase ends at some $\Gamma\in[2^j\Gamma_k,2^{j+1}\Gamma_k)$, which has probability at most $C\frac{\mathsf H_k}{\Gamma_k}2^{-j\beta}$, and from then on $H=\Gamma+\mathsf e_1+\mathsf e_2$ is alive up to $\Gamma_{k+1}-40g$ with probability at most $C(\Gamma/\Gamma_{k+1})^\beta$, or it dies and this death is not clean, which has in total probability at most $40g/\Gamma_k$. Summation of the first terms over the at most $C\Lambda$ values of $j$ gives (5.2).

By Lemma 4.1 $\mathbb P_0(\mathsf H_k>\Lambda^2\Gamma_k)\le Ce^{-\Lambda^2/2}$. As $g/\Gamma_k\le M_*^{-\beta}$ for $k\ge1$ and small $\varepsilon$, successive conditioning gives

$$\mathbb P_0\Bigl(\bigcap_{k=1}^{\mathsf K-1}\mathcal N_k\Bigr)\le\bigl(C\Lambda^3M_*^{-\beta}\bigr)^{\mathsf K-1}+Ce^{-\Lambda^2/2}\le\varepsilon^{\beta(1-4\eta)}$$

for small $\varepsilon$, because $\eta(\mathsf K-1)=1-3\eta$. The probability that the explored intervals leave $[-n_0,n_0]$ is at most $C\exp(-cn_0/\Gamma_{\mathsf K}^2)$. With (5.1) and 5.2, and since $m_L(0)$ is nonincreasing in $L$ by GKS,

$$m_+(\lambda)\le\mathbb E\,m_L(0)\le2\varepsilon^{\beta(1-4\eta)(1-1/q)}+C\varepsilon .$$

As $\eta$ and $1/q$ are arbitrarily small and $\beta<1$, $\liminf_{\lambda\uparrow\lambda_c}\ln m_+(\lambda)/\ln\varepsilon\ge\beta$.

## 6. The lower bound in terms of the landscape

**6.1 Protected scales.** Let $\Gamma>0$, $s=e^{-\Gamma}$ and $A_\Gamma:=(s\mathbf B_s(r,c))_{-L\le r\le0\le c\le L}$, so that $A=\frac2\pi\int_{-\infty}^\infty A_\Gamma\,d\Gamma$. For the walk $V$ on $[-L,L]$ let $\rho=\rho_\Gamma$ be the first $c\in[0,L]$ with $\max_{[0,c]}V-V_c\ge\Gamma$, and $b=b_\Gamma$ the place of the maximum of $V$ on $[0,\rho]$; if there is no such $c$, put $b:=\rho:=L+1$. Let $\ell=\ell_\Gamma$ be the first $r\le0$ to the left with $V_r-\min_{[r,0]}V\ge\Gamma$, or $-L-1$ if there is none, and $a=a_\Gamma$ the place of the minimum of $V$ on $[\ell,0]\cap[-L,0]$. By definition

$$V_i-V_r<\Gamma\ (\ell<i\le r\le0),\qquad V_c-V_j<\Gamma\ (0\le c\le j<\rho\text{ or }\le L). \tag{6.1}$$

Let $\mathsf w(i):=\varepsilon'(|i|-\mathsf N)_+$ with parameters $\varepsilon'\in(0,1)$ and $\mathsf N\ge1$. $\Gamma$ is *protected with margin $g$* if

* (P1) $V_c\ge V_a+g+\mathsf w(c)+\mathsf w(a)$ for $0\le c\le\min(b,L)$;
* (P2) if $b\le L$: $V_r\le V_b-g-\mathsf w(r)-\mathsf w(b)$ for $a\le r\le0$;
* (P3) if $b\le L$: $V_b-V_a\ge\Gamma+g+\mathsf w(a)+\mathsf w(b)$;
* (P4) $V_i-V_j\le\Gamma-g-\mathsf w(i)-\mathsf w(j)$ for $a\le i\le0\le j\le\min(b,L)$;
* (P5) $a-\ell\le\mathsf N_1(1+|a|)$, and $\rho-b\le\mathsf N_1(1+b)$ if $b\le L$.

**Proposition 6.1.** If $\Gamma$ is protected with margin $g\ge0$ and $\mathsf N_1\ge1$, then $\|A_\Gamma\|_2\le C\mathsf N_1\bigl(\mathsf N+1/\varepsilon'\bigr)^4e^{-g}$.

(With $\varepsilon'$ arbitrary and $\mathsf N,\mathsf N_1\ge n_\Gamma:=\rho-\ell+1$ the weights $\mathsf w$ vanish; so (P1)–(P4) with $\mathsf w=0$ imply $\|A_\Gamma\|_2\le Cn_\Gamma^5e^{-g}$; take $\varepsilon'=\frac12$.)

*Proof.* Let $\mathsf S:=\mathsf N+1/\varepsilon'$, so that $\sum_ie^{-\mathsf w(i)/2}\le C\mathsf S$ and $(1+|i|)e^{-\mathsf w(i)/2}\le C\mathsf S$. By Lemma 1.2 $s\mathbf B_s(r,c)\le Cs\,e^{V_c-V_r}\,\mathbb P_c(X_\tau<r)$. We write $H=V_b-V_a$.

*Block I: $a\le r\le0\le c\le\min(b,L)$.* If $X_\tau<r$, then $T_b<\tau$, or $T_a<T_b$, or $\tau<T_a\wedge T_b$.

(1) *$T_b<\tau$* (only for $b\le L$). The contribution is at most $Cs\,e^{V_b-V_r}\,\mathbb P_b(X_\tau<r)$. By (1.4) and (P3) $s\,e^{V_b-V_r}\,\mathbb P_b(T_a<\tau)\le Cs^{-1}e^{H-2H}=Ce^{-(H-\Gamma)}\le Ce^{-g-\mathsf w(a)-\mathsf w(b)}$. By reversibility and (1.4)

$$\mathbb P_b(a\le X_\tau<r)\le\min\Bigl\{\sum_{a\le i<r}e^{2(V_i-V_b)},\ Cs^{-2}e^{-2(V_b-V_r)}\Bigr\}\le Cs^{-1}e^{-(V_b-V_r)}\Bigl(\sum_{a\le i<r}e^{2(V_i-V_b)}\Bigr)^{1/2},$$

and by (P2) the contribution is at most $C\bigl(\sum_{i<r}e^{-2g-2\mathsf w(i)-2\mathsf w(b)}\bigr)^{1/2}\le C\mathsf S^{1/2}e^{-g-\mathsf w(r)/2-\mathsf w(b)}$.

(2) *$T_a<T_b$.* By (1.3), as $V\ge V_a$ on $[a,b]$, and by $s\,e^{V_c-V_j}\le1$ from (6.1), the contribution is at most $C\sum_{c\le j<b}s\,e^{V_c-V_r-2(V_j-V_a)}\le C\sum_{j\ge c}e^{-(V_j-V_a)}\le C\mathsf S\,e^{-g-\mathsf w(c)/2-\mathsf w(a)}$, by (P1).

(3) *$\tau<T_a\wedge T_b$, $X_\tau=i\in(a,r)$.* For the walk killed at $a$ and $b$, $\mathbb P_c(X_\tau=i)=s^2\,\mathbf g(c,i)$ with the Green function $\mathbf g$, and $\mathbf g(c,i)=\frac{\pi_i}{\pi_c}\mathbf g(i,c)\le\frac{\pi_i}{\pi_c}\mathbf g(c,c)\le\pi_iR_{\rm eff}(c,b)\le C\sum_{c\le j<b}e^{2V_i-2V_j}$. So the contribution is at most $C\sum_{i,j}e^{\mathsf Q}$ with

$$\mathsf Q=-3\Gamma+V_c-V_r+2V_i-2V_j=(V_i-V_j)+(V_i-V_r)+(V_c-V_j)-3\Gamma\le-g-\mathsf w(i)-\mathsf w(j)$$

by (P4) and (6.1). As $i<r$ and $j\ge c$, the sum is at most $C\mathsf S^2e^{-g-\mathsf w(r)/2-\mathsf w(c)/2}$.

Every one of these bounds, squared and summed over $r\in[a,0]$ and $c\in[0,b]$, is at most $C\mathsf S^6e^{-2g}$.

*Block II: $r<a$, $0\le c\le\min(b,L)$.* By (1.5) with $u=a$, $s\mathbf B_s(r,c)=e^{V_c-V_a}\,\mathbb P_c(T_a<\tau)\cdot s\mathbf B_s(r,a)$. First,

$$\sum_{r<a}\bigl(s\mathbf B_s(r,a)\bigr)^2\le C(a-\ell+1)s^2 . \tag{6.2}$$

Indeed for $\ell<r<a$ $V_r\ge V_a$ and $s\mathbf B_s(r,a)\le Cs$; for $r\le\ell$ by (1.5) $s\mathbf B_s(r,a)\le e^{V_a-V_\ell}\,s\mathbf B_s(r,\ell)\le s\cdot s\mathbf B_s(r,\ell)$, and $\sum_r(s\mathbf B_s(r,\ell))^2\le\frac14$ by (1.2). Second, $s\,e^{V_c-V_a}\,\mathbb P_c(T_a<\tau)\le s\,e^{V_c-V_a}\bigl(\mathbb P_c(T_a<T_b)+\mathbb P_b(T_a<\tau)\bigr)$ is at most $C\mathsf S\,e^{-g-\mathsf w(c)/2-\mathsf w(a)}+C1_{\{b\le L\}}e^{-g-\mathsf w(a)-\mathsf w(b)}$ as in (2) and (1). With (P5) the block has norm at most $C\mathsf N_1^{1/2}\mathsf S^{5/2}e^{-g}$.

*Block III: $a\le r\le0$, $c>b$* (only for $b\le L$). This is Block II of the reflected chain (1.3), with the sites $-\rho,-b,-a$ in place of $\ell,a,b$; the inequalities used are symmetric up to bounded errors, which only change $C$.

*Block IV: $r<a$, $c>b$* (only for $b\le L$). By (1.5) $s\mathbf B_s(r,c)=\mathsf z_c\cdot e^{H}\,\mathbb P_b(T_a<\tau)\cdot s\mathbf B_s(r,a)$, $\mathsf z_c=e^{V_c-V_b}\,\mathbb P_c(T_b<\tau)$. For $b<c<\rho$ $\mathsf z_c\le1$; for $c\ge\rho$ $\mathsf z_c\le e^{-\Gamma}e^{V_c-V_\rho}\,\mathbb P_c(T_\rho<\tau)$, and by (1.6) $\sum_{c\ge\rho}\mathsf z_c^2\le Cs^2s^{-2}$. So $\sum_{c>b}\mathsf z_c^2\le C(\rho-b+1)$. By (1.4) $e^H\,\mathbb P_b(T_a<\tau)\le Cs^{-2}e^{-H}$. With (6.2) the norm of the block is at most $C\mathsf N_1\sqrt{(1+|a|)(1+b)}\;e^{\Gamma-H}\le C\mathsf N_1\mathsf S\,e^{-g}$. $\square$

**6.2 The start.** Since $\ln J_0-\ln(\lambda_ch_0^{\rm orig})$ has mean $0$ and is not constant (here $h^{\rm orig}$ is the field of the problem), there are $\kappa_1\in(0,1)$ and numbers $J^*,h^*$ in the supports of the laws of $J_0$ and $\lambda_ch_0^{\rm orig}$ with $J^*/h^*\ge e^{4\kappa_1}$. For $R\ge2$ let $\mathcal B_R$ be the event that $J_i\ge J^*e^{-\kappa_1}$ for $-R\le i<R$ and $h_i\le h^*e^{\kappa_1}$ for $-R<i\le R$. It concerns only the increments of $V$ on $[-R,R]$; $\mathbb P(\mathcal B_R)\ge e^{-CR}$, and on $\mathcal B_R$ $V_i-V_{i-1}\ge2\kappa_1$ for $-R<i\le R$. For $\omega\in\mathcal B_R$ let $\omega'$ be the environment that agrees with $\omega$ in these $J_i$ and $h_i$ and has $J_i=J^*$, $h_i=h^*$ for all others; its potential $V'$ has all increments at least $2\kappa_1$, and $V'=V$ on $[-R,R]$.

**Proposition 6.2.** There are $R_0,\delta_0>0$ and $c_0>0$, depending only on $\mu,\nu$, with the following property. Let $L\ge R\ge R_0$, $\omega\in\mathcal B_R$, $\Gamma_R:=\kappa_1R/4$ and $\int_{\Gamma_R}^\infty\|A_\Gamma(\omega)\|_2\,d\Gamma\le\delta_0$. Then $m_L(0)\ge c_0/2$.

*Proof.* *(i) $\omega'$.* By GKS we may remove the coupling $J_0$; by Lemma 2.2 $m_L(0;\omega')\ge\bigl(\sum_{i\le0}e^{2V'_i}\bigr)^{-1/2}\ge(1-e^{-4\kappa_1})^{1/2}=:c_0$. By (1.1) $\|A(\omega')\|_2^2\le-\ln\det(1-A^{\mathsf T}A)\le2\ln(1/c_0)$. By (1.3) $\mathbb P_c(X_\tau<r)\le Ce^{-2(V'_c-V'_r)}$, so $s\mathbf B_s(r,c)\le Cs\,e^{-2\kappa_1(c-r)}$ and $\|A_\Gamma(\omega')\|_2\le Ce^{-\Gamma}$ for all $\Gamma$.

*(ii) Comparison for $\Gamma\le\Gamma_R$.* Let $T$ be the time at which $X$ leaves $(-R,R)$, $T=0$ if it starts outside. Before $T$ the walks of $\omega$ and $\omega'$ agree, and $V=V'$ on $[-R,R]$. So $|A_\Gamma(\omega)-A_\Gamma(\omega')|$ is entrywise at most the sum over the two environments of $\mathsf D_s(r,c):=Cs\,e^{V_c-V_r}\,\mathbb P_c(T<\tau,X_\tau<r)$. We split according to whether $R$ or $-R$ is hit first.

If the walk starts at $c\ge R$ or hits $R$ first, the contribution is at most $\mathsf z_c\cdot s\mathbf B_s(r,R)$ with $\mathsf z_c=e^{V_c-V_R}$ for $c<R$ and $\mathsf z_c=e^{V_c-V_R}\,\mathbb P_c(T_R<\tau)$ for $c\ge R$. $\sum_c\mathsf z_c^2\le C(1+s^{-2})$ by (1.6), and by (1.5), (1.4) and (1.2) $\bigl(\sum_{r\le0}(s\mathbf B_s(r,R))^2\bigr)^{1/2}\le\frac12e^{V_R-V_0}\,\mathbb P_R(T_0<\tau)\le Cs^{-2}e^{-(V_R-V_0)}\le Cs^{-2}e^{-2\kappa_1R}$. The integral of $C(1+s^{-1})s^{-2}e^{-2\kappa_1R}$ over $s\ge e^{-\Gamma_R}$ with respect to $d\Gamma=ds/s$ is at most $Ce^{3\Gamma_R-2\kappa_1R}\le Ce^{-\kappa_1R}$.

If $c<R$ and $-R$ is hit first, let $\mathsf p=\mathbb P_c(T_{-R}<T_R\wedge\tau)$ and $\mathsf x=V_c-V_{-R}\ge2\kappa_1(R+c)$. By (1.3) $\mathsf p\le Ce^{-2\mathsf x}$, and $\mathsf p\le Cs^{-4}$ because at least two jumps occur before $\tau$. For $-R<r\le0$ the contribution is at most $Cs\,e^{\mathsf x}\mathsf p$, whose integral with respect to $ds/s$ is at most $C\int_0^\infty\min(e^{-\mathsf x},e^{\mathsf x}s^{-4})ds\le Ce^{-\mathsf x/2}$. For $r\le-R$ it is $e^{\mathsf x}\,\mathsf p\cdot s\mathbf B_s(r,-R)$; the last factor has norm at most $\frac12$ in $r$, and $\int_{e^{-\Gamma_R}}^\infty e^{\mathsf x}\mathsf p\,\frac{ds}s\le C(\Gamma_R+\mathsf x)e^{-\mathsf x}$. Summing over $c$ and $r$ we get in total

$$\int_{-\infty}^{\Gamma_R}\|A_\Gamma(\omega)-A_\Gamma(\omega')\|_2\,d\Gamma\le CR^2e^{-\kappa_1R}.$$

*(iii)* So $\|A(\omega)-A(\omega')\|_2\le\delta:=\delta_0+Ce^{-\Gamma_R}+CR^2e^{-\kappa_1R}$. For symmetric $0\le\mathsf K,\mathsf K'\le1$ we have $|\det(1-\mathsf K)-\det(1-\mathsf K')|\le\|\mathsf K-\mathsf K'\|_1$, because the derivative of $\det(1-\cdot)$ along the segment is the trace against the adjugate of $1-\mathsf K_t$, whose norm is at most $1$. Hence $|m_L(0;\omega)^2-m_L(0;\omega')^2|\le\delta\,(2\|A(\omega')\|_2+\delta)\le\frac34c_0^2$ if $\delta_0$ is small and $R_0$ large. $\square$

## 7. The lower bound

Fix $\eta\in(0,\frac1{10})$ and $q>1$, and let $\Lambda=\ln(1/\varepsilon)$. We construct an event $\mathcal E$ with $\mathbb P(\mathcal E)\ge\varepsilon^{\beta+C\eta+C/q}$ on which the hypothesis of Proposition 6.2 holds with $R:=\lceil\eta\Lambda\rceil$ for all large $L$. ($\varepsilon$ is small, so $R\ge R_0$.) $V$ is a random walk to the right and, independently, to the left of $0$; the construction on the left is the mirror image ($V_i\mapsto-V_{-i}$) of that on the right, up to bounded errors.

**7.1 First scales.** On $\mathcal B_R$, which has probability at least $\varepsilon^{C\eta}$, $V$ is increasing on $[-R,R]$, $8\Gamma_R=2\kappa_1R\le V_R\le KR$ and $-KR\le V_{-R}\le-8\Gamma_R$. Let $u_j=2^jKR$ and $\theta_j=\min\{c\ge R:V_c\ge u_j\}$ for $0\le j\le\mathsf J$, where $\mathsf J$ is chosen such that $u_{\mathsf J}\in[\varepsilon^{-\eta},2\varepsilon^{-\eta}]$. Let $\mathcal D_*$ be the event that $V$ after $R$ reaches $u_0$ in a time at most $C_4R^2$ without going below $\frac34V_R$, and $\mathcal D_j$ the event that $V$ after $\theta_j$ reaches first $\frac32u_j$, then $\frac54u_j$, then $u_{j+1}=2u_j$, without going below $\frac34u_j$, and in a time at most $C_4u_j^2$. By the invariance principle the conditional probability of $\mathcal D_*$ given $V$ up to $R$, and that of $\mathcal D_j$ given $V$ up to $\theta_j$, is at least $c$ if $\varepsilon$ is small, uniformly in $j<\mathsf J$ (the drift $\varepsilon\cdot C_4u_j^2$ is $o(u_j)$). The same is required on the left. The event $\mathcal E_1$ that all this happens has probability at least $\varepsilon^{C\eta}c^{2\mathsf J+2}\ge\varepsilon^{C\eta}$.

On $\mathcal E_1$ we have $V\ge0$ on $[0,\theta_{\mathsf J}]$ and $V\le0$ on the mirror image of this interval. Let $\Gamma_R\le\Gamma\le u_{\mathsf J}$. If $\rho_\Gamma\le\theta_{\mathsf J}$, then $V_{b_\Gamma}\ge\frac45\Gamma-C$: between $R$ and $\theta_0$ a drawdown from a maximum $\mathsf m$ has size at most $\mathsf m-\frac34V_R$, and between $\theta_j$ and $\theta_{j+1}$ at most $\frac54u_j+K$, while $V_{b_\Gamma}\ge u_j$. If $\rho_\Gamma>\theta_{\mathsf J}$, then $V_{b_\Gamma}\ge u_{\mathsf J}\ge\Gamma$, and $V\ge u_{\mathsf J}-\Gamma\ge0$ between $\theta_{\mathsf J}$ and $\rho_\Gamma$. So $V\ge0$ on $[0,b_\Gamma]$, $V_{b_\Gamma}\ge\frac45\Gamma-C$, and on the left $V\le0$ on $[a_\Gamma,0]$, $V_{a_\Gamma}\le-\frac45\Gamma+C$. Hence (P1)–(P4) hold with $\mathsf w=0$ and the margin $\frac12\Gamma-C$. If $\Gamma\le\frac14u_j$, then $\rho_\Gamma\le\theta_{j+1}\le Cu_j^2$; so $n_\Gamma\le C\Gamma^2$ for $\Gamma_R\le\Gamma\le\frac14u_{\mathsf J-1}$. By Proposition 6.1

$$\int_{\Gamma_R}^{u_{\mathsf J}/8}\|A_\Gamma\|_2\,d\Gamma\le C\int_{\Gamma_R}^\infty\Gamma^{10}e^{-\Gamma/2}d\Gamma\longrightarrow0\qquad(\varepsilon\downarrow0). \tag{7.1}$$

**7.2 Middle scales.** Let $\bar\Gamma=u_{\mathsf J}$, $\Gamma_1=\varepsilon^{-1+\eta}$, $n_0=\varepsilon^{-2+\eta}$, $\eta_0=C\Lambda$ and $g_0=C_5\Lambda$ with $C_5$ large. After $\theta_{\mathsf J}$ (and to the left of the corresponding site $\theta^-_{\mathsf J}$) $V$ is a fresh random walk. We couple it for $n_0$ steps with a Brownian motion with drift $\varepsilon$ as in 5.1; let $w$ be the path that equals $V$ (interpolated) up to $\theta_{\mathsf J}$ and this Brownian motion, started at $V_{\theta_{\mathsf J}}$, afterwards, and similarly on the left. The drawdowns up to $\theta_{\mathsf J}$ are at most $\frac58u_{\mathsf J}+K<\bar\Gamma$. So for $\Gamma\ge\bar\Gamma$ the height $H_\Gamma=w_{b_\Gamma}-w_{a_\Gamma}$ is $V_{\theta_{\mathsf J}}+|V_{\theta^-_{\mathsf J}}|+S_\Gamma+I_\Gamma$ with $S,I$ as in Section 4 for the two Brownian motions. Without drift, $H_\Gamma-g_0$ is for $\Gamma\ge\bar\Gamma$ the jump process of Lemma 4.1 (the law of the jumps does not depend on $H$), and with probability at least $c$, $2\bar\Gamma\le H_{\bar\Gamma}-g_0\le10\bar\Gamma$. Without drift the times $\rho_{\Gamma_1+4\eta_0}$ and $\lambda_{\Gamma_1+4\eta_0}$ are at a distance of at most $n_0/2$ from $\theta_{\mathsf J}$ and $|\theta^-_{\mathsf J}|$, except with probability $C\exp(-c\varepsilon^{-\eta})$. By Lemma 4.3(b) and (5.1), applied to the intersection with this event, the event

$$H_\Gamma>\Gamma+g_0\ \text{ for }\bar\Gamma\le\Gamma\le\Gamma_1,\qquad H_{\Gamma_1}\ge(1+\kappa_2)\Gamma_1 \tag{7.2}$$

for $w$ has a conditional probability, given $\mathcal E_1$, of at least $c\,\bigl((\bar\Gamma/\Gamma_1)^{\beta+\eta}\bigr)^{q/(q-1)}\ge\varepsilon^{\beta+C\eta+C/q}$.

*On (7.2) every $\Gamma\in[\bar\Gamma,\Gamma_1]$ is protected for $w$ with margin $g_0$ and $\mathsf w=0$.* (P3) is (7.2). Consider an excursion of $w$ below its running maximum on $[\theta_{\mathsf J},b_\Gamma]$. Let $D$ be the largest depth of all excursions up to and including this one, and $\mathsf m$ the running maximum of the excursion with the depth $D$. Then $w\ge\mathsf m-D$ during the given excursion, and $D\le\Gamma$. If $D\le\bar\Gamma$, then $w\ge u_{\mathsf J}-\bar\Gamma=0$. If $D>\bar\Gamma$, then $D$ is a jump time of $S$, $\mathsf m=w_{b_{D-}}$, and by (7.2) $w\ge w_{b_{D-}}-D\ge w_{a_{D-}}+g_0\ge w_{a_\Gamma}+g_0$. This gives (P1), and (P2) is the mirror image. For (P4) let $a_\Gamma\le i\le0\le j\le b_\Gamma$. By what has been said (and its mirror image), either $w_i\le0$, or $w_i\le w_{a_{D_1-}}+D_1$ for a jump time $D_1\le\Gamma$ of $I$; either $w_j\ge0$, or $w_j\ge w_{b_{D_2-}}-D_2$ for a jump time $D_2\le\Gamma$ of $S$. Recall $w_{a_{\bar\Gamma}}\le-\bar\Gamma$, $w_{b_{\bar\Gamma}}\ge\bar\Gamma$. If $w_i\le0\le w_j$, there is nothing to show. In the case of $D_1$ and $w_j\ge0$, $w_i-w_j\le D_1-\bar\Gamma\le\Gamma-g_0$; the case $w_i\le0$ and $D_2$ is the same. In the remaining case $D_1\ne D_2$ almost surely, since $I$ and $S$ are independent. If $D_1<D_2$, (7.2) at $D_1$ gives $w_i\le w_{b_{D_1}}-g_0\le w_{b_{D_2-}}-g_0$, so $w_i-w_j\le D_2-g_0$; if $D_2<D_1$, use the mirror image.

*Transfer to $V$.* Let $|V-w|\le\eta_0$ on $[-n_0,n_0]$. Then $\rho^w_{\Gamma-2\eta_0}\le\rho^V_\Gamma\le\rho^w_{\Gamma+2\eta_0}$, and the same on the left. So $b^V_\Gamma\in[0,\rho^w_{\Gamma+2\eta_0}]$, $V_{b^V_\Gamma}\ge w_{b^w_{\Gamma-2\eta_0}}-\eta_0$ and $V_{a^V_\Gamma}\le w_{a^w_{\Gamma-2\eta_0}}+\eta_0$. On $[0,\rho^w_{\Gamma+2\eta_0}]$ $w$ is at least $w_{a^w_{\Gamma-2\eta_0}}+g_0-4\eta_0$: up to $b^w_{\Gamma-2\eta_0}$ this was shown above, and afterwards $w\ge w_{b^w_{\Gamma-2\eta_0}}-\Gamma-2\eta_0$, to which (7.2) at $\Gamma-2\eta_0$ applies. The other inequalities follow in the same way. So $V$ is protected at all $\Gamma\in[\bar\Gamma+2\eta_0,\Gamma_1+2\eta_0]$ with margin $\frac12g_0$ and $\mathsf w=0$, and $H^V_{\Gamma_1+2\eta_0}\ge H^w_{\Gamma_1}-2\eta_0\ge(1+\frac12\kappa_2)(\Gamma_1+2\eta_0)$. From now on we write $\Gamma_1$ for $\Gamma_1+2\eta_0$. For $\Gamma\in[\bar\Gamma,\bar\Gamma+2\eta_0]$ the argument of 7.1 gives the margin $\frac12\Gamma-C\Lambda$. Let $\mathcal E_2$ be the event that $V$ has these properties and that $\rho^V_{\Gamma_1},|\ell^V_{\Gamma_1}|\le n_0$, $H^V_{\Gamma_1}\le\Lambda^2\Gamma_1$. The exceptional probabilities (coupling, lengths, height) are at most $\varepsilon^2$ if the constants are chosen suitably. So $\mathbb P(\mathcal E_1\cap\mathcal E_2)\ge\varepsilon^{\beta+C\eta+C/q}$, and on this event Proposition 6.1 with $n_\Gamma\le2n_0+1$ gives

$$\int_{u_{\mathsf J}/8}^{\Gamma_1}\|A_\Gamma\|_2\,d\Gamma\le C\Gamma_1n_0^5\bigl(e^{-g_0/2}+e^{-u_{\mathsf J}/17}\bigr)\le\varepsilon, \tag{7.3}$$

if $C_5$ is large.

**7.3 Large scales.** $\mathcal E_1\cap\mathcal E_2$ depends on $V$ on $[\ell_{\Gamma_1},\rho_{\Gamma_1}]$ only. Write $a_*,b_*,\rho_*,\ell_*$ for the quantities at $\Gamma_1$, $H_*=V_{b_*}-V_{a_*}\le\Lambda^2\Gamma_1$, $y:=\frac18\kappa_2\Gamma_1$. We have $V_{\rho_*}\ge V_{b_*}-\Gamma_1-K\ge V_{a_*}+3y$ and $V_{\ell_*}\le V_{b_*}-3y$. Let $\mathcal E_3$ be the event that

$$V_c\ge V_{\rho_*}-y+\tfrac12\varepsilon(c-\rho_*)\ \ (c\ge\rho_*),\qquad V_r\le V_{\ell_*}+y-\tfrac12\varepsilon(\ell_*-r)\ \ (r\le\ell_*). \tag{7.4}$$

The increments of $V_c-\frac12\varepsilon c$ have mean $\frac12\varepsilon$, and there is $\vartheta\asymp\varepsilon$ such that $\exp(-\vartheta(V_c-\frac12\varepsilon c))$ is a martingale. So each half of (7.4) has probability at least $1-e^{-\vartheta y}\ge c\,\varepsilon^\eta$, independently of the past. We put $\mathcal E:=\mathcal E_1\cap\mathcal E_2\cap\mathcal E_3$; $\mathbb P(\mathcal E)\ge\varepsilon^{\beta+C\eta+C/q}$.

*On $\mathcal E$ every $\Gamma\ge\Gamma_1$ is protected* with

$$\varepsilon'=\tfrac{\varepsilon}{32},\qquad\mathsf N=\mathsf N_1=\varepsilon^{-4},\qquad\text{margin }g_\Gamma:=\tfrac18g_0+\tfrac12\min\bigl\{(\Gamma-H_*)_+,\ \tfrac14\varepsilon L\bigr\}-C, \tag{7.5}$$

if $L\ge L_0(\varepsilon)$. To see this, note the following facts, all from (7.4) and 7.2.

(α) $V_c\ge V_{a_*}+\frac12g_0$ for $0\le c\le L$, and $V_c\ge V_{a_*}+2y+\frac12\varepsilon(c-\rho_*)$ for $c\ge\rho_*$. Mirror image: $V_r\le V_{b_*}-\frac12g_0$ for $r\le0$, and $V_r\le V_{b_*}-2y-\frac12\varepsilon(\ell_*-r)$ for $r\le\ell_*$.

(β) $V_{a_\Gamma}\le V_{a_*}$, $V_{b_\Gamma}\ge V_{b_*}$ if $b_\Gamma\le L$. If $\ell_\Gamma\ge-L$, then $V_{a_\Gamma}\le V_{\ell_\Gamma}-\Gamma\le V_{b_*}-\Gamma$; if there is no such $\ell_\Gamma$, then $V_{a_\Gamma}\le V_{-L}\le V_{b_*}-\frac12\varepsilon(L-n_0)$. If $b_\Gamma\le L$, then $V_{b_\Gamma}\ge V_{\rho_\Gamma}+\Gamma\ge V_{a_*}+\Gamma$.

(γ) By (α) for $|a_\Gamma|\ge\mathsf N$: $V_{a_\Gamma}\le V_{a_*}+H_*-\frac12\varepsilon(|a_\Gamma|-n_0)\le V_{a_*}-\frac14\varepsilon|a_\Gamma|$, because $H_*\le\Lambda^2\varepsilon^{-1}$ and $\varepsilon\mathsf N=\varepsilon^{-3}$. Mirror image: $V_{b_\Gamma}\ge V_{b_*}+\frac14\varepsilon b_\Gamma$ for $\mathsf N\le b_\Gamma\le L$.

(P1): $V_c-V_{a_\Gamma}=(V_c-V_{a_*})+(V_{a_*}-V_{a_\Gamma})$. The first bracket is at least $\frac12g_0$, and at least $\frac14\varepsilon c$ for $c\ge\mathsf N$; the second is nonnegative, and at least $\frac14\varepsilon|a_\Gamma|$ for $|a_\Gamma|\ge\mathsf N$. By (β) the sum is also at least $\Gamma-H_*$, or $\frac12\varepsilon(L-n_0)-H_*\ge\frac14\varepsilon L$ if there is no $\ell_\Gamma$. So the sum is at least $\frac12\bigl(\frac14g_0+\frac18\varepsilon c1_{\{c\ge\mathsf N\}}+\frac14\varepsilon|a_\Gamma|1_{\{|a_\Gamma|\ge\mathsf N\}}\bigr)+\frac12\min\{(\Gamma-H_*)_+,\frac14\varepsilon L\}$, which is (P1). (P2) is the mirror image. (P3): $V_{b_\Gamma}-V_{a_\Gamma}-\Gamma\ge V_{\rho_\Gamma}-V_{a_\Gamma}$, and the estimate just given applies with $c=\rho_\Gamma\ge b_\Gamma$.

(P4): let $a_\Gamma\le i\le0\le j\le\min(b_\Gamma,L)$. First, $V_i-V_j\le\Gamma-\frac12g_0+C$. For $a_*\le i$, $j\le b_*$ this is 7.2. For $j\in(b_*,\rho_*]$, $V_j\ge V_{b_*}-\Gamma_1-K$, and for $j>\rho_*$, $V_j\ge V_{b_*}-\Gamma$ by (6.1); with $V_i\le V_{b_*}-\frac12g_0$ the claim follows. For $i<a_*$, $V_i\le\min_{[i,0]}V+\Gamma\le V_{a_*}+\Gamma$ by (6.1), and $V_j\ge V_{a_*}+\frac12g_0$. Second, by (α) $V_i-V_j\le V_{b_*}-V_{a_*}=H_*$, so $\Gamma-(V_i-V_j)\ge(\Gamma-H_*)_+$. Third, by (α) $V_i-V_j\le H_*-\frac12\varepsilon(|i|-n_0)_+-\frac12\varepsilon(j-n_0)_+$, which for $\max(|i|,j)\ge\mathsf N$ is at most $-\frac14\varepsilon(|i|+j)$. Taking the first, second and third bound of $\Gamma-(V_i-V_j)$ with the weights $\frac14,\frac12,\frac14$ we get (P4); if $\max(|i|,j)<\mathsf N$, then $\mathsf w(i)=\mathsf w(j)=0$ and the first two bounds with the weights $\frac12,\frac12$ are enough.

(P5): if $\ell_\Gamma\ge-L$, then $-K|a_\Gamma|\le V_{a_\Gamma}\le V_{\ell_\Gamma}\le V_{b_*}-\frac12\varepsilon(|\ell_\Gamma|-n_0)$ and $V_{b_*}\le Kn_0$, so $|\ell_\Gamma|\le n_0+2K\varepsilon^{-1}(n_0+|a_\Gamma|)\le\mathsf N_1(1+|a_\Gamma|)$. If there is no $\ell_\Gamma$, the same argument with $V_{a_\Gamma}\le V_{-L}$ gives the bound for $L$. The bound for $\rho_\Gamma$ is the mirror image.

By Proposition 6.1 $\|A_\Gamma\|_2\le C\varepsilon^{-24}e^{-g_\Gamma}$ for $\Gamma\ge\Gamma_1$. For $\Gamma\ge4KL$ we use $\|A_\Gamma\|_2\le CL\,e^{-\Gamma+2KL}$, which follows from Lemma 1.2. So

$$\int_{\Gamma_1}^\infty\|A_\Gamma\|_2\,d\Gamma\le C\varepsilon^{-24}e^{-g_0/8}\Bigl(H_*+2+4KL\,e^{-\varepsilon L/8}\Bigr)+CL\,e^{-2KL}\le\varepsilon \tag{7.6}$$

for $L\ge L_0(\varepsilon)$, if $C_5$ is large.

**7.4 Conclusion.** By (7.1), (7.3) and (7.6) the hypothesis of Proposition 6.2 holds on $\mathcal E$ for all small $\varepsilon$ and $L\ge L_0(\varepsilon)$. Hence $m_L(\lambda)=\mathbb E\,m_L(0)\ge\frac{c_0}2\mathbb P(\mathcal E)\ge\varepsilon^{\beta+C\eta+C/q}$ and $m_-(\lambda)\ge\varepsilon^{\beta+C\eta+C/q}$. As $\eta$ and $1/q$ are arbitrarily small, $\limsup_{\lambda\uparrow\lambda_c}\ln m_-(\lambda)/\ln\varepsilon\le\beta$. Together with Section 5 and $m_-\le m_+$ this proves the theorem. $\blacksquare$

## 8. Remarks

1. *What is used about the disorder.* The proof uses that $\ln J_0-\ln h_0$ is bounded and not constant, and independence. The laws enter only through constants.
2. *The golden mean.* The strong-disorder renormalization group obtains $\beta$ from the flow of the moments of the spin clusters. Here it comes from the persistence of $0$ in an ascending stretch: the equation $\beta^2-3\beta+1=0$ is the condition that $(1-\Gamma\partial_H)^2H^\beta$ vanishes when the height $H$ of the stretch has shrunk to the scale $\Gamma$. The related persistence exponent of the localisation point of Sinai's walk was computed by Le Doussal, Monthus and Fisher and proved by Cheliotis [5]; this result is not used.
3. *Not treated.* The items of Milestone 5 (the decay of the critical correlations, the exponent $\nu=2$, columnar disorder in two dimensions).

## References

1. Physics Commons, problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5893, and the sources quoted there (F. Iglói and C. Monthus, D. S. Fisher, and others).
2. G. B. Mbeng, A. Russomanno and G. E. Santoro, *The quantum Ising chain for beginners*, SciPost Phys. Lect. Notes 82 (2024), arXiv:2009.09208, Section 8 (disordered chains; the determinant formula goes back to E. Lieb, T. Schultz and D. Mattis, Ann. Phys. (N.Y.) 16, 407–466 (1961), not opened).
3. J. Neveu and J. W. Pitman, *Renewal property of the extrema and tree property of the excursion of a one-dimensional Brownian motion*, Séminaire de Probabilités XXIII, Lecture Notes in Math. 1372, 239–247 (1989).
4. S. Chatterjee, *A new approach to strong embeddings*, arXiv:0711.0501, Theorem 1.1 (statement of the theorem of J. Komlós, P. Major and G. Tusnády, Z. Wahrscheinlichkeitstheorie verw. Gebiete 32, 111–131 (1975) and 34, 33–58 (1976), not opened).
5. D. Cheliotis, *Diffusion in random environment and the renewal theorem*, Ann. Probab. 33, 1760–1781 (2005), arXiv:math/0310306.
