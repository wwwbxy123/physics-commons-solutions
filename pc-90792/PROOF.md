# The renormalised tunnelling frequency of the Ohmic spin–boson model: proof of the exponent $\alpha/(1-\alpha)$

## 0. Setting and result

Throughout, $\alpha\in(0,1)$ is fixed and $\mu$ is a measure on $(0,\infty)$ with

$$\int_0^\infty u^{-1}\,\mu(du)<\infty ,\qquad K(t):=\int_0^\infty e^{-ut}\,\mu(du)\quad (t>0),\qquad t^2K(t)\to 1\ \text{ as } t\to\infty. \tag{0.1}$$

$K$ is finite, positive, continuous and nonincreasing on $(0,\infty)$, and $\int_0^\infty K(t)\,dt=\int u^{-1}\mu(du)<\infty$. The measure of the problem, $\mu(du)=u\,e^{-u/\omega_c}du$, gives $K(t)=(t+\omega_c^{-1})^{-2}$ and satisfies (0.1).

The Hamiltonian on $\mathbb C^2\otimes\mathcal F$, $\mathcal F$ the Fock space over $L^2((0,\infty),\mu)$, is

$$H(h)=\tfrac{\Delta}{2}(1-\sigma_x)+d\Gamma(u)+\sigma_z\,\Phi\bigl(\sqrt{\alpha/2}\,\bigr)-h\,\sigma_z ,\qquad p(h)=-\inf\operatorname{spec}H(h).$$

(If $\mu$ has infinite mass, $H(h)$ is defined through its quadratic form: $\|a(f)\psi\|\le\|u^{-1/2}f\|\,\|d\Gamma(u)^{1/2}\psi\|$, so the coupling is form-bounded with relative bound $0$.) $p$ is convex; $m(h)$ is its right derivative at $h>0$, and

$$\overline\chi_0=\limsup_{h\downarrow0}\frac{m(h)}{h},\qquad \underline\chi_0=\liminf_{h\downarrow0}\frac{m(h)}{h}.$$

> **Theorem 1.** Let $\alpha\in(0,1)$ and let $\mu$ satisfy (0.1). For every $\eta>0$ there are constants $c,C\in(0,\infty)$ and $\Delta_0>0$ (depending on $\alpha,\mu,\eta$) such that for all $0<\Delta\le\Delta_0$
>
> $$c\,\Delta^{-\frac1{1-\alpha}+\eta}\ \le\ \underline\chi_0\ \le\ \overline\chi_0\ \le\ C\,\Delta^{-\frac1{1-\alpha}-\eta}. \tag{0.2}$$
>
> In particular $\overline\chi_0<\infty$ for $\Delta\le\Delta_0$, and
>
> $$\lim_{\Delta\to0^+}\frac{\ln(\Delta\overline\chi_0)}{\ln(1/\Delta)}=\lim_{\Delta\to0^+}\frac{\ln(\Delta\underline\chi_0)}{\ln(1/\Delta)}=\frac1{1-\alpha}-1=\frac{\alpha}{1-\alpha}.$$

*The Task.* For $\mu(du)=ue^{-u/\omega_c}du$ the quantities $\Delta\overline\chi_0$, $\Delta\underline\chi_0$ depend only on $\alpha$ and $\Delta/\omega_c$ (scaling $u\mapsto\omega_cu$), so Theorem 1 with $\omega_c=1$ is the Task for all $\alpha\in(0,1)$ (Milestone 3, hence also 1 and 2). The general $\mu$ is Milestone 4(b): replacing $1/\Delta$ by $\omega/\Delta$ with a fixed frequency $\omega$ does not change the limits. Milestone 4(a) (convergence of $\Delta_r\chi_0$) is not treated.

**Idea.** *Lower bound.* Let $\theta(L)$ be the largest probability that two spins of the path measure in a time interval of length $L$ differ. Cut an interval of length $BL$ into $B$ blocks. A kink inside one block costs, through the interaction of the blocks on its two sides, a factor $\approx(\text{distance to the ends in blocks})^{-\alpha}$, and there are $B$ places for it. This gives $\theta(BL)\le C\,B^{1-\alpha}\,\theta(L)$ with $C$ independent of $B$, as long as $\theta(L)$ is small. Tight kink–antikink pairs do no harm, because only the spins at the ends of the blocks and the fraction of minority spins inside the blocks enter. Iterating and then letting $B\to\infty$ shows that the spins are ordered up to the scale $\Delta^{-1/(1-\alpha)+o(1)}$. *Upper bound.* The random-cluster representation of the path measure is dominated by independent long-range percolation in one dimension with bonds of density $\alpha K$ and cuts of rate $\Delta/2$. For $\alpha<1$ a second-moment computation shows that on every scale beyond $\Delta^{-1/(1-\alpha)}$ the origin is enclosed, with a probability bounded below, by an interval that no bond leaves. Hence long connections are unlikely, and a finite-volume criterion bounds the mean cluster size.

Notation: $\gamma:=\Delta/2$; $|A|$ is the Lebesgue measure of $A\subset\mathbb R$; $\log$ is the natural logarithm;

$$C_K:=\max\Bigl\{1,\ \sup_{t>0}t^2K(t)\Bigr\}<\infty . \tag{0.3}$$

The supremum is finite because $K$ is continuous, $t^2K(t)\to1$ at infinity, and $t\,K(t)\le\int_0^tK\le\int_0^\infty K$ gives $t^2K(t)\to0$ at $0$.

## 1. The path measure

Let $S=(S_t)_{t\in J}$ be the telegraph process on an interval $J$: $S$ takes values in $\{-1,1\}$, is uniform at the left end of $J$ and flips at rate $\gamma$; $\mathbb E_J$ is its expectation. It is stationary, and its restriction to a subinterval is the telegraph process there. For a symmetric integrable $k:J^2\to[0,\infty)$ and $h\ge0$ put

$$Z_J(k,h)=\mathbb E_J\Bigl[\exp\Bigl\{\frac\alpha2\iint_{x<y}k(x,y)S_xS_y\,dx\,dy+h\int_JS_x\,dx\Bigr\}\Bigr],$$

and let $\langle\cdot\rangle_{J,k,h}$ be the corresponding normalised expectation. For $J=[0,T]$ and $k(x,y)=K(|x-y|)$ we write $Z_T(h)$ and $\langle\cdot\rangle_{T,h}$. Since $\iint_{x<y}=\frac12\iint$, the exponent is $\frac\alpha4\iint_{[0,T]^2}K(|t-s|)S_tS_s\,dt\,ds+h\int S$, the action stated in the problem [1, Eq. (S6.7) with $\kappa=\alpha/2$].

**Lemma 1.1.** $p(h)=\lim_{T\to\infty}\frac1T\log Z_T(h)$ for all $h\in\mathbb R$.

*Proof.* Realise $\mathcal F$ as $L^2(Q,\nu)$ of a Gaussian space on which the fields $\Phi(f)$, $f$ real, act as multiplication operators, and $\mathbb C^2\otimes\mathcal F$ as $L^2(\{\pm1\}\times Q)$. The vacuum is the function $1$ on $Q$. Assume first that $\mu$ has finite mass. The Feynman–Kac formula (Trotter's formula) reads

$$\langle 1,e^{-TH(h)}1\rangle=2\,\mathbb E_{[0,T]}\Bigl[e^{h\int S}\ \mathbb E\,e^{-\int_0^TS_t\varphi_t\,dt}\Bigr]=2\,Z_T(h),$$

because $e^{-t\frac\Delta2(1-\sigma_x)}$ is the transition semigroup of flips at rate $\Delta/2=\gamma$, and $\varphi_t$ is a centred Gaussian process with covariance $\frac\alpha2\int e^{-u|t-s|}\mu(du)=\frac\alpha2K(|t-s|)$, so that the inner expectation is $\exp\{\frac\alpha4\iint KS_tS_s\}$. For infinite mass, replace $\sqrt{\alpha/2}$ by $\sqrt{\alpha/2}\,1_{\{u\le n\}}$; since $\|u^{-1/2}1_{\{u>n\}}\|_{L^2(\mu)}\to0$, the forms converge with relative bounds tending to $0$, so the semigroups converge, and $K_n\uparrow K$ with $\iint_{[0,T]^2}K<\infty$ gives the convergence of the right-hand sides.

By the spectral theorem $\frac1T\log\langle1,e^{-TH}1\rangle$ converges to a limit $\le-\inf\operatorname{spec}H$. For the converse let $E_0=\inf\operatorname{spec}H$ and $\varsigma>0$. Bounded functions are dense in $L^2$, so there is a bounded $f$ with $P f\ne0$, $P$ the spectral projection of $H$ for $[E_0,E_0+\varsigma)$. The semigroup is positivity preserving (each factor in Trotter's formula is), hence with $|f|\le C\cdot1$

$$e^{-T(E_0+\varsigma)}\|Pf\|^2\le\langle f,e^{-TH}f\rangle\le\langle|f|,e^{-TH}|f|\rangle\le C^2\langle1,e^{-TH}1\rangle ,$$

and the limit is $\ge-E_0-\varsigma$. $\square$

**Lemma 1.2 (Griffiths).** Let $J'\subset J$ be bounded intervals, $0\le k'\le k$ on $J'^2$, $k\ge0$ on $J^2$ and $0\le h'\le h$. Then for $x,y\in J'$

$$\langle S_x\rangle_{J,k,h}\ge\langle S_x\rangle_{J',k',h'}\ge0,\qquad\langle S_xS_y\rangle_{J,k,h}\ge\langle S_xS_y\rangle_{J',k',h'}\ge0 .$$

*Proof.* Divide $J$ into cells $c_j$ of length $1/n$ and let $S^{(n)}$ be constant on each cell, with the value of $S$ at the right end of the cell. The sampled values form a stationary Markov chain with flip probability $f_n=\frac12(1-e^{-2\gamma/n})<\frac12$, that is, a chain of Ising spins with nearest-neighbour coupling $J_n>0$, $\tanh J_n=e^{-2\gamma/n}$. Replacing $S$ by $S^{(n)}$ in the exponent gives a finite Ising model with nonnegative pair couplings $\frac\alpha2\int_{c_i\times c_j}k$ and nonnegative fields. A path has finitely many jumps, so $S^{(n)}_x\to S_x$ for almost every $x$ and for every fixed $x$ almost surely; the exponents are bounded by $\frac\alpha2\iint k+h|J|$, so expectations converge by dominated convergence. In a finite Ising model with nonnegative couplings and fields, $\langle S_i\rangle$ and $\langle S_iS_j\rangle$ are nonnegative and nondecreasing in every coupling and field (Griffiths' inequalities). Lower $h$ to $h'$ and $k$ to $k'$ on $J'$, and set to zero all couplings (also the nearest-neighbour ones) that touch $J\setminus J'$: this gives the model on $J'$. Let $n\to\infty$. $\square$

**Lemma 1.3.** $p_T(h)=\frac1T\log Z_T(h)$ is convex with $p_T'(h)=\frac1T\int_0^T\langle S_x\rangle_{T,h}dx$. Let $\phi$ be continuous on $(0,\infty)$. If $p_T'(h)\le\phi(h)$ for all $T,h>0$, then $m(h)\le\phi(h)$ for all $h>0$. If $\liminf_{T\to\infty}p_T'(h)\ge\phi(h)\ge0$ for all $h>0$, then $m(h)\ge\phi(h)$ for all $h>0$.

*Proof.* The formula for $p_T'$ is differentiation of $\log Z_T$, and $p_T''\ge0$ is a variance. By Lemma 1.1, $p(h_2)-p(h_1)=\lim_T\int_{h_1}^{h_2}p_T'(h)\,dh$ for $0<h_1<h_2$, which is $\le\int_{h_1}^{h_2}\phi$ in the first case and $\ge\int_{h_1}^{h_2}\phi$ in the second (Fatou; $p_T'\ge0$ by Lemma 1.2). Divide by $h_2-h_1$ and let $h_2\downarrow h_1$. $\square$

## 2. Lower bound: order up to the scale $\Delta^{-1/(1-\alpha)+o(1)}$

Fix $\tau\in(0,1)$, put $\alpha':=(1-\tau)\alpha$, and choose $\ell_0\ge1$ with

$$K(t)\ge(1-\tau)\,t^{-2}\qquad(t\ge\ell_0). \tag{2.1}$$

Fix an integer $B\ge2$ and let $\ell_k:=\ell_0B^k$. A block of level $k$ is an interval of length $\ell_k$; for $k\ge1$ it is divided into $B$ consecutive blocks $V_1,\dots,V_B$ of level $k-1$. Define a kernel $k_k$ on a block of level $k$ recursively: $k_0=0$; for a block of level $k\ge 1$ with sub-blocks $V_1,\dots,V_B$,

$$k_k(x,y)=\begin{cases}k_{k-1}(x,y)&x,y\text{ in the same }V_i,\\ 0&x\in V_i,\ y\in V_j,\ |i-j|=1,\\ K(|x-y|)&x\in V_i,\ y\in V_j,\ |i-j|\ge2.\end{cases}$$

Then $0\le k_k(x,y)\le K(|x-y|)$. Let $P_k$ be the law of the path on a block $V$ of level $k$ with kernel $k_k$ and $h=0$, and

$$\theta_k:=\sup_{x,y\in V}P_k(S_x\ne S_y).$$

On a block of level $0$ there is no interaction, so $P_0(S_x\ne S_y)=\frac12(1-e^{-2\gamma|x-y|})\le\gamma|x-y|$ and

$$\theta_0\le\gamma\,\ell_0 . \tag{2.2}$$

**Proposition 2.1 (one step).** Let $C_1:=8e^4\bigl(1+\frac{e^2}{1-\alpha}\bigr)$. If $\theta_k\le\frac1{4C_KB^3}$, then $\theta_{k+1}\le C_1B^{1-\alpha'}\,\theta_k$.

$C_1$ depends on $\alpha$ only; this is the point of the proposition.

*Proof.* Let $\ell=\ell_k$ and let $V=\bigcup_{i=1}^BV_i$, $V_i=[(i-1)\ell,i\ell]$, be a block of level $k+1$.

*Step 1: representation by independent blocks.* The telegraph process on $V$ is the product of the telegraph processes on $V_1,\dots,V_B$ conditioned on equality at the common end points. Hence $P_{k+1}$ is the product of the laws $P_k$ on $V_1,\dots,V_B$, conditioned on equality at the common end points and weighted with the interaction between different blocks, $\exp\{\frac\alpha2\sum_{j-i\ge2}\int_{V_i}\int_{V_j}K(y-x)S_xS_y\}$. Up to a constant factor this weight equals

$$W=\exp\Bigl\{-\alpha\sum_{j-i\ge2}\int_{V_i}\!dx\int_{V_j}\!dy\,K(y-x)\,1\{S_x\ne S_y\}\Bigr\}\in(0,1].$$

$P_k$ is invariant under a global flip. So under $P_k$ on $V_i$ the spin at the left end is uniform and independent of $\rho_i(x):=S_{(i-1)\ell}\,S_x$, $x\in V_i$. Consequently, under $\bigotimes_iP_k$ the conditions of equality at the $B-1$ common end points have conditional probability $2^{-(B-1)}$ whatever the $\rho_i$ are. Therefore

$$P_{k+1}(A)=\frac{\mathbb E[W\,1_A]}{\mathbb E[W]}, \tag{2.3}$$

where under $\mathbb E$ the paths $\rho_1,\dots,\rho_B$ are independent, each with the law it has under $P_k$, $S_0$ is an independent fair sign, and $S$ is built from left to right by $S_x=S_{(i-1)\ell}\,\rho_i(x)$ for $x\in V_i$.

Call $V_i$ a *kink block* if $\rho_i(i\ell)=-1$, and let $\mu_i:=\frac1\ell|\{x\in V_i:\rho_i(x)=-1\}|$. By the definition of $\theta_k$,

$$\mathbb P(V_i\text{ is a kink block})\le\theta_k,\qquad\mathbb P(\rho_i(x)=-1)\le\theta_k\ (x\in V_i),\qquad\mathbb E\,\mu_i\le\theta_k. \tag{2.4}$$

Put $\zeta:=\frac1{C_KB}$. For $j-i\ge2$, $x\in V_i$, $y\in V_j$ we have $y-x\ge(j-i-1)\ell$, hence $K(y-x)\le\frac{C_K}{(j-i-1)^2\ell^2}$, and

$$\mu_i,\mu_j\le\zeta\ \Longrightarrow\ \iint_{V_i\times V_j}K(y-x)\,1\{\rho_i(x)=-1\text{ or }\rho_j(y)=-1\}\le\frac{2\zeta C_K}{(j-i-1)^2}. \tag{2.5}$$

*Step 2: denominator.* Let $D$ be the event that there is no kink block and all $\mu_i\le\zeta$. On $D$ all block end points carry the same spin, so $S_x\ne S_y$ forces $\rho_i(x)=-1$ or $\rho_j(y)=-1$, and by (2.5)

$$\log W\ge-\alpha\sum_{j-i\ge2}\frac{2\zeta C_K}{(j-i-1)^2}\ge-2\zeta C_KB\sum_{d\ge1}d^{-2}\ge-4 .$$

By (2.4) and Markov's inequality $\mathbb P(D^c)\le B\theta_k+B\theta_k/\zeta\le2C_KB^2\theta_k\le\frac12$. So $\mathbb E[W]\ge\frac12e^{-4}$.

*Step 3: numerator.* Let $x\in V_i$, $y\in V_j$, $i\le j$, and $A=\{S_x\ne S_y\}$.

(a) If $i=j$, then $A=\{\rho_i(x)\ne\rho_i(y)\}$ and $\mathbb E[W1_A]\le\theta_k$. Let now $i<j$.

(b) No kink block: then all block end points carry the same spin, and $A$ forces $\rho_i(x)=-1$ or $\rho_j(y)=-1$. Contribution $\le2\theta_k$.

(c) At least two kink blocks: contribution $\le\binom B2\theta_k^2\le\theta_k$.

(d) Exactly one kink block, $V_m$. For $i'<m<j'$, $x'\in V_{i'}$, $y'\in V_{j'}$ we have $S_{x'}=S_0\rho_{i'}(x')$ and $S_{y'}=-S_0\rho_{j'}(y')$, so $S_{x'}\ne S_{y'}$ unless $\rho_{i'}(x')=-1$ or $\rho_{j'}(y')=-1$. Keep in $W$ only the pairs of blocks $i'<m<j'$; for them $j'-i'\ge2$. If $\mu_{i'}\le\zeta$ for all $i'\ne m$, then by (2.5)

$$\log W\le-\alpha A_m+\alpha\sum_{i'<m<j'}\frac{2\zeta C_K}{(j'-i'-1)^2},\qquad A_m:=\int_0^{(m-1)\ell}\!dx\int_{m\ell}^{B\ell}\!dy\,K(y-x).$$

There are at most $d-1$ pairs $i'<m<j'$ with $j'-i'=d$, so the last sum is at most $2\zeta C_K\sum_{d=2}^B\frac1{d-1}\le\frac2B(1+\log B)\le2$. In $A_m$ all distances are at least $\ell\ge\ell_0$, so by (2.1)

$$A_m\ge(1-\tau)\int_0^{(m-1)\ell}\!dx\int_{m\ell}^{B\ell}\frac{dy}{(y-x)^2}=(1-\tau)\log\frac{m(B+1-m)}{B}\ge(1-\tau)\log\frac{u_m}2,\qquad u_m:=\min(m,B+1-m),$$

because $\max(m,B+1-m)\ge\frac{B+1}2$. Hence $e^{-\alpha A_m}\le2\,u_m^{-\alpha'}$. The event that $V_m$ is a kink block is independent of the $\rho_{i'}$, $i'\ne m$, and $\mathbb P(\exists i'\ne m:\mu_{i'}>\zeta)\le B\theta_k/\zeta=C_KB^2\theta_k$. So the contribution of (d) is at most

$$\sum_{m=1}^B\theta_k\Bigl(2e^2u_m^{-\alpha'}+C_KB^2\theta_k\Bigr)\le\theta_k\Bigl(\frac{4e^2}{1-\alpha'}B^{1-\alpha'}+C_KB^3\theta_k\Bigr)\le\theta_k\Bigl(\frac{4e^2}{1-\alpha}B^{1-\alpha'}+1\Bigr);$$

here we used $\sum_{m=1}^Bu_m^{-\alpha'}\le2\sum_{u=1}^{\lceil B/2\rceil}u^{-\alpha'}\le\frac2{1-\alpha'}\lceil B/2\rceil^{1-\alpha'}\le\frac{2}{1-\alpha'}B^{1-\alpha'}$ and $\alpha'\le\alpha$.

Altogether $\mathbb E[W1_A]\le\theta_k\bigl(4+\frac{4e^2}{1-\alpha}B^{1-\alpha'}\bigr)\le4\bigl(1+\frac{e^2}{1-\alpha}\bigr)B^{1-\alpha'}\theta_k$. Divide by $\frac12e^{-4}$. $\square$

**Proposition 2.2.** Put $b:=1-\alpha'+\frac{\log C_1}{\log B}$. There are $c>0$ and $\gamma_1>0$, depending on $\alpha,\mu,\tau,B$, such that for every $\gamma\le\gamma_1$ there is a $k$ with $\theta_k\le\frac14$ and $\ell_k\ge c\,\gamma^{-1/b}$.

*Proof.* Let $c_B:=\frac1{4C_KB^3}\le\frac14$. We have $C_1B^{1-\alpha'}=B^b$ with $b>0$. For $\gamma\le\gamma_1:=c_B/\ell_0$ let $k\ge0$ be the largest integer with $B^{bk}\gamma\ell_0\le c_B$. By (2.2) and Proposition 2.1, induction gives $\theta_j\le B^{bj}\gamma\ell_0\le c_B$ for $j=0,\dots,k$. By the choice of $k$, $B^{b(k+1)}>c_B/(\gamma\ell_0)$, so $\ell_k=\ell_0B^k\ge\ell_0B^{-1}\bigl(c_B/(\gamma\ell_0)\bigr)^{1/b}$. $\square$

**Proposition 2.3.** In the situation of Proposition 2.2, $\underline\chi_0\ge\frac12\ell_k\ge\frac c2\,\gamma^{-1/b}$.

*Proof.* Let $L=\ell_k$ and $g(h):=\frac1L\int_0^L\langle S_x\rangle_{[0,L],k_k,h}\,dx$. Tile $[0,T]$ by $\lfloor T/L\rfloor$ blocks of level $k$. By Lemma 1.2, for $x$ in one of these blocks $\langle S_x\rangle_{T,h}$ is at least the expectation of $S_x$ in the model on that block with kernel $k_k$ and field $h$; elsewhere it is $\ge0$. So $p_T'(h)\ge\frac{L\lfloor T/L\rfloor}T\,g(h)$, and Lemma 1.3 gives $m(h)\ge g(h)$ for all $h>0$. Since $\langle S_x\rangle_{[0,L],k_k,0}=0$,

$$\lim_{h\downarrow0}\frac{g(h)}h=g'(0)=\frac1L\int_0^L\!\!\int_0^L\langle S_xS_y\rangle_{[0,L],k_k,0}\,dx\,dy=\frac1L\int_0^L\!\!\int_0^L\bigl(1-2P_k(S_x\ne S_y)\bigr)dx\,dy\ge L(1-2\theta_k)\ge\frac L2.\qquad\square$$

As $\tau\downarrow0$ and $B\to\infty$ we have $b\to1-\alpha$. So for every $\eta>0$ there is $c>0$ with $\underline\chi_0\ge c\,\Delta^{-1/(1-\alpha)+\eta}$ for all small $\Delta$. This is the lower bound in (0.2).

## 3. Comparison with independent percolation

Let $N$, $M$ and $G$ be independent Poisson processes:

* $N$ (*cuts*) on $\mathbb R$ with intensity $\gamma\,dt$;
* $M$ (*bonds*) on $\{(x,y):x<y\}$ with intensity $\alpha K(y-x)\,dx\,dy$; the point $(x,y)$ is a bond joining $x$ and $y$;
* $G$ (*marks*) on $\mathbb R$ with intensity $2h\,dt$.

$\mathbb P$ is their joint law. Since $\int_0^\infty K<\infty$, almost surely only finitely many cuts, bond ends and marks lie in a bounded interval. For an interval $J$ let $\mathcal C_J(x)$, the *cluster of $x$ in $J$*, be the set of points of $J$ that can be reached from $x$ in finitely many steps of two kinds: moving inside $J$ without crossing a cut, and jumping along a bond with both ends in $J$. Write $\mathcal C_T=\mathcal C_{(0,T)}$ and $\mathcal C=\mathcal C_{\mathbb R}$, and

$$X_T:=\sup_{x\in(0,T)}\mathbb E|\mathcal C_T(x)|\le T .$$

**Lemma 3.1.** For $h\ge0$ and $x\in(0,T)$ let $\kappa$ be the number of clusters in $(0,T)$ that contain no mark, and $\{x\leftrightarrow G\}$ the event that $\mathcal C_T(x)$ contains a mark. Then

$$\langle S_x\rangle_{T,h}=\frac{\mathbb E[2^\kappa\,1\{x\leftrightarrow G\}]}{\mathbb E[2^\kappa]} .$$

*Proof.* (The representation is in [1, Sec. S6.4].) For a finite set $N\subset(0,T)$ let $\mathcal S(N)$ be the set of the $2^{|N|+1}$ paths that are constant on the components of $(0,T)\setminus N$. For bounded $F$

$$\mathbb E_{[0,T]}[F(S)]=\tfrac12e^{-\gamma T}\,\mathbb E\Bigl[\sum_{S\in\mathcal S(N)}F(S)\Bigr]. \tag{3.1}$$

Indeed, weighting the Poisson process of rate $\gamma$ by $2^{|N|}e^{-\gamma T}$ gives the Poisson process of rate $2\gamma$, and a process that takes a new independent fair sign at rate $2\gamma$ flips at rate $\gamma$. Next, $S_xS_y-1=-2\cdot1\{S_x\ne S_y\}$ and $S_x-1=-2\cdot1\{S_x=-1\}$, so

$$\exp\Bigl\{\frac\alpha2\iint_{x<y}K(y-x)(S_xS_y-1)+h\int(S_x-1)\Bigr\}=\mathbb P\bigl(\text{no bond }(x,y)\text{ in }(0,T)\text{ with }S_x\ne S_y,\ \text{no mark }t\text{ with }S_t=-1\bigr).$$

Insert this into (3.1). The result is that $\langle F\rangle_{T,h}$ is proportional to $\mathbb E[\sum_SF(S)]$, where the sum is over the paths that are constant on every cluster in $(0,T)$ and equal to $+1$ on every cluster with a mark. There are $2^\kappa$ such paths, and $\sum_SS_x$ is $2^\kappa$ if $x\leftrightarrow G$ and $0$ otherwise. $\square$

**Lemma 3.2.** $m(h)\le2h\,\sup_TX_T$ for all $h>0$. Hence $\overline\chi_0\le2\sup_TX_T$.

*Proof.* Order the configurations by: more bonds, more marks, fewer cuts. $1\{x\leftrightarrow G\}$ is increasing. $2^\kappa$ is decreasing: adding a bond, adding a mark or removing a cut does not increase $\kappa$. By Harris' inequality for independent Poisson processes (which follows from the one for independent Bernoulli variables by dividing the spaces into small cells) $\mathbb E[2^\kappa1\{x\leftrightarrow G\}]\le\mathbb E[2^\kappa]\,\mathbb P(x\leftrightarrow G)$; note $\kappa\le|N\cap(0,T)|+1$, so $2^\kappa$ is integrable. By Lemma 3.1, and since $G$ is independent of $\mathcal C_T(x)$,

$$\langle S_x\rangle_{T,h}\le\mathbb P(x\leftrightarrow G)\le\mathbb E|G\cap\mathcal C_T(x)|=2h\,\mathbb E|\mathcal C_T(x)|\le2hX_T .$$

So $p_T'(h)\le2h\sup_TX_T$ and Lemma 1.3 applies (if the supremum is infinite there is nothing to prove). $\square$

It remains to bound the mean cluster size of the percolation model.

## 4. Isolated intervals and long connections

Put

$$k_1(r):=\int_r^\infty K(v)\,dv,\qquad \mathcal G(s):=\int_0^sk_1(r)\,dr,\qquad g(s):=e^{-\alpha\mathcal G(s)}\qquad(r,s\ge0).$$

For the kernel $(1+t)^{-2}$: $k_1(r)=\frac1{1+r}$, $\mathcal G(s)=\log(1+s)$, $g(s)=(1+s)^{-\alpha}$. For an interval $I$ of length $s$ and a half-line $I'$ that begins at an end of $I$ and does not meet its interior,

$$\int_I\!\int_{I'}K(|x-y|)\,dx\,dy=\mathcal G(s),\qquad\text{so}\qquad\int_I\!\int_{\mathbb R\setminus I}K(|x-y|)\,dx\,dy=2\mathcal G(s). \tag{4.1}$$

In particular the probability that no bond joins $I$ to $\mathbb R\setminus I$ is $g(s)^2$. The function $g$ is nonincreasing, $g(0)=1$, and $k_1(r)\le C_K/r$.

**Lemma 4.1.** (i) For every $\eta>0$: $R^{-\alpha-\eta}\le g(R)\le R^{-\alpha+\eta}$ for all large $R$. (ii) There are $s_0\ge1$ and $C_2\ge1$, depending on $\alpha$ and $K$, such that for all $R\ge s_0$: $g(4R)\ge C_2^{-1}g(R)$ and $\int_0^Rg(s)\,ds\le C_2\,R\,g(R)$.

*Proof.* $K(t)\sim t^{-2}$ gives $r\,k_1(r)\to1$, so $\mathcal G(R)/\log R\to1$, which is (i), and $\mathcal G(4R)-\mathcal G(R)\to\log4$, which is the first part of (ii). For the second part choose $\beta\in(\alpha,1)$ and $s_1$ with $\alpha rk_1(r)\le\beta$ for $r\ge s_1$. For $s_1\le s\le R$ we get $g(s)=g(R)\exp\{\alpha\int_s^Rk_1\}\le g(R)(R/s)^\beta$, so $\int_{s_1}^Rg\le\frac{R\,g(R)}{1-\beta}$. Finally $\int_0^{s_1}g\le s_1\le R\,g(R)$ for large $R$, because $R\,g(R)\to\infty$ by (i) and $\alpha<1$. $\square$

**The scale $T_*$.** Let $T_*=T_*(\gamma)$ be the smallest $T\ge s_0$ such that $\gamma R\,g(R)\ge1$ for all $R\ge T$. It is finite since $Rg(R)\to\infty$, and $T_*\ge1/\gamma$ since $g\le1$. By Lemma 4.1(i), for every $\eta>0$

$$T_*(\gamma)\le\gamma^{-\frac1{1-\alpha}-\eta}\qquad\text{for all small }\gamma. \tag{4.2}$$

**Lemma 4.2 (isolated intervals).** There is $c_0=c_0(\alpha,K)>0$ such that for all $\gamma\in(0,1]$ and all $R\ge T_*(\gamma)$, with probability at least $c_0$ there are cuts $a\in[-2R,-R]$ and $b\in[R,2R]$ such that no bond joins $(a,b)$ to $\mathbb R\setminus(a,b)$.

*Proof.* Let $\mathcal N$ be the number of such pairs $(a,b)$, and $y:=\gamma R\,g(R)\ge1$. The bonds are independent of the cuts. By (4.1) and Lemma 4.1

$$\mathbb E\mathcal N=\gamma^2\int_{-2R}^{-R}\!\!da\int_R^{2R}\!\!db\;g(b-a)^2\ge\gamma^2R^2g(4R)^2\ge C_2^{-2}y^2 .$$

For the second moment consider two pairs $(a,b)$, $(a',b')$. Let $a_1\le a_2$ be the ordered values of $a,a'$ and $b_1\le b_2$ those of $b,b'$; $Q:=(a_2,b_1)$, $s:=a_2-a_1$, $r:=b_2-b_1$. If both $(a,b)$ and $(a',b')$ are left by no bond, then there is no bond

* between $Q$ and $\mathbb R\setminus Q$: a point outside $Q=(a,b)\cap(a',b')$ is outside one of the two intervals, and $Q$ is inside both;
* between $(a_1,a_2)$ and $(-\infty,a_1)$: the interval that begins at $a_1$ contains $(a_1,a_2)$ and does not meet $(-\infty,a_1)$;
* between $(b_1,b_2)$ and $(b_2,\infty)$, for the same reason.

These three sets of pairs are disjoint. By (4.1) the probability is at most $g(|Q|)^2g(s)g(r)\le g(R)^2g(s)g(r)$, as $|Q|\ge2R$. Now $\mathcal N^2$ is a sum over two pairs of cuts, in which $a,a'$ may be equal or different, and likewise $b,b'$. With $\iint_{[-2R,-R]^2}g(|a-a'|)\,da\,da'\le2R\int_0^Rg\le2C_2R^2g(R)$ we get

$$\mathbb E\mathcal N^2\le\gamma^4g(R)^2\bigl(2C_2R^2g(R)\bigr)^2+2\gamma^3R\,g(R)^2\cdot2C_2R^2g(R)+\gamma^2R^2g(R)^2=4C_2^2y^4+4C_2y^3+y^2\le9C_2^2y^4 .$$

So $\mathbb P(\mathcal N\ge1)\ge(\mathbb E\mathcal N)^2/\mathbb E\mathcal N^2\ge\frac1{9C_2^6}=:c_0$. $\square$

**Lemma 4.3 (long connections).** There are $c_3,C_3>0$, depending on $\alpha$ and $K$, such that for all $\gamma\in(0,1]$ and $r\ge1$

$$\mathbb P\bigl(\mathcal C(0)\not\subset[-rT_*,rT_*]\bigr)\le u(r):=C_3\exp\bigl(-c_3\sqrt{\log r}\bigr).$$

*Proof.* Let $R_1:=T_*$ and $R_{k+1}:=2^{k+3}R_k$, so $R_n=2^{\frac{n(n-1)}2+3(n-1)}T_*\le2^{2n^2}T_*$. Consider for $k\ge1$ the events

* $E_k$: there are cuts $a\in[-2R_k,-R_k]$, $b\in[R_k,2R_k]$ such that no bond joins $(a,b)$ to $[-R_{k+1},R_{k+1}]\setminus(a,b)$;
* $F_k$: some bond joins $[-2R_k,2R_k]$ to $\mathbb R\setminus[-R_{k+1},R_{k+1}]$.

By Lemma 4.2 $\mathbb P(E_k)\ge c_0$. The event $E_k$ is determined by the cuts in $\{R_k\le|t|\le2R_k\}$ and by the bonds that have both ends in $[-R_{k+1},R_{k+1}]$ but not both ends in $[-R_k,R_k]$ (one end lies outside $(a,b)\supset[-R_k,R_k]$). For different $k$ these sets of cuts and bonds are disjoint, so $E_1,E_2,\dots$ are independent. Moreover

$$\mathbb P(F_k)\le\alpha\cdot4R_k\cdot2k_1(R_{k+1}-2R_k)\le\frac{8C_KR_k}{R_{k+1}-2R_k}=\frac{8C_K}{2^{k+3}-2}\le\frac43C_K2^{-k}.$$

If $E_k$ occurs and $F_k$ does not, no bond leaves $(a,b)$, and $a$, $b$ are cuts; so $\mathcal C(0)\subset[a,b]\subset[-2R_k,2R_k]$. Hence

$$\mathbb P\bigl(\mathcal C(0)\not\subset[-2R_n,2R_n]\bigr)\le\mathbb P\Bigl(\bigcap_{n/2<k\le n}E_k^c\Bigr)+\sum_{k>n/2}\mathbb P(F_k)\le(1-c_0)^{n/2}+\frac83C_K2^{-n/2}.$$

For $r\ge8$ let $n\ge1$ be the largest integer with $2\cdot2^{2n^2}\le r$. Then $2R_n\le rT_*$ and $n+1>\sqrt{\frac12\log_2(r/2)}$, which gives the claim for $r\ge8$; for $r<8$ enlarge $C_3$. $\square$

## 5. Upper bound

**Lemma 5.1 (finite-volume inequality).** Let $x\in(0,T)$, $L>0$ and $\Lambda=(x-L,x+L)\cap(0,T)$. Then $\mathbb E|\mathcal C_T(x)|\le2L+\varphi\,X_T$ with

$$\varphi=\mathbb P\bigl(x-L\in\overline{\mathcal C_\Lambda(x)}\bigr)+\mathbb P\bigl(x+L\in\overline{\mathcal C_\Lambda(x)}\bigr)+\alpha\int_\Lambda dz\;\mathbb P(z\in\mathcal C_\Lambda(x))\int_{\mathbb R\setminus(x-L,x+L)}K(|z-y|)\,dy .$$

(If $x-L\le0$ or $x+L\ge T$, the corresponding probability can be omitted.)

*Proof.* *Finite graphs.* Let $\mathcal V$ be a finite set with independent random edges, $p_e$ the probability that the edge $e$ is present, $\mathcal V'\subset\mathcal V$, $v\in\mathcal V'$. Let $\mathcal C(v)$ be the cluster of $v$ and $\mathcal C'(v)$ its cluster in the graph restricted to $\mathcal V'$. The event $\{\mathcal C'(v)=A\}$ depends only on edges inside $\mathcal V'$ with at least one end in $A$. Given this event, the edges between $A$ and $\mathcal V\setminus\mathcal V'$ and the edges inside $\mathcal V\setminus A$ keep their law and are independent, and $\mathcal C(v)$ is the union of $A$ and of the clusters in $\mathcal V\setminus A$ of those $w\in\mathcal V\setminus\mathcal V'$ that are joined to $A$. A cluster in $\mathcal V\setminus A$ is not larger than the one in $\mathcal V$. So

$$\mathbb E|\mathcal C(v)|\le|\mathcal V'|+\sum_{e=\{z,w\}:\,z\in\mathcal V',\,w\notin\mathcal V'}\mathbb P(z\in\mathcal C'(v))\,p_e\,\mathbb E|\mathcal C(w)| . \tag{5.1}$$

*Continuum.* Divide $(0,T)$ into cells $c_j$ of length $1/n$ (the last one may be shorter). The cells are the vertices; there is an edge between $c_j$ and $c_{j+1}$ if there is no cut between their midpoints, and for $i<j$ a second kind of edge between $c_i$ and $c_j$ if there is a bond with ends in $c_i$ and $c_j$, which has probability $\le\alpha\int_{c_i}\int_{c_j}K$. All these edges are independent. Almost surely the cuts, the ends of the bonds in $(0,T)$ and finitely many given points are distinct, so for large $n$ they lie in cells that are different and not adjacent, and then the connections between given points in the graph and in the continuum model agree, in $(0,T)$ and in $\Lambda$. Multiply (5.1) by $1/n$ and let $n\to\infty$. By dominated convergence $\frac1n\mathbb E|\mathcal C(\cdot)|$ converges to $\mathbb E|\mathcal C_T(\cdot)|\le X_T$ at every given point, the edges between neighbouring cells at the ends of $\Lambda$ give the first two terms of $\varphi$, and the edges of the second kind give the third one, because $K(|z-y|)$ is integrable over $z\in\Lambda$, $y\in(0,T)\setminus\Lambda$. $\square$

**Proposition 5.2.** For every $\eta\in(0,1]$ there is $\gamma_0>0$, depending on $\alpha,K,\eta$, such that $X_T\le4\,T_*(\gamma)^{1+\eta}$ for all $\gamma\le\gamma_0$ and all $T>0$.

*Proof.* Let $L:=T_*^{1+\eta}$, $R:=\frac{L}{32C_K}\le\frac L2$ and $u:=u(R/T_*)$; assume $R\ge T_*$, which holds for small $\gamma$ because $T_*\ge1/\gamma$. We bound $\varphi$ in Lemma 5.1. Clusters in $\Lambda$ are contained in clusters in $\mathbb R$, and the model on $\mathbb R$ is translation invariant. So by Lemma 4.3 the first two terms are at most $u$ each, and $\mathbb P(z\in\mathcal C_\Lambda(x))\le u$ for $|z-x|>R$. The inner integral in the third term is $k_1(L+z-x)+k_1(L-z+x)$. For $|z-x|\le R$ it is at most $2k_1(L/2)\le4C_K/L$. Over all of $\Lambda$ its integral is at most $2\mathcal G(2L)$. Hence

$$\varphi\le2u+\alpha\cdot2R\cdot\frac{4C_K}L+2\alpha u\,\mathcal G(2L)\le\frac14+2u\bigl(1+\mathcal G(2L)\bigr).$$

Now $\mathcal G(2L)\le k_1(0)+C_K\log(2L)\le C(1+\log T_*)$, while $R/T_*=T_*^\eta/(32C_K)$ gives $u\le C_3\exp\bigl(-c_3\sqrt{\eta\log T_*-\log(32C_K)}\bigr)$. As $\gamma\to0$, $T_*\to\infty$ and $u\,(1+\mathcal G(2L))\to0$. So there is $\gamma_0$ such that $\varphi\le\frac12$ for $\gamma\le\gamma_0$, for all $x$ and $T$. Lemma 5.1 gives $X_T\le2L+\frac12X_T$, and $X_T\le T<\infty$, so $X_T\le4L$. $\square$

**Proof of Theorem 1.** The lower bound was proved at the end of Section 2. By Lemma 3.2 and Proposition 5.2, for $\gamma=\Delta/2\le\gamma_0$,

$$m(h)\le8\,T_*(\gamma)^{1+\eta}\,h\quad(h>0),\qquad\overline\chi_0\le8\,T_*(\gamma)^{1+\eta}, \tag{5.2}$$

and by (4.2) the right-hand side is at most $C\,\Delta^{-(\frac1{1-\alpha}+\eta)(1+\eta)}$ for small $\Delta$. Since $\eta>0$ is arbitrary, this is the upper bound in (0.2). Taking logarithms in (0.2), dividing by $\log(1/\Delta)$ and letting first $\Delta\to0$ and then $\eta\to0$ gives the limits. $\blacksquare$

## 6. Remarks

1. *Normalisation.* The coefficient of the action is $\frac\alpha4$ (Section 1). Reversing an interval of length $s$ inside a long ordered path costs $\alpha\cdot2\mathcal G(s)$, which is $2\alpha\log(1+\omega_cs)$ for the exponential cutoff; in the proof this appears as $g(s)^2$ in Section 4. The number $1-\alpha$ enters the lower bound through $\sum_{u\le B}u^{-\alpha}\sim B^{1-\alpha}/(1-\alpha)$ and the upper bound through $R\,g(R)\approx R^{1-\alpha}$. Both need $\alpha<1$.
2. *Order of limits.* All estimates on $m(h)/h$ are for fixed $\Delta$ and $h\downarrow0$ (the upper bound holds for all $h>0$); $\Delta\to0$ is taken last, for fixed $\alpha$.
3. *What is used.* Griffiths' inequalities for finite ferromagnetic Ising models, Harris' inequality, the Feynman–Kac formula, elementary facts on Poisson processes. The noninteracting-blip approximation, bosonisation, the Bethe ansatz and the mapping to the resonant-level model are not used. Neither is any result on the critical point or on the KMS ground states, in particular not the finiteness of $\overline\chi_0$ for fixed $\Delta$.
4. *By-product.* Lemma 1.2 and Proposition 2.2 give $\langle S_xS_y\rangle_{T,0}\ge\frac12$ for $|x-y|\le\Delta^{-\frac1{1-\alpha}+\eta}$, all small $\Delta$ and all $T$ large enough: the path is ordered on time scales below $\Delta^{-1/(1-\alpha)+\eta}$, uniformly in the length of the time interval.
5. *Not proved.* The prefactor: whether $\Delta_r\overline\chi_0$ and $\Delta_r\underline\chi_0$ stay bounded away from $0$ and $\infty$ or converge as $\Delta/\omega_c\to0$ (Milestone 4(a)).

## References

1. D. Bhattacharya, *Universal critical jump for inverse-square Ising ferromagnets*, arXiv:2610.36131v1 (2026). Used: Supplemental Material Sec. S6.1 (path representation of $H(h)$, Eqs. (S6.6)–(S6.7), stated there for $1,u^{-1/2}\in L^2(\mu)$) and Sec. S6.4 (random-cluster representation). Short proofs are given in Lemmas 1.1 and 3.1.
2. Physics Commons, problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5815.
