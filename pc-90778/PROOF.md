# The free energy of the classical kagome Heisenberg antiferromagnet at low temperature: the exponent 11/12

## 1. Setting and result

Notation as in the problem (proposal #5777): the kagome torus $\Lambda_L$ has the sites $(x,y,k)$, $(x,y)\in(\mathbb Z/L\mathbb Z)^2$, $k\in\{0,1,2\}$, $N_L=3L^2$, and the triangles $\triangle_{x,y}=\{(x,y,0),(x,y,1),(x,y,2)\}$, $\nabla_{x,y}=\{(x,y,0),(x-1,y,1),(x,y-1,2)\}$. The spins $\mathbf S_i$ are unit vectors in $\mathbb R^3$, $\sigma$ is the uniform probability measure on the sphere, $H_L=\frac J2\sum_t|\mathbf S_t|^2-JN_L$ with $\mathbf S_t=\sum_{i\in t}\mathbf S_i$. With $\varepsilon:=(\beta J)^{-1/2}$

$$g_L(\beta)=-\frac1{N_L}\ln Z_L(\beta)+\beta J=-\frac1{N_L}\ln\mathcal W_L(\varepsilon),\qquad\mathcal W_L(\varepsilon):=\int\prod_id\sigma(\mathbf S_i)\prod_te^{-|\mathbf S_t|^2/(2\varepsilon^2)} . \tag{1.1}$$

> **Theorem 1.** There is a constant $C$ such that for all $L\ge2$ and $\beta J\ge1$
> $$\Bigl(\frac{11}{12}-\frac7{12L}\Bigr)\ln(\beta J)-C\ \le\ g_L(\beta)\ \le\ \frac{11}{12}\ln(\beta J)+C .$$

The upper bound is known from the text of the problem; Section 4 contains a shorter proof. The lower bound is new; it contains Milestone 1. In the thermodynamic limit the free energy per spin is $-J+\frac{11}{12}T\ln(J/T)+O(T)$.

> **Corollary 2.** (a) There are constants $0<c_-<c_+$ and $\beta_0$ such that for $\beta\ge\beta_0$
> $$c_-\,T\le\liminf_{L\to\infty}\frac{\langle H_L\rangle_{L,\beta}-E_0}{N_L}\le\limsup_{L\to\infty}\frac{\langle H_L\rangle_{L,\beta}-E_0}{N_L}\le c_+\,T .$$
> (b) The logarithmic average of the heat capacity tends to $11/12$: with $\beta_1=1/J$,
> $$\lim_{\beta\to\infty}\liminf_{L\to\infty}\frac1{\ln(\beta/\beta_1)}\int_{\beta_1}^\beta c_L(s)\,\frac{ds}s=\lim_{\beta\to\infty}\limsup_{L\to\infty}\frac1{\ln(\beta/\beta_1)}\int_{\beta_1}^\beta c_L(s)\,\frac{ds}s=\frac{11}{12} .$$

Statement (b) is the Task with the pointwise limit $\beta\to\infty$ replaced by the limit of averages over $\ln\beta$. **The pointwise limit (the Task itself) and Milestone 2 are not proved here.**

**Idea.** On an up triangle the three spins form, up to $O(\varepsilon)$, a planar $120^\circ$ star; this costs $\varepsilon^3$. We add the up triangles diagonal by diagonal. The down triangle that is closed by a new up triangle fixes the direction of its spin $0$ (cost $\varepsilon^2$) and leaves one free angle $\theta$, the rotation about this spin. In addition it imposes one condition on the angles of two neighbouring up triangles of the previous diagonal, $f(\theta,\theta')=O(\varepsilon)$. Generically this would cost a factor $\varepsilon$. But the zero set of $f$ can have crossing points, near which the condition is $|ss'|\lesssim\varepsilon$; this happens for coplanar neighbours. We show that the integral operator with the kernel $1_{\{|f|\le R\}}$ has norm at most $CR^{1/2}$ on $L^2(0,2\pi)$, *uniformly in the directions of the spins that are already fixed*. So the conditions of a whole diagonal cost at most $(C\varepsilon^{1/2})^L$, and the total is $\varepsilon^{3+2+1/2}$ per up triangle, that is $\varepsilon^{2\cdot11/12}$ per spin.

**Conventions.** $C,c>0$ are absolute constants that may change from line to line.

## 2. Three lemmas

For a unit vector $n$ choose an orthonormal basis $\tau^1,\tau^2$ of $n^\perp$ and put for $\theta\in[0,2\pi)$

$$a_n(\theta):=-\tfrac12n+\tfrac{\sqrt3}2(\cos\theta\,\tau^1+\sin\theta\,\tau^2),\qquad b_n(\theta):=-n-a_n(\theta)=-\tfrac12n-\tfrac{\sqrt3}2(\cos\theta\,\tau^1+\sin\theta\,\tau^2).$$

$(n,a_n(\theta),b_n(\theta))$ is a planar $120^\circ$ star of unit vectors, and all such stars with first vector $n$ are of this form.

**Lemma 1.** Let $n$ be a unit vector, $r>0$ and $M:=\{(a,b)\in\mathbb S^2\times\mathbb S^2:|n+a+b|\le r\}$. For $(a,b)\in M$ let $\theta=\theta(a)$ be the azimuth of $a$ about $n$ (with respect to $\tau^1,\tau^2$). Then $|a-a_n(\theta)|\le Cr$ and $|b-b_n(\theta)|\le Cr$ on $M$, and the image of the measure $1_M\,\sigma\otimes\sigma$ under $(a,b)\mapsto\theta$ is at most $Cr^3\,d\theta$.

*Proof.* If $r\ge\frac1{10}$, the first two bounds hold with $C=20$, and the image of $\sigma\otimes\sigma$ is $\frac{d\theta}{2\pi}$. Let $r<\frac1{10}$. On $M$ we have $\bigl||n+a|-1\bigr|\le r$, and $|n+a|^2=2+2n\cdot a$ gives $n\cdot a=-\frac12+\mathsf h$ with $|\mathsf h|\le2r$. Hence $|a-a_n(\theta)|\le Cr$ and $|b-b_n(\theta)|\le|n+a+b|+|a-a_n(\theta)|\le Cr$. In the coordinates $(\mathsf h,\theta)$ of $a$ we have $d\sigma(a)=\frac1{4\pi}d\mathsf h\,d\theta$, and for given $a$ the vector $b$ lies in the ball of radius $r$ around $-n-a$, whose intersection with the sphere has $\sigma$-measure at most $r^2$ (it is contained in a cap $\{b:|b-b_0|\le2r\}$ with $b_0\in\mathbb S^2$, or empty). $\square$

**Lemma 2.** For all real $\alpha$ and $\varrho>0$: $\bigl|\{\psi\in[0,2\pi]:|\cos\psi-\alpha|\le\varrho\}\bigr|\le C\min\bigl\{\varrho^{1/2},\ \varrho\,|1-\alpha^2|^{-1/2}\bigr\}$ (the second term is $\infty$ for $|\alpha|=1$).

*Proof.* Let $m$ be the measure of the set. As $\arccos$ is Hölder continuous with exponent $\frac12$, $m\le C\varrho^{1/2}$; and $m\le2\pi$. It remains to bound $m$ by the second term.

Let $|\alpha|<1$. If $\varrho\ge\frac14(1-\alpha^2)$, then $\varrho(1-\alpha^2)^{-1/2}\ge\frac12\varrho^{1/2}$ and we are done. If $\varrho<\frac14(1-\alpha^2)$, then on the set $\sin^2\psi=1-\alpha^2-(\cos\psi-\alpha)(\cos\psi+\alpha)\ge1-\alpha^2-2\varrho\ge\frac12(1-\alpha^2)$. The set consists of at most one interval in $[0,\pi]$ and one in $[\pi,2\pi]$; on each of them $\cos$ is monotone with a derivative of modulus at least $(\frac12(1-\alpha^2))^{1/2}$ and varies by at most $2\varrho$. So $m\le4\varrho\,(\frac12(1-\alpha^2))^{-1/2}$.

Let $|\alpha|>1$ and let the set be nonempty. Then $|\alpha|-1\le\varrho$, so $\alpha^2-1\le\varrho(\varrho+2)$ and $\varrho(\alpha^2-1)^{-1/2}\ge(\varrho/(\varrho+2))^{1/2}\ge3^{-1/2}\min\{\varrho^{1/2},1\}\ge c\,m$. $\square$

For unit vectors $n,n'$ and $R>0$ let

$$f(\theta,\theta'):=a_n(\theta)\cdot b_{n'}(\theta')+\tfrac12,\qquad(\mathcal T_{n,n',R}\,\psi)(\theta):=\int_0^{2\pi}1_{\{|f(\theta,\theta')|\le R\}}\psi(\theta')\,d\theta' .$$

**Lemma 3.** $\|\mathcal T_{n,n',R}\|_{L^2\to L^2}\le CR^{1/2}$ for all unit vectors $n,n'$ and all $R>0$.

*Proof.* Let $\omega\in[0,\pi]$ be the angle between $n$ and $n'$.

*Measure of the sections.* Put $u(\theta):=a_n(\theta)\cdot n'$, $u'(\theta'):=b_{n'}(\theta')\cdot n$. Splitting $a_n(\theta)$ and $b_{n'}(\theta')$ into the parts parallel and orthogonal to $n'$ we get

$$f(\theta,\theta')=\mathsf A+\mathsf B\cos(\theta'-\phi),\qquad\mathsf A=\tfrac12(1-u),\quad\mathsf B=\tfrac{\sqrt3}2\sqrt{1-u^2},\quad u=u(\theta),$$

with some $\phi=\phi(\theta)$. We have $\mathsf B^2-\mathsf A^2=\frac12(1-u)(1+2u)$. If $\mathsf B>0$, Lemma 2 with $\alpha=-\mathsf A/\mathsf B$ and $\varrho=R/\mathsf B$ gives

$$w(\theta):=\bigl|\{\theta':|f(\theta,\theta')|\le R\}\bigr|\le C\min\Bigl\{\Bigl(\frac R{\mathsf B}\Bigr)^{1/2},\ \frac R{|\mathsf D(\theta)|^{1/2}}\Bigr\},\qquad\mathsf D(\theta):=\tfrac12\bigl(1-u(\theta)\bigr)\bigl(1+2u(\theta)\bigr) . \tag{2.1}$$

If $\mathsf B=0$, then $u=1$ and $\mathsf D=0$, or $u=-1$, $f=1$ and $|\mathsf D|=1$; in both cases (2.1) is true (with the convention $R/0=\infty$ and $C\ge2\pi$). In the same way, for fixed $\theta'$, the measure $w'(\theta')$ of the set of the $\theta$ with $|f(\theta,\theta')|\le R$ satisfies (2.1) with $u'(\theta')$ in place of $u(\theta)$; the corresponding function is $\mathsf D'(\theta')=\frac12(1-u')(1+2u')$.

*Small angles.* If $\theta$ is measured from a suitable origin,

$$u(\theta)=-\tfrac12\cos\omega+\tfrac{\sqrt3}2\sin\omega\cos\theta ,$$

and the same formula holds for $u'(\theta')$. If $\omega\le\omega_0:=\frac\pi{12}$, then $|u|,|u'|\le\frac34$, so $\mathsf B\ge c$ and $w,w'\le CR^{1/2}$. By Schur's test $\|\mathcal T\|\le(\sup w)^{1/2}(\sup w')^{1/2}\le CR^{1/2}$.

*Large angles.* Let $\omega\ge\omega_0$. We claim that

$$\bigl|\{\theta:|\mathsf D(\theta)|\le s\}\bigr|\le Cs^{1/2}\qquad(s>0), \tag{2.2}$$

and the same for $\mathsf D'$. Take $\theta\in[-\pi,\pi]$. First,

$$1-u=\bigl[1-\cos(\omega-\tfrac{2\pi}3)\bigr]+\tfrac{\sqrt3}2\sin\omega\,(1-\cos\theta)\ge c\,\theta^2,$$

because the bracket is at least $c$ for $\omega\ge\frac{5\pi}6$, and $\sin\omega\ge c$ for $\omega_0\le\omega\le\frac{5\pi}6$. Second, $1+2u=1-\cos\omega+\sqrt3\sin\omega\cos\theta$. If $\omega\le\frac{2\pi}3$, this is $\sqrt3\sin\omega\,(\cos\theta-\cos\theta_1)$ with $\cos\theta_1=-\frac1{\sqrt3}\tan\frac\omega2\in[-1,0)$, $\theta_1\in(\frac\pi2,\pi]$, and $|\cos\theta-\cos\theta_1|=2\bigl|\sin\frac{\theta-\theta_1}2\sin\frac{\theta+\theta_1}2\bigr|\ge c\operatorname{dist}(\theta,\{\theta_1,-\theta_1\})^2$, where distances are taken modulo $2\pi$. If $\omega\ge\frac{2\pi}3$, then $1+2u=\bigl[1-2\cos(\omega-\frac\pi3)\bigr]+\sqrt3\sin\omega\,(1+\cos\theta)$; the bracket is nonnegative, and at least $1$ for $\omega\ge\frac{5\pi}6$, so $1+2u\ge c(\pi-|\theta|)^2$; put $\theta_1=\pi$ in this case. As $\theta_1\ge\frac\pi2$, at every $\theta$ at least one of the two factors $1-u$, $1+2u$ is at least $c$ in modulus. So $|\mathsf D(\theta)|\le s$ implies $|\theta|\le Cs^{1/2}$ or $\operatorname{dist}(\theta,\{\theta_1,-\theta_1\})\le Cs^{1/2}$, and (2.2) follows.

By (2.2) the function $q:=|\mathsf D'|^{-1/4}$ satisfies $|\{q>\lambda\}|\le C\lambda^{-2}$. Hence $\int_Fq\,d\theta'\le\int_0^\infty\min\{|F|,C\lambda^{-2}\}\,d\lambda\le C|F|^{1/2}$ for every measurable set $F$, and with (2.1)

$$\int_0^{2\pi}1_{\{|f(\theta,\theta')|\le R\}}\,|\mathsf D'(\theta')|^{-1/4}\,d\theta'\le C\,w(\theta)^{1/2}\le CR^{1/2}\,|\mathsf D(\theta)|^{-1/4}.$$

By symmetry $\int1_{\{|f(\theta,\theta')|\le R\}}|\mathsf D(\theta)|^{-1/4}d\theta\le CR^{1/2}|\mathsf D'(\theta')|^{-1/4}$. Schur's test with the weights $|\mathsf D|^{-1/4}$ and $|\mathsf D'|^{-1/4}$ gives $\|\mathcal T\|\le CR^{1/2}$. $\square$

## 3. The lower bound in Theorem 1

Let $0<\varepsilon\le1$. For $x\ge0$ we have $e^{-x^2/2}\le\sum_{k\ge1}e^{-(k-1)^2/2}1_{\{x\le k\}}$ (take the smallest integer $k\ge1$ with $x\le k$). So

$$\mathcal W_L(\varepsilon)\le\sum_{(k_t)}\prod_te^{-(k_t-1)^2/2}\;\mathcal V\bigl((k_t\varepsilon)_t\bigr),\qquad\mathcal V((r_t)_t):=\int\prod_id\sigma(\mathbf S_i)\prod_t1_{\{|\mathbf S_t|\le r_t\}}, \tag{3.1}$$

where $k_t$ runs through the positive integers for each of the $2L^2$ triangles. We estimate $\mathcal V$ for $r_t=k_t\varepsilon$.

For $n\in\mathbb Z/L\mathbb Z$ let $D_n:=\{(x,y)\in(\mathbb Z/L\mathbb Z)^2:x+y=n\}$. For $p=(x,y)$ write $S_k(p)=\mathbf S_{(x,y,k)}$, $r_p$ for the radius of $\triangle_p$ and $r'_p$ for that of $\nabla_p$; $e_1=(1,0)$, $e_2=(0,1)$. The triangle $\nabla_p$, $p\in D_n$, contains the spins $S_0(p)$, $S_1(p-e_1)$, $S_2(p-e_2)$, and $p-e_1,p-e_2\in D_{n-1}$. For an upper bound we drop the conditions of the triangles $\nabla_p$ with $p\in D_0$. We integrate over the spins of the diagonals $D_{L-1},D_{L-2},\dots,D_0$ in this order; in each diagonal first over $S_1,S_2$ and then over $S_0$.

*The spins $S_0$.* For unit vectors $a,b$ the set $\{S\in\mathbb S^2:|S+a+b|\le r'\}$ has $\sigma$-measure at most $r'^2$, and it is empty unless $\bigl||a+b|-1\bigr|\le r'$; the latter implies $|a\cdot b+\frac12|=\frac12\bigl||a+b|^2-1\bigr|\le\frac32r'$, because $|a+b|+1\le3$. Hence

$$\int d\sigma(S)\,1_{\{|S+a+b|\le r'\}}\le r'^2\,1_{\{|a\cdot b+\frac12|\le\frac32r'\}} . \tag{3.2}$$

*The spins $S_1,S_2$ of a diagonal.* Let $n$ be fixed, enumerate $D_n$ cyclically as $p_1,\dots,p_L$ with $p_{i+1}=p_i+e_1-e_2$ (indices modulo $L$), and let $q_i:=p_i+e_1=p_{i+1}+e_2\in D_{n+1}$. So $\nabla_{q_i}$ contains $S_1(p_i)$ and $S_2(p_{i+1})$. We claim that for all unit vectors $S_0(p_1),\dots,S_0(p_L)$

$$\int\prod_{i=1}^Ld\sigma(S_1(p_i))d\sigma(S_2(p_i))\,1_{\{|S_0(p_i)+S_1(p_i)+S_2(p_i)|\le r_{p_i}\}}\,1_{\{|S_1(p_i)\cdot S_2(p_{i+1})+\frac12|\le\frac32r'_{q_i}\}}\le(2\pi)^2\prod_{i=1}^LCr_{p_i}^3\prod_{i=2}^{L-1}C\rho_i^{1/2}, \tag{3.3}$$

where $\rho_i:=r_{p_i}+r_{p_{i+1}}+r'_{q_i}$. Indeed, let $\theta_i$ be the azimuth of $S_1(p_i)$ about $S_0(p_i)$, and write $a_i=a_{S_0(p_i)}$, $b_i=b_{S_0(p_i)}$. By Lemma 1, on the domain of integration $|S_1(p_i)-a_i(\theta_i)|\le Cr_{p_i}$ and $|S_2(p_{i+1})-b_{i+1}(\theta_{i+1})|\le Cr_{p_{i+1}}$, so the last indicator implies $|a_i(\theta_i)\cdot b_{i+1}(\theta_{i+1})+\frac12|\le C\rho_i$. This is a condition on $\theta_1,\dots,\theta_L$ only. By the second part of Lemma 1, applied to every $i$, the left-hand side of (3.3) is at most

$$\prod_iCr_{p_i}^3\int\prod_id\theta_i\prod_i1_{\{|a_i(\theta_i)\cdot b_{i+1}(\theta_{i+1})+\frac12|\le C\rho_i\}}=\prod_iCr_{p_i}^3\;\operatorname{Tr}(\mathcal T_1\mathcal T_2\cdots\mathcal T_L),\qquad\mathcal T_i:=\mathcal T_{S_0(p_i),S_0(p_{i+1}),C\rho_i}.$$

The trace is at most $\|\mathcal T_1\|_{\rm HS}\,\|\mathcal T_2\|\cdots\|\mathcal T_{L-1}\|\,\|\mathcal T_L\|_{\rm HS}$. The two Hilbert–Schmidt norms are at most $2\pi$, and Lemma 3 bounds the operator norms. This proves (3.3).

*Induction.* Integrate first over the spins of $D_{L-1}$. For $p\in D_{L-1}$ the integral over $S_1(p),S_2(p)$ is at most $Cr_p^3$ by Lemma 1, uniformly in $S_0(p)$; then (3.2) gives a factor $r'^2_p$ and the indicator of $|S_1(p-e_1)\cdot S_2(p-e_2)+\frac12|\le\frac32r'_p$. These indicators, for $p\in D_{L-1}$, are those in (3.3) for $n=L-2$. So the integral over $S_1,S_2$ on $D_{L-2}$ is bounded by (3.3), uniformly in the spins $S_0$ on $D_{L-2}$; the integral over the latter is bounded by (3.2), which produces the indicators for $n=L-3$; and so on. For $D_0$ there is no condition on $S_0$. In total

$$\mathcal V\le\prod_{p}Cr_p^3\prod_{p\notin D_0}r'^2_p\prod_{n=0}^{L-2}\Bigl[(2\pi)^2\prod_{i=2}^{L-1}C\rho_i^{1/2}\Bigr],$$

where $\rho_i$ refers to the diagonal $D_n$. With $r_t=k_t\varepsilon$ and $\rho_i\le3\varepsilon\,k_{p_i}k_{p_{i+1}}k'_{q_i}$ (as all $k\ge1$) the power of $\varepsilon$ is

$$3L^2+2(L^2-L)+\tfrac12(L-1)(L-2)\ge\tfrac{11}2L^2-\tfrac72L,$$

and every $k_t$ appears with a power of at most $4$. Since $\sum_ke^{-(k-1)^2/2}k^4<\infty$, (3.1) gives

$$\mathcal W_L(\varepsilon)\le C^{L^2}\,\varepsilon^{\frac{11}2L^2-\frac72L}\qquad(0<\varepsilon\le1).$$

With $\ln\frac1\varepsilon=\frac12\ln(\beta J)$ and $N_L=3L^2$ this is $g_L(\beta)\ge\bigl(\frac{11}{12}-\frac7{12L}\bigr)\ln(\beta J)-C$. $\blacksquare$

## 4. The upper bound in Theorem 1

The text of the problem gives a proof with Vaaler's theorem on sections of the cube. The following variant uses the same trial region and only the pigeonhole principle.

Let $0<\varepsilon\le1$ and $\delta:=\varepsilon^{1/2}\ge\varepsilon$. Near the coplanar state in which the spins of sublattice $k$ have the angle $\alpha_k=2\pi k/3$ write

$$\mathbf S_i=\bigl(\sqrt{1-z_i^2}\cos(\alpha_i+\varphi_i),\sqrt{1-z_i^2}\sin(\alpha_i+\varphi_i),z_i\bigr),\qquad d\sigma=\tfrac1{4\pi}d\varphi\,dz .$$

Let $z=(z_i)\in\mathbb R^{N_L}$ and let $Bz\in\mathbb R^{2L^2}$ be the vector of its triangle sums. We restrict the integral in (1.1) to the set

$$|\varphi_i|\le\varepsilon\ \text{ for all }i,\qquad z\in Q:=\{z:\ |z_i|\le\delta\ \text{ for all }i,\ |(Bz)_t|\le\varepsilon\ \text{ for all }t\}.$$

There the component of $\mathbf S_t$ orthogonal to the plane is at most $\varepsilon$, and the component in the plane is at most $\sum_{i\in t}(1-\sqrt{1-z_i^2}+|\varphi_i|)\le3(\delta^2+\varepsilon)=6\varepsilon$. So $|\mathbf S_t|^2\le37\varepsilon^2$, and the integrand is at least $e^{-37L^2}$.

*Volume of $Q$.* The map $B$ sends the cube $[0,\delta]^{N_L}$ into $[0,3\delta]^{2L^2}$. We cover the latter by at most $(3\delta/\varepsilon+1)^{2L^2}\le(4\delta/\varepsilon)^{2L^2}$ cubes of side $\varepsilon$. For one of them, the preimage $P$ in $[0,\delta]^{N_L}$ has the volume $|P|\ge\delta^{3L^2}(4\delta/\varepsilon)^{-2L^2}$. For a fixed $z^0\in P$ we have $P-z^0\subset Q$. Hence $|Q|\ge4^{-2L^2}\delta^{L^2}\varepsilon^{2L^2}$.

Together $\mathcal W_L(\varepsilon)\ge e^{-37L^2}\bigl(\frac{2\varepsilon}{4\pi}\bigr)^{3L^2}4^{-2L^2}\varepsilon^{\frac52L^2}\ge c^{L^2}\varepsilon^{\frac{11}2L^2}$, that is $g_L(\beta)\le\frac{11}{12}\ln(\beta J)+C$. $\blacksquare$

## 5. Proof of Corollary 2

$g_L$ is concave in $\beta$. Put $\mathsf e_L(\beta):=\beta g_L'(\beta)=\beta(\langle H_L\rangle_{L,\beta}-E_0)/N_L\ge0$.

(a) By concavity, for $\lambda>1$

$$\frac{g_L(\lambda\beta)-g_L(\beta)}{\lambda-1}\le\mathsf e_L(\beta)\le\frac{g_L(\beta)-g_L(\beta/\lambda)}{1-1/\lambda},$$

the right inequality for $\beta J\ge\lambda$. By Theorem 1 the numerators are between $\frac{11}{12}\ln\lambda-2C-o(1)$ and $\frac{11}{12}\ln\lambda+2C+o(1)$ as $L\to\infty$. Take $\lambda$ with $\frac{11}{12}\ln\lambda\ge2C+1$ and $\beta_0=\lambda/J$.

(b) Since $c_L(s)=-s^2g_L''(s)$, integration by parts gives

$$\int_{\beta_1}^\beta c_L(s)\frac{ds}s=-\int_{\beta_1}^\beta s\,g_L''(s)\,ds=-\mathsf e_L(\beta)+\mathsf e_L(\beta_1)+g_L(\beta)-g_L(\beta_1).$$

As $0\le H_L-E_0\le\frac J2\cdot2L^2\cdot9=3JN_L$, we have $0\le\mathsf e_L(\beta_1)\le3$ and $0\le g_L(\beta_1)\le3$. With (a) and Theorem 1 the right-hand side is $\frac{11}{12}\ln(\beta/\beta_1)+O(1)$ for $\beta\ge\beta_0$ and $L\ge L_0(\beta)$, with a constant that does not depend on $\beta$. $\blacksquare$

## 6. Remarks

1. *Where 11/12 comes from.* The norm $CR^{1/2}$ in Lemma 3 is of the right order when the zero set of $f$ has a crossing. This happens if $n$ and $n'$ form an angle of $0$ or $120^\circ$, that is, for coplanar neighbours. For $n\cdot n'=-\frac12$ and half angles $x=\theta/2$, $y=\theta'/2$ (from suitable origins) $f=\frac32\sin x\sin y\,(\sin x\sin y+2\cos x\cos y)$. On the line $\sin x=0$ the condition $f=0$ holds for all $\theta'$; this is the exactly flat rotation of a two-colour loop (weather-vane mode). The estimate uses no expansion around coplanar states and controls all spin configurations at once.
2. *What is missing for the Task.* The pointwise limit of $c_L(\beta)$ needs control of the second derivative of $g_L$. Theorem 1 determines $g_L$ up to a bounded function of $\beta$ and therefore only averages of $c_L$ over long intervals of $\ln\beta$. The average in Corollary 2 (b) is taken before the limit $L\to\infty$; the latent heat of a possible first-order transition at positive temperature is part of it.

## References

1. Physics Commons, problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5777, and the sources quoted there. The trial region in Section 4 is taken from its section "Best known result".
