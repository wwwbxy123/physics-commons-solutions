# Kramers turnover: proof of the Mel'nikov–Meshkov escape-time formula

## 0. Setting and results

Let $(q,p)=(q_t,p_t)$ solve

$$dq=p\,dt,\qquad dp=(-U'(q)-\gamma p)\,dt+\sqrt{2\gamma\epsilon}\,dB ,\qquad H(q,p)=\tfrac12p^2+U(q), \tag{0.1}$$

where $U\in C^\infty(\mathbb R)$ satisfies the hypotheses of the problem:

1. $U'<0$ on $(-\infty,q_m)$, $U'>0$ on $(q_m,q_b)$, $U'(q_b)=0$, $\omega_0=\sqrt{U''(q_m)}>0$, $\omega_b=\sqrt{-U''(q_b)}>0$; $U_m:=U(q_m)$, $E_b:=U(q_b)$, $\Delta U:=E_b-U_m$;
2. $U'\le-c_1<0$ on $(-\infty,-R]$;
3. $\eta>0$ and $U'<0$ on $(q_b,q_b+\eta]$; $\tau^\epsilon_\eta=\inf\{t:q_t\ge q_b+\eta\}$.

$I:=I(E_b)=\oint p\,dq$ is the action of the separatrix loop. Throughout $\gamma=\gamma(\epsilon)$ with

$$\frac{\gamma(\epsilon)\,I}{\epsilon}\longrightarrow\delta\in(0,\infty)\qquad(\epsilon\downarrow0), \tag{0.2}$$

so $\gamma/\epsilon$ is bounded above and below for small $\epsilon$. For $\delta>0$ let

$$A(\delta)=\exp\Bigl(\frac1{2\pi}\int_{-\infty}^\infty\frac{\ln\bigl(1-e^{-\delta(\lambda^2+1/4)}\bigr)}{\lambda^2+1/4}\,d\lambda\Bigr).$$

> **Theorem 1 (the Task).** Under hypotheses 1–3 and (0.2), $\mathbb E_{(q_m,0)}[\tau^\epsilon_\eta]<\infty$ for small $\epsilon$ and
> $$\lim_{\epsilon\downarrow0}e^{-\Delta U/\epsilon}\,\mathbb E_{(q_m,0)}[\tau^\epsilon_\eta]=\frac{2\pi}{\omega_0A(\delta)} .$$

> **Theorem 2 (symmetric double well, Milestone 3).** Let $U$, $r$ and $\tau^\epsilon_r$ be as in Milestone 3 of the problem. Under (0.2), with $I$ the action of one lobe,
> $$\lim_{\epsilon\downarrow0}e^{-\Delta U/\epsilon}\,\mathbb E_{(-q_m,0)}[\tau^\epsilon_r]=\frac{2\pi}{\omega_0}\,\frac{A(2\delta)}{A(\delta)^2}.$$

**Idea.** For the stationary process an exact renewal identity expresses the mean exit time as (Gibbs mass of the well)/(rate of transitions). The rate is the flux through a layer of width $\sqrt\epsilon$ at the barrier, in which the past of the path enters through a hitting probability (time reversal). Near the barrier the energy, measured in units of $\epsilon$ from $E_b$, performs in the limit a random walk with steps $N(-\delta,2\delta)$, one step per loop. This gives

$$\text{rate}\sim\frac{\omega_0}{2\pi}e^{-\Delta U/\epsilon}\int_0^\infty e^{-x}\,\mathbb P\bigl(x+S_n<0\ \forall n\ge1\bigr)\,dx ,$$

and the integral equals $\mathbb P(S_n<0\ \forall n\ge1)^2=A(\delta)$ by the Wiener–Hopf factorisation. So the depopulation factor is the square of the probability that the energy walk never rises above its starting point.

**Conventions.** $x=(q,p)$ denotes points of the phase space, $X_t=(q_t,p_t)$, $x_m:=(q_m,0)$, $x_b:=(q_b,0)$, $R(q,p):=(q,-p)$. $\tau_F$ is the hitting time of a closed set $F$. $C,c>0$ are constants that do not depend on $\epsilon$ or on starting points and may change from line to line. "With probability $\to1$" refers to $\epsilon\downarrow0$. $a:=\Delta U/8$.

$$A_\star:=\{q<q_b,\ H\le U_m+a\}\ (\text{compact}),\qquad B_\star:=\{q\ge q_b+\eta\},\qquad u(x):=\mathbb E_x[\tau_{B_\star}],$$

so that $u(x)=\mathbb E_x[\tau^\epsilon_\eta]$.

## 1. Preliminaries

**1.1 Extension of $U$.** $\tau^\epsilon_\eta$ depends only on $U$ on $(-\infty,q_b+\eta]$. We change $U$ on $(q_b+\eta,\infty)$ such that it stays smooth and $U'\ge1$ for all large $q$. Then $U\to\infty$ at least linearly at both ends, the sublevel sets of $H$ are compact, (0.1) has a global solution, and with $\beta=1/\epsilon$

$$\pi(dx)=Z^{-1}e^{-H(x)/\epsilon}dq\,dp$$

is a probability measure. $U_*:=\min U>-\infty$.

**1.2 Stationarity and time reversal.** The generator is $\mathcal L=p\partial_q-U'\partial_p+\gamma(\epsilon\partial_p^2-p\partial_p)$. Its adjoint in $L^2(\pi)$ is $-p\partial_q+U'\partial_p+\gamma(\epsilon\partial_p^2-p\partial_p)$, that is $f\mapsto(\mathcal L(f\circ R))\circ R$. So $\pi$ is invariant, and for the stationary process $(X_t)_{t\in\mathbb R}$ with $X_0\sim\pi$ the process $(RX_{-t})_{t\in\mathbb R}$ has the same law.

**1.3 Energy.** Put $V_t:=\int_0^tp_s^2\,ds$ and $M_t:=\sqrt{2\gamma\epsilon}\int_0^tp_s\,dB_s$. By Itô's formula

$$H(X_t)=H(X_0)-\gamma V_t+\gamma\epsilon t+M_t,\qquad\langle M\rangle_t=2\gamma\epsilon V_t . \tag{1.1}$$

For $\vartheta\in\mathbb R$ the positive local martingale $\exp\{\vartheta M_t/\epsilon-\vartheta^2\gamma V_t/\epsilon\}$ equals

$$\exp\Bigl\{\frac{\vartheta(H(X_t)-H(X_0))}\epsilon+\vartheta(1-\vartheta)\frac\gamma\epsilon V_t-\vartheta\gamma t\Bigr\}, \tag{1.2}$$

and it is a supermartingale. With $\vartheta=1$: for every stopping time $\varsigma$, $h>0$, $t>0$

$$\mathbb P_x\bigl(\varsigma\le t,\ H(X_\varsigma)-H(x)\ge h\bigr)\le e^{-h/\epsilon+\gamma t}. \tag{1.3}$$

**1.4 Small noise.** Let $\Phi_t$ be the flow of $\dot q=p,\ \dot p=-U'(q)$. For a compact set $\mathcal K$, $T<\infty$ and $\varrho>0$

$$\sup_{x\in\mathcal K}\mathbb P_x\Bigl(\sup_{t\le T}|X_t-\Phi_t(x)|>\varrho\Bigr)\le Ce^{-c/\epsilon^2}. \tag{1.4}$$

Indeed the flow stays in a compact set, and Gronwall's inequality bounds the difference by $C(\gamma+\sqrt{2\gamma\epsilon}\sup_{t\le T}|B_t|)$ as long as it is at most $1$; recall $\gamma\epsilon\le C\epsilon^2$.

**1.5 Coordinates at the barrier.** On $(q_m,q_b+\eta]$ let $m(q):=\operatorname{sgn}(q-q_b)\sqrt{2(E_b-U(q))}$. By hypotheses 1 and 3 $U<E_b$ on this interval except at $q_b$, $m$ is smooth, $m(q_b)=0$, $m'(q_b)=\omega_b$ and $mm'=-U'$; so $m'>0$. Put $\varphi_\pm:=p\pm m(q)$. Then

$$H-E_b=\tfrac12p^2-\tfrac12m^2=\tfrac12\varphi_+\varphi_-, \tag{1.5}$$

$$d\varphi_\pm=\bigl(\pm m'(q)\varphi_\pm-\gamma p\bigr)dt+\sqrt{2\gamma\epsilon}\,dB . \tag{1.6}$$

Fix $r_0\in(0,\frac12(q_b-q_m))$ and $0<\lambda_0\le\lambda_1$ with $\lambda_0\le m'\le\lambda_1$ on $[q_b-r_0,q_b+\eta]$. As long as $q$ stays in this interval, put $\Lambda_t=\int_0^tm'(q_s)ds\in[\lambda_0t,\lambda_1t]$; then

$$\varphi_+(t)=e^{\Lambda_t}\bigl(\varphi_+(0)+N_t-f_t\bigr),\qquad N_t=\sqrt{2\gamma\epsilon}\int_0^te^{-\Lambda_s}dB_s,\quad f_t=\gamma\int_0^te^{-\Lambda_s}p_s\,ds. \tag{1.7}$$

We have $\langle N\rangle_\infty\le\gamma\epsilon/\lambda_0\le C\epsilon^2$, so $\mathbb P(\sup_t|N_t|\ge h\epsilon)\le2e^{-ch^2}$; $|f_t|\le C\epsilon\sup_{s\le t}|p_s|$ and, by the Cauchy–Schwarz inequality, $|f_t|\le C\epsilon V_t^{1/2}$. Similarly

$$\varphi_-(t)=e^{-\Lambda_t}\varphi_-(0)+g_t,\qquad\sup_{t\le K\log(1/\epsilon)}|g_t|\le C_K\,\epsilon\log(1/\epsilon)\,\bigl(1+\sup_{s\le t}|p_s|\bigr)\ \text{ with probability}\to1, \tag{1.8}$$

because $g_t=\int_0^te^{-(\Lambda_t-\Lambda_s)}(-\gamma p_sds+\sqrt{2\gamma\epsilon}dB_s)$ and integration by parts bounds the stochastic part by $2\sqrt{2\gamma\epsilon}\sup_{s\le t}|B_s|$.

**1.6 The scale $\sqrt\epsilon$.** If $q_0=q_b+\sqrt\epsilon\,y_\epsilon$, $p_0=\sqrt\epsilon\,z_\epsilon$ and $(y_\epsilon,z_\epsilon)\to(y,z)$, then for every $T$

$$\sup_{t\le T}\Bigl|\Bigl(\frac{q_t-q_b}{\sqrt\epsilon},\frac{p_t}{\sqrt\epsilon}\Bigr)-\ell_t(y,z)\Bigr|\to0\quad\text{in probability}, \tag{1.9}$$

where $\ell_t$ is the flow of $\dot y=z,\ \dot z=\omega_b^2y$. This follows from Gronwall's inequality, since the rescaled equation has the drift $(z,-\epsilon^{-1/2}U'(q_b+\sqrt\epsilon y)-\gamma z)\to(z,\omega_b^2y)$ locally uniformly and the noise coefficient $\sqrt{2\gamma}\to0$.

## 2. An exact renewal formula

For $x\in\mathbb R^2$ let $\psi(x):=\mathbb P_{Rx}(\tau_{A_\star}<\tau_{B_\star})$. Let $\mathcal S:=\{q_b<q<q_b+\sqrt\epsilon\}$ (with $\sqrt\epsilon<\eta$) and

$$\nu:=\frac1{\sqrt\epsilon}\int_{\mathcal S}p\,\psi(x)\,\pi(dx). \tag{2.1}$$

**Proposition 2.1.** Suppose $\sup_{A_\star}u<\infty$ and $\int_{\{q<q_b+\eta\}}u\,d\pi<\infty$. Then $\nu\cdot\inf_{A_\star}u\le\int\psi\,d\pi\le\nu\cdot\sup_{A_\star}u$.

*Proof.* Let $(X_t)_{t\in\mathbb R}$ be stationary. Let $\mathcal A_t$ be the event that the set among $A_\star,B_\star$ visited last at or before time $t$ is $A_\star$. Since $R(A_\star)=A_\star$ and $R(B_\star)=B_\star$, time reversal and the Markov property give $\mathbb P(\mathcal A_t\mid X_t)=\psi(X_t)$. By hypothesis $\mathbb P_x(\tau_{B_\star}<\infty)=1$ for $\pi$-almost every $x$, so by stationarity and time reversal $B_\star$ is almost surely visited before and after every time. As a function of $t$, $1_{\mathcal A_t}$ is switched on at times $\sigma_k$, at which $X$ enters $A_\star$, and off at times $\tau_k>\sigma_k$, at which $X$ enters $B_\star$. In a bounded time interval there are finitely many of these times, because $A_\star$ and $B_\star$ have a positive distance; those in $(0,\infty)$ are stopping times. Let $\mathcal N_T$ be the number of $k$ with $\tau_k\in(0,T]$.

*(i) $\mathbb E\mathcal N_1=\nu$.* Let $\Theta(q):=\min\{\max\{q-q_b,0\},\sqrt\epsilon\}$. Since $dq=p\,dt$, $\frac d{dt}\Theta(q_t)=p_t1\{X_t\in\mathcal S\}$ for almost every $t$ (the times with $q_t\in\{q_b,q_b+\sqrt\epsilon\}$ and $p_t\ne0$ are isolated). At $\sigma_k$ we have $q<q_b$ and at $\tau_k$ $q\ge q_b+\eta$, so $\int_{\sigma_k}^{\tau_k}p_t1\{X_t\in\mathcal S\}dt=\sqrt\epsilon$. Hence

$$\int_0^Tp_t\,1\{X_t\in\mathcal S\}\,1_{\mathcal A_t}\,dt=\sqrt\epsilon\,\mathcal N_T+\text{error},\qquad|\text{error}|\le2\sqrt\epsilon,$$

where the error comes from the at most two intervals $[\sigma_k,\tau_k)$ that contain $0$ or $T$; on each of them the integral over a part of the interval is an increment of $\Theta$. The expectation of the left side is $T\int_{\mathcal S}p\,\psi\,d\pi=T\sqrt\epsilon\,\nu$; note that $|p|$ is $\pi$-integrable. So $\mathbb E\mathcal N_T=\nu T+O(1)$, and by stationarity $\mathbb E\mathcal N_T=T\,\mathbb E\mathcal N_1$ for integers $T$.

*(ii)* Let $\mathcal N'_T$ be the number of $k$ with $\sigma_k\in(0,T]$; $|\mathcal N'_T-\mathcal N_T|\le1$. By the strong Markov property $\mathbb E[\tau_k-\sigma_k\mid\mathcal F_{\sigma_k}]=u(X_{\sigma_k})$ with $X_{\sigma_k}\in A_\star$. Hence $\mathbb E\sum_{k:\sigma_k\in(0,T]}(\tau_k-\sigma_k)$ lies between $\inf_{A_\star}u\cdot\mathbb E\mathcal N'_T$ and $\sup_{A_\star}u\cdot\mathbb E\mathcal N'_T$. This sum differs from $\int_0^T1_{\mathcal A_t}dt$ by at most the time from $0$ to the first visit of $B_\star$ on $\mathcal A_0$ plus the time from $T$ to the next visit of $B_\star$ on $\mathcal A_T$. On $\mathcal A_t$ we have $q_t<q_b+\eta$, so both have expectation at most $\int_{\{q<q_b+\eta\}}u\,d\pi<\infty$. Divide by $T$ and let $T\to\infty$. $\square$

The hypotheses of Proposition 2.1 are verified in Lemma 7.2.

## 3. Passing the barrier region

**Lemma 3.1.** Let $X_0=(q_b+\sqrt\epsilon y_\epsilon,\sqrt\epsilon z_\epsilon)$ with $(y_\epsilon,z_\epsilon)\to(y,z)$.

(a) If $y\ge0$ and $z>0$ (and $y_\epsilon\ge0$), then with probability $\to1$ the process hits $\{q=q_b+\eta\}$ before it returns to $\{q=q_b\}$.

(b) If $y\le0$, $z\le0$, $(y,z)\ne(0,0)$ (and $y_\epsilon\le0$), and $r\in(0,r_0]$, then with probability $\to1$ the process hits $\{q=q_b-r\}$ before it returns to $\{q=q_b\}$; the hitting time is at most $C\log(1/\epsilon)$, $p<0$ at this time, and $V\le Cr^2$ up to this time, with $C$ independent of $r$.

*Proof.* (b) Put $f:=z+\omega_by<0$; $\varphi_+(0)/\sqrt\epsilon\to f$. Let $P:=\sup|m|+1$, the supremum over $[q_b-r_0,q_b+\eta]$, and let $\varsigma$ be the first time $t>0$ with $q_t\in\{q_b-r,q_b\}$ or $|p_t|\ge P$. Up to $\varsigma$ we have $\sup|N|+\sup|f_t|\le\epsilon\log(1/\epsilon)$ with probability $\to1$, so by (1.7)

$$\varphi_+(t)=e^{\Lambda_t}\varphi_+(0)(1+o(1))\quad\text{uniformly in }t\le\varsigma. \tag{3.1}$$

By (1.8) $|\varphi_-(t)|\le C\sqrt\epsilon$ for $t\le\varsigma\wedge K\log(1/\epsilon)$; since $p=m+\varphi_-$, this gives $|p|<P$ in this time. Fix $T_1$ with $|f|e^{\lambda_0T_1}/2$ larger than the last constant $C$. Then for $T_1\le t\le\varsigma$: $\varphi_+(t)<-|\varphi_-(t)|$, so $m=\frac12(\varphi_+-\varphi_-)<0$ and $p=\frac12(\varphi_++\varphi_-)<0$. On $(0,T_1]$ the rescaled path is close to $\ell_t(y,z)$, whose first component is negative and decreasing for $t>0$; near $t=0$, if $y=0$, then $z<0$ and $q$ decreases. So the process does not return to $q_b$. As $|\varphi_+|\ge c\sqrt\epsilon e^{\lambda_0t}$ and $|\varphi_+|\le2|m|+|\varphi_-|$, we get $\varsigma\le\lambda_0^{-1}\log(1/\epsilon)$ for small $\epsilon$ (take $K=2/\lambda_0$ above), and at $\varsigma$ we have $q=q_b-r$, $p<0$. Also $|\varphi_+(\varsigma)|\le2|m(q_b-r)|+C\sqrt\epsilon\le Cr$ and, by (3.1), $|\varphi_+(t)|\le2e^{-\lambda_0(\varsigma-t)}|\varphi_+(\varsigma)|$. Hence $\int_0^\varsigma\varphi_+^2\le Cr^2$, $\int_0^\varsigma\varphi_-^2\le C\epsilon\log(1/\epsilon)$, and $V_\varsigma\le Cr^2$ for small $\epsilon$. Part (a) is the same with the signs reversed and $q_b+\eta$ in place of $q_b-r$. $\square$

**Lemma 3.2.** Let $r\in(0,r_0]$, $h<\infty$, and let $X_0=(q_b-r,p_0)$ with $p_0>0$ and $|H(X_0)-E_b|\le h\epsilon$. Let $\theta:=\inf\{t:p_t=0\text{ or }q_t=q_b\}$. For every $\varsigma>0$ there is $K$ such that, uniformly in such $X_0$, for small $\epsilon$ with probability at least $1-\varsigma$: $\theta\le K\log(1/\epsilon)$ and $V_\theta\le Cr^2$, with $C$ independent of $r,h,\varsigma$.

*Proof.* At time $0$, $\varphi_-(0)=p_0+|m(q_b-r)|>0$, which tends to $2|m(q_b-r)|\in[cr,Cr]$, and $\varphi_+(0)=2(H(X_0)-E_b)/\varphi_-(0)=O(\epsilon)$ by (1.5). Before $\theta$ we have $p>0$ and $m<0$, that is $|\varphi_+|<\varphi_-$, and $\theta$ is the first time at which $|\varphi_+|=\varphi_-$. Moreover $\dot q=p>0$, so $q\in[q_b-r,q_b)$, $|m|\le Cr$. By (1.8) $\varphi_-(t)\le e^{-\lambda_0t}\varphi_-(0)+C_K\epsilon\log(1/\epsilon)$ up to time $\theta':=\theta\wedge K\log(1/\epsilon)$ (note $0<p\le\varphi_-$, which gives the bound on $\sup|p|$). Hence

$$V_{\theta'}\le\int_0^{\theta'}\varphi_-^2\,dt\le Cr^2$$

for small $\epsilon$. Take $K:=2/\lambda_0$. It remains to show that $\theta<K\log(1/\epsilon)$ with probability at least $1-\varsigma$. All integrals below are stopped at $\theta'$. By (1.4) and the choice of $X_0$, on every fixed time interval $[0,T]$ the path is close to the orbit on the separatrix that starts at $(q_b-r,|m(q_b-r)|)$; let $p^0$ and $\Lambda^0$ be the functions $p$ and $\Lambda$ of this orbit, which are deterministic and do not depend on $\epsilon$; the orbit does not reach $q_b$, so $\theta>T$ with probability $\to1$. So $N_T/\epsilon-N^0_T/\epsilon\to0$ in probability, $N^0_T:=\sqrt{2\gamma\epsilon}\int_0^Te^{-\Lambda^0_s}dB_s$. $N^0_T/\epsilon$ is a centred Gaussian variable, independent of $X_0$, with variance between two positive constants for $T\ge1$ and small $\epsilon$. Further $\sup_{t\ge T}|N_t-N_T|\le C\epsilon e^{-\lambda_0T/2}$ with probability at least $1-\varsigma/4$ if $T$ is large, and $f_t/\epsilon$ is, up to $o(1)+Ce^{-\lambda_0T}$, equal to the deterministic number $\frac\delta I\int_0^Te^{-\Lambda^0_s}p^0_s\,ds$ for $T\le t\le\theta'$. The density of $N^0_T/\epsilon$ is bounded uniformly in $T\ge1$. So we can first choose $\varrho>0$ such that $N^0_T/\epsilon$ lies in any given interval of length $8\varrho$ with probability at most $\varsigma/8$, for every $T\ge1$, and then $T$ so large that the two errors are at most $\varrho$ each. This gives

$$\mathbb P\bigl(|\varphi_+(0)+N_t-f_t|\ge\varrho\epsilon\ \text{ for all }t\in[T,\theta']\bigr)\ge1-\varsigma/2$$

for small $\epsilon$. On this event $|\varphi_+(t)|\ge\varrho\epsilon e^{\lambda_0t}$ for $T\le t\le\theta'$, while $|\varphi_+|\le\varphi_-\le Cr$. So $\theta'\le\lambda_0^{-1}\log(Cr/(\varrho\epsilon))\vee T<K\log(1/\epsilon)$ for small $\epsilon$, that is $\theta=\theta'$. $\square$

## 4. One loop

For $x\in\mathbb R\setminus\{0\}$ and small $\epsilon$ let $\mathbf s_\epsilon(x)$ be the point with energy $E_b+\epsilon x$ given by

$$\mathbf s_\epsilon(x)=\bigl(q_b,-\sqrt{2\epsilon x}\,\bigr)\ (x>0),\qquad\mathbf s_\epsilon(x)=(q,0),\ q\in(q_m,q_b),\ U(q)=E_b+\epsilon x\ (x<0).$$

Let $\theta$ be the first time after the first passage through $\{q=q_m,p>0\}$ at which $p=0$ or $q=q_b$, and

$$x':=\bigl(H(X_\theta)-E_b\bigr)/\epsilon .$$

If $q_\theta=q_b$, then $x'>0$ (or $x'=0$) and $X_\theta=R\,\mathbf s_\epsilon(x')$; otherwise $p_\theta=0$, $q_\theta\in(q_m,q_b)$, $x'<0$ and $X_\theta=\mathbf s_\epsilon(x')$.

**Proposition 4.1.** Let $x_\epsilon\to x\ne0$. Under $\mathbb P_{\mathbf s_\epsilon(x_\epsilon)}$, with probability $\to1$ we have $\theta\le\log^2(1/\epsilon)$ and $\theta<\tau_{A_\star}\wedge\tau_{B_\star}$, and $x'$ converges in law to $x+\xi$, $\xi\sim N(-\delta,2\delta)$.

*Proof.* Let $r\in(0,r_0]$. The starting point satisfies the hypotheses of Lemma 3.1(b): $(y,z)=(0,-\sqrt{2x})$ for $x>0$ and $(-\sqrt{2|x|}/\omega_b,0)$ for $x<0$. So with probability $\to1$ the process reaches $\{q=q_b-r\}$ at a time $\sigma_1\le C\log(1/\epsilon)$ with $p<0$ and $V_{\sigma_1}\le Cr^2$. By (1.1) $(H(X_{\sigma_1})-E_b)/\epsilon$ is tight, so $X_{\sigma_1}\to(q_b-r,-|m(q_b-r)|)$. By (1.4) the process then follows the separatrix orbit from this point around the well to $(q_b-r,|m(q_b-r)|)$, which takes a finite time and is crossed transversally there. Let $\sigma_2$ be the time of this passage. Then $V_{\sigma_2}-V_{\sigma_1}\to I-2\int_{q_b-r}^{q_b}|m|\,dq=I-O(r^2)$ in probability, and by (1.1) $\sup_{t\le\sigma_2}|H(X_t)-E_b|/\epsilon$ is tight. By the strong Markov property and Lemma 3.2 (with $h$ large and $\varsigma$ small) $\theta-\sigma_2\le K\log(1/\epsilon)$ and $V_\theta-V_{\sigma_2}\le Cr^2$ up to a small probability. The definition of $\theta$ does not depend on $r$. Letting $\epsilon\to0$, then $h\to\infty$, $\varsigma\to0$ and $r\to0$ we get

$$V_\theta\to I,\qquad\gamma\,\theta\to0\qquad\text{in probability}.$$

The energy stays within $o(1)$ of $E_b$ up to time $\theta$ and $q\le q_b$, so $A_\star$ and $B_\star$ are not visited. Finally, by (1.1) and the Dambis–Dubins–Schwarz theorem there is a Brownian motion $W$ with

$$x'=x_\epsilon-\frac\gamma\epsilon V_\theta+\gamma\theta+\sqrt{\frac{2\gamma}\epsilon}\;W(V_\theta)\ \longrightarrow\ x-\delta+\sqrt{\frac{2\delta}I}\;W(I)\quad\text{in law},$$

because $W(V_\theta)-W(I)\to0$ in probability. $\square$

The proof uses the starting point only through Lemma 3.1(b). So the statement holds also if the process starts at $(q_b+\sqrt\epsilon y_\epsilon,\sqrt\epsilon z_\epsilon)$ with $(y_\epsilon,z_\epsilon)\to(y,z)$, $y_\epsilon,y\le0$, $z\le0$ and $x:=\frac12(z^2-\omega_b^2y^2)\ne0$.

## 5. No return from below

**Lemma 5.1.** There are $v_1,K_1,M_0,\epsilon_1>0$ such that for $\epsilon<\epsilon_1$ and every $x$ with $q<q_b$, $U_m+a\le H(x)\le E_b-M_0\epsilon$: with $\varsigma:=\inf\{t:H(X_t)\notin(U_m+a,E_b-M_0\epsilon)\}$ and $t_\epsilon:=K_1\log(1/\epsilon)$,

$$\mathbb P_x\bigl(V_{t_\epsilon}\ge v_1\ \text{or}\ \varsigma\le t_\epsilon\bigr)\ge\tfrac12 .$$

*Proof.* The set $\mathcal K:=\{q\le q_b-r_0,\ U_m+a\le H\le E_b\}$ is compact and contains no equilibrium of the flow $\Phi$, so $\int_0^1p(\Phi_t(x))^2dt$ has a positive minimum $2v_1$ on it. By (1.4) $\mathbb P_x(V_1\ge v_1)\to1$ uniformly on $\mathcal K$. Let now $q_b-r_0<q<q_b$ and $H(x)\le E_b-M_0\epsilon$. As $H<E_b$, $|p|<|m|$, so $\varphi_+(0)<0<\varphi_-(0)\le2|m|\le C$, and by (1.5) $|\varphi_+(0)|\ge2M_0\epsilon/C$. Until $\varsigma$ or the hitting time of $\{q=q_b-r_0\}$ the process stays in this region, $|p|\le C$, and by (1.7) with probability at least $\frac34$

$$|\varphi_+(t)|\ge e^{\lambda_0t}\Bigl(\frac{2M_0}C-C'\Bigr)\epsilon\ge\epsilon e^{\lambda_0t},$$

if $M_0$ is chosen large enough. Since $|\varphi_+|\le C$, the process leaves the region within time $C\log(1/\epsilon)$; it cannot leave through $q=q_b$, where $H\ge E_b$. So it leaves through $\varsigma$ or through $\{q=q_b-r_0\}$, that is through $\mathcal K$, and then the first case applies. $\square$

**Proposition 5.2.** For every $M\ge M_0$

$$\limsup_{\epsilon\downarrow0}\ \sup\bigl\{\mathbb P_x(\tau_{B_\star}<\tau_{A_\star}):q<q_b,\ H(x)\le E_b-M\epsilon\bigr\}\le e^{1-(M-M_0)/2}.$$

*Proof.* Let $x\notin A_\star$. To reach $B_\star$ the process must pass $\{q=q_b\}\subset\{H\ge E_b\}$, so $\{\tau_{B_\star}<\tau_{A_\star}\}\subset\{\varsigma<\infty,\ H(X_\varsigma)=E_b-M_0\epsilon\}=:\mathcal Q$. Let $\mathcal G$ be the event that $\frac\gamma{4\epsilon}V_t\ge\frac{\gamma t}2-1$ for all $t\le\varsigma$. On $\mathcal Q\cap\mathcal G$ the supermartingale (1.2) with $\vartheta=\frac12$ is at time $\varsigma$ at least $e^{(M-M_0)/2-1}$, so $\mathbb P_x(\mathcal Q\cap\mathcal G)\le e^{1-(M-M_0)/2}$. It remains to show $\mathbb P_x(\mathcal G^c)\to0$ uniformly. If $\mathcal G$ fails at time $t\le\varsigma$, then $t>2/\gamma\ge c/\epsilon$ and $V_t<2\epsilon t$. Divide time into windows of length $t_\epsilon$. By Lemma 5.1 and the Markov property, in each window that begins before $\varsigma$ the conditional probability that $V$ grows by at least $v_1$ or that $\varsigma$ occurs is at least $\frac12$. So the probability that $n t_\epsilon<\varsigma$ and that $V$ grows by $v_1$ in fewer than $n/4$ of the first $n$ windows is at most $\mathbb P(\mathrm{Bin}(n,\frac12)<\frac n4)\le e^{-n/8}$. Outside these events $V_t\ge(\frac n4-1)v_1\ge2\epsilon(n+1)t_\epsilon\ge2\epsilon t$ for $t\in[nt_\epsilon,(n+1)t_\epsilon)$, $t\le\varsigma$ (the $-1$ covers the case that the $n$-th window ends at $\varsigma$), if $\epsilon$ is small, since $\epsilon t_\epsilon\to0$ and $n\ge c/(\epsilon t_\epsilon)-1$. Hence $\mathbb P_x(\mathcal G^c)\le\sum_{n\ge c/(\epsilon t_\epsilon)-1}e^{-n/8}\to0$. $\square$

## 6. The transition rate

Let $\xi_1,\xi_2,\dots$ be independent with law $N(-\delta,2\delta)$, $S_n=\xi_1+\dots+\xi_n$, and

$$a_\infty(x):=\mathbb P(x+S_n<0\ \text{for all }n\ge1),\qquad x\in\mathbb R .$$

**Proposition 6.1.** If $x_\epsilon\to x>0$, then $\mathbb P_{\mathbf s_\epsilon(x_\epsilon)}(\tau_{A_\star}<\tau_{B_\star})\to a_\infty(x)$.

*Proof.* Follow the loops: $x_0=x_\epsilon$, and as long as $x_n<0$ the next loop starts at $\mathbf s_\epsilon(x_n)$ and gives $x_{n+1}$. Let $\mathcal E_N$ be the event that the first $N$ loops are completed before $\tau_{A_\star}\wedge\tau_{B_\star}$ with $x_1,\dots,x_N<0$. We claim that for $M\in[0,\infty)$ and $x_\epsilon\to x\ne0$

$$\mathbb P_{\mathbf s_\epsilon(x_\epsilon)}(\mathcal E_N,\,x_N<-M)\to p_{N,M}(x):=\mathbb P(x+S_1<0,\dots,x+S_N<0,\ x+S_N<-M). \tag{6.1}$$

For $N=1$ this is Proposition 4.1. If it holds for $N$, then by the strong Markov property the probability for $N+1$ is $\mathbb E[g_\epsilon(x_1)1_{\{x_1<0\}}]+o(1)$ with $g_\epsilon(x')\to p_{N,M}(x')$ whenever the argument converges to a point $x'\neq0$. Since $x_1\to x+\xi_1$ in law and $\mathbb P(x+\xi_1=0)=0$, the extended continuous mapping theorem gives (6.1) for $N+1$. In the same way, the probability that for some $n\le N$ we have $x_1,\dots,x_{n-1}<0<x_n$ and that after this loop $B_\star$ is hit before $\{q=q_b\}$, hence before $A_\star$, tends to $1-p_{N,0}(x)$: at the end of this loop the process is at $(q_b,\sqrt{2\epsilon x_n})$, and Lemma 3.1(a) applies with $(y,z)=(0,\sqrt{2x_n})$. So

$$\limsup_{\epsilon\downarrow0}\mathbb P_{\mathbf s_\epsilon(x_\epsilon)}(\tau_{A_\star}<\tau_{B_\star})\le p_{N,0}(x).$$

By (6.1) and Proposition 5.2, for $M\ge M_0$ the $\liminf$ is at least $p_{N,M}(x)-e^{1-(M-M_0)/2}\ge p_{N,0}(x)-\mathbb P(x+S_N\ge-M)-e^{1-(M-M_0)/2}$; here we use that $\tau_{A_\star}\wedge\tau_{B_\star}<\infty$ almost surely (Lemma 7.2). Let $N\to\infty$ and then $M\to\infty$; $S_N\to-\infty$ and $p_{N,0}(x)\downarrow a_\infty(x)$. $\square$

**Proposition 6.2.** $\displaystyle\lim_{\epsilon\downarrow0}\frac Z\epsilon\,e^{E_b/\epsilon}\,\nu=D(\delta):=\int_0^\infty e^{-x}a_\infty(x)\,dx .$

*Proof.* Substitute $q=q_b+\sqrt\epsilon\,y$, $p=\sqrt\epsilon\,z$ in (2.1):

$$\frac Z\epsilon e^{E_b/\epsilon}\nu=\int_0^1dy\int_{-\infty}^\infty dz\;z\,e^{-z^2/2-(U(q_b+\sqrt\epsilon y)-E_b)/\epsilon}\;\psi\bigl(q_b+\sqrt\epsilon y,\sqrt\epsilon z\bigr).$$

The exponent converges to $-\frac{z^2}2+\frac{\omega_b^2y^2}2$ uniformly in $y$, and $0\le\psi\le1$, so by dominated convergence it is enough to find the limit of $\psi$ for fixed $y\in(0,1)$ and $z\ne\pm\omega_by$. The process in the definition of $\psi$ starts at $(q_b+\sqrt\epsilon y,-\sqrt\epsilon z)$.

* $z<\omega_by$: the first component of $\ell_t(y,-z)$, $y\cosh\omega_bt-\frac z{\omega_b}\sinh\omega_bt$, is positive for all $t\ge0$ and tends to $\infty$. By (1.9), with probability $\to1$ the process does not visit $\{q=q_b\}$ before a fixed time $t_0$ at which both rescaled components are positive. By Lemma 3.1(a), applied at time $t_0$, it then hits $B_\star$ before $\{q=q_b\}$, hence before $A_\star$. So $\psi\to0$.
* $z>\omega_by$: the first component of $\ell_t(y,-z)$ decreases until it reaches $0$, with velocity $-\sqrt{2x}$, $x:=\frac12(z^2-\omega_b^2y^2)>0$. By (1.9) the process hits $\{q=q_b\}$, with probability $\to1$ before $B_\star$, at the point $\mathbf s_\epsilon(x_\epsilon)$ with $x_\epsilon\to x$ in probability. By Proposition 6.1 and the strong Markov property $\psi\to a_\infty(x)$.

So the limit is $\int_0^1dy\int_{\omega_by}^\infty z\,e^{-(z^2-\omega_b^2y^2)/2}a_\infty\bigl(\tfrac12(z^2-\omega_b^2y^2)\bigr)dz=\int_0^1dy\int_0^\infty e^{-x}a_\infty(x)\,dx=D(\delta)$. $\square$

**Proposition 6.3.** $\displaystyle Z\int\psi\,d\pi=\frac{2\pi\epsilon}{\omega_0}\,e^{-U_m/\epsilon}\,(1+o(1)).$

*Proof.* $\psi=1$ on $A_\star$ and $\psi=0$ on $B_\star$. By Laplace's method $\int_{A_\star}e^{-H/\epsilon}dx$ and $\int_{\{q<q_b\}}e^{-H/\epsilon}dx$ are both equal to the right-hand side (in $\{q<q_b\}$ $H$ has its unique minimum at $x_m$; hypothesis 2 controls the tail). It remains to show that the strip $\{q_b\le q<q_b+\eta\}$ contributes $o(\epsilon e^{-U_m/\epsilon})$; note that $U(q_b+\eta)$ may be smaller than $U_m$. For $x$ in the strip let $\varsigma$ be the exit time of the process, started at $Rx$, from $\{q_b<q<q_b+\eta\}$. $\psi(x)$ is at most the probability that $q_\varsigma=q_b$, where $H\ge E_b$. By (1.3) with $T:=\epsilon^{-1}\log^2(1/\epsilon)$,

$$\psi(x)\le e^{(H(x)-E_b)/\epsilon+\gamma T}+\mathbb P_{Rx}(\varsigma>T).$$

Let $H(x)\le E_b$. We use Lemma 7.1 below, whose proof does not depend on this section. As long as the process is in the strip, it is outside $A_\star\cup B_\star$. So in each of the $n:=\lfloor T/t_\epsilon\rfloor\ge c\log(1/\epsilon)/\epsilon$ windows of length $t_\epsilon$ before $T$ the conditional probability that $V$ grows by $v_1$ or that the strip is left is at least $c_2$. Hence $\mathbb P_{Rx}(\varsigma>T,\ V_T<\frac{c_2v_1}2n)\le e^{-cn}$. On $\{\varsigma>T,\ V_T\ge\frac{c_2v_1}2n\}$ we have $H(X_T)\ge U(q_b+\eta)$, and the supermartingale (1.2) with $\vartheta=\frac12$ is at time $T$ at least $\exp\{-\frac C\epsilon+\frac\gamma{4\epsilon}\cdot\frac{c_2v_1}2n-\frac{\gamma T}2\}\ge\exp\{c\log(1/\epsilon)/\epsilon\}$ for small $\epsilon$. So $\mathbb P_{Rx}(\varsigma>T)\le2e^{-c\log(1/\epsilon)/\epsilon}$, which is smaller than $e^{-C/\epsilon}$ for every $C$. Using $\psi\le1$ for $H(x)>E_b$, the contribution of the strip is at most $Ce^{-E_b/\epsilon+C\log^2(1/\epsilon)}$, and $E_b>U_m$. $\square$

## 7. The starting point

$\Omega:=\{q<q_b+\eta\}$.

**Lemma 7.1.** There are $v_1,K_1,c_2>0$ such that for small $\epsilon$ and all $x\in\Omega\setminus A_\star$, with $t_\epsilon:=K_1\log(1/\epsilon)$: $\mathbb P_x(V_{t_\epsilon}\ge v_1\text{ or }\tau_{A_\star}\wedge\tau_{B_\star}\le t_\epsilon)\ge c_2$.

*Proof.* (i) *$q_b-r_0<q<q_b+\eta$.* Let $T_e$ be the exit time from this strip and $T_v:=\inf\{t:V_t\ge v_1\}$. Up to $T_e\wedge T_v$ (1.7) holds with $|f_t|\le C\epsilon v_1^{1/2}$. Extend $\Lambda$ after $T_e$ by $m'=\lambda_0$, so that $\langle N\rangle_t\in[c\epsilon^2,C\epsilon^2]$ for all $t\ge1$. For $t\ge1$ the variable $Y=\varphi_+(0)+N_t$ has $\mathbb EY^2\ge\varphi_+(0)^2+c\epsilon^2$ and $\mathbb EY^4\le C(\mathbb EY^2)^2$, so by the Paley–Zygmund inequality $\mathbb P(|Y|\ge4c_3\epsilon)\ge4c_4$, with constants independent of $t$ and of the starting point. Choose $T\ge1$ such that $\mathbb P(\sup_{t\ge T}|N_t-N_T|\ge c_3\epsilon)\le c_4$ and then $v_1$ such that $|f_t|\le c_3\epsilon$. With probability at least $3c_4$ we have $|\varphi_+(t)|\ge c_3\epsilon e^{\lambda_0t}$ for all $t\in[T,T_e\wedge T_v]$. If $T_e\wedge T_v$ is larger than $C\log(1/\epsilon)$, then $|\varphi_+|\ge2\sup|m|+2$ from some time on, so $|p|\ge1$ from this time on, and $V$ reaches $v_1$ after a bounded time. Hence $T_e\wedge T_v\le C\log(1/\epsilon)$ on this event. If $T_e$ comes first and $q=q_b+\eta$ at this time, $\tau_{B_\star}$ has occurred; if $q=q_b-r_0$, we are in case (ii).

(ii) *$q\le q_b-r_0$, $x\notin A_\star$.* We show that for small $v_1$ and some constant $K_2$ the probability that $V_{K_2}\ge v_1$ or $\tau_{A_\star}\wedge\tau_{B_\star}\le K_2$ tends to $1$ uniformly. Let $h_0:=8+\max_{[-R-2,q_b+\eta]}U$.

* $H(x)\le h_0$: the set $\{q\le q_b-r_0,\ U_m+a\le H\le h_0\}$ is compact and contains no equilibrium of the flow, so (1.4) gives the claim, with $V_1\ge v_1$.
* $q<-R-2$, $p\ge0$: as long as $q\le-R$ we have $-U'\ge c_1$, so $dp\ge(c_1-\gamma p)dt+\sqrt{2\gamma\epsilon}\,dB$, and variation of constants gives
  $$p_t\ge e^{-\gamma t}(p_0+c_1t)-2\sqrt{2\gamma\epsilon}\sup_{s\le t}|B_s|\ge\tfrac{c_1}2t-o(1),$$
  uniformly in $t\le K_2$ and in the starting point, with probability $\to1$. Hence $q$ has increased by $2$ at some time $t\le K_2$, if $K_2$ is a large constant, and $V_t\ge\frac1t\bigl(\int_0^tp\,ds\bigr)^2\ge4/K_2$ at this time.
* $q\le-R-2$, $p<0$: as long as $p<0$, $q$ decreases, so $dp\ge c_1dt+\sqrt{2\gamma\epsilon}\,dB$. As long as $p\le-1$, $V$ grows at rate at least $1$; so after a time $v_1$ either $V\ge v_1$ or $p>-1$ has occurred. From $p>-1$ the value $p=0$ is reached within time $2/c_1$ with probability $\to1$, and then the previous case applies.
* $H(x)>h_0$, $-R-2\le q\le q_b-r_0$: then $|p|\ge4$. Let $M_U:=\max|U'|$ on $[-R-2,q_b+\eta]$. As long as $q$ stays in this interval, $|p_t|\ge e^{-\gamma t}|p_0|-M_Ut-o(1)\ge2$ for $t\le t_0:=1/(1+M_U)$, uniformly with probability $\to1$. So either $V_{t_0}\ge4t_0$, or $q$ leaves the interval before $t_0$. If it leaves at the right end, $\tau_{B_\star}$ has occurred; at the left end one of the previous two cases applies.

Take $v_1$ smaller than all bounds that occurred. $\square$

**Lemma 7.2.** For small $\epsilon$ and $x\in\Omega$: $\mathbb E_x[\tau_{A_\star}\wedge\tau_{B_\star}]\le C\epsilon^{-2}(1+H(x)-U_*)$. Moreover $\sup_{A_\star}u<\infty$ and $\int_\Omega u\,d\pi<\infty$ for every small $\epsilon$.

*Proof.* Let $T:=\tau_{A_\star}\wedge\tau_{B_\star}\wedge n$. By (1.1) (and localisation) $\gamma\,\mathbb EV_T\le H(x)-U_*+\gamma\epsilon\,\mathbb ET$. By Lemma 7.1 the expected number $\mathcal J$ of windows of length $t_\epsilon$ that begin before $T$ satisfies $c_2\mathcal J\le\mathbb EV_T/v_1+2$, and $\mathbb ET\le t_\epsilon\mathcal J$. So $\mathbb ET\le Ct_\epsilon\bigl(1+(H(x)-U_*)/\gamma+\epsilon\,\mathbb ET\bigr)$, and $C\epsilon t_\epsilon\le\frac12$ for small $\epsilon$. Let $n\to\infty$; $t_\epsilon/\gamma\le C\epsilon^{-2}$.

For fixed $\epsilon$ the system is controllable: from every point of $A_\star$ the interior of $B_\star$ can be reached in time less than $1$ with a smooth control in place of the noise. By the support theorem and lower semicontinuity $\inf_{x\in A_\star}\mathbb P_x(\tau_{B_\star}<1)>0$. By (1.1) $\mathbb E_xH(X_{1\wedge\tau_{B_\star}})\le H(x)+\gamma\epsilon$. So from $A_\star$ one unit of time leads to $B_\star$ with probability at least $c(\epsilon)$, and otherwise to a point from which the expected time to $A_\star\cup B_\star$ is finite, with a bound uniform in the starting point. A geometric number of trials gives $\sup_{A_\star}u<\infty$, and $u(x)\le\mathbb E_x[\tau_{A_\star}\wedge\tau_{B_\star}]+\sup_{A_\star}u$ is $\pi$-integrable on $\Omega$. $\square$

Now let $\mathcal W:=\{q<q_b,\ H\le U_m+2a\}\supset A_\star$, $\rho:=\epsilon^{2/5}$ and $t_1:=\epsilon^{-1}\log^2(1/\epsilon)$.

**Lemma 7.3 (relaxation).** $\inf_{x\in\mathcal W}\mathbb P_x(|X_{t_1}-x_m|\le\rho)\to1$.

*Proof.* Let $h:=H-U_m$. On $\{q<q_b,h\le3a\}$ we have $c_5|x-x_m|^2\le h\le C_5|x-x_m|^2$. Let $h_1:=\frac{c_5}2\rho^2$, $T_\downarrow:=\inf\{t:h\le h_1\}$, $T^\uparrow:=\inf\{t:h\ge3a\}$. By (1.3) $\mathbb P_x(T^\uparrow\le t_1)\le e^{-a/\epsilon+\gamma t_1}\to0$. For $t\le T_\downarrow\wedge T^\uparrow$ Itô's formula gives

$$\log h_t=\log h_0-\gamma\int_0^t\frac{p^2}h\,ds+\gamma\epsilon\int_0^t\Bigl(\frac1h-\frac{p^2}{h^2}\Bigr)ds+\sqrt{2\gamma\epsilon}\int_0^t\frac ph\,dB .$$

As $p^2\le2h$, for $t\le t_1$ the third term is at most $\gamma\epsilon t_1/h_1\le C\epsilon^{1/5}\log^2(1/\epsilon)$ and the bracket of the last one is at most $4\gamma\epsilon t_1/h_1$; both tend to $0$. For the second term: for orbits of the flow with $0<h\le3a$, $\int_0^{K}p^2/h\,ds\ge2c_6$ with constants $K,c_6$ (uniformly also for $h\to0$, where the flow is that of the harmonic oscillator with frequency $\omega_0$). For $h_1\le h_0\le3a$, by Gronwall's inequality the process differs from the flow on $[0,K]$ by at most $C(\gamma\sqrt{h_0}+\epsilon^{9/10})=o(\sqrt{h_0})$ except with probability $e^{-c\epsilon^{-1/5}}$. So, except with a probability that tends to $0$ after summation over the at most $t_1/K$ windows of length $K$, $\int p^2/h$ grows by at least $c_6$ in every window before $T_\downarrow\wedge T^\uparrow$. If $T_\downarrow\wedge T^\uparrow>t_1/2$, then $\log h$ decreases by at least $c\gamma t_1\ge c'\log^2(1/\epsilon)$, which contradicts $h\ge h_1$ for small $\epsilon$. So $T_\downarrow\le t_1/2$ with probability $\to1$. After $T_\downarrow$, by (1.3), the probability that $h$ reaches $c_5\rho^2$ before $t_1$ is at most $\exp(-\frac{c_5}2\epsilon^{-1/5}+\gamma t_1)\to0$, and $h\le c_5\rho^2$ implies $|X-x_m|\le\rho$. $\square$

**Lemma 7.4 (coupling).** Let $t_2:=\epsilon^{-2/5}$. There is $C$ such that for small $\epsilon$ and all $x,y$ with $|x-x_m|,|y-x_m|\le\rho$ the laws of $X_{t_2+1}$ under $\mathbb P_x$ and $\mathbb P_y$ have a common part of mass at least $\kappa_\epsilon:=\exp(-C\epsilon^{-9/10})$.

*Proof.* Let $X$ start at $x$ with noise $B$, and let $Y$ start at $y$ with noise $B'=B+\int_0^\cdot\beta_sds$; $D=(D_q,D_p):=Y-X$, so

$$\dot D_q=D_p,\qquad\dot D_p=-(U'(Y_q)-U'(X_q))-\gamma D_p+\sqrt{2\gamma\epsilon}\,\beta .$$

Let $\Gamma:=\epsilon^{3/10}$. On $[0,t_2]$ choose $\sqrt{2\gamma\epsilon}\,\beta=-\Gamma D_p$. By (1.3) $|X_t-x_m|\le C\rho$ for $t\le t_2+1$ with probability $\to1$ (as $\rho^2/\epsilon\to\infty$ and $\gamma t_2\to0$). As long as also $|D|\le C\rho$, $U'(Y_q)-U'(X_q)=(\omega_0^2+\varpi)D_q$ with $|\varpi|\le C\rho=o(\Gamma)$, and for $\mathcal E:=D_p^2+\omega_0^2D_q^2+\Gamma D_pD_q$

$$\dot{\mathcal E}=-(\Gamma+2\gamma)D_p^2-\Gamma\omega_0^2D_q^2+O\bigl(|\varpi|+\Gamma^2+\Gamma\gamma\bigr)|D|^2\le-c\Gamma\mathcal E .$$

So $|D_t|\le C\rho e^{-c\Gamma t}$ on $[0,t_2]$, and $|D_{t_2}|\le\exp(-c\epsilon^{-1/10})$, since $\Gamma t_2=\epsilon^{-1/10}$. The cost is

$$\frac12\int_0^{t_2}\beta^2=\frac{\Gamma^2}{4\gamma\epsilon}\int_0^{t_2}D_p^2\le\frac{C\Gamma\rho^2}{\gamma\epsilon}\le C\epsilon^{\frac3{10}+\frac45-2}=C\epsilon^{-9/10}.$$

On $[t_2,t_2+1]$ let $D_q$ be the cubic polynomial in time that joins the values $(D_q,D_p)(t_2)$ to $(0,0)$ at $t_2+1$, and let $\beta$ be defined by the equation for $\dot D_p$; then $|\beta|\le C|D_{t_2}|/\epsilon\le1$. So $Y_{t_2+1}=X_{t_2+1}$. (If $X$ leaves the ball of radius $C\rho$ around $x_m$ or $|D|$ exceeds $C\rho$, put $\beta=0$ from then on; the second case does not occur before the first. So the bounds on $\beta$ hold always.) By Girsanov's theorem $B'$ is a Brownian motion under $d\mathbb Q=\exp(-\int\beta dB-\frac12\int\beta^2)d\mathbb P$, so under $\mathbb Q$ $Y$ has the law $\mathbb P_y$. With $C_\star:=C\epsilon^{-9/10}+1$, the event $\mathcal G$ that $X$ stays in the ball and $\int\beta dB\le2\sqrt{2C_\star}$ has $\mathbb P(\mathcal G)\ge\frac12$, and on it $d\mathbb Q/d\mathbb P\ge\exp(-2\sqrt{2C_\star}-C_\star)=:\kappa'$. For every measurable $F$

$$\mathbb P_y(X_{t_2+1}\in F)\ge\mathbb Q(Y_{t_2+1}\in F,\mathcal G)=\mathbb Q(X_{t_2+1}\in F,\mathcal G)\ge\kappa'\,\mathbb P(X_{t_2+1}\in F,\mathcal G).$$

So both laws dominate the measure $\kappa'\mathbb P(X_{t_2+1}\in\cdot,\mathcal G)$, which has mass at least $\kappa'/2$. $\square$

**Lemma 7.5 (staying in the well).** Let $T_c:=\exp(\epsilon^{-19/20})$. Then $\sup_{x\in A_\star}\mathbb P_x(X\text{ leaves }\mathcal W\text{ before }T_c)\to0$.

*Proof.* Let $\ell_j:=U_m+a,\ U_m+\frac32a,\ U_m+2a$ for $j=1,2,3$. Let $H(x)=\ell_2$ and let $\varsigma$ be the hitting time of $\{H=\ell_1\}\cup\{H=\ell_3\}$. In $\{q<q_b,\ell_1\le H\le\ell_3\}$ there is no equilibrium, so with some $v_3>0$ and by (1.4) $\mathbb P_y(V_1<v_3)\le Ce^{-c/\epsilon^2}$ for all $y$ in this set. By Lemma 7.2 $\mathbb E_x\varsigma\le C\epsilon^{-2}$. So the probability that $V$ grows by less than $v_3$ in some unit window before $\varsigma$ is at most $C\epsilon^{-2}e^{-c/\epsilon^2}$. Otherwise $V_\varsigma\ge v_3(\varsigma-1)$, and the exponent in (1.2) with $\vartheta=\frac12$ is, if $H(X_\varsigma)=\ell_3$, at least $\frac a{4\epsilon}+\frac\gamma{4\epsilon}v_3(\varsigma-1)-\frac{\gamma\varsigma}2\ge\frac a{4\epsilon}-C$. Hence $\mathbb P_x(H(X_\varsigma)=\ell_3)\le Ce^{-a/(4\epsilon)}$. By (1.1), each passage of $H$ from $\ell_1$ to $\ell_2$ takes at least a time $c_7$, except with probability $Ce^{-c/\epsilon^2}$. So before $T_c$ there are at most $T_c/c_7+1$ such passages up to an event of probability $C(T_c+1)e^{-c/\epsilon^2}$, and the probability in the lemma is at most $C(T_c+1)(e^{-a/(4\epsilon)}+e^{-c/\epsilon^2})\to0$. $\square$

**Proposition 7.6.** $\sup_{A_\star}u=(1+o(1))\inf_{A_\star}u$ as $\epsilon\downarrow0$.

*Proof.* Let $x,y\in A_\star$ and $t_\star:=t_1+t_2+1$. By Lemmas 7.3 and 7.4, for $x',y'\in\mathcal W$ the laws of $X_{t_\star}$ under $\mathbb P_{x'}$ and $\mathbb P_{y'}$ have a common part of mass at least $\frac14\kappa_\epsilon$. So there is a coupling $(X,Y)$ of $\mathbb P_x$ and $\mathbb P_y$ which at each of the times $jt_\star$, $j=1,\dots,n$, merges with conditional probability at least $\frac14\kappa_\epsilon$, if it has not merged and both processes are in $\mathcal W$ at time $(j-1)t_\star$, and stays together after merging: let the two processes run independently for the time $t_1$, and use for the remaining time $t_2+1$ a maximal coupling of the laws of the end points. Let $n:=\lceil\kappa_\epsilon^{-2}\rceil$ and $T:=nt_\star\le T_c$. The probability that by time $T$ the processes have not merged or one of them has left $\mathcal W$ is at most $\mathfrak p_\epsilon\to0$, uniformly in $x,y$, by Lemma 7.5 and $(1-\frac14\kappa_\epsilon)^n\to0$. For $z\in\Omega$ Lemma 7.2 gives $u(z)\le C\epsilon^{-2}(1+H(z)-U_*)+\sup_{A_\star}u$, and $\mathbb E_xH(X_{T\wedge\tau_{B_\star}})\le H(x)+\gamma\epsilon T$. Hence

$$u(x)\le T+\mathbb E\bigl[u(X_T);\tau_{B_\star}(X)>T\bigr]\le T+u(y)+\mathfrak p_\epsilon\sup_{A_\star}u+C\epsilon^{-2}(1+T).$$

By Propositions 2.1, 6.2, 6.3 and Lemma 7.2 $\sup_{A_\star}u\ge ce^{\Delta U/\epsilon}$, while $\epsilon^{-2}(1+T)\le\exp(2\epsilon^{-19/20})$ is much smaller. Taking the supremum over $x$ and the infimum over $y$ we get $\sup_{A_\star}u\,(1-o(1))\le\inf_{A_\star}u$. $\square$

**Conclusion of Sections 2–7.** By Propositions 2.1, 6.2, 6.3 and 7.6, uniformly for $x\in A_\star$, in particular for $x=x_m=(q_m,0)$,

$$\mathbb E_x[\tau^\epsilon_\eta]=(1+o(1))\frac{\int\psi\,d\pi}\nu=(1+o(1))\frac{\frac{2\pi\epsilon}{\omega_0}e^{-U_m/\epsilon}}{\epsilon\,e^{-E_b/\epsilon}D(\delta)}=(1+o(1))\frac{2\pi}{\omega_0D(\delta)}\,e^{\Delta U/\epsilon}. \tag{7.1}$$

($D(\delta)>0$ since $a_\infty>0$.) Theorem 1 follows from (7.1) and the identity $D(\delta)=A(\delta)$ of the next section.

## 8. The random-walk identity

$\xi\sim N(-\delta,2\delta)$, so $K(s):=\mathbb E[e^{s\xi}]=e^{\delta(s^2-s)}$ and $K(0)=K(1)=1$. Let $\mathbb P^+$ be the law under which the steps are $N(\delta,2\delta)$; $d\mathbb P^+/d\mathbb P=e^{S_n}$ on the first $n$ steps, and $-S$ has under $\mathbb P^+$ the law of $S$ under $\mathbb P$. Let $T_+:=\inf\{n\ge1:S_n>0\}$, $T_-:=\inf\{n\ge1:S_n<0\}$ (ties have probability $0$), and

$$\varpi=\varpi(\delta):=\mathbb P(T_+=\infty)=\mathbb P(S_n<0\ \forall n\ge1)>0 .$$

By reflection $\mathbb P^+(T_-=\infty)=\varpi$. Under $\mathbb P$ $T_-<\infty$ almost surely, and

$$\mathbb E[e^{S_{T_-}}]=\sum_k\mathbb E[e^{S_k};T_-=k]=\mathbb P^+(T_-<\infty)=1-\varpi,\qquad\mathbb E[e^{S_{T_+}};T_+<\infty]=\mathbb P^+(T_+<\infty)=1. \tag{8.1}$$

**Lemma 8.1.** $D(\delta)=\varpi(\delta)^2$.

*Proof.* Let $\mathsf M:=\sup_{n\ge1}S_n$, which is finite because the drift is negative. Then $D=\int_0^\infty e^{-x}\mathbb P(\mathsf M<-x)dx=\mathbb E\bigl[(1-e^{\mathsf M})1_{\{\mathsf M<0\}}\bigr]$. Decompose according to the index $k\ge1$ at which the supremum is attained. For $w>0$

$$\mathbb P(\mathsf M\in-dw)=\sum_{k\ge1}\mathbb P\bigl(S_k\in-dw,\ S_j<S_k\ (1\le j<k)\bigr)\cdot\mathbb P(S_n<0\ \forall n\ge1).$$

Reversing the first $k$ steps, $S'_i:=S_k-S_{k-i}$, turns the event into $\{S'_i>0\ (1\le i<k),\ S'_k\in-dw\}$. So the sum over $k$ is $\mathbb P(S_{T_-}\in-dw)$, and $D=\varpi\,\mathbb E[1-e^{S_{T_-}}]=\varpi^2$ by (8.1). $\square$

**Lemma 8.2 (Wiener–Hopf).** For $0\le\operatorname{Re}s\le1$: $1-K(s)=(1-K_+(s))(1-K_-(s))$ with $K_\pm(s):=\mathbb E[e^{sS_{T_\pm}};T_\pm<\infty]$.

*Proof.* Let $F$ be the law of $\xi$ and $\Psi(dy):=\sum_{n\ge0}\mathbb P(S_1<0,\dots,S_n<0,S_n\in dy)$, a measure on $(-\infty,0]$. Splitting off the last step, $\Psi*F=(\Psi-\delta_0)+F_+$, where $F_+$ is the law of $S_{T_+}$ on $\{T_+<\infty\}$; so $\Psi*(\delta_0-F)=\delta_0-F_+$. Reversal of the first $n$ steps shows that $\Psi(dy)=\sum_n\mathbb P(S_n\in dy,\ S_n<S_j\ (0\le j<n))=\sum_{k\ge0}F_-^{*k}(dy)$, $F_-$ the law of $S_{T_-}$. Laplace transformation for $0<\operatorname{Re}s\leq 1$, where $|K_-(s)|<1$, gives $(1-K_-(s))^{-1}(1-K(s))=1-K_+(s)$; for $\operatorname{Re}s=0$ use continuity. $\square$

**Proposition 8.3.** $\varpi(\delta)^2=A(\delta)$. Hence $D(\delta)=A(\delta)$.

*Proof.* On the line $s=\frac12+i\lambda$ we have $s^2-s=-(\lambda^2+\frac14)$, so $K(s)=e^{-\delta(\lambda^2+1/4)}\in(0,1)$, and by Lemma 8.2 $\ln(1-K)=\ln(1-K_+)+\ln(1-K_-)$ there (principal branches: $|K_\pm|<1$ on the line, by (8.1) and Jensen's inequality for $K_+$; both sides are continuous in $\lambda$ and vanish as $|\lambda|\to\infty$). The function $s\mapsto\ln(1-K_+(s))$ is bounded and analytic in $\operatorname{Re}s<\frac12$ and continuous up to the line, because $|K_+(s)|\le K_+(\frac12)<1$ there; $\ln(1-K_-(s))$ has the same properties in $\operatorname{Re}s>\frac12$, because $|K_-(s)|\le K_-(\frac12)<1$. The Poisson formula for a half-plane at distance $\frac12$ from the boundary line, with kernel $\frac1\pi\frac{1/2}{\lambda^2+1/4}=\frac1{2\pi}\frac1{\lambda^2+1/4}$, gives

$$\frac1{2\pi}\int_{-\infty}^\infty\frac{\ln(1-K_+(\frac12+i\lambda))}{\lambda^2+\frac14}d\lambda=\ln(1-K_+(0))=\ln\varpi,\qquad\frac1{2\pi}\int_{-\infty}^\infty\frac{\ln(1-K_-(\frac12+i\lambda))}{\lambda^2+\frac14}d\lambda=\ln(1-K_-(1))=\ln\varpi,$$

by (8.1). The sum is $\ln A(\delta)$. $\square$

This completes the proof of Theorem 1. $\blacksquare$

*Remark.* The Sparre Andersen formula gives $A(\delta)=\varpi(\delta)^2=\exp\bigl(-2\sum_{n\ge1}\frac1n\,Q(\sqrt{n\delta/2})\bigr)$ with $Q(t)=\frac1{\sqrt{2\pi}}\int_t^\infty e^{-s^2/2}ds$; it reproduces the values $A(0.1)=0.07709$, $A(1)=0.44298$, $A(10)=0.97417$ quoted in the problem.

## 9. The symmetric double well (Theorem 2)

Now $U$ is even with critical points $\pm q_m,0$, the barrier is at $q_b=0$, $E_b=U(0)$, and $U'\ge c_1$ for $q\ge R$. $X\mapsto-X$ maps solutions of (0.1) to solutions with noise $-B$. Let $a\in(0,\Delta U/8]$ be so small that $A_R:=\{q>0,\ H\le U_m+a\}$ lies in the ball $\{|x-(q_m,0)|\le r\}$, and let $A_L:=-A_R$. We put $u_2(x):=\mathbb E_x[\tau_{A_R}]$.

**9.1 Rate.** The arguments of Section 2 hold with $A_\star,B_\star$ replaced by $A_L,A_R$ and $q_b=0$ (no extension of $U$ is needed): with $\psi_2(x):=\mathbb P_{Rx}(\tau_{A_L}<\tau_{A_R})$ and

$$\nu_2:=\frac1{\sqrt\epsilon}\int_{\{0<q<\sqrt\epsilon\}}p\,\psi_2\,d\pi$$

we have $\nu_2\inf_{A_L}u_2\le\int\psi_2d\pi\le\nu_2\sup_{A_L}u_2$.

Sections 3–5 apply on both sides of the barrier by symmetry. A loop in the left well that starts at $\mathbf s_\epsilon(x_n)$ gives $x_{n+1}$ with $x_{n+1}-x_n\to N(-\delta,2\delta)$. If $x_{n+1}<0$, the next loop is again in the left well; if $x_{n+1}>0$, the process is at $(0,\sqrt{2\epsilon x_{n+1}})=-\mathbf s_\epsilon(x_{n+1})$ and begins a loop in the right well. Lemma 5.1 and Proposition 5.2 hold in each well, with $\{\tau_{B_\star}<\tau_{A_\star}\}$ replaced by the event that $\{q=0\}$ is reached before $A_L$ (from the left well) or before $A_R$ (from the right well). This leads to the following *limiting walk*: in the current well the energy makes independent steps $N(-\delta,2\delta)$ until it is positive for the first time (after at least one step), or it stays negative for ever; in the first case the walk enters the other well with this energy. So the energy after $n$ loops is $x+S_n$, and the well is changed at every $n\ge1$ with $x+S_n>0$. Since $S_n\to-\infty$ almost surely, there are finitely many changes. For $x\in\mathbb R$ let

$$\mathsf V(x):=\mathbb P(\text{the walk ends in the left well})-\mathbb P(\text{it ends in the right well}),$$

if the walk begins in the left well with energy $x$ (that is, it enters it if $x>0$). As in Proposition 6.1 (finitely many loops, then Proposition 5.2), for $x_\epsilon\to x\ne0$

$$\mathbb P_{\mathbf s_\epsilon(x_\epsilon)}(\tau_{A_L}<\tau_{A_R})\to\tfrac12(1+\mathsf V(x)),\qquad\mathbb P_{-\mathbf s_\epsilon(x_\epsilon)}(\tau_{A_L}<\tau_{A_R})\to\tfrac12(1-\mathsf V(x)),$$

and by the remark after Proposition 4.1 the same holds for the other starting points at distance $O(\sqrt\epsilon)$ from the saddle with energy $E_b+\epsilon x_\epsilon$ from which the linearised flow runs into the left, respectively right, well; here one first follows the flow $\ell_t$ for a fixed time, using (1.9), until both components have the sign of that well. Now proceed as in Proposition 6.2. For fixed $y\in(0,1)$ and $z\ne\pm\omega_by$ let $x:=\frac12(z^2-\omega_b^2y^2)$. The process in the definition of $\psi_2$ starts at $(\sqrt\epsilon y,-\sqrt\epsilon z)$; it runs into the left well if $z>\omega_by$ and into the right well if $z<\omega_by$. So

$$\psi_2\to\tfrac12(1+\mathsf V(x))\ \ (z>\omega_by),\qquad\psi_2\to\tfrac12(1-\mathsf V(x))\ \ (z<\omega_by).$$

In $\int z\,e^{-x}\psi_2\,dz$ the part $|z|<\omega_by$ vanishes in the limit, because there the limit of $\psi_2$ is an even function of $z$. The parts $z>\omega_by$ and $z<-\omega_by$ give together $\int_0^\infty e^{-x}\bigl[\frac12(1+\mathsf V(x))-\frac12(1-\mathsf V(x))\bigr]dx$. Hence

$$\lim_{\epsilon\downarrow0}\frac Z\epsilon e^{E_b/\epsilon}\nu_2=D_2(\delta):=\int_0^\infty e^{-x}\,\mathsf V(x)\,dx . \tag{9.1}$$

Since $\psi_2=1$ on $A_L$, $\psi_2=0$ on $A_R$ and $H\ge U_m+a$ outside $A_L\cup A_R$, $Z\int\psi_2d\pi=\frac{2\pi\epsilon}{\omega_0}e^{-U_m/\epsilon}(1+o(1))$.

**9.2 Starting point.** Section 7 applies with $\Omega$ replaced by $\mathbb R^2\setminus A_R$, $B_\star$ by $A_R$ and $A_\star$ by $A_L$: in Lemma 7.1 the strip is $\{|q|<r_0\}$ and case (ii) is used on both sides. So $\sup_{A_L}u_2=(1+o(1))\inf_{A_L}u_2$ and

$$\mathbb E_{(-q_m,0)}[\tau_{A_R}]=(1+o(1))\frac{2\pi}{\omega_0D_2(\delta)}e^{\Delta U/\epsilon}. \tag{9.2}$$

Let $\mathfrak B_r$ be the closed ball of radius $r$ around $(q_m,0)$; it lies in $\{q>0,H\le E_b-c\}$ and contains $A_R$. So $\tau^\epsilon_r\le\tau_{A_R}$ and

$$0\le\mathbb E_{(-q_m,0)}[\tau_{A_R}]-\mathbb E_{(-q_m,0)}[\tau^\epsilon_r]\le\sup_{z\in\mathfrak B_r}u_2(z)\le C\epsilon^{-2}+\sup_{z\in\mathfrak B_r}\mathbb P_z(\tau_{A_L}<\tau_{A_R})\cdot\sup_{A_L}u_2=o(1)\sup_{A_L}u_2,$$

by Lemma 7.2 and Proposition 5.2 (for every fixed $M$ the ball lies in $\{H\le E_b-M\epsilon\}$ for small $\epsilon$). So (9.2) holds for $\tau^\epsilon_r$ too, and it remains to show:

**Proposition 9.1.** $D_2(\delta)=A(\delta)^2/A(2\delta)$.

*Proof.* *Step 1.* By the first step of the walk and symmetry, for all $x\in\mathbb R$

$$\mathsf V(x)=\mathbb E\bigl[\mathsf V(x+\xi)1_{\{x+\xi<0\}}\bigr]-\mathbb E\bigl[\mathsf V(x+\xi)1_{\{x+\xi>0\}}\bigr]. \tag{9.3}$$

$|\mathsf V|\le1$, and for $x<0$ $0\le1-\mathsf V(x)\le2\,\mathbb P(\sup_{n\geq1}S_n>-x)\le2e^{x}$ (maximal inequality for the martingale $e^{S_n}$). Let

$$\hat V_+(s):=\int_0^\infty e^{-sx}\mathsf V(x)dx\ (\operatorname{Re}s>0),\qquad\hat V_-(s):=\int_{-\infty}^0e^{-sx}\mathsf V(x)dx\ (\operatorname{Re}s<0),$$

so that $D_2=\hat V_+(1)$. By the bound on $1-\mathsf V$, $\hat V_-(s)+\frac1s=-\int_{-\infty}^0e^{-sx}(1-\mathsf V)dx$ extends analytically to $\operatorname{Re}s<1$. So $\hat V_-$ is meromorphic in $\operatorname{Re}s<1$ with one simple pole, at $0$, with residue $-1$. Multiply (9.3) by $e^{-sx}$ and integrate; $\int e^{-sx}\,\mathbb E[f(x+\xi)]dx=K(s)\int e^{-sx}f(x)dx$. For $0<\operatorname{Re}s<1$ we first subtract $1_{\{x<0\}}$ on both sides; since $\int e^{-sx}\bigl(\mathbb P(x+\xi<0)-1_{\{x<0\}}\bigr)dx=(1-K(s))/s$ (integrate by parts), this gives

$$(1-K(s))\,\hat V_-(s)=-(1+K(s))\,\hat V_+(s). \tag{9.4}$$

*Step 2.* $K(s)^2=e^{2\delta(s^2-s)}$ is the function $K$ for $2\delta$; denote its factors in Lemma 8.2 by $K^{(2)}_\pm$. Then $1+K=\frac{1-K^2}{1-K}=\frac{(1-K^{(2)}_+)(1-K^{(2)}_-)}{(1-K_+)(1-K_-)}$, and (9.4) becomes, in $0<\operatorname{Re}s<1$,

$$\hat V_-(s)\,\frac{(1-K_+(s))^2}{1-K_+^{(2)}(s)}=-\hat V_+(s)\,\frac{1-K_-^{(2)}(s)}{(1-K_-(s))^2}. \tag{9.5}$$

The left side is analytic in $\operatorname{Re}s<1$ except for a simple pole at $0$ (there $|K_+^{(2)}(s)|\leq K_+^{(2)}(\operatorname{Re}s)<1$); the right side is analytic in $\operatorname{Re}s>0$. So both are restrictions of one function $\mathcal X$, analytic in $\mathbb C\setminus\{0\}$ with at most a simple pole at $0$. In $\operatorname{Re}s\le\frac12$, $|s|\ge1$, the left side is bounded by $C|\hat V_-(s)|$, in $\operatorname{Re}s\ge\frac12$ the right side by $C|\hat V_+(s)|$, and $|\hat V_\pm(s)|\le C/|s|$ there. Indeed, by (9.3) $\mathsf V$ is on $\mathbb R$ the convolution of a bounded function with a Gaussian density; so $\mathsf V$ is smooth, also at $0$, $\mathsf V'$ is bounded, and $1-\mathsf V$ is the convolution of a function between $0$ and $2\min(1,e^x)$ with this density, so $|\mathsf V'(x)|\le Ce^x$ for $x<0$. Integration by parts in $\hat V_+(s)$ and in $\hat V_-(s)+\frac1s$ gives the bound. So $s\,\mathcal X(s)$ is a bounded entire function. By Liouville's theorem $\mathcal X(s)=c/s$, and the pole at $0$ gives

$$c=-\frac{(1-K_+(0))^2}{1-K_+^{(2)}(0)}=-\frac{\varpi(\delta)^2}{\varpi(2\delta)} .$$

Evaluate (9.5) at $s=1$ from the right: with $1-K_-(1)=\varpi(\delta)$ and $1-K_-^{(2)}(1)=\varpi(2\delta)$ from (8.1),

$$\hat V_+(1)=\frac{\varpi(\delta)^2}{\varpi(2\delta)}\cdot\frac{\varpi(\delta)^2}{\varpi(2\delta)}=\frac{\varpi(\delta)^4}{\varpi(2\delta)^2}=\frac{A(\delta)^2}{A(2\delta)} .$$

This is $D_2$. $\square$

With (9.2) this proves Theorem 2. $\blacksquare$

## 10. Remarks

1. *Regime.* Only (0.2) with $\delta\in(0,\infty)$ is treated. Milestone 1 ($\gamma/\epsilon\to0$) concerns a different joint limit and is not covered.
2. *Constants.* $\omega_b$ does not appear in the result: it enters only through (1.9), and the integral in Proposition 6.2 does not depend on it.
3. *No unproved step.* The master equation of Mel'nikov and Meshkov is not assumed; its solution appears as the function $a_\infty$, and its kernel as the limit law in Proposition 4.1.

## References

1. Physics Commons, problem proposal, https://github.com/OpenRSI-Foundation/physics-commons/issues/5716, and the sources quoted there.
