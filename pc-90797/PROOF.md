# Partial results on PC-90797: quantitative semiclassical shot-noise suppression, the Ehrenfest-dominated regime, and shrinking-lead bounds for the open Sinai billiard

## 1. Setup, scope, and main results

### 1.1. Model and notation

Let $R := 3/10$, $c_* := (1/2, 1/2)$, $C_0 := \partial B_R(c_*)$, and
$$
\Omega_0 := (0,1)^2 \setminus \overline{B_R(c_*)},
$$
a bounded connected domain of area $|\Omega_0| = 1 - 0.09\pi$. For $W \in (0, 0.4)$, set $y_{1,*} := 0.4$, $y_{2,*} := 0.55$,
$$
J_1 := \bigl(0.4 - \tfrac{W}{2},\, 0.4 + \tfrac{W}{2}\bigr), \qquad J_2 := \bigl(0.55 - \tfrac{W}{2},\, 0.55 + \tfrac{W}{2}\bigr),
$$
so that $\overline{J_1} \subset (0.2, 0.6)$ and $\overline{J_2} \subset (0.35, 0.75)$, and define the open connected waveguide domain
$$
\Omega_W := \Omega_0 \cup \bigl((-\infty, 0] \times J_1\bigr) \cup \bigl([1, \infty) \times J_2\bigr).
$$
In lead $1$ we use coordinates $\xi = -x$, $\eta = y - y_{1,0}$ with $y_{1,0} := 0.4 - W/2$; in lead $2$ we use $\xi = x - 1$, $\eta = y - y_{2,0}$ with $y_{2,0} := 0.55 - W/2$. Each lead is $\{\xi \ge 0,\, 0 < \eta < W\}$. For $L > 0$, set
$$
\Omega_L := \Omega_0 \cup \bigl((-L, 0] \times J_1\bigr) \cup \bigl([1, 1+L) \times J_2\bigr),
$$
and for $L \ge 0$ and $l \in \{1, 2\}$ let $\Sigma_{l, L}$ denote the cross-section $\{\xi = L,\, 0 < \eta < W\}$ in lead $l$. Note that on $\Sigma_{l, 0}$ the outward unit normal derivative from $\Omega_0$ is $\partial_\xi$ (namely $-\partial_x$ on $\Sigma_{1,0}$ and $+\partial_x$ on $\Sigma_{2,0}$).

For each integer $n \ge 1$, put
$$
\zeta_n := \frac{n\pi}{W}, \qquad \varphi_n(\eta) := \sqrt{\frac{2}{W}}\,\sin(\zeta_n \eta),
$$
so $\{\varphi_n\}_{n \ge 1}$ is an orthonormal basis of $L^2(0, W)$. For an integer $N \ge 1$ and $k \in (\zeta_N, \zeta_{N+1})$ (so $kW/\pi \notin \mathbb{Z}$ and $N = \lfloor kW/\pi \rfloor$), set $k_n := \sqrt{k^2 - \zeta_n^2}$ for $1 \le n \le N$ and $\kappa_n := \sqrt{\zeta_n^2 - k^2}$ for $n > N$. For $j \in \{1, 2\}$ and $1 \le m \le N$, a scattering solution with incoming channel $(j, m)$ is a function $\psi$ on $\Omega_W$ such that $\psi|_{\Omega_L} \in H^1(\Omega_L)$ for every $L > 0$, $\psi = 0$ on $\partial\Omega_W$ in the trace sense, $-\Delta \psi = k^2 \psi$ weakly in $\Omega_W$, and in each lead $l \in \{1, 2\}$ (for $\xi \ge 0$),
$$
\psi = \delta_{lj}\, k_m^{-1/2} e^{-i k_m \xi} \varphi_m(\eta) + \sum_{n=1}^{N} S_{ln, jm}(k)\, k_n^{-1/2} e^{i k_n \xi} \varphi_n(\eta) + \sum_{n=N+1}^{\infty} c_{ln}\, e^{-\kappa_n \xi} \varphi_n(\eta). \tag{1}
$$
In Proposition 2.2 below we prove directly that for every $W \in (0, 0.4)$, every $N \ge 1$, and every $k \in (\zeta_N, \zeta_{N+1})$, such solutions exist and the resulting scattering matrix $S(k) \in U(2N)$ is unique, unitary, symmetric ($S(k)^T = S(k)$), and real-analytic on $(\zeta_N, \zeta_{N+1})$, including across any embedded $L^2$ eigenvalues.

Write $S(k)$ in $N \times N$ block form as
$$
S(k) = \begin{pmatrix} r(k) & t'(k) \\ t(k) & r'(k) \end{pmatrix},
$$
where $r(k) = (S_{1n, 1m}(k))$, $t(k) = (S_{2n, 1m}(k))$, $t'(k) = (S_{1n, 2m}(k))$, and $r'(k) = (S_{2n, 2m}(k))$ for $1 \le n, m \le N$. Let $T(k) := t(k)^\dagger t(k)$; by unitarity, $T(k) + r(k)^\dagger r(k) = I_N$, so the eigenvalues $T_1(k), \dots, T_N(k)$ of $T(k)$ lie in $[0, 1]$. Define the dimensionless conductance, shot-noise power, and empirical transmission-eigenvalue measure [1, Eqs. (1.33), (1.35)] by
$$
g(k) := \sum_{n=1}^{N} T_n(k) = \operatorname{Tr} T(k), \qquad p(k) := \sum_{n=1}^{N} T_n(k)\bigl(1 - T_n(k)\bigr) = \operatorname{Tr}\bigl(T(k)(I_N - T(k))\bigr), \qquad \mu_k := \frac{1}{N} \sum_{n=1}^{N} \delta_{T_n(k)}.
$$
For any Lebesgue measurable window $I \subset (\zeta_N, \zeta_{N+1})$ of positive measure $|I| > 0$, define
$$
\bar g(I) := \frac{1}{|I|} \int_I g(k)\, dk, \qquad \bar p(I) := \frac{1}{|I|} \int_I p(k)\, dk, \qquad \bar F(I) := \frac{\bar p(I)}{\bar g(I)} \quad (\text{when } \bar g(I) > 0),
$$
and $\bar\mu_I := \frac{1}{|I|} \int_I \mu_k\, dk$ (meaning $\int f\, d\bar\mu_I = \frac{1}{|I|} \int_I (\int f\, d\mu_k)\, dk$ for bounded Borel $f$ on $[0, 1]$; note that the ordered eigenvalues of $T(k)$ are continuous in $k$, so $\bar\mu_I$ is well-defined). For Borel probability measures $\nu_1, \nu_2$ on $[0, 1]$, we write
$$
W_1(\nu_1, \nu_2) := \sup\left\{ \left| \int_0^1 f\, d\nu_1 - \int_0^1 f\, d\nu_2 \right| : f : [0, 1] \to \mathbb{R},\ |f(x) - f(y)| \le |x - y| \ \forall x, y \in [0, 1] \right\}
$$
for the $1$-Wasserstein distance, which metrizes weak convergence of Borel probability measures on $[0, 1]$ and satisfies $W_1(\nu_1, \nu_2) \le 1$ (since subtracting $f(0)$ gives $|f(x) - f(0)| \le 1$, and indeed $0 \le f(x) - \min f \le 1$).

In the scaling of PC-90797, for fixed $\alpha \in (0, 1)$ and $K$ large enough that $N_K \ge 1$ and $W_K \in (0, 0.4)$,
$$
N_K := \lfloor K^\alpha \rfloor, \qquad W_K := \frac{\pi(N_K + \frac{1}{2})}{K}, \qquad I_K := \left[ K\left(1 - \frac{1}{4(N_K + \frac{1}{2})}\right),\, K\left(1 + \frac{1}{4(N_K + \frac{1}{2})}\right) \right],
$$
so $I_K = [(N_K + \frac{1}{4})\pi/W_K,\, (N_K + \frac{3}{4})\pi/W_K]$ and $|I_K| = \pi/(2 W_K)$. We write $\bar g_K := \bar g(I_K)$, $\bar p_K := \bar p(I_K)$, and $\bar F_K := \bar p_K / \bar g_K$, computed at $W = W_K$.

Finally, for each $W \in (0, 0.4)$, let $p_{\mathrm{trans}}(W) \in [0, 1]$ denote the classical transmission probability of a billiard trajectory entering $\Omega_0$ through $\{0\} \times J_1$, distributed according to the normalized invariant boundary measure $(2W)^{-1} dy\, d(\sin\theta)$, to hit $\{1\} \times J_2$ before returning to $\{0\} \times J_1$ (defined rigorously on a full-measure set in Lemma 3.1), and let
$$
\nu_W := \bigl(1 - p_{\mathrm{trans}}(W)\bigr)\delta_0 + p_{\mathrm{trans}}(W)\delta_1.
$$
Throughout, $\mathbb{N} := \{1, 2, \dots\}$; inner products $\langle u, v \rangle$ are linear in the first argument and conjugate-linear in the second; for a matrix $A$, $\|A\|_{\mathrm{op}}$ is the spectral norm and $\|A\|_{\mathrm{HS}} := (\operatorname{Tr}(A^\dagger A))^{1/2}$ is the Hilbert–Schmidt norm; and for a vector $w = (w_1, w_2) \in \mathbb{R}^2$, $w^\perp := (-w_2, w_1)$.

### 1.2. Scope and logical dependencies

This paper presents an unconditional **partial result** on PC-90797. The main Task (Milestone 3: proving or disproving $\lim_{K \to \infty} \bar F_K = 1/4$ for every $\alpha \in (0, 1)$), Milestone 1 ($\lim_{K \to \infty} \bar g_K / N_K = 1/2$ for every $\alpha \in (0, 1)$), Milestone 2 (the Task for one $\alpha \in (0, 1)$), and Milestone 4(a) (the arcsine law) all remain **open**.

What we establish is:
1. A quantitative, uniform-in-$W$ semiclassical limit (Theorem 1) proving **Milestone 4(b)** for all windows of at least inverse-polynomial width (Corollary 1): at every fixed $W \in (0, 0.4)$, $\bar F(I_N) = O_W(1/\ln N) \to 0$, $\bar g(I_N)/N \to p_{\mathrm{trans}}(W) \in (0, 1)$, and $\bar\mu_{I_N} \rightharpoonup \nu_W$ for every sequence of measurable windows $I_N \subset (\zeta_N, \zeta_{N+1})$ with $|I_N| \ge \zeta_N^{-s}$ (any fixed $s \ge 0$), as well as pointwise convergence outside an open exceptional set $E_{W, N}$ of measure at most $\zeta_N^{-s-1}$. (We do not rule out deviations on super-polynomially narrow subsets inside $E_{W, N}$.)
2. The classical small-hole limit $\lim_{W \to 0^+} p_{\mathrm{trans}}(W) = 1/2$ (Theorem 2), which together with Theorem 1 extends $\bar F \to 0$, $\bar g/N \to 1/2$, and $\bar\mu \rightharpoonup \frac{1}{2}\delta_0 + \frac{1}{2}\delta_1$ across the entire Ehrenfest-dominated shrinking-lead regime $W \to 0$ with $W \ln k_- \to \infty$ (equivalently, $\tau_D = \pi|\Omega_0|/(2W) = o(\ln k_-)$), and shows $\limsup \bar F < 1/4$ whenever $W \to 0$ with $\liminf W \ln k_- > 2010$ (Corollary 2).
3. Two unconditional bounds in the Task's polynomial shrinking-lead regime (Theorem 3): vanishing of the normalized Hilbert–Schmidt norm of the window-averaged scattering matrix $\bar S_K$ (ideal-lead coupling / vanishing mean mouth reflection) for every $\alpha \in (0, 1)$, and for every $\alpha \in (1/2, 1)$ (the Fresnel regime $K W_K^2 \to \infty$) the existence of at least $(c_1 - o(1)) K^{2\alpha - 1}$ nearly fully transmitted eigenvalues and $(c_0 - o(1)) K^{2\alpha - 1}$ nearly fully reflected eigenvalues, with resulting quantitative bounds on $\bar g_K$, $\bar p_K$, and $\bar F_K$.

**Logical dependencies.** Sections 2–6 (Proposition 2.2, Proposition 2.4, Theorem 1, Corollary 1, and Theorem 3) are completely self-contained beyond standard textbook analysis (Riesz representation, Rellich–Kondrachov and the divergence theorem on bounded Lipschitz domains, the analytic Fredholm theorem, the spectral theorem for self-adjoint operators, and Plancherel's theorem). Section 7 (Theorem 2 and Corollary 2) additionally invokes one published source, Demers and Zhang [6] (Theorems 2.2 and 2.5, Sections 2.3.A, 3.1–3.3, 3.6(ii), and 6.1, Lemma 3.2(b), and Lemma 3.4, read in the `arXiv:1210.1261v1` version). All other references [1–5, 7] are cited strictly for context and attribution. No proof step is computer-assisted; the accompanying script `verify.py` provides independent symbolic, exact-rational, and certified ball-arithmetic verification of the identities, constants, and inequalities (see Section 8).

### 1.3. Main statements

**Theorem 1 (Uniform quantitative semiclassical limit).** *For every $W \in (0, 0.4)$, the classical transmission probability satisfies*
$$
\frac{500}{761\sqrt{761}}\, W \le p_{\mathrm{trans}}(W) \le 1 - \frac{3}{80}\, W. \tag{2}
$$
*Moreover, for every $s \ge 0$ there exists $k_0(s) \ge 10$ (independent of $W$ and $N$) such that for every $W \in (0, 0.4)$ and every integer $N \ge 1$ with $k_- := \zeta_N = N\pi/W \ge k_0(s)$, there is an open set $E_{W, N} \subset (\zeta_N, \zeta_{N+1})$ with $|E_{W, N}| \le k_-^{-s-1}$ such that for all $k \in (\zeta_N, \zeta_{N+1}) \setminus E_{W, N}$,*
$$
\left| \frac{g(k)}{N} - p_{\mathrm{trans}}(W) \right| \le \frac{500}{W \ln k}, \qquad \frac{p(k)}{N} \le \frac{125}{W \ln k}, \qquad W_1(\mu_k, \nu_W) \le \frac{1000}{W \ln k}. \tag{3}
$$
*Consequently, for every Lebesgue measurable set $I \subset (\zeta_N, \zeta_{N+1})$ with $|I| \ge k_-^{-s}$,*
$$
\left| \frac{\bar g(I)}{N} - p_{\mathrm{trans}}(W) \right| \le \frac{501}{W \ln k_-}, \qquad \frac{\bar p(I)}{N} \le \frac{126}{W \ln k_-}, \qquad W_1(\bar\mu_I, \nu_W) \le \frac{1001}{W \ln k_-}. \tag{4}
$$

**Corollary 1 (Milestone 4(b) and self-contained Fano-factor bound).** *Let $s \ge 0$, $W \in (0, 0.4)$, and $N \ge 1$ with $k_- = N\pi/W \ge k_0(s)$ and $W \ln k_- \ge 1002 / p_{\mathrm{trans}}(W)$. Then for every measurable $I \subset (\zeta_N, \zeta_{N+1})$ with $|I| \ge k_-^{-s}$, we have $\bar g(I) \ge \frac{1}{2} p_{\mathrm{trans}}(W) N > 0$ and*
$$
\bar F(I) \le \frac{252}{p_{\mathrm{trans}}(W)\, W \ln k_-}. \tag{5}
$$
*In particular:*
1. *For every fixed $W \in (0, 0.4)$, every $s \ge 0$, and every sequence of measurable windows $I_N \subset (N\pi/W, (N+1)\pi/W)$ with $|I_N| \ge (N\pi/W)^{-s}$ (including $I_N = [(N + \frac{1}{4})\pi/W, (N + \frac{3}{4})\pi/W]$ and $I_N = (N\pi/W, (N+1)\pi/W)$ for $s = 0$), as $N \to \infty$ we have $\bar g(I_N)/N \to p_{\mathrm{trans}}(W) \in (0, 1)$, $\bar F(I_N) = O_W(1/\ln N) \to 0$, and $\bar\mu_{I_N} \rightharpoonup \nu_W$. Taking any $s > 0$, the union $E_W := \bigcup_{N : \zeta_N \ge k_0(s)} E_{W, N}$ has finite Lebesgue measure, and as $k \to \infty$ in $(0, \infty) \setminus (E_W \cup \frac{\pi}{W}\mathbb{Z})$ (with $N = \lfloor kW/\pi \rfloor$), $g(k)/N \to p_{\mathrm{trans}}(W)$, $p(k)/g(k) \to 0$, and $\mu_k \rightharpoonup \nu_W$.*
2. *For any sequence $(W_m, N_m)$ with $W_m \in (0, 0.4)$, $N_m \in \mathbb{N}$, $k_{-, m} := N_m \pi / W_m \to \infty$, and $W_m^2 \ln k_{-, m} \to \infty$, and any measurable $I_m \subset (N_m \pi / W_m, (N_m + 1)\pi / W_m)$ with $|I_m| \ge k_{-, m}^{-s}$, we have $\bar F(I_m) \to 0$.*

**Theorem 2 (Classical small-hole limit).** *We have*
$$
\lim_{W \to 0^+} p_{\mathrm{trans}}(W) = \frac{1}{2}. \tag{6}
$$
*In particular, $p_* := \inf_{W \in (0, 0.4)} p_{\mathrm{trans}}(W) > 0$.*

**Corollary 2 (Full Ehrenfest-dominated regime and logarithmic-width threshold).** *Fix $s \ge 0$.*
1. *For all $W \in (0, 0.4)$ and $N \ge 1$ with $k_- = N\pi/W \ge k_0(s)$ and $W \ln k_- \ge 1002 / p_*$, and every measurable $I \subset (\zeta_N, \zeta_{N+1})$ with $|I| \ge k_-^{-s}$, we have $\bar g(I) > 0$ and $\bar F(I) \le 252 / (p_* W \ln k_-)$.*
2. *For any sequence $(W_m, N_m)$ with $W_m \in (0, 0.4)$, $N_m \in \mathbb{N}$, $W_m \to 0$, $k_{-, m} := N_m \pi / W_m$, and $W_m \ln k_{-, m} \to \infty$, and any measurable $I_m \subset (N_m \pi / W_m, (N_m + 1)\pi / W_m)$ with $|I_m| \ge k_{-, m}^{-s}$,*
$$
\lim_{m \to \infty} \frac{\bar g(I_m)}{N_m} = \frac{1}{2}, \qquad \lim_{m \to \infty} \bar F(I_m) = 0, \qquad \bar\mu_{I_m} \rightharpoonup \frac{1}{2}\delta_0 + \frac{1}{2}\delta_1. \tag{7}
$$
3. *If $W_m \in (0, 0.4)$, $N_m \in \mathbb{N}$, $W_m \to 0$, $k_{-, m} := N_m \pi / W_m$, and $\liminf_{m \to \infty} W_m \ln k_{-, m} \ge A > 2010$, then for any measurable $I_m \subset (N_m \pi / W_m, (N_m + 1)\pi / W_m)$ with $|I_m| \ge k_{-, m}^{-s}$, we have $\bar g(I_m) > 0$ for all sufficiently large $m$ and*
$$
\limsup_{m \to \infty} \bar F(I_m) \le \frac{252}{A - 1002} < \frac{1}{4}. \tag{8}
$$

**Theorem 3 (Shrinking-lead bounds and the Task's scaling).**
*(a) (Vanishing mean scattering matrix.) There exists an absolute constant $C > 0$ such that for every $W \in (0, 0.4)$ and every integer $N \ge 1$, setting $I_{W, N} := [(N + \frac{1}{4})\pi/W,\, (N + \frac{3}{4})\pi/W]$ and $\bar S_{W, N} := |I_{W, N}|^{-1} \int_{I_{W, N}} S(k)\, dk$,*
$$
\frac{1}{2N} \|\bar S_{W, N}\|_{\mathrm{HS}}^2 \le C \bigl( N^{-1/6} + W^{1/2} \bigr). \tag{9}
$$
*In particular, in the Task's scaling, for every $\alpha \in (0, 1)$, letting $\bar S_K := |I_K|^{-1} \int_{I_K} S(k)\, dk$, we have $(2 N_K)^{-1} \|\bar S_K\|_{\mathrm{HS}}^2 = O_\alpha(K^{-\alpha/6} + K^{-(1-\alpha)/2}) \to 0$ and $(2 N_K)^{-1} \operatorname{Tr}(I_{2N_K} - \bar S_K \bar S_K^\dagger) \to 1$ as $K \to \infty$.*

*(b) (Prompt-path noiseless channels in the Fresnel regime.) Set*
$$
c_1 := \frac{4000\pi}{761\sqrt{761}}, \qquad c_0 := \frac{375\pi}{52\bigl(26 - 3\sqrt{26}\bigr)}.
$$
*In the Task's scaling, fix $\alpha \in (1/2, 1)$ and $s \ge 0$. For all sufficiently large $K$, there exists a Borel set $E_K \subset I_K$ (relatively open in $I_K$) with $|E_K| \le K^{-s-1}$ such that*
$$
\liminf_{K \to \infty} \inf_{k \in I_K \setminus E_K} \frac{\#\{ n \le N_K : T_n(k) \ge 1 - K^{-1/16} \}}{K^{2\alpha - 1}} \ge c_1, \qquad \liminf_{K \to \infty} \inf_{k \in I_K \setminus E_K} \frac{\#\{ n \le N_K : T_n(k) \le K^{-1/16} \}}{K^{2\alpha - 1}} \ge c_0. \tag{10}
$$
*Consequently, $\bar g_K > 0$ for all sufficiently large $K$, and*
$$
\liminf_{K \to \infty} \frac{\bar g_K}{K^{2\alpha - 1}} \ge c_1, \qquad \limsup_{K \to \infty} \frac{\bar p_K - \frac{1}{4} N_K}{K^{2\alpha - 1}} \le -\frac{c_1 + c_0}{4}, \qquad \limsup_{K \to \infty} \frac{\bar F_K - 1}{K^{\alpha - 1}} \le -c_1. \tag{11}
$$

---

## 2. Waveguide scattering foundations and spectral-density bounds

Fix $W \in (0, 0.4)$. Note that $\zeta_1 = \pi/W > 5\pi/2 > 7$. Let $H := -\Delta_{\Omega_W}$ be the self-adjoint Dirichlet Laplacian on $L^2(\Omega_W)$, defined via the Friedrichs representation of the closed nonnegative quadratic form $(u, v) \mapsto \int_{\Omega_W} \nabla u \cdot \nabla \overline{v}\, dx$ with form domain $H_0^1(\Omega_W)$. For each $L \ge 1$, $\Omega_L$ is a bounded connected Lipschitz domain (its boundary is the union of the circle $C_0 \subset [0.2, 0.8]^2$ and a simple closed orthogonal polygon whose $12$ vertices are pairwise separated by at least $\min(W, 0.2) > 0$). Define the closed subspace
$$
V_L := \bigl\{ u \in H^1(\Omega_L) : u = 0 \text{ on } \partial\Omega_L \setminus (\Sigma_{1, L} \cup \Sigma_{2, L}) \bigr\}.
$$
For $u \in V_L$, $l \in \{1, 2\}$, and $n \ge 1$, let $u_{ln}(\xi) := \int_0^W u(\xi, \eta) \varphi_n(\eta)\, d\eta$ for $\xi \in [0, L]$ (in the coordinates of lead $l$).

**Lemma 2.1 (Modal trace and Caccioppoli estimates).** *Let $L \ge 1$ and $u \in V_L$. For each $l \in \{1, 2\}$, writing $S_{l, a, b} := (a, b) \times (0, W)$ in lead $l$, we have $u_{ln} \in H^1(0, L)$ for all $n \ge 1$,*
$$
\int_a^b \int_0^W |\nabla u|^2\, d\eta\, d\xi = \sum_{n=1}^{\infty} \int_a^b \bigl( |u_{ln}'(\xi)|^2 + \zeta_n^2 |u_{ln}(\xi)|^2 \bigr)\, d\xi \qquad (0 \le a < b \le L), \tag{12}
$$
*and*
$$
\sum_{n=1}^{\infty} \zeta_n |u_{ln}(L)|^2 \le 2 \|u\|_{H^1(S_{l, L-1, L})}^2, \qquad \sum_{n=1}^{\infty} \zeta_n |u_{ln}(0)|^2 \le 2 \|u\|_{H^1(S_{l, 0, 1})}^2. \tag{13}
$$
*Furthermore, if $\psi \in V_2$ satisfies $\int_{\Omega_2} (\nabla \psi \cdot \nabla \overline{w} - k^2 \psi \overline{w})\, dx = 0$ for all $w \in H_0^1(\Omega_2)$ with $k \ge 7$, then for each $l \in \{1, 2\}$,*
$$
\sum_{n=1}^{\infty} |\psi_{ln}(0)|^2 \le 3 k \|\psi\|_{L^2(\Omega_2)}^2. \tag{14}
$$

*Proof.* By Fubini's theorem and the vanishing trace on $\eta \in \{0, W\}$, $u_{ln} \in H^1(0, L)$ with $u_{ln}'(\xi) = \int_0^W \partial_\xi u(\xi, \eta) \varphi_n(\eta)\, d\eta$, and $u(\xi, \cdot) \in H_0^1(0, W)$ for a.e. $\xi \in (0, L)$. For any $h \in H_0^1(0, W)$, $\int_0^W h'\, d\eta = 0$ and $\int_0^W h'(\eta) \sqrt{2/W}\cos(\zeta_n \eta)\, d\eta = \zeta_n \int_0^W h(\eta) \varphi_n(\eta)\, d\eta$ by integration by parts; since $\{W^{-1/2}\} \cup \{\sqrt{2/W}\cos(\zeta_n \cdot)\}_{n \ge 1}$ is an orthonormal basis of $L^2(0, W)$, Parseval's identity in $\eta$ and Tonelli's theorem give (12).

Set $g_n(\xi) := (\xi - L + 1) u_{ln}(\xi)$ on $[L-1, L]$. Then $g_n(L-1) = 0$, $g_n(L) = u_{ln}(L)$, and $|g_n'|^2 \le 2|u_{ln}'|^2 + 2|u_{ln}|^2$, so
$$
\zeta_n |u_{ln}(L)|^2 = \int_{L-1}^{L} 2 \zeta_n \operatorname{Re}\bigl(\overline{g_n} g_n'\bigr)\, d\xi \le \int_{L-1}^{L} \bigl(|g_n'|^2 + \zeta_n^2 |g_n|^2\bigr)\, d\xi \le 2 \int_{L-1}^{L} \bigl(|u_{ln}'|^2 + (1 + \zeta_n^2)|u_{ln}|^2\bigr)\, d\xi.
$$
Summing over $n \ge 1$ and using (12) yields the first inequality in (13); replacing $g_n$ by $(1 - \xi) u_{ln}(\xi)$ on $[0, 1]$ yields the second.

For (14), note the pointwise identity for any real-valued Lipschitz function $\chi$ and $H^1$ function $\psi$:
$$
|\nabla(\chi \psi)|^2 = \operatorname{Re}\bigl(\nabla \psi \cdot \nabla(\chi^2 \overline{\psi})\bigr) + |\nabla \chi|^2 |\psi|^2. \tag{15}
$$
Choose $\chi \in C^\infty(\overline{\Omega_2}; [0, 1])$ equal to $1$ on $\Omega_1$, depending only on $\xi$ in the leads, vanishing for $\xi \ge 7/4$, and satisfying $|\nabla \chi| \le 2$. Then $\chi^2 \psi \in H_0^1(\Omega_2)$, so integrating (15) and using the weak equation for $\psi$ gives
$$
\|\nabla \psi\|_{L^2(\Omega_1)}^2 \le \|\nabla(\chi \psi)\|_{L^2(\Omega_2)}^2 = k^2 \|\chi \psi\|_{L^2(\Omega_2)}^2 + \||\nabla \chi| \psi\|_{L^2(\Omega_2)}^2 \le (k^2 + 4) \|\psi\|_{L^2(\Omega_2)}^2.
$$
On $S_{l, 0, 1}$, $|\psi_{ln}(0)|^2 = -\int_0^1 \partial_\xi((1-\xi)|\psi_{ln}|^2)\, d\xi \le \int_0^1 |\psi_{ln}|^2\, d\xi + 2 \|\psi_{ln}\|_{L^2(0,1)} \|\psi_{ln}'\|_{L^2(0,1)}$. Summing over $n \ge 1$ and applying Cauchy–Schwarz gives
$$
\sum_{n=1}^{\infty} |\psi_{ln}(0)|^2 \le \|\psi\|_{L^2(\Omega_1)}^2 + 2 \|\psi\|_{L^2(\Omega_1)} \|\nabla \psi\|_{L^2(\Omega_1)} \le \bigl(1 + 2\sqrt{k^2 + 4}\bigr) \|\psi\|_{L^2(\Omega_2)}^2 \le 3 k \|\psi\|_{L^2(\Omega_2)}^2,
$$
since for $k \ge 7$, $(3k - 1)^2 - 4(k^2 + 4) = 5k^2 - 6k - 15 \ge 245 - 42 - 15 = 188 > 0$. $\square$

For an integer $N \ge 1$, define the connected open slit plane
$$
\mathcal{D}_N := \mathbb{C} \setminus \bigl((-\infty, \zeta_N^2] \cup [\zeta_{N+1}^2, +\infty)\bigr),
$$
and write $\mathbb{C}_+ := \{E \in \mathbb{C} : \operatorname{Im} E > 0\} \subset \mathcal{D}_N$. Using the principal branch of the square root on $\mathbb{C} \setminus (-\infty, 0]$ (with positive real part), define holomorphic functions on $\mathcal{D}_N$ by
$$
k_n(E) := \sqrt{E - \zeta_n^2}, \quad \mu_n(E) := -i k_n(E) \quad (1 \le n \le N), \qquad \mu_n(E) := \sqrt{\zeta_n^2 - E} \quad (n > N),
$$
and $k_n(E)^{1/2} := \sqrt{k_n(E)}$ (principal branch, holomorphic and nonvanishing on $\mathcal{D}_N$ since $\operatorname{Re} k_n(E) > 0$). Then $\mu_n(E)^2 = \zeta_n^2 - E$ for all $n \ge 1$. For $E = k^2 \in (\zeta_N^2, \zeta_{N+1}^2)$, we have $k_n(E) = k_n$, $\mu_n(E) = -i k_n$ ($n \le N$), and $\mu_n(E) = \kappa_n$ ($n > N$). For $E \in \mathbb{C}_+$, we have $\operatorname{Re} k_n(E) > 0$ and $\operatorname{Im} k_n(E) > 0$ ($n \le N$), and $\operatorname{Re} \mu_n(E) > 0$ and $\operatorname{Im} \mu_n(E) < 0$ for every $n \ge 1$ (since $\arg(E - \zeta_n^2) \in (0, \pi)$ and $\arg(\zeta_n^2 - E) \in (-\pi, 0)$).

For $L \ge 1$ and $E \in \mathcal{D}_N$, define on $V_L \times V_L$ the sesquilinear forms
$$
a_{0, L}(u, v) := \int_{\Omega_L} (\nabla u \cdot \nabla \overline{v} + u \overline{v})\, dx + \sum_{l=1}^{2} \sum_{n=1}^{\infty} \zeta_n u_{ln}(L) \overline{v_{ln}(L)},
$$
and
$$
a_{E, L}(u, v) := \int_{\Omega_L} (\nabla u \cdot \nabla \overline{v} - E u \overline{v})\, dx + \sum_{l=1}^{2} \sum_{n=1}^{\infty} \mu_n(E) u_{ln}(L) \overline{v_{ln}(L)}.
$$

**Proposition 2.2 (Waveguide scattering and Dirichlet-to-Neumann reduction).** *Fix $W \in (0, 0.4)$ and $N \ge 1$.*
1. *For each $L \ge 1$, $a_{0, L}$ is an inner product on $V_L$ equivalent to the $H^1(\Omega_L)$ inner product, and $a_{E, L}(u, v) = a_{0, L}((I + K_L(E))u, v)$ for a holomorphic family of compact operators $K_L : \mathcal{D}_N \to \mathcal{L}(V_L)$. The inverse $(I + K_L(E))^{-1}$ is meromorphic on $\mathcal{D}_N$ with isolated poles (and no poles in $\mathbb{C}_+$). For every $E \in \mathbb{C}_+$ and $f \in L^2(\Omega_L)$ (extended by $0$ to $\Omega_W$), the unique solution $u \in V_L$ of $a_{E, L}(u, v) = \int_{\Omega_L} f \overline{v}\, dx$ ($\forall v \in V_L$) satisfies $u = ((H - E)^{-1} f)|_{\Omega_L}$.*
2. *For each $j \in \{1, 2\}$ and $1 \le m \le N$, there exists a family of functions $\psi_{jm}(\cdot; E)$ indexed by $E \in \mathbb{C}_+ \cup (\zeta_N^2, \zeta_{N+1}^2)$, and a matrix-valued function $\mathcal{S}(E) = (\mathcal{S}_{ln, jm}(E)) \in \mathbb{C}^{2N \times 2N}$, such that for every $L \ge 1$, $E \mapsto \psi_{jm}(\cdot; E)|_{\Omega_L} \in V_L$ and $E \mapsto \mathcal{S}(E)$ extend holomorphically to an open neighborhood of $\mathbb{C}_+ \cup (\zeta_N^2, \zeta_{N+1}^2)$ in $\mathcal{D}_N$, satisfy*
$$
a_{E, L}\bigl(\psi_{jm}(\cdot; E), v\bigr) = -2i\, k_m(E)^{1/2} e^{-i k_m(E) L} \overline{v_{jm}(L)} \qquad \forall v \in V_L, \tag{16}
$$
*solve $-\Delta \psi_{jm}(\cdot; E) = E \psi_{jm}(\cdot; E)$ weakly in $\Omega_W$ with trace $0$ on $\partial\Omega_W$, and have modal coefficients in each lead $l \in \{1, 2\}$ for all $\xi \ge 0$ given by*
$$
\psi_{jm, ln}(\xi; E) = \begin{cases} \delta_{lj}\delta_{nm}\, k_m(E)^{-1/2} e^{-i k_m(E) \xi} + \mathcal{S}_{ln, jm}(E)\, k_n(E)^{-1/2} e^{i k_n(E) \xi}, & 1 \le n \le N, \\ \psi_{jm, ln}(0; E)\, e^{-\mu_n(E) \xi}, & n > N. \end{cases} \tag{17}
$$
3. *For every $k \in (\zeta_N, \zeta_{N+1})$, $\psi_{jm}(\cdot; k^2)$ is a scattering solution in the sense of (1), the scattering matrix $S(k) := \mathcal{S}(k^2)$ is uniquely determined by (1) (independent of the choice of scattering solution), $S(k) \in U(2N)$, $S(k)^T = S(k)$, and $k \mapsto S(k)$ is real-analytic on $(\zeta_N, \zeta_{N+1})$. Moreover, $\mathcal{S}(E)^T = \mathcal{S}(E)$ for all $E \in \mathbb{C}_+ \cup (\zeta_N^2, \zeta_{N+1}^2)$.*

*Proof.* (1) By (13), $\|u\|_{H^1(\Omega_L)}^2 \le a_{0, L}(u, u) \le 3 \|u\|_{H^1(\Omega_L)}^2$, so $(V_L, a_{0, L})$ is a Hilbert space and $|u_{ln}(L)| \le \zeta_n^{-1/2} \|u\|_{a_{0, L}}$. Write $a_{E, L}(u, v) - a_{0, L}(u, v) = -(E + 1) \int_{\Omega_L} u \overline{v}\, dx + \sum_{l=1}^2 \sum_{n=1}^\infty (\mu_n(E) - \zeta_n) u_{ln}(L) \overline{v_{ln}(L)}$. On any compact subset $\mathcal{K} \subset \mathcal{D}_N$ with $\sup_{\mathcal{K}} |E| \le M$, for every $n > N$ with $\zeta_n^2 \ge 2M$ we have $\operatorname{Re}(\zeta_n^2 - E) \ge \zeta_n^2/2 > 0$, hence $\operatorname{Re} \mu_n(E) > 0$, $|\mu_n(E) + \zeta_n| \ge \zeta_n$, and $|\mu_n(E) - \zeta_n| = |E|/|\mu_n(E) + \zeta_n| \le M/\zeta_n$. Thus the Riesz operator of the $(l, n)$ term has rank at most $1$ and operator norm at most $|\mu_n(E) - \zeta_n|/\zeta_n \le M/\zeta_n^2 = O(n^{-2})$, so the series converges uniformly in $\mathcal{L}(V_L)$ on $\mathcal{K}$ to a holomorphic compact-operator-valued function. The Riesz operator of $(u, v) \mapsto \int_{\Omega_L} u \overline{v}\, dx$ is compact by the Rellich–Kondrachov theorem on $\Omega_L$. Hence $K_L(E)$ is compact and holomorphic on $\mathcal{D}_N$.

For $E \in \mathbb{C}_+$, if $(I + K_L(E)) u = 0$, then
$$
0 = -\operatorname{Im} a_{E, L}(u, u) = (\operatorname{Im} E) \|u\|_{L^2(\Omega_L)}^2 + \sum_{l=1}^{2} \sum_{n=1}^{\infty} \bigl(-\operatorname{Im} \mu_n(E)\bigr) |u_{ln}(L)|^2 \ge (\operatorname{Im} E) \|u\|_{L^2(\Omega_L)}^2,
$$
so $u = 0$. By the Fredholm alternative, $I + K_L(E)$ is invertible for every $E \in \mathbb{C}_+$; by the analytic Fredholm theorem, $(I + K_L(E))^{-1}$ is meromorphic on $\mathcal{D}_N$ with isolated poles (and finite-rank principal parts), and none in $\mathbb{C}_+$.

Given $E \in \mathbb{C}_+$ and $f \in L^2(\Omega_L)$, let $u \in V_L$ solve $a_{E, L}(u, v) = \int_{\Omega_L} f \overline{v}\, dx$, and extend $u$ to $\tilde u$ on $\Omega_W$ by setting $\tilde u(\xi, \eta) := \sum_{n=1}^\infty u_{ln}(L) e^{-\mu_n(E)(\xi - L)} \varphi_n(\eta)$ for $\xi > L$ in lead $l$. Since $\operatorname{Re} \mu_n(E) > 0$ for all $n$ and $\mu_n(E)/\zeta_n \to 1$, there exists $C_E < \infty$ with $(1 + |\mu_n(E)|^2 + \zeta_n^2)/(2 \operatorname{Re} \mu_n(E)) \le C_E \zeta_n$ for all $n \ge 1$. By (13), $\tilde u \in H^1((L, \infty) \times (0, W))$ with trace $0$ on $\eta \in \{0, W\}$ and matching trace $u|_{\Sigma_{l, L}}$ at $\xi = L$, so $\tilde u \in H^1(\Omega_W)$ with trace $0$ on $\partial\Omega_W$. Multiplying $\tilde u$ by smooth cutoffs $\chi_r(\xi)$ equal to $1$ on $\xi \le r$ and $0$ on $\xi \ge r+1$ gives $\chi_r \tilde u \in H_0^1(\Omega_{r+1}) \subset H_0^1(\Omega_W)$ converging to $\tilde u$ in $H^1(\Omega_W)$ as $r \to \infty$, so $\tilde u \in H_0^1(\Omega_W)$. For any $w \in C_c^\infty(\Omega_W)$, integrating by parts in $\xi$ on $[L, \infty)$ for each mode $n$ gives
$$
\int_L^\infty \bigl( -\mu_n(E) e^{-\mu_n(E)(\xi - L)} \overline{w_{ln}'(\xi)} + (\zeta_n^2 - E) e^{-\mu_n(E)(\xi - L)} \overline{w_{ln}(\xi)} \bigr)\, d\xi = \mu_n(E) \overline{w_{ln}(L)},
$$
since $\mu_n(E)^2 = \zeta_n^2 - E$. Multiplying by $u_{ln}(L)$, summing over $l, n$ (justified by (12)–(13) and Cauchy–Schwarz), and adding the integral over $\Omega_L$ gives $\int_{\Omega_W} (\nabla \tilde u \cdot \nabla \overline{w} - E \tilde u \overline{w})\, dx = a_{E, L}(u, w|_{\Omega_L}) = \int_{\Omega_W} f \overline{w}\, dx$. By density of $C_c^\infty(\Omega_W)$ in $H_0^1(\Omega_W)$, $\tilde u \in D(H)$ and $(H - E)\tilde u = f$.

(2) and (3) Fix $L \ge 1$. Let $g_{jm, L}(E) \in V_L$ be the Riesz representative of the bounded conjugate-linear functional $v \mapsto -2i k_m(E)^{1/2} e^{-i k_m(E) L} \overline{v_{jm}(L)}$; then $g_{jm, L}$ is holomorphic on $\mathcal{D}_N$. Define the meromorphic $V_L$-valued function $\psi_{jm}^{(L)}(E) := (I + K_L(E))^{-1} g_{jm, L}(E)$ and the meromorphic scalar functions
$$
\mathcal{S}_{ln, jm}^{(L)}(E) := e^{-i k_n(E) L} \Bigl( k_n(E)^{1/2} \psi_{jm, ln}^{(L)}(L; E) - \delta_{lj}\delta_{nm} e^{-i k_m(E) L} \Bigr) \qquad (1 \le n \le N).
$$
At any non-pole $E \in \mathcal{D}_N$, extend $\psi_{jm}^{(L)}(E)$ to $\xi > L$ by setting its $(l, n)$ mode to $\delta_{lj}\delta_{nm} k_m(E)^{-1/2} e^{-i k_m(E)\xi} + \mathcal{S}_{ln, jm}^{(L)}(E) k_n(E)^{-1/2} e^{i k_n(E)\xi}$ for $n \le N$ and $\psi_{jm, ln}^{(L)}(L; E) e^{-\mu_n(E)(\xi - L)}$ for $n > N$. Since $\operatorname{Re} \mu_n(E) > 0$ for all $n > N$ (principal branch) and $\mu_n(E)/\zeta_n \to 1$, this extension lies in $V_{L'}$ for every $L' > L$. Moreover, for any $w \in C_c^\infty(\Omega_W)$, the same modal integration by parts on $[L, \infty)$ gives (using $(\partial_\xi - i k_m(E))(k_m(E)^{-1/2} e^{-i k_m(E)\xi}) = -2i k_m(E)^{1/2} e^{-i k_m(E)\xi}$) that $\int_{\Omega_W} (\nabla \psi_{jm}^{(L)} \cdot \nabla \overline{w} - E \psi_{jm}^{(L)} \overline{w})\, dx = 0$. Testing against $\rho(\xi) \varphi_n(\eta) \in H_0^1(\Omega_W)$ for arbitrary $\rho \in C_c^\infty((0, \infty))$ shows that $f_{ln}(\xi) := \psi_{jm, ln}^{(L)}(\xi; E) \in H^1_{\mathrm{loc}}([0, \infty))$ solves $-f_{ln}'' + (\zeta_n^2 - E) f_{ln} = 0$ on $(0, \infty)$. By ODE uniqueness from $(L, \infty)$ and continuity at $\xi = 0$, (17) holds for all $\xi \ge 0$.

Conversely, if $\psi$ is any function with $\psi|_{\Omega_{L'}} \in V_{L'}$ for all $L' \ge 1$, solving $-\Delta \psi = E \psi$ weakly in $\Omega_W$ and having modal coefficients of the form (17) (with some coefficients $\tilde S_{ln, jm}$), then for any $v \in V_L$, extend $v$ to $\tilde v$ on $\Omega_{L+1}$ by setting $\tilde v(\xi, \eta) := (L + 1 - \xi) \sum_{n=1}^\infty v_{ln}(L) e^{-\zeta_n(\xi - L)} \varphi_n(\eta)$ on $S_{l, L, L+1}$. Since $\tilde v_{ln}(\xi) = (L + 1 - \xi) v_{ln}(L) e^{-\zeta_n(\xi - L)}$ satisfies $|\tilde v_{ln}'|^2 \le 2(1 + \zeta_n^2) |v_{ln}(L)|^2 e^{-2\zeta_n(\xi - L)}$ and $1 + \zeta_n^2 \le 2\zeta_n^2$ (as $\zeta_n > 7$), we have $\|\tilde v\|_{H^1(S_{l, L, L+1})}^2 \le 3 \sum_{n=1}^\infty \zeta_n |v_{ln}(L)|^2 < \infty$ by (13), with $\tilde v_{ln}(L) = v_{ln}(L)$ and $\tilde v_{ln}(L+1) = 0$; hence $\tilde v \in H_0^1(\Omega_{L+1})$. Testing the weak equation against $\tilde v$ gives
$$
0 = \int_{\Omega_L} (\nabla \psi \cdot \nabla \overline{v} - E \psi \overline{v})\, dx + \sum_{l=1}^{2} \sum_{n=1}^{\infty} \int_L^{L+1} \bigl(\psi_{ln}'(\xi) \overline{\tilde v_{ln}'(\xi)} + (\zeta_n^2 - E)\psi_{ln}(\xi) \overline{\tilde v_{ln}(\xi)}\bigr)\, d\xi.
$$
Integrating by parts in $\xi$ using $\psi_{ln}'' = (\zeta_n^2 - E)\psi_{ln}$ yields $\int_L^{L+1} (\psi_{ln}' \overline{\tilde v_{ln}'} + \psi_{ln}'' \overline{\tilde v_{ln}})\, d\xi = -\psi_{ln}'(L) \overline{v_{ln}(L)}$ (the series over $n$ converges absolutely by (13) and (17)), so adding $\sum_{l, n} \mu_n(E) \psi_{ln}(L) \overline{v_{ln}(L)}$ and using $\psi_{ln}'(L) + \mu_n(E)\psi_{ln}(L) = -2i \delta_{lj}\delta_{nm} k_m(E)^{1/2} e^{-i k_m(E) L}$ shows that $\psi|_{\Omega_L}$ satisfies (16). In particular:
- At any $E = k^2 \in (\zeta_N^2, \zeta_{N+1}^2)$, the difference $w$ of two scattering solutions for the same $(j, m)$ satisfies $a_{k^2, L}(w, w) = 0$, so $0 = -\operatorname{Im} a_{k^2, L}(w, w) = \sum_{l=1}^2 \sum_{n=1}^N k_n |w_{ln}(L)|^2$ (since $\mu_n(k^2) = \kappa_n \in \mathbb{R}$ for $n > N$). Thus $w_{ln}(L) = 0$ for all $n \le N$, proving uniqueness of $S(k)$.
- For any $E \in \mathbb{C}_+$ and any $L, L' \ge 1$, the extension of $\psi_{jm}^{(L)}(E)$ satisfies (16) on $\Omega_{L'}$, so by injectivity of $I + K_{L'}(E)$ we have $\psi_{jm}^{(L)}(E) = \psi_{jm}^{(L')}(E)$ and $\mathcal{S}^{(L)}(E) = \mathcal{S}^{(L')}(E)$; by the identity theorem this holds on all of $\mathcal{D}_N$ away from poles, so we drop the superscript $(L)$.

Now let $E = k^2 \in (\zeta_N^2, \zeta_{N+1}^2)$ be a non-pole of $(I + K_L)^{-1}$. For $a, c \in \mathbb{C}^{2N}$, put $\psi_a := \sum_{j, m} a_{jm} \psi_{jm}(\cdot; E)$ and $\psi_c := \sum_{j, m} c_{jm} \psi_{jm}(\cdot; E)$, and abbreviate $S = \mathcal{S}(E)$. From the definition of $a_{E, L}$ (since $E$ and $\kappa_n$ are real),
$$
a_{E, L}(\psi_a, \psi_c) - \overline{a_{E, L}(\psi_c, \psi_a)} = -2i \sum_{l=1}^{2} \sum_{n=1}^{N} k_n \psi_{a, ln}(L) \overline{\psi_{c, ln}(L)}.
$$
Writing $k_n^{1/2} \psi_{a, ln}(L) = \tilde a_{ln} + \tilde b_{ln}$ with $\tilde a_{ln} := a_{ln} e^{-i k_n L}$, $\tilde b_{ln} := (Sa)_{ln} e^{i k_n L}$, and similarly $k_n^{1/2} \psi_{c, ln}(L) = \tilde c_{ln} + \tilde d_{ln}$, the left-hand side equals $-2i \sum [\tilde a_{ln}(\overline{\tilde c_{ln}} + \overline{\tilde d_{ln}}) + \overline{\tilde c_{ln}}(\tilde a_{ln} + \tilde b_{ln})]$ by (16), while the right-hand side equals $-2i \sum (\tilde a_{ln} + \tilde b_{ln})(\overline{\tilde c_{ln}} + \overline{\tilde d_{ln}})$. Canceling common terms yields $\sum \tilde b_{ln} \overline{\tilde d_{ln}} = \sum \tilde a_{ln} \overline{\tilde c_{ln}}$, i.e., $\langle Sa, Sc \rangle = \langle a, c \rangle$. Hence $S \in U(2N)$. Moreover, $\overline{\psi_a}$ solves $-\Delta \overline{\psi_a} = k^2 \overline{\psi_a}$ with incoming vector $\overline{Sa}$ and outgoing vector $\overline{a}$, so uniqueness gives $S \overline{S} = I_{2N}$; combining with $S^{-1} = S^\dagger = \overline{S}^T$ gives $S^T = S$.

Finally, let $E_0 \in (\zeta_N^2, \zeta_{N+1}^2)$ be any isolated pole of $(I + K_L)^{-1}$. On a punctured real interval $(E_0 - \delta, E_0 + \delta) \setminus \{E_0\} \subset (\zeta_N^2, \zeta_{N+1}^2)$ free of other poles, $\mathcal{S}(E) \in U(2N)$, so $|\mathcal{S}_{ln, jm}(E)| \le 1$. A scalar meromorphic function with a pole of order $q \ge 1$ at $E_0$ is unbounded along $(E_0 - \delta, E_0 + \delta) \setminus \{E_0\}$; hence $\mathcal{S}(E)$ has a removable singularity and is holomorphic on a disk around $E_0$. Consequently, $\psi_{jm, jm}(L; E) = k_m(E)^{-1/2}(e^{-i k_m(E) L} + \mathcal{S}_{jm, jm}(E) e^{i k_m(E) L})$ is bounded near $E_0$. For small $\varepsilon > 0$, setting $E = E_0 + i\varepsilon \in \mathbb{C}_+$ and taking $-\operatorname{Im}$ of (16) with $v = \psi_{jm}(E)$ gives
$$
\varepsilon \|\psi_{jm}(E_0 + i\varepsilon)\|_{L^2(\Omega_L)}^2 \le -\operatorname{Im} a_{E_0 + i\varepsilon, L}\bigl(\psi_{jm}(E_0 + i\varepsilon), \psi_{jm}(E_0 + i\varepsilon)\bigr) \le 2 |k_m(E)|^{1/2} |e^{-i k_m(E) L}| |\psi_{jm, jm}(L; E)| = O(1).
$$
Thus $\|\psi_{jm}(E_0 + i\varepsilon)\|_{L^2(\Omega_L)} = O(\varepsilon^{-1/2})$ as $\varepsilon \downarrow 0$. If the Laurent expansion of $\psi_{jm}(E)$ in $V_L$ at $E_0$ began with $(E - E_0)^{-q} w_{-q}$ for some $q \ge 1$, then $\varepsilon^{-q} \|w_{-q}\|_{L^2(\Omega_L)} = O(\varepsilon^{-1/2})$, forcing $\|w_{-q}\|_{L^2(\Omega_L)} = 0$ and hence $w_{-q} = 0$ in $V_L$. Therefore $\psi_{jm}(\cdot; E)|_{\Omega_L}$ is holomorphic at $E_0$ as well. By continuity in $V_L$ as $E \to E_0$ (for every $L \ge 1$), (16), (17), the weak equation $-\Delta \psi_{jm}(\cdot; E_0) = E_0 \psi_{jm}(\cdot; E_0)$ in $\Omega_W$, consistency across $L$, unitarity $\mathcal{S}(E_0) \in U(2N)$, and symmetry $\mathcal{S}(E_0)^T = \mathcal{S}(E_0)$ hold at $E_0$ too. Taking the connected component containing $\mathbb{C}_+ \cup (\zeta_N^2, \zeta_{N+1}^2)$ of the open domain of holomorphy, the identity theorem gives $\mathcal{S}(E)^T = \mathcal{S}(E)$ there. Since $k \mapsto k^2$ is real-analytic on $(\zeta_N, \zeta_{N+1})$, $S(k) = \mathcal{S}(k^2)$ is real-analytic. $\square$

For $c \in \mathbb{C}^{2N}$ and $E \in \mathbb{C}_+ \cup (\zeta_N^2, \zeta_{N+1}^2)$, write $\psi_c(\cdot; E) := \sum_{j=1}^2 \sum_{m=1}^N c_{jm} \psi_{jm}(\cdot; E)$ and $f_{c, ln}(\xi) := \psi_{c, ln}(\xi; E)$.

**Lemma 2.3 (Weak Green's identity on $\Omega_0$ and dissipative bounds in $\mathbb{C}_+$).** *Fix $W \in (0, 0.4)$ and $N \ge 1$.*
1. *Let $E \in \mathbb{C}_+ \cup (\zeta_N^2, \zeta_{N+1}^2)$ and let $u \in C^\infty(\overline{\Omega_0})$ vanish on $\partial\Omega_0 \setminus (\Sigma_{1,0} \cup \Sigma_{2,0})$ with $u|_{\Sigma_{l, 0}} \in C_c^\infty(0, W)$ for $l = 1, 2$. Set $u_{ln} := \int_0^W u|_{\Sigma_{l,0}}(\eta) \varphi_n(\eta)\, d\eta$ and $u_{ln}' := \int_0^W (\partial_\xi u)|_{\Sigma_{l,0}}(\eta) \varphi_n(\eta)\, d\eta$. Then for every $c \in \mathbb{C}^{2N}$,*
$$
\int_{\Omega_0} \bigl((-\Delta - E) u\bigr)\, \psi_c(\cdot; E)\, dx = \sum_{l=1}^{2} \sum_{n=1}^{\infty} \bigl( u_{ln} f_{c, ln}'(0) - u_{ln}' f_{c, ln}(0) \bigr), \tag{18}
$$
*with the series converging absolutely. In particular, given any subset $\mathcal{N}_0 \subset \{1, \dots, N\}$, define $a, b \in \mathbb{C}^{2N}$ by*
$$
a_{ln} := \frac{1}{2}\bigl(k_n(E)^{1/2} u_{ln} + i k_n(E)^{-1/2} u_{ln}'\bigr), \qquad b_{ln} := \frac{1}{2}\bigl(k_n(E)^{1/2} u_{ln} - i k_n(E)^{-1/2} u_{ln}'\bigr)
$$
*for $n \in \mathcal{N}_0$, and $a_{ln} := b_{ln} := 0$ for $n \in \{1, \dots, N\} \setminus \mathcal{N}_0$. Then*
$$
2i \sum_{l=1}^{2} \sum_{n=1}^{N} \bigl(\mathcal{S}(E) a - b\bigr)_{ln} c_{ln} = \int_{\Omega_0} \bigl((-\Delta - E) u\bigr)\, \psi_c(\cdot; E)\, dx - \sum_{l=1}^{2} \sum_{n \in \mathbb{N} \setminus \mathcal{N}_0} \bigl( u_{ln} f_{c, ln}'(0) - u_{ln}' f_{c, ln}(0) \bigr). \tag{19}
$$
2. *Let $k \in [(N + \frac{1}{4})\pi/W,\, (N + \frac{3}{4})\pi/W]$, let $0 \le \tau \le 1/(8W)$, and put $z := k + i\tau$, $E := z^2$. Then $\|\mathcal{S}(E)\|_{\mathrm{op}} \le 2$, and for $\tau > 0$ and every $c \in \mathbb{C}^{2N}$,*
$$
2 k \tau \|\psi_c(\cdot; E)\|_{L^2(\Omega_0)}^2 + \sum_{l=1}^{2} \sum_{n=N+1}^{\infty} \bigl(-\operatorname{Im} \mu_n(E)\bigr) |f_{c, ln}(0)|^2 \le \frac{3}{2} \|c\|_{\ell^2}^2, \tag{20}
$$
*while for every $1 \le n \le N$, $\operatorname{Re} k_n(E) \ge \sqrt{3k/(4W)}$.*

*Proof.* (1) Extend $u$ to $\tilde u$ on $\Omega_1$ by setting $\tilde u(\xi, \eta) := (1 - \xi) u|_{\Sigma_{l, 0}}(\eta)$ on $S_{l, 0, 1}$. Since $u|_{\Sigma_{l, 0}} \in C_c^\infty(0, W)$, we have $\tilde u \in H_0^1(\Omega_1) \subset V_1$ and $\tilde u|_{\Sigma_{l, 1}} = 0$. Testing (16) (at $L = 1$) against $v = \overline{\tilde u}$ gives
$$
0 = \int_{\Omega_0} (\nabla \psi_c \cdot \nabla u - E \psi_c u)\, dx + \sum_{l=1}^{2} \sum_{n=1}^{\infty} u_{ln} \int_0^1 \bigl(-f_{c, ln}'(\xi) + (\zeta_n^2 - E) f_{c, ln}(\xi)(1 - \xi)\bigr)\, d\xi.
$$
By (17), each $f_{c, ln} \in C^\infty([0, 1])$ satisfies $f_{c, ln}'' = (\zeta_n^2 - E) f_{c, ln}$, so the inner integral equals $\int_0^1 \partial_\xi(f_{c, ln}'(\xi)(1 - \xi))\, d\xi = -f_{c, ln}'(0)$. Since $u|_{\Sigma_{l, 0}} \in C_c^\infty(0, W)$, $\sum_n \zeta_n |u_{ln}|^2 < \infty$, and by (13) and (17), $\sum_{n > N} \zeta_n^{-1} |f_{c, ln}'(0)|^2 = \sum_{n > N} \zeta_n^{-1} |\mu_n(E)|^2 |f_{c, ln}(0)|^2 < \infty$, giving absolute convergence of $\sum |u_{ln} f_{c, ln}'(0)|$. Applying the divergence theorem on the Lipschitz domain $\Omega_0$ to $\psi_c \nabla u \in H^1(\Omega_0; \mathbb{C}^2)$ (using $\psi_c = 0$ on $\partial\Omega_0 \setminus (\Sigma_{1,0} \cup \Sigma_{2,0})$) and Parseval on $\Sigma_{l, 0}$ gives
$$
\int_{\Omega_0} (\nabla \psi_c \cdot \nabla u - E \psi_c u)\, dx = \int_{\Omega_0} \bigl((-\Delta - E) u\bigr) \psi_c\, dx + \sum_{l=1}^{2} \sum_{n=1}^{\infty} u_{ln}' f_{c, ln}(0),
$$
with $\sum |u_{ln}' f_{c, ln}(0)| < \infty$ by Cauchy–Schwarz. Combining the two displays yields (18).

For $n \in \mathcal{N}_0$, we have $u_{ln} = k_n(E)^{-1/2}(a_{ln} + b_{ln})$ and $u_{ln}' = i k_n(E)^{1/2}(-a_{ln} + b_{ln})$, while by (17), $f_{c, ln}(0) = k_n(E)^{-1/2}(c_{ln} + (\mathcal{S}(E)c)_{ln})$ and $f_{c, ln}'(0) = i k_n(E)^{1/2}(-c_{ln} + (\mathcal{S}(E)c)_{ln})$. Hence
$$
u_{ln} f_{c, ln}'(0) - u_{ln}' f_{c, ln}(0) = i(a_{ln} + b_{ln})\bigl(-c_{ln} + (\mathcal{S}(E)c)_{ln}\bigr) - i(-a_{ln} + b_{ln})\bigl(c_{ln} + (\mathcal{S}(E)c)_{ln}\bigr) = 2i\bigl(a_{ln}(\mathcal{S}(E)c)_{ln} - b_{ln} c_{ln}\bigr).
$$
Since $a_{ln} = b_{ln} = 0$ for $n \in \{1, \dots, N\} \setminus \mathcal{N}_0$ and $\mathcal{S}(E)^T = \mathcal{S}(E)$ by Proposition 2.2(3), summing over $l$ and $n \in \mathcal{N}_0$ gives $2i \sum_{l, n \le N} (\mathcal{S}(E) a - b)_{ln} c_{ln}$, proving (19).

(2) For $\tau = 0$, $\|\mathcal{S}(k^2)\|_{\mathrm{op}} = 1 \le 2$ and $k_n^2 = k^2 - \zeta_n^2 \ge (k - \zeta_N)(k + \zeta_N) \ge \frac{\pi}{4W} k > \frac{3k}{4W}$. Assume now $0 < \tau \le 1/(8W)$, so $E = (k^2 - \tau^2) + 2i k \tau \in \mathbb{C}_+$. Since $k \ge \frac{5\pi}{4W} > \frac{\pi}{W}$, we have $\tau^2 \le \frac{1}{64 W^2} < \frac{k}{64 \pi W}$, so for every $1 \le n \le N$,
$$
\operatorname{Re}(E - \zeta_n^2) = k^2 - \zeta_n^2 - \tau^2 \ge \left(\frac{\pi}{4} - \frac{1}{64\pi}\right) \frac{k}{W} > \frac{3k}{4W}.
$$
Write $k_n(E) = \alpha_n + i \beta_n$ with $\alpha_n, \beta_n > 0$. Then $\alpha_n^2 > \alpha_n^2 - \beta_n^2 = \operatorname{Re}(E - \zeta_n^2) > \frac{3k}{4W}$, and $2 \alpha_n \beta_n = 2 k \tau \le \frac{k}{4W} < \frac{1}{3} \alpha_n^2$, so $\beta_n < \frac{1}{6} \alpha_n < \frac{1}{2} \alpha_n$ and $\alpha_n \le |k_n(E)| \le \frac{\sqrt{5}}{2} \alpha_n$.

In (16) at $L = 1$, take $v = \psi_c$ and evaluate the integral over $S_{l, 0, 1}$ mode by mode: using $f_{c, ln}'' = (\zeta_n^2 - E) f_{c, ln}$,
$$
\int_0^1 \bigl(|f_{c, ln}'|^2 + (\zeta_n^2 - E)|f_{c, ln}|^2\bigr)\, d\xi = f_{c, ln}'(1)\overline{f_{c, ln}(1)} - f_{c, ln}'(0)\overline{f_{c, ln}(0)},
$$
where the sum over $n$ converges absolutely by (13) and (17). Since $f_{c, ln}'(1) + \mu_n(E) f_{c, ln}(1)$ equals $-2i k_n(E)^{1/2} c_{ln} e^{-i k_n(E)}$ for $n \le N$ and $0$ for $n > N$, subtracting from $a_{E, 1}(\psi_c, \psi_c)$ cancels all $\xi = 1$ terms and yields
$$
\int_{\Omega_0} \bigl(|\nabla \psi_c|^2 - E |\psi_c|^2\bigr)\, dx = \sum_{l=1}^{2} \sum_{n=1}^{\infty} f_{c, ln}'(0)\overline{f_{c, ln}(0)}.
$$
Taking imaginary parts (with $f_{c, ln}'(0) = -\mu_n(E) f_{c, ln}(0)$ for $n > N$) gives
$$
2 k \tau \|\psi_c\|_{L^2(\Omega_0)}^2 + \sum_{l=1}^{2} \sum_{n=N+1}^{\infty} \bigl(-\operatorname{Im} \mu_n(E)\bigr) |f_{c, ln}(0)|^2 + \sum_{l=1}^{2} \sum_{n=1}^{N} \operatorname{Im}\bigl(f_{c, ln}'(0)\overline{f_{c, ln}(0)}\bigr) = 0.
$$
For $1 \le n \le N$, put $x_{ln} := k_n(E)^{-1/2} c_{ln}$ and $y_{ln} := k_n(E)^{-1/2} (\mathcal{S}(E)c)_{ln}$. Then $f_{c, ln}'(0)\overline{f_{c, ln}(0)} = (-\beta_n + i\alpha_n)(|y_{ln}|^2 - |x_{ln}|^2 + 2i \operatorname{Im}(y_{ln}\overline{x_{ln}}))$, so since $\beta_n < \frac{1}{2}\alpha_n$,
$$
\operatorname{Im}\bigl(f_{c, ln}'(0)\overline{f_{c, ln}(0)}\bigr) = \alpha_n(|y_{ln}|^2 - |x_{ln}|^2) - 2\beta_n \operatorname{Im}(y_{ln}\overline{x_{ln}}) \ge \alpha_n(|y_{ln}|^2 - |x_{ln}|^2) - \frac{\alpha_n}{2}(|y_{ln}|^2 + |x_{ln}|^2) = \frac{\alpha_n}{2}|y_{ln}|^2 - \frac{3\alpha_n}{2}|x_{ln}|^2.
$$
Since $\alpha_n |x_{ln}|^2 \le |k_n(E)| |x_{ln}|^2 = |c_{ln}|^2$ and $\frac{\alpha_n}{2} |y_{ln}|^2 \ge \frac{1}{\sqrt{5}} |(\mathcal{S}(E)c)_{ln}|^2$, and since $-\operatorname{Im} \mu_n(E) > 0$ for all $n > N$, this yields both (20) and $\|\mathcal{S}(E)c\|_{\ell^2}^2 \le \frac{3\sqrt{5}}{2} \|c\|_{\ell^2}^2 < 4 \|c\|_{\ell^2}^2$ (as $45 < 64$). $\square$

**Proposition 2.4 (Bessel inequality and local spectral-density bound).** *Fix $W \in (0, 0.4)$ and $N \ge 1$. For every $f \in L^2(\Omega_W)$ such that $f \overline{\psi_{jm}(\cdot; k^2)} \in L^1(\Omega_W)$ for all $k \in (\zeta_N, \zeta_{N+1})$ and all $(j, m)$,*
$$
\frac{1}{2\pi} \int_{\zeta_N}^{\zeta_{N+1}} \sum_{j=1}^{2} \sum_{m=1}^{N} \left| \int_{\Omega_W} f(x)\, \overline{\psi_{jm}(x; k^2)}\, dx \right|^2 k\, dk \le \|f\|_{L^2(\Omega_W)}^2. \tag{21}
$$
*Moreover, defining the continuous function $\Psi(k) := \bigl(\sum_{j=1}^2 \sum_{m=1}^N \|\psi_{jm}(\cdot; k^2)\|_{L^2(\Omega_2)}^2\bigr)^{1/2}$ on $(\zeta_N, \zeta_{N+1})$, we have*
$$
\int_{\zeta_N}^{\zeta_{N+1}} \Psi(k)^2\, dk \le 18\, \zeta_{N+1} \le 36\, \zeta_N. \tag{22}
$$

*Proof.* First suppose $f$ is supported in $\Omega_L$ for some $L \ge 1$. Let $E = k^2 \in (\zeta_N^2, \zeta_{N+1}^2)$ be a non-pole of $(I + K_L)^{-1}$ (the poles form a discrete, hence Lebesgue-null, subset of $(\zeta_N^2, \zeta_{N+1}^2)$). By Proposition 2.2(1), as $\varepsilon \downarrow 0$, $u_\varepsilon := ((H - (E + i\varepsilon))^{-1} f)|_{\Omega_L}$ converges in $V_L$ to $u_0 \in V_L$ solving $a_{E, L}(u_0, v) = \int_{\Omega_L} f \overline{v}\, dx$ for all $v \in V_L$. Hence
$$
\lim_{\varepsilon \downarrow 0} \operatorname{Im}\bigl\langle (H - (E + i\varepsilon))^{-1} f,\, f \bigr\rangle = \operatorname{Im} \int_{\Omega_L} u_0 \overline{f}\, dx = -\operatorname{Im} a_{E, L}(u_0, u_0) = \sum_{l=1}^{2} \sum_{n=1}^{N} k_n |u_{0, ln}(L)|^2.
$$
On the other hand, comparing $a_{E, L}(u_0, \psi_{jm}(\cdot; E)) - \overline{a_{E, L}(\psi_{jm}(\cdot; E), u_0)}$ via (16) and (17) gives
$$
\int_{\Omega_L} f \overline{\psi_{jm}(\cdot; E)}\, dx - 2i k_m^{1/2} e^{i k_m L} u_{0, jm}(L) = -2i \sum_{l=1}^{2} \sum_{n=1}^{N} k_n^{1/2} u_{0, ln}(L) \bigl(\delta_{lj}\delta_{nm} e^{i k_m L} + \overline{S_{ln, jm}(k)} e^{-i k_n L}\bigr).
$$
Canceling the $e^{i k_m L}$ term, squaring, and summing over $(j, m)$ using $S(k) \in U(2N)$ gives
$$
\sum_{j=1}^{2} \sum_{m=1}^{N} \left| \int_{\Omega_L} f \overline{\psi_{jm}(\cdot; E)}\, dx \right|^2 = 4 \sum_{l=1}^{2} \sum_{n=1}^{N} k_n |u_{0, ln}(L)|^2 = 4 \lim_{\varepsilon \downarrow 0} \operatorname{Im}\bigl\langle (H - (E + i\varepsilon))^{-1} f,\, f \bigr\rangle.
$$
By the spectral theorem for the self-adjoint operator $H$, letting $\sigma_f$ be the spectral measure of $f$ (of total mass $\|f\|_{L^2(\Omega_W)}^2$), we have $\operatorname{Im}\langle (H - (E + i\varepsilon))^{-1} f, f \rangle = \int_{[0, \infty)} \frac{\varepsilon}{(\lambda - E)^2 + \varepsilon^2}\, d\sigma_f(\lambda) \ge 0$, and by Tonelli's theorem,
$$
\frac{1}{\pi} \int_{\zeta_N^2}^{\zeta_{N+1}^2} \operatorname{Im}\bigl\langle (H - (E + i\varepsilon))^{-1} f,\, f \bigr\rangle\, dE \le \int_{[0, \infty)} \left(\frac{1}{\pi} \int_{\mathbb{R}} \frac{\varepsilon}{(\lambda - E)^2 + \varepsilon^2}\, dE\right) d\sigma_f(\lambda) = \|f\|_{L^2(\Omega_W)}^2.
$$
Applying Fatou's lemma as $\varepsilon \downarrow 0$ (along $\varepsilon = 1/r$, $r \in \mathbb{N}$) and substituting $E = k^2$, $dE = 2k\, dk$ yields (21) for $f$ supported in $\Omega_L$. For general $f$ satisfying the hypothesis, apply (21) to $f_L := \mathbf{1}_{\Omega_L} f$ ($L \in \mathbb{N}$); by dominated convergence $\int_{\Omega_L} f \overline{\psi_{jm}} \to \int_{\Omega_W} f \overline{\psi_{jm}}$ for every $k$, and Fatou's lemma as $L \to \infty$ gives (21).

To prove (22), note that $\Psi$ is continuous by Proposition 2.2(2). Define a real-valued Lipschitz weight $\chi$ on $\overline{\Omega_W}$ by $\chi := 1$ on $\Omega_2$ and $\chi(\xi, \eta) := e^{-(\xi - 2)}$ for $\xi \ge 2$ in each lead. Then $0 < \chi \le 1$, $|\nabla \chi| \le \chi$ a.e., and
$$
\|\chi\|_{L^2(\Omega_W)}^2 = |\Omega_0| + 2 W \left(2 + \int_2^\infty e^{-2(\xi - 2)}\, d\xi\right) = 1 - 0.09\pi + 5 W < 1 + 2 = 3.
$$
Fix $k \in (\zeta_N, \zeta_{N+1})$ and $(j, m)$, and write $\psi := \psi_{jm}(\cdot; k^2)$. By (17), $\sup_{r \ge 1} \|\psi\|_{H^1(S_{l, r, r+1})} < \infty$ (since the propagating modes are bounded in $H^1$ uniformly in $r$ and the evanescent modes decay as $e^{-\kappa_n \xi}$), so $\chi \psi \in H_0^1(\Omega_W) \cap L^1(\Omega_W)$ (since $\int_2^\infty e^{-(\xi-2)} \|\psi(\xi, \cdot)\|_{L^2(0,W)}\, d\xi < \infty$). For each $r \ge 3$, let $\eta_r$ be $1$ on $\Omega_r$, $r + 1 - \xi$ on $\xi \in [r, r+1]$, and $0$ on $\xi \ge r+1$. Applying (15) to $\chi_r := \eta_r \chi$ (so $\chi_r^2 \psi \in H_0^1(\Omega_{r+1})$) and letting $r \to \infty$ (as $e^{-2(r-2)} \to 0$) yields
$$
\|\nabla(\chi \psi)\|_{L^2(\Omega_W)}^2 = k^2 \|\chi \psi\|_{L^2(\Omega_W)}^2 + \||\nabla \chi| \psi\|_{L^2(\Omega_W)}^2 \le (k^2 + 1) \|\chi \psi\|_{L^2(\Omega_W)}^2.
$$
Extend $g := \chi \psi$ by $0$ outside $\Omega_W$; since $g \in H_0^1(\Omega_W)$, we have $g \in H^1(\mathbb{R}^2)$ with $\hat g(q) := \int_{\mathbb{R}^2} g(x) e^{-i q \cdot x}\, dx$. Put $R_0 := \sqrt{2(\zeta_{N+1}^2 + 1)}$. By Plancherel's theorem,
$$
\frac{1}{(2\pi)^2} \int_{|q| > R_0} |\hat g(q)|^2\, dq \le \frac{1}{R_0^2} \|\nabla g\|_{L^2(\mathbb{R}^2)}^2 \le \frac{k^2 + 1}{2(\zeta_{N+1}^2 + 1)} \|g\|_{L^2(\mathbb{R}^2)}^2 \le \frac{1}{2} \|g\|_{L^2(\mathbb{R}^2)}^2,
$$
and therefore $\|\psi\|_{L^2(\Omega_2)}^2 \le \|g\|_{L^2(\mathbb{R}^2)}^2 \le \frac{2}{(2\pi)^2} \int_{|q| \le R_0} |\hat g(q)|^2\, dq$. Since $|\hat g(q)| = |\int_{\Omega_W} (\chi(x) e^{i q \cdot x}) \overline{\psi(x)}\, dx|$, $|\chi e^{i q \cdot x} \overline{\psi}| = |\chi \psi| \in L^1(\Omega_W)$, and $(k, q) \mapsto \int_{\Omega_W} \chi(x) e^{i q \cdot x} \overline{\psi_{jm}(x; k^2)}\, dx$ is Borel measurable as the pointwise limit (as $L \to \infty$) of the jointly continuous integrals over $\Omega_L$, summing over $(j, m)$, integrating against $\frac{k\, dk}{2\pi}$ over $(\zeta_N, \zeta_{N+1})$, and applying Tonelli's theorem and (21) to $f_q(x) := \chi(x) e^{i q \cdot x}$ gives
$$
\frac{1}{2\pi} \int_{\zeta_N}^{\zeta_{N+1}} \Psi(k)^2\, k\, dk \le \frac{2}{(2\pi)^2} \int_{|q| \le R_0} \|\chi\|_{L^2(\Omega_W)}^2\, dq = \frac{R_0^2}{2\pi} \|\chi\|_{L^2(\Omega_W)}^2 < \frac{3(\zeta_{N+1}^2 + 1)}{\pi}.
$$
Multiplying by $2\pi / \zeta_N$ and using $\zeta_{N+1} = \frac{N+1}{N} \zeta_N \le 2 \zeta_N$ and $\zeta_N \ge \zeta_1 > 7$ (so $\zeta_{N+1}^2 + 1 \le \frac{3}{2} \zeta_{N+1}^2$) yields
$$
\int_{\zeta_N}^{\zeta_{N+1}} \Psi(k)^2\, dk \le \frac{6(\zeta_{N+1}^2 + 1)}{\zeta_N} \le \frac{9 \zeta_{N+1}^2}{\zeta_N} \le 18\, \zeta_{N+1} \le 36\, \zeta_N. \qquad \square
$$

---

## 3. Classical billiard dynamics, unfolding, and ray-tube stability

### 3.1. Boundary map, Kac's lemma, and unfolding

Set $\partial_{\mathrm{reg}}\Omega_0 := \partial\Omega_0 \setminus \{0, 1\}^2$, which is the disjoint union of the four open unit sides of $(0, 1)^2$ and the circle $C_0$ (of length $2\pi R = \frac{3}{5}\pi$). Let $n(x)$ denote the unit normal to $\partial_{\mathrm{reg}}\Omega_0$ pointing into $\Omega_0$, and parametrize each component by arclength $s$ so that the unit tangent $t(s) := x'(s)$ satisfies $t(s) = n(x(s))^\perp$ (thus $C_0$ is oriented counterclockwise, $\{0\} \times (0, 1)$ is oriented upward with $s = y$, and $\{1\} \times (0, 1)$ is oriented downward). Define the collision phase space
$$
\mathcal{M} := \partial_{\mathrm{reg}}\Omega_0 \times (-1, 1), \qquad d\mu := ds\, d\sigma,
$$
so that $\mu(\mathcal{M}) = 2(4 + \frac{3}{5}\pi) = 8 + \frac{6}{5}\pi < 12$ (since $\pi < 3.15$). For $(s, \sigma) \in \mathcal{M}$, set $\theta := \arcsin\sigma \in (-\pi/2, \pi/2)$ and $v(s, \sigma) := \cos\theta\, n(x(s)) + \sin\theta\, t(s)$, so $v \cdot n(x(s)) = \sqrt{1 - \sigma^2} > 0$ and $v \cdot t(s) = \sigma$. Since $v \cdot n(x(s)) > 0$ and $\Omega_0$ has diameter $\sqrt{2}$, the first exit time $\tau_0(s, \sigma) := \inf\{\tau > 0 : x(s) + \tau v(s, \sigma) \notin \Omega_0\}$ satisfies $0 < \tau_0(s, \sigma) \le \sqrt{2}$, and $p(s, \sigma) := x(s) + \tau_0(s, \sigma) v(s, \sigma) \in \partial\Omega_0$.

Let $\mathcal{S}_+ \subset \mathcal{M}$ be the set of $(s, \sigma)$ such that either $p(s, \sigma) \in \{0, 1\}^2$, or $p(s, \sigma) \in C_0$ and $v(s, \sigma) \cdot n(p(s, \sigma)) = 0$. (If $p(s, \sigma)$ lies on an open side of $(0, 1)^2$, it cannot lie on the same side as $x(s)$ because $v \cdot n(x(s)) > 0$, so automatically $v(s, \sigma) \cdot n(p(s, \sigma)) < 0$.) For $(s, \sigma) \in \mathcal{M} \setminus \mathcal{S}_+$, write $p(s, \sigma) = x(s')$, let $v' := v - 2(v \cdot n(x(s'))) n(x(s'))$ be the specularly reflected velocity, and set $F(s, \sigma) := (s', \sigma')$ with $\sigma' := v' \cdot t(s') = v \cdot t(s') \in (-1, 1)$. Put $\mathcal{I}_0(s, \sigma) := (s, -\sigma)$ and $\mathcal{S}_- := \mathcal{I}_0(\mathcal{S}_+)$.

**Lemma 3.1 (Invariant measure, Kac tower, and classical escape).**
1. *The sets $\mathcal{S}_+$ and $\mathcal{S}_-$ are closed in $\mathcal{M}$ with $\mu(\mathcal{S}_+) = \mu(\mathcal{S}_-) = 0$, and $F : \mathcal{M} \setminus \mathcal{S}_+ \to \mathcal{M} \setminus \mathcal{S}_-$ is a $\mu$-preserving $C^\infty$ diffeomorphism with inverse $F^{-1} = \mathcal{I}_0 \circ F \circ \mathcal{I}_0$. Setting $\mathcal{M}_\infty := \mathcal{M} \setminus \bigl(\bigcup_{m=0}^\infty F^{-m}(\mathcal{S}_+) \cup \bigcup_{m=0}^\infty F^m(\mathcal{S}_-)\bigr)$ (where $F^{-m}(\mathcal{S}_+)$ and $F^m(\mathcal{S}_-)$ are defined inductively by $F^{-m}(\mathcal{S}_+) := F^{-1}(F^{-(m-1)}(\mathcal{S}_+))$ and $F^m(\mathcal{S}_-) := F(F^{m-1}(\mathcal{S}_-))$), we have $\mu(\mathcal{M} \setminus \mathcal{M}_\infty) = 0$ and $F : \mathcal{M}_\infty \to \mathcal{M}_\infty$ is a bimeasurable $\mu$-preserving bijection.*
2. *For every Borel set $A \subset \mathcal{M}$, put $A_\infty := A \cap \mathcal{M}_\infty$ and $n_A(z) := \inf\{m \in \mathbb{N} : F^m(z) \in A_\infty\} \in \mathbb{N} \cup \{\infty\}$ for $z \in A_\infty$. Then $A' := \{z \in A_\infty : n_A(z) < \infty\}$ satisfies $\mu(A \setminus A') = 0$; for every Borel function $\Phi : \mathcal{M} \to [0, \infty]$,*
$$
\int_{A'} \sum_{m=0}^{n_A(z) - 1} \Phi\bigl(F^m(z)\bigr)\, d\mu(z) \le \int_{\mathcal{M}} \Phi\, d\mu; \tag{23}
$$
*and the first-return map $R_A : A' \to A_\infty$, $R_A(z) := F^{n_A(z)}(z)$, satisfies $\mu(R_A^{-1}(B)) = \mu(B)$ for every Borel set $B \subset A_\infty$.*
3. *For $W \in (0, 0.4)$, set $\mathcal{H}_1 := (\{0\} \times J_1) \times (-1, 1)$, $\mathcal{H}_2 := (\{1\} \times J_2) \times (-1, 1)$, $\mathcal{H} := \mathcal{H}_1 \cup \mathcal{H}_2$, and $n_{\mathrm{esc}} := n_{\mathcal{H}}$. Then $\mu(\mathcal{H}_1) = \mu(\mathcal{H}_2) = 2W$, $\mu(\mathcal{H} \setminus \mathcal{H}') = 0$, and the exit probabilities $p_{il}(W) := (2W)^{-1} \mu(\{z \in \mathcal{H}_i \cap \mathcal{H}' : R_{\mathcal{H}}(z) \in \mathcal{H}_l\})$ ($i, l \in \{1, 2\}$) satisfy $p_{11}(W) + p_{12}(W) = 1$ and $p_{12}(W) + p_{22}(W) = 1$. We set $p_{\mathrm{trans}}(W) := p_{12}(W)$ and $p_{\mathrm{refl}}(W) := p_{11}(W)$.*

*Proof.* (1) At any $(s_0, \sigma_0) \in \mathcal{M} \setminus \mathcal{S}_+$, the open segment from $x(s_0)$ to $x(s_0')$ lies in $\Omega_0$, the two endpoints lie on distinct components of $\partial_{\mathrm{reg}}\Omega_0$ (for $x(s_0) \in C_0$, $|x(s_0) + \tau v - c_*|^2 = R^2 + 2R\tau \cos\theta_0 + \tau^2 > R^2$ for all $\tau > 0$), and $v \cdot n(x(s_0')) < 0$. By compactness of the closed segment (which avoids $\{0, 1\}^2$ and every component of $\partial\Omega_0$ other than those of $x(s_0)$ and $x(s_0')$) and the implicit function theorem applied to the defining equation of the component of $x(s_0')$, $\mathcal{M} \setminus \mathcal{S}_+$ is open and $F$ is $C^\infty$ on it. Hence $\mathcal{S}_+$ is closed, and so is $\mathcal{S}_- = \mathcal{I}_0(\mathcal{S}_+)$. For each fixed $s \in \partial_{\mathrm{reg}}\Omega_0$, at most $4$ values of $\sigma$ direct $v(s, \sigma)$ toward $\{0, 1\}^2$, and at most $2$ values make the ray tangent to $C_0$ (none if $x(s) \in C_0$, and two if $x(s) \notin C_0$ since $|x(s) - c_*| \ge 0.5 > R$). By Tonelli's theorem, $\mu(\mathcal{S}_+) = 0$, and since $\mathcal{I}_0$ preserves $\mu$, $\mu(\mathcal{S}_-) = 0$.

If $F(s, \sigma) = (s', \sigma')$, then $v(s', -\sigma') = \cos\theta'\, n(x(s')) - \sin\theta'\, t(s') = -v(s, \sigma)$, so the ray from $(s', -\sigma')$ retraces the same open segment in $\Omega_0$ to $x(s)$ with $(-v) \cdot n(x(s)) = -\cos\theta < 0$ and $(-v) \cdot t(s) = -\sigma$. Thus $(s', -\sigma') \in \mathcal{M} \setminus \mathcal{S}_+$ (i.e., $(s', \sigma') \in \mathcal{M} \setminus \mathcal{S}_-$) and $F(s', -\sigma') = (s, -\sigma)$. Applying the same fact to $(s', -\sigma')$ shows $F : \mathcal{M} \setminus \mathcal{S}_+ \to \mathcal{M} \setminus \mathcal{S}_-$ is a bijection with smooth inverse $\mathcal{I}_0 \circ F \circ \mathcal{I}_0$.

Near $(s_0, s_0')$, define the smooth chord length $\ell(s, s') := |x(s') - x(s)| > 0$ and unit vector $u(s, s') := (x(s') - x(s))/\ell(s, s')$. Then $\sigma(s, s') := u \cdot t(s) = -\partial_s \ell(s, s')$ and $\sigma'(s, s') := u \cdot t(s') = \partial_{s'} \ell(s, s')$. Since $\partial_{s'} u = \ell^{-1} (t(s') \cdot u^\perp) u^\perp$, $t(s) \cdot u^\perp = n(x(s)) \cdot u = \cos\theta > 0$, and $t(s') \cdot u^\perp = n(x(s')) \cdot u = -\cos\theta' < 0$, we have $\partial_{s'} \sigma = -\ell^{-1} \cos\theta \cos\theta' \neq 0$. Thus $(s, s') \mapsto (s, \sigma(s, s'))$ is a local diffeomorphism, and by equality of mixed partials $\partial_s \sigma' = \partial_{s s'} \ell = -\partial_{s'} \sigma$, so
$$
\det DF(s, \sigma) = \frac{\det \partial(s', \sigma')/\partial(s, s')}{\det \partial(s, \sigma)/\partial(s, s')} = \frac{-\partial_s \sigma'}{\partial_{s'} \sigma} = 1.
$$
Hence $F$ preserves $\mu$. Each $F^{-m}(\mathcal{S}_+)$ and $F^m(\mathcal{S}_-)$ is Borel of measure $0$ (by induction, since $F$ and $F^{-1}$ are $\mu$-preserving diffeomorphisms on open sets), so $\mathcal{M}_\infty$ is Borel with $\mu(\mathcal{M} \setminus \mathcal{M}_\infty) = 0$, and $F(\mathcal{M}_\infty) = \mathcal{M}_\infty$.

(2) Set $E_+ := \{z \in A_\infty : n_A(z) = \infty\}$. The Borel sets $F^{-m}(E_+)$ ($m \ge 0$) are pairwise disjoint: if $F^i(z), F^j(z) \in E_+$ with $0 \le i < j$, then $F^{j-i}(F^i(z)) \in A_\infty$, contradicting $F^i(z) \in E_+$. Since $\sum_{m=0}^\infty \mu(E_+) = \sum_{m=0}^\infty \mu(F^{-m}(E_+)) \le \mu(\mathcal{M}) < \infty$, we get $\mu(E_+) = 0$, hence $\mu(A \setminus A') = 0$. Next, put $A_m := \{z \in A_\infty : n_A(z) = m\}$ for $m \in \mathbb{N}$. The Borel sets $F^j(A_m)$ ($m \in \mathbb{N}$, $0 \le j < m$) are pairwise disjoint: if $F^j(z) = F^{j'}(z')$ with $z \in A_m$, $z' \in A_{m'}$, and $0 \le j \le j'$, then $F^{j'-j}(z') = z \in A_\infty$; since $0 \le j' - j < m'$, this forces $j' = j$, hence $z = z'$ and $m = m'$. By Tonelli's theorem and $F$-invariance of $\mu$,
$$
\int_{A'} \sum_{j=0}^{n_A(z) - 1} \Phi\bigl(F^j(z)\bigr)\, d\mu(z) = \sum_{m=1}^{\infty} \sum_{j=0}^{m-1} \int_{F^j(A_m)} \Phi\, d\mu \le \int_{\mathcal{M}} \Phi\, d\mu,
$$
proving (23). Finally, for any Borel $B \subset A_\infty$, put $B_m := \{z \in A_m : F^m(z) \in B\}$. Then $R_A^{-1}(B) = \bigsqcup_{m=1}^\infty B_m$, and $F^m(B_m) = \{w \in B : \inf\{j \in \mathbb{N} : F^{-j}(w) \in A_\infty\} = m\}$ are pairwise disjoint subsets of $B$ whose complement in $B$ has measure $0$ by applying the first claim to $F^{-1}$. Thus $\mu(R_A^{-1}(B)) = \sum_{m=1}^\infty \mu(B_m) = \sum_{m=1}^\infty \mu(F^m(B_m)) = \mu(B)$.

(3) Since $\mathcal{H}_1$ and $\mathcal{H}_2$ are disjoint of measure $2W$ and $\mu(\mathcal{H} \setminus \mathcal{H}') = 0$, $p_{11}(W) + p_{12}(W) = 1$. Applying (2) to $A = \mathcal{H}$ and $B = \mathcal{H}_2 \cap \mathcal{M}_\infty$ yields $2W = \mu(B) = \mu(R_{\mathcal{H}}^{-1}(B)) = 2W(p_{12}(W) + p_{22}(W))$, so $p_{12}(W) + p_{22}(W) = 1$. $\square$

To unfold reflections off the four sides of $(0, 1)^2$, define for each $p \in \mathbb{Z}$ the isometry $r_p : \mathbb{R} \to \mathbb{R}$ by $r_p(t) := p + t$ if $p$ is even and $r_p(t) := p + 1 - t$ if $p$ is odd. Set $\iota_{p, q}(x, y) := (r_p(x), r_q(y))$ for $(p, q) \in \mathbb{Z}^2$, $\Pi_1(t) := \operatorname{dist}(t, 2\mathbb{Z})$, and $\Pi(X, Y) := (\Pi_1(X), \Pi_1(Y))$. Put $c_{p, q} := (p + \frac{1}{2}, q + \frac{1}{2})$, $Q_{p, q} := \iota_{p, q}(\Omega_0) = (p, p+1) \times (q, q+1) \setminus \overline{B_R(c_{p, q})}$, and $\mathcal{O} := \bigcup_{(p, q) \in \mathbb{Z}^2} \overline{B_R(c_{p, q})}$.

**Lemma 3.2 (Unfolding and corridor lemma).**
1. *For all $(p, q) \in \mathbb{Z}^2$, $\Pi \circ \iota_{p, q} = \mathrm{id}_{[0, 1]^2}$, $\iota_{p, q}$ is a Euclidean isometry with $\det D\iota_{p, q} = (-1)^{p+q}$, and for every $m \in \mathbb{Z}$, $r_{2m}(0) = r_{2m-1}(0) = 2m$ and $r_{2m}(1) = r_{2m+1}(1) = 2m + 1$. Moreover, $\Pi^{-1}(\{0\} \times J_1) = \bigcup_{a \in 2\mathbb{Z},\, q \in \mathbb{Z}} \{a\} \times r_q(J_1)$ and $\Pi^{-1}(\{1\} \times J_2) = \bigcup_{a \in 2\mathbb{Z}+1,\, q \in \mathbb{Z}} \{a\} \times r_q(J_2)$. For any $z \in \mathcal{M}_\infty$, lifting its initial point and velocity by $\iota_{p, q}$ unfolds the billiard trajectory of $z$ in $\Omega_0$ into a piecewise straight unit-speed trajectory in $\mathbb{R}^2 \setminus \operatorname{int}(\mathcal{O})$ that travels straight across the grid lines $(\mathbb{Z} \times \mathbb{R}) \cup (\mathbb{R} \times \mathbb{Z})$ (avoiding $\mathbb{Z}^2$) and reflects specularly and non-tangentially off the disks $\partial B_R(c_{n_1, n_2})$.*
2. *Let $a \in \mathbb{Z}$, $q_e \in \mathbb{Z}$, $\sigma_e \in \{+1, -1\}$, and set $l := 1$ if $a$ is even and $l := 2$ if $a$ is odd, and $p_e := a - 1$ if $\sigma_e = +1$ and $p_e := a$ if $\sigma_e = -1$. Then for every $f \in C^1(\mathbb{R}^2)$ and every $\eta \in (0, W)$, on $\Sigma_{l, 0}$ (with $y = y_{l, 0} + \eta$) we have $(f \circ \iota_{p_e, q_e})|_{\Sigma_{l, 0}}(\eta) = f(a, r_{q_e}(y))$ and $\partial_\xi (f \circ \iota_{p_e, q_e})|_{\Sigma_{l, 0}}(\eta) = \sigma_e (\partial_X f)(a, r_{q_e}(y))$.*
3. *(Corridor lemma.) Let $q, p \in \mathbb{R}^2$ satisfy $D_\infty := \max(|p_x - q_x|, |p_y - q_y|) \ge 3$, and suppose the open segment $\{(1 - t)q + t p : t \in (0, 1)\}$ is disjoint from $\mathcal{O}$. Write $(p - q)/|p - q| = (\cos\beta, \sin\beta)$. Then*
$$
\operatorname{dist}\left(\beta,\, \frac{\pi}{4}\mathbb{Z}\right) < \frac{0.4}{D_\infty - 2}, \qquad \min\bigl(|p_x - q_x|,\, |p_y - q_y|,\, \bigl||p_x - q_x| - |p_y - q_y|\bigr|\bigr) < 1.2. \tag{24}
$$

*Proof.* (1) The identities for $r_p$, $\Pi \circ \iota_{p, q}$, and $\Pi^{-1}(\{0\} \times J_1)$, $\Pi^{-1}(\{1\} \times J_2)$ follow directly from the definitions (note $r_p(t) \in [p, p+1]$ for $t \in [0, 1]$, with $\operatorname{dist}(2m + t, 2\mathbb{Z}) = t$ and $\operatorname{dist}(2m + 2 - t, 2\mathbb{Z}) = t$). Crossing a vertical edge $X = p + 1$ from $Q_{p, q}$ to $Q_{p+1, q}$ replaces $\iota_{p, q}^{-1}$ by $\iota_{p+1, q}^{-1}$, which fixes $y$ and negates the $x$-component of velocity (specular reflection at $x = 0$ or $x = 1$); crossing a horizontal edge $Y = q + 1$ fixes $x$ and negates the $y$-component of velocity; and because each $\iota_{p, q}$ is an isometry taking $B_R(c_*)$ to $B_R(c_{p, q})$, specular reflection on $C_0$ lifts to specular reflection on $\partial B_R(c_{p, q})$.

(2) Check the four combinations of $(a \bmod 2, \sigma_e)$: if $a = 2m$ ($l = 1$, $x = 0$, $\partial_\xi = -\partial_x$), then for $\sigma_e = +1$ we have $p_e = 2m - 1$ (odd), $r_{p_e}(x) = 2m - x$, so $r_{p_e}(0) = a$ and $-\partial_x r_{p_e} = +1 = \sigma_e$; for $\sigma_e = -1$ we have $p_e = 2m$ (even), $r_{p_e}(x) = 2m + x$, so $r_{p_e}(0) = a$ and $-\partial_x r_{p_e} = -1 = \sigma_e$. If $a = 2m + 1$ ($l = 2$, $x = 1$, $\partial_\xi = +\partial_x$), then for $\sigma_e = +1$ we have $p_e = 2m$ (even), $r_{p_e}(x) = 2m + x$, so $r_{p_e}(1) = a$ and $+\partial_x r_{p_e} = +1 = \sigma_e$; for $\sigma_e = -1$ we have $p_e = 2m + 1$ (odd), $r_{p_e}(x) = 2m + 2 - x$, so $r_{p_e}(1) = a$ and $+\partial_x r_{p_e} = -1 = \sigma_e$. The chain rule gives the claim.

(3) The reflections $X \mapsto -X$, $Y \mapsto -Y$, and $(X, Y) \mapsto (Y, X)$ preserve $(\mathbb{Z} + \frac{1}{2})^2$ (hence $\mathcal{O}$), $D_\infty$, and both left-hand sides of (24). Applying them as needed, we may assume $p_x - q_x \ge p_y - q_y \ge 0$, so $D_\infty = p_x - q_x \ge 3$ and $s := (p_y - q_y)/(p_x - q_x) \in [0, 1]$, with $\beta \equiv \arctan s \pmod{2\pi}$. Put $n_0 := \lfloor q_x - \frac{1}{2} \rfloor + 1$ and $n_1 := \lceil p_x - \frac{1}{2} \rceil - 1$. Then $n_0 + \frac{1}{2} > q_x$, $n_1 + \frac{1}{2} < p_x$, $n_0 \le q_x + \frac{1}{2}$, and $n_1 \ge p_x - \frac{3}{2}$, so $M_0 := n_1 - n_0 \ge D_\infty - 2 \ge 1$. For each $i \in \{0, 1, \dots, M_0\}$, the open segment crosses $X_i := n_0 + i + \frac{1}{2} \in (q_x, p_x)$ at height $Y_i = Y_0 + i s$. Since $(X_i, Y_i) \notin \mathcal{O}$, we have $\operatorname{dist}(Y_i, \mathbb{Z} + \frac{1}{2}) > 0.3$, so there is a unique integer $m_i \in \mathbb{Z}$ with $|Y_i - m_i| < 0.2$. For every $0 \le i < M_0$,
$$
m_{i+1} - m_i = s + (Y_i - m_i) - (Y_{i+1} - m_{i+1}) \in (s - 0.4,\, s + 0.4).
$$
If $s \in [0.4, 0.6]$, then $(s - 0.4, s + 0.4) \subset (0, 1)$ contains no integer, impossible since $M_0 \ge 1$. If $s \in [0, 0.4)$, then $(s - 0.4, s + 0.4) \subset (-0.4, 0.8)$, forcing $m_{i+1} = m_i$ for all $i$, so $M_0 s = (Y_{M_0} - m_0) - (Y_0 - m_0) < 0.4$. If $s \in (0.6, 1]$, then $(s - 0.4, s + 0.4) \subset (0.2, 1.4)$, forcing $m_{i+1} = m_i + 1$ for all $i$, so $M_0 (1 - s) = (Y_0 - m_0) - (Y_{M_0} - m_{M_0}) < 0.4$. In both cases $\min(s, 1 - s) < 0.4 / M_0 \le 0.4 / (D_\infty - 2)$. Since $0 < (\arctan)'(t) \le 1$, we have $\operatorname{dist}(\arctan s, \{0, \pi/4\}) \le \min(s, 1 - s) < 0.4/(D_\infty - 2)$, and since $D_\infty / (D_\infty - 2) \le 3$ for $D_\infty \ge 3$, $D_\infty \min(s, 1 - s) < 0.4 \cdot 3 = 1.2$, yielding (24). $\square$

### 3.2. Prompt one-bounce tubes and stability of good trajectories

**Lemma 3.3 (Prompt one-bounce tubes).** *Set $L_1 := \sqrt{761}/20$, $D_0 := \sqrt{26}/10$, and $\sigma_* := 1/\sqrt{26}$.*
1. *(Bottom-wall transmission.) For every $W \in (0, 0.4)$, $p_{\mathrm{trans}}(W) \ge \frac{500}{761\sqrt{761}}\, W$. Moreover, for every $W \in (0, 0.01]$ and every $(y_1, y_2) \in \overline{J_1} \times \overline{J_2}$, the unfolded segment from $(0, y_1)$ to $(1, -y_2) = (1, r_{-1}(y_2))$ has length $\sqrt{1 + (y_1 + y_2)^2} < \sqrt{2}$, direction $(\cos\theta_0, \sin\theta_0)$ with $\cos\theta_0 > 1/2$ and $\sin\theta_0 = -(y_1 + y_2)/\sqrt{1 + (y_1 + y_2)^2}$, stays in $[0, 1] \times (-1, 1)$, and keeps distance strictly greater than $0.3$ from every $c_{p, q} \in (\mathbb{Z} + \frac{1}{2})^2$.*
2. *(Disk reflection.) For $y_1 \in (0.3, 0.5)$, set $D(y_1) := \sqrt{\frac{1}{4} + (\frac{1}{2} - y_1)^2}$ and $\beta_c(y_1) := \arctan(2(\frac{1}{2} - y_1))$. For every $\psi$ with $|\psi| < 1/30$, the ray from $(0, y_1)$ in direction $v_0 = (\cos\beta_0, \sin\beta_0)$ with $\beta_0 := \beta_c(y_1) + \psi$ hits $C_0$ at a point $h = (h_x, h_y)$ with $0.2 \le h_x \le 0.23$, reflects to $v_1 = -(\cos(\beta_0 - 2\vartheta_1), \sin(\beta_0 - 2\vartheta_1))$ where $\vartheta_1 := \arcsin(\frac{D(y_1)}{R}\sin\psi)$, satisfies $\cos\beta_0 > 0.9$, $\cos\vartheta_1 > 0.99$, and $|v_{1, x}| \ge 7/8$, and hits $\{0\} \times (0, 1)$ at $(0, y_2)$ with both open segments $((0, y_1), h)$ and $(h, (0, y_2))$ inside $\Omega_0$, where*
$$
y_2 - y_1 = h_x \bigl[\tan(\beta_c(y_1) + \psi) - \tan(\beta_c(y_1) + \psi - 2\vartheta_1)\bigr], \qquad |y_2 - y_1| \le 2|\psi|. \tag{25}
$$
*Consequently, $p_{\mathrm{refl}}(W) \ge \frac{3}{80}\, W$ for every $W \in (0, 0.4)$ (proving (2)). Furthermore, there exist $r_{\mathrm{rf}} \in (0, 0.01]$ and a $C^\infty$ function $\Sigma_{\mathrm{rf}} : [0.4 - r_{\mathrm{rf}}, 0.4 + r_{\mathrm{rf}}]^2 \to (-1, 1)$ such that for all $(y_1, y_2)$ in this square, $\psi := \arcsin\Sigma_{\mathrm{rf}}(y_1, y_2) - \beta_c(y_1)$ satisfies $|\psi| < 1/30$, the resulting exit height is $y_2$, $\partial_{y_2}\Sigma_{\mathrm{rf}} > 0$, and*
$$
\partial_{y_2} \Sigma_{\mathrm{rf}}(0.4, 0.4) = \frac{375}{26\bigl(26 - 3\sqrt{26}\bigr)}. \tag{26}
$$

*Proof.* (1) For any $y_1, y_2 \in (0.2, 0.75)$, the segment from $(0, y_1)$ to $(1, -y_2)$ lies in $[0, 1] \times (-1, 1)$, crosses $Y = 0$ at $X = y_1/(y_1 + y_2) \in (0, 1)$, and has distance at least $0.5 > 0.3$ from every $c_{p, q}$ except possibly $c_{0, 0} = (\frac{1}{2}, \frac{1}{2})$ and $c_{0, -1} = (\frac{1}{2}, -\frac{1}{2})$. Its line equation is $(y_1 + y_2) X + Y - y_1 = 0$, so its distances to $c_{0, 0}$ and $c_{0, -1}$ are
$$
d_1 = \frac{|1 + y_2 - y_1|}{2\sqrt{1 + (y_1 + y_2)^2}}, \qquad d_2 = \frac{|1 + y_1 - y_2|}{2\sqrt{1 + (y_1 + y_2)^2}}.
$$
For $W \in (0, 0.4)$, consider the open triangle $\Delta_W := \{(0.4 - u, 0.55 - v) : 0 < u < v < W/2\} \subset J_1 \times J_2$ of area $W^2/8$. On $\Delta_W$, $0 < y_1 + y_2 < 0.95 = 19/20$ (so $\sqrt{1 + (y_1 + y_2)^2} < \sqrt{1 + 361/400} = L_1$) and $y_2 - y_1 = 0.15 - (v - u) \in (-0.05, 0.15)$, so $1 - |y_2 - y_1| > 0.85$. Hence $\min(d_1, d_2) > 0.85/(2 L_1) = 17/(2\sqrt{761}) > 0.3$, since $0.85^2 - 0.36 \cdot 1.9025 = 0.7225 - 0.6849 = 47/1250 > 0$. Setting $\sigma(y_1, y_2) := -(y_1 + y_2)/\sqrt{1 + (y_1 + y_2)^2}$, we have $\partial_{y_2}\sigma = -(1 + (y_1 + y_2)^2)^{-3/2} < -L_1^{-3}$ on $\Delta_W$. Thus $(y_1, y_2) \mapsto (y_1, \sigma(y_1, y_2))$ maps $\Delta_W$ diffeomorphically onto an open subset $U_{\mathrm{tr}} \subset \mathcal{H}_1$ of $\mu$-measure at least $(W^2/8) L_1^{-3}$. Every $z \in U_{\mathrm{tr}} \cap \mathcal{M}_\infty$ reflects once off $y = 0$ and hits $\{1\} \times J_2$ at step $2$ (since $r_{-1}(y_2) = -y_2$), so $R_{\mathcal{H}}(z) \in \mathcal{H}_2$. Dividing by $2W$ gives $p_{\mathrm{trans}}(W) \ge W/(16 L_1^3) = \frac{500}{761\sqrt{761}} W$.

If $W \in (0, 0.01]$ and $(y_1, y_2) \in \overline{J_1} \times \overline{J_2} \subset [0.395, 0.405] \times [0.545, 0.555]$, then $y_1 + y_2 \in [0.94, 0.96]$ and $y_2 - y_1 \in [0.14, 0.16]$, so $1 + (y_1 + y_2)^2 \le 1.9216 < 2$, $\cos\theta_0 = (1 + (y_1 + y_2)^2)^{-1/2} > 1/\sqrt{2} > 1/2$, and $1 - |y_2 - y_1| \ge 0.84$. Since $0.84^2 - 0.36 \cdot 1.9216 = 0.7056 - 0.691776 = 0.013824 > 0$, we have $\min(d_1, d_2) > 0.3$.

(2) For $y_1 \in (0.3, 0.5)$ and $|\psi| < 1/30$, we have $0.5 < D(y_1) < \sqrt{0.29} < 0.54$ (as $0.54^2 = 0.2916$) and $0 < \beta_c(y_1) < 2(\frac{1}{2} - y_1) < 0.4$. Since $c_* - (0, y_1) = D(\cos\beta_c, \sin\beta_c)$ and $\beta_0 = \beta_c + \psi$, we have $(c_* - (0, y_1)) \cdot v_0 = D\cos\psi > 0$ and $(c_* - (0, y_1)) \cdot v_0^\perp = -D\sin\psi$. Moreover, $\frac{D}{R}|\sin\psi| \le \frac{0.54}{0.3}|\psi| = 1.8|\psi| < 0.06 < 1$, so $\vartheta_1 = \arcsin(\frac{D}{R}\sin\psi)$ is well-defined with $\cos\vartheta_1 > \sqrt{1 - 0.0036} > 0.99$ (as $0.99^2 = 0.9801$), $|\vartheta_1| \le |\sin\vartheta_1|/\cos\vartheta_1 \le \frac{1.8}{0.99}|\psi| < 2|\psi|$ (for $\psi \neq 0$, and $|\vartheta_1| \le 2|\psi|$ for all $\psi$), and $\vartheta_1$ has the same sign as $\psi$ with $|\vartheta_1| \ge |\psi|$ (since $D > R$). Thus $|\psi - \vartheta_1| \le |\psi| < 1/30$ and $|\psi - 2\vartheta_1| \le 3|\psi| < 0.1$, giving $|\beta_0| < 0.44$, $|\beta_0 - \vartheta_1| < 0.44$, and $|\beta_0 - 2\vartheta_1| < 0.5$.

The ray meets $C_0$ first at $\tau_0 := D\cos\psi - R\cos\vartheta_1 > 0$, where $h = (0, y_1) + \tau_0 v_0$ satisfies $h - c_* = R(-\cos\vartheta_1\, v_0 + \sin\vartheta_1\, v_0^\perp) = -R(\cos(\beta_0 - \vartheta_1), \sin(\beta_0 - \vartheta_1))$. Hence $n(h) = -(\cos(\beta_0 - \vartheta_1), \sin(\beta_0 - \vartheta_1))$ and the reflected velocity is $v_1 = v_0 - 2(v_0 \cdot n(h)) n(h) = -\cos(2\vartheta_1) v_0 + \sin(2\vartheta_1) v_0^\perp = -(\cos(\beta_0 - 2\vartheta_1), \sin(\beta_0 - 2\vartheta_1))$. Using $\cos t \ge 1 - t^2/2$, we get $\cos\beta_0 > 1 - 0.44^2/2 = 0.9032 > 0.9$, $\cos(\beta_0 - \vartheta_1) > 0.9$, so $0.2 \le h_x = 0.5 - R\cos(\beta_0 - \vartheta_1) \le 0.23$, and $|v_{1, x}| = \cos(\beta_0 - 2\vartheta_1) \ge 1 - 0.5^2/2 = 7/8$. Since $h_y = y_1 + h_x \tan\beta_0$, the reflected ray hits $x = 0$ at time $h_x / \cos(\beta_0 - 2\vartheta_1) > 0$ and height $y_2 = h_y - h_x \tan(\beta_0 - 2\vartheta_1)$, giving the identity in (25). By the mean value theorem and $\sec^2 t \le 64/49$ on $[-0.5, 0.5]$,
$$
|y_2 - y_1| \le h_x \cdot \frac{64}{49} \cdot 2|\vartheta_1| \le 0.23 \cdot \frac{64}{49} \cdot 4|\psi| = \frac{58.88}{49}|\psi| \le 2|\psi|.
$$
Since $y_1 \in (0.3, 0.5)$ and $2|\psi| < 1/15$, we have $y_2 \in (0.2, 0.6) \subset (0, 1)$. Because $h \in C_0 \subset [0.2, 0.8]^2$, convexity of $(0, 1)^2$ and strict convexity of $B_R(c_*)$ (with $\tau_0$ the smaller root and $v_1 \cdot n(h) = \cos\vartheta_1 > 0$) place both open segments in $\Omega_0$.

For any $W \in (0, 0.4)$, if $y_1 \in (0.4 - W/4, 0.4 + W/4) \subset (0.3, 0.5)$ and $|\psi| < W/12 < 1/30$, then $|y_2 - y_1| < W/6 < W/4$, so $y_2 \in J_1$. Since $\partial_\psi(\sin\beta_0) = \cos\beta_0 > 0.9$, the corresponding open subset of $\mathcal{H}_1$ has $\mu$-measure at least $\frac{W}{2} \cdot \frac{W}{6} \cdot \frac{9}{10} = \frac{3}{40} W^2$; dividing by $2W$ gives $p_{\mathrm{refl}}(W) \ge \frac{3}{80} W$, and (2) follows from $p_{\mathrm{trans}} = 1 - p_{\mathrm{refl}}$.

Finally, at $y_1 = 0.4$ and $\psi = 0$, we have $D(0.4) = \sqrt{1/4 + 1/100} = D_0 = \sqrt{26}/10$, $\sin\beta_c(0.4) = \sigma_*$, $\cos\beta_c(0.4) = (2 D_0)^{-1} = 5/\sqrt{26}$, $h_x = (D_0 - R)\cos\beta_c(0.4)$, $\vartheta_1 = 0$, $y_2 = 0.4$, and $\partial_\psi \vartheta_1 = D_0 / R$. Differentiating (25) at $(0.4, 0)$ (where the bracket vanishes) gives $\partial_\psi y_2(0.4, 0) = h_x \sec^2\beta_c(0.4) \cdot (2 D_0 / R) = 2(D_0 - R) D_0 / (R \cos\beta_c(0.4)) > 0$. Writing $\sigma_0 = \sin(\beta_c(y_1) + \psi)$, the exit-height map $Y_2(y_1, \sigma_0) := y_2$ is $C^\infty$ near $(0.4, \sigma_*)$ with
$$
\partial_{\sigma_0} Y_2(0.4, \sigma_*) = \frac{\partial_\psi y_2(0.4, 0)}{\cos\beta_c(0.4)} = \frac{8(D_0 - R) D_0^3}{R} = \frac{8 \cdot 26(26 - 3\sqrt{26})/10000}{3/10} = \frac{26(26 - 3\sqrt{26})}{375} > 0.
$$
Applying the implicit function theorem to $Y_2(y_1, \sigma_0) - y_2 = 0$ at $(0.4, \sigma_*, 0.4)$ gives $r_{\mathrm{rf}} \in (0, 0.01]$ and $\Sigma_{\mathrm{rf}}$ satisfying (26). $\square$

For $\delta \in (0, 0.05)$, $L \ge 1$, and $W \in (0, 0.4)$, define three bad Borel subsets of $\mathcal{M}$:
- $\mathcal{B}_{\delta, 1} := \{(s, \sigma) \in \mathcal{M} : \sqrt{1 - \sigma^2} < \delta\}$;
- $\mathcal{B}_{\delta, 2} := \{(s, \sigma) \in \mathcal{M} : x(s) \notin C_0 \text{ and } \operatorname{dist}(c_*,\, x(s) + [0, \infty) v(s, \sigma)) \in [R, R + \delta)\}$;
- $\mathcal{B}_{\delta, 3} := \{(s, \sigma) \in \mathcal{M} : (x(s) = (0, y),\, \operatorname{dist}(y, \partial J_1) < \delta) \text{ or } (x(s) = (1, y),\, \operatorname{dist}(y, \partial J_2) < \delta)\}$;

and put $\mathcal{B}_\delta := \mathcal{B}_{\delta, 1} \cup \mathcal{B}_{\delta, 2} \cup \mathcal{B}_{\delta, 3}$. Define the nonnegative weight $\Phi : \mathcal{M} \to (0, \infty)$ by
$$
\Phi(s, \sigma) := \sqrt{2} + \mathbf{1}_{C_0}(x(s)) \left(\ln 26 - \frac{1}{2}\ln(1 - \sigma^2)\right), \tag{27}
$$
and the good set $\mathcal{G}_{\delta, L} \subset \mathcal{H}_1 \cap \mathcal{H}'$ consisting of all $z \in \mathcal{H}_1 \cap \mathcal{H}'$ such that $F^m(z) \notin \mathcal{B}_\delta$ for all $0 \le m < n_{\mathrm{esc}}(z)$, $R_{\mathcal{H}}(z) \notin \mathcal{B}_{\delta, 1} \cup \mathcal{B}_{\delta, 3}$, and $\sum_{m=0}^{n_{\mathrm{esc}}(z) - 1} \Phi(F^m(z)) \le L$. For $l \in \{1, 2\}$, put $\mathcal{G}_{\delta, L, l} := \{z \in \mathcal{G}_{\delta, L} : R_{\mathcal{H}}(z) \in \mathcal{H}_l\}$.

**Lemma 3.4 (Measure and stability of good trajectories).** *Let $W \in (0, 0.4)$, $\delta \in (0, 0.05)$, and $L \ge 1$.*
1. *We have $\mu(\mathcal{B}_{\delta, 1}) < 12\delta^2$, $\mu(\mathcal{B}_{\delta, 2}) < 24\delta$, $\mu(\mathcal{B}_{\delta, 3}) \le 16\delta$, $\int_{\mathcal{M}} \Phi\, d\mu < 31$, and*
$$
\mu(\mathcal{H}_1 \setminus \mathcal{G}_{\delta, L}) < \frac{31}{L} + 60\delta. \tag{28}
$$
2. *Let $z = (y_0, \sigma_0) \in \mathcal{G}_{\delta, L, l_{\mathrm{out}}}$ (with $\theta_0 = \arcsin\sigma_0$). Consider its unfolded trajectory starting at $x_0 = (0, y_0)$ with angle $\beta_0 = \theta_0$, making $d \ge 0$ disk collisions at $x_j \in \partial B_R(c^{(j)})$ ($1 \le j \le d$) with outgoing angles $\theta_j \in (-\pi/2, \pi/2)$ and flight times $\tau_0, \dots, \tau_{d-1}$, and then exiting after flight time $\tau_d$ at $x_{d+1} = (a_{\mathrm{exit}}, y_e)$ with $a_{\mathrm{exit}} \in \mathbb{Z}$, $y_e \in r_{q_e}(J_{l_{\mathrm{out}}})$, and $\sigma_e := \operatorname{sgn}(\cos\beta_d) \in \{+1, -1\}$. Then $d + \sum_{j=0}^d \tau_j \le L$, and*
$$
\Lambda := (1 + \tau_d) \prod_{j=0}^{d-1} \frac{26(1 + \tau_j)}{\cos\theta_{j+1}} \le e^L. \tag{29}
$$
*Moreover, for every $(y_0', \theta_0') \in \mathbb{R} \times (-\pi/2, \pi/2)$ with $\rho_0 := |y_0' - y_0| + |\theta_0' - \theta_0|$ satisfying $\Lambda \rho_0 \le \delta^2 / 100$: we have $y_0' \in J_1$ with $\operatorname{dist}(y_0', \partial J_1) > \delta/2$ and $\cos\theta_0' \ge \frac{3}{4}\delta$; the unfolded ray from $x_0' = (0, y_0')$ with angle $\beta_0' = \theta_0'$ successively hits $\partial B_R(c^{(1)}), \dots, \partial B_R(c^{(d)})$ at points $x_j'$ and flight times $\tau_0', \dots, \tau_{d-1}' > 0$ (with $\cos\theta_j' \ge \frac{3}{4}\delta$ and arc-length distance on $\partial B_R(c^{(j)})$ from $x_j$ to $x_j'$ at most $1.1 \delta^2 / 100$) and then reaches $X = a_{\mathrm{exit}}$ at time $\tau_d' > 0$ and height $y_e' \in r_{q_e}(J_{l_{\mathrm{out}}})$ with $\operatorname{dist}(y_e', \partial r_{q_e}(J_{l_{\mathrm{out}}})) > \delta/2$ and $\sigma_e \cos\beta_d' \ge \frac{3}{4}\delta$; for every $0 \le j \le d$, $|\tau_j' - \tau_j| \le 0.001$, the open segment $(x_j', x_{j+1}')$ is disjoint from $\mathcal{O}$ (keeping distance at least $R + \frac{3}{4}\delta$ from every disk center other than those of its endpoints), and every crossing $(a, y_a')$ of $(x_j', x_{j+1}')$ with $a \in \mathbb{Z}$ satisfies $\operatorname{dist}(\Pi_1(y_a'), \overline{J_l}) > \delta/2$ (where $l = 1$ if $a$ is even and $l = 2$ if $a$ is odd).*

*Proof.* (1) For each $s$, $\{\sigma \in (-1, 1) : \sqrt{1 - \sigma^2} < \delta\}$ has length $2(1 - \sqrt{1 - \delta^2}) = 2\delta^2/(1 + \sqrt{1 - \delta^2}) < 2\delta^2$, so $\mu(\mathcal{B}_{\delta, 1}) < (4 + \frac{3}{5}\pi) \cdot 2\delta^2 < 12\delta^2$. For $\mathcal{B}_{\delta, 2}$, fix $x(s)$ on $\partial(0, 1)^2 \setminus \{0, 1\}^2$ and put $D := |c_* - x(s)| \ge 0.5$. If $(c_* - x(s)) \cdot v \le 0$, then $|x(s) + \tau v - c_*| \ge D \ge 0.5 > R + \delta$ for all $\tau \ge 0$. If $(c_* - x(s)) \cdot v > 0$, letting $\psi \in (-\pi/2, \pi/2)$ be the signed angle from $c_* - x(s)$ to $v$, we have $\operatorname{dist}(c_*, x(s) + [0, \infty) v) = D|\sin\psi|$. For $u \in [R/D, (R+\delta)/D] \subset [0, 0.7]$, $\sqrt{1 - u^2} \ge \sqrt{0.51} > 0.7$, so $\{\psi \in (-\pi/2, \pi/2) : |\sin\psi| \in [R/D, (R+\delta)/D)\}$ consists of two intervals, each of length at most $\delta / (0.7 D) \le \frac{20}{7}\delta$. Since $d\sigma = \cos\theta\, d\theta \le d\theta$ and the four sides have total length $4$, $\mu(\mathcal{B}_{\delta, 2}) \le 4 \cdot 2 \cdot \frac{20}{7}\delta = \frac{160}{7}\delta < 24\delta$. For $\mathcal{B}_{\delta, 3}$, the four endpoints of $J_1$ and $J_2$ each contribute an interval of length at most $2\delta$ in $y$ and $2$ in $\sigma$, giving $\mu(\mathcal{B}_{\delta, 3}) \le 16\delta$.

Next, $\int_{-1}^1 (-\frac{1}{2}\ln(1 - \sigma^2))\, d\sigma = -\int_{-1}^1 \ln(1 + \sigma)\, d\sigma = -\int_0^2 \ln u\, du = 2 - 2\ln 2$, so
$$
\int_{\mathcal{M}} \Phi\, d\mu = \sqrt{2}\left(8 + \frac{6}{5}\pi\right) + \frac{3}{5}\pi(2\ln 26 + 2 - 2\ln 2) = \sqrt{2}\left(8 + \frac{6}{5}\pi\right) + \frac{6}{5}\pi(1 + \ln 13).
$$
Using $\sqrt{2} < 1.415$ ($1.415^2 = 2.002225$), $\pi < 3.142$ (so $\frac{6}{5}\pi < 3.7704$), and $\ln 13 < 2.6$ (since $e > 2.7$ and $27^{13} = 4{,}052{,}555{,}153{,}018{,}976{,}267 > 3{,}712{,}930{,}000{,}000{,}000{,}000 = 13^5 \cdot 10^{13}$), we obtain $\int_{\mathcal{M}} \Phi\, d\mu < 1.415 \cdot 11.7704 + 3.7704 \cdot 3.6 = 30.228556 < 31$.

By Lemma 3.1(2)–(3), applying (23) to $\mathbf{1}_{\mathcal{B}_\delta}$ and to $\Phi$ (with Markov's inequality) and using $\mu(R_{\mathcal{H}}^{-1}((\mathcal{B}_{\delta, 1} \cup \mathcal{B}_{\delta, 3}) \cap \mathcal{H}_\infty)) \le \mu(\mathcal{B}_{\delta, 1}) + \mu(\mathcal{B}_{\delta, 3})$, we get
$$
\mu(\mathcal{H}_1 \setminus \mathcal{G}_{\delta, L}) \le \frac{1}{L}\int_{\mathcal{M}} \Phi\, d\mu + 2\mu(\mathcal{B}_{\delta, 1}) + \mu(\mathcal{B}_{\delta, 2}) + 2\mu(\mathcal{B}_{\delta, 3}) < \frac{31}{L} + 24\delta^2 + 56\delta < \frac{31}{L} + 60\delta,
$$
since $24\delta^2 < 1.2\delta$ for $\delta < 0.05$.

(2) Each of the $n_{\mathrm{esc}}(z)$ steps of $F$ has length at most $\sqrt{2}$, so $\sum_{j=0}^d \tau_j \le \sqrt{2}\, n_{\mathrm{esc}}(z)$. Since $\ln 26 > 1$ and $\ln(1 + \tau_j) \le \tau_j$, we have both $d + \sum_{j=0}^d \tau_j \le \sum_{m=0}^{n_{\mathrm{esc}}(z)-1} \Phi(F^m(z)) \le L$ and $\ln \Lambda = \sum_{j=0}^d \ln(1 + \tau_j) + \sum_{j=1}^d (\ln 26 + \ln(1/\cos\theta_j)) \le L$, giving (29). Note that every factor of $\Lambda$ is at least $1$, and $\tau_j \ge 0.2$ for all $0 \le j \le d$ (if $d = 0$, $a_{\mathrm{exit}} \ge 1$ so $\tau_0 \ge 1$; if $d \ge 1$, every disk lies at distance at least $0.2$ from $\mathbb{Z} \times \mathbb{R}$ and at least $0.4$ from every other disk). Also $\rho_0 \le \Lambda \rho_0 \le \delta^2/100 < \delta/4$, so since $z \notin \mathcal{B}_{\delta, 1} \cup \mathcal{B}_{\delta, 3}$, we have $\operatorname{dist}(y_0', \partial J_1) \ge \delta - \rho_0 > \delta/2$ (with $y_0' \in J_1$) and $\cos\theta_0' \ge \cos\theta_0 - \rho_0 \ge \frac{3}{4}\delta$.

Write $v_j := (\cos\beta_j, \sin\beta_j)$, $v_j' := (\cos\beta_j', \sin\beta_j')$, and $\rho_j := |x_j' - x_j| + |\beta_j' - \beta_j|$ (choosing the branch of $\beta_j'$ inductively). We prove by induction on $j = 0, \dots, d$ that
$$
\rho_j \le \rho_0 \prod_{i=0}^{j-1} \frac{26(1 + \tau_i)}{\cos\theta_{i+1}}. \tag{30}
$$
This holds at $j = 0$. Suppose (30) holds for some $j \in \{0, \dots, d\}$, and set $\eta_j := (1 + \tau_j)\rho_j$. Then $|x_j' - x_j| + \tau_j |\beta_j' - \beta_j| \le \eta_j$, $|\beta_j' - \beta_j| \le \rho_j \le \eta_j$, $\eta_j \le \Lambda \rho_0 \le \delta^2/100 < 2.5 \times 10^{-5}$, and $|\beta_j' - \beta_j| < \delta/4$.

If $j < d$, we also have $26 \eta_j / \cos\theta_{j+1} \le \Lambda \rho_0 \le \delta^2/100$ and $\cos\theta_{j+1} \ge \delta$. Put $c := c^{(j+1)}$, $u := x_{j+1} - c = R n_{j+1}$, $p := x_j' + \tau_j v_j'$, and $w := p - c$. Since $|v_j' - v_j| \le |\beta_j' - \beta_j|$, we have $|p - x_{j+1}| \le \eta_j$. The equation $|w + s v_j'|^2 = R^2$ reads $s^2 - 2 b s + q = 0$ with $b := -w \cdot v_j'$ and $q := |w|^2 - R^2$. Since $-u \cdot v_j = R\cos\theta_{j+1}$,
$$
b \ge R\cos\theta_{j+1} - R|\beta_j' - \beta_j| - |p - x_{j+1}| \ge R\cos\theta_{j+1} - 1.3\,\eta_j \ge \frac{3}{4} R\cos\theta_{j+1},
$$
because $1.3\,\eta_j \le 0.013\,\delta^2 < 0.001\,\delta < 0.075\,\delta = \frac{1}{4} R \delta \le \frac{1}{4} R\cos\theta_{j+1}$. Moreover, $|q| = |2 u \cdot (p - x_{j+1}) + |p - x_{j+1}|^2| \le 2 R \eta_j + \eta_j^2 \le 2.1 R \eta_j \le 0.0063\,\delta^2 < \frac{9}{64} R^2 \delta^2 \le b^2/4$ (as $\frac{9}{64} \cdot 0.09 = \frac{81}{6400} > 0.012$). Thus $b^2 - q \ge \frac{3}{4} b^2 > b^2/4$, and the smaller root $s_j := b - \sqrt{b^2 - q} = q/(b + \sqrt{b^2 - q})$ satisfies
$$
|s_j| \le \frac{2.1 R \eta_j}{\frac{3}{2} \cdot \frac{3}{4} R\cos\theta_{j+1}} = \frac{28}{15}\,\frac{\eta_j}{\cos\theta_{j+1}} \le \frac{2\eta_j}{\cos\theta_{j+1}} \le \frac{2\delta}{100} < 0.001.
$$
Hence $\tau_j' := \tau_j + s_j > 0.19 > 0$, and $x_{j+1}' := p + s_j v_j' \in \partial B_R(c)$ satisfies $|x_{j+1}' - x_{j+1}| \le \eta_j + |s_j| \le 3\eta_j / \cos\theta_{j+1} < 0.0015$. Letting $\Delta\gamma_{j+1} \in (-\pi, \pi)$ be the signed angle from $n_{j+1}$ to $n_{j+1}' := (x_{j+1}' - c)/R$, we have $t := |x_{j+1}' - x_{j+1}|/(2R) < 0.0025$, so $\arcsin t \le t/\sqrt{1 - t^2} \le 1.1\, t$. Thus the arc-length distance is $R|\Delta\gamma_{j+1}| = 2R\arcsin t \le 1.1 |x_{j+1}' - x_{j+1}| \le 3.3\,\eta_j / \cos\theta_{j+1} \le 1.1\,\delta^2/100$, and $|\Delta\gamma_{j+1}| \le 11\,\eta_j / \cos\theta_{j+1}$. Specular reflection changes the outgoing angle by $\beta_{j+1}' - \beta_{j+1} = 2\Delta\gamma_{j+1} - (\beta_j' - \beta_j)$, so $|\beta_{j+1}' - \beta_{j+1}| \le 22\,\eta_j/\cos\theta_{j+1} + \eta_j \le 23\,\eta_j/\cos\theta_{j+1}$, and therefore $\rho_{j+1} \le 26\,\eta_j/\cos\theta_{j+1} \le \frac{26(1+\tau_j)}{\cos\theta_{j+1}} \rho_j$, completing the induction for (30). Also $\cos\theta_{j+1}' = -n_{j+1}' \cdot v_j' \ge \cos\theta_{j+1} - |\Delta\gamma_{j+1}| - |\beta_j' - \beta_j| \ge \delta - 12\,\eta_j/\cos\theta_{j+1} \ge \delta - \delta^2/100 > \frac{3}{4}\delta$.

For $j = d$, since $R_{\mathcal{H}}(z) \notin \mathcal{B}_{\delta, 1}$, we have $\sigma_e \cos\beta_d \ge \delta$, so $\sigma_e \cos\beta_d' \ge \delta - |\beta_d' - \beta_d| \ge \frac{3}{4}\delta$. Putting $p_d := x_d' + \tau_d v_d'$, we have $|p_d - x_{d+1}| \le \eta_d$, so the ray reaches $X = a_{\mathrm{exit}}$ at $\tau_d' := \tau_d + s_d$ with $s_d := (a_{\mathrm{exit}} - p_{d, x})/\cos\beta_d'$, satisfying $|s_d| \le \frac{4}{3}\eta_d/\delta \le \frac{4}{300}\delta < 0.001 < \tau_d$; set $x_{d+1}' := x_d' + \tau_d' v_d' = (a_{\mathrm{exit}}, y_e')$.

Now check obstacle clearance and vertical-line crossings for each $0 \le j \le d$. For any $\tau \in [0, \tau_j']$, setting $\bar\tau := \min(\tau, \tau_j) \in [0, \tau_j]$ gives $|(x_j' + \tau v_j') - (x_j + \bar\tau v_j)| \le \eta_j + |s_j| \le \frac{\delta^2}{100} + \frac{2\delta}{100} < \frac{\delta}{4}$. The open segment $(x_j', x_{j+1}')$ avoids $\overline{B_R(c^{(j)})}$ (for $j \ge 1$) because $v_j' \cdot n_j' = \cos\theta_j' > 0$, and avoids $\overline{B_R(c^{(j+1)})}$ (for $j < d$) because $s_j$ is the smaller root of $|w + s v_j'|^2 = R^2$. For any other disk center $c_{p, q}$, every point of $[x_j, x_{j+1}]$ outside $(p, p+1) \times (q, q+1)$ lies at distance at least $0.5 > R + \delta$ from $c_{p, q}$; if $[x_j, x_{j+1}]$ enters $(p, p+1) \times (q, q+1)$, it does so at a non-corner boundary point $z_0$ corresponding to some $F^m(z)$ ($0 \le m < n_{\mathrm{esc}}(z)$) with $x(s_m) \notin C_0$, and since $F^m(z) \notin \mathcal{B}_{\delta, 2}$ and $[x_j, x_{j+1}]$ misses $\overline{B_R(c_{p, q})}$, we have $\operatorname{dist}(c_{p, q}, z_0 + [0, \infty) v_j) \ge R + \delta$. Thus $\operatorname{dist}(c_{p, q}, [x_j, x_{j+1}]) \ge R + \delta$, and hence $\operatorname{dist}(c_{p, q}, [x_j', x_{j+1}']) \ge R + \frac{3}{4}\delta$.

Finally, because each $\partial B_R(c_{p, q})$ lies in $[p + 0.2, p + 0.8] \times \mathbb{R}$, while $x_{0, x}' = x_{0, x} = 0$ and $x_{d+1, x}' = x_{d+1, x} = a_{\mathrm{exit}}$, the open segment $(x_j', x_{j+1}')$ crosses precisely the same vertical lines $X = a$ ($a \in \mathbb{Z}$) as $(x_j, x_{j+1})$. For any such crossing $a$ (and also for $a = a_{\mathrm{exit}}$ when $j = d$), let $\tau_a \in (0, \tau_j]$ be the unperturbed crossing time and $(a, y_a) := x_j + \tau_a v_j$. Since $z \in \mathcal{M}_\infty$, $(a, y_a) \notin \mathbb{Z}^2$ and corresponds to $F^m(z)$ for some $1 \le m \le n_{\mathrm{esc}}(z)$, so $|\cos\beta_j| \ge \delta$ and $\operatorname{dist}(\Pi_1(y_a), \partial J_l) \ge \delta$ ($l = 1$ for $a$ even, $l = 2$ for $a$ odd). Hence $|\cos\beta_j'| \ge \frac{3}{4}\delta$, $p_a := x_j' + \tau_a v_j'$ satisfies $|p_a - (a, y_a)| \le \eta_j$, and the perturbed crossing occurs at $\tau_a + s_a$ with $|s_a| = |a - p_{a, x}|/|\cos\beta_j'| \le \frac{4}{3}\eta_j/\delta$, giving
$$
|y_a' - y_a| \le \eta_j + |s_a| \le \frac{7}{3}\,\frac{\eta_j}{\delta} \le \frac{7}{300}\,\delta < \frac{\delta}{25} < \frac{\delta}{2}.
$$
Since $\Pi_1$ is $1$-Lipschitz, every intermediate crossing (where $\Pi_1(y_a) \notin \overline{J_l}$) satisfies $\operatorname{dist}(\Pi_1(y_a'), \overline{J_l}) > \delta/2$, while the exit crossing (where $y_e \in r_{q_e}(J_{l_{\mathrm{out}}})$ and $\operatorname{dist}(y_e, \partial r_{q_e}(J_{l_{\mathrm{out}}})) \ge \delta$) satisfies $y_e' \in r_{q_e}(J_{l_{\mathrm{out}}})$ with $\operatorname{dist}(y_e', \partial r_{q_e}(J_{l_{\mathrm{out}}})) > \delta/2$. $\square$

---

## 4. Caustic-free WKB quasimodes and modal projection

Because the disk scatterers are strictly convex, a parallel beam entering lead $1$ remains strictly diverging after every reflection and never forms a caustic. Moreover, the backward reflection maps contract uniformly, so wavefront derivatives of every order stay uniformly bounded independently of the number of bounces $d$, the grazing threshold $\delta_0$, and the flight length $L$.

### 4.1. Admissible ray tubes and uniform wavefront geometry

**Definition 4.1 (Admissible unfolded ray tube).** *Fix $W \in (0, 0.4)$. An admissible unfolded ray tube with parameters $(d, \delta_0, L, I_0, \theta_q, l_{\mathrm{out}})$ consists of $d \in \mathbb{Z}_{\ge 0}$, $\delta_0 \in (0, 1/2]$, $L \ge 1$ with $d \le L$, a nonempty open interval $I_0 \subset J_1$, an angle $\theta_q \in (-\pi/2, \pi/2)$ with $\cos\theta_q \ge \delta_0$, disk centers $c^{(1)}, \dots, c^{(d)} \in (\mathbb{Z} + \frac{1}{2})^2$, integers $a_{\mathrm{exit}}, q_e \in \mathbb{Z}$ (with $l_{\mathrm{out}} = 1$ if $a_{\mathrm{exit}}$ is even and $l_{\mathrm{out}} = 2$ if $a_{\mathrm{exit}}$ is odd), and a sign $\sigma_e \in \{+1, -1\}$ (with $a_{\mathrm{exit}} \ge 1$ and $\sigma_e = +1$ if $d = 0$), such that for every $y \in I_0$:*
1. *The unfolded ray from $(0, y)$ in direction $(\cos\theta_q, \sin\theta_q)$ successively reflects specularly off $\partial B_R(c^{(1)}), \dots, \partial B_R(c^{(d)})$ at points $x_j(y)$ with outgoing angles $\theta_j \in (-\pi/2, \pi/2)$ satisfying $\cos\theta_j \ge \delta_0$, and then meets $X = a_{\mathrm{exit}}$ at $(a_{\mathrm{exit}}, y_e(y))$ with $y_e(y) \in r_{q_e}(J_{l_{\mathrm{out}}})$ and $\sigma_e \cos\beta_d \ge \delta_0$.*
2. *For every $0 \le j \le d$, the open segment between consecutive endpoints is disjoint from $\mathcal{O}$, and every crossing $(a, y_a)$ of that open segment with $a \in \mathbb{Z}$ satisfies $\Pi_1(y_a) \notin \overline{J_l}$ ($l = 1$ for $a$ even, $l = 2$ for $a$ odd).*
3. *For each $1 \le j \le d$, the image $\{x_j(y) : y \in I_0\}$ lies in an open arc of $\partial B_R(c^{(j)})$ of arclength at most $\min(0.01, \delta_0 / 20)$.*
4. *Writing $\tau_{\max, j}$ for the supremum over $y \in I_0$ of the $j$-th flight time, we have $\sum_{j=0}^d \tau_{\max, j} \le L + 1$.*

Note that in an admissible tube, consecutive disk centers satisfy $c^{(j)} \neq c^{(j+1)}$ (since each ray leaves $\partial B_R(c^{(j)})$ strictly outward), so the $j$-th flight time is at least $0.4$ for $1 \le j \le d - 1$, at least $0.2$ for $j = 0$ and $j = d$ when $d \ge 1$, and at least $1$ when $d = 0$.

For $j = 0$, parametrize the entry segment by $\gamma_0(\alpha) := 0$, $x_0(\alpha) := (0, \alpha)$, $n_0(\alpha) := (1, 0)$, $\theta_0(\alpha) := \theta_q$, and $\beta_0(\alpha) := \theta_q$ for $\alpha \in I_0$. For $1 \le j \le d$, parametrize $\partial B_R(c^{(j)})$ counterclockwise by $\gamma_j(\alpha) := \alpha/R$, $n_j(\alpha) := (\cos\gamma_j(\alpha), \sin\gamma_j(\alpha))$, and $x_j(\alpha) := c^{(j)} + R n_j(\alpha)$, so $x_j'(\alpha) = n_j(\alpha)^\perp$.

**Lemma 4.2 (Uniform wavefront derivatives and ray-coordinate diffeomorphisms).** *Consider an admissible unfolded ray tube $(d, \delta_0, L, I_0, \theta_q, l_{\mathrm{out}})$.*
1. *For each $1 \le j \le d$, the $j$-th collision points form an open arclength interval $I_j \subset \mathbb{R}$ with $|I_j| \le \min(0.01, \delta_0/20)$, and there are a strictly decreasing $C^\infty$ diffeomorphism $g_j : I_j \to I_{j-1}$ and smooth functions $\tau_j, \theta_j, \beta_j \in C^\infty(I_j)$ (with $\beta_j = \gamma_j + \theta_j$, $v_j := (\cos\beta_j, \sin\beta_j)$, and $J_j(\alpha, \tau) := \cos\theta_j(\alpha) + \tau \beta_j'(\alpha)$ for $0 \le j \le d$) such that $x_j(\alpha) = x_{j-1}(g_j(\alpha)) + \tau_j(\alpha) v_{j-1}(g_j(\alpha))$ and*
$$
g_j'(\alpha) = -\frac{\cos\theta_j(\alpha)}{J_{j-1}(g_j(\alpha), \tau_j(\alpha))}, \qquad \tau_j'(\alpha) = \sin\theta_j(\alpha) - \sin\theta_{j-1}(g_j(\alpha))\, g_j'(\alpha), \qquad \beta_j'(\alpha) = \frac{20}{3} - \beta_{j-1}'(g_j(\alpha))\, g_j'(\alpha). \tag{31}
$$
*Similarly, the exit heights form an open interval $I_e \subset r_{q_e}(J_{l_{\mathrm{out}}})$, and there are a $C^\infty$ diffeomorphism $g_e : I_e \to I_d$ and $\tau_e \in C^\infty(I_e)$ such that $(a_{\mathrm{exit}}, Y) = x_d(g_e(Y)) + \tau_e(Y) v_d(g_e(Y))$ and*
$$
g_e'(Y) = \frac{\cos\beta_d(g_e(Y))}{J_d(g_e(Y), \tau_e(Y))}, \qquad \tau_e'(Y) = \sin\beta_d(g_e(Y)) - \sin\theta_d(g_e(Y))\, g_e'(Y). \tag{32}
$$
2. *For $j = 1$ (if $d \ge 1$), $\beta_1' \equiv \frac{20}{3}$, $\beta_1^{(p)} \equiv 0$ for $p \ge 2$, and $|g_1^{(p)}|, |\tau_1^{(p)}| \le 2 (10/3)^{p-1} \delta_0^{-1}$ for all $p \ge 1$. For every $2 \le j \le d$, $\beta_j' \in [\frac{20}{3}, \frac{55}{6}] \subset [\frac{20}{3}, 10]$, $|g_j'| \le \frac{3}{8}$, and $|\tau_j'| \le \frac{11}{8}$. For every integer $p \ge 1$, there exists an absolute constant $K_p > 0$ (independent of $j, d, \delta_0, L, W$) such that $|\beta_j^{(p)}|, |\theta_j^{(p)}| \le K_p$ for all $1 \le j \le d$, $|g_j^{(p)}|, |\tau_j^{(p)}| \le K_p$ for all $2 \le j \le d$, and $|g_e^{(p)}|, |\tau_e^{(p)}| \le K_p$ on $I_e$ (for all $d \ge 0$).*
3. *Put $\epsilon_0 := \delta_0 / 20$. For every $0 \le j \le d$, the map $X_j : I_j \times (-\epsilon_0, \infty) \to \mathbb{R}^2$, $X_j(\alpha, \tau) := x_j(\alpha) + \tau v_j(\alpha)$, is a $C^\infty$ diffeomorphism onto an open subset of $\mathbb{R}^2$, with $|\det DX_j(\alpha, \tau)| = J_j(\alpha, \tau) \ge \delta_0 / 2$ (and $J_j(\alpha, \tau) \ge \delta_0$ for $\tau \ge 0$).*

*Proof.* (1) We construct $I_j, g_j, \tau_j, \theta_j, \beta_j$ inductively for $j = 1, \dots, d$, keeping $\beta_{j-1}' \ge 0$ (true for $j = 1$ since $\beta_0' = 0$). For $\alpha_- \in I_{j-1}$, since the ray hits $\partial B_R(c^{(j)})$ with $-v_{j-1} \cdot n_j = \cos\theta_j \ge \delta_0 > 0$, the implicit function theorem gives smooth forward maps $\alpha_- \mapsto \tau_{\mathrm{end}, j-1}(\alpha_-)$ and (lifting to the arc of length at most $0.01 < 2\pi R$) $\alpha_- \mapsto \alpha_+(\alpha_-)$ satisfying $x_j(\alpha_+) = x_{j-1}(\alpha_-) + \tau_{\mathrm{end}, j-1} v_{j-1}(\alpha_-)$. Note that $v_j = v_{j-1} - 2(v_{j-1} \cdot n_j) n_j$ gives $v_{j-1} \cdot n_j = -\cos\theta_j$ and $v_{j-1} \cdot n_j^\perp = v_j \cdot n_j^\perp = \sin\theta_j$, hence $\beta_{j-1} \equiv \gamma_j - \theta_j + \pi \pmod{2\pi}$ and $\beta_j = \gamma_j + \theta_j \equiv 2\gamma_j - \beta_{j-1} + \pi \pmod{2\pi}$. Also $x_{j-1}' = n_{j-1}^\perp = \sin\theta_{j-1}\, v_{j-1} + \cos\theta_{j-1}\, v_{j-1}^\perp$ and $v_{j-1}' = \beta_{j-1}' v_{j-1}^\perp$. Differentiating $x_j(\alpha_+) = x_{j-1}(\alpha_-) + \tau_{\mathrm{end}, j-1} v_{j-1}(\alpha_-)$ with respect to $\alpha_-$ and dotting with $v_{j-1}^\perp$ (using $n_j^\perp \cdot v_{j-1}^\perp = n_j \cdot v_{j-1} = -\cos\theta_j$) gives $-\cos\theta_j\, \alpha_+' = J_{j-1}(\alpha_-, \tau_{\mathrm{end}, j-1}) \ge \delta_0 > 0$. Thus $\alpha_+' < 0$, so $I_j := \alpha_+(I_{j-1})$ is an open interval of length at most $\min(0.01, \delta_0/20)$, $g_j := \alpha_+^{-1} : I_j \to I_{j-1}$ is a strictly decreasing $C^\infty$ diffeomorphism, and with $\tau_j := \tau_{\mathrm{end}, j-1} \circ g_j$ the first identity in (31) holds. Differentiating $x_j(\alpha) = x_{j-1}(g_j) + \tau_j v_{j-1}(g_j)$ and dotting with $v_{j-1}(g_j)$ gives $\sin\theta_j = \sin\theta_{j-1}(g_j) g_j' + \tau_j'$, and differentiating $\beta_j \equiv 2\gamma_j - \beta_{j-1}(g_j) + \pi$ (with $2/R = 20/3$) gives the third identity in (31), in particular $\beta_j' \ge 20/3 > 0$.

At the exit $X = a_{\mathrm{exit}}$, $\tau_{\mathrm{end}, d}(\alpha) := (a_{\mathrm{exit}} - x_{d, x}(\alpha))/\cos\beta_d(\alpha)$ and $Y(\alpha) := x_{d, y}(\alpha) + \tau_{\mathrm{end}, d}(\alpha) \sin\beta_d(\alpha)$ are smooth on $I_d$. Differentiating $(a_{\mathrm{exit}}, Y(\alpha)) = x_d(\alpha) + \tau_{\mathrm{end}, d}(\alpha) v_d(\alpha)$ and dotting with $v_d^\perp = (-\sin\beta_d, \cos\beta_d)$ gives $Y'(\alpha) \cos\beta_d(\alpha) = J_d(\alpha, \tau_{\mathrm{end}, d}(\alpha)) \ge \delta_0 > 0$. Since $\sigma_e \cos\beta_d \ge \delta_0$, $Y$ is strictly monotone with smooth inverse $g_e : I_e \to I_d$ on the open interval $I_e := Y(I_d) \subset r_{q_e}(J_{l_{\mathrm{out}}})$. Setting $\tau_e := \tau_{\mathrm{end}, d} \circ g_e$ and dotting with $v_d$ yields (32).

(2) For $j = 1$, $\beta_0' = 0$ and $J_0 = \cos\theta_q \ge \delta_0$, so $\beta_1' = 20/3$, $\theta_1' = \beta_1' - 1/R = 10/3$, and $\beta_1^{(p)} = \theta_1^{(p)} = 0$ for $p \ge 2$. Since $g_1' = -\cos\theta_1 / \cos\theta_q$ and $\tau_1' = \sin\theta_1 - \sin\theta_q\, g_1'$, we have $|g_1^{(p)}| \le (10/3)^{p-1} \delta_0^{-1}$ and $|\tau_1^{(p)}| \le (10/3)^{p-1}(1 + \delta_0^{-1}) \le 2(10/3)^{p-1}\delta_0^{-1}$ for all $p \ge 1$.

For $j \ge 2$, we have $\tau_j \ge 0.4$ and $\beta_{j-1}' \ge 20/3$, so $J_{j-1}(g_j, \tau_j) \ge 0.4 \cdot \frac{20}{3} = \frac{8}{3}$. Hence $|g_j'| \le \frac{3}{8}$ and $|\tau_j'| \le 1 + \frac{3}{8} = \frac{11}{8}$. Define
$$
H_j(\alpha) := \tau_j(\alpha) + \frac{\cos\theta_{j-1}(g_j(\alpha))}{\beta_{j-1}'(g_j(\alpha))} \ge 0.4,
$$
so that $J_{j-1}(g_j, \tau_j) = \beta_{j-1}'(g_j) H_j$, $g_j' = -\cos\theta_j / (\beta_{j-1}'(g_j) H_j)$, and $\beta_j' = \frac{20}{3} + \cos\theta_j / H_j$. In particular, $\beta_j' \in [\frac{20}{3}, \frac{20}{3} + \frac{5}{2}] = [\frac{20}{3}, \frac{55}{6}] \subset [\frac{20}{3}, 10]$ and $\theta_j' = \beta_j' - \frac{10}{3} \in [\frac{10}{3}, \frac{35}{6}]$. Thus the $p = 1$ bounds hold with $K_1 = 10$ (noting also that $|g_e'| \le 1$ and $|\tau_e'| \le 2$, as verified below).

We prove the bounds for $\beta_j^{(p)}, \theta_j^{(p)}, g_j^{(p)}, \tau_j^{(p)}$ by induction on $p \ge 2$ (noting $\theta_j^{(p)} = \beta_j^{(p)}$ for $p \ge 2$). Assume $K_1, \dots, K_{p-1}$ are established. For $j \ge 2$ and $1 \le m \le p - 2$, $H_j^{(m)}$ depends by the Leibniz and chain rules only on $\tau_j^{(1)}, \dots, \tau_j^{(m)}$, $g_j^{(1)}, \dots, g_j^{(m)}$, $\sin\theta_{j-1}, \cos\theta_{j-1}$, $\theta_{j-1}^{(1)}, \dots, \theta_{j-1}^{(m)}$, $\beta_{j-1}^{(1)}, \dots, \beta_{j-1}^{(m+1)}$, and $(\beta_{j-1}')^{-1} \le 3/20$, so $\|H_j^{(m)}\|_\infty$ is bounded by a constant depending only on $p$ and $K_1, \dots, K_{p-1}$. For $m = p - 1$, $\beta_{j-1}^{(p)}$ enters $H_j^{(p-1)}$ solely through the single term $-\cos\theta_{j-1}(g_j) (\beta_{j-1}'(g_j))^{-2} \beta_{j-1}^{(p)}(g_j) (g_j')^{p-1}$. Differentiating $\beta_j' = \frac{20}{3} + \cos\theta_j \cdot H_j^{-1}$ to order $p - 1$, $H_j^{(p-1)}$ enters solely through $-\cos\theta_j \cdot H_j^{-2} H_j^{(p-1)}$, while all remaining terms involve only $H_j^{-1} \le 5/2$, $H_j^{(1)}, \dots, H_j^{(p-2)}$, and derivatives of $\theta_j, \theta_{j-1}, \beta_{j-1}, g_j, \tau_j$ of order at most $p - 1$. Therefore there exists $D_p > 0$ depending only on $p$ and $K_1, \dots, K_{p-1}$ such that
$$
\bigl|\beta_j^{(p)}(\alpha)\bigr| \le \frac{\cos\theta_j(\alpha)\, \cos\theta_{j-1}(g_j(\alpha))}{J_{j-1}(g_j(\alpha), \tau_j(\alpha))^2}\, |g_j'(\alpha)|^{p-1}\, \bigl|\beta_{j-1}^{(p)}(g_j(\alpha))\bigr| + D_p \le \left(\frac{3}{8}\right)^{p+1} \|\beta_{j-1}^{(p)}\|_\infty + D_p.
$$
Since $(3/8)^{p+1} \le (3/8)^3 < 1/2$ and $\|\beta_1^{(p)}\|_\infty = 0$, induction on $j$ gives $\|\beta_j^{(p)}\|_\infty \le 2 D_p$ for all $1 \le j \le d$. This in turn bounds $\|H_j^{(p-1)}\|_\infty$ uniformly, and differentiating $g_j' = -\cos\theta_j / (\beta_{j-1}'(g_j) H_j)$ and then $\tau_j' = \sin\theta_j - \sin\theta_{j-1}(g_j) g_j'$ to order $p - 1$ bounds $\|g_j^{(p)}\|_\infty$ and $\|\tau_j^{(p)}\|_\infty$ by an absolute constant depending only on $p$.

For the exit map, if $d = 0$, then $g_e(Y) = Y - a_{\mathrm{exit}} \tan\theta_q$ and $\tau_e(Y) = a_{\mathrm{exit}} / \cos\theta_q$, so $g_e' = 1$, $g_e^{(p)} = 0$ ($p \ge 2$), and $\tau_e^{(p)} = 0$ ($p \ge 1$). If $d \ge 1$, then $\tau_e \ge 0.2$, so $H_e(Y) := \tau_e(Y) + \cos\theta_d(g_e(Y))/\beta_d'(g_e(Y)) \ge 0.2$ and $J_d(g_e, \tau_e) = \beta_d'(g_e) H_e \ge \frac{4}{3}$, giving $|g_e'| \le \frac{3}{4}$ and $|\tau_e'| \le \frac{7}{4}$. Differentiating $g_e' = \cos\beta_d(g_e)/(\beta_d'(g_e) H_e)$ and $\tau_e' = \sin\beta_d(g_e) - \sin\theta_d(g_e) g_e'$ inductively in $p \ge 2$ (using the already established uniform bounds on $\beta_d^{(m)}, \theta_d^{(m)}$ and $H_e^{-1} \le 5$) yields uniform absolute bounds on $\|g_e^{(p)}\|_\infty$ and $\|\tau_e^{(p)}\|_\infty$.

(3) Since $\partial_\tau X_j = v_j$ and $\partial_\alpha X_j = \sin\theta_j\, v_j + J_j\, v_j^\perp$, we have $|\det DX_j| = |J_j|$. For $j = 0$, $J_0 = \cos\theta_q \ge \delta_0$ and $X_0$ is an invertible affine map. For $j \ge 1$ and $\tau > -\epsilon_0$, since $\beta_j' \in [\frac{20}{3}, 10]$, we have $J_j(\alpha, \tau) \ge \delta_0 - 10 \epsilon_0 = \delta_0 / 2 > 0$ (and $J_j \ge \delta_0$ for $\tau \ge 0$). Thus $X_j$ is a local diffeomorphism. To check injectivity, suppose $X_j(\alpha_1, \tau_1) = X_j(\alpha_2, \tau_2)$ with $\alpha_1, \alpha_2 \in I_j$ and $\tau_1, \tau_2 > -\epsilon_0$. If $\alpha_1 = \alpha_2$, then $\tau_1 = \tau_2$. Otherwise assume $\alpha_1 < \alpha_2$. Then $0 < \beta_j(\alpha_2) - \beta_j(\alpha_1) \le 10(\alpha_2 - \alpha_1) \le 0.1 < \pi/2$, so $\sin(\beta_j(\alpha_2) - \beta_j(\alpha_1)) \in (0, 10(\alpha_2 - \alpha_1)]$. For every $s \in [\alpha_1, \alpha_2]$, $|\gamma_j(s) - \gamma_j(\alpha_1)| = (s - \alpha_1)/R \le \frac{10}{3} \cdot \frac{\delta_0}{20} = \frac{\delta_0}{6}$, so $n_j(s)^\perp \cdot v_j(\alpha_1)^\perp = \cos(\beta_j(\alpha_1) - \gamma_j(s)) \ge \cos\theta_j(\alpha_1) - \frac{\delta_0}{6} \ge \frac{5}{6}\delta_0$. Dotting $0 = X_j(\alpha_2, \tau_2) - X_j(\alpha_1, \tau_1)$ with $v_j(\alpha_1)^\perp$ gives
$$
0 = \int_{\alpha_1}^{\alpha_2} n_j(s)^\perp \cdot v_j(\alpha_1)^\perp\, ds + \tau_2 \sin\bigl(\beta_j(\alpha_2) - \beta_j(\alpha_1)\bigr) \ge \left(\frac{5}{6}\delta_0 - 10\epsilon_0\right)(\alpha_2 - \alpha_1) = \frac{\delta_0}{3}(\alpha_2 - \alpha_1) > 0,
$$
a contradiction (the second term is nonnegative if $\tau_2 \ge 0$ and at least $-10\epsilon_0(\alpha_2 - \alpha_1)$ if $-\epsilon_0 < \tau_2 < 0$). $\square$

### 4.2. WKB transport, folding, and boundary traces

Fix once and for all a sequence of constants $\{C_p^\chi\}_{p \ge 0}$ (with $C_0^\chi = 1$); specifically, fix a smooth ramp $\varrho \in C^\infty(\mathbb{R}; [0, 1])$ with $\varrho(t) = 0$ for $t \le 1/4$ and $\varrho(t) = 1$ for $t \ge 3/4$, and set $C_p^\chi := \|\varrho^{(p)}\|_\infty$. For any open interval $(a, b)$ of length $L_\eta > 0$ and any $w_{\mathrm{eff}} \in (0, L_\eta / 4]$, the window $\chi(\eta) := L_\eta^{-1/2} \varrho((\eta - a)/w_{\mathrm{eff}}) \varrho((b - \eta)/w_{\mathrm{eff}}) \in C_c^\infty(a, b)$ satisfies $0 \le \chi \le L_\eta^{-1/2}$, $\chi = L_\eta^{-1/2}$ on $[a + w_{\mathrm{eff}}, b - w_{\mathrm{eff}}]$ (hence $\|\chi\|_{L^2}^2 \ge 1 - 2 w_{\mathrm{eff}}/L_\eta$), and $\|\chi^{(p)}\|_{L^2} \le C_p^\chi w_{\mathrm{eff}}^{-p}$ for all $p \ge 0$ (since the two transition intervals $(a, a + w_{\mathrm{eff}})$ and $(b - w_{\mathrm{eff}}, b)$ are disjoint).

Given an admissible tube and $w_{\mathrm{eff}} > 0$, define
$$
\mu_0 := \max(w_{\mathrm{eff}}^{-1},\, \delta_0^{-1}), \qquad \mu_1 := \delta_0^{-1} \mu_0 \ge \delta_0^{-2} \ge 4, \qquad S_0 := (1 + L)\delta_0^{-2}\mu_1^2, \qquad \rho_{\mathrm{WKB}} := k^{-1}(1 + L)^2 \delta_0^{-2} \mu_1^2.
$$

**Lemma 4.3 (Folded WKB quasimode).** *Let $(d, \delta_0, L, I_0, \theta_q, l_{\mathrm{out}})$ be an admissible unfolded ray tube, let $w_{\mathrm{eff}} > 0$, and let $\chi \in C_c^\infty(I_0 - y_{1, 0})$ satisfy $\|\chi^{(p)}\|_{L^2} \le C_p^\chi w_{\mathrm{eff}}^{-p}$ for all $p \ge 0$. Fix an integer $M \ge 0$ and $k > 0$ with $\rho_{\mathrm{WKB}} \le 1$. Then there exists $u \in C^\infty(\overline{\Omega_0})$ vanishing on $\partial\Omega_0 \setminus (\Sigma_{1, 0} \cup \Sigma_{2, 0})$ such that:*
1. *For an absolute constant $C_M > 0$ depending only on $M$ (and the fixed ramp $\varrho$),*
$$
\|(-\Delta - k^2) u\|_{L^2(\Omega_0)} \le C_M\, k^{-1/2} (1 + L)^3 \delta_0^{-2} \mu_1^2\, \rho_{\mathrm{WKB}}^M. \tag{33}
$$
2. *On the lead mouths $\Sigma_{l, 0}$ ($l = 1, 2$), we have $u|_{\Sigma_{l, 0}} = \delta_{l, 1} w^{\mathrm{in}} + \delta_{l, l_{\mathrm{out}}} w^{\mathrm{out}}$ and $(\partial_\xi u)|_{\Sigma_{l, 0}} = \delta_{l, 1} (w^{\mathrm{in}})' + \delta_{l, l_{\mathrm{out}}} (w^{\mathrm{out}})'$ (here primes denote normal-derivative traces, not $\eta$-derivatives), where*
$$
w^{\mathrm{in}} = k^{-1/2} \nu_{\mathrm{in}}^{-1/2} \mathcal{A}_{\mathrm{in}} e^{i k \Phi_{\mathrm{in}}}, \qquad (w^{\mathrm{in}})' = \bigl(-i k^{1/2} \nu_{\mathrm{in}}^{1/2} \mathcal{A}_{\mathrm{in}} + k^{-1/2} \mathcal{B}_{\mathrm{in}}\bigr) e^{i k \Phi_{\mathrm{in}}},
$$
*with $\Phi_{\mathrm{in}}(\eta) = \eta \sin\theta_q$, $\nu_{\mathrm{in}} = \cos\theta_q$, $\mathcal{A}_{\mathrm{in}} = \chi$, and $\mathcal{B}_{\mathrm{in}} \in C_c^\infty(I_0 - y_{1, 0})$; and*
$$
w^{\mathrm{out}} = k^{-1/2} \nu_e^{-1/2} \mathcal{A}_e e^{i k \Phi_e}, \qquad (w^{\mathrm{out}})' = \bigl(+i k^{1/2} \nu_e^{1/2} \mathcal{A}_e + k^{-1/2} \mathcal{B}_e\bigr) e^{i k \Phi_e},
$$
*with $\mathcal{A}_e, \mathcal{B}_e \in C_c^\infty(\tilde I_e)$ for an open interval $\tilde I_e \subset (0, W)$, $\Phi_e \in C^\infty(\tilde I_e; \mathbb{R})$, and $\nu_e := \sqrt{1 - (\Phi_e')^2} \ge \delta_0$. Moreover, for every $p \ge 1$ there is an absolute constant $K_p' \ge 1$ with $|\Phi_e^{(p)}|, |\nu_e^{(p)}| \le K_p'$ on $\tilde I_e$, and for every $p \ge 0$ there is a constant $C_{M, p}$ (depending only on $M, p$, and $\varrho$) such that*
$$
\|\mathcal{A}_{\mathrm{in}}^{(p)}\|_{L^2(0, W)},\, \|\mathcal{A}_e^{(p)}\|_{L^2(0, W)} \le C_{M, p}\, \mu_1^p, \qquad \|\mathcal{B}_{\mathrm{in}}^{(p)}\|_{L^2(0, W)},\, \|\mathcal{B}_e^{(p)}\|_{L^2(0, W)} \le C_{M, p}\, \delta_0^{-3/2} \mu_1^{p+1}. \tag{34}
$$

*Proof.* Define the phases $\phi_j \in C^\infty(I_j \times (-\epsilon_0, \infty))$ inductively by $\phi_0(\alpha, \tau) := (\alpha - y_{1, 0})\sin\theta_q + \tau$ and $\phi_j(\alpha, \tau) := \phi_{j-1}(g_j(\alpha), \tau_j(\alpha)) + \tau$ for $1 \le j \le d$. By (31) and induction, $\partial_\alpha \phi_j(\alpha, \tau) = \sin\theta_{j-1}(g_j) g_j' + \tau_j' = \sin\theta_j(\alpha)$ and $\partial_\tau \phi_j = 1$.

In the ray coordinates $X_j$ on $I_j \times (-\epsilon_0, \infty)$, since $\partial_\tau X_j = v_j$ and $\partial_\alpha X_j = \sin\theta_j\, v_j + J_j\, v_j^\perp$, the Cartesian gradient in the orthonormal frame $\{v_j, v_j^\perp\}$ is $\nabla f = (\partial_\tau f) v_j + (D_j f) v_j^\perp$, where $D_j := J_j^{-1}(\partial_\alpha - \sin\theta_j \partial_\tau)$. Hence $\nabla \phi_j = v_j$ and $|\nabla \phi_j|^2 = 1$. Since $v_j = (\cos\beta_j, \sin\beta_j)$ and $v_j^\perp = (-\sin\beta_j, \cos\beta_j)$, we have $\operatorname{div} v_j = v_j^\perp \cdot \nabla \beta_j = D_j \beta_j = \beta_j'/J_j$ and $\operatorname{div} v_j^\perp = -v_j \cdot \nabla \beta_j = -\partial_\tau \beta_j = 0$. Therefore $\Delta f = \partial_\tau^2 f + (\beta_j'/J_j) \partial_\tau f + D_j^2 f$ and $\Delta \phi_j = \beta_j'/J_j$. For any smooth $B$, writing $A = J_j^{-1/2} B$ and using $\partial_\tau J_j = \beta_j'$, direct differentiation gives $J_j^{1/2}(2\nabla\phi_j \cdot \nabla A + (\Delta\phi_j) A) = 2\partial_\tau B$ and
$$
\mathcal{L}_j B := J_j^{1/2} \Delta\bigl(J_j^{-1/2} B\bigr) = \partial_\tau^2 B + \frac{(\beta_j')^2}{4 J_j^2} B + Q_j^2 B, \qquad Q_j B := J_j^{1/2} D_j\bigl(J_j^{-1/2} B\bigr) = D_j B + q_j B, \tag{35}
$$
where $q_j := -\frac{D_j J_j}{2 J_j} = \frac{1}{2} J_j D_j(J_j^{-1}) = \frac{1}{2}(\partial_\alpha - \sin\theta_j \partial_\tau)(J_j^{-1})$.

Set $w_j(\alpha) := |g_j'(\alpha)|^{1/2}$ for $1 \le j \le d$. Define $B_{j, r} \in C^\infty(I_j \times (-\epsilon_0, \infty))$ recursively in $r = 0, \dots, M$ and $j = 0, \dots, d$ by $B_{0, 0}(\alpha, 0) := \chi(\alpha - y_{1, 0})$, $B_{0, r}(\alpha, 0) := 0$ for $r \ge 1$, $B_{j, r}(\alpha, 0) := -w_j(\alpha) B_{j-1, r}(g_j(\alpha), \tau_j(\alpha))$ for $1 \le j \le d$, and
$$
B_{j, 0}(\alpha, \tau) := B_{j, 0}(\alpha, 0), \qquad B_{j, r}(\alpha, \tau) := B_{j, r}(\alpha, 0) - \frac{1}{2} \int_0^\tau (\mathcal{L}_j B_{j, r-1})(\alpha, \tau')\, d\tau' \quad (r \ge 1).
$$
Set $U_j(\alpha, \tau) := k^{-1/2} e^{i k \phi_j(\alpha, \tau)} \sum_{r=0}^M (ik)^{-r} J_j(\alpha, \tau)^{-1/2} B_{j, r}(\alpha, \tau)$. Since $2\partial_\tau B_{j, 0} = 0$ and $2\partial_\tau B_{j, r} + \mathcal{L}_j B_{j, r-1} = 0$ for $r \ge 1$, expanding $(-\Delta - k^2)(e^{ik\phi_j} A) = -e^{ik\phi_j}[ik(2\nabla\phi_j \cdot \nabla A + (\Delta\phi_j)A) + \Delta A]$ telescopes to
$$
(-\Delta - k^2)(U_j \circ X_j^{-1}) \circ X_j = -k^{-1/2} (ik)^{-M} e^{i k \phi_j} J_j^{-1/2} \mathcal{L}_j B_{j, M}. \tag{36}
$$
Also, writing $K_0 := \operatorname{supp}(\chi(\cdot - y_{1, 0})) \subset I_0$ and $K_j := g_j^{-1}(K_{j-1}) \subset I_j$ (compact), each $B_{j, r}(\alpha, \tau)$ vanishes whenever $\alpha \notin K_j$.

We next establish derivative bounds on $I_j \times [0, \tau_{\max, j}]$. First, for all $0 \le j \le d$ and $a, b \ge 0$, there is an absolute constant $c_{a, b}$ such that $|\partial_\alpha^a \partial_\tau^b (J_j^{-1})| \le c_{a, b} \delta_0^{-(a+b+1)}$ on $I_j \times [0, \infty)$. For $j = 0$, $J_0 = \cos\theta_q \ge \delta_0$ is constant. For $j \ge 1$, write $J_j = \beta_j'(\alpha) G_j(\alpha, \tau)$ with $G_j(\alpha, \tau) := \tau + \cos\theta_j(\alpha)/\beta_j'(\alpha) \ge \delta_0 / 10$; every derivative $\partial_\alpha^a \partial_\tau^b G_j$ with $a + b \ge 1$ is independent of $\tau$ and bounded by an absolute constant by Lemma 4.2(2). By induction on $a + b$ (using $\partial(G_j^{-1}) = -G_j^{-2} \partial G_j$ and $\delta_0 \le 1/2$), $|\partial_\alpha^a \partial_\tau^b (G_j^{-1})| \le c_{a, b}' \delta_0^{-(a+b+1)}$, and multiplying by $(\beta_j')^{-1}$ yields the claim for $J_j^{-1}$. Consequently, $|\partial_\alpha^a \partial_\tau^b q_j| \le c_{a, b}'' \delta_0^{-(a+b+2)}$ and $|\partial_\alpha^a \partial_\tau^b (J_j^{-2})| \le c_{a, b}'' \delta_0^{-(a+b+2)}$.

For any smooth $B$ on $I_j \times [0, \tau_{\max, j}]$ and $p \ge 0$, set $\|B\|_{j, p} := \max_{a+b=p} \bigl\| \sup_{\tau \in [0, \tau_{\max, j}]} |\partial_\alpha^a \partial_\tau^b B(\cdot, \tau)| \bigr\|_{L^2(I_j)}$. Whenever $\|B\|_{j, m} \le A \mu_1^m$ for $0 \le m \le p + 1$, applying the Leibniz rule to $Q_j B = J_j^{-1}\partial_\alpha B - (J_j^{-1}\sin\theta_j)\partial_\tau B + q_j B$ and using $\delta_0^{-1} \le \mu_1$ gives $\|Q_j B\|_{j, p} \le c_p^{(1)} A \delta_0^{-1} \mu_1^{p+1}$ (with $c_p^{(1)}$ absolute). Applying this twice, together with $\|\partial_\tau^2 B\|_{j, p} \le \|B\|_{j, p+2}$ and the bound on $J_j^{-2}$, shows that whenever $\|B\|_{j, m} \le A \mu_1^m$ for $0 \le m \le p + 2$, we have $\|\mathcal{L}_j B\|_{j, p} \le c_p^{(2)} A \delta_0^{-2} \mu_1^{p+2}$.

Next, observe that if a smooth function $f > 0$ on an interval satisfies $f \ge c \in (0, 1]$ and $|f^{(m)}| \le M_m$ for $m \ge 1$, then $|(f^{-1})^{(q)}| \le C_q c^{-(q+1)}$ and hence $|(\ln f)^{(m)}| = |(f' f^{-1})^{(m-1)}| \le C_m' c^{-m}$ for $m \ge 1$; and if $w > 0$ satisfies $|(\ln w)^{(m)}| \le B_m \delta_0^{-m}$ for $m \ge 1$, then induction on $q$ via $w^{(q+1)} = \sum_{i=0}^q \binom{q}{i} w^{(i)} (\ln w)^{(q+1-i)}$ yields $|w^{(q)}/w| \le C_q'' \delta_0^{-q}$ for all $q \ge 0$. Applying this to $w_1 = (\cos\theta_1 / \cos\theta_q)^{1/2}$ (where $(\ln w_1)' = \frac{1}{2}(\ln\cos\theta_1)'$), to $w_j = (\cos\theta_j / (\beta_{j-1}'(g_j) H_j))^{1/2}$ for $j \ge 2$ (using $\cos\theta_j \ge \delta_0$, $\beta_{j-1}' \ge 20/3$, $H_j \ge 0.4$), and to $w_e := |g_e'|^{1/2}$ ($w_e \equiv 1$ for $d = 0$, and $w_e = (\sigma_e \cos\beta_d(g_e)/(\beta_d'(g_e) H_e))^{1/2}$ for $d \ge 1$ with $H_e \ge 0.2$), we obtain absolute constants $c_q^{(3)}$ such that $|w_j^{(q)}/w_j| \le c_q^{(3)} \delta_0^{-q}$ ($1 \le j \le d$) and $|w_e^{(q)}/w_e| \le c_q^{(3)} \delta_0^{-q}$ for all $q \ge 0$.

We also recall the bivariate chain rule: for any smooth $F(\alpha, \tau)$ and $g, \tau$ and any $m \ge 1$, $\partial_\alpha^m [F(g, \tau)]$ is a finite linear combination (with coefficients depending only on $m$) of $(\partial_\alpha^a \partial_\tau^b F)(g, \tau) \prod_{i=1}^a g^{(u_i)} \prod_{l=1}^b \tau^{(v_l)}$ with $1 \le a + b \le m$, $u_i, v_l \ge 1$, and $\sum u_i + \sum v_l = m$; moreover, the unique term with $(a, b) = (m, 0)$ is $(\partial_\alpha^m F)(g, \tau) (g')^m$. (This follows immediately by induction on $m$.)

At $j = 0$, since $\mathcal{L}_0 = \partial_\tau^2 + (\cos\theta_q)^{-2}(\partial_\alpha - \sin\theta_q \partial_\tau)^2$ has constant coefficients, induction on $r$ gives $\|B_{0, r}\|_{0, p} \le C_{r, p}^{(0)} S_0^r \mu_0^p$ for all $r, p \ge 0$: for $r = 0$, $\|B_{0, 0}\|_{0, p} \le C_p^\chi \mu_0^p$; for $r \ge 1$, $\|\mathcal{L}_0 B_{0, r-1}\|_{0, p} \le 5 \delta_0^{-2} \|B_{0, r-1}\|_{0, p+2} \le 5 C_{r-1, p+2}^{(0)} \delta_0^{-2} \mu_0^2 S_0^{r-1} \mu_0^p$, and since $\tau_{\max, 0} \le 1 + L$, $\mu_0 \le \mu_1$, and $\mu_0 \ge 1$, both the $b = 0$ integral and the $b \ge 1$ derivatives $\partial_\alpha^a \partial_\tau^b B_{0, r} = -\frac{1}{2}\partial_\alpha^a \partial_\tau^{b-1} \mathcal{L}_0 B_{0, r-1}$ are bounded by $C_{r, p}^{(0)} S_0^r \mu_0^p$. If $d \ge 1$, then at $j = 1$, applying Leibniz and the bivariate chain rule to $B_{1, r}(\alpha, 0) = -w_1 B_{0, r}(g_1, \tau_1)$, together with $|w_1^{(q)}/w_1| \le c_q^{(3)} \delta_0^{-q}$, $|g_1^{(u)}|, |\tau_1^{(v)}| \le C \delta_0^{-1}$, and the exact change of variables $\|w_1 (h \circ g_1)\|_{L^2(I_1)} = \|h\|_{L^2(I_0)}$, gives
$$
\|\partial_\alpha^p B_{1, r}(\cdot, 0)\|_{L^2(I_1)} \le C_{r, p}^{(1)} S_0^r \sum_{q=0}^{p} \delta_0^{-q} \delta_0^{-(p-q)} \mu_0^{p-q} \le (p + 1) C_{r, p}^{(1)} S_0^r \mu_1^p.
$$

We now prove that for all $0 \le r \le M$ and all $p \ge 0$, there exists $C_{r, p}$ (depending only on $r, p$, and $\varrho$, independent of $j, d, \delta_0, L, W, k$) such that for all $0 \le j \le d$,
$$
\|B_{j, r}\|_{j, p} \le C_{r, p} (j + 1)^r S_0^r \mu_1^p. \tag{37}
$$
Proceed by outer induction on $r$ and inner induction on $p$. Fix $r$ and $p$, assuming (37) holds for $(r - 1, m)$ for all $m \ge 0$ (if $r \ge 1$) and for $(r, m)$ for all $0 \le m < p$. Put $E_{0, m} := 0$; for $r \ge 1$, by the $\mathcal{L}_j$ estimate above, there is $E_{r, m}$ (depending only on $r, m, \varrho$) such that $\|\mathcal{L}_j B_{j, r-1}\|_{j, m} \le E_{r, m} (j + 1)^{r-1} S_0^{r-1} \delta_0^{-2} \mu_1^{m+2}$ for all $0 \le j \le d$. For any $a, b$ with $a + b = p$ and $b \ge 1$, we have $\partial_\alpha^a \partial_\tau^b B_{j, 0} = 0$, and for $r \ge 1$, $\partial_\alpha^a \partial_\tau^b B_{j, r} = -\frac{1}{2} \partial_\alpha^a \partial_\tau^{b-1} \mathcal{L}_j B_{j, r-1}$, so
$$
\Bigl\| \sup_{\tau \in [0, \tau_{\max, j}]} |\partial_\alpha^a \partial_\tau^b B_{j, r}(\cdot, \tau)| \Bigr\|_{L^2(I_j)} \le \frac{1}{2} E_{r, p-1} (j + 1)^{r-1} S_0^{r-1} \delta_0^{-2} \mu_1^{p+1} \le E_{r, p-1} (j + 1)^r S_0^r \mu_1^p,
$$
since $\delta_0^{-2} \mu_1 \le S_0$. For $b = 0$, put $M_{j, r, p} := \|\sup_{\tau \in [0, \tau_{\max, j}]} |\partial_\alpha^p B_{j, r}(\cdot, \tau)|\|_{L^2(I_j)}$. Using $\tau_{\max, j} \le 1 + L$, for every $1 \le j \le d$ we have
$$
M_{j, r, p} \le \|\partial_\alpha^p B_{j, r}(\cdot, 0)\|_{L^2(I_j)} + E_{r, p} (j + 1)^{r-1} S_0^r \mu_1^p
$$
(where the second term is $0$ for $r = 0$). In particular, $M_{1, r, p} \le A_{r, p} S_0^r \mu_1^p$ for a constant $A_{r, p} \ge C_{r, p}^{(0)}$ depending only on $r, p, \varrho$. For $j \ge 2$, using $\|w_j (h \circ g_j)\|_{L^2(I_j)} = \|h\|_{L^2(I_{j-1})}$:
- If $p = 0$, then $\|B_{j, r}(\cdot, 0)\|_{L^2(I_j)} \le M_{j-1, r, 0}$, so summing from $i = 2$ to $j$ gives $M_{j, r, 0} \le A_{r, 0} S_0^r + E_{r, 0} S_0^r \sum_{i=2}^j (i + 1)^{r-1} \le (A_{r, 0} + E_{r, 0}) (j + 1)^r S_0^r$ (and $M_{j, 0, 0} \le A_{0, 0}$ for $r = 0$).
- If $p \ge 1$, expanding $\partial_\alpha^p [-w_j B_{j-1, r}(g_j, \tau_j)]$ via Leibniz and the bivariate chain rule, the unique term containing $\partial_\alpha^p B_{j-1, r}$ is $-w_j (g_j')^p (\partial_\alpha^p B_{j-1, r})(g_j, \tau_j)$, whose $L^2(I_j)$ norm is at most $(3/8)^p M_{j-1, r, p} \le \frac{1}{2} M_{j-1, r, p}$. Every remaining term carries $w_j (w_j^{(q)}/w_j)$ ($|w_j^{(q)}/w_j| \le c_q^{(3)} \delta_0^{-q} \le c_q^{(3)} \mu_1^q$), uniformly bounded derivatives of $g_j, \tau_j$ (Lemma 4.2(2)), and $(\partial_\alpha^a \partial_\tau^b B_{j-1, r})(g_j, \tau_j)$ with either $a + b \le p - 1$ (and $q + a + b \le p$, bounded by the inner induction hypothesis) or $q = 0$, $a + b = p$, $b \ge 1$ (already bounded above by $E_{r, p-1} j^r S_0^r \mu_1^p$). Thus $M_{j, r, p} \le \frac{1}{2} M_{j-1, r, p} + F_{r, p} (j + 1)^r S_0^r \mu_1^p$ for a constant $F_{r, p}$ independent of $j$. Setting $C_{r, p} := \max(A_{r, p}, E_{r, p-1}, 2 F_{r, p})$, induction on $j \ge 1$ yields $M_{j, r, p} \le C_{r, p} (j + 1)^r S_0^r \mu_1^p$ (since $\frac{1}{2} C_{r, p} j^r + F_{r, p}(j+1)^r \le C_{r, p}(j+1)^r$), proving (37).

Now fold the branches onto $\Omega_0$. For each $0 \le j \le d$, define $\rho_j(\alpha, \tau) := \varrho(1 + \tau/\epsilon_0)\, \varrho(1 - (\tau - \tau_{\mathrm{end}, j}(\alpha))/\epsilon_0)$ on $I_j \times (-\epsilon_0, \infty)$; then $\rho_j = 1$ on $[-\epsilon_0/4, \tau_{\mathrm{end}, j}(\alpha) + \epsilon_0/4]$ and $\rho_j = 0$ outside $(-3\epsilon_0/4, \tau_{\mathrm{end}, j}(\alpha) + 3\epsilon_0/4)$. Since $K_j \subset I_j$ is compact, defining $\widetilde U_j := (\rho_j U_j) \circ X_j^{-1}$ on $X_j(I_j \times (-\epsilon_0, \infty))$ and $0$ elsewhere yields $\widetilde U_j \in C_c^\infty(\mathbb{R}^2)$. Define the active tile sets $\mathcal{A}_j \subset \mathbb{Z}^2$ by $\mathcal{A}_0 := \{(p, q) : 0 \le p \le a_{\mathrm{exit}} - 1\}$ if $d = 0$, and if $d \ge 1$: $\mathcal{A}_0 := \{(p, q) : p \ge 0\}$, $\mathcal{A}_j := \mathbb{Z}^2$ for $1 \le j \le d - 1$, and $\mathcal{A}_d := \{(p, q) : p \le a_{\mathrm{exit}} - 1\}$ if $\sigma_e = +1$ (resp. $\{(p, q) : p \ge a_{\mathrm{exit}}\}$ if $\sigma_e = -1$). Set
$$
u(x, y) := \sum_{j=0}^{d} \sum_{(p, q) \in \mathcal{A}_j} (-1)^{p+q}\, \widetilde U_j\bigl(\iota_{p, q}(x, y)\bigr) \in C^\infty(\overline{\Omega_0}),
$$
a finite sum since each $\widetilde U_j$ is compactly supported. Observe that for $\alpha \in I_j$: if $j \ge 1$ and $\tau \in (-\epsilon_0, 0)$, then $|X_j(\alpha, \tau) - c^{(j)}|^2 - R^2 = \tau(2R\cos\theta_j + \tau) < 0$ (as $2R\delta_0 = 0.6\delta_0 > \epsilon_0$), so $X_j(\alpha, \tau) \in B_R(c^{(j)})$; if $j < d$ and $s := \tau - \tau_{\mathrm{end}, j}(\alpha) \in (0, \epsilon_0)$, then $|X_j(\alpha, \tau) - c^{(j+1)}|^2 - R^2 = s(s - 2R\cos\theta_{j+1}) < 0$, so $X_j(\alpha, \tau) \in B_R(c^{(j+1)})$; if $j = 0$ and $\tau < 0$, then $X_0(\alpha, \tau)_x < 0$; and if $j = d$ and $\tau > \tau_{\mathrm{end}, d}(\alpha)$, then $\sigma_e(X_d(\alpha, \tau)_x - a_{\mathrm{exit}}) > 0$. Therefore, for every $(p, q) \in \mathcal{A}_j$, every point of $\overline{Q_{p, q}} \cap \operatorname{supp}\widetilde U_j$ lies in $X_j(\{(\alpha, \tau) : \alpha \in K_j,\, 0 \le \tau \le \tau_{\mathrm{end}, j}(\alpha)\})$, and $\rho_j \equiv 1$ in a neighborhood of it, so $\widetilde U_j$ and all its derivatives coincide with $U_j \circ X_j^{-1}$ there.

Check the boundary conditions of $u$:
- On $C_0$: for each $(p, q) \in \mathcal{A}_j$, by Definition 4.1(2), $\widetilde U_j$ vanishes on $\partial B_R(c_{p, q})$ except when $c_{p, q} = c^{(j)}$ ($j \ge 1$, $\tau = 0$) or $c_{p, q} = c^{(j+1)}$ ($j < d$, $\tau = \tau_{\mathrm{end}, j}$). For each $1 \le j \le d$, the tile $(p_j, q_j)$ of $c^{(j)}$ lies in $\mathcal{A}_{j-1} \cap \mathcal{A}_j$, and at $x_j(\alpha) \in \partial B_R(c^{(j)})$ we have $J_j(\alpha, 0) = \cos\theta_j(\alpha) = w_j(\alpha)^2 J_{j-1}(g_j(\alpha), \tau_j(\alpha))$ by (31), so $J_j(\alpha, 0)^{-1/2} B_{j, r}(\alpha, 0) = -J_{j-1}(g_j(\alpha), \tau_j(\alpha))^{-1/2} B_{j-1, r}(g_j(\alpha), \tau_j(\alpha))$ and $\phi_j(\alpha, 0) = \phi_{j-1}(g_j(\alpha), \tau_j(\alpha))$. Hence $\widetilde U_{j-1} + \widetilde U_j = 0$ on $\partial B_R(c^{(j)})$ (and since $c^{(j)} \neq c^{(j+1)}$, the pairs $(j - 1, j)$ for indices $j$ visiting a given disk $c_{p, q}$ are pairwise disjoint), so $u|_{C_0} = 0$.
- On $y = 0$ and $y = 1$: each $\mathcal{A}_j$ contains all $q \in \mathbb{Z}$ for each allowed $p$, so by Lemma 3.2(1) the terms $(p, 2m-1)$ and $(p, 2m)$ cancel at $y = 0$, and $(p, 2m)$ and $(p, 2m+1)$ cancel at $y = 1$.
- On $x = 0$ and $x = 1$: for each $j$ and each $a \in \mathbb{Z}$ with both $a - 1$ and $a$ allowed in $\mathcal{A}_j$, the terms $(a - 1, q)$ and $(a, q)$ cancel at $X = a$ (giving $u = 0$); moreover, by Definition 4.1(2) and compactness of $K_j$, $\widetilde U_j$ vanishes identically in a neighborhood of $\{a\} \times r_q(\overline{J_l})$ ($l = 1$ for $a$ even, $l = 2$ for $a$ odd), so its contribution to $\partial_\xi u$ on $\Sigma_{l, 0}$ also vanishes. The only unpaired boundary terms are $(j = 0, p = 0)$ at $X = 0$ (where only $\tau = 0$ and $q = 0$ contribute, since $\cos\theta_q > 0$ and $K_0 \subset I_0 \subset J_1 \subset (0, 1)$) and $(j = d, p = p_e)$ at $X = a_{\mathrm{exit}}$ (with $p_e$ as in Lemma 3.2(2), where only $\tau = \tau_{\mathrm{end}, d}$ and $q = q_e$ contribute, since $\sigma_e \cos\beta_d \ge \delta_0 > 0$ and $K_e := g_e^{-1}(K_d) \subset I_e \subset r_{q_e}(J_{l_{\mathrm{out}}})$). In particular, $u = 0$ on $\partial\Omega_0 \setminus (\Sigma_{1, 0} \cup \Sigma_{2, 0})$.

To prove (33), put $\mathcal{T}_j := X_j(\{(\alpha, \tau) : \alpha \in I_j,\, 0 < \tau < \tau_{\mathrm{end}, j}(\alpha)\})$ and $f_j := (-\Delta - k^2) \widetilde U_j$. Every point $(X, Y) \in \mathcal{T}_j$ has distance at most $\sum_{i=0}^d \tau_{\max, i} \le L + 1$ from $(0, y)$ for some $y \in J_1 \subset (0.2, 0.6)$, so $|X| < L + 2$ and $|Y| < L + 2$. Hence any tile $Q_{p, q}$ meeting $\mathcal{T}_j$ satisfies $-(L + 3) < p, q < L + 2$, leaving at most $(2L + 6)^2$ such tiles. Since the tiles $Q_{p, q}$ are pairwise disjoint and each $\iota_{p, q}$ is an isometry, Cauchy–Schwarz, (36), and $|\det DX_j| = J_j$ give
$$
\Bigl\| \sum_{(p, q) \in \mathcal{A}_j} (-1)^{p+q} f_j \circ \iota_{p, q} \Bigr\|_{L^2(\Omega_0)} \le (2L + 6) \|f_j\|_{L^2(\mathcal{T}_j)} \le (2L + 6)\, k^{-1/2 - M} \tau_{\max, j}^{1/2}\, \|\mathcal{L}_j B_{j, M}\|_{j, 0}.
$$
By (37) and the $\mathcal{L}_j$ estimate, setting $\widetilde E_M := c_0^{(2)} \max_{0 \le m \le 2} C_{M, m}$, we have $\|\mathcal{L}_j B_{j, M}\|_{j, 0} \le \widetilde E_M (j + 1)^M S_0^M \delta_0^{-2} \mu_1^2 \le \widetilde E_M k^M \rho_{\mathrm{WKB}}^M \delta_0^{-2} \mu_1^2$ (as $j + 1 \le d + 1 \le 1 + L$). Summing over $j = 0, \dots, d$ and using $(2L + 6)(d + 1)(1 + L)^{1/2} \le 6(1 + L)^3$ yields (33).

For (34), note that $\partial_X = v_{j, x} \partial_\tau - v_{j, y} D_j$, so for $A = J_j^{-1/2} B$, $J_j^{1/2} \partial_X A = v_{j, x}(\partial_\tau - \frac{\beta_j'}{2 J_j}) B - v_{j, y} Q_j B =: \mathcal{P}_j B$. Since $\rho_{\mathrm{WKB}} \le 1$, we have $k^{-r}(j + 1)^r S_0^r \le \rho_{\mathrm{WKB}}^r \le 1$ for all $0 \le r \le M$, so setting $\widetilde B_j := \sum_{r=0}^M (ik)^{-r} B_{j, r}$ gives $\|\widetilde B_j\|_{j, p} \le C_{M, p}' \mu_1^p$ and $\|\mathcal{P}_j \widetilde B_j\|_{j, p} \le C_{M, p}'' \delta_0^{-1} \mu_1^{p+1}$ (by the $Q_j$ and $J_j^{-1}$ bounds). At entry, $\widetilde B_0(y_{1, 0} + \eta, 0) = \chi(\eta)$, $\partial_\xi = -\partial_X$, and $\mathcal{B}_{\mathrm{in}}(\eta) := -(\cos\theta_q)^{-1/2} (\mathcal{P}_0 \widetilde B_0)(y_{1, 0} + \eta, 0)$, giving (34) for $\mathcal{A}_{\mathrm{in}}, \mathcal{B}_{\mathrm{in}}$. At exit, put $Y(\eta) := r_{q_e}(y_{l_{\mathrm{out}}, 0} + \eta)$ (so $Y' = (-1)^{q_e}$), $\tilde I_e := \{\eta \in (0, W) : Y(\eta) \in I_e\}$, and $\Phi_e(\eta) := \phi_d(g_e(Y(\eta)), \tau_e(Y(\eta)))$. By (32), $\Phi_e'(\eta) = (-1)^{q_e} \sin\beta_d(g_e(Y(\eta)))$, so $\nu_e(\eta) = \sigma_e \cos\beta_d(g_e(Y(\eta))) = \sqrt{1 - (\Phi_e'(\eta))^2} \ge \delta_0$, and $|\Phi_e^{(p)}|, |\nu_e^{(p)}| \le K_p'$ for all $p \ge 1$ by Lemma 4.2(2). Since $J_d(g_e(Y), \tau_e(Y))^{-1/2} = \nu_e(\eta)^{-1/2} w_e(Y)$ by (32), Lemma 3.2(2) gives the stated formulas for $w^{\mathrm{out}}$ and $(w^{\mathrm{out}})'$ with
$$
\mathcal{A}_e(\eta) := (-1)^{p_e + q_e} w_e(Y(\eta))\, \widetilde B_d\bigl(g_e(Y(\eta)), \tau_e(Y(\eta))\bigr), \qquad \mathcal{B}_e(\eta) := (-1)^{p_e + q_e} \sigma_e \nu_e(\eta)^{-1/2} w_e(Y(\eta))\, (\mathcal{P}_d \widetilde B_d)\bigl(g_e(Y(\eta)), \tau_e(Y(\eta))\bigr).
$$
Since $|(\nu_e^{-1/2})^{(q)}| \le C_q \delta_0^{-1/2 - q} \le C_q \delta_0^{-1/2} \mu_1^q$, $|w_e^{(q)}/w_e| \le c_q^{(3)} \mu_1^q$, $|g_e^{(m)}|, |\tau_e^{(m)}| \le K_m$, and $\|w_e(Y(\cdot)) (h \circ g_e \circ Y)\|_{L^2(\tilde I_e)} = \|h\|_{L^2(I_d)}$, Leibniz and the bivariate chain rule yield (34). $\square$

### 4.3. Modal projection and single-packet scattering bound

For $k \in (\zeta_N, \zeta_{N+1})$ and $\delta_0 \in (0, 1/2]$, set
$$
\mathcal{N}_0 := \bigl\{ n \in \{1, \dots, N\} : \zeta_n \le k\sqrt{1 - \delta_0^2/4} \bigr\}, \qquad \mathcal{T}_k := \mathbb{N} \setminus \mathcal{N}_0.
$$

**Lemma 4.4 (Oscillatory modal projection).** *Let $W \in (0, 0.4)$, $N \in \mathbb{N}$, $k \in (\zeta_N, \zeta_{N+1})$, $\delta_0 \in (0, 1/2]$, and $\mu_1 \ge \delta_0^{-2}$ with $k^{-1}\delta_0^{-1}\mu_1 \le 1$. Let $\tilde I \subset (0, W)$ be open, $\Phi \in C^\infty(\tilde I; \mathbb{R})$ with $\nu := \sqrt{1 - (\Phi')^2} \ge \delta_0$ and $|\Phi^{(p)}|, |\nu^{(p)}| \le K_p'$ for $p \ge 1$, and let $\mathcal{A}, \mathcal{B} \in C_c^\infty(\tilde I)$ satisfy $\|\mathcal{A}^{(p)}\|_{L^2} \le A_p \mu_1^p$ and $\|\mathcal{B}^{(p)}\|_{L^2} \le A_p \delta_0^{-3/2} \mu_1^{p+1}$ for $p \ge 0$. For $\varsigma \in \{-1, +1\}$, put $w := k^{-1/2}\nu^{-1/2}\mathcal{A} e^{ik\Phi}$, $w' := (\varsigma i k^{1/2}\nu^{1/2}\mathcal{A} + k^{-1/2}\mathcal{B}) e^{ik\Phi}$, and $g := \mathcal{A} e^{ik\Phi}$, with sine coefficients $w_n, w_n', g_n$ in $\{\varphi_n\}_{n \ge 1}$. For $n \in \mathcal{N}_0$, set $a_n := \frac{1}{2}(k_n^{1/2} w_n + i k_n^{-1/2} w_n')$ and $b_n := \frac{1}{2}(k_n^{1/2} w_n - i k_n^{-1/2} w_n')$. Then for every integer $P \ge 3$, there exist constants $C$ (depending only on $K_1', K_2', A_0, A_1$) and $C_P$ (depending only on $P$ and $\{K_p', A_p\}_{p \le P+1}$) such that:*
1. *If $\varsigma = -1$, then $\bigl(\sum_{n \in \mathcal{N}_0} |a_n - g_n|^2\bigr)^{1/2} \le C \sqrt{W} k^{-1/2} \delta_0^{-2} \mu_1$ and $\bigl(\sum_{n \in \mathcal{N}_0} |b_n|^2\bigr)^{1/2} \le C \sqrt{W} k^{-1/2} \delta_0^{-2} \mu_1$. If $\varsigma = +1$, the same bound holds for $\bigl(\sum_{n \in \mathcal{N}_0} |a_n|^2\bigr)^{1/2}$ and $\bigl(\sum_{n \in \mathcal{N}_0} |b_n - g_n|^2\bigr)^{1/2}$.*
2. *On the tail $\mathcal{T}_k$,*
$$
\left( \sum_{n \in \mathcal{T}_k} \bigl( |g_n|^2 + \zeta_n^2 |w_n|^2 + |w_n'|^2 \bigr) \right)^{1/2} \le C_P\, k \delta_0^{-1/2} \left( \frac{\mu_1}{\delta_0^2 k} \right)^P. \tag{38}
$$

*Proof.* Write $\varphi_n(\eta) = (i\sqrt{2W})^{-1}(e^{i\zeta_n \eta} - e^{-i\zeta_n \eta})$ and $\Psi_{n, s}(\eta) := k\Phi(\eta) + s\zeta_n \eta$ for $s \in \{-1, +1\}$, so $\Psi_{n, s}' = k\Phi' + s\zeta_n$.

(1) Suppose $\varsigma = -1$ (the case $\varsigma = +1$ is identical upon swapping $a_n$ and $b_n$ and replacing $\mathcal{B}$ by $-\mathcal{B}$). For $n \in \mathcal{N}_0$, set $r_n := k_n / k \in [\delta_0/2, 1]$ and $\xi_n := \zeta_n / k \in (0, 1)$. Then
$$
a_n - g_n = \frac{1}{2} \int_0^W \frac{(r_n^{1/2} - \nu^{1/2})^2}{r_n^{1/2} \nu^{1/2}} \mathcal{A} e^{ik\Phi} \varphi_n\, d\eta + \frac{i}{2}(k k_n)^{-1/2} \langle \mathcal{B} e^{ik\Phi}, \varphi_n \rangle,
$$
and $b_n$ is given by replacing $(r_n^{1/2} - \nu^{1/2})^2$ with $r_n - \nu$ and $+i$ with $-i$. Since $(k k_n)^{-1/2} \le \sqrt{2} k^{-1} \delta_0^{-1/2}$ and $k W > \pi > 1$ (so $k^{-1} < \sqrt{W} k^{-1/2}$), Parseval's identity bounds the $\ell^2(\mathcal{N}_0)$ norm of the $\mathcal{B}$ term by $k^{-1}\delta_0^{-1/2} \|\mathcal{B}\|_{L^2} \le A_0 k^{-1}\delta_0^{-2}\mu_1 \le A_0 \sqrt{W} k^{-1/2}\delta_0^{-2}\mu_1$.

For the main integrals, note that $r_n^2 - \nu^2 = (1 - \xi_n^2) - (1 - (\Phi')^2) = (\Phi' - s\xi_n)(\Phi' + s\xi_n) = k^{-1}(\Phi' - s\xi_n) \Psi_{n, s}'$. Thus $\frac{r_n - \nu}{r_n^{1/2}\nu^{1/2}} = F_{n, s}^{(1)} \Psi_{n, s}'$ and $\frac{(r_n^{1/2} - \nu^{1/2})^2}{r_n^{1/2}\nu^{1/2}} = F_{n, s}^{(2)} \Psi_{n, s}'$, where
$$
F_{n, s}^{(1)} := \frac{\Phi' - s\xi_n}{k\, r_n^{1/2} \nu^{1/2} (r_n + \nu)}, \qquad F_{n, s}^{(2)} := F_{n, s}^{(1)}\, \frac{r_n^{1/2} - \nu^{1/2}}{r_n^{1/2} + \nu^{1/2}}.
$$
Since $|\Phi' - s\xi_n| \le 2$, $r_n \ge \delta_0/2$, $\nu \ge \delta_0$, $r_n + \nu \ge \frac{3}{2}\delta_0$, and $\bigl|\frac{r_n^{1/2} - \nu^{1/2}}{r_n^{1/2} + \nu^{1/2}}\bigr| \le 1$ with derivative $-r_n^{1/2} \nu^{-1/2} \nu' / (r_n^{1/2} + \nu^{1/2})^2$ of modulus at most $|\nu'|/\nu \le K_1' \delta_0^{-1}$, we have $|F_{n, s}^{(i)}| \le C' k^{-1}\delta_0^{-2}$ and $|(F_{n, s}^{(i)})'| \le C' k^{-1}\delta_0^{-3} \le C' k^{-1}\delta_0^{-2}\mu_1$ for $i = 1, 2$. Integrating by parts once (using $\Psi_{n, s}' e^{i\Psi_{n, s}} = -i \partial_\eta(e^{i\Psi_{n, s}})$ and $\mathcal{A} \in C_c^\infty(\tilde I)$) and applying Cauchy–Schwarz on $(0, W)$ gives
$$
\frac{1}{\sqrt{2W}} \left| \int_0^W F_{n, s}^{(i)} \mathcal{A}\, \Psi_{n, s}' e^{i\Psi_{n, s}}\, d\eta \right| = \frac{1}{\sqrt{2W}} \left| \int_0^W (F_{n, s}^{(i)} \mathcal{A})' e^{i\Psi_{n, s}}\, d\eta \right| \le \frac{1}{\sqrt{2}} \|(F_{n, s}^{(i)} \mathcal{A})'\|_{L^2(0, W)} \le C'' k^{-1}\delta_0^{-2}\mu_1.
$$
Squaring and summing over $n \in \mathcal{N}_0$, using $|\mathcal{N}_0| \le N < kW/\pi$, gives the bound $C \sqrt{W} k^{-1/2}\delta_0^{-2}\mu_1$.

(2) For $n \in \mathcal{T}_k$, $\zeta_n > k\sqrt{1 - \delta_0^2/4} \ge k\sqrt{15}/4 > k/2$, while $|\Phi'| = \sqrt{1 - \nu^2} \le \sqrt{1 - \delta_0^2}$. Hence $|\Psi_{n, s}'| \ge \zeta_n - k\sqrt{1 - \delta_0^2}$. If $\zeta_n < 2k$, then
$$
|\Psi_{n, s}'| > k\bigl(\sqrt{1 - \delta_0^2/4} - \sqrt{1 - \delta_0^2}\bigr) = \frac{\frac{3}{4} k \delta_0^2}{\sqrt{1 - \delta_0^2/4} + \sqrt{1 - \delta_0^2}} > \frac{3}{8} k \delta_0^2 > \frac{3}{16} \delta_0^2 \zeta_n;
$$
if $\zeta_n \ge 2k$, then $|\Psi_{n, s}'| \ge \zeta_n - k \ge \frac{1}{2}\zeta_n > \frac{3}{16}\delta_0^2 \zeta_n$. For $m \ge 2$, $|\Psi_{n, s}^{(m)}| = k|\Phi^{(m)}| \le 2 K_m' \zeta_n$. Setting $h := (\Psi_{n, s}')^{-1}$, induction on $q \ge 0$ via $h' = -h^2 \Psi_{n, s}''$ and $h^{(q)} = -\sum_{a=0}^{q-1} \sum_{b=0}^{q-1-a} \binom{q-1}{a}\binom{q-1-a}{b} h^{(a)} h^{(b)} \Psi_{n, s}^{(q+1-a-b)}$ yields $|h^{(q)}| \le c_q (\delta_0^2 \zeta_n)^{-1} \delta_0^{-2q} \le c_q (\delta_0^2 \zeta_n)^{-1} \mu_1^q$ (since $\mu_1 \ge \delta_0^{-2}$). Defining $\mathcal{D} f := i \partial_\eta(h f)$, if $f \in C_c^\infty(\tilde I)$ satisfies $\|f^{(q)}\|_{L^2} \le B_0 \mu_1^q$ for $0 \le q \le P$, then by Leibniz and induction $\|(\mathcal{D}^r f)^{(q)}\|_{L^2} \le c_{r, q} B_0 (\delta_0^2 \zeta_n)^{-r} \mu_1^{r+q}$ for $r + q \le P$. Integrating by parts $P$ times and applying Cauchy–Schwarz gives $|\langle f e^{ik\Phi}, \varphi_n \rangle| \le \sqrt{2} c_{P, 0} B_0 (\mu_1 / (\delta_0^2 \zeta_n))^P$.

Since $|(\nu^{1/2})^{(q)}| \le C_q \delta_0^{-q}$ and $|(\nu^{-1/2})^{(q)}| \le C_q \delta_0^{-1/2 - q}$ (as $\delta_0 \le \nu \le 1$, by the logarithmic-derivative observation in Lemma 4.3) and $k^{-1/2}\delta_0^{-3/2}\mu_1 = k^{1/2}\delta_0^{-1/2}(k^{-1}\delta_0^{-1}\mu_1) \le k^{1/2}\delta_0^{-1/2}$, applying this to $g$, $w$, and $w'$ gives
$$
|g_n| \le C_P' \left(\frac{\mu_1}{\delta_0^2 \zeta_n}\right)^P, \qquad |w_n| \le C_P' k^{-1/2}\delta_0^{-1/2} \left(\frac{\mu_1}{\delta_0^2 \zeta_n}\right)^P, \qquad |w_n'| \le C_P' k^{1/2}\delta_0^{-1/2} \left(\frac{\mu_1}{\delta_0^2 \zeta_n}\right)^P.
$$
Let $n_0 := \min \mathcal{T}_k$, so $\zeta_{n_0} > k/2$. Since $P \ge 3$, $W < 0.4$, and $k > \zeta_1 > 7$,
$$
\sum_{n \in \mathcal{T}_k} \zeta_n^{2 - 2P} \le \zeta_{n_0}^{2 - 2P} + \frac{W}{\pi} \int_{\zeta_{n_0}}^\infty t^{2 - 2P}\, dt = \zeta_{n_0}^{2 - 2P} + \frac{W}{\pi(2P - 3)} \zeta_{n_0}^{3 - 2P} \le 2^{2P - 2} k^{3 - 2P},
$$
and $\sum_{n \in \mathcal{T}_k} \zeta_n^{-2P} \le 4 k^{-2} \sum_{n \in \mathcal{T}_k} \zeta_n^{2 - 2P} \le 2^{2P} k^{1 - 2P}$. Combining these sums (and noting $k^{1/2} \le k \delta_0^{-1/2}$) gives (38). $\square$

For $g \in L^2(0, W)$, let $P_N g := (\langle g, \varphi_1 \rangle, \dots, \langle g, \varphi_N \rangle)^T \in \mathbb{C}^N$.

**Proposition 4.5 (Single-packet scattering estimate).** *Under the hypotheses of Lemma 4.3, with $N \in \mathbb{N}$ and $k \in (\zeta_N, \zeta_{N+1})$, put $g_{\mathrm{in}}(\eta) := \chi(\eta) e^{i k \eta \sin\theta_q}$ and $v := P_N g_{\mathrm{in}} \in \mathbb{C}^N$. Then for every integer $P \ge 3$, there exists a constant $C_{M, P} > 0$ (depending only on $M, P$, and $\varrho$) such that, setting*
$$
\mathcal{E}_{M, P} := C_{M, P} \left[ \sqrt{W}\, k^{-1/2} \delta_0^{-2} \mu_1 + k^{-1/2}(1 + L)^3 \delta_0^{-2} \mu_1^2 \rho_{\mathrm{WKB}}^M\, \Psi(k) + k \delta_0^{-1/2} \left(\frac{\mu_1}{\delta_0^2 k}\right)^P \bigl(1 + k^{1/2} \Psi(k)\bigr) \right], \tag{39}
$$
*we have $\|v\|_{\ell^2}^2 \ge \|\chi\|_{L^2(0, W)}^2 - \mathcal{E}_{M, P}^2$, and $\|r(k) v\|_{\ell^2} \le \mathcal{E}_{M, P}$ if $l_{\mathrm{out}} = 2$, while $\|t(k) v\|_{\ell^2} \le \mathcal{E}_{M, P}$ if $l_{\mathrm{out}} = 1$.*

*Proof.* Note that $\rho_{\mathrm{WKB}} \le 1$ implies $k^{-1}\delta_0^{-1}\mu_1 \le 1$ (since $1 + L \ge 2$, $\delta_0 \le 1/2$, $\mu_1 \ge 4$), and $k > \zeta_1 > 7$. Let $u$ be the quasimode of Lemma 4.3, and apply Lemma 2.3(1) at $E = k^2$ with $\mathcal{N}_0$ as above and $c = e_{jm}$ (the $(j, m)$ standard basis vector of $\mathbb{C}^{2N}$). By (19),
$$
2i \bigl(S(k) a - b\bigr)_{jm} = \int_{\Omega_0} \bigl((-\Delta - k^2) u\bigr)\, \psi_{jm}(\cdot; k^2)\, dx - \bigl(R_{jm}^{(1)} + R_{jm}^{(2)} + R_{jm}^{(3)}\bigr),
$$
where, using (17) ($f_{jm, ln}'(0) = i k_n^{1/2}(-\delta_{lj}\delta_{nm} + S_{ln, jm}(k))$ for $n \le N$ and $f_{jm, ln}'(0) = -\kappa_n f_{jm, ln}(0)$ for $n > N$),
$$
R_{jm}^{(1)} := \sum_{l=1}^{2} \sum_{n \in \mathcal{T}_k,\, n \le N} i k_n^{1/2} u_{ln} \bigl(-\delta_{lj}\delta_{nm} + S_{ln, jm}(k)\bigr), \quad R_{jm}^{(2)} := -\sum_{l=1}^{2} \sum_{n > N} \kappa_n u_{ln} f_{jm, ln}(0), \quad R_{jm}^{(3)} := -\sum_{l=1}^{2} \sum_{n \in \mathcal{T}_k} u_{ln}' f_{jm, ln}(0).
$$
Let $E_{\mathrm{tail}} := \bigl(\sum_{l=1}^2 \sum_{n \in \mathcal{T}_k} (\zeta_n^2 |u_{ln}|^2 + |u_{ln}'|^2)\bigr)^{1/2}$. Since $S(k) \in U(2N)$ and $k_n < k < 2\zeta_n < 2\zeta_n^2$ for $n \in \mathcal{T}_k$ with $n \le N$, we have $\|R^{(1)}\|_{\ell^2} \le 2 \bigl(\sum_{l=1}^2 \sum_{n \in \mathcal{T}_k, n \le N} k_n |u_{ln}|^2\bigr)^{1/2} \le 2\sqrt{2}\, E_{\mathrm{tail}}$. Since $\kappa_n < \zeta_n$ for $n > N$, Cauchy–Schwarz and (14) (summed over $l = 1, 2$ and $(j, m)$) give $\|R^{(2)}\|_{\ell^2} \le \sqrt{6k}\, \Psi(k) E_{\mathrm{tail}}$ and $\|R^{(3)}\|_{\ell^2} \le \sqrt{6k}\, \Psi(k) E_{\mathrm{tail}}$. Similarly, the $\ell^2$ norm of the bulk integral is at most $\|(-\Delta - k^2) u\|_{L^2(\Omega_0)} \Psi(k)$. Thus
$$
\|S(k) a - b\|_{\ell^2} \le \frac{1}{2} \|(-\Delta - k^2) u\|_{L^2(\Omega_0)} \Psi(k) + \bigl(\sqrt{2} + \sqrt{6k}\, \Psi(k)\bigr) E_{\mathrm{tail}}.
$$

By Lemma 4.3(2), $a = a^{\mathrm{in}} + a^{\mathrm{out}}$ and $b = b^{\mathrm{in}} + b^{\mathrm{out}}$, where $a^{\mathrm{in}}, b^{\mathrm{in}}$ are supported in the lead-$1$ block and $a^{\mathrm{out}}, b^{\mathrm{out}}$ in the lead-$l_{\mathrm{out}}$ block. Put $\tilde v := (v, 0)^T \in \mathbb{C}^{2N}$ and let $\tilde v_0 \in \mathbb{C}^{2N}$ agree with $\tilde v$ on $\mathcal{N}_0$ and vanish outside $\mathcal{N}_0$. By unitarity of $S(k)$, $\|S(k)\tilde v - b\|_{\ell^2} \le \|S(k) a - b\|_{\ell^2} + \|a^{\mathrm{in}} - \tilde v_0\|_{\ell^2} + \|\tilde v - \tilde v_0\|_{\ell^2} + \|a^{\mathrm{out}}\|_{\ell^2}$. If $l_{\mathrm{out}} = 2$, the lead-$1$ block of $S(k)\tilde v$ is $r(k) v$ and the lead-$1$ block of $b$ is $b^{\mathrm{in}}$, so $\|r(k) v\|_{\ell^2} \le \|S(k)\tilde v - b\|_{\ell^2} + \|b^{\mathrm{in}}\|_{\ell^2}$. If $l_{\mathrm{out}} = 1$, the lead-$2$ block of $S(k)\tilde v$ is $t(k) v$ and the lead-$2$ block of $b$ is $0$, so $\|t(k) v\|_{\ell^2} \le \|S(k)\tilde v - b\|_{\ell^2}$. Also $\|\chi\|_{L^2}^2 - \|v\|_{\ell^2}^2 = \sum_{n > N} |g_{\mathrm{in}, n}|^2 \le \sum_{n \in \mathcal{T}_k} |g_{\mathrm{in}, n}|^2$ and $\|\tilde v - \tilde v_0\|_{\ell^2}^2 \le \sum_{n \in \mathcal{T}_k} |g_{\mathrm{in}, n}|^2$. Applying (33) and Lemma 4.4 to both $(w^{\mathrm{in}}, (w^{\mathrm{in}})')$ ($\varsigma = -1$) and $(w^{\mathrm{out}}, (w^{\mathrm{out}})')$ ($\varsigma = +1$) yields all claimed bounds. $\square$

---

## 5. Proofs of Theorem 1, Corollary 1, and Theorem 3(b)

### 5.1. Windowed-Fourier Bessel packets and trace bounds

**Lemma 5.1 (Bessel packets and eigenvalue inequalities).** *Fix $W \in (0, 0.4)$, $N \in \mathbb{N}$, and $L_\eta \in (0, W]$. Let $\{\tilde I_m\}_{m \in \mathcal{I}}$ be pairwise disjoint open subintervals of $(0, W)$, each of length $L_\eta$, and for each $m \in \mathcal{I}$ let $\chi_m \in C_c^\infty(\tilde I_m)$ satisfy $0 \le \chi_m \le L_\eta^{-1/2}$. For $\gamma = (m, q) \in \mathcal{I} \times \mathbb{Z}$, set $g_\gamma(\eta) := \chi_m(\eta) e^{2\pi i q \eta / L_\eta}$ and $v_\gamma := P_N g_\gamma \in \mathbb{C}^N$.*
1. *For every finite subset $\Gamma \subset \mathcal{I} \times \mathbb{Z}$, the Hermitian matrix $Q_\Gamma := \sum_{\gamma \in \Gamma} v_\gamma v_\gamma^\dagger$ satisfies $0 \le Q_\Gamma \le I_N$ and $\operatorname{Tr}(Q_\Gamma) = \sum_{\gamma \in \Gamma} \|v_\gamma\|_{\ell^2}^2 \le N$.*
2. *Let $k \in (\zeta_N, \zeta_{N+1})$, and let $\Gamma_{\mathrm{tr}}, \Gamma_{\mathrm{rf}} \subset \mathcal{I} \times \mathbb{Z}$ be disjoint finite subsets. Put $Q_{\mathrm{tr}} := Q_{\Gamma_{\mathrm{tr}}}$, $Q_{\mathrm{rf}} := Q_{\Gamma_{\mathrm{rf}}}$, $Q := Q_{\mathrm{tr}} + Q_{\mathrm{rf}}$, $R_{\mathrm{tr}} := \sum_{\gamma \in \Gamma_{\mathrm{tr}}} \|r(k) v_\gamma\|_{\ell^2}^2$, and $R_{\mathrm{rf}} := \sum_{\gamma \in \Gamma_{\mathrm{rf}}} \|t(k) v_\gamma\|_{\ell^2}^2$. Then*
$$
g(k) \ge \operatorname{Tr}(Q_{\mathrm{tr}}) - R_{\mathrm{tr}}, \qquad N - g(k) \ge \operatorname{Tr}(Q_{\mathrm{rf}}) - R_{\mathrm{rf}}, \qquad p(k) \le R_{\mathrm{tr}} + R_{\mathrm{rf}} + \frac{1}{4}\bigl(N - \operatorname{Tr}(Q)\bigr), \tag{40}
$$
*and for every $\eta \in (0, 1)$,*
$$
\#\{n \le N : T_n(k) \ge 1 - \eta\} \ge \operatorname{Tr}(Q_{\mathrm{tr}}) - \eta^{-1} R_{\mathrm{tr}}, \qquad \#\{n \le N : T_n(k) \le \eta\} \ge \operatorname{Tr}(Q_{\mathrm{rf}}) - \eta^{-1} R_{\mathrm{rf}}. \tag{41}
$$
3. *For every $k \in (\zeta_N, \zeta_{N+1})$,*
$$
W_1(\mu_k, \nu_W) \le \left| \frac{g(k)}{N} - p_{\mathrm{trans}}(W) \right| + \frac{2 p(k)}{N}. \tag{42}
$$

*Proof.* (1) Clearly $Q_\Gamma \ge 0$ and $\operatorname{Tr}(Q_\Gamma) = \sum_{\gamma \in \Gamma} \|v_\gamma\|_{\ell^2}^2$. Given $c \in \mathbb{C}^N$, put $f := \sum_{n=1}^N c_n \varphi_n \in L^2(0, W)$, so $\|f\|_{L^2(0, W)} = \|c\|_{\ell^2}$ and $\langle c, v_\gamma \rangle = \langle f, g_\gamma \rangle$. Since $\{L_\eta^{-1/2} e^{2\pi i q \eta / L_\eta}\}_{q \in \mathbb{Z}}$ is an orthonormal basis of $L^2(\tilde I_m)$, Parseval's identity, $L_\eta \chi_m^2 \le 1$, and disjointness of $\{\tilde I_m\}$ yield
$$
\langle Q_\Gamma c, c \rangle = \sum_{(m, q) \in \Gamma} |\langle f, g_{m, q} \rangle|^2 \le \sum_{m \in \mathcal{I}} \sum_{q \in \mathbb{Z}} \left| \int_{\tilde I_m} \bigl(L_\eta^{1/2} \chi_m(\eta) f(\eta)\bigr)\, L_\eta^{-1/2} e^{-2\pi i q \eta / L_\eta}\, d\eta \right|^2 = \sum_{m \in \mathcal{I}} \int_{\tilde I_m} L_\eta \chi_m^2 |f|^2\, d\eta \le \|c\|_{\ell^2}^2.
$$
Thus $Q_\Gamma \le I_N$, and taking traces gives $\operatorname{Tr}(Q_\Gamma) \le N$.

(2) Recall that for positive semidefinite matrices $A, B$, $\operatorname{Tr}(AB) = \operatorname{Tr}(A^{1/2} B A^{1/2}) \ge 0$. Abbreviate $T = T(k) = t(k)^\dagger t(k)$, so $0 \le T \le I_N$ and $I_N - T = r(k)^\dagger r(k)$. Then $\operatorname{Tr}((I_N - T) Q_{\mathrm{tr}}) = R_{\mathrm{tr}}$ and $\operatorname{Tr}(T Q_{\mathrm{rf}}) = R_{\mathrm{rf}}$. Since $I_N - Q_{\mathrm{tr}} \ge 0$ and $I_N - Q_{\mathrm{rf}} \ge 0$, we have $g(k) = \operatorname{Tr}(T) \ge \operatorname{Tr}(T Q_{\mathrm{tr}}) = \operatorname{Tr}(Q_{\mathrm{tr}}) - R_{\mathrm{tr}}$ and $N - g(k) = \operatorname{Tr}(I_N - T) \ge \operatorname{Tr}((I_N - T) Q_{\mathrm{rf}}) = \operatorname{Tr}(Q_{\mathrm{rf}}) - R_{\mathrm{rf}}$. Since $0 \le Q \le I_N$ (as $\Gamma_{\mathrm{tr}} \cap \Gamma_{\mathrm{rf}} = \emptyset$) and $T(I_N - T)$ is bounded above in the Loewner order by $I_N - T$, by $T$, and by $\frac{1}{4} I_N$ (as $x(1 - x) \le \min(1 - x, x, 1/4)$ on $[0, 1]$),
$$
p(k) = \operatorname{Tr}\bigl(T(I_N - T)(Q_{\mathrm{tr}} + Q_{\mathrm{rf}} + (I_N - Q))\bigr) \le \operatorname{Tr}\bigl((I_N - T) Q_{\mathrm{tr}}\bigr) + \operatorname{Tr}(T Q_{\mathrm{rf}}) + \frac{1}{4}\operatorname{Tr}(I_N - Q),
$$
giving (40). For (41), let $P_+ := \mathbf{1}_{[1 - \eta, 1]}(T)$. Since $\mathbf{1}_{[1 - \eta, 1]}(x) \ge 1 - \eta^{-1}(1 - x)$ for all $x \in [0, 1]$, we have $P_+ \ge I_N - \eta^{-1}(I_N - T)$ and $P_+ \ge 0$, so $\operatorname{Tr}(P_+) \ge \operatorname{Tr}(P_+ Q_{\mathrm{tr}}) \ge \operatorname{Tr}(Q_{\mathrm{tr}}) - \eta^{-1} R_{\mathrm{tr}}$. Applying the same inequality to $I_N - T$ and $Q_{\mathrm{rf}}$ gives the second bound in (41).

(3) Let $f : [0, 1] \to \mathbb{R}$ be $1$-Lipschitz, and set $\ell(x) := (1 - x) f(0) + x f(1)$. For every $x \in [0, 1]$, $|f(x) - \ell(x)| = |(1 - x)(f(x) - f(0)) + x(f(x) - f(1))| \le 2 x (1 - x)$. Also $\int_0^1 \ell\, d\mu_k - \int_0^1 f\, d\nu_W = (f(1) - f(0))(g(k)/N - p_{\mathrm{trans}}(W))$ and $|f(1) - f(0)| \le 1$. Thus
$$
\left| \int_0^1 f\, d\mu_k - \int_0^1 f\, d\nu_W \right| \le \int_0^1 |f - \ell|\, d\mu_k + \left| \frac{g(k)}{N} - p_{\mathrm{trans}}(W) \right| \le \frac{2 p(k)}{N} + \left| \frac{g(k)}{N} - p_{\mathrm{trans}}(W) \right|.
$$
Taking the supremum over $f$ yields (42). $\square$

### 5.2. Proofs of Theorem 1 and Corollary 1

*Proof of Theorem 1.* Inequality (2) was proved in Lemma 3.3. Fix $s \ge 0$, and set $c := 1/30$, $M := \lceil s \rceil + 4$, and $P := \lceil s \rceil + 8$. Given $W \in (0, 0.4)$ and $N \in \mathbb{N}$ with $k_- := \zeta_N = N\pi/W$, define
$$
E_{W, N} := \bigl\{ k \in (\zeta_N, \zeta_{N+1}) : \Psi(k)^2 > 36\, k_-^{s+2} \bigr\}.
$$
By Proposition 2.4, $\Psi$ is continuous, so $E_{W, N}$ is open, and by Markov's inequality and (22), $|E_{W, N}| \le 36 k_- / (36 k_-^{s+2}) = k_-^{-s-1}$.

For $k \ge 10$, put $\delta := k^{-c}$, $\delta_0 := \delta/2 = \frac{1}{2} k^{-c}$, $L := c \ln k$, $L_\eta := k^{-4c}$, and $w_{\mathrm{eff}} := k^{-5c}$. When $k^c \ge 200$, we have $\mu_0 = \max(k^{5c}, 2 k^c) = k^{5c}$, $\mu_1 = 2 k^{6c}$, and
$$
\rho_{\mathrm{WKB}} = k^{-1}(1 + L)^2 \delta_0^{-2} \mu_1^2 = 16 (1 + c \ln k)^2 k^{-1 + 14c} = 16 (1 + c \ln k)^2 k^{-8/15}.
$$
Also $\mu_1 / (\delta_0^2 k) = 8 k^{8c - 1} = 8 k^{-11/15}$. Whenever $k \in (\zeta_N, \zeta_{N+1}) \setminus E_{W, N}$, we have $\Psi(k) \le 6 k_-^{s/2 + 1} \le 6 k^{s/2 + 1}$, so the three terms in (39) (with $W < 0.4$) satisfy:
- $\sqrt{W}\, k^{-1/2} \delta_0^{-2} \mu_1 \le 8 k^{-1/2 + 8c} = 8 k^{-7/30}$;
- $k^{-1/2}(1 + L)^3 \delta_0^{-2} \mu_1^2 \rho_{\mathrm{WKB}}^M \Psi(k) \le 96 \cdot 16^M (1 + c \ln k)^{2M + 3} k^{29/30 + s/2 - 8M/15}$, where $29/30 + s/2 - 8M/15 \le 29/30 - s/30 - 64/30 \le -7/6$ since $M \ge s + 4$;
- $k \delta_0^{-1/2} (\mu_1 / (\delta_0^2 k))^P (1 + k^{1/2} \Psi(k)) \le 7\sqrt{2} \cdot 8^P k^{151/60 + s/2 - 11P/15}$, where $151/60 + s/2 - 11P/15 \le 151/60 - 7s/30 - 88/15 \le -201/60 < -3$ since $P \ge s + 8$.

Thus there exists a constant $C_s > 0$ (depending only on $s$ and $\varrho$) such that $\mathcal{E}_{M, P} \le C_s k^{-7/30}$ for all such $k \ge 200^{30}$ with $\rho_{\mathrm{WKB}} \le 1$. Choose $k_0(s) \ge 200^{30}$ (independent of $W$ and $N$) so large that for all $k \ge k_0(s)$:
$$
\frac{500}{\ln k} > 2 k^{-c}, \qquad \rho_{\mathrm{WKB}} \le 1, \qquad 2 k^{-c} + C_s^2 k^{-7/15} \le \frac{1}{2}, \qquad \bigl(34 k^{-c} + 4 C_s^2 k^{-7/15}\bigr) \ln k \le 1. \tag{43}
$$

Now assume $k_- \ge k_0(s)$ and fix $k \in (\zeta_N, \zeta_{N+1}) \setminus E_{W, N}$. If $W \ln k < 500$, then (3) holds immediately because $|g(k)/N - p_{\mathrm{trans}}(W)| \le 1$, $p(k)/N \le 1/4$, and $W_1(\mu_k, \nu_W) \le 1$. Assume henceforth that $W \ln k \ge 500$, so $W \ge 500/\ln k > 2\delta$. Since $k^c \ge 200$, we have $\delta \le 0.005 < 0.05$, $L = \ln(k^c) > 1$, $L_\eta = k^{-3c}\delta < \delta$, and $w_{\mathrm{eff}} = k^{-c} L_\eta < L_\eta / 4$.

Put $M_0 := \lfloor W / L_\eta \rfloor \ge 2$, $\tilde I_m := (m L_\eta, (m + 1) L_\eta) \subset (0, W)$, and $I_m := y_{1, 0} + \tilde I_m \subset J_1$ for $m \in \{0, \dots, M_0 - 1\}$. Since $W - M_0 L_\eta < L_\eta < \delta$, we have $[y_{1, 0} + \delta, y_{1, 0} + W - \delta] \subset \bigcup_{m=0}^{M_0 - 1} \overline{I_m}$. For each $q \in \mathbb{Z}$, set $\sigma_q := 2\pi q / (k L_\eta)$ and define the cell $C_{m, q} := I_m \times [\sigma_q - \frac{\pi}{k L_\eta}, \sigma_q + \frac{\pi}{k L_\eta})$ of $\mu$-measure $2\pi / k$. Put
$$
\Gamma_{\mathrm{tr}} := \bigl\{ (m, q) : C_{m, q} \cap \mathcal{G}_{\delta, L, 2} \neq \emptyset \bigr\}, \qquad \Gamma_{\mathrm{rf}} := \bigl\{ (m, q) : C_{m, q} \cap \mathcal{G}_{\delta, L, 1} \neq \emptyset \bigr\}.
$$
Suppose $(m, q)$ satisfies $C_{m, q} \cap \mathcal{G}_{\delta, L, l_{\mathrm{out}}} \neq \emptyset$, and pick $(y_0, \sigma_0) \in C_{m, q} \cap \mathcal{G}_{\delta, L, l_{\mathrm{out}}}$. Since $k^c \ge 200$, $h := |\sigma_q - \sigma_0| \le \pi / (k L_\eta) = \pi k^{-26c} < \delta^2 / 8$, and $\sqrt{1 - \sigma_0^2} \ge \delta$. For every $t$ between $\sigma_0$ and $\sigma_q$, $1 - t^2 \ge (1 - \sigma_0^2) - 2h - h^2 > \delta^2 / 2 > 0$; in particular $|\sigma_q| < 1$ (so $\Gamma_{\mathrm{tr}}$ and $\Gamma_{\mathrm{rf}}$ are finite), and setting $\theta_q := \arcsin\sigma_q$, $|\theta_q - \theta_0| \le (\sqrt{2}/\delta) h \le \sqrt{2}\pi k^{-25c} < k^{-4c}$. Hence for every $y' \in I_m$, $\rho_0 := |y' - y_0| + |\theta_q - \theta_0| \le 2 k^{-4c}$, so by (29),
$$
\Lambda \rho_0 \le e^L \rho_0 \le 2 k^{-3c} \le \frac{1}{100} k^{-2c} = \frac{\delta^2}{100}
$$
(as $k^c \ge 200$). Therefore Lemma 3.4(2) applies to $(y', \theta_q)$ for every $y' \in I_m$. In particular, the unfolded ray from $(0, y_m)$ (the midpoint of $I_m$) at angle $\theta_q$ exits first through a lifted copy of lead $l_{\mathrm{out}}$, which uniquely determines $l_{\mathrm{out}}$ and shows $\Gamma_{\mathrm{tr}} \cap \Gamma_{\mathrm{rf}} = \emptyset$. Moreover, $(d, \delta_0, L, I_m, \theta_q, l_{\mathrm{out}})$ is an admissible unfolded ray tube in the sense of Definition 4.1: all cosines are at least $\frac{3}{4}\delta > \delta_0$; on each disk $\partial B_R(c^{(j)})$ the hit points lie within arclength $1.1 \delta^2 / 100$ of $x_j$, hence in an open arc of length $2.3 \delta^2 / 100 \le 0.00012\,\delta < 0.025\,\delta = \delta_0 / 20 < 0.01$; and $\sum_{j=0}^d \tau_{\max, j} \le \sum_{j=0}^d (\tau_j + 0.001) \le \sum_{j=0}^d \tau_j + d + 0.001 \le L + 1$.

Let $\chi_m \in C_c^\infty(\tilde I_m)$ be the standard window of Section 4.2 with parameter $w_{\mathrm{eff}}$, and put $\eta_k := C_s k^{-7/30}$. By Proposition 4.5 and (43), for every $\gamma \in \Gamma_{\mathrm{tr}} \cup \Gamma_{\mathrm{rf}}$ we have $\|v_\gamma\|_{\ell^2}^2 \ge 1 - 2 k^{-c} - \eta_k^2 \ge \frac{1}{2}$, with $\|r(k) v_\gamma\|_{\ell^2} \le \eta_k$ for $\gamma \in \Gamma_{\mathrm{tr}}$ and $\|t(k) v_\gamma\|_{\ell^2} \le \eta_k$ for $\gamma \in \Gamma_{\mathrm{rf}}$. By Lemma 5.1(1), $\frac{1}{2}(|\Gamma_{\mathrm{tr}}| + |\Gamma_{\mathrm{rf}}|) \le \operatorname{Tr}(Q) \le N$, so $|\Gamma_{\mathrm{tr}}| + |\Gamma_{\mathrm{rf}}| \le 2N$.

Every point of $\mathcal{G}_{\delta, L}$ lies in $[y_{1, 0} + \delta, y_{1, 0} + W - \delta] \times (-1, 1)$, so up to the $\mu$-null set of endpoints $\{y_{1, 0} + m L_\eta\} \times (-1, 1)$, $\mathcal{G}_{\delta, L, 2}$ is covered by $\bigcup_{\gamma \in \Gamma_{\mathrm{tr}}} C_\gamma$, $\mathcal{G}_{\delta, L, 1}$ by $\bigcup_{\gamma \in \Gamma_{\mathrm{rf}}} C_\gamma$, and $\mathcal{G}_{\delta, L}$ by $\bigcup_{\gamma \in \Gamma_{\mathrm{tr}} \cup \Gamma_{\mathrm{rf}}} C_\gamma$. By (28), setting $e_0 := \frac{31}{2WL} + \frac{30\delta}{W} = \frac{465}{W \ln k} + \frac{30 k^{-c}}{W}$, we have $\frac{2\pi}{k} |\Gamma_{\mathrm{tr}}| \ge \mu(\mathcal{G}_{\delta, L, 2}) \ge 2W(p_{\mathrm{trans}}(W) - e_0)$. Since $\frac{kW}{\pi N} \ge 1$ and $|\Gamma_{\mathrm{tr}}| \ge 0$, this implies $|\Gamma_{\mathrm{tr}}|/N \ge p_{\mathrm{trans}}(W) - e_0$ (whether $p_{\mathrm{trans}}(W) - e_0$ is nonnegative or negative). Likewise, $|\Gamma_{\mathrm{rf}}|/N \ge 1 - p_{\mathrm{trans}}(W) - e_0$ and $(|\Gamma_{\mathrm{tr}}| + |\Gamma_{\mathrm{rf}}|)/N \ge 1 - e_0$.

Applying (40), $|\Gamma_{\mathrm{tr}}| + |\Gamma_{\mathrm{rf}}| \le 2N$, $W < 1$, and (43), we obtain
$$
\frac{g(k)}{N} \ge \frac{|\Gamma_{\mathrm{tr}}|}{N}\bigl(1 - 2 k^{-c} - 2\eta_k^2\bigr) \ge p_{\mathrm{trans}}(W) - \frac{465}{W \ln k} - \frac{30 k^{-c}}{W} - 4 k^{-c} - 4\eta_k^2 \ge p_{\mathrm{trans}}(W) - \frac{466}{W \ln k},
$$
and symmetrically $1 - g(k)/N \ge 1 - p_{\mathrm{trans}}(W) - \frac{466}{W \ln k}$, giving $|g(k)/N - p_{\mathrm{trans}}(W)| \le \frac{500}{W \ln k}$. Similarly,
$$
\frac{p(k)}{N} \le 2\eta_k^2 + \frac{1}{4}\bigl(e_0 + 2(2 k^{-c} + \eta_k^2)\bigr) = \frac{465}{4 W \ln k} + \frac{15 k^{-c}}{2 W} + k^{-c} + \frac{5}{2}\eta_k^2 \le \frac{116.25 + 1}{W \ln k} < \frac{125}{W \ln k}.
$$
Then (42) gives $W_1(\mu_k, \nu_W) \le \frac{500 + 250}{W \ln k} < \frac{1000}{W \ln k}$, establishing (3).

Finally, let $I \subset (\zeta_N, \zeta_{N+1})$ be measurable with $|I| \ge k_-^{-s}$. Then $|I \cap E_{W, N}|/|I| \le k_-^{-1} < 1/(W \ln k_-)$ (since $W < 0.4$ and $\ln k_- < k_-$ for all $k_- > 0$), while on $I \setminus E_{W, N}$ we have $\ln k \ge \ln k_-$. Splitting the average over $I \setminus E_{W, N}$ and $I \cap E_{W, N}$ (where $|g(k)/N - p_{\mathrm{trans}}(W)| \le 1$, $p(k)/N \le 1/4 < 1$, and $|\int f\, d\mu_k - \int f\, d\nu_W| \le 1$ for every $1$-Lipschitz $f : [0, 1] \to \mathbb{R}$) yields (4). $\square$

*Proof of Corollary 1.* Under $W \ln k_- \ge 1002 / p_{\mathrm{trans}}(W)$, (4) gives $\bar g(I)/N \ge p_{\mathrm{trans}}(W) - \frac{501}{W \ln k_-} \ge \frac{1}{2} p_{\mathrm{trans}}(W) > 0$ and $\bar p(I)/N \le \frac{126}{W \ln k_-}$; dividing yields (5). For (1), note that for $s = 0$ both $[(N + \frac{1}{4})\pi/W, (N + \frac{3}{4})\pi/W]$ and $(N\pi/W, (N+1)\pi/W)$ have length at least $\pi/(2W) > 5\pi/4 > 1 = (N\pi/W)^0$; by (2), $p_{\mathrm{trans}}(W) \in (0, 1)$, so (4) and (5) give the window limits as $N \to \infty$ (since $\ln k_- = \ln N + \ln(\pi/W)$). For $s > 0$, $|E_W| \le \sum_{N=1}^\infty (N\pi/W)^{-s-1} < \infty$, and for $k \notin E_W \cup \frac{\pi}{W}\mathbb{Z}$ sufficiently large (so $\zeta_N \ge k_0(s)$ and $W \ln k \ge 1000 / p_{\mathrm{trans}}(W)$), (3) gives $g(k)/N \to p_{\mathrm{trans}}(W)$, $p(k)/g(k) \le 250 / (p_{\mathrm{trans}}(W) W \ln k) \to 0$, and $W_1(\mu_k, \nu_W) \to 0$. For (2), (2) gives $p_{\mathrm{trans}}(W_m) W_m \ln k_{-, m} \ge \frac{500}{761\sqrt{761}} W_m^2 \ln k_{-, m} \to \infty$, so (5) applies for all large $m$ and yields $\bar F(I_m) \to 0$. $\square$

### 5.3. Proof of Theorem 3(b)

*Proof of Theorem 3(b).* Fix $\alpha \in (1/2, 1)$ and $s \ge 0$, and put $\epsilon := \alpha - \frac{1}{2} \in (0, \frac{1}{2})$. For $K$ large enough that $N_K \ge 1$ and $W_K \le \min(0.01, 2 r_{\mathrm{rf}})$ (with $r_{\mathrm{rf}}$ from Lemma 3.3(2)), note that $\zeta_{N_K} = N_K \pi / W_K < (N_K + \frac{1}{2})\pi / W_K = K$, $|I_K| = \pi/(2 W_K) > 1$, $W_K = \pi K^{-1/2 + \epsilon}(1 + O(K^{-\alpha}))$, and every $k \in I_K$ satisfies $k = K(1 + O(K^{-\alpha})) \in [K/2, 2K]$. Define
$$
E_K := \bigl\{ k \in I_K : \Psi(k)^2 > 36\, K^{s+2} \bigr\},
$$
which is relatively open in $I_K$ (hence Borel) and satisfies $|E_K| \le 36 \zeta_{N_K} / (36 K^{s+2}) < K^{-s-1}$ by (22). In particular, $I_K \setminus E_K$ is nonempty and $|E_K|/|I_K| \le K^{-s-1} \to 0$.

Set $\delta_0 := \frac{1}{2}$, $L := 2$, $L_\eta := K^{-1/2 + \epsilon/2}$, $w_{\mathrm{eff}} := K^{-1/2 + \epsilon/4}$, $M := \lceil (s + 6)/\epsilon \rceil$, and $P := \lceil s \rceil + 8$. Notice that as $K \to \infty$, $L_\eta \to 0$ (since $\epsilon < 1/2$), $w_{\mathrm{eff}} / L_\eta = K^{-\epsilon/4} \to 0$, and $L_\eta / W_K = O(K^{-\epsilon/2}) \to 0$. For large $K$, $\mu_0 = w_{\mathrm{eff}}^{-1} = K^{1/2 - \epsilon/4}$, $\mu_1 = 2 K^{1/2 - \epsilon/4}$, and for every $k \in I_K \setminus E_K$ (so $\Psi(k) \le 6 K^{s/2 + 1}$),
$$
\rho_{\mathrm{WKB}} = k^{-1} \cdot 9 \cdot 4 \cdot 4 K^{1 - \epsilon/2} \le 288\, K^{-\epsilon/2} \le 1.
$$
In (39), uniformly over $k \in I_K \setminus E_K$:
- $\sqrt{W_K}\, k^{-1/2} \delta_0^{-2} \mu_1 = O(K^{-1/4 + \epsilon/2 - 1/2 + 1/2 - \epsilon/4}) = O(K^{-1/4 + \epsilon/4}) = O(K^{-1/8})$ (as $\epsilon < 1/2$);
- $k^{-1/2}(1 + L)^3 \delta_0^{-2} \mu_1^2 \rho_{\mathrm{WKB}}^M \Psi(k) = O_{\alpha, s}(K^{-1/2 + 1 - \epsilon/2 - M\epsilon/2 + s/2 + 1}) = O_{\alpha, s}(K^{-3/2})$ (as $M\epsilon \ge s + 6$);
- $k \delta_0^{-1/2} (\mu_1 / (\delta_0^2 k))^P (1 + k^{1/2}\Psi(k)) = O_{\alpha, s}(K^{5/2 + s/2 - P(1/2 + \epsilon/4)}) = O_{\alpha, s}(K^{-3/2})$ (as $P \ge s + 8$).

Hence $\mathcal{E}_{M, P} \le C_{\alpha, s} K^{-1/8}$ uniformly for $k \in I_K \setminus E_K$.

Put $M_K := \lfloor W_K / L_\eta \rfloor$, and for $m \in \{0, \dots, M_K - 1\}$ set $\tilde I_m := (m L_\eta, (m + 1) L_\eta) \subset (0, W_K)$, $I_m := y_{1, 0} + \tilde I_m \subset J_1$, and $y_m := y_{1, 0} + (m + \frac{1}{2}) L_\eta$, with the standard window $\chi_m \in C_c^\infty(\tilde I_m)$ of parameter $w_{\mathrm{eff}}$ (so $\|\chi_m\|_{L^2}^2 \ge 1 - 2 K^{-\epsilon/4}$). Fix $k \in I_K \setminus E_K$ and write $\sigma_q := 2\pi q / (k L_\eta)$.

*Transmitted tubes.* Set $S_{\mathrm{tr}}(y_1, y_2) := -(y_1 + y_2)/\sqrt{1 + (y_1 + y_2)^2}$. For large $K$ ($2 L_\eta < W_K$), let $\Gamma_{\mathrm{tr}}$ be the set of $(m, q)$ with $0 \le m < M_K$ and $\sigma_q \in (S_{\mathrm{tr}}(y_m, 0.55 + \frac{W_K}{2} - L_\eta),\, S_{\mathrm{tr}}(y_m, 0.55 - \frac{W_K}{2} + L_\eta))$. For every $(m, q) \in \Gamma_{\mathrm{tr}}$ and every $y_1 \in I_m$, writing $\theta_q := \arcsin\sigma_q$, we have $y_2 := -y_1 - \tan\theta_q = (-y_m - \tan\theta_q) + (y_m - y_1) \in J_2$ (since $|y_1 - y_m| < L_\eta / 2$). By Lemma 3.3(1), $(0, \frac{1}{2}, 2, I_m, \theta_q, 2)$ is an admissible unfolded ray tube (with $a_{\mathrm{exit}} = 1$, $q_e = -1$, $\sigma_e = +1$, no intermediate vertical-line crossings, and $\tau_{\max, 0} < \sqrt{2} < 3$). Since $-\partial_{y_2} S_{\mathrm{tr}}(y_1, y_2) = (1 + (y_1 + y_2)^2)^{-3/2} = L_1^{-3} + O(W_K)$ on $\overline{J_1} \times \overline{J_2}$, each $m$ gives an open $\sigma$-interval of length $(W_K - 2 L_\eta)(L_1^{-3} - O(W_K))$, containing at least $\frac{k L_\eta}{2\pi}(W_K - 2 L_\eta)(L_1^{-3} - O(W_K)) - 2$ points of $\frac{2\pi}{k L_\eta}\mathbb{Z}$. Since $M_K L_\eta = W_K(1 - o(1))$, $M_K = O(K^{\epsilon/2}) = o(K^{2\epsilon})$, and $2\epsilon = 2\alpha - 1$, summing over $m$ gives, uniformly in $k \in I_K$,
$$
|\Gamma_{\mathrm{tr}}| \ge (1 - o(1)) \frac{K W_K^2}{2\pi L_1^3} = (1 - o(1)) \frac{\pi}{2 L_1^3} K^{2\alpha - 1} = \bigl(c_1 - o(1)\bigr) K^{2\alpha - 1},
$$
as $\frac{\pi}{2} (20/\sqrt{761})^3 = \frac{4000\pi}{761\sqrt{761}} = c_1$.

*Reflected tubes.* Let $L_{\mathrm{rf}} := \sup_{[0.4 - r_{\mathrm{rf}}, 0.4 + r_{\mathrm{rf}}]^2} |\partial_{y_1} \Sigma_{\mathrm{rf}}|$ and $J_{\mathrm{rf}} := \partial_{y_2}\Sigma_{\mathrm{rf}}(0.4, 0.4)$ from (26). Let $\Gamma_{\mathrm{rf}}$ be the set of $(m, q)$ with $0 \le m < M_K$ and $\sigma_q \in (\Sigma_{\mathrm{rf}}(y_m, 0.4 - \frac{W_K}{2}) + L_{\mathrm{rf}} L_\eta,\, \Sigma_{\mathrm{rf}}(y_m, 0.4 + \frac{W_K}{2}) - L_{\mathrm{rf}} L_\eta)$. For every $(m, q) \in \Gamma_{\mathrm{rf}}$ and $y_1 \in I_m$, we have $\Sigma_{\mathrm{rf}}(y_1, 0.4 - \frac{W_K}{2}) < \sigma_q < \Sigma_{\mathrm{rf}}(y_1, 0.4 + \frac{W_K}{2})$, so by continuity and strict monotonicity of $y_2 \mapsto \Sigma_{\mathrm{rf}}(y_1, y_2)$, $\sigma_q = \Sigma_{\mathrm{rf}}(y_1, y_2)$ for a unique $y_2 \in J_1$. By Lemma 3.3(2), the ray from $(0, y_1)$ at angle $\theta_q = \arcsin\sigma_q$ reflects once off $C_0 = \partial B_R(c_{0, 0})$ and hits $(0, y_2) \in \{0\} \times J_1$ with $\cos\theta_q > 0.9 > \frac{1}{2}$, $\cos\vartheta_1 > 0.99 > \frac{1}{2}$, $-v_{1, x} \ge \frac{7}{8} > \frac{1}{2}$, both open segments in $\Omega_0$, and $\tau_{\max, 0} + \tau_{\max, 1} \le 0.23/0.9 + 0.23/(7/8) < 1 < 3$. Moreover, differentiating the hit point $h(y_1) = (0, y_1) + \tau_0(y_1) v_0$ as in Lemma 4.2(1) gives $|d\alpha_1 / dy_1| = \cos\theta_q / \cos\vartheta_1 \le 1/0.99 < 2$, so for large $K$ the hit points lie in an open arc of $C_0$ of length $3 L_\eta \le 0.01 = \min(0.01, \delta_0/20)$. Thus $(1, \frac{1}{2}, 2, I_m, \theta_q, 1)$ is an admissible unfolded ray tube (with $a_{\mathrm{exit}} = 0$, $q_e = 0$, $\sigma_e = -1$). Since $\partial_{y_2}\Sigma_{\mathrm{rf}} = J_{\mathrm{rf}} + O(W_K)$ on $\overline{J_1}^2$, each $m$ gives an open $\sigma$-interval of length $W_K(J_{\mathrm{rf}} - O(W_K)) - 2 L_{\mathrm{rf}} L_\eta$, so uniformly in $k \in I_K$,
$$
|\Gamma_{\mathrm{rf}}| \ge (1 - o(1)) \frac{K W_K^2}{2\pi} J_{\mathrm{rf}} = \bigl(c_0 - o(1)\bigr) K^{2\alpha - 1},
$$
as $\frac{\pi}{2} J_{\mathrm{rf}} = \frac{375\pi}{52(26 - 3\sqrt{26})} = c_0$.

Note that $\Gamma_{\mathrm{tr}} \cap \Gamma_{\mathrm{rf}} = \emptyset$ (since $\sigma_q < 0$ on $\Gamma_{\mathrm{tr}}$ and $\sigma_q > 0$ on $\Gamma_{\mathrm{rf}}$ for large $K$). Applying Proposition 4.5 and (41) with $\eta := K^{-1/16}$ gives, for every $k \in I_K \setminus E_K$,
$$
\#\{n \le N_K : T_n(k) \ge 1 - K^{-1/16}\} \ge |\Gamma_{\mathrm{tr}}| \bigl(1 - 2 K^{-\epsilon/4} - C_{\alpha, s}^2 K^{-1/4} - C_{\alpha, s}^2 K^{-3/16}\bigr),
$$
and the analogous bound for $\#\{n \le N_K : T_n(k) \le K^{-1/16}\}$ with $|\Gamma_{\mathrm{rf}}|$, proving (10).

For (11), fix $s = 0$ and write $\eta = K^{-1/16} < \frac{1}{4}$ (for large $K$), $m_1(k) := \#\{n \le N_K : T_n(k) \ge 1 - \eta\}$, and $m_0(k) := \#\{n \le N_K : T_n(k) \le \eta\}$. These two sets of indices are disjoint. For every $k \in I_K \setminus E_K$, we have $g(k) \ge (1 - \eta) m_1(k)$, $\sum_{n=1}^{N_K} T_n(k)^2 \ge (1 - \eta)^2 m_1(k)$, and $p(k) - \frac{1}{4} N_K \le -(\frac{1}{4} - \eta)(m_1(k) + m_0(k))$ (since $x(1 - x) \le \eta$ when $x \le \eta$ or $x \ge 1 - \eta$, and $x(1 - x) \le \frac{1}{4}$ otherwise). On $E_K$, $g(k) \ge 0$, $\sum T_n(k)^2 \ge 0$, and $p(k) - \frac{1}{4} N_K \le 0$. Averaging over $I_K$ with $|I_K \setminus E_K|/|I_K| \ge 1 - K^{-1} \to 1$ gives the first two inequalities of (11) (and in particular $\bar g_K > 0$ for large $K$). Finally, since $\bar g_K \le N_K \le K^\alpha$,
$$
\bar F_K - 1 = \frac{\bar p_K - \bar g_K}{\bar g_K} = -\frac{1}{\bar g_K |I_K|} \int_{I_K} \sum_{n=1}^{N_K} T_n(k)^2\, dk \le -\frac{(1 - K^{-1})(1 - \eta)^2}{K^\alpha} \inf_{k \in I_K \setminus E_K} m_1(k).
$$
Dividing by $K^{\alpha - 1}$ and applying (10) yields the third inequality of (11). $\square$

---

## 6. Proof of Theorem 3(a): vanishing mean scattering matrix

*Proof of Theorem 3(a).* Let $W \in (0, 0.4)$ and $N \in \mathbb{N}$, and set $\varepsilon := \max(N^{-1/6}, W^{1/2})$. If $\varepsilon \ge 1/16$, then since $\|S(k)\|_{\mathrm{op}} = 1$ we have $(2N)^{-1} \|\bar S_{W, N}\|_{\mathrm{HS}}^2 \le \|\bar S_{W, N}\|_{\mathrm{op}}^2 \le 1 \le 16\varepsilon \le 16(N^{-1/6} + W^{1/2})$. Assume henceforth that $0 < \varepsilon < 1/16$, so that $N^{-1} \le \varepsilon^6$ (in particular $N > 16^6$) and $W \le \varepsilon^2 < 1/256$. Throughout this proof, $C$ denotes an absolute constant (depending only on the fixed ramp $\varrho$) that may change from line to line.

Write $I_{W, N} = [k_a, k_b]$ with $k_a = (N + \frac{1}{4})\pi/W$, $k_b = (N + \frac{3}{4})\pi/W$, and $|I_{W, N}| = \pi/(2W)$. Set $\gamma := \varepsilon / W < 1/(16 W) < 1/(8 W)$. For every $z = k + i\tau$ in the closed rectangle $[k_a, k_b] \times [0, \gamma]$, we have $z^2 \in \mathbb{C}_+ \cup (\zeta_N^2, \zeta_{N+1}^2)$, so by Proposition 2.2(2) the map $z \mapsto \mathcal{S}(z^2)$ is holomorphic on an open neighborhood of this rectangle. By Cauchy's theorem,
$$
\bar S_{W, N} = \frac{1}{|I_{W, N}|} \int_{k_a}^{k_b} \mathcal{S}\bigl((k + i\gamma)^2\bigr)\, dk + \frac{i}{|I_{W, N}|} \int_0^\gamma \Bigl(\mathcal{S}\bigl((k_a + i\tau)^2\bigr) - \mathcal{S}\bigl((k_b + i\tau)^2\bigr)\Bigr)\, d\tau =: \bar S_\gamma + E_{\mathrm{vert}}.
$$
By Lemma 2.3(2), $\|\mathcal{S}((k + i\tau)^2)\|_{\mathrm{op}} \le 2$ on the rectangle, so $\|E_{\mathrm{vert}}\|_{\mathrm{op}} \le \frac{4\gamma}{\pi/(2W)} = \frac{8\varepsilon}{\pi} < 3\varepsilon$. Using $\|\bar S_\gamma + E_{\mathrm{vert}}\|_{\mathrm{HS}}^2 \le 2\|\bar S_\gamma\|_{\mathrm{HS}}^2 + 2\|E_{\mathrm{vert}}\|_{\mathrm{HS}}^2$ and Cauchy–Schwarz in $k$,
$$
\frac{1}{2N} \|\bar S_{W, N}\|_{\mathrm{HS}}^2 \le \frac{2}{|I_{W, N}|} \int_{k_a}^{k_b} \frac{1}{2N} \bigl\|\mathcal{S}\bigl((k + i\gamma)^2\bigr)\bigr\|_{\mathrm{HS}}^2\, dk + 18\varepsilon^2. \tag{44}
$$

Fix $k \in [k_a, k_b]$ and set $z := k + i\gamma$, $E := z^2 \in \mathbb{C}_+$. Note that $\pi N < k W < 2\pi N$, so $(kW)^{-1} < \pi^{-1} N^{-1} \le \pi^{-1} \varepsilon^6$ and $\gamma / k = \varepsilon / (kW) < \varepsilon^7 < \varepsilon^2$. Let $\chi \in C_c^\infty(0, W)$ be the standard window of Section 4.2 on $(0, W)$ with $L_\eta = W$ and $w_{\mathrm{eff}} = \varepsilon W < W/4$, so $0 \le \chi \le W^{-1/2}$, $\|\chi\|_{L^2}^2 \ge 1 - 2\varepsilon$, and $\|\chi^{(m)}\|_{L^2} \le C_m^\chi (\varepsilon W)^{-m}$ for $0 \le m \le 4$. Put $d := 0.05\sqrt{\varepsilon} < 0.02$ and $\psi_x(t) := \varrho(2 - 2t/d)$, so $\psi_x = 1$ on $[0, d/2]$, $\psi_x = 0$ on $[d, \infty)$, $|\psi_x'| \le 2 C_1^\chi d^{-1}$, and $|\psi_x''| \le 4 C_2^\chi d^{-2}$.

Let $\mathcal{Q} := \{q \in \mathbb{Z} : |p_q| \le (1 - \varepsilon) k\}$, where $p_q := 2\pi q / W$. For each $q \in \mathcal{Q}$, put $g_q(\eta) := \chi(\eta) e^{i p_q \eta}$, $v_q := P_N g_q \in \mathbb{C}^N$, and $\kappa_q := \sqrt{z^2 - p_q^2} = \alpha_q + i\beta_q$ (principal branch, so $\alpha_q, \beta_q > 0$, with $\kappa_q^{1/2} := \sqrt{\kappa_q}$ also in the open first quadrant). Then $\alpha_q^2 - \beta_q^2 = k^2 - p_q^2 - \gamma^2 \ge (2\varepsilon - \varepsilon^2 - \varepsilon^4) k^2 \ge \varepsilon k^2$ and $\alpha_q \beta_q = k\gamma$. Thus $\alpha_q \ge \sqrt{\varepsilon}\, k$ and $\beta_q = k\gamma/\alpha_q \le \gamma/\sqrt{\varepsilon}$. Moreover, $\alpha_q \le k$ (otherwise $\beta_q = k\gamma/\alpha_q < \gamma$, giving $\alpha_q^2 - \beta_q^2 > k^2 - \gamma^2 \ge k^2 - p_q^2 - \gamma^2$), so $\beta_q \ge \gamma$ and $\sqrt{\varepsilon}\, k \le |\kappa_q| \le \alpha_q + \beta_q \le 2k$. Set $s_q := p_q / \alpha_q$, so $|s_q| \le \varepsilon^{-1/2}$.

For lead $1$, define $u(x, y) := \kappa_q^{-1/2} A(x, y) E_q(x, y)$ on $\overline{\Omega_0}$, where $A(x, y) := \psi_x(x) \chi(y - y_{1, 0} - s_q x)$ and $E_q(x, y) := e^{i \kappa_q x + i p_q (y - y_{1, 0})}$. On $\operatorname{supp} u$, we have $0 \le x \le d < 0.02 < 0.2$ and $|s_q| x \le \varepsilon^{-1/2} d = 0.05$, so $y \in [0.15, 0.65] \subset (0, 1)$ (as $J_1 \subset (0.2, 0.6)$). Hence $u \in C^\infty(\overline{\Omega_0})$ vanishes on $\partial\Omega_0 \setminus \Sigma_{1, 0}$ (including a neighborhood of $\Sigma_{2, 0}$ and $C_0$), with $u|_{\Sigma_{1, 0}} = \kappa_q^{-1/2} g_q \in C_c^\infty(0, W)$ and $(\partial_\xi u)|_{\Sigma_{1, 0}}(\eta) = -(\partial_x u)(0, y_{1, 0} + \eta) = \kappa_q^{-1/2}(-i \kappa_q \chi(\eta) + s_q \chi'(\eta)) e^{i p_q \eta}$.

Since $\kappa_q^2 + p_q^2 = z^2$ and $(\alpha_q \partial_x + p_q \partial_y)[\chi(y - y_{1, 0} - s_q x)] = 0$, we compute
$$
(-\Delta - z^2) u = -\kappa_q^{-1/2} E_q \Bigl[ 2\beta_q s_q \psi_x \chi' + (1 + s_q^2) \psi_x \chi'' + 2i \kappa_q \psi_x' \chi + \psi_x'' \chi - 2 s_q \psi_x' \chi' \Bigr], \tag{45}
$$
where $\chi, \chi', \chi''$ are evaluated at $y - y_{1, 0} - s_q x$. Using $|E_q(x, y)| = e^{-\beta_q x} \le e^{-\gamma x}$, $\|e^{-\gamma x}\|_{L^2(0, \infty)} = (2\gamma)^{-1/2}$, and $\|e^{-\gamma x}\|_{L^2(d/2, d)} \le (2\gamma)^{-1/2} e^{-\gamma d/2}$, we bound $(k\gamma)^{-1/2} \|(-\Delta - z^2) u\|_{L^2(\Omega_0)}$. Note $F_0 := |\kappa_q|^{-1/2} (2\gamma)^{-1/2} (k\gamma)^{-1/2} \le \varepsilon^{-1/4} k^{-1} \gamma^{-1}$, $k d \ge \pi N W^{-1} \cdot 0.05 \varepsilon^{1/2} \ge 0.05\pi \varepsilon^{-15/2} > 1$ (so $d^{-2} < k d^{-1}$), and $|s_q| (\varepsilon W)^{-1} \le \varepsilon^{-3/2} W^{-1} < k$ (since $k W > \pi \varepsilon^{-6}$). Also $t_0 := \gamma d / 2 = 0.025 \varepsilon^{3/2} / W \ge 0.025 \varepsilon^{-1/2}$, and $e^{t_0} \ge t_0^3 / 6$ implies $t_0^{-1} e^{-t_0} \le 6 t_0^{-4} \le C \varepsilon^2$. Therefore (45) gives
$$
(k\gamma)^{-1/2} \|(-\Delta - z^2) u\|_{L^2(\Omega_0)} \le C F_0 \Bigl[ \beta_q |s_q| (\varepsilon W)^{-1} + \varepsilon^{-1} (\varepsilon W)^{-2} + k d^{-1} e^{-\gamma d/2} \Bigr] \le C \bigl( \varepsilon^{-9/4} (kW)^{-1} + \varepsilon^{-17/4} (kW)^{-1} + \varepsilon^{-1/4} t_0^{-1} e^{-t_0} \bigr) \le C \varepsilon,
$$
since $(kW)^{-1} \le \varepsilon^6$ gives $\varepsilon^{15/4} + \varepsilon^{7/4} + \varepsilon^{7/4} \le 3\varepsilon$.

Next, set $\mathcal{N}_0 := \{n \in \{1, \dots, N\} : \zeta_n \le (1 - \varepsilon/2) k\}$ and define $a, b \in \mathbb{C}^{2N}$ as in Lemma 2.3(1) (so $a_{2n} = b_{2n} = 0$). For $n \in \mathcal{N}_0$, $\operatorname{Re}(E - \zeta_n^2) = k^2 - \zeta_n^2 - \gamma^2 \ge (\varepsilon - \varepsilon^2/4 - \varepsilon^4) k^2 \ge \frac{1}{2}\varepsilon k^2$, so $|k_n(E)| \ge \operatorname{Re} k_n(E) \ge \frac{1}{\sqrt{2}} \sqrt{\varepsilon}\, k$ and $|k_n(E) + \kappa_q| \ge \operatorname{Re} k_n(E) + \alpha_q \ge \frac{3}{2}\sqrt{\varepsilon}\, k$. Because $k_n(E)^{1/2}$ and $\kappa_q^{1/2}$ both lie in the open first quadrant, $\operatorname{Re}(k_n(E)^{1/2} \overline{\kappa_q^{1/2}}) > 0$, so $|k_n(E)^{1/2} - \kappa_q^{1/2}| \le |k_n(E)^{1/2} + \kappa_q^{1/2}|$. Writing $g_{q, n} := \langle g_q, \varphi_n \rangle$, we have
$$
a_{1n} - g_{q, n} = \frac{(k_n(E)^{1/2} - \kappa_q^{1/2})^2}{2 k_n(E)^{1/2} \kappa_q^{1/2}} g_{q, n} + \frac{i s_q}{2 k_n(E)^{1/2} \kappa_q^{1/2}} \langle \chi' e^{i p_q \cdot}, \varphi_n \rangle, \qquad b_{1n} = \frac{k_n(E) - \kappa_q}{2 k_n(E)^{1/2} \kappa_q^{1/2}} g_{q, n} - \frac{i s_q}{2 k_n(E)^{1/2} \kappa_q^{1/2}} \langle \chi' e^{i p_q \cdot}, \varphi_n \rangle.
$$
By Parseval, the $\ell^2(\mathcal{N}_0)$ norm of the $\chi'$ term is at most $C (\sqrt{\varepsilon}\, k)^{-1} \varepsilon^{-1/2} (\varepsilon W)^{-1} = C \varepsilon^{-2} (kW)^{-1} \le C \varepsilon^4$. For the main term, $|k_n(E)^{1/2} \kappa_q^{1/2} (k_n(E) + \kappa_q)| \ge \varepsilon k^2$ and $|k_n(E)^2 - \kappa_q^2| = |p_q^2 - \zeta_n^2| \le 2k\, ||p_q| - \zeta_n|$, while integrating by parts once in $(p_q + s\zeta_n) \int_0^W \chi(\eta) e^{i(p_q + s\zeta_n)\eta}\, d\eta = i \int_0^W \chi'(\eta) e^{i(p_q + s\zeta_n)\eta}\, d\eta$ ($s = \pm 1$) gives $||p_q| - \zeta_n|\, |g_{q, n}| \le \sqrt{2} \|\chi'\|_{L^2} \le C (\varepsilon W)^{-1}$ (since $||p_q| - \zeta_n| \le |p_q + s\zeta_n|$). Summing over $|\mathcal{N}_0| \le N$ yields
$$
\left(\sum_{n \in \mathcal{N}_0} |a_{1n} - g_{q, n}|^2\right)^{1/2},\; \|b\|_{\ell^2} \le C \frac{\sqrt{N}}{\varepsilon k \cdot \varepsilon W} + C \varepsilon^4 \le C \varepsilon^{-2} N^{-1/2} + C \varepsilon^4 \le C \varepsilon,
$$
since $N^{-1/2} \le \varepsilon^3$.

For $n \in \mathbb{N} \setminus \mathcal{N}_0$, we have $\zeta_n > (1 - \varepsilon/2) k$ (so $n > N/2$) and $|p_q \pm \zeta_n| \ge \zeta_n - (1 - \varepsilon) k \ge \frac{\varepsilon}{4}\zeta_n$ (at least $\frac{\varepsilon}{2} k > \frac{\varepsilon}{4}\zeta_n$ if $\zeta_n < 2k$, and at least $\frac{1}{2}\zeta_n$ if $\zeta_n \ge 2k$). Integrating by parts three times in $\eta$ gives $|g_{q, n}| \le C (\varepsilon \zeta_n)^{-3} \|\chi^{(3)}\|_{L^2} \le C \varepsilon^{-6} n^{-3}$ and $|\langle \chi' e^{i p_q \cdot}, \varphi_n \rangle| \le C (\varepsilon \zeta_n)^{-3} \|\chi^{(4)}\|_{L^2} \le C \varepsilon^{-7} W^{-1} n^{-3}$. Since $|s_q| \varepsilon^{-1} W^{-1} \le \varepsilon^{-3/2} W^{-1} < \sqrt{\varepsilon}\, k \le |\kappa_q|$, we obtain $|u_{1n}| \le C \varepsilon^{-25/4} k^{-1/2} n^{-3}$ and $|u_{1n}'| \le C \varepsilon^{-6} k^{1/2} n^{-3}$. Also $\sum_{n \notin \mathcal{N}_0} |g_{q, n}|^2 \le C \varepsilon^{-12} \sum_{n > N/2} n^{-6} \le C \varepsilon^{-12} N^{-5} \le C \varepsilon^{18} \le C \varepsilon^2$.

Now let $c \in \mathbb{C}^{2N}$ satisfy $\|c\|_{\ell^2} = 1$. By Lemma 2.3(2), $\|\psi_c\|_{L^2(\Omega_0)} \le \sqrt{3/(4 k \gamma)}$. For $n \in \mathbb{N} \setminus \mathcal{N}_0$ with $n \le N$, we have $\sqrt{3k/(4W)} \le |k_n(E)| < 2k$ (as $|z^2 - \zeta_n^2| \le k^2 + \gamma^2 + \zeta_n^2 < 4k^2$) and $|c_{1n}| + |(\mathcal{S}(E)c)_{1n}| \le 3$, so by (17),
$$
\sum_{n \in \mathbb{N} \setminus \mathcal{N}_0,\, n \le N} \bigl|u_{1n} f_{c, 1n}'(0) - u_{1n}' f_{c, 1n}(0)\bigr| \le C \sum_{n > N/2} \bigl(\varepsilon^{-25/4} + (kW)^{1/4} \varepsilon^{-6}\bigr) n^{-3} \le C N^{-7/4} \varepsilon^{-25/4} \le C \varepsilon^{17/4} \le C \varepsilon,
$$
using $\sum_{n > N/2} n^{-3} \le \int_{N/2 - 1}^\infty t^{-3}\, dt \le 8 N^{-2}$. For $n > N$, $|\mu_n(E)|^2 = |\zeta_n^2 - z^2| \le \zeta_n^2 + k^2 + \gamma^2 < 4\zeta_n^2$, so $0 < \operatorname{Re}\mu_n(E) \le |\mu_n(E)| < 2\zeta_n$. From $\operatorname{Im}(\mu_n(E)^2) = -2k\gamma$ we get $-\operatorname{Im}\mu_n(E) = k\gamma / \operatorname{Re}\mu_n(E) > k\gamma / (2\zeta_n)$, so (20) implies $|f_{c, 1n}(0)| \le \sqrt{3\zeta_n / (k\gamma)}$ and $|f_{c, 1n}'(0)| = |\mu_n(E)| |f_{c, 1n}(0)| \le 2\zeta_n \sqrt{3\zeta_n / (k\gamma)}$. Since $k < \zeta_n = n\pi/W$ and $\gamma = \varepsilon/W$,
$$
\sum_{n=N+1}^{\infty} \bigl|u_{1n} f_{c, 1n}'(0) - u_{1n}' f_{c, 1n}(0)\bigr| \le C \varepsilon^{-25/4} \sum_{n=N+1}^{\infty} k^{-1} \gamma^{-1/2} \zeta_n^{3/2} n^{-3} \le C N^{-1} \varepsilon^{-27/4} \sum_{n=N+1}^{\infty} n^{-3/2} \le C N^{-3/2} \varepsilon^{-27/4} \le C \varepsilon^{9/4} \le C \varepsilon,
$$
using $\sum_{n > N} n^{-3/2} \le \int_N^\infty t^{-3/2}\, dt = 2 N^{-1/2}$ and $N^{-3/2} \le \varepsilon^9$. Taking the supremum over $\|c\|_{\ell^2} = 1$ in (19) yields $\|\mathcal{S}(E) a - b\|_{\ell^2} \le C\varepsilon$. Setting $\tilde v_{1, q} := (v_q, 0)^T \in \mathbb{C}^{2N}$, we have $\|a - \tilde v_{1, q}\|_{\ell^2} \le C\varepsilon$, and since $\|\mathcal{S}(E)\|_{\mathrm{op}} \le 2$,
$$
\|\mathcal{S}(E) \tilde v_{1, q}\|_{\ell^2} \le \|\mathcal{S}(E) a - b\|_{\ell^2} + 2 \|a - \tilde v_{1, q}\|_{\ell^2} + \|b\|_{\ell^2} \le C\varepsilon.
$$
Repeating the identical calculation for lead $2$ with $u(x, y) := \kappa_q^{-1/2} \psi_x(1 - x) \chi(y - y_{2, 0} - s_q(1 - x)) e^{i\kappa_q(1 - x) + i p_q(y - y_{2, 0})}$ (supported in $[1 - d, 1] \times [0.30, 0.80]$, where $\partial_\xi = +\partial_x$ at $x = 1$) gives $\|\mathcal{S}(E) \tilde v_{2, q}\|_{\ell^2} \le C\varepsilon$ for $\tilde v_{2, q} := (0, v_q)^T$.

Finally, $|\mathcal{Q}| = 2 \lfloor (1 - \varepsilon) kW / (2\pi) \rfloor + 1$ satisfies $(1 - 2\varepsilon) N \le (1 - \varepsilon) N - 1 \le |\mathcal{Q}| \le kW/\pi + 1 \le 2N$, and $\|v_q\|_{\ell^2}^2 \ge \|\chi\|_{L^2}^2 - \sum_{n \notin \mathcal{N}_0} |g_{q, n}|^2 \ge 1 - 2\varepsilon - C\varepsilon^2$. By Lemma 5.1(1), $Q_1 := \sum_{q \in \mathcal{Q}} v_q v_q^\dagger$ satisfies $0 \le Q_1 \le I_N$ and $\operatorname{Tr}(Q_1) \ge (1 - C\varepsilon) N$. Putting $Q := \operatorname{diag}(Q_1, Q_1) \le I_{2N}$ and using $\mathcal{S}(E)^\dagger \mathcal{S}(E) \le 4 I_{2N}$,
$$
\|\mathcal{S}(E)\|_{\mathrm{HS}}^2 = \operatorname{Tr}\bigl(\mathcal{S}(E)^\dagger \mathcal{S}(E) Q\bigr) + \operatorname{Tr}\bigl(\mathcal{S}(E)^\dagger \mathcal{S}(E)(I_{2N} - Q)\bigr) \le 2 |\mathcal{Q}| (C\varepsilon)^2 + 4\bigl(2N - 2\operatorname{Tr}(Q_1)\bigr) \le C N \varepsilon.
$$
Substituting $(2N)^{-1} \|\mathcal{S}(E)\|_{\mathrm{HS}}^2 \le C\varepsilon$ into (44) gives (9). In the Task's scaling, $N_K \ge \frac{1}{2} K^\alpha$ and $W_K \le \frac{3\pi}{2} K^{\alpha - 1}$ (for $K \ge 1$), and $\operatorname{Tr}(I_{2N_K} - \bar S_K \bar S_K^\dagger) = 2 N_K - \|\bar S_K\|_{\mathrm{HS}}^2$, yielding the final assertion. $\square$

---

## 7. Proofs of Theorem 2 and Corollary 2: the classical small-hole limit

This section is the only part of the paper that invokes an external theorem, namely the anisotropic Banach-space framework of Demers and Zhang [6] for the periodic Lorentz gas (allowing infinite horizon).

### 7.1. The four-disk Lorentz gas and setup from [6]

Quotienting the unfolded table $\mathbb{R}^2 \setminus \operatorname{int}(\mathcal{O})$ by $(2\mathbb{Z})^2$ and rescaling by $\frac{1}{2}$ produces the periodic Lorentz gas table $Q$ on $\mathbb{T}^2 = \mathbb{R}^2 / \mathbb{Z}^2$ with four pairwise disjoint closed circular scatterers $\Gamma_{p, q} := \overline{B_{0.15}((p + \frac{1}{2})/2,\, (q + \frac{1}{2})/2)}$ for $(p, q) \in \{0, 1\}^2$. Each $\partial\Gamma_{p, q}$ is $C^\infty$ of arclength $0.3\pi$ and constant curvature $\mathcal{K} = 1/0.15 = 20/3$, and distinct scatterers (and distinct lifts in $\mathbb{R}^2$) have centers at distance at least $1/2$, so $\tau_{\min}(Q) = 0.5 - 0.3 = 0.2$. Set $\tau_* := 1/20$, $\mathcal{K}_* := 1/10$, and $E_* := E_{\max}(Q) \in (0, \infty)$. Then $\tau_{\min}(Q) \ge \tau_*$ and $\mathcal{K}_* \le \mathcal{K}_{\min}(Q) = \mathcal{K}_{\max}(Q) \le \mathcal{K}_*^{-1}$, so $Q \in \mathcal{Q}_1(\tau_*, \mathcal{K}_*, E_*)$ and its billiard map $T_{\mathrm{L}}$ belongs to $\mathcal{F}_1(\tau_*, \mathcal{K}_*, E_*)$ [6, Sec. 2.3.A, p. 5].

Let $M = \bigsqcup_{(p, q) \in \{0, 1\}^2} I_{p, q} \times [-\pi/2, \pi/2]$ ($\ell(I_{p, q}) = 0.3\pi$) be the collision phase space in the canonical coordinates $(r, \phi)$ of [6, Sec. 2.2, p. 3], where $r$ is clockwise arclength on $\partial\Gamma_{p, q}$ and $\phi$ is the angle of the outgoing ray measured clockwise from the unit normal pointing into the table. Relating $(r, \phi)$ to the unscaled counterclockwise coordinates $(\alpha, \theta)$ on $\partial B_R(c_{p, q})$ (from Section 4) by $\alpha = -2r$ and $\theta = -\phi$, we have $d\phi / dr = 2\, d\theta / d\alpha$. The normalized smooth $T_{\mathrm{L}}$-invariant probability measure on $M$ is
$$
d\mu_M := \frac{1}{2.4\pi} \cos\phi\, dr\, d\phi = \frac{1}{4.8\pi}\, d\alpha\, d(\sin\theta).
$$
Let $\mathcal{I}(r, \phi) := (r, -\phi)$ be the time-reversal involution; it is a Euclidean isometry of $M$ satisfying $T_{\mathrm{L}} \circ \mathcal{I} = \mathcal{I} \circ T_{\mathrm{L}}^{-1}$ wherever $T_{\mathrm{L}}^{-1}$ is defined.

By [6, Thm. 2.5, p. 5] and [6, Sec. 6.1, pp. 29–30], $\mathcal{F}_1(\tau_*, \mathcal{K}_*, E_*)$ satisfies (H1)–(H5) of [6, Sec. 3.1] with $\varsigma_0 = 1/6$ and cones (since $\mathcal{K}_*^{-1} + \tau_*^{-1} = 10 + 20 = 30$)
$$
C^s(z) = \bigl\{(dr, d\phi) : -30 \le d\phi/dr \le -\tfrac{1}{10}\bigr\}, \qquad C^u(z) = \bigl\{(dr, d\phi) : \tfrac{1}{10} \le d\phi/dr \le 30\bigr\}.
$$
(Checking the sign convention: along any smooth curve with $d\phi/dr \in [\frac{1}{10}, 30]$, in unscaled coordinates $\theta' = \frac{1}{2} d\phi/dr \in [\frac{1}{20}, 15]$ and $\beta' = \frac{10}{3} + \theta' \in [\frac{203}{60}, \frac{55}{3}] \subset [\frac{10}{3}, 20]$; at a non-grazing next disk collision after unscaled flight time $\tau \ge 0.4$, the identity (31) gives $J_- = \cos\theta_- + \tau \beta_-' \ge \frac{4}{3}$, $|d\alpha_- / d\alpha_+| = \cos\theta_+ / J_- \le \frac{3}{4}$, and $\theta_+' = \frac{10}{3} + \beta_-' \cos\theta_+ / J_- \in [\frac{10}{3}, \frac{35}{6}]$, so $d\phi_+/dr_+ = 2\theta_+' \in [\frac{20}{3}, \frac{35}{3}] \subset [\frac{1}{10}, 30]$, confirming $DT_{\mathrm{L}}(C^u) \subset C^u$.)

Recall the fixed objects from [6, Sec. 3.1–3.3, pp. 8–11; Sec. 6.1, p. 29] (with subscript $\mathrm{DZ}$ to avoid symbol clashes): an integer $k_{\mathrm{DZ}} \in \mathbb{N}$ defining the open homogeneity strips $H_k = \{(r, \phi) : \pi/2 - k^{-2} < \phi < \pi/2 - (k+1)^{-2}\}$ for $k \ge k_{\mathrm{DZ}}$ (note [6, (3.1)] prints $(k+1)^2$ for $(k+1)^{-2}$), $H_{-k} = \mathcal{I}(H_k)$, and $H_0 = \{(r, \phi) : |\phi| < \pi/2 - k_{\mathrm{DZ}}^{-2}\}$; a curvature bound $B_{\mathrm{DZ}} \ge 0$ and a length cap $\delta_{\mathrm{DZ}} > 0$ such that $\mathcal{W}^s$ is the set of all $C^2$ curves $S \subset M$ lying in a single homogeneity strip $H_k$ (and a single component of $M$) with tangent vectors in $C^s$, $|d^2\phi_S / dr^2| \le B_{\mathrm{DZ}}$, and arclength $|S| \le \delta_{\mathrm{DZ}}$; and exponents $0 < p_{\mathrm{DZ}} \le \frac{1}{3}$, $0 < q_{\mathrm{DZ}} < p_{\mathrm{DZ}}$, $0 < \alpha_{\mathrm{DZ}} < 1 - \varsigma_0 = \frac{5}{6}$, $0 < \beta_{\mathrm{DZ}} \le \min\{\alpha_{\mathrm{DZ}}, p_{\mathrm{DZ}} - q_{\mathrm{DZ}}\} < \frac{1}{3}$, and $\varepsilon_0 \in (0, \delta_{\mathrm{DZ}})$ defining the weak and strong Banach spaces $(\mathcal{B}_w, |\cdot|_w)$ and $(\mathcal{B}, \|\cdot\|_{\mathcal{B}})$ as completions of $C^1(M)$ via [6, (3.11)–(3.13), p. 11].

We record three elementary consequences of these definitions (with constants depending only on the fixed table $Q$ and the fixed parameters of [6]):
- *Norm comparison:* For any $S \in \mathcal{W}^s$ and $\psi \in C^{p_{\mathrm{DZ}}}(S)$, $|\psi|_{S, \alpha_{\mathrm{DZ}}, q_{\mathrm{DZ}}} = |S|^{\alpha_{\mathrm{DZ}}} |\psi|_{C^{q_{\mathrm{DZ}}}(S)} \le \delta_{\mathrm{DZ}}^{\alpha_{\mathrm{DZ}}} \max(1, \delta_{\mathrm{DZ}}^{p_{\mathrm{DZ}} - q_{\mathrm{DZ}}}) |\psi|_{C^{p_{\mathrm{DZ}}}(S)}$, so $|h|_w \le C_{\mathrm{DZ}} \|h\|_s \le C_{\mathrm{DZ}} \|h\|_{\mathcal{B}}$ for all $h \in \mathcal{B}$ (cf. [6, Sec. 3.6(ii), p. 17]).
- *$C^1$ embedding:* For any $h \in C^1(M)$, [6, (3.12)] gives $\|h\|_s \le \delta_{\mathrm{DZ}}^{1 - \alpha_{\mathrm{DZ}}} \|h\|_\infty$. In [6, (3.13)], if $S_1, S_2 \in \mathcal{W}^s$ lie in the same component and strip with $d_{\mathcal{W}^s}(S_1, S_2) \le \rho \le \varepsilon_0$, $|\psi_i|_{C^{p_{\mathrm{DZ}}}(S_i)} \le 1$, and $d_{q_{\mathrm{DZ}}}(\psi_1, \psi_2) \le \rho$, then using $dm_{S_i} = \sqrt{1 + (\phi_{S_i}')^2}\, dr \le 31\, dr$ and $|\sqrt{1 + a^2} - \sqrt{1 + b^2}| \le |a - b|$, the unmatched part $I_{S_1} \triangle I_{S_2}$ contributes at most $31 \|h\|_\infty \rho$ and the overlap $I_{S_1} \cap I_{S_2}$ (of length at most $\delta_{\mathrm{DZ}}$) contributes at most $\delta_{\mathrm{DZ}}(31 \|\partial_\phi h\|_\infty + 32 \|h\|_\infty)\rho$. Dividing by $\rho^{\beta_{\mathrm{DZ}}}$ yields $\|h\|_{\mathcal{B}} \le C_{\mathrm{DZ}} (\|h\|_\infty + \|\partial_\phi h\|_\infty)$.
- *Spectral gap:* By [6, Thm. 2.5, p. 5], [6, Thm. 2.2(i), (iii), p. 4], and [6, Sec. 2.3.A, p. 5] (with the definition on p. 3), the transfer operator $\mathcal{L}_{T_{\mathrm{L}}}$ is bounded and quasi-compact on $\mathcal{B}$ with spectral radius $1$, essential spectral radius at most $\sigma < 1$, no Jordan blocks on the unit circle, and a spectral gap. Since $T_{\mathrm{L}}$ preserves $\mu_M$ ($J_{\mu_M} T_{\mathrm{L}} = 1$), the nonzero constant function $1 \in C^1(M) \subset \mathcal{B}$ satisfies $\mathcal{L}_{T_{\mathrm{L}}} 1 = 1$, so $1$ is the unique eigenvalue of modulus $1$ (algebraically simple), and the remainder of the spectrum lies in a closed disk of radius $\theta_1 < 1$. Letting $\Pi_0$ be the Riesz projection onto $\mathbb{C} \cdot 1$ and fixing $\theta_0 \in (\theta_1, 1)$, Gelfand's spectral radius formula gives $\|\mathcal{L}_{T_{\mathrm{L}}}^n h - \Pi_0 h\|_{\mathcal{B}} \le C_{\mathrm{gap}} \theta_0^n \|h\|_{\mathcal{B}}$ for all $h \in \mathcal{B}$ and $n \ge 0$. For $h \in C^1(M)$, writing $\Pi_0 h = \lambda \cdot 1$ and applying [6, Lemma 3.4, p. 15] (with $n = 0$ and $\psi \equiv 1$) gives $|\int_M h\, d\mu_M - \lambda| = |(\mathcal{L}_{T_{\mathrm{L}}}^n h - \lambda \cdot 1)(1)| \le C |\mathcal{L}_{T_{\mathrm{L}}}^n h - \Pi_0 h|_w \to 0$, so $\lambda = \int_M h\, d\mu_M$. Hence whenever $h \in C^1(M)$ satisfies $\int_M h\, d\mu_M = 1$,
$$
\bigl|\mathcal{L}_{T_{\mathrm{L}}}^n h - 1\bigr|_w \le C_{\mathrm{DZ}}' \theta_0^n \bigl(\|h\|_\infty + \|\partial_\phi h\|_\infty\bigr) \qquad \forall n \ge 0. \tag{46}
$$

For $W \in (0, 0.1]$, lift the two holes to $\mathbb{R}^2$ as $\widehat J_1 := \Pi^{-1}(\{0\} \times J_1)$ and $\widehat J_2 := \Pi^{-1}(\{1\} \times J_2)$, and put $\widehat J := \widehat J_1 \cup \widehat J_2$ (both $(2\mathbb{Z})^2$-periodic). For $z \in M$ with $|\phi| < \pi/2$, let $\tau_{\mathrm{un}}(z) \in [0.4, \infty]$ be the unscaled first-collision time of the lifted outgoing ray $x_0(z) + \tau v_0(z)$ with $\mathcal{O} \setminus \overline{B_R(c_0)}$ (where $x_0(z) \in \partial B_R(c_0)$). Define $\widetilde H \subset M$ as the Borel set of $z \in M$ with $|\phi| < \pi/2$ such that $x_0(z) + \tau v_0(z) \in \widehat J$ for some $\tau \in (0, \tau_{\mathrm{un}}(z))$.

### 7.2. Three lemmas: single-curve hole measure, initial densities, and exit envelopes

**Lemma 7.1 (Hole measure along an unstable curve).** *There exists a constant $C_H > 0$ (depending only on $\delta_{\mathrm{DZ}}$) such that for every $W \in (0, 0.1]$ and every $S \in \mathcal{W}^s$, setting $V := \mathcal{I}(S)$,*
$$
m_V(V \cap \widetilde H) \le C_H\, W \ln(1/W), \tag{47}
$$
*where $m_V$ denotes arclength measure on $V$.*

*Proof.* Write $V = \{(r, \phi_V(r)) : r \in I_V\}$ with $|I_V| \le |V| \le \delta_{\mathrm{DZ}}$ and $\phi_V'(r) \in [\frac{1}{10}, 30]$. In unscaled coordinates $\alpha = -2r \in \tilde I_V$ (an interval of length at most $2\delta_{\mathrm{DZ}}$) on a lifted disk $\partial B_R(c_{n_1, n_2})$, we have $dm_V = \sqrt{1 + (\phi_V')^2}\, dr \le \frac{31}{2}\, d\alpha$, $\theta(\alpha) = -\phi_V(-\alpha/2)$, and $\beta(\alpha) = \alpha/R + \theta(\alpha)$ with $\beta'(\alpha) \in [\frac{10}{3}, 20]$. Thus $\beta$ is strictly increasing and $\beta(\tilde I_V)$ has length at most $40\delta_{\mathrm{DZ}}$.

Put $T_1 := \lceil 1/W \rceil \ge 10$. Suppose $\alpha \in \tilde I_V$ corresponds to a point of $V \cap \widetilde H$, so its outgoing ray $x(\alpha) + \tau v(\alpha)$ meets $\{a\} \times r_q(J_l)$ (for some $a, q \in \mathbb{Z}$, $l = 1$ if $a$ even and $l = 2$ if $a$ odd) at a point $(a, Y)$ with $\tau \in (0, \tau_{\mathrm{un}})$, meaning the open segment $(x(\alpha), (a, Y))$ is disjoint from $\mathcal{O}$. Set $D_\infty := \max(|a - x_1(\alpha)|, |Y - x_2(\alpha)|)$.

If $D_\infty > T_1 + 2$, then $D_\infty > 12 \ge 3$, so (24) gives $\operatorname{dist}(\beta(\alpha), \frac{\pi}{4}\mathbb{Z}) < 0.4 / T_1 \le 0.4 W$. Since $\beta(\tilde I_V)$ has length at most $40\delta_{\mathrm{DZ}}$, it meets at most $\lceil 160\delta_{\mathrm{DZ}}/\pi \rceil + 2$ intervals of radius $0.4 W$ centered on $\frac{\pi}{4}\mathbb{Z}$; as $\beta' \ge 10/3$, the $\alpha$-measure of such points is at most $C W$.

Suppose now that $D_\infty \le T_1 + 2$. Put $u := a - n_1 \in \mathbb{Z}$, $w := q - n_2 \in \mathbb{Z}$, and $m := \max(|u|, |w|)$. Since $x_1(\alpha) - n_1, x_2(\alpha) - n_2 \in [0.2, 0.8]$ and $Y - q \in (0, 1)$, we have $|(a - x_1(\alpha)) - u| \le 0.8$ and $|(Y - x_2(\alpha)) - w| \le 0.8$, so $m - 0.8 \le D_\infty \le m + 0.8$ and hence $m \le T_1 + 2$. For each $m \in \{0, \dots, T_1 + 2\}$, at most $49$ pairs $(u, w)$ with $\max(|u|, |w|) = m$ can occur: this is immediate for $m \le 3$ (as $(2m + 1)^2 \le 49$), and for $m \ge 4$ we have $D_\infty \ge 3.2 > 3$, so the second bound in (24) forces $|u| \le 1$, $|w| \le 1$, or $||u| - |w|| \le 2$ (since $1.2 + 1.6 = 2.8 < 3$), leaving at most $2 \cdot (3 + 6) + 2 \cdot (3 + 6) = 36$ pairs.

Fix one such pair $(a, q)$. Since $x_1(\alpha) \in [n_1 + 0.2, n_1 + 0.8]$, the sign $\sigma_a := \operatorname{sgn}(a - x_1(\alpha)) \in \{-1, +1\}$ is independent of $\alpha$. The set $\{\alpha \in \tilde I_V : \sigma_a \cos\beta(\alpha) > 0\}$ is a union of at most $N_\beta := \lceil 20\delta_{\mathrm{DZ}}/\pi \rceil + 2$ intervals (as $\beta$ is strictly increasing of range at most $40\delta_{\mathrm{DZ}}$). On each such interval, $Y(\alpha) := x_2(\alpha) + \tau(\alpha) \sin\beta(\alpha)$ (with $\tau(\alpha) := (a - x_1(\alpha))/\cos\beta(\alpha) > 0$) satisfies $|Y'(\alpha)| = (\cos\theta(\alpha) + \tau(\alpha)\beta'(\alpha))/|\cos\beta(\alpha)| \ge \frac{10}{3}\tau(\alpha)$ by the calculation giving (32), so $Y$ is strictly monotone. Whenever $Y(\alpha) \in r_q(J_l)$, we have $\tau(\alpha) \ge \max(0.2, D_\infty) \ge \max(0.2, m - 0.8) \ge (m + 1)/10$, so $|Y'(\alpha)| \ge (m + 1)/3$. Since $r_q(J_l)$ has length $W$, each interval contributes $\alpha$-measure at most $3W / (m + 1)$. Summing over the at most $49$ pairs at each $m = 0, \dots, T_1 + 2$ yields
$$
m_V(V \cap \widetilde H) \le \frac{31}{2} \left( C W + 147 N_\beta W \sum_{m=0}^{T_1 + 2} \frac{1}{m + 1} \right) \le C_H\, W \ln(1/W),
$$
since $\sum_{m=0}^{T_1 + 2} (m + 1)^{-1} \le 1 + \ln(T_1 + 3) \le 3 \ln(1/W)$ for $W \in (0, 0.1]$ (as $\ln(1/W) \ge \ln 10 > 2$ and $T_1 + 3 \le 1/W + 4 \le 1.4/W$). $\square$

**Lemma 7.2 (Smoothed pushed-forward entry densities and early-escape bound).** *Fix $\varepsilon \in (0, 1/4)$. There exist $W_0(\varepsilon) \in (0, 0.1]$ and $C_\varepsilon > 0$ such that for every $W \in (0, W_0(\varepsilon)]$ and each $i \in \{1, 2\}$, there exist a smooth weight $w_i \in C_c^\infty(\mathcal{H}_i; [0, 1])$ with $Z_i := \int_{\mathcal{H}_i} w_i\, d\mu \ge 2W(1 - \varepsilon)$, a smooth injection $\Phi_i$ defined on a neighborhood of $\operatorname{supp} w_i$ into $\operatorname{int}(M)$ mapping each $z \in \operatorname{supp} w_i$ (lifted to $\{0\} \times J_1$ for $i = 1$ and $\{1\} \times J_2$ for $i = 2$) to its first disk collision without hitting $\widehat J$ on the open initial segment, and a nonnegative density $\hat h_i \in C^\infty(M)$ (supported in $\operatorname{int}(M)$ away from $r \equiv 0 \pmod{0.3\pi}$ and $\phi = \pm \pi/2$) with $\int_M \hat h_i\, d\mu_M = 1$ such that:*
1. *For every bounded Borel function $g : M \to \mathbb{R}$, $\int_M \hat h_i g\, d\mu_M = Z_i^{-1} \int_{\mathcal{H}_i} w_i(z)\, g(\Phi_i(z))\, d\mu(z)$.*
2. *$\|\hat h_i\|_\infty \le C_\varepsilon W^{-1}$ and $\|\hat h_i\|_\infty + \|\partial_\phi \hat h_i\|_\infty \le C_\varepsilon W^{-2}$.*
3. *For every integer $j \ge 0$, $\int_M \hat h_i\, \mathbf{1}_{T_{\mathrm{L}}^{-j}(\widetilde H)}\, d\mu_M \le C_\varepsilon W^{1/2} \ln(1/W)$.*

*Proof.* Fix $i \in \{1, 2\}$. Put $p_1 := (0, 0.4)$ and $p_2 := (1, 0.55)$, and parametrize $\mathcal{H}_i$ by $(y, \tilde\sigma) \in J_i \times (-1, 1)$ with $d\mu = dy\, d\tilde\sigma$ and initial velocity $v_i(\tilde\sigma) := (\varsigma_i \sqrt{1 - \tilde\sigma^2}, \tilde\sigma) = (\cos\beta_i(\tilde\sigma), \sin\beta_i(\tilde\sigma))$, where $\varsigma_1 := +1$ and $\varsigma_2 := -1$ (so $\tilde\sigma = \sigma$ for $i = 1$ and $\tilde\sigma = -\sigma$ for $i = 2$).

Choose $\eta := \varepsilon / 32$, and remove from $(-1, 1)$ the open $\eta$-neighborhoods of $\{-1, -1/\sqrt{2}, 0, 1/\sqrt{2}, 1\}$ (total measure at most $8\eta = \varepsilon/4$) to get a compact set $K_i^{(0)}$. For $\tilde\sigma \in K_i^{(0)}$, $|\sin\beta_i(\tilde\sigma) - \sin(m\pi/4)| \ge \eta$ for all $m \in \mathbb{Z}$, so $\operatorname{dist}(\beta_i(\tilde\sigma), \frac{\pi}{4}\mathbb{Z}) \ge \eta$. By (24), every ray $p_i + \tau v_i(\tilde\sigma)$ ($\tilde\sigma \in K_i^{(0)}$) hits $\mathcal{O}$ before $\max(\tau |v_{i, x}|, \tau |v_{i, y}|)$ reaches $T_0 := \lceil 0.4/\eta \rceil + 3$, hence at some $\tau \le \sqrt{2}\, T_0$. Within distance $\sqrt{2}\, T_0 + 1$ of $p_i$ there are only finitely many disks $\overline{B_R(c_{n_1, n_2})}$ (each having at most two tangent rays from $p_i$) and finitely many lifted hole centers $(a, r_q(y_{l, *})) \neq p_i$ (each determining at most one ray from $p_i$). Removing small open intervals around these finitely many values of $\tilde\sigma$ (total measure at most $\varepsilon/8$) yields a finite union of closed intervals $K_i^{(1)}$.

On each connected component of $K_i^{(1)}$, the ray from $p_i$ hits a single lifted disk $\partial B_R(c)$ strictly non-tangentially at a smooth time $\tau(\tilde\sigma) \in [0.2, \sqrt{2}\, T_0]$ and smooth lifted CCW arclength $\alpha(\tilde\sigma)$. Differentiating $x(\alpha) = p_i + \tau v_i(\beta_i)$ and dotting with $v_i^\perp$ gives $-\cos\theta\, d\alpha = \tau\, d\beta_i$, so $|d\alpha/d\tilde\sigma| > 0$, and from $\theta \equiv \alpha/R - \beta_i + \pi \pmod{2\pi}$ we obtain $d\theta/d\alpha = \frac{1}{R} + \frac{\cos\theta}{\tau} \in [\frac{10}{3}, \frac{25}{3}]$. In the rescaled coordinates $(r, \phi) = (-\alpha/2, -\theta)$ on $M$, this gives $d\phi/dr = 2\, d\theta/d\alpha \in [\frac{20}{3}, \frac{50}{3}] \subset [\frac{1}{10}, 30]$ and $|d\phi/d\tilde\sigma| > 0$. By compactness of $K_i^{(1)}$, $\sup_{K_i^{(1)}} |\phi| < \pi/2$, so the image meets only finitely many homogeneity-strip boundaries $\partial H_k$, and by strict monotonicity of $r$ and $\phi$ on each component, only finitely many $\tilde\sigma \in K_i^{(1)}$ satisfy $\phi(\tilde\sigma) \in \bigcup_k \partial H_k$ or $r(\tilde\sigma) \equiv 0 \pmod{0.3\pi}$. Removing small open intervals around these finitely many points (total measure at most $\varepsilon/8$) and discarding any degenerate singletons gives a finite disjoint union of nondegenerate closed intervals $K_i = \bigsqcup_{a=1}^{A_i} I_a$ of total measure at least $2 - \varepsilon/2$.

By compactness of $K_i$ and the implicit function theorem, there exist $\delta_i \in (0, 0.05]$ and $d_i > 0$ such that on $[y_{i, *} - \delta_i, y_{i, *} + \delta_i] \times I_a$ (for each $a$), the first-disk-collision map $\Phi_i(y, \tilde\sigma) = (r, \phi)$ is $C^\infty$ (hitting the same lifted disk non-tangentially), lies in a single component $I_{p_a, q_a}$ and a single open strip $H_{k_a}$ at distance at least $d_i$ from $\partial H_{k_a}$ and from $r \in \{0, 0.3\pi\}$, and for every intermediate crossing $(a', Y)$ of the open initial segment with $a' \in \mathbb{Z}$ (note $a' \neq p_{i, x}$ since $|v_{i, x}| > 0$), we have $|\Pi_1(Y) - y_{l, *}| \ge 2\delta_i$. Thus for $W \le 2\delta_i$, no open initial segment meets $\widehat J$. Consequently, $\Phi_i$ is globally injective on $J_i \times K_i$: given $\Phi_i(y, \tilde\sigma) \in M$, tracing the time-reversed straight ray in $\mathbb{R}^2/(2\mathbb{Z})^2$ backward from the disk, its first intersection with $\widehat J$ is uniquely $(p_{i, x}, y)$ (with velocity $-v_i(\tilde\sigma)$). By the exact same chord-length generating-function calculation as in Lemma 3.1(1), $\Phi_i$ has Jacobian determinant $|\det \partial(\alpha, \sin\theta)/\partial(y, \tilde\sigma)| = 1$, so it is a local (hence global) $C^\infty$ diffeomorphism onto its image and pulls back $4.8\pi\, d\mu_M$ to $dy\, d\tilde\sigma$.

Choose $\zeta_i \in C_c^\infty(\operatorname{int}(K_i); [0, 1])$ with $\int_{K_i} \zeta_i\, d\tilde\sigma \ge 2 - \varepsilon$ (independent of $W$). For $W \le W_0(\varepsilon)$ (chosen below with $W_0(\varepsilon) \le \min(0.1, 2\delta_i)$), set $\eta_W(y) := \varrho(\frac{y - y_{i, 0}}{\varepsilon W / 4}) \varrho(\frac{y_{i, 0} + W - y}{\varepsilon W / 4}) \in C_c^\infty(J_i; [0, 1])$, so $\int_{J_i} \eta_W\, dy \ge (1 - \varepsilon/2) W$ and $\|\eta_W'\|_\infty \le 4 C_1^\chi (\varepsilon W)^{-1}$. Put $w_i(y, \tilde\sigma) := \eta_W(y) \zeta_i(\tilde\sigma)$; then $Z_i = \int w_i\, d\mu \ge (1 - \varepsilon/2)(2 - \varepsilon) W \ge 2W(1 - \varepsilon) \ge \frac{3}{2} W$. Define $\hat h_i := \frac{4.8\pi}{Z_i} (w_i \circ \Phi_i^{-1})$ on $\Phi_i(J_i \times \operatorname{int}(K_i))$ and $0$ elsewhere. Then $\hat h_i \in C^\infty(M)$, change of variables gives (1) (and $\int_M \hat h_i\, d\mu_M = 1$), and since $\|D(\Phi_i^{-1})\|_\infty$ is bounded uniformly on $\Phi_i([y_{i, *} - \delta_i, y_{i, *} + \delta_i] \times K_i)$ independently of $W$, we obtain (2).

For (3), fix $a \in \{1, \dots, A_i\}$. The central curve $\Phi_i(\{y_{i, *}\} \times I_a)$ is a smooth graph $r \mapsto (r, \phi_a(r))$ on $[r_a^-, r_a^+] \subset (0, 0.3\pi)$ with $\phi_a'(r) \in [\frac{20}{3}, \frac{50}{3}]$. Let $C_a \ge 1$ bound $\frac{1}{2}\max(\|\partial_y r\|_\infty, \|\partial_y \phi\|_\infty)$ on $[y_{i, *} - \delta_i, y_{i, *} + \delta_i] \times I_a$ and $\|\phi_a''\|_\infty$ on $[r_a^-, r_a^+]$. Partition $[r_a^- - C_a W, r_a^+ + C_a W]$ into $M_a \le \lceil 2 / W^{1/2} \rceil$ closed subintervals $J_{a, m}$ of length at most $W^{1/2}$ (for $C_a W \le 0.1$, since $r_a^+ - r_a^- + 2 C_a W < 0.3\pi + 0.2 < 2$). For each $m$, pick $r_m \in [r_a^-, r_a^+]$ closest to the midpoint of $J_{a, m}$ and set $s_m := \phi_a'(r_m) \in [\frac{20}{3}, \frac{50}{3}]$. For any $(y, \tilde\sigma) \in J_i \times I_a$ with $(r, \phi) = \Phi_i(y, \tilde\sigma)$ and $r \in J_{a, m}$, writing $(r_*, \phi_*) := \Phi_i(y_{i, *}, \tilde\sigma)$, we have $|r - r_*| \le C_a W$, $|\phi - \phi_*| \le C_a W$, and (assuming $C_a W \le W^{1/2}/2$) $|r - r_m| \le W^{1/2}$ and $|r_* - r_m| \le 2 W^{1/2}$. By Taylor's theorem, $|\phi_* - \phi_a(r_m) - s_m(r_* - r_m)| \le 2 C_a W$, so $|\phi - (\phi_a(r_m) + s_m(r - r_m))| \le C_a W + 2 C_a W + \frac{50}{3} C_a W \le 20 C_a W$. Thus $\Phi_i(J_i \times I_a) \subset \bigcup_{m=1}^{M_a} P_{a, m}$, where
$$
P_{a, m} := \bigl\{ (r, \phi_a(r_m) + s_m(r - r_m) + c) : r \in J_{a, m},\ |c| \le 20 C_a W \bigr\}.
$$
Choose $W_0(\varepsilon)$ small enough that for every $a$ and $W \le W_0(\varepsilon)$, $C_a W \le \min(0.1, d_i/2, W^{1/2}/2)$, $17 W^{1/2} \le \delta_{\mathrm{DZ}}$, and $17 W^{1/2} + 20 C_a W < d_i$. Then for each $|c| \le 20 C_a W$, the line segment $U_c := \{(r, \phi_a(r_m) + s_m(r - r_m) + c) : r \in J_{a, m}\}$ lies strictly inside $H_{k_a} \cap ((0, 0.3\pi) \times (-\pi/2, \pi/2))$, has length $|J_{a, m}| \sqrt{1 + s_m^2} \le 17 W^{1/2} \le \delta_{\mathrm{DZ}}$ (since $1 + (50/3)^2 = 2509/9 < 289 = 17^2$), slope $s_m \in [\frac{1}{10}, 30]$, and second derivative $0 \le B_{\mathrm{DZ}}$. Hence $S_c := \mathcal{I}(U_c) \in \mathcal{W}^s$.

Fix $j \ge 0$ and let $\mathcal{G}_j(S_c) \subset \mathcal{W}^s$ be the countable $j$-th generation of $T_{\mathrm{L}}^{-j}(S_c)$ from [6, Sec. 3.5, p. 12]. Note that for any $S \in \mathcal{W}^s$, the set of points on $V = \mathcal{I}(S)$ where $T_{\mathrm{L}}$ fails to be smooth or lands on $\bigcup_k \partial H_k$ is countable: $\tau_{\mathrm{un}} = \infty$ implies $\beta \in \frac{\pi}{4}\mathbb{Z}$ by (24) (finitely many points since $\beta' \ge 10/3$); for each of the countably many disks $B_R(c) \neq B_R(c_0)$, the signed distance $f_c(\alpha) := (c - x(\alpha)) \cdot v(\alpha)^\perp$ satisfies $f_c'(\alpha) = -(\cos\theta + \beta'(c - x) \cdot v) < 0$ wherever $(c - x) \cdot v > 0$, so its solutions to $f_c = \pm R$ are isolated and hence countable; and on the complement of these grazing and infinite-flight points (which is relatively open in $V$, hence has at most countably many connected components), $T_{\mathrm{L}}$ is smooth and $T_{\mathrm{L}}(V)$ has $d\phi/dr \ge 20/3 > 0$, meeting each horizontal line $\partial H_k$ at most once per component. By induction on $j$, $S_c \setminus \bigcup_{S' \in \mathcal{G}_j(S_c)} T_{\mathrm{L}}^j(S')$ is countable, hence $m_{S_c}$-null. Using $T_{\mathrm{L}}^j = \mathcal{I} \circ T_{\mathrm{L}}^{-j} \circ \mathcal{I}$, the isometry $\mathcal{I}$, change of variables along $T_{\mathrm{L}}^j : S' \to T_{\mathrm{L}}^j(S')$, Lemma 7.1, and [6, Lemma 3.2(b), p. 12],
$$
m_{U_c}\bigl(U_c \cap T_{\mathrm{L}}^{-j}(\widetilde H)\bigr) = \sum_{S' \in \mathcal{G}_j(S_c)} \int_{S' \cap \mathcal{I}(\widetilde H)} J_{S'} T_{\mathrm{L}}^j\, dm_{S'} \le \sum_{S' \in \mathcal{G}_j(S_c)} |J_{S'} T_{\mathrm{L}}^j|_{C^0(S')}\, m_{\mathcal{I}(S')}\bigl(\mathcal{I}(S') \cap \widetilde H\bigr) \le C_2 C_H\, W \ln(1/W).
$$
Since $d\mu_M \le (2.4\pi)^{-1} dr\, d\phi$ and $dr\, dc \le dm_{U_c}\, dc$, Tonelli's theorem gives $\mu_M(P_{a, m} \cap T_{\mathrm{L}}^{-j}(\widetilde H)) \le (2.4\pi)^{-1} (40 C_a W) C_2 C_H W \ln(1/W)$. Summing over $m = 1, \dots, M_a = O(W^{-1/2})$ and $a = 1, \dots, A_i$, and multiplying by $\|\hat h_i\|_\infty \le C_\varepsilon' W^{-1}$, gives (3). $\square$

For an integer $K_W \ge 0$, let $M_{\mathrm{reg}, K_W} \subset M$ be the open set of $z \in M$ such that for every $0 \le j \le K_W$, $T_{\mathrm{L}}^j(z)$ has $|\phi| < \pi/2$, finite free-flight time $\tau_{\mathrm{un}}(T_{\mathrm{L}}^j(z)) < \infty$, and a non-grazing next collision (so $\mu_M(M \setminus M_{\mathrm{reg}, K_W}) = 0$, as verified below). Define $A_2^{(K_W)} \subset M_{\mathrm{reg}, K_W}$ as the set of $z$ whose trajectory hits $\widehat J$ during at least one of the flights $j = 0, 1, \dots, K_W$ (from $T_{\mathrm{L}}^j(z)$ to $T_{\mathrm{L}}^{j+1}(z)$) and whose first such hit lies in $\widehat J_2$.

**Lemma 7.3 (Smoothed exit envelopes).** *For $W \in (0, 0.1]$, set $K_W := \lceil W^{-3/2} \rceil$, $T_{\max} := \lceil W^{-3} \rceil$, and $\delta := W^3$. There exist Borel functions $\psi_{K_W}^-, \psi_{K_W}^+ : M \to [0, 1]$ and a constant $C_E > 0$ (independent of $W$) such that:*
1. *$0 \le \psi_{K_W}^-(z) \le \mathbf{1}_{A_2^{(K_W)}}(z) \le \psi_{K_W}^+(z) \le 1$ for all $z \in M_{\mathrm{reg}, K_W}$ (hence $\mu_M$-a.e.).*
2. *$\psi_{K_W}^\pm \in C^{p_{\mathrm{DZ}}}(T_{\mathrm{L}}^{-(K_W + 1)} \mathcal{W}^s)$ with $|\psi_{K_W}^\pm|_\infty + H_{K_W + 1}^{p_{\mathrm{DZ}}}(\psi_{K_W}^\pm) \le C_E W^{-9}$.*
3. *$\int_M (\psi_{K_W}^+ - \psi_{K_W}^-)\, d\mu_M \le C_E W^{3/2}$.*

*Proof.* Since $W \le 0.1$, we have $\delta = W^3 \le 0.001 < W/4$ and $T_{\max} \ge 1000$. For $l \in \{1, 2\}$, define $\tilde\chi_l^-, \tilde\chi_l^+ \in C_c^\infty(0, 1)$ by
$$
\tilde\chi_l^-(y) := \varrho\left(\frac{y - y_{l, 0}}{\delta}\right) \varrho\left(\frac{y_{l, 0} + W - y}{\delta}\right), \qquad \tilde\chi_l^+(y) := \varrho\left(\frac{y - y_{l, 0} + \delta}{\delta}\right) \varrho\left(\frac{y_{l, 0} + W + \delta - y}{\delta}\right),
$$
and put $\chi_l^\pm(Y) := \tilde\chi_l^\pm(\Pi_1(Y))$. Since $\operatorname{supp}\tilde\chi_l^+ \subset (0.15, 0.80) \subset (0, 1)$ and $2\delta < W$, we have $\chi_l^\pm \in C^\infty(\mathbb{R})$, $0 \le \tilde\chi_l^- \le \mathbf{1}_{J_l} \le \tilde\chi_l^+ \le 1$, $|(\chi_l^\pm)'| \le C_1^\chi \delta^{-1}$, and $\{y \in (0, 1) : \tilde\chi_l^+(y) \neq \tilde\chi_l^-(y)\} \subset \{y : \operatorname{dist}(y, \partial J_l) < \delta\}$.

For $z \in M \setminus M_{\mathrm{reg}, K_W}$, set $\psi_{K_W}^\pm(z) := 0$. For $z \in M_{\mathrm{reg}, K_W}$, define $V_j^-(z), V_j(z), V_j^+(z) \in [0, 1]$ by backward recursion from $V_{K_W + 1}^- = V_{K_W + 1} = V_{K_W + 1}^+ := 0$. Given $j \in \{0, \dots, K_W\}$, lift the flight of $T_{\mathrm{L}}^j(z)$ to the segment from $q_0 \in \partial B_R(c_{n_1, n_2})$ to $q_1 \in \partial B_R(c_{m_1, m_2})$ in $\mathbb{R}^2$, and list the integers strictly between $q_{0, x}$ and $q_{1, x}$ in order along the segment as $a_1, \dots, a_s$ ($s = |m_1 - n_1|$), with crossing heights $y_{a_i} := q_{0, y} + \frac{a_i - q_{0, x}}{q_{1, x} - q_{0, x}}(q_{1, y} - q_{0, y})$. (This is independent of the choice of $(2\mathbb{Z})^2$-lift.) Put $F_{\mathrm{ev}}(u, v) := (1 - u) v$ and $F_{\mathrm{od}}(u, v) := u + (1 - u) v$ for $u, v \in [0, 1]$. Obtain $V_j(z)$ by starting from $v_s := V_{j+1}(z)$ and setting, for $i = s, s - 1, \dots, 1$, $v_{i-1} := F_{\mathrm{ev}}(\mathbf{1}_{J_1}(\Pi_1(y_{a_i})), v_i)$ if $a_i$ is even and $v_{i-1} := F_{\mathrm{od}}(\mathbf{1}_{J_2}(\Pi_1(y_{a_i})), v_i)$ if $a_i$ is odd, and putting $V_j(z) := v_0$; clearly $V_0(z) = \mathbf{1}_{A_2^{(K_W)}}(z)$. If $|c_{m_1, m_2} - c_{n_1, n_2}| > T_{\max}$, set $V_j^-(z) := 0$ and $V_j^+(z) := 1$. Otherwise, define $V_j^+(z)$ by the same recursion starting from $V_{j+1}^+(z)$ using $\chi_1^-(y_{a_i})$ for $a_i$ even and $\chi_2^+(y_{a_i})$ for $a_i$ odd, and define $V_j^-(z)$ starting from $V_{j+1}^-(z)$ using $\chi_1^+(y_{a_i})$ for $a_i$ even and $\chi_2^-(y_{a_i})$ for $a_i$ odd. Set $\psi_{K_W}^\pm(z) := V_0^\pm(z)$.

Since $F_{\mathrm{ev}}$ is decreasing in $u$ and increasing in $v$, while $F_{\mathrm{od}}$ is increasing in both $u$ and $v$, backward induction immediately gives $0 \le V_j^- \le V_j \le V_j^+ \le 1$, proving (1). Also $M_{\mathrm{reg}, K_W}$ is open and $\psi_{K_W}^\pm$ is $C^\infty$ on each connected component of $M_{\mathrm{reg}, K_W}$, hence Borel measurable on $M$.

For (2), let $U \in T_{\mathrm{L}}^{-(K_W + 1)} \mathcal{W}^s$ [6, Sec. 3.2, p. 10], so $T_{\mathrm{L}}^{K_W + 1}$ is smooth on $U$ and $T_{\mathrm{L}}^j(U) \in \mathcal{W}^s$ (in particular, contained in a single open homogeneity strip, hence $|\phi| < \pi/2$) for all $0 \le j \le K_W + 1$. Thus $U \subset M_{\mathrm{reg}, K_W}$, and for each $0 \le j \le K_W$, the lifted flight of $T_{\mathrm{L}}^j(U)$ connects a single fixed disk $\partial B_R(c_{n_1, n_2})$ to a single fixed disk $\partial B_R(c_{m_1, m_2})$ (so $s = |m_1 - n_1|$, the sequence $a_1, \dots, a_s$, and whether $|c_{m_1, m_2} - c_{n_1, n_2}| > T_{\max}$ are all constant on $U$). Moreover, applying $\mathcal{I}$ to $T_{\mathrm{L}}^{j+1}(U) \in \mathcal{W}^s$ gives an unstable curve with $d\phi/dr \in [\frac{1}{10}, 30]$ mapped by $T_{\mathrm{L}}$ onto $\mathcal{I}(T_{\mathrm{L}}^j(U))$; by the contraction $|d\alpha_-/d\alpha_+| \le \frac{3}{4}$ verified in Section 7.1, the lifted $r$-coordinates $\tilde r_j$ along $T_{\mathrm{L}}^j(U)$ satisfy $|\tilde r_{j+1}(z) - \tilde r_{j+1}(z')| \le \frac{3}{4} |\tilde r_j(z) - \tilde r_j(z')|$ for all $z, z' \in U$, hence $|\tilde r_j(z) - \tilde r_j(z')| \le (3/4)^j |\tilde r_0(z) - \tilde r_0(z')|$.

Note that for all $u, u', v, v' \in [0, 1]$, $|F_{\mathrm{ev}}(u, v) - F_{\mathrm{ev}}(u', v')| \le |u - u'| + |v - v'|$ and $|F_{\mathrm{od}}(u, v) - F_{\mathrm{od}}(u', v')| \le |u - u'| + |v - v'|$. On a flight $j$ with $|c_{m_1, m_2} - c_{n_1, n_2}| > T_{\max}$, $|V_j^\pm(z) - V_j^\pm(z')| = 0$. On a flight $j$ with $|c_{m_1, m_2} - c_{n_1, n_2}| \le T_{\max}$ and $s \ge 1$, we have $s \le T_{\max}$, and on the convex box $[n_1 + 0.2, n_1 + 0.8] \times [n_2 + 0.2, n_2 + 0.8] \times [m_1 + 0.2, m_1 + 0.8] \times [m_2 + 0.2, m_2 + 0.8]$ we have $|q_{1, x} - q_{0, x}| \ge 0.4$, $|q_{1, y} - q_{0, y}| \le T_{\max} + 0.6 \le 2 T_{\max}$, and $t_a := (a - q_{0, x})/(q_{1, x} - q_{0, x}) \in (0, 1)$ for each $a = a_i$. Hence $|\partial_{q_{0, x}} y_a| = (1 - t_a)|q_{1, y} - q_{0, y}|/|q_{1, x} - q_{0, x}| \le 5 T_{\max}$, $|\partial_{q_{1, x}} y_a| \le 5 T_{\max}$, and $|\partial_{q_{0, y}} y_a|, |\partial_{q_{1, y}} y_a| \le 1$. Since $|q_0(z) - q_0(z')| \le 2|\tilde r_j(z) - \tilde r_j(z')|$ and $|q_1(z) - q_1(z')| \le 2|\tilde r_{j+1}(z) - \tilde r_{j+1}(z')| \le \frac{3}{2}|\tilde r_j(z) - \tilde r_j(z')|$, we get $|y_{a_i}(z) - y_{a_i}(z')| \le (5 T_{\max} + 1) \cdot \frac{7}{2} |\tilde r_j(z) - \tilde r_j(z')| \le 21 T_{\max} |\tilde r_j(z) - \tilde r_j(z')|$. Thus
$$
\bigl|V_j^\pm(z) - V_j^\pm(z')\bigr| \le \bigl|V_{j+1}^\pm(z) - V_{j+1}^\pm(z')\bigr| + 21 C_1^\chi T_{\max}^2 \delta^{-1} \bigl|\tilde r_j(z) - \tilde r_j(z')\bigr|.
$$
Summing over $j = 0, \dots, K_W$ gives $|\psi_{K_W}^\pm(z) - \psi_{K_W}^\pm(z')| \le 84 C_1^\chi T_{\max}^2 \delta^{-1} |\tilde r_0(z) - \tilde r_0(z')|$ (since $\sum_{j=0}^\infty (3/4)^j = 4$). Because $d\phi/dr \le -\frac{1}{10}$ on $U$, we have $|\tilde r_0(z) - \tilde r_0(z')| \le 10 |\phi(z) - \phi(z')| \le 10\, d_U(z, z')$ (whether $d_U$ denotes Euclidean distance or arclength along $U$), and $d_U(z, z') \le |U| \le \delta_{\mathrm{DZ}}$. Since $p_{\mathrm{DZ}} \le \frac{1}{3} < 1$, each $\psi_{K_W}^\pm|_U$ is uniformly Lipschitz, hence belongs to $C^{p_{\mathrm{DZ}}}(U)$ (by mollification in the $r$-coordinate, cf. [6, p. 11, fn. 5]), and satisfies $H_U^{p_{\mathrm{DZ}}}(\psi_{K_W}^\pm) \le 840 C_1^\chi \delta_{\mathrm{DZ}}^{1 - p_{\mathrm{DZ}}} T_{\max}^2 \delta^{-1} \le C W^{-9}$ (as $T_{\max} \le 2 W^{-3}$ and $\delta = W^3$), proving (2).

For (3), let $D_0' := C_0 \times (-1, 1) \subset \mathcal{M}$ (so $\mu(D_0') = 1.2\pi$). Folding the four scatterers $\partial B_R(c_{p, q})$ via $\iota_{p, q}^{-1}$ defines a $4$-to-$1$ map $\pi_M : \operatorname{int}(M) \to D_0'$ pushing forward $\mu_M$ to $(1.2\pi)^{-1} \mu|_{D_0'}$ and semiconjugating $T_{\mathrm{L}}$ (on $\pi_M^{-1}(D_0' \cap \mathcal{M}_\infty)$ with finite return time $n_{D_0'}$) to $R_{D_0'}$ ($\pi_M \circ T_{\mathrm{L}} = R_{D_0'} \circ \pi_M$). By Lemma 3.1(2), the set of $w \in D_0' \cap \mathcal{M}_\infty$ with $n_{D_0'}(R_{D_0'}^j(w)) < \infty$ for all $j \ge 0$ has full $\mu$-measure in $D_0'$; in particular $\mu_M(M \setminus M_{\mathrm{reg}, K_W}) = 0$. Let $G_W \subset M_{\mathrm{reg}, 0}$ be the set of $z$ whose first flight either satisfies $\tau_{\mathrm{un}}(z) > T_{\max} - 0.6$ (which holds whenever $|c_{m_1, m_2} - c_{n_1, n_2}| > T_{\max}$, since $|q_0 - c_{n_1, n_2}| = |q_1 - c_{m_1, m_2}| = 0.3$) or crosses some $X = a \in \mathbb{Z}$ at height $Y$ with $\operatorname{dist}(\Pi_1(Y), \partial J_l) < \delta$ ($l = 1$ for $a$ even, $l = 2$ for $a$ odd). For $z \in M_{\mathrm{reg}, K_W}$, if $T_{\mathrm{L}}^j(z) \notin G_W$ for all $0 \le j \le K_W$, then $V_0^+(z) = V_0^-(z)$; hence $\psi_{K_W}^+ - \psi_{K_W}^- \le \sum_{j=0}^{K_W} \mathbf{1}_{G_W} \circ T_{\mathrm{L}}^j$. For $z$ with $w := \pi_M(z) \in (D_0')'$, we have $\tau_{\mathrm{un}}(z) \le \sqrt{2}\, n_{D_0'}(w)$, and every vertical-line crossing of the first flight is $F^m(w)$ for some $1 \le m < n_{D_0'}(w)$. Applying (23) to $A = D_0'$ and Lemma 3.4(1) (with $T_{\max} - 0.6 > T_{\max}/2$, $\sqrt{2}\mu(\mathcal{M}) < 1.42 \cdot 12 = 17.04 < 5 \cdot 1.2\pi$, and $16 < 5 \cdot 1.2\pi$ since $1.2\pi > 3.76$),
$$
\mu_M(G_W) \le \frac{1}{1.2\pi} \left( \frac{\sqrt{2}\, \mu(\mathcal{M})}{T_{\max} - 0.6} + \mu(\mathcal{B}_{\delta, 3}) \right) \le \frac{10}{T_{\max}} + 5\delta \le 15 W^3.
$$
By $T_{\mathrm{L}}$-invariance of $\mu_M$, $\int_M (\psi_{K_W}^+ - \psi_{K_W}^-)\, d\mu_M \le (K_W + 1) \mu_M(G_W) \le 15 (W^{-3/2} + 2) W^3 \le 45 W^{3/2}$. $\square$

### 7.3. Proofs of Theorem 2 and Corollary 2

*Proof of Theorem 2.* Fix $\varepsilon \in (0, 1/4)$ and let $W \in (0, W_0(\varepsilon)]$, with $W_0(\varepsilon)$ from Lemma 7.2. Set $K_W := \lceil W^{-3/2} \rceil$ and $L_W := \lceil 12 \ln(1/W) / \ln(1/\theta_0) \rceil$, so $\theta_0^{L_W} \le W^{12}$. Let $E_{\mathrm{early}} := \bigcup_{j=0}^{L_W - 1} T_{\mathrm{L}}^{-j}(\widetilde H)$.

Fix $i \in \{1, 2\}$, and let $w_i, Z_i, \Phi_i, \hat h_i$ be given by Lemma 7.2. Put $f_i(z) := \mathbf{1}_{\{R_{\mathcal{H}}(z) \in \mathcal{H}_2\}}$ for $z \in \mathcal{H}_i \cap \mathcal{H}'$. Since $0 \le w_i \le 1$, $0 \le f_i \le 1$, and $Z_i \ge 2W(1 - \varepsilon)$, writing
$$
p_{i2}(W) - \frac{1}{Z_i} \int_{\mathcal{H}_i} w_i f_i\, d\mu = \frac{1}{2W} \int_{\mathcal{H}_i} (1 - w_i) f_i\, d\mu - \left(\frac{1}{Z_i} - \frac{1}{2W}\right) \int_{\mathcal{H}_i} w_i f_i\, d\mu,
$$
both terms on the right lie in $[0, 1 - Z_i/(2W)]$, so $|p_{i2}(W) - Z_i^{-1} \int_{\mathcal{H}_i} w_i f_i\, d\mu| \le 1 - Z_i/(2W) \le \varepsilon$.

Next, for $\mu$-a.e. $z \in \operatorname{supp} w_i \cap \mathcal{H}'$, we have $x := \Phi_i(z) \in M_{\mathrm{reg}, L_W + K_W}$ (since $\Phi_i$ pulls back $\mu_M$ to a multiple of $\mu$ and $\mu_M(M \setminus M_{\mathrm{reg}, L_W + K_W}) = 0$). Because the open initial segment from $z$ to $x$ misses $\widehat J$, if $x \notin E_{\mathrm{early}}$ and $n_{\mathrm{esc}}(z) \le K_W$, then the trajectory of $z$ misses $\widehat J$ during flights $0, \dots, L_W - 1$ after $x$ and makes at most $K_W$ total collisions (hence hits $\widehat J$ during flights $L_W, \dots, L_W + K_W$ after $x$), so $f_i(z) = \mathbf{1}_{A_2^{(K_W)}}(T_{\mathrm{L}}^{L_W}(x))$. Therefore,
$$
\bigl|f_i(z) - \mathbf{1}_{A_2^{(K_W)}}\bigl(T_{\mathrm{L}}^{L_W}(\Phi_i(z))\bigr)\bigr| \le \mathbf{1}_{E_{\mathrm{early}}}(\Phi_i(z)) + \mathbf{1}_{\{n_{\mathrm{esc}}(z) > K_W\}}.
$$
Integrating against $Z_i^{-1} w_i\, d\mu$ and using Lemma 7.2(1), (3), $Z_i \ge \frac{3}{2} W$, and (23) applied to $A = \mathcal{H}$ and $\Phi \equiv 1$ (which gives $\mu(\{z \in \mathcal{H}' : n_{\mathrm{esc}}(z) > K_W\}) \le \mu(\mathcal{M}) / K_W < 12 W^{3/2}$), we obtain
$$
\left| \frac{1}{Z_i} \int_{\mathcal{H}_i} w_i f_i\, d\mu - \int_M \hat h_i \bigl(\mathbf{1}_{A_2^{(K_W)}} \circ T_{\mathrm{L}}^{L_W}\bigr)\, d\mu_M \right| \le L_W C_\varepsilon W^{1/2} \ln(1/W) + 8 W^{1/2}.
$$

Now let $\psi_{K_W}^\pm$ be the envelopes of Lemma 7.3. Since $\hat h_i \in C^1(M) \subset L^1(M, \mu_M)$, we have $\mathcal{L}_{T_{\mathrm{L}}}^{L_W} \hat h_i - 1 \in \mathcal{B} \subset \mathcal{B}_w$ and $(\mathcal{L}_{T_{\mathrm{L}}}^{L_W} \hat h_i - 1)(\psi_{K_W}^\pm) = \int_M \hat h_i (\psi_{K_W}^\pm \circ T_{\mathrm{L}}^{L_W})\, d\mu_M - \int_M \psi_{K_W}^\pm\, d\mu_M$ [6, Sec. 3.2, p. 10]. Applying [6, Lemma 3.4, p. 15], (46), Lemma 7.2(2), and Lemma 7.3(2) yields
$$
\left| \int_M \hat h_i \bigl(\psi_{K_W}^\pm \circ T_{\mathrm{L}}^{L_W}\bigr)\, d\mu_M - \int_M \psi_{K_W}^\pm\, d\mu_M \right| \le C\, \bigl|\mathcal{L}_{T_{\mathrm{L}}}^{L_W} \hat h_i - 1\bigr|_w\, C_E W^{-9} \le C_\varepsilon'\, \theta_0^{L_W} W^{-11} \le C_\varepsilon'\, W.
$$
By Lemma 7.3(1) and (3) (and $T_{\mathrm{L}}$-invariance of $\mu_M$), $\mu_M(A_2^{(K_W)})$ lies in $[\int_M \psi_{K_W}^-\, d\mu_M,\, \int_M \psi_{K_W}^+\, d\mu_M]$ while $\int_M \hat h_i (\mathbf{1}_{A_2^{(K_W)}} \circ T_{\mathrm{L}}^{L_W})\, d\mu_M$ lies in $[\int_M \psi_{K_W}^-\, d\mu_M - C_\varepsilon' W,\, \int_M \psi_{K_W}^+\, d\mu_M + C_\varepsilon' W]$, so they differ by at most $C_E W^{3/2} + C_\varepsilon' W$. Combining the three estimates gives, for both $i = 1$ and $i = 2$,
$$
\bigl|p_{i2}(W) - \mu_M(A_2^{(K_W)})\bigr| \le \varepsilon + L_W C_\varepsilon W^{1/2} \ln(1/W) + 8 W^{1/2} + C_E W^{3/2} + C_\varepsilon' W.
$$
By Lemma 3.1(3), $p_{12}(W) + p_{22}(W) = 1$, so $|2 p_{\mathrm{trans}}(W) - 1| = |p_{12}(W) - p_{22}(W)| \le 2\varepsilon + o_\varepsilon(1)$ as $W \to 0^+$ (since $L_W = O(\ln(1/W))$). Hence $\limsup_{W \to 0^+} |p_{\mathrm{trans}}(W) - \frac{1}{2}| \le \varepsilon$. As $\varepsilon \in (0, 1/4)$ was arbitrary, (6) follows.

Finally, by (6) there exists $W_* \in (0, 0.4)$ such that $p_{\mathrm{trans}}(W) \ge \frac{1}{4}$ for all $W \in (0, W_*]$, while by (2), $p_{\mathrm{trans}}(W) \ge \frac{500}{761\sqrt{761}} W_* > 0$ for all $W \in [W_*, 0.4)$. Thus $p_* = \inf_{W \in (0, 0.4)} p_{\mathrm{trans}}(W) > 0$. $\square$

*Proof of Corollary 2.* (1) Since $p_{\mathrm{trans}}(W) \ge p_* > 0$, this follows directly from (5) in Corollary 1.

(2) Since $W_m \to 0$ and $W_m \ln k_{-, m} \to \infty$, we have $\ln k_{-, m} \to \infty$, so $k_{-, m} \ge k_0(s)$ and $W_m \ln k_{-, m} \ge 1002 / p_*$ for all large $m$. Then (4), (6), and part (1) give $\bar g(I_m)/N_m \to \frac{1}{2}$ and $\bar F(I_m) \to 0$. Moreover, $W_1(\nu_{W_m}, \frac{1}{2}\delta_0 + \frac{1}{2}\delta_1) \le |p_{\mathrm{trans}}(W_m) - \frac{1}{2}|$, so by the triangle inequality, (4), and (6), $W_1(\bar\mu_{I_m}, \frac{1}{2}\delta_0 + \frac{1}{2}\delta_1) \le \frac{1001}{W_m \ln k_{-, m}} + |p_{\mathrm{trans}}(W_m) - \frac{1}{2}| \to 0$, proving (7).

(3) Fix any $A' \in (2010, A)$. Since $W_m \to 0$ and $\liminf_{m \to \infty} W_m \ln k_{-, m} \ge A > A'$, for all sufficiently large $m$ we have $W_m \ln k_{-, m} \ge A'$ and hence $k_{-, m} \ge e^{A'/W_m} \ge k_0(s)$. By (4) and (6), $\liminf_{m \to \infty} \bar g(I_m)/N_m \ge \frac{1}{2} - \frac{501}{A'} = \frac{A' - 1002}{2 A'} > 0$ (so $\bar g(I_m) > 0$ for all large $m$) and $\bar p(I_m)/N_m \le \frac{126}{A'}$, giving $\limsup_{m \to \infty} \bar F(I_m) \le \frac{252}{A' - 1002}$. Letting $A' \uparrow A$ yields (8), since $4 \cdot 252 = 1008 < A - 1002$. $\square$

---

## 8. Role of computation and relation to earlier work

### 8.1. Role of computation

No theorem or lemma in this paper relies on a computer-assisted proof step: every algebraic identity and numerical inequality is derived explicitly in the text. The accompanying standalone script `verify.py` (with recorded output in `check_output.txt`) independently checks the symbolic identities, exact integer and rational inequalities, certified ball-arithmetic bounds (via `python-flint`), and exponent tables across Sections 2–7, together with deterministic numerical sanity checks (clearly separated from the exact and certified checks). In particular, it verifies the exact arithmetic in Lemma 2.1, Lemma 2.3, Proposition 2.4, Lemma 3.2, Lemma 3.3 (including an interval enclosure of (25) over $y_1 \in [0.3, 0.5]$, $|\psi| \le 1/30$, and the constants $c_0, c_1$), Lemma 3.4 (including $27^{13} > 13^5 \cdot 10^{13}$ and $\int_{\mathcal{M}} \Phi\, d\mu < 31$), the ray-coordinate Laplacian, transport identity (35), and WKB telescoping (36) in Lemma 4.3, the modal-projection identities in Lemma 4.4, all exponent and constant inequalities in Theorems 1 and 3 and Corollaries 1 and 2, and the cone, contraction, and envelope inequalities in Section 7.

### 8.2. Relation to earlier work

In random-matrix theory for chaotic cavities [1, Sec. I.C.2, II.A.2, II.B.1–2, pp. 9, 17, 20], the circular ensemble predicts $\langle G/G_0 \rangle = N/2 + O(1)$ and Fano factor $1/4$ for two symmetric ideal $N$-mode leads, while non-ideal coupling with a nonzero average scattering matrix $\bar S$ is modeled by the Poisson kernel [1, Eq. (2.12), p. 17], in which the eigenvalues of $I - \bar S \bar S^\dagger$ represent the lead tunnel probabilities. Theorem 3(a) proves unconditionally that for the flush-attached straight leads of $\Omega_W$, the normalized mean scattering matrix vanishes and the average eigenvalue of $I_{2N_K} - \bar S_K \bar S_K^\dagger$ converges to $1$ for every $\alpha \in (0, 1)$, confirming the ideal-lead coupling expectation in the Task's scaling.

For the crossover between classical and quantum shot noise, Agam, Aleiner, and Larkin [2] (for smooth disorder) and Whitney and Jacquod [3, Eq. (1), pp. 1–2] (via a trajectory-based semiclassical calculation for clean cavities) predicted vanishing shot noise when the Ehrenfest time greatly exceeds the dwell time $\tau_D = \pi|\Omega_0|/(2W)$, with an exponential suppression factor $\exp(-\tau_E^o / \tau_D)$ in [3]. Silvestrov, Goorden, and Beenakker [4] heuristically constructed fully transmitted and fully reflected scattering states along classical flux tubes in a smooth confining potential, deriving an upper bound on shot noise from the remaining channels and identifying the onset scale $N \gtrsim \sqrt{k_F L}$ (corresponding to $K W_K^2 \gtrsim 1$, i.e., $\alpha > 1/2$ in the Task's scaling). Our Theorem 1, Corollary 1, Corollary 2, and Theorem 3(b) give a rigorous realization of this noiseless-channel mechanism for the deterministic hard-wall Sinai billiard $\Omega_W$, including corners, grazing collisions, and lead-mouth diffraction. Because Theorem 1 controls the unescaped phase-space measure solely through Kac's lemma (23) (finite mean return time), it yields the rate $O(1/(W \ln k))$ rather than an exponential decay in $W \ln k$; nevertheless, this rate suffices to reach the full Ehrenfest-dominated threshold $W \ln k_- \to \infty$ in Corollary 2 and to prove $\limsup \bar F < 1/4$ when $\liminf W \ln k_- > 2010$.

On the mathematical side, Christiansen and Datchev [7] develop a black-box framework for waveguide scattering (resolvent, generalized eigenfunctions, and spectral measure); to keep our foundations completely self-contained and explicit in $W$ and $N$, Section 2 proves the needed Dirichlet-to-Neumann reduction, analyticity across embedded eigenvalues, and spectral-density bound directly. Christiansen and Uribe [5, Thms. 1.4–1.5, Eqs. (5)–(6), p. 4] prove that on a smooth boundaryless manifold with an infinite cylindrical end, assuming a polynomial high-energy cutoff resolvent bound, the scattering matrix is microlocally a semiclassical Fourier integral operator associated with the classical scattering map, and deduce phase-shift equidistribution under further hypotheses. Unlike [5], $\Omega_W$ has Dirichlet boundaries with corners, a convex obstacle, and trapped bouncing-ball corridors, and we do not assume any cutoff resolvent bound: instead, Proposition 2.4 provides an unconditional $L^2$-in-$k$ bound on the scattering states $\Psi(k)$, yielding polynomial control outside the small open set $E_{W, N}$ of measure at most $k_-^{-s-1}$, while strict convexity of $C_0$ lets us propagate caustic-free WKB quasimodes up to Ehrenfest-scale times $L = \frac{1}{30}\ln k$ with constants uniform in $W$. For Theorem 2, we rely on the spectral gap, growth lemma, and distributional bound of Demers and Zhang [6] for the infinite-horizon periodic Lorentz gas; our contribution in Section 7 is combining those estimates with the corridor lemma, a parallelogram foliation of the pushed-forward entry density, and smoothed exit envelopes to obtain $\lim_{W \to 0^+} p_{\mathrm{trans}}(W) = 1/2$.

Finally, in the Task's scaling $W_K \asymp K^{\alpha - 1}$ ($\alpha \in (0, 1)$), we have $W_K \ln K \to 0$ (the dwell time $\tau_D \asymp K^{1 - \alpha}$ is polynomially larger than the Ehrenfest time $\asymp \ln K$). Thus finite-Ehrenfest-time ray propagation leaves a $1 - o(1)$ fraction of channels unresolved (and for $\alpha \le 1/2$, even a single Fresnel zone exceeds $W_K$), so Milestones 1, 2, 3 (the main Task), and 4(a) remain open.

## References

All arXiv identifiers below indicate the exact PDF versions opened and checked; page and equation numbers in the text refer to those arXiv versions.

1. C. W. J. Beenakker, "Random-matrix theory of quantum transport," *Rev. Mod. Phys.* **69**, 731–808 (1997), doi:10.1103/RevModPhys.69.731, arXiv:cond-mat/9612179v1. (Context only.)
2. O. Agam, I. Aleiner, and A. Larkin, "Shot noise in chaotic systems: 'classical' to quantum crossover," *Phys. Rev. Lett.* **85**, 3153–3156 (2000), doi:10.1103/PhysRevLett.85.3153, arXiv:cond-mat/9912086v3. (Context only.)
3. R. S. Whitney and Ph. Jacquod, "Shot noise in semiclassical chaotic cavities," *Phys. Rev. Lett.* **96**, 206804 (2006), doi:10.1103/PhysRevLett.96.206804, arXiv:cond-mat/0512516v3. (Context only.)
4. P. G. Silvestrov, M. C. Goorden, and C. W. J. Beenakker, "Noiseless scattering states in a chaotic cavity," *Phys. Rev. B* **67**, 241301 (2003), doi:10.1103/PhysRevB.67.241301, arXiv:cond-mat/0302204v2. (Context only.)
5. T. J. Christiansen and A. Uribe, "The semiclassical structure of the scattering matrix for a manifold with infinite cylindrical end," *Amer. J. Math.* **147**(5), 1285–1330 (2025), doi:10.1353/ajm.2025.a971092, arXiv:2112.12007v2. (Context only.)
6. M. F. Demers and H.-K. Zhang, "A functional analytic approach to perturbations of the Lorentz gas," *Comm. Math. Phys.* **324**(3), 767–830 (2013), doi:10.1007/s00220-013-1820-0, arXiv:1210.1261v1. (Used in Section 7 for Theorem 2 and Corollary 2.)
7. T. J. Christiansen and K. Datchev, "Wave asymptotics for waveguides and manifolds with infinite cylindrical ends," *Int. Math. Res. Not.* **2022**(24), 19431–19500 (2022), doi:10.1093/imrn/rnab254, arXiv:1705.08972v2. (Context only.)
