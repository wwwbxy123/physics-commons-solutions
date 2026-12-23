# A Computer-Assisted Proof of Chaos for the Kuramoto–Sivashinsky Equation at $L = 22$ (PC-90591)

## 1. Statement of the results

Consider the one-dimensional Kuramoto–Sivashinsky (KS) equation on the periodic domain of length $L = 22$,
$$
u_t + u u_x + u_{xx} + u_{xxxx} = 0, \qquad u(t, x + L) = u(t, x),
\tag{1.1}
$$
on the phase space $X = L^2_0(0, L)$ of real-valued, $L$-periodic, mean-zero locally square-integrable functions, equipped with the $L^2(0, L)$ norm and the associated continuous semiflow $\varphi_t$. (Throughout, we write $u(t, x)$ with time first, as in (1.1); in the notation $u(x + \ell, T) = u(x, 0)$ of the Milestone 1 statement, the relative periodicity condition reads $u(T, x + \ell) = u(0, x)$.)

Recall the Bowen–Dinaburg definition of topological entropy: for a continuous self-map $F : K \to K$ of a compact metric space $(K, d)$, an integer $n \ge 1$, and $\varepsilon > 0$, a subset $E \subset K$ is *$(n, \varepsilon)$-separated* if for all distinct $x, y \in E$, $\max_{0 \le j < n} d(F^j(x), F^j(y)) > \varepsilon$. Writing $s(n, \varepsilon; F)$ for the maximal cardinality of an $(n, \varepsilon)$-separated subset of $K$,
$$
h_{\mathrm{top}}(F) := \lim_{\varepsilon \downarrow 0} \limsup_{n \to \infty} \frac{1}{n} \log s(n, \varepsilon; F),
\tag{1.2}
$$
where $\log$ denotes the natural logarithm. On a compact metric space, $h_{\mathrm{top}}(F)$ is independent of the choice of compatible metric (in particular, $\|\cdot\|_{L^2(0, L)}$ and the normalized norm $\|\cdot\|_2 = L^{-1/2}\|\cdot\|_{L^2(0, L)}$ yield the same value) and coincides with the spanning-set and Adler–Konheim–McAndrew open-cover definitions; because $\log_2 x = (\log x)/\log 2 > \log x$ for $x > 1$, every positive lower bound in (1.2) also holds in base $2$.

This package proves all three milestones of PC-90591.

**Theorem 1 (Milestone 1: relative periodic orbit).** *There exist a real-valued, $22$-periodic, mean-zero classical solution $u : \mathbb{R} \times \mathbb{R} \to \mathbb{R}$ of (1.1) and real numbers $T$ and $\ell$ satisfying*
$$
T \in \bigl[16.314805631,\; 16.314805639\bigr] = \left[\frac{16314805631}{1000000000},\; \frac{16314805639}{1000000000}\right],
$$
$$
\ell \in \bigl[2.863376687,\; 2.863376701\bigr] = \left[\frac{2863376687}{1000000000},\; \frac{2863376701}{1000000000}\right] \subset (0, 22),
$$
*such that:*
1. *(Regularity and semiflow.) The function $u$, its time derivative $\partial_t u$, and all spatial derivatives $\partial_x^j u$ ($j \ge 0$) are continuous on $\mathbb{R}^2$; for every $t \in \mathbb{R}$, $u(t, \cdot)$ extends holomorphically to the strip $\{z \in \mathbb{C} : |\mathrm{Im}\,z| < \frac{11}{\pi}\log\frac{5}{4}\}$, belongs to $X$, and lies in the weighted Fourier space $X_{5/4}$ of Section 2. For all $t \ge 0$, $u(t, \cdot) = \varphi_t(u(0, \cdot))$ is the unique mild solution of (1.1) in $C([0, t], X)$ starting at $u(0, \cdot)$.*
2. *(Relative periodicity.) For all $(t, x) \in \mathbb{R}^2$, $u(t + T, x + \ell) = u(t, x)$. In particular, $u(T, x + \ell) = u(0, x)$ for all $x \in \mathbb{R}$ (equivalently, $u(T, x) = u(0, x - \ell)$), and $\ell$ is uniquely determined modulo $22$.*
3. *(Non-degeneracy and minimal relative period.) For every $t \in (0, T)$ and every $s \in \mathbb{R}$, neither $u(t, \cdot) = u(0, \cdot + s)$ nor $u(t, \cdot) = -u(0, -(\cdot + s))$ holds. In particular, $u$ is neither an equilibrium nor a travelling wave, and $T$ is the minimal $O(2)$-relative period (hence also the minimal relative period) of $u$.*
4. *(Location of the initial state.) The initial profile $u(0, \cdot)$ lies in the explicit compact box $N_{\mathrm{rpo}} \subset X_{5/4}$ stored in `certificate.json`, with $\mathrm{Im}\,a_1(0) = 0$ and $\mathrm{Re}\,a_1(0) > 0$.*

**Theorem 2 (Milestones 2 and 3: chaos and explicit topological entropy lower bound).** *There exists a nonempty compact subset $K \subset X$ (with respect to the $L^2(0, 22)$ norm) such that:*
1. *(Strict flow-invariance, symmetry, and regularity.) $\varphi_s(K) = K$ for all $s \ge 0$, and $g(K) = K$ for all $g \in O(2)$. Moreover, $K$ is a bounded subset of $X_{5/4}$, so every $z \in K$ is spatially real-analytic and initiates a global classical solution $t \mapsto \varphi_t(z) \in C([0, \infty), X_{5/4})$ of (1.1). Every point of $K$ lies outside every shifted odd subspace $\{u \in X : u(x) = -u(-(x + a)) \text{ for a.e. } x\}$ ($a \in \mathbb{R}$).*
2. *(Symbolic dynamics of the $O(2)$-reduced return map.) There exist a compact subset $K_0 \subset K$ contained in a codimension-2 first-mode-slice Poincaré section $\Sigma_0$, a continuous $O(2)$-reduced return map $\widetilde{P} : K_0 \to K_0$ with $\widetilde{P}(K_0) = K_0$, and a continuous return-time function $\tilde{t} : K_0 \to (0, T_1^+)$ (with $\widetilde{P}(x) \in O(2)\,\varphi_{\tilde{t}(x)}(x)$ for all $x \in K_0$, and $T_1^+ \le 116.873166$), together with a continuous surjection $\pi : K_0 \to \{0, 1\}^{\mathbb{N}_0}$ satisfying $\pi \circ \widetilde{P} = \sigma \circ \pi$, where $\sigma$ is the one-sided left shift and $\{0, 1\}^{\mathbb{N}_0}$ carries the product topology. Furthermore, $K = \{g \varphi_t(x) : g \in O(2),\; x \in K_0,\; 0 \le t \le \tilde{t}(x)\}$, and $\tilde{t}(x) < T_0^+ \le 14.331443$ whenever $(\pi(x))_0 = 0$.*
3. *(Positive topological entropy and explicit lower bound.) Letting $h_* > 0$ be the unique root of $e^{-h T_0^+} + e^{-h T_1^+} = 1$, we have $h_* \in [0.0143805514,\, 0.0143805515]$, and for every $T > 0$,*
   $$
   h_{\mathrm{top}}(\varphi_T|_K) \ge h_* T > \frac{143}{10000}\, T = 0.0143\, T.
   $$
   *In particular, for $T = 1$,*
   $$
   h_{\mathrm{top}}(\varphi_1|_K) \ge \frac{143}{10000} = 0.0143.
   $$
   *Consequently, for any compact set $\mathcal{A} \subset X$ containing $K$ with $\varphi_T(\mathcal{A}) \subset \mathcal{A}$, we have $h_{\mathrm{top}}(\varphi_T|_{\mathcal{A}}) \ge h_{\mathrm{top}}(\varphi_T|_K) > 0.0143\, T$; in particular, on the compact global attractor $\mathcal{A}$ of $\varphi_t$ (which contains $K$ since $K$ is bounded and satisfies $\varphi_s(K) = K$ for all $s \ge 0$), $h_{\mathrm{top}}(\varphi_1|_{\mathcal{A}}) \ge 0.0143$.*

*Remarks.* (i) By reflection symmetry, $u^{\mathrm{ref}}(t, x) := -u(t, -x)$ is a companion relative periodic orbit in Theorem 1 with period $T$ and shift $22 - \ell$. Numerically, Theorem 1's orbit matches the shortest relative periodic orbit $(T_p, \ell_p) = (16.3, 2.86)$ reported by Cvitanović, Davidchack, and Siminos [1], with single positive Floquet exponent $0.328$ (here $\log(M_{P,00})/T \approx 0.32791$). (ii) In Theorem 2, the set $K$ is built from a pre-periodic orbit of relative period $\approx 14.33$ (certified as a fixed point of $P_0$ in $H_0$ by Lemma 8 with $Q = 1$, corresponding to the constant symbol sequence $0^{\mathbb{Z}}$) and a numerically transverse homoclinic excursion of total time $\approx 116.87$. The dynamics restricted to the odd subspace is not addressed here (and $K$ is disjoint from it). (iii) The symbolic coding $\pi$ is for the discrete return map $\widetilde{P}$ on $K_0$, not for the continuous flow, and the lift from $\widetilde{P}$ (taken modulo the full group $O(2)$) to $(n, \varepsilon)$-separated sets of $\varphi_T|_K$ in the unreduced space $X$ is proved directly in Lemma 11 without invoking external suspension-flow or variational-principle theorems.

**Proof overview.** We work in the analytic Fourier-sequence Banach algebra $X_\nu$ ($\nu = 5/4$), split into low modes $1 \le |k| \le K$ ($K = 14$) and high modes $|k| > K$. An untrusted floating-point routine (`oracle.py`) proposes piecewise Chebyshev-in-time approximations to a reference orbit $\bar{u}$ ($|k| \le M = 44$) and to $2K = 28$ linearized tangent trajectories $\bar{\psi}_r$ ($|k| \le M_\psi = 28$). A pure `python-flint` ball-arithmetic verifier (`verify.py`) converts every witness entry to an exact dyadic `arb` number and rigorously certifies PDE defects (Lemma 4), substep jumps, a single-substep $L^2$ energy bound (splitting $w = w_{\mathrm{free}} + \tilde{w}$ so $\langle (\tilde{w}^2)_x, \tilde{w}\rangle = 0$) paired with an $X_\nu$ Duhamel tail bootstrap (Lemma 5), and affine matrix-ball propagation across macro-steps (Lemma 6). At the end of each transition, a local first-Fourier-mode slice (with optional reflection $\varrho \in \{0, 1\}$) is applied only on a narrow crossing window $I_\tau = [T_0 - \tau_{\max}, T_0 + \tau_{\max}]$ where $\mathrm{Re}\,\tilde{b}_1 > 0$, certifying a unique transverse crossing of a codimension-2 Poincaré section, a two-pass-refined affine enclosure, and a uniform low-mode window radius $r_{\mathrm{win}}$ (Lemma 7).

A single cyclic shadowing lemma (Lemma 8), proved via Brouwer's fixed-point theorem with a clamping map on finite-dimensional truncations and $L^2$-compactness of the tail balls, produces both the fixed point of Theorem 1 ($Q = 1$, followed by tightening and minimal-period verification in Lemma 9) and periodic orbits of arbitrary symbol blocks for the homoclinic covering chain $H_0 \Rightarrow N_0$ and $H_1 \Rightarrow N_1 \Rightarrow \cdots \Rightarrow N_{7} \Rightarrow N_0$. Diagonal extraction yields $K_0$, $\pi$, and the compact strictly flow-invariant set $K$ (Lemma 10). Finally, certified $O(2)$ reflection separation on $N_0$ and on the incoming crossing windows of $e_0$ and $e_{m+1}$, combined with strict transversality, an explicit Lipschitz bound for the low-mode slice map, and an elementary binomial count of fixed-composition words, yields $h_{\mathrm{top}}(\varphi_T|_K) \ge h_* T > c T$ (Lemma 11).

---

## 2. Function spaces, semigroup kernel, and local well-posedness

Set $L = 22$, and for $k \in \mathbb{Z} \setminus \{0\}$ define
$$
q_k := \frac{2\pi k}{L} = \frac{\pi k}{11}, \qquad \lambda_k := q_k^2 - q_k^4.
$$
Note that $q_{-k} = -q_k$, $\lambda_{-k} = \lambda_k$, and $\lambda_k = \frac{1}{4} - (q_k^2 - \frac{1}{2})^2 \le \frac{1}{4}$ for all $k$. For $k \ge 4$, $q_k \ge 4\pi/11 > 1$, so $\lambda_k < 0$.

On $X = L^2_0(0, L)$ we use the normalized inner product and norm
$$
\langle u, v \rangle := \frac{1}{L} \int_0^L u(x) v(x)\,dx, \qquad \|u\|_2 := \langle u, u \rangle^{1/2} = L^{-1/2} \|u\|_{L^2(0, L)},
$$
which induces the same topology as $\|\cdot\|_{L^2(0, L)}$. Writing $a_k = \frac{1}{L}\int_0^L u(x) e^{-i q_k x}\,dx$ for $k \in \mathbb{Z} \setminus \{0\}$, we have $a_0 = 0$, $a_{-k} = \overline{a_k}$, and by Parseval's identity,
$$
\langle u, v \rangle = \sum_{k \ne 0} a_k \overline{b_k} = 2 \sum_{k=1}^\infty \bigl(\mathrm{Re}\,a_k\,\mathrm{Re}\,b_k + \mathrm{Im}\,a_k\,\mathrm{Im}\,b_k\bigr), \qquad \|u\|_2^2 = 2 \sum_{k=1}^\infty |a_k|^2.
$$
Fix integers $6 \le K \le M_\psi \le M$ and a rational weight $\nu > 1$ satisfying $\frac{K+2}{K+1} \le \nu$. Define the real Banach space
$$
X_\nu := \left\{ a = (a_k)_{k \in \mathbb{Z}\setminus\{0\}} : a_{-k} = \overline{a_k},\; \|a\|_\nu := \sum_{k \ne 0} \nu^{|k|} |a_k| = 2 \sum_{k=1}^\infty \nu^k |a_k| < \infty \right\},
$$
and identify each $a \in X_\nu$ with the function $u(x) = \sum_{k \ne 0} a_k e^{i q_k x} = 2\sum_{k=1}^\infty (\mathrm{Re}\,a_k \cos(q_k x) - \mathrm{Im}\,a_k \sin(q_k x))$. For $J \ge 1$, let $P_J$ be the orthogonal Fourier projection onto modes $1 \le |k| \le J$, and write $X_J := P_J X_\nu$. Put $P_L := P_K$, $P_H := I - P_K$, $X_L := X_K$, and $X_H := P_H X_\nu$. We identify $X_L$ with $\mathbb{R}^{2K}$ via the real packing (0-indexed in code, 1-indexed for Fourier modes)
$$
\iota(u_L) := (\mathrm{Re}\,a_1, \dots, \mathrm{Re}\,a_K, \mathrm{Im}\,a_1, \dots, \mathrm{Im}\,a_K)^\top \in \mathbb{R}^{2K},
$$
so that $\|u_L\|_2 = \sqrt{2}\,\|\iota(u_L)\|_{\mathbb{R}^{2K}}$ and $|a_k| \le 2^{-1/2} \|u_L\|_2$ for $1 \le k \le K$. (For $u \in X$, we also write $P_L u$ for $\iota(P_L u)$ when multiplying by matrices in $\mathbb{R}^{2K}$.)

For $a, b \in X_\nu$, define the mean-zero discrete convolution $(a * b)_k := \sum_{m \in \mathbb{Z}\setminus\{0, k\}} a_m b_{k-m}$ for $k \in \mathbb{Z} \setminus \{0\}$. Define the $O(2)$ actions on $X$ by $(\tau_s u)(x) := u(x + s)$ and $(R u)(x) := -u(-x)$ for $s \in \mathbb{R}$; on Fourier modes, $(\tau_s a)_k = e^{i q_k s} a_k$ and $(R a)_k = -\overline{a_k}$. Since $\tau_{s + L} = \tau_s$, $R^2 = I$, and $(R \tau_s u)(x) = -u(-x + s) = (\tau_{-s} R u)(x)$, the symmetry group is $O(2) = \{\tau_s R^\varepsilon : s \in \mathbb{R}/L\mathbb{Z},\; \varepsilon \in \{0, 1\}\}$.

**Lemma 1 (Basic properties of $X_\nu$).**
1. *(Banach algebra.)* For all $a, b \in X_\nu$, $a * b \in X_\nu$ and $\|a * b\|_\nu \le \|a\|_\nu \|b\|_\nu$.
2. *(Pointwise and analyticity bounds.)* For every $a \in X_\nu$ and every integer $j \ge 0$, $\sum_{k \ne 0} |q_k|^j |a_k| < \infty$, so $u \in C^\infty(\mathbb{R})$ is real-valued, $L$-periodic, and mean-zero, with $\|\partial_x^j u\|_\infty \le 2 \sum_{k=1}^\infty q_k^j |a_k|$. Moreover, $\sum_{k \ne 0} a_k e^{i q_k z}$ converges uniformly on compact subsets of $\{z \in \mathbb{C} : |\mathrm{Im}\,z| < \frac{11}{\pi}\log\nu\}$.
3. *(Low/high norm comparisons.)* For all $w_L \in X_L$, $\|w_L\|_\nu \le C_{L,\nu} \|w_L\|_2$ where $C_{L,\nu} := \bigl(2 \sum_{k=1}^K \nu^{2k}\bigr)^{1/2}$. For all $w_H \in X_H$,
   $$
   \|w_H\|_\infty \le \sum_{|k|>K} |w_k| \le \nu^{-(K+1)} \|w_H\|_\nu, \qquad
   \|w_H\|_2 \le \frac{\nu^{-(K+1)}}{\sqrt{2}} \|w_H\|_\nu, \qquad
   \|w_{H,x}\|_\infty \le C'_{H,\nu} \|w_H\|_\nu,
   $$
   where $C'_{H,\nu} := q_{K+1} \nu^{-(K+1)}$. Similarly, for any $J \ge K$ and $w \in X_\nu$, $\|(I - P_J) w\|_2 \le 2^{-1/2} \nu^{-(J+1)} \|w\|_\nu$.
4. *($L^2$-compactness.)* For any $r_2, r_\nu \ge 0$, the set $B_H(r_2, r_\nu) := \{w_H \in X_H : \|w_H\|_2 \le r_2,\; \|w_H\|_\nu \le r_\nu\}$ is convex and compact in $X$.
5. *($O(2)$ isometry.)* For all $s \in \mathbb{R}$, $\tau_s$ and $R$ preserve $|a_k|$ for every $k \ne 0$, hence are linear isometries of both $X$ and $X_\nu$.

*Proof.*
(1) Re-indexing $n = -m$ gives $(a * b)_{-k} = \sum_{n \notin \{0, k\}} a_{-n} b_{-(k-n)} = \overline{(a * b)_k}$. Since $\nu > 1$ and $|k| \le |m| + |k - m|$, we have $\nu^{|k|} \le \nu^{|m|} \nu^{|k-m|}$. By Tonelli's theorem,
$$
\sum_{k \ne 0} \nu^{|k|} |(a * b)_k| \le \sum_{m \ne 0} \sum_{k \notin \{0, m\}} \nu^{|m|} |a_m| \nu^{|k-m|} |b_{k-m}| \le \|a\|_\nu \|b\|_\nu.
$$
(2) Since $\nu > 1$, $\sup_{k \ge 1} q_k^j \nu^{-k} < \infty$, so $\sum_{k \ne 0} |q_k|^j |a_k| \le (\sup_{k \ge 1} q_k^j \nu^{-k}) \|a\|_\nu < \infty$; term-by-term differentiation gives $u \in C^\infty(\mathbb{R})$ and $\|\partial_x^j u\|_\infty \le 2\sum_{k=1}^\infty q_k^j |a_k|$. If $|\mathrm{Im}\,z| \le \sigma < \frac{11}{\pi}\log\nu$, then $|e^{i q_k z}| = e^{-q_k \mathrm{Im}\,z} \le e^{\frac{\pi}{11}\sigma |k|} \le \nu^{|k|}$, so the series converges uniformly by the Weierstrass M-test to a holomorphic extension.
(3) By Cauchy–Schwarz, $\|w_L\|_\nu = \sqrt{2}\sum_{k=1}^K \nu^k (\sqrt{2}|w_k|) \le \bigl(2\sum_{k=1}^K \nu^{2k}\bigr)^{1/2} \bigl(2\sum_{k=1}^K |w_k|^2\bigr)^{1/2} = C_{L,\nu}\|w_L\|_2$. For $w_H \in X_H$, $\sum_{|k|>K} |w_k| \le \nu^{-(K+1)} \sum_{|k|>K} \nu^{|k|} |w_k| = \nu^{-(K+1)} \|w_H\|_\nu$, and
$$
\|w_H\|_2 = \sqrt{2}\left(\sum_{k=K+1}^\infty |w_k|^2\right)^{1/2} \le \sqrt{2}\sum_{k=K+1}^\infty |w_k| = \frac{1}{\sqrt{2}} \sum_{|k|>K} |w_k| \le \frac{\nu^{-(K+1)}}{\sqrt{2}} \|w_H\|_\nu;
$$
the same inequality with $J$ in place of $K$ gives the bound on $\|(I - P_J)w\|_2$. For $k \ge K + 1$, $\frac{(k+1)\nu^{-(k+1)}}{k \nu^{-k}} = \frac{k+1}{k\nu} \le \frac{K+2}{(K+1)\nu} \le 1$, so $k \mapsto q_k \nu^{-k}$ is nonincreasing on $\{K+1, K+2, \dots\}$, yielding $\|w_{H,x}\|_\infty \le \sum_{|k|>K} q_{|k|} \nu^{-|k|} (\nu^{|k|} |w_k|) \le q_{K+1}\nu^{-(K+1)} \|w_H\|_\nu$.
(4) Convexity is immediate from the triangle inequality. If $w^{(m)} \in B_H(r_2, r_\nu)$ converges to $w$ in $X$, then $\|w\|_2 \le r_2$ and $w_k^{(m)} \to w_k$ for every $k \ne 0$, so $w_k = 0$ for $1 \le |k| \le K$ and Fatou's lemma gives $\sum_{|k|>K} \nu^{|k|} |w_k| \le \liminf_{m\to\infty} \|w^{(m)}\|_\nu \le r_\nu$; hence $B_H(r_2, r_\nu)$ is closed in $X$. Given $\varepsilon > 0$, pick $J \ge K$ with $2^{-1/2} \nu^{-(J+1)} r_\nu < \varepsilon/2$. Then $P_J B_H(r_2, r_\nu)$ is a bounded subset of the finite-dimensional space $X_J$, so it admits a finite $(\varepsilon/2)$-net in $\|\cdot\|_2$, which is an $\varepsilon$-net for $B_H(r_2, r_\nu)$ by (3). Since $X$ is complete, $B_H(r_2, r_\nu)$ is compact.
(5) Immediate from $|e^{i q_k s}| = 1$ and $|-\overline{a_k}| = |a_k|$. $\square$

Next, set $q_* := q_{K+1} > 1$, $\gamma := 1 - q_*^{-2} \in (0, 1)$, and $\mu_H := \frac{1}{2}|\lambda_{K+1}| = \frac{1}{2}(q_*^4 - q_*^2) > 0$. For any $\tilde{\gamma} > 0$ and $h > 0$, put $\tau_*(\tilde{\gamma}) := (4 \tilde{\gamma} q_*^4)^{-1}$ and define
$$
\mathcal{I}(\tilde{\gamma}, h) :=
\begin{cases}
\dfrac{4}{3} e^{-1/4} (4 \tilde{\gamma})^{-1/4} h^{3/4}, & 0 < h \le \tau_*(\tilde{\gamma}), \\[8pt]
\dfrac{\frac{4}{3} e^{-1/4} - e^{-\tilde{\gamma} q_*^4 h}}{\tilde{\gamma} q_*^3}, & h > \tau_*(\tilde{\gamma}).
\end{cases}
\tag{2.1}
$$
Write $I_K^{(0)}(h) := \mathcal{I}(\gamma, h)$ and $I_K^{(\mu_H)}(h) := \mathcal{I}(\gamma/2, h)$.

**Lemma 2 (Tail semigroup integral).** *For every $k > K$, $|\lambda_k| \ge \gamma q_k^4$ and $|\lambda_k| - \mu_H \ge \frac{\gamma}{2} q_k^4$. For every $\tilde{\gamma} > 0$ and $h > 0$, the function $\tau \mapsto \sup_{k > K} q_k e^{-\tilde{\gamma} \tau q_k^4}$ is measurable and integrable on $(0, h)$, and*
$$
\int_0^h \sup_{k > K} q_k e^{-\tilde{\gamma} \tau q_k^4}\,d\tau \le \mathcal{I}(\tilde{\gamma}, h).
$$
*In particular, $\int_0^h \sup_{k > K} q_k e^{\lambda_k \tau}\,d\tau \le I_K^{(0)}(h)$ and $\int_0^h \sup_{k > K} q_k e^{(\lambda_k + \mu_H)\tau}\,d\tau \le I_K^{(\mu_H)}(h)$. Moreover, $\mathcal{I}(\tilde{\gamma}, h)$ is continuous and strictly increasing in $h > 0$, and converges to $0$ as $h \downarrow 0$.*

*Proof.* For $k > K$, $q_k \ge q_* > 1$, so $|\lambda_k| = q_k^4(1 - q_k^{-2}) \ge q_k^4(1 - q_*^{-2}) = \gamma q_k^4$. Since $\frac{d}{dq}(q^4 - q^2) = 2q(2q^2 - 1) > 0$ on $[1, \infty)$, we have $|\lambda_k| \ge |\lambda_{K+1}| = 2\mu_H$, so $|\lambda_k| - \mu_H \ge \frac{1}{2}|\lambda_k| \ge \frac{\gamma}{2} q_k^4$.

For fixed $\tau > 0$, the function $\psi_\tau(q) := q e^{-\tilde{\gamma}\tau q^4}$ on $(0, \infty)$ satisfies $\psi_\tau'(q) = (1 - 4\tilde{\gamma}\tau q^4) e^{-\tilde{\gamma}\tau q^4}$, so it strictly increases on $(0, q_0(\tau)]$ and strictly decreases on $[q_0(\tau), \infty)$, where $q_0(\tau) = (4\tilde{\gamma}\tau)^{-1/4}$ and $\psi_\tau(q_0(\tau)) = (4 e \tilde{\gamma}\tau)^{-1/4}$. Let $\tau_* = \tau_*(\tilde{\gamma})$. Then $q_0(\tau) \ge q_*$ iff $\tau \le \tau_*$, so
$$
\sup_{k > K} q_k e^{-\tilde{\gamma}\tau q_k^4} \le \sup_{q \ge q_*} \psi_\tau(q) =
\begin{cases}
e^{-1/4} (4\tilde{\gamma})^{-1/4} \tau^{-1/4}, & 0 < \tau \le \tau_*, \\
q_* e^{-\tilde{\gamma} q_*^4 \tau}, & \tau > \tau_*.
\end{cases}
$$
Measurability follows because $\sup_{k>K}$ is a countable supremum of continuous functions. Integrating the right-hand side over $(0, h)$ gives $\frac{4}{3} e^{-1/4} (4\tilde{\gamma})^{-1/4} h^{3/4}$ for $h \le \tau_*$. At $h = \tau_*$, $(4\tilde{\gamma})^{-1/4} (4\tilde{\gamma} q_*^4)^{-3/4} = (4\tilde{\gamma} q_*^3)^{-1}$, so the integral over $(0, \tau_*)$ equals $\frac{e^{-1/4}}{3\tilde{\gamma} q_*^3}$. For $h > \tau_*$, adding $\int_{\tau_*}^h q_* e^{-\tilde{\gamma} q_*^4 \tau}\,d\tau = \frac{e^{-1/4} - e^{-\tilde{\gamma} q_*^4 h}}{\tilde{\gamma} q_*^3}$ yields $\frac{\frac{4}{3}e^{-1/4} - e^{-\tilde{\gamma} q_*^4 h}}{\tilde{\gamma} q_*^3}$. Continuity, strict monotonicity, and $\lim_{h \downarrow 0} \mathcal{I}(\tilde{\gamma}, h) = 0$ follow because the integrand is strictly positive and in $L^1(0, h)$. $\square$

Let $\mathcal{L} := -\partial_x^4 - \partial_x^2$, acting diagonally in Fourier space by $(\mathcal{L} a)_k = \lambda_k a_k$, and $(e^{\mathcal{L} t} a)_k := e^{\lambda_k t} a_k$ for $t \ge 0$. Note that for $u \in X_\nu$, $u u_x = \frac{1}{2}(u^2)_x$ has zero mean and $k$-th Fourier coefficient $\frac{i q_k}{2}(a * a)_k$ for $k \ne 0$ (since the $k = 0$ mode of $u^2$ vanishes upon differentiation). Thus the Fourier form of (1.1) is
$$
\dot{a}_k = f_k(a) := \lambda_k a_k - \frac{i q_k}{2} (a * a)_k \qquad (k \in \mathbb{Z} \setminus \{0\}),
\tag{2.2}
$$
and the mild (Duhamel) formulation is
$$
a_k(t) = e^{\lambda_k t} a_k(0) - \frac{i q_k}{2} \int_0^t e^{\lambda_k (t - s)} (a(s) * a(s))_k\,ds \qquad (k \in \mathbb{Z} \setminus \{0\}).
\tag{2.3}
$$

**Lemma 3 (Local well-posedness, regularity, and $L^2$ stability/uniqueness).**
1. *(Maximal mild solution in $X_\nu$.)* For every $a_0 \in X_\nu$, there exist $T_{\max} \in (0, \infty]$ and a unique continuous map $a \in C([0, T_{\max}), X_\nu)$ satisfying (2.3) on $[0, T_{\max})$ with $a(0) = a_0$, such that if $T_{\max} < \infty$ then $\limsup_{t \uparrow T_{\max}} \|a(t)\|_\nu = +\infty$.
2. *(Classical regularity.)* For any $T > 0$ and any $a \in C([0, T], X_\nu)$ satisfying (2.3), each $a_k$ belongs to $C^1([0, T])$ and satisfies (2.2). The associated function $u(t, x) = \sum_{k \ne 0} a_k(t) e^{i q_k x}$ has continuous $\partial_t u$ and $\partial_x^j u$ ($j \ge 0$) on $[0, T] \times \mathbb{R}$ and satisfies (1.1) classically everywhere on $[0, T] \times \mathbb{R}$.
3. *($L^2$-Lipschitz stability.)* If $u, v \in C([0, T], X_\nu)$ satisfy (2.3) and $M_1 := \sup_{t \in [0, T]} \|u_x(t)\|_\infty$, then for all $t \in [0, T]$,
   $$
   \|v(t) - u(t)\|_2 \le e^{(\frac{1}{4} + \frac{1}{2} M_1) t} \|v(0) - u(0)\|_2.
   $$
4. *(Uniqueness in $C([0, T], X)$.)* If $u, v \in C([0, T], X)$ both satisfy the $L^2$ mild equation $w_k(t) = e^{\lambda_k t} w_k(0) - \frac{i q_k}{2} \int_0^t e^{\lambda_k(t-s)} \widehat{(w(s)^2)}_k\,ds$ for all $k \ne 0$ and $t \in [0, T]$, with $u(0) = v(0)$, then $u = v$ on $[0, T]$. In particular, any solution in $C([0, T], X_\nu)$ coincides with $\varphi_t(u(0))$.
5. *($O(2)$-equivariance.)* If $u \in C([0, T], X_\nu)$ satisfies (2.3) and $g \in O(2)$, then $t \mapsto g u(t)$ belongs to $C([0, T], X_\nu)$ and satisfies (2.3) with initial value $g u(0)$; in particular, $\varphi_t(g u(0)) = g \varphi_t(u(0))$ for all $t \in [0, T]$.

*Proof.*
(1) For $\tau > 0$, set $\kappa(\tau) := \sup_{k \ge 1} q_k e^{\lambda_k \tau} \le q_K e^{\tau/4} + \sup_{k > K} q_k e^{\lambda_k \tau}$, so $J(\delta) := \int_0^\delta \kappa(\tau)\,d\tau \le q_K e^{\delta/4}\delta + I_K^{(0)}(\delta) \to 0$ as $\delta \downarrow 0$ by Lemma 2. Since $e^{\lambda_k t} \le e^{t/4}$ for all $k \ne 0$ and $t \ge 0$, for any $b \in X_\nu$ we have $\|e^{\mathcal{L} t} b\|_\nu \le e^{t/4}\|b\|_\nu$, and $t \mapsto e^{\mathcal{L} t} b$ is continuous in $X_\nu$ by dominated convergence. For any $g \in C([0, \delta], X_\nu)$ with $M_g := \sup_{[0,\delta]} \|g\|_\nu$, define $(\mathcal{D} g)_k(t) := -\frac{i q_k}{2}\int_0^t e^{\lambda_k(t-s)} g_k(s)\,ds$. Reality holds since $\overline{-i q_k} = -i q_{-k}$ and $\overline{g_k} = g_{-k}$. By Tonelli's theorem, $\|\mathcal{D} g(t)\|_\nu \le \frac{1}{2} J(t) M_g$. To verify continuity of $\mathcal{D} g$ in $X_\nu$: for $0 \le t_1 < t_2 \le \delta$,
$$
(\mathcal{D} g)(t_2) - (\mathcal{D} g)(t_1) = \bigl(e^{\mathcal{L}(t_2 - t_1)} - I\bigr) (\mathcal{D} g)(t_1) + r(t_1, t_2),
$$
where $r_k(t_1, t_2) = -\frac{i q_k}{2}\int_{t_1}^{t_2} e^{\lambda_k(t_2 - s)} g_k(s)\,ds$ satisfies $\|r(t_1, t_2)\|_\nu \le \frac{1}{2} J(t_2 - t_1) M_g$. Fixing $t_1$ and letting $t_2 \downarrow t_1$ gives right-continuity by dominated convergence. Fixing $t_2 > 0$ and any $\eta \in (0, t_2)$, for $t_1 \in (t_2 - \eta, t_2)$ we write $\mathcal{D} g(t_2) - \mathcal{D} g(t_1) = (e^{\mathcal{L}\eta} - e^{\mathcal{L}(t_1 - t_2 + \eta)})\mathcal{D} g(t_2 - \eta) + r(t_2 - \eta, t_2) - r(t_2 - \eta, t_1)$; letting $t_1 \uparrow t_2$ gives $\limsup \|\mathcal{D} g(t_2) - \mathcal{D} g(t_1)\|_\nu \le J(\eta) M_g$, and letting $\eta \downarrow 0$ gives left-continuity.

Given $R_0 \ge \|a_0\|_\nu$, set $R := 2 e^{1/4} R_0 + 1$ and choose $\delta = \delta(R_0) \in (0, 1]$ such that $R J(\delta) \le \frac{1}{2}$. On the closed ball $\mathcal{B} := \{a \in C([0, \delta], X_\nu) : \sup_{[0,\delta]} \|a(t)\|_\nu \le R\}$, the map $\Gamma(a)(t) := e^{\mathcal{L} t} a_0 + \mathcal{D}(a * a)(t)$ maps $\mathcal{B}$ into $\mathcal{B}$ because $\|a * a\|_\nu \le R^2$ gives $\|\Gamma(a)(t)\|_\nu \le e^{1/4} R_0 + \frac{1}{2} J(\delta) R^2 \le \frac{R}{2} + \frac{R}{4} < R$ (and $a * a \in C([0, \delta], X_\nu)$ by Lemma 1(1)). For $a, b \in \mathcal{B}$, $a * a - b * b = (a - b) * (a + b)$, so $\|\Gamma(a) - \Gamma(b)\|_{C([0,\delta], X_\nu)} \le \frac{1}{2} J(\delta) (2R) \|a - b\|_{C([0,\delta], X_\nu)} \le \frac{1}{2}\|a - b\|_{C([0,\delta], X_\nu)}$. Banach's contraction principle yields a unique fixed point in $\mathcal{B}$. The same estimate (with $R$ replaced by $\max(\sup\|a\|_\nu, \sup\|b\|_\nu)$ on a short subinterval) gives uniqueness of any two solutions in $C([0, T], X_\nu)$ with the same initial data. Since $\delta(R_0)$ depends only on $R_0$, standard continuation yields the maximal interval $[0, T_{\max})$: if $T_{\max} < \infty$ and $\sup_{t \in [0, T_{\max})} \|a(t)\|_\nu \le R_0 < \infty$, note $T_{\max} \ge \delta(R_0)$ (since $\|a_0\|_\nu \le R_0$), so starting from $a(T_{\max} - \delta(R_0)/2)$ extends the solution past $T_{\max}$, a contradiction.

(2) Let $R := \sup_{t \in [0, T]} \|a(t)\|_\nu < \infty$. For each $k \ne 0$, $s \mapsto (a(s) * a(s))_k$ is continuous (since $|(a*a - b*b)_k| \le \|a*a - b*b\|_\nu$), so differentiating (2.3) gives $a_k \in C^1([0, T])$ and (2.2). Furthermore, $|a_k(t)| \le R \nu^{-|k|}$ and $|(a(t)*a(t))_k| \le R^2 \nu^{-|k|}$, so $|\dot{a}_k(t)| \le (q_k^4 + q_k^2) R \nu^{-|k|} + \frac{|q_k|}{2} R^2 \nu^{-|k|}$, and $|q_k|^j |a_k(t)| \le |q_k|^j R \nu^{-|k|}$. Both bounds are summable over $k \ne 0$ uniformly in $(t, x) \in [0, T] \times \mathbb{R}$. By the Weierstrass M-test, $\partial_t u$ and $\partial_x^j u$ exist, are continuous on $[0, T] \times \mathbb{R}$, and are obtained by term-by-term differentiation; likewise $u^2 = \sum_{k \in \mathbb{Z}} \bigl(\sum_{m \notin \{0,k\}} a_m a_{k-m}\bigr) e^{i q_k x}$ (with $q_0 := 0$) differentiates term by term to $2 u u_x$, so (2.2) gives (1.1) pointwise.

(3) Set $w := v - u$. By (2), $w$ and $w_t$ are continuous and $w_t + w_{xxxx} + w_{xx} + (u w)_x + \frac{1}{2}(w^2)_x = 0$. Differentiating $\frac{1}{2}\|w\|_2^2$ under the integral sign and integrating by parts on the periodic interval $[0, L]$ gives
$$
\frac{1}{2}\frac{d}{dt}\|w\|_2^2 = \sum_{k \ne 0} \lambda_k |w_k|^2 - \frac{1}{2}\langle u_x, w^2 \rangle - \frac{1}{3L}\int_0^L (w^3)_x\,dx \le \left(\frac{1}{4} + \frac{1}{2} M_1\right) \|w\|_2^2,
$$
where we used $-\langle (u w)_x, w \rangle = \langle u w, w_x \rangle = \frac{1}{2}\langle u, (w^2)_x \rangle = -\frac{1}{2}\langle u_x, w^2 \rangle$ and $\int_0^L (w^3)_x\,dx = 0$. Grönwall's inequality gives $\|w(t)\|_2^2 \le e^{(\frac{1}{2} + M_1)t} \|w(0)\|_2^2$.

(4) For any $g \in L^1(0, L)$, $|\hat{g}_k| \le \frac{1}{L}\|g\|_{L^1}$. For $\tau \in (0, 1]$, put $h_\tau(q) := q^2 e^{-2\gamma \tau q^4}$; it increases on $[0, q_0]$ and decreases on $[q_0, \infty)$ with $q_0 = (4\gamma\tau)^{-1/4}$ and $h_\tau(q_0) = (4 e \gamma \tau)^{-1/2}$. Comparing the sum over $k > K$ with the integral (separating at most the two indices straddling $q_0$) yields
$$
\sum_{k=K+1}^\infty q_k^2 e^{2\lambda_k \tau} \le \sum_{k=K+1}^\infty h_\tau(q_k) \le 2 h_\tau(q_0) + \frac{1}{q_1}\int_0^\infty q^2 e^{-2\gamma\tau q^4}\,dq \le C_0 \tau^{-3/4},
$$
since the substitution $y = (2\gamma\tau)^{1/4} q$ shows the integral is a constant times $\tau^{-3/4}$ and $\tau^{-1/2} \le \tau^{-3/4}$ on $(0, 1]$. Including the finite sum $1 \le k \le K$ (bounded by $K q_K^2 e^{1/2}$) gives $\bigl(\sum_{k \ne 0} q_k^2 e^{2\lambda_k \tau}\bigr)^{1/2} \le C_1 \tau^{-3/8}$ for all $\tau \in (0, 1]$. Let $M_2 := \sup_{[0,T]} (\|u\|_2 + \|v\|_2)$. For $g(s) = u(s)^2 - v(s)^2$, Cauchy–Schwarz gives $\frac{1}{L}\|g(s)\|_{L^1} \le M_2 \|u(s) - v(s)\|_2$. By Minkowski's integral inequality, if $u = v$ on $[0, t_0]$, then for $t \in [t_0, \min(T, t_0 + \delta)]$ with $\delta \in (0, 1]$,
$$
\|u(t) - v(t)\|_2 \le \frac{1}{2} \int_{t_0}^t C_1 (t - s)^{-3/8} M_2 \|u(s) - v(s)\|_2\,ds \le \frac{4}{5} C_1 M_2 \delta^{5/8} \sup_{[t_0, \min(T, t_0+\delta)]} \|u - v\|_2.
$$
Choosing $\delta \in (0, 1]$ with $\frac{4}{5} C_1 M_2 \delta^{5/8} \le \frac{1}{2}$ forces $u = v$ on $[t_0, \min(T, t_0 + \delta)]$; iterating finitely many times gives $u = v$ on $[0, T]$.

(5) By Lemma 1(5), $t \mapsto g u(t)$ lies in $C([0, T], X_\nu)$. By (2), $u$ solves (1.1) classically; for $v = \tau_s u$ this is immediate by translation invariance, and for $v(t, x) = -u(t, -x)$ the chain rule gives $v_t = -u_t$, $v_x = u_x$ (so $v v_x = -u u_x$), $v_{xx} = -u_{xx}$, and $v_{xxxx} = -u_{xxxx}$ evaluated at $(t, -x)$, so $v$ also solves (1.1) classically. Since $O(2)$ is generated by $\{\tau_s\}$ and $R$, $g u$ solves (1.1) classically, hence its Fourier coefficients satisfy (2.2) and therefore (2.3); applying (4) gives $\varphi_t(g u(0)) = g \varphi_t(u(0))$. $\square$

---

## 3. Chebyshev-Gauss defect and spatial-grid bounds

Let $T_j(s) = \cos(j \arccos s)$ ($j \ge 0$, $s \in [-1, 1]$) denote the Chebyshev polynomials of the first kind, so $|T_j(s)| \le 1$, $T_j(-1) = (-1)^j$, and $T_j(1) = 1$. On a substep $[0, h]$ ($h > 0$), we set $s = \frac{2t}{h} - 1 \in [-1, 1]$, so $\frac{d}{dt} = \frac{2}{h}\frac{d}{ds}$.

**Lemma 4 (Chebyshev differentiation, Parseval supremum bound, convolution matrix, and grid bounds).**
1. *(Differentiation.)* If $g(s) = \sum_{j=0}^p c_j T_j(s)$ ($p \ge 1$), then $g'(s) = \sum_{j=0}^{p-1} b_j T_j(s)$, where $b_{p+1} = b_p = 0$, $b_j = b_{j+2} + 2(j+1) c_{j+1}$ for $j = p - 1, \dots, 1$, and $b_0 = \frac{1}{2} b_2 + c_1$.
2. *(Chebyshev-Gauss Parseval bound.)* Let $P \ge 0$, $N_c := P + 1$, and $s_m := \cos\frac{(2m+1)\pi}{2 N_c}$ for $m = 0, \dots, P$. For every complex-valued polynomial $g(s) = \sum_{j=0}^P g_j T_j(s)$ of degree at most $P$,
   $$
   \sup_{s \in [-1, 1]} |g(s)|^2 \le \frac{2P + 1}{P + 1} \sum_{m=0}^P |g(s_m)|^2.
   \tag{3.1}
   $$
3. *(Real linearized convolution matrix.)* For $a \in X_M$ (with $a_0 := 0$ and $a_j := 0$ for $|j| > M$) and $\psi \in X_{M_\psi}$ with real packing $(x_1, \dots, x_{M_\psi}, y_1, \dots, y_{M_\psi})^\top$ ($\psi_m = x_m + i y_m$), writing $\alpha = a_{k-m} = \alpha_r + i\alpha_i$ and $\beta = a_{k+m} = \beta_r + i\beta_i$, we have for $1 \le k \le M_\psi$:
   $$
   \mathrm{Re}\bigl(i q_k (a * \psi)_k\bigr) = -q_k \sum_{m=1}^{M_\psi} \bigl((\alpha_i + \beta_i) x_m + (\alpha_r - \beta_r) y_m\bigr),
   $$
   $$
   \mathrm{Im}\bigl(i q_k (a * \psi)_k\bigr) = q_k \sum_{m=1}^{M_\psi} \bigl((\alpha_r + \beta_r) x_m + (\beta_i - \alpha_i) y_m\bigr).
   $$
4. *(Spatial-grid bound.)* For any $L$-periodic $C^1$ function $\phi : \mathbb{R} \to \mathbb{R}$ and integer $N_x \ge 1$, setting $x_j := j L / N_x$ ($j = 0, \dots, N_x - 1$),
   $$
   \sup_{x \in \mathbb{R}} \phi(x) \le \max_{0 \le j < N_x} \phi(x_j) + \frac{L}{2 N_x} \|\phi'\|_\infty.
   $$

*Proof.*
(1) From $T_0' = 0$, $T_1' = T_0$, $T_2' = 4 T_1$, and the standard identity $\frac{T_{l+1}'}{l+1} - \frac{T_{l-1}'}{l-1} = 2 T_l$ ($l \ge 2$, immediate from $\sin((l+1)\theta) - \sin((l-1)\theta) = 2\sin\theta\cos(l\theta)$), induction gives $T_l' = 2l \sum_{r} T_r$ summed over $1 \le r \le l - 1$ with $l - r$ odd, plus $l T_0$ when $l$ is odd. The stated backward recurrence reproduces these exact coefficients for each basis element $T_l$, and extends by linearity.
(2) For any integer $1 \le r \le 2 N_c - 1$, $\sin\frac{r\pi}{2 N_c} \ne 0$, and telescoping $2\sin\frac{r\pi}{2N_c}\cos\frac{r(2m+1)\pi}{2N_c} = \sin\frac{r(m+1)\pi}{N_c} - \sin\frac{r m \pi}{N_c}$ gives $\sum_{m=0}^{N_c-1} \cos\frac{r(2m+1)\pi}{2 N_c} = \frac{\sin(r\pi)}{2\sin(r\pi/(2N_c))} = 0$. Since $T_j(s_m) T_l(s_m) = \frac{1}{2}\bigl(\cos\frac{|j-l|(2m+1)\pi}{2N_c} + \cos\frac{(j+l)(2m+1)\pi}{2N_c}\bigr)$ and $j + l \le 2P = 2N_c - 2 < 2N_c$ for $0 \le j, l \le P$, we obtain $\sum_{m=0}^P T_j(s_m) T_l(s_m) = N_c$ if $j = l = 0$, $N_c / 2$ if $1 \le j = l \le P$, and $0$ if $j \ne l$. Expanding $\sum_{m=0}^P |g(s_m)|^2$ gives $\frac{1}{N_c}\sum_{m=0}^P |g(s_m)|^2 = |g_0|^2 + \frac{1}{2}\sum_{j=1}^P |g_j|^2$. By $|T_j(s)| \le 1$ and Cauchy–Schwarz,
$$
|g(s)|^2 \le \left(1 \cdot |g_0| + \sum_{j=1}^P \sqrt{2} \cdot \frac{|g_j|}{\sqrt{2}}\right)^2 \le (1 + 2P)\left(|g_0|^2 + \frac{1}{2}\sum_{j=1}^P |g_j|^2\right) = \frac{2P + 1}{P + 1} \sum_{m=0}^P |g(s_m)|^2.
$$
(3) Splitting $(a * \psi)_k = \sum_{m=1}^{M_\psi} (a_{k-m} \psi_m + a_{k+m} \overline{\psi_m})$ (using $\psi_{-m} = \overline{\psi_m}$ and $a_0 = 0$), expanding $\alpha(x_m + i y_m) + \beta(x_m - i y_m)$, and multiplying by $i q_k$ gives the two formulas directly.
(4) By $L$-periodicity, for every $x \in \mathbb{R}$ there exist $j \in \{0, \dots, N_x - 1\}$ and $m \in \mathbb{Z}$ with $|x - (x_j + m L)| \le \frac{L}{2 N_x}$; the mean value theorem gives $\phi(x) \le \phi(x_j) + \frac{L}{2 N_x}\|\phi'\|_\infty$. (Applying this to $\pm \phi$ also bounds $\|\phi\|_\infty$.) $\square$

---

## 4. Single-substep a posteriori enclosure and matrix-ball propagation

On a substep $[0, h]$ ($h > 0$), let $d := 2K$, and suppose we are given:
- a polynomial-in-time reference $\bar{u}(t) \in X_M$ of degree $p_u \ge 1$, $\bar{a}_k(t) = \sum_{j=0}^{p_u} c_{k,j} T_j(\frac{2t}{h} - 1)$ ($1 \le k \le M$);
- $d$ polynomial-in-time tangent trajectories $\bar{\psi}_0, \dots, \bar{\psi}_{d-1} : [0, h] \to X_{M_\psi}$ of degree $p_\psi \ge 1$, $\bar{\psi}_{r,k}(t) = \sum_{j=0}^{p_\psi} \psi_{r,k,j} T_j(\frac{2t}{h} - 1)$ ($1 \le k \le M_\psi$);
- nonnegative bounds $\zeta_0, \dots, \zeta_{d-1} \ge 0$ and a parameter vector $z \in \prod_{r=0}^{d-1} [-\zeta_r, \zeta_r]$.

Set $\bar{v}(t) := \sum_{r=0}^{d-1} z_r \bar{\psi}_r(t) \in X_{M_\psi}$ and $\tilde{u}(t) := \bar{u}(t) + \bar{v}(t) \in X_M$. The exact PDE defect of $\tilde{u}$ is
$$
D(t) := \tilde{u}_t + \tilde{u}_{xxxx} + \tilde{u}_{xx} + \tfrac{1}{2}(\tilde{u}^2)_x = d_u(t) + \sum_{r=0}^{d-1} z_r d_{\psi, r}(t) + \tfrac{1}{2}(\bar{v}(t)^2)_x,
\tag{4.1}
$$
where, in Fourier modes,
$$
d_{u,k} = \dot{\bar{a}}_k - \lambda_k \bar{a}_k + \frac{i q_k}{2}(\bar{a} * \bar{a})_k \quad (1 \le |k| \le 2M), \qquad
d_{\psi,r,k} = \dot{\bar{\psi}}_{r,k} - \lambda_k \bar{\psi}_{r,k} + i q_k (\bar{a} * \bar{\psi}_r)_k \quad (1 \le |k| \le M + M_\psi),
$$
and both vanish for larger $|k|$. Since $d_{u,k}$ has degree at most $2 p_u$ and $d_{\psi,r,k}$ has degree at most $p_u + p_\psi$, Lemma 4(1)–(3) yields rigorous upper bounds $\hat{d}_{u,k} \ge \sup_{[0,h]} |d_{u,k}(t)|$ for $1 \le k \le M$ and $\hat{d}_{\psi,r,k} \ge \sup_{[0,h]} |d_{\psi,r,k}(t)|$ for $1 \le k \le M_\psi$. Setting $U_{\mathrm{var},k} := \sum_{j=1}^{p_u} |c_{k,j}|$, $U_k := |c_{k,0}| + U_{\mathrm{var},k}$ ($1 \le k \le M$, $U_k := 0$ for $k > M$),
$$
\Psi_{r,k} := \left(\Bigl(\sum_{j=0}^{p_\psi} |\mathrm{Re}\,\psi_{r,k,j}|\Bigr)^2 + \Bigl(\sum_{j=0}^{p_\psi} |\mathrm{Im}\,\psi_{r,k,j}|\Bigr)^2\right)^{1/2}, \qquad
V_k := \sum_{r=0}^{d-1} \zeta_r \Psi_{r,k} \quad (1 \le k \le M_\psi),
$$
we have $\sup_{[0,h]} |\bar{a}_k(t)| \le U_k$ and $\sup_{[0,h]} |\bar{v}_k(t)| \le V_k$. For the truncated-mode tails where $\bar{a}_k = 0$ or $\bar{\psi}_{r,k} = 0$,
$$
\sup_{[0,h]} |d_{u,k}(t)| \le \hat{d}_{u,k} := \frac{q_k}{2} \sum_{m=k-M}^M U_{k-m} U_m \qquad (M < k \le 2M),
$$
$$
\sup_{[0,h]} \left|\sum_{r=0}^{d-1} z_r d_{\psi,r,k}(t)\right| = q_k \sup_{[0,h]} |(\bar{a} * \bar{v})_k(t)| \le \hat{d}_{\mathrm{tail},k} := q_k \sum_{m=1}^{M_\psi} (U_{k-m} + U_{k+m}) V_m \qquad (M_\psi < k \le M + M_\psi),
$$
since $k - m \ge 1$ for $k > M_\psi \ge m$. Put $V_\infty := 2\sum_{k=1}^{M_\psi} V_k$, $V'_\infty := 2\sum_{k=1}^{M_\psi} q_k V_k$, $V'_2 := (2\sum_{k=1}^{M_\psi} q_k^2 V_k^2)^{1/2}$, and $V_\nu := 2\sum_{k=1}^{M_\psi} \nu^k V_k$. Since $\frac{1}{2}(\bar{v}^2)_x = \bar{v} \bar{v}_x$, we have $\|\frac{1}{2}(\bar{v}^2)_x\|_2 \le V_\infty V'_2$, and by the triangle inequality, $\sup_{[0,h]} \|D(t)\|_2 \le \delta_2$ where
$$
\delta_2 := \left(2\sum_{k=1}^{2M} \hat{d}_{u,k}^2\right)^{1/2}
+ \sum_{r=0}^{d-1} \zeta_r \left(2\sum_{k=1}^{M_\psi} \hat{d}_{\psi,r,k}^2\right)^{1/2}
+ \left(2\sum_{k=M_\psi+1}^{M+M_\psi} \hat{d}_{\mathrm{tail},k}^2\right)^{1/2}
+ V_\infty V'_2.
$$
Likewise, since $\int_0^t e^{\lambda_k(t-s)}\,ds \le |\lambda_k|^{-1}$ for $k > K$, Lemma 1(1) and Lemma 2 give, for all $t \in [0, h]$,
$$
\sum_{|k|>K} \nu^{|k|} \int_0^t e^{\lambda_k(t-s)} |D_k(s)|\,ds \le \delta_H
:= 2\sum_{k=K+1}^{2M} \frac{\nu^k \hat{d}_{u,k}}{|\lambda_k|}
+ 2\sum_{r=0}^{d-1} \zeta_r \sum_{k=K+1}^{M_\psi} \frac{\nu^k \hat{d}_{\psi,r,k}}{|\lambda_k|}
+ 2\sum_{k=M_\psi+1}^{M+M_\psi} \frac{\nu^k \hat{d}_{\mathrm{tail},k}}{|\lambda_k|}
+ \frac{1}{2} I_K^{(0)}(h) V_\nu^2.
$$
Writing $u^{(0)}(x) := 2\sum_{k=1}^M (\mathrm{Re}\,c_{k,0}\cos(q_k x) - \mathrm{Im}\,c_{k,0}\sin(q_k x))$, Lemma 4(4) (with $N_x = 128$) and Lemma 1(2) yield upper bounds $U_\infty \ge \sup_{[0,h]} \|\tilde{u}\|_\infty$, $U'_\infty \ge \sup_{[0,h]} \|\tilde{u}_x\|_\infty$, and $U'_{\mathrm{neg}} \ge \max\bigl(0, \sup_{[0,h]\times\mathbb{R}} (-\tilde{u}_x)\bigr)$ by adding the Lipschitz term $\frac{L}{2N_x} \cdot 2\sum_{k=1}^M q_k^j |c_{k,0}|$ ($j = 1$ for $u^{(0)}$, $j = 2$ for $u^{(0)}_x$), the time-variation bound $2\sum_{k=1}^M q_k^{j-1} U_{\mathrm{var},k}$, and $V_\infty$ (resp. $V'_\infty$). Also $\sup_{[0,h]} \|\tilde{u}(t)\|_\nu \le \tilde{U}_\nu := 2\sum_{k=1}^M \nu^k U_k + V_\nu$.

**Lemma 5 (Single-substep a posteriori enclosure).** *Let $u(0) = \tilde{u}(0) + w(0) \in X_\nu$ with $\|P_L w(0)\|_2 \le \varepsilon_L$, $\|P_H w(0)\|_2 \le \rho_2$, and $\|P_H w(0)\|_\nu \le \rho_\nu$. Let $\delta_2, \delta_H, U_\infty, U'_\infty, U'_{\mathrm{neg}}, \tilde{U}_\nu$ be valid upper bounds as above (with $U'_{\mathrm{neg}} \ge 0$), and define*
$$
\mu_0 := \frac{1}{4} + \frac{1}{2}\bigl(U'_{\mathrm{neg}} + C'_{H,\nu} \rho_\nu\bigr) > 0,
$$
$$
\tilde{E} := e^{\mu_0 h} \varepsilon_L + \frac{e^{\mu_0 h} - 1}{\mu_0} \delta_2 + e^{\mu_0 h} \left( U'_\infty \frac{1 - e^{-|\lambda_{K+1}| h}}{|\lambda_{K+1}|} + \bigl(U_\infty + \nu^{-(K+1)} \rho_\nu\bigr) I_K^{(0)}(h) \right) \rho_2,
$$
*$\kappa_0 := I_K^{(0)}(h) \tilde{U}_\nu$, and $\kappa_\mu := I_K^{(\mu_H)}(h) \tilde{U}_\nu$. Suppose $\kappa_0 < 1$, $\kappa_\mu < 1$, and there exist real numbers $A_H \ge 0$ and $B_H > 0$ such that*
$$
\rho_\nu + \kappa_\mu A_H \le A_H, \qquad
\delta_H + \kappa_0 C_{L,\nu} \tilde{E} + \kappa_0 B_H + \frac{1}{2} I_K^{(0)}(h) \bigl(C_{L,\nu} \tilde{E} + A_H + B_H\bigr)^2 < B_H.
\tag{4.2}
$$
*Then the maximal solution $u$ of (2.3) in $X_\nu$ starting at $u(0)$ satisfies $T_{\max} > h$, and writing $w(t) := u(t) - \tilde{u}(t) = w_L(t) + w_H(t)$, we have for all $t \in [0, h]$:*
$$
\|w_L(t)\|_2 \le \tilde{E}, \qquad
\|w_H(t)\|_\nu < A_H e^{-\mu_H t} + B_H, \qquad
\|w_H(t)\|_2 \le \min\!\left(e^{-|\lambda_{K+1}| t} \rho_2 + \tilde{E},\; \frac{\nu^{-(K+1)}}{\sqrt{2}}\bigl(A_H e^{-\mu_H t} + B_H\bigr)\right).
$$

*Proof.* Let $u \in C([0, T_{\max}), X_\nu)$ be the maximal solution from Lemma 3(1), and put $I := [0, T_{\max}) \cap [0, h]$. By Lemma 3(2), $u$ is a classical solution on $I$, and $w = u - \tilde{u}$ satisfies
$$
w_t + w_{xxxx} + w_{xx} + (\tilde{u} w)_x + \tfrac{1}{2}(w^2)_x = -D.
\tag{4.3}
$$
*Step 1 ($L^2$ estimate on $\tilde{w}$).* Define $w_{\mathrm{free}}(t) := e^{\mathcal{L} t} w_H(0) \in X_H$ for $t \in [0, h]$. Since $w_H(0) \in X_\nu$ and $\lambda_k < 0$ for $|k| > K$, we have $|w_{\mathrm{free},k}(t)| \le |w_k(0)|$ and $|\dot{w}_{\mathrm{free},k}(t)| = |\lambda_k| e^{\lambda_k t} |w_k(0)| \le q_k^4 \rho_\nu \nu^{-|k|}$, so by the Weierstrass M-test $w_{\mathrm{free}}$ has continuous $\partial_t w_{\mathrm{free}}$ and $\partial_x^j w_{\mathrm{free}}$ ($j \ge 0$) and satisfies $\partial_t w_{\mathrm{free}} + \partial_x^4 w_{\mathrm{free}} + \partial_x^2 w_{\mathrm{free}} = 0$. Moreover, for all $t \in [0, h]$:
- $\|w_{\mathrm{free}}(t)\|_2 \le e^{-|\lambda_{K+1}| t} \rho_2$ (since $\lambda_k \le -|\lambda_{K+1}|$ for $|k| > K$);
- $\|w_{\mathrm{free},x}(t)\|_2 = \bigl(\sum_{|k|>K} q_k^2 e^{2\lambda_k t} |w_k(0)|^2\bigr)^{1/2} \le \bigl(\sup_{k>K} q_k e^{\lambda_k t}\bigr) \rho_2$ for $t > 0$;
- $\|w_{\mathrm{free}}(t)\|_\infty \le \nu^{-(K+1)} \rho_\nu$ and $\|w_{\mathrm{free},x}(t)\|_\infty \le C'_{H,\nu} \rho_\nu$ by Lemma 1(3), since $\|w_{\mathrm{free}}(t)\|_\nu \le \rho_\nu$.

Set $\tilde{w} := w - w_{\mathrm{free}}$, so $\tilde{w}(0) = w_L(0)$ and $\|\tilde{w}(0)\|_2 \le \varepsilon_L$. Expanding $\frac{1}{2}(w_{\mathrm{free}} + \tilde{w})^2$ in (4.3) gives
$$
\tilde{w}_t + \tilde{w}_{xxxx} + \tilde{w}_{xx} + \bigl((\tilde{u} + w_{\mathrm{free}})\tilde{w}\bigr)_x + \tfrac{1}{2}(\tilde{w}^2)_x = -D - \tilde{u}_x w_{\mathrm{free}} - (\tilde{u} + w_{\mathrm{free}}) w_{\mathrm{free},x}.
$$
Taking the inner product with $\tilde{w}$ and integrating by parts as in Lemma 3(3) (using $\langle \mathcal{L}\tilde{w}, \tilde{w}\rangle \le \frac{1}{4}\|\tilde{w}\|_2^2$, $-\langle ((\tilde{u}+w_{\mathrm{free}})\tilde{w})_x, \tilde{w}\rangle = -\frac{1}{2}\langle \tilde{u}_x + w_{\mathrm{free},x}, \tilde{w}^2\rangle$, and $\langle (\tilde{w}^2)_x, \tilde{w}\rangle = 0$), we obtain
$$
\frac{1}{2}\frac{d}{dt}\|\tilde{w}(t)\|_2^2 \le \mu_0 \|\tilde{w}(t)\|_2^2 + \|\tilde{w}(t)\|_2 F(t),
$$
where $F(t) := \delta_2 + U'_\infty \|w_{\mathrm{free}}(t)\|_2 + (U_\infty + \nu^{-(K+1)} \rho_\nu) \|w_{\mathrm{free},x}(t)\|_2 \ge 0$ is continuous on $[0, h]$. For any $\eta > 0$, $\phi_\eta(t) := (\|\tilde{w}(t)\|_2^2 + \eta^2)^{1/2}$ is $C^1$ on $I$ and satisfies $\phi_\eta'(t) \le \mu_0 \phi_\eta(t) + F(t)$ (since $\mu_0 > 0$, $F \ge 0$, and $\|\tilde{w}\|_2 \le \phi_\eta$). Multiplying by $e^{-\mu_0 t}$, integrating over $[0, t]$, and letting $\eta \downarrow 0$ yields
$$
\|\tilde{w}(t)\|_2 \le e^{\mu_0 t} \varepsilon_L + \int_0^t e^{\mu_0(t-s)} F(s)\,ds.
$$
Using $e^{\mu_0(t-s)} \le e^{\mu_0 t}$ on the $w_{\mathrm{free}}$ terms, $\int_0^t e^{-|\lambda_{K+1}| s}\,ds \le \frac{1 - e^{-|\lambda_{K+1}| h}}{|\lambda_{K+1}|}$, Lemma 2, and $t \le h$, we get $\|\tilde{w}(t)\|_2 \le \tilde{E}$ for all $t \in I$. Since $P_L w_{\mathrm{free}} = 0$, $w_L = P_L \tilde{w}$ satisfies $\|w_L(t)\|_2 \le \tilde{E}$, and $w_H = w_{\mathrm{free}} + P_H \tilde{w}$ satisfies $\|w_H(t)\|_2 \le e^{-|\lambda_{K+1}| t} \rho_2 + \tilde{E}$.

*Step 2 ($X_\nu$ tail bootstrap).* For each $|k| > K$, multiplying the $k$-th Fourier mode of (4.3) by $e^{-\lambda_k s}$ and integrating over $[0, t]$ gives
$$
w_k(t) = e^{\lambda_k t} w_k(0) - \int_0^t e^{\lambda_k(t-s)} \Bigl(D_k(s) + i q_k (\tilde{a}(s) * w_L(s))_k + i q_k (\tilde{a}(s) * w_H(s))_k + \tfrac{i q_k}{2}(w(s) * w(s))_k\Bigr)\,ds.
$$
At $t = 0$, $\|w_H(0)\|_\nu \le \rho_\nu \le A_H < A_H + B_H$ by (4.2) and $B_H > 0$. Suppose for contradiction that the set $S := \{t \in I : \|w_H(t)\|_\nu \ge A_H e^{-\mu_H t} + B_H\}$ is nonempty, and let $t_* := \inf S$. Since $t \mapsto \|w_H(t)\|_\nu$ is continuous on $I$, we have $t_* \in I$, $t_* > 0$, $\|w_H(t_*)\|_\nu = A_H e^{-\mu_H t_*} + B_H$, and $\|w_H(s)\|_\nu \le A_H e^{-\mu_H s} + B_H \le A_H + B_H$ for all $s \in [0, t_*]$. Also $\|w_L(s)\|_\nu \le C_{L,\nu} \tilde{E}$ by Step 1 and Lemma 1(3), so $\|w(s)\|_\nu \le C_{L,\nu}\tilde{E} + A_H + B_H$. Multiplying the Duhamel formula at $t = t_*$ by $\nu^{|k|}$, summing over $|k| > K$, and applying Tonelli's theorem, Lemma 1(1), and Lemma 2 (together with $e^{\lambda_k t_*} \le e^{-\mu_H t_*}$ and $e^{\lambda_k(t_*-s)} e^{-\mu_H s} = e^{-\mu_H t_*} e^{(\lambda_k + \mu_H)(t_*-s)}$), we obtain
$$
\begin{aligned}
\|w_H(t_*)\|_\nu &\le \rho_\nu e^{-\mu_H t_*} + \delta_H + I_K^{(0)}(t_*) \tilde{U}_\nu C_{L,\nu} \tilde{E}
+ e^{-\mu_H t_*} I_K^{(\mu_H)}(t_*) \tilde{U}_\nu A_H + I_K^{(0)}(t_*) \tilde{U}_\nu B_H \\
&\quad + \tfrac{1}{2} I_K^{(0)}(t_*) \bigl(C_{L,\nu} \tilde{E} + A_H + B_H\bigr)^2 \\
&\le (\rho_\nu + \kappa_\mu A_H) e^{-\mu_H t_*} + \delta_H + \kappa_0 C_{L,\nu}\tilde{E} + \kappa_0 B_H + \tfrac{1}{2} I_K^{(0)}(h)\bigl(C_{L,\nu}\tilde{E} + A_H + B_H\bigr)^2 \\
&< A_H e^{-\mu_H t_*} + B_H
\end{aligned}
$$
by monotonicity of $\mathcal{I}$ and (4.2), contradicting the definition of $t_*$. Thus $\|w_H(t)\|_\nu < A_H e^{-\mu_H t} + B_H$ on all of $I$. Consequently, $\sup_{t \in I} \|u(t)\|_\nu \le \tilde{U}_\nu + C_{L,\nu}\tilde{E} + A_H + B_H < \infty$, so the blowup alternative in Lemma 3(1) forces $T_{\max} > h$, i.e., $I = [0, h]$. The second argument in the minimum for $\|w_H(t)\|_2$ follows from Lemma 1(3). $\square$

*Substep jumps.* When transitioning from a previous representation $u = \bar{u}^{\mathrm{prev}} + \sum_{r=0}^{d-1} z_r \bar{\psi}_r^{\mathrm{prev}} + w^{\mathrm{prev}}$ to a new substep starting at $(\bar{u}(0), \bar{\psi}_r(0))$, we rewrite $w(0) = w^{\mathrm{prev}} + (\bar{u}^{\mathrm{prev}} - \bar{u}(0)) + \sum_{r=0}^{d-1} z_r (\bar{\psi}_r^{\mathrm{prev}} - \bar{\psi}_r(0))$. By the triangle inequality, adding $\|P_L(\bar{u}^{\mathrm{prev}} - \bar{u}(0))\|_2 + \sum_r \zeta_r \|P_L(\bar{\psi}_r^{\mathrm{prev}} - \bar{\psi}_r(0))\|_2$ to $\varepsilon_L$, and the analogous $P_H$ sums in $\|\cdot\|_2$ and $\|\cdot\|_\nu$ to $\rho_2$ and $\rho_\nu$, yields valid input bounds for Lemma 5 without assuming exact continuity of the witness polynomials.

**Lemma 6 (Macro-step affine matrix-ball update).** *Let $d_s := 2K - 2$ and fix $z_0 \in \prod_{m=0}^{d_s-1} [-\zeta^{(0)}_m, \zeta^{(0)}_m]$. Suppose at the start of a macro-step $[t_j, t_{j+1}]$ we have*
$$
P_L(u(t_j) - \bar{u}_j) = C_j z_0 + \sum_{l=0}^{j-1} A_{j,l} \xi_l, \qquad \|\xi_l\|_{\mathbb{R}^d} \le \sigma_l,
$$
*together with $\|P_H(u(t_j) - \bar{u}_j)\|_2 \le \rho_{2,j}$ and $\|P_H(u(t_j) - \bar{u}_j)\|_\nu \le \rho_{\nu,j}$. Set $\zeta_r := \sum_{m=0}^{d_s-1} |C_{j,rm}| \zeta^{(0)}_m + \sum_{l=0}^{j-1} \|(A_{j,l})_{r,\cdot}\|_{\mathbb{R}^d} \sigma_l$. Initialize $\bar{\psi}_r^{\mathrm{prev}} \in X_{M_\psi}$ as the $r$-th standard basis vector of $\mathbb{R}^d$ on modes $1 \le k \le K$ (zero on $K < k \le M_\psi$) and $\varepsilon_L = 0$. Suppose chaining Lemma 5 across the substeps of $[t_j, t_{j+1}]$ yields $u(t_{j+1}) = \bar{u}_{j+1} + \sum_{r=0}^{d-1} z_r \bar{\psi}_r^{\mathrm{end}} + w$ with $\|P_L w\|_2 \le \varepsilon_L^{\mathrm{end}}$, $\|P_H w\|_2 \le \rho_2^{\mathrm{end}}$, $\|P_H w\|_\nu \le \rho_\nu^{\mathrm{end}}$, where $G_j \in \mathbb{R}^{d \times d}$ has columns $P_L \bar{\psi}_r^{\mathrm{end}}$. Then*
$$
P_L(u(t_{j+1}) - \bar{u}_{j+1}) = C_{j+1} z_0 + \sum_{l=0}^{j} A_{j+1,l} \xi_l,
$$
*with $C_{j+1} := G_j C_j$, $A_{j+1,l} := G_j A_{j,l}$ ($0 \le l < j$), $A_{j+1,j} := I_d$, and $\xi_j := \iota(P_L w)$ satisfying $\|\xi_j\|_{\mathbb{R}^d} \le \sigma_j := \varepsilon_L^{\mathrm{end}} / \sqrt{2}$. Moreover, for any matrix $O \in \mathbb{R}^{q \times d}$, $|(O \sum_l A_{j+1,l} \xi_l)_i| \le \sum_l \|(O A_{j+1,l})_{i,\cdot}\|_{\mathbb{R}^d} \sigma_l$. Finally, $\|P_H(u(t_{j+1}) - \bar{u}_{j+1})\|_\nu \le \rho_{\nu,j+1} := \rho_\nu^{\mathrm{end}} + \sum_{r=0}^{d-1} \zeta_r \|P_H \bar{\psi}_r^{\mathrm{end}}\|_\nu$ and $\|P_H(u(t_{j+1}) - \bar{u}_{j+1})\|_2 \le \min\bigl(\rho_2^{\mathrm{end}} + \sum_{r=0}^{d-1} \zeta_r \|P_H \bar{\psi}_r^{\mathrm{end}}\|_2,\; 2^{-1/2}\nu^{-(K+1)} \rho_{\nu,j+1}\bigr)$.*

*Proof.* Setting $z := P_L(u(t_j) - \bar{u}_j)$, the triangle inequality and Cauchy–Schwarz give $|z_r| \le \zeta_r$. At $t_{j+1}$, $P_L(u(t_{j+1}) - \bar{u}_{j+1}) = G_j z + \iota(P_L w)$ gives the stated representation, with $\|\iota(P_L w)\|_{\mathbb{R}^d} = \|P_L w\|_2 / \sqrt{2} \le \sigma_j$. The bound for $O$ follows from Cauchy–Schwarz on each row of $O A_{j+1,l}$, and the high-mode bounds follow from $P_H(u(t_{j+1}) - \bar{u}_{j+1}) = P_H w + \sum_r z_r P_H \bar{\psi}_r^{\mathrm{end}}$ and Lemma 1(3). $\square$

---

## 5. First-mode $O(2)$ slices, Poincaré crossing, and affine enclosure

Define the open set $U_1 := \{u \in X : a_1(u) \ne 0\}$ and the first-mode slice $\mathcal{H} := \{u \in X : \mathrm{Re}\,a_1(u) > 0,\; \mathrm{Im}\,a_1(u) = 0\}$. For $u \in U_1$, there is a unique $\theta \in \mathbb{R}/2\pi\mathbb{Z}$ with $e^{i\theta} a_1(u) \in (0, \infty)$, namely $e^{i\theta} = \overline{a_1(u)}/|a_1(u)|$. Define the two global slice maps $\mathcal{S}_0, \mathcal{S}_1 : U_1 \to \mathcal{H}$ by
$$
\mathcal{S}_0(u) := \tau_{(11/\pi)\theta} u, \qquad \mathcal{S}_1(u) := \mathcal{S}_0(R u).
$$
Since $q_k \cdot \frac{11}{\pi}\theta = k\theta$, we have $(\mathcal{S}_0(u))_k = (\overline{a_1(u)}/|a_1(u)|)^k a_k(u)$ and $(\mathcal{S}_0(u))_1 = |a_1(u)| > 0$. By uniqueness of $\theta$, $\mathcal{S}_0(u)$ is the unique element of $\{\tau_s u : s \in \mathbb{R}\} \cap \mathcal{H}$. Since $R \tau_s = \tau_{-s} R$, for every $u \in U_1$ and $g = \tau_s R^\varepsilon \in O(2)$ ($\varepsilon \in \{0, 1\}$), we have $\mathcal{S}_0(g u) = \mathcal{S}_\varepsilon(u)$ and
$$
O(2)\,u \cap \mathcal{H} = \{\mathcal{S}_0(u),\; \mathcal{S}_1(u)\}.
\tag{5.0}
$$
Moreover, if $u \in \mathcal{H}$, then $\mathcal{S}_0(u) = u$, while $(R u)_1 = -a_1(u) < 0$ gives $\theta = \pi$ and hence $\mathcal{S}_1(u) = \tau_{11} R u$, with Fourier modes
$$
(\mathcal{S}_1(u))_k = e^{i k \pi}(-\overline{a_k}) = (-1)^{k+1} \overline{a_k} \qquad (k \in \mathbb{Z} \setminus \{0\}).
$$
Notice that $\tau_{11} R$ is an involutive linear isometry of $X$ (since $(\tau_{11} R)^2 = \tau_{11}\tau_{-11} R^2 = I$) that commutes with $P_L$ and maps $\mathcal{H}$ onto $\mathcal{H}$.

A *section box* $N$ is specified by a center $p \in X_M$ with $\mathrm{Im}\,p_1 = 0$ and $\mathrm{Re}\,p_1 > 0$, a nonzero section normal $n \in \mathbb{R}^{2K}$ with $n_K = 0$ (where index $K$, in 0-based indexing, is the $\mathrm{Im}\,a_1$ coordinate, with standard basis vector $e_K$), a matrix $V \in \mathbb{R}^{2K \times (2K-2)}$ whose columns lie in $E_\Sigma := \{x \in \mathbb{R}^{2K} : x_K = 0,\; n^\top x = 0\}$ such that $\widehat{V} := [V, e_K, n] \in \mathbb{R}^{2K \times 2K}$ is invertible, and positive rationals $r_u, r_s, \rho_2, \rho_\nu$. Let $W \in \mathbb{R}^{(2K-2) \times 2K}$ consist of the first $2K - 2$ rows of $\widehat{V}^{-1}$. For every $x \in E_\Sigma$, writing $x = V y + c_1 e_K + c_2 n$ (so $y = W x$), taking the $K$-th coordinate gives $0 = c_1 + c_2 n_K = c_1$, and taking the dot product with $n$ gives $0 = c_2 \|n\|_{\mathbb{R}^{2K}}^2$, so $c_2 = 0$ and $x = V(W x)$.

Define the Poincaré section $\Sigma := \{u \in X_\nu \cap \mathcal{H} : n^\top P_L(u - p) = 0\}$ and, for any closed subinterval $[a, b] \subset [-r_u, r_u]$ with $a < b$, the *sub-strip*
$$
N([a, b]) := \left\{ p + \iota^{-1}(V(z_u, z_s)) + w_H : z_u \in [a, b],\; z_s \in [-r_s, r_s]^{2K-3},\; w_H \in B_H(\rho_2, \rho_\nu) \right\},
$$
writing $N := N([-r_u, r_u])$. Setting $\zeta^{\mathrm{full}} := (r_u, r_s, \dots, r_s)^\top$ and $\mathrm{rad}_i := \sum_{j=0}^{d_s-1} |V_{ij}| \zeta^{\mathrm{full}}_j$, if $\mathrm{Re}\,p_1 - \mathrm{rad}_0 > 0$, then every $u \in N$ satisfies $\mathrm{Re}\,a_1(u) \ge \mathrm{Re}\,p_1 - \mathrm{rad}_0 > 0$ (so $N \subset \Sigma$) and $\|P_L(u - p)\|_2 \le r_{L^2}(N) := \bigl(2 \sum_{i=0}^{d-1} \mathrm{rad}_i^2\bigr)^{1/2}$.

Now consider a transition from a sub-strip $B := N_{\mathrm{in}}([c_u - h_u, c_u + h_u]) \subset N_{\mathrm{in}}$ ($h_u > 0$, centered at $\bar{u}_{\mathrm{init}} := p_{\mathrm{in}} + c_u \iota^{-1}(V_{\mathrm{in},\cdot,0})$) to a target box $N_{\mathrm{out}}$ (with data $p_{\mathrm{out}}, n, V_{\mathrm{out}}, W_{\mathrm{out}}, \Sigma_{\mathrm{out}}$), with reflection flag $\varrho \in \{0, 1\}$, nominal time $T_0 > 0$, window half-width $\tau_{\max} \in (0, T_0)$, and nominal shift angle $\theta_0 \in \mathbb{R}$. Every $u_0 \in B$ is written as $u_0 = \bar{u}_{\mathrm{init}} + \iota^{-1}(V_{\mathrm{in}} z_0) + w_H$ with $z_0 = (\tilde{z}_u, z_s) \in [-h_u, h_u] \times [-r_{s,\mathrm{in}}, r_{s,\mathrm{in}}]^{2K-3}$, where $\tilde{z}_u = z_u - c_u$, so Lemma 6 starts with $C_0 = V_{\mathrm{in}}$, $\zeta^{(0)} = (h_u, r_{s,\mathrm{in}}, \dots, r_{s,\mathrm{in}})$, and no initial error balls.

For $u \in X$ with Fourier modes $a_k$, set $\tilde{b} := \tau_{(11/\pi)\theta_0} R^\varrho u$, so $\tilde{b}_k = e^{i k \theta_0} a_k$ if $\varrho = 0$ and $\tilde{b}_k = e^{i k \theta_0}(-\overline{a_k})$ if $\varrho = 1$. Let $\mathcal{R}_{\theta_0, \varrho} \in \mathbb{R}^{2K \times 2K}$ be the orthogonal real matrix representing $u_L \mapsto \tilde{b}_L$ on $\mathbb{R}^{2K}$: with $s_r := (-1)^\varrho$, $\mathrm{Re}\,\tilde{b}_k = s_r \cos(k\theta_0)\,\mathrm{Re}\,a_k - \sin(k\theta_0)\,\mathrm{Im}\,a_k$ and $\mathrm{Im}\,\tilde{b}_k = s_r \sin(k\theta_0)\,\mathrm{Re}\,a_k + \cos(k\theta_0)\,\mathrm{Im}\,a_k$. Whenever $x_1 := \mathrm{Re}\,\tilde{b}_1 > 0$, set $y_1 := \mathrm{Im}\,\tilde{b}_1$,
$$
\delta\theta(u) := -\arctan\!\left(\frac{y_1}{x_1}\right) \in \left(-\frac{\pi}{2}, \frac{\pi}{2}\right), \qquad
\theta(u) := \theta_0 + \delta\theta(u), \qquad
\ell(u) := \frac{11}{\pi} \theta(u).
$$
Then $e^{i \delta\theta}(x_1 + i y_1) = \sqrt{x_1^2 + y_1^2} > 0$, so $\tau_{\ell(u)} R^\varrho u$ agrees with the global slice map $\mathcal{S}_\varrho(u)$, and $(\mathcal{S}_\varrho(u))_k = e^{i k \delta\theta(u)} \tilde{b}_k$. Define the section function $g(u) := n^\top P_L(\mathcal{S}_\varrho(u) - p_{\mathrm{out}})$.

On the final macro-step, the last two substeps are $I_- := [T_0 - \tau_{\max}, T_0]$ and $I_+ := [T_0, T_0 + \tau_{\max}]$, with union $I_\tau := [T_0 - \tau_{\max}, T_0 + \tau_{\max}]$, sharing the macro-step parameter $z = C_{\mathrm{last}} z_0 + \sum_{l=0}^{n_{\mathrm{macro}}-2} A_l \xi_l$ ($\|\xi_l\|_{\mathbb{R}^d} \le \sigma_l$, $|z_r| \le \zeta_r$). Let $\bar{u}_0 := \bar{u}_-(T_0)$, $\dot{\bar{u}}_0 := \dot{\bar{u}}_-(T_0)$, $\bar{\Psi}_0 := \bar{\Psi}_-(T_0)$, $G_{\mathrm{end}} := P_L \bar{\Psi}_0$, and $C_{\mathrm{end}} := G_{\mathrm{end}} C_{\mathrm{last}}$.

**Lemma 7 (Poincaré crossing, $L^2$-continuity, and affine enclosure).** *Suppose Lemmas 5 and 6 succeed on $[0, T_0 + \tau_{\max}]$ for all $u_0 \in B$, and that for every $u_0 \in B$ and every $t = T_0 + \tau \in I_\tau$, writing $u(t) = \varphi_t(u_0)$:*
1. *$\mathrm{Re}\,\tilde{b}_1(t) \ge x_{1,\mathrm{lo}} > 0$ and $\frac{d}{dt} g(u(t)) \ge c_g > 0$ on $I_\tau$ (where, for $u = u_{\mathrm{base}} + w_H$ with $u_{\mathrm{base}} \in X_M$ and $\|w_H\|_\nu \le d_H$, the low-mode velocity satisfies $f_k(u) = \lambda_k u_{\mathrm{base},k} - \frac{i q_k}{2}(u_{\mathrm{base}} * u_{\mathrm{base}})_k + \mathrm{err}_k$ with $|\mathrm{err}_k| \le \frac{q_k}{2}\bigl(2 c_{\max,k} w_{H,1} + w_{H,1}^2\bigr)$, $w_{H,1} := \nu^{-(K+1)} d_H$, $c_{\max,k} := \max\{|u_{\mathrm{base},j}| : 1 \le j \le M,\; |k - j| > K \text{ or } |k + j| > K\}$ for $1 \le k \le K$);*
2. *setting $\tilde{b}_0 := \tau_{(11/\pi)\theta_0} R^\varrho \bar{u}_0$, $\tilde{f}_0 := \tau_{(11/\pi)\theta_0} R^\varrho \dot{\bar{u}}_0$, $x_{1,0} := \mathrm{Re}\,\tilde{b}_{0,1} > 0$, $y_{1,0} := \mathrm{Im}\,\tilde{b}_{0,1}$, $t_0 := \iota((i k \tilde{b}_{0,k})_{k=1}^K)$, $S_{\mathrm{lin}} := I_{2K} - x_{1,0}^{-1} t_0 e_K^\top$, $f_s := S_{\mathrm{lin}} \tilde{f}_{0,L}$, $\alpha := n^\top f_s > 0$, and $c_0 := (\tilde{b}_{0,L} - p_{\mathrm{out},L}) - \frac{y_{1,0}}{x_{1,0}} t_0$, we have $g(u(T_0 - \tau_{\max})) < 0$ and $g(u(T_0 + \tau_{\max})) > 0$.*

*Then:*
- *(a) We have $R_{\max} := \sup_{u_0 \in B,\, t \in [0, T_0+\tau_{\max}]} \|\varphi_t(u_0)\|_\nu < \infty$. For every $u_0 \in B$, there is a unique $t_*(u_0) = T_0 + \tau(u_0) \in (T_0 - \tau_{\max}, T_0 + \tau_{\max})$ with $g(u(t_*(u_0))) = 0$. Both $t_* : B \to (T_0 - \tau_{\max}, T_0 + \tau_{\max})$ and the Poincaré map $P(u_0) := \mathcal{S}_\varrho(u(t_*(u_0))) = \tau_{\ell(u(t_*(u_0)))} R^\varrho u(t_*(u_0)) \in \Sigma_{\mathrm{out}}$ are continuous with respect to the $L^2$ norm on $B$.*
- *(b) For every $\tau_b \in (0, \tau_{\max}]$ and every $\tau \in [-\tau_b, \tau_b]$ (with $\mathrm{Re}\,\tilde{b}_1(T_0 + \tau) \ge x_{1,\mathrm{lo}}(\tau_b) > 0$), writing $\tilde{b}_L(T_0 + \tau) = \tilde{b}_{0,L} + \xi + \tau \tilde{f}_{0,L} + r_t$ with $\xi := \mathcal{R}_{\theta_0, \varrho} C_{\mathrm{end}} z_0$, we have*
  $$
  P_L(\mathcal{S}_\varrho(u(T_0 + \tau)) - p_{\mathrm{out}}) = c_0 + S_{\mathrm{lin}} \xi + \tau f_s + r_{\mathrm{all}}, \qquad
  r_{\mathrm{all}} := S_{\mathrm{lin}} r_t + r_\theta t_0 + r_{\mathrm{rot}},
  \tag{5.1}
  $$
  *where $r_\theta := \delta\theta(u(T_0+\tau)) + y_1 / x_{1,0}$ and $r_{\mathrm{rot},k} := e^{i k \delta\theta}\tilde{b}_k - (\tilde{b}_k + i k \delta\theta \tilde{b}_{0,k})$ satisfy*
  $$
  |r_\theta| \le \frac{|y_1|\,|x_1 - x_{1,0}|}{x_{1,0} x_{1,\mathrm{lo}}(\tau_b)} + \frac{|y_1|^3}{3 x_{1,\mathrm{lo}}(\tau_b)^3}, \qquad
  |r_{\mathrm{rot},k}| \le \frac{1}{2} k^2 |\delta\theta|^2 |\tilde{b}_{0,k}| + k |\delta\theta|\,|\tilde{b}_k - \tilde{b}_{0,k}|.
  \tag{5.2}
  $$
  *At $\tau = \tau(u_0)$, setting $\Pi := I_{2K} - \alpha^{-1} f_s n^\top$, we have*
  $$
  \tau(u_0) = -\frac{1}{\alpha}\bigl(n^\top c_0 + n^\top S_{\mathrm{lin}} \xi + n^\top r_{\mathrm{all}}\bigr), \qquad
  W_{\mathrm{out}} P_L(P(u_0) - p_{\mathrm{out}}) = W_{\mathrm{out}} \Pi c_0 + M_P z_0 + W_{\mathrm{out}} \Pi r_{\mathrm{all}},
  \tag{5.3}
  $$
  *where $M_P := W_{\mathrm{out}} \Pi S_{\mathrm{lin}} \mathcal{R}_{\theta_0, \varrho} C_{\mathrm{end}}$, and $P_L(P(u_0) - p_{\mathrm{out}}) = V_{\mathrm{out}} W_{\mathrm{out}} P_L(P(u_0) - p_{\mathrm{out}})$.*
- *(c) For every $t \in I_\tau$ and $1 \le k \le K$, $|(\mathcal{S}_\varrho(u(t)))_k - p_{\mathrm{out},k}| \le |\tilde{b}_k(t) - \tilde{b}_{0,k}| + |\tilde{b}_{0,k} - p_{\mathrm{out},k}| + k |\delta\theta(u(t))|\,|\tilde{b}_{0,k}|$. Moreover, for both $\|\cdot\|_\star \in \{\|\cdot\|_2, \|\cdot\|_\nu\}$, the tail $w'_H := P_H(P(u_0) - p_{\mathrm{out}})$ satisfies*
  $$
  \|w'_H\|_\star \le \|P_H(u(t_*(u_0)) - \bar{u}_0)\|_\star + \|P_H(e^{i k \delta\theta} \tilde{b}_0 - p_{\mathrm{out}})\|_\star,
  $$
  *with $|e^{i k \delta\theta} \tilde{b}_{0,k} - p_{\mathrm{out},k}| \le |\tilde{b}_{0,k} - p_{\mathrm{out},k}| + k |\delta\theta|\,|\tilde{b}_{0,k}|$ for $K < k \le M$ (and $0$ for $k > M$).*

*Proof.* First check the velocity-error formula in (1): for $1 \le k \le K$, $w_{H,k} = 0$, and $(u * u)_k - (u_{\mathrm{base}} * u_{\mathrm{base}})_k = 2(u_{\mathrm{base}} * w_H)_k + (w_H * w_H)_k$. Every nonzero term $u_{\mathrm{base},l} w_{H,m}$ has $l + m = k$, $|m| > K$, and $j := |l| \in \{1, \dots, M\}$, so $m \in \{k - j, k + j\}$ has $|m| > K$, hence $|u_{\mathrm{base},l}| \le c_{\max,k}$ (the set is nonempty since $j = K$ gives $k + K > K$). Since $\sum_{|m|>K} |w_{H,m}| \le w_{H,1}$, we get $|(u_{\mathrm{base}} * w_H)_k| \le c_{\max,k} w_{H,1}$ and $|(w_H * w_H)_k| \le w_{H,1}^2$. Since $\mathcal{R}_{\theta_0, \varrho}$ is a constant real-linear map, $\tilde{b}'_L = \mathcal{R}_{\theta_0, \varrho} f_L(u)$; differentiating $\delta\theta = -\arctan(y_1/x_1)$ and $e^{i k \delta\theta}\tilde{b}_k$ gives $\delta\theta' = -(x_1 y_1' - y_1 x_1')/(x_1^2 + y_1^2)$ and $\frac{d}{dt}(\mathcal{S}_\varrho u)_k = e^{i k \delta\theta}(\tilde{b}_k' + i k \delta\theta' \tilde{b}_k)$, matching the expression evaluated in `verify.py`.

(a) Because Lemma 5 holds with uniform bounds over all $u_0 \in B$ on finitely many substeps, $R_{\max} < \infty$. Since $t \mapsto g(u(t))$ is $C^1$ on $I_\tau$ with $g' \ge c_g > 0$ and $g(u(T_0 - \tau_{\max})) < 0 < g(u(T_0 + \tau_{\max}))$, the intermediate value theorem and strict monotonicity yield a unique $t_*(u_0) \in (T_0 - \tau_{\max}, T_0 + \tau_{\max})$ with $g(u(t_*(u_0))) = 0$, and $P(u_0) \in \Sigma_{\mathrm{out}}$. From $R_{\max} < \infty$, both $\sup \|\partial_x \varphi_t(u_0)\|_\infty$ and $\sup \|\partial_t \varphi_t(u_0)\|_2$ are finite (the latter by the uniform summable bound on $|\dot{a}_k|$ in Lemma 3(2)). By Lemma 3(3), $(u_0, t) \mapsto \varphi_t(u_0)$ is uniformly Lipschitz on $B \times [0, T_0 + \tau_{\max}]$ in the $L^2$ norm. Since $g$ depends continuously on modes $1 \le k \le K$ and $x_1 \ge x_{1,\mathrm{lo}} > 0$, $(u_0, t) \mapsto g(\varphi_t(u_0))$ is continuous on $B \times I_\tau$. If $u_0^{(m)} \to u_0$ in $L^2$ in $B$ and $\varepsilon > 0$ satisfies $[t_*(u_0) - \varepsilon, t_*(u_0) + \varepsilon] \subset I_\tau$, then $g(\varphi_{t_*(u_0)-\varepsilon}(u_0)) < 0 < g(\varphi_{t_*(u_0)+\varepsilon}(u_0))$, so the same strict inequalities hold for $u_0^{(m)}$ for all large $m$, forcing $|t_*(u_0^{(m)}) - t_*(u_0)| < \varepsilon$. Thus $t_*$ is continuous. Setting $v^{(m)} := R^\varrho \varphi_{t_*(u_0^{(m)})}(u_0^{(m)}) \to v := R^\varrho \varphi_{t_*(u_0)}(u_0)$ in $L^2$ (since $R^\varrho$ is an isometry) and $\ell_m := \ell(\varphi_{t_*(u_0^{(m)})}(u_0^{(m)})) \to \ell_0 := \ell(\varphi_{t_*(u_0)}(u_0))$, we obtain $\|\tau_{\ell_m} v^{(m)} - \tau_{\ell_0} v\|_2 \le \|v^{(m)} - v\|_2 + \|\tau_{\ell_m} v - \tau_{\ell_0} v\|_2 \to 0$ by dominated convergence on $\sum_{k \ne 0} |e^{i q_k \ell_m} - e^{i q_k \ell_0}|^2 |v_k|^2$.

(b) Write $r_\theta = \frac{y_1(x_1 - x_{1,0})}{x_{1,0} x_1} + \bigl(\frac{y_1}{x_1} - \arctan\frac{y_1}{x_1}\bigr)$. Since $|s - \arctan s| = \bigl|\int_0^s \frac{\sigma^2}{1+\sigma^2}\,d\sigma\bigr| \le \frac{1}{3}|s|^3$ for all $s \in \mathbb{R}$ and $x_1 \ge x_{1,\mathrm{lo}}(\tau_b) > 0$, the first bound in (5.2) holds. For the second, $r_{\mathrm{rot},k} = (e^{i k \delta\theta} - 1 - i k \delta\theta)\tilde{b}_{0,k} + (e^{i k \delta\theta} - 1)(\tilde{b}_k - \tilde{b}_{0,k})$, and for all $\phi \in \mathbb{R}$, $|e^{i\phi} - 1| \le |\phi|$ and $|e^{i\phi} - 1 - i\phi| = \bigl|\int_0^\phi (\phi - \sigma)(-e^{i\sigma})\,d\sigma\bigr| \le \frac{1}{2}\phi^2$. Substituting $\delta\theta = -x_{1,0}^{-1}\bigl(y_{1,0} + e_K^\top(\xi + \tau \tilde{f}_{0,L} + r_t)\bigr) + r_\theta$ into $\tilde{b}_L - p_{\mathrm{out},L} + \delta\theta\,t_0 + r_{\mathrm{rot}}$ gives (5.1). Taking $n^\top$ of (5.1) at $\tau = \tau(u_0)$ (where $g = 0$) solves for $\tau(u_0)$, and substituting back yields $P_L(P(u_0) - p_{\mathrm{out}}) = \Pi(c_0 + S_{\mathrm{lin}}\xi + r_{\mathrm{all}})$, giving (5.3). Since $P(u_0) \in \Sigma_{\mathrm{out}}$, $P_L(P(u_0) - p_{\mathrm{out}}) \in E_{\Sigma_{\mathrm{out}}}$, so $P_L(P(u_0) - p_{\mathrm{out}}) = V_{\mathrm{out}} W_{\mathrm{out}} P_L(P(u_0) - p_{\mathrm{out}})$.

(c) For $1 \le k \le K$, write $e^{i k \delta\theta}\tilde{b}_k - p_{\mathrm{out},k} = e^{i k \delta\theta}(\tilde{b}_k - \tilde{b}_{0,k}) + (\tilde{b}_{0,k} - p_{\mathrm{out},k}) + (e^{i k \delta\theta} - 1)\tilde{b}_{0,k}$ and use $|e^{i k \delta\theta} - 1| \le k|\delta\theta|$. For the tail, write $P_H(\mathcal{S}_\varrho(u(t_*)) - p_{\mathrm{out}}) = \tau_{\ell(u(t_*))} R^\varrho P_H(u(t_*) - \bar{u}_0) + P_H(e^{i k \delta\theta} \tilde{b}_0 - p_{\mathrm{out}})$, and apply Lemma 1(5) (since $\tau_\ell R^\varrho$ commutes with $P_H$ and is an isometry of both norms) together with $|e^{i k \delta\theta} - 1| \le k|\delta\theta|$. $\square$

*Remainder $r_t$ and two-pass window refinement.* For any $\tau_b \in (0, \tau_{\max}]$ and $\tau \in [-\tau_b, \tau_b]$, on $I_-$ Taylor's theorem around $T_0$ gives $|\bar{u}_{-,i}(T_0 + \tau) - \bar{u}_{0,i} - \tau \dot{\bar{u}}_{0,i}| \le \frac{1}{2}\tau_b^2 \sup_{I_-} |\ddot{\bar{u}}_{-,i}|$ and $|\bar{\psi}_{-,r,i}(T_0 + \tau) - \bar{\psi}_{0,r,i}| \le \tau_b \sup_{I_-} |\dot{\bar{\psi}}_{-,r,i}|$; on $I_+$ we add the endpoint jumps $|\bar{u}_{+,i}(T_0) - \bar{u}_{0,i}|$, $\tau_b|\dot{\bar{u}}_{+,i}(T_0) - \dot{\bar{u}}_{0,i}|$, and $|\bar{\psi}_{+,r,i}(T_0) - \bar{\psi}_{0,r,i}|$. Thus $r_t = \mathcal{R}_{\theta_0, \varrho}\bigl(\sum_{l=0}^{n_{\mathrm{macro}}-2} (G_{\mathrm{end}} A_l) \xi_l + \iota(w_L(T_0 + \tau))\bigr) + \mathcal{R}_{\theta_0, \varrho} r_{\mathrm{Tay}}(\tau_b)$, where $\|\iota(w_L(T_0 + \tau))\|_{\mathbb{R}^{2K}} \le 2^{-1/2} \max(\tilde{E}_-, \tilde{E}_+)$ is appended as one final Euclidean ball with matrix $I_d$. Each operator $O \in \{\mathcal{R}_{\theta_0,\varrho},\, n^\top S_{\mathrm{lin}} \mathcal{R}_{\theta_0,\varrho},\, W_{\mathrm{out}} \Pi S_{\mathrm{lin}} \mathcal{R}_{\theta_0,\varrho}\}$ is multiplied onto each ball matrix before taking Euclidean row norms (Lemma 6).

In `verify.py`, *Pass 0* sets $\tau_b = \tau_{\max}$ to verify $g(u(T_0 - \tau_{\max})) < 0 < g(u(T_0 + \tau_{\max}))$ via (5.1), obtain an initial enclosure $\tau(u_0) \in J_0 \subset (-\tau_{\max}, \tau_{\max})$ via (5.3), and compute via Lemma 7(c) a uniform bound
$$
r_{\mathrm{win}} \ge \sup_{u_0 \in B,\; t \in I_\tau} \|P_L(\mathcal{S}_\varrho(\varphi_t(u_0)) - p_{\mathrm{out}})\|_2.
$$
*Pass 1* sets $\tau_1 := \max_{\tau \in J_0} |\tau| < \tau_{\max}$ (already proved to satisfy $|\tau(u_0)| \le \tau_1$ for all $u_0 \in B$), re-evaluates the remainders in (5.2) at $\tau_b = \tau_1$, obtains a refined enclosure $\tau(u_0) \in J_1 \subset (-\tau_{\max}, \tau_{\max})$, sets $\tau_{\mathrm{cross}} := \min(\tau_1, \max_{\tau \in J_1} |\tau|)$, and certifies the strict interior margin
$$
\mu_{\mathrm{win}} := \min(\inf J_1 + \tau_{\max},\; \tau_{\max} - \sup J_1) > 0,
$$
so that $[t_*(u_0) - \mu_{\mathrm{win}},\, t_*(u_0) + \mu_{\mathrm{win}}] \subset I_\tau$ for every $u_0 \in B$. Because $|\tau(u_0)| \le \tau_1$ and $\tau(u_0) \in J_1$, the Pass 1 remainders are valid at $\tau = \tau(u_0)$ for evaluating (5.3), bounding $|\delta\theta(u(t_*))|$, and bounding $\|P_H(u(t_*) - \bar{u}_0)\|_\star$ (where each mode $K < k \le M$ of $\bar{u}_\pm(T_0 + \tau) - \bar{u}_0 + \bar{v}_\pm(T_0 + \tau)$ is bounded by $\tau_{\mathrm{cross}}\bigl((\sup|\mathrm{Re}\,\dot{\bar{a}}_{\pm,k}|)^2 + (\sup|\mathrm{Im}\,\dot{\bar{a}}_{\pm,k}|)^2\bigr)^{1/2}$, plus $|\bar{a}_{+,k}(T_0) - \bar{a}_{0,k}|$ on $I_+$, plus $V_k$ for $k \le M_\psi$, and the uniform bound on $\|w_H\|_\star$ over $I_\pm$ from Lemma 5 is added by the triangle inequality).

---

## 6. Covering chains, symbolic dynamics, and topological entropy

Given a sub-strip $B = N_{\mathrm{in}}([a, b])$ ($a < b$), a target box $N_{\mathrm{out}}$ (with radii $r_{u,\mathrm{out}}, r_{s,\mathrm{out}}, \rho_{2,\mathrm{out}}, \rho_{\nu,\mathrm{out}}$), and an $L^2$-continuous map $P : B \to \Sigma_{\mathrm{out}}$, write $P(u) = p_{\mathrm{out}} + \iota^{-1}(V_{\mathrm{out}}(y_u, y_s)) + w^{\mathrm{out}}_H$ with $(y_u, y_s) = W_{\mathrm{out}} P_L(P(u) - p_{\mathrm{out}})$ and $w^{\mathrm{out}}_H = P_H(P(u) - p_{\mathrm{out}})$. We say that *$P$ covers $N_{\mathrm{out}}$ from $B$* (written $B \stackrel{P}{\Longrightarrow} N_{\mathrm{out}}$) with orientation $\sigma \in \{+1, -1\}$ if for all $u = p_{\mathrm{in}} + \iota^{-1}(V_{\mathrm{in}}(z_u, z_s)) + w_H \in B$:
1. $|y_{s,i}| < r_{s,\mathrm{out}}$ for all $1 \le i \le 2K - 3$, $\|w^{\mathrm{out}}_H\|_2 < \rho_{2,\mathrm{out}}$, and $\|w^{\mathrm{out}}_H\|_\nu < \rho_{\nu,\mathrm{out}}$;
2. if $z_u = b$, then $\sigma y_u > r_{u,\mathrm{out}}$; if $z_u = a$, then $\sigma y_u < -r_{u,\mathrm{out}}$.

**Lemma 8 (Periodic shadowing of 1D-unstable covering chains).** *Let $Q \ge 1$, and let $N^{(0)}, \dots, N^{(Q-1)}$ be section boxes (indices taken modulo $Q$), $B_q = N^{(q)}([a_q, b_q])$ ($-r_u^{(q)} \le a_q < b_q \le r_u^{(q)}$) be sub-strips, and $P^{(q)} : B_q \to \Sigma^{(q+1)}$ be $L^2$-continuous maps satisfying $B_q \stackrel{P^{(q)}}{\Longrightarrow} N^{(q+1)}$ with orientation $\sigma_q \in \{+1, -1\}$ for every $q = 0, \dots, Q - 1$. Then there exist $u_q \in B_q$ ($0 \le q < Q$) such that $P^{(q)}(u_q) = u_{q+1}$ for all $q$ (modulo $Q$). In particular, for $Q = 1$, $P^{(0)}$ has a fixed point in $B_0$.*

*Proof.* Each $B_q$ is compact in $X$ as the continuous image of $[a_q, b_q] \times [-r_s^{(q)}, r_s^{(q)}]^{2K-3} \times B_H(\rho_2^{(q)}, \rho_\nu^{(q)})$ (Lemma 1(4)). For each integer $J \ge K$, set $B_{q, J} := \{u \in B_q : w_{H,k} = 0 \text{ for all } |k| > J\}$. Via the coordinates $(z_{u,q}, z_{s,q}, (\mathrm{Re}\,w_{H,q,k}, \mathrm{Im}\,w_{H,q,k})_{k=K+1}^J)$, the product $\mathcal{B}_J := \prod_{q=0}^{Q-1} B_{q, J}$ is identified with a nonempty (take $z_{u,q} = a_q$, $z_{s,q} = 0$, $w_{H,q} = 0$), closed, bounded, convex subset of $\mathbb{R}^{Q(2J - 2)}$.

Write $\mathrm{clamp}_{[a, b]}(x) := \min(b, \max(a, x))$. Given $\mathbf{u} = (u_0, \dots, u_{Q-1}) \in \mathcal{B}_J$ with coordinates $(z_{u,q}, z_{s,q}, w_{H,q})$ and image coordinates $(y_{u,q}, y_{s,q}, w^{\mathrm{out}}_{H,q})$ of $P^{(q)}(u_q)$ in $N^{(q+1)}$, define $\Phi_J(\mathbf{u}) = (u'_0, \dots, u'_{Q-1})$ by setting, for each $q$ (modulo $Q$),
$$
z'_{u,q} := \mathrm{clamp}_{[a_q, b_q]}\bigl(z_{u,q} - \sigma_q (y_{u,q} - z_{u,q+1})\bigr), \qquad
z'_{s,q} := y_{s,q-1}, \qquad
w'_{H,q} := P_J w^{\mathrm{out}}_{H,q-1}.
$$
By condition (1) for $P^{(q-1)}$, $z'_{s,q} \in [-r_s^{(q)}, r_s^{(q)}]^{2K-3}$, $\|w'_{H,q}\|_2 \le \|w^{\mathrm{out}}_{H,q-1}\|_2 \le \rho_2^{(q)}$, and $\|w'_{H,q}\|_\nu \le \|w^{\mathrm{out}}_{H,q-1}\|_\nu \le \rho_\nu^{(q)}$ (since $B_q$ shares the stable and tail radii of $N^{(q)}$), while $z'_{u,q} \in [a_q, b_q]$. Hence $\Phi_J$ maps $\mathcal{B}_J$ into itself, and it is continuous because each $P^{(q)}$, $P_L$, $P_J P_H$, and $\mathrm{clamp}_{[a_q, b_q]}$ is continuous in $L^2$. By Brouwer's fixed-point theorem, $\Phi_J$ has a fixed point $\mathbf{u}^{(J)} = (u_0^{(J)}, \dots, u_{Q-1}^{(J)}) \in \mathcal{B}_J$.

Fix $q \in \{0, \dots, Q - 1\}$, and note $|z_{u,q+1}| \le r_u^{(q+1)}$ since $[a_{q+1}, b_{q+1}] \subset [-r_u^{(q+1)}, r_u^{(q+1)}]$. If $z_{u,q} = b_q$, then condition (2) gives $\sigma_q y_{u,q} > r_u^{(q+1)} \ge \sigma_q z_{u,q+1}$, so $z_{u,q} - \sigma_q(y_{u,q} - z_{u,q+1}) < b_q$; since $a_q < b_q$, clamping gives $z'_{u,q} < b_q = z_{u,q}$, a contradiction. If $z_{u,q} = a_q$, then $\sigma_q y_{u,q} < -r_u^{(q+1)} \le \sigma_q z_{u,q+1}$, so clamping gives $z'_{u,q} > a_q = z_{u,q}$, a contradiction. Therefore $z_{u,q} \in (a_q, b_q)$, so $\mathrm{clamp}_{[a_q, b_q]}(z_{u,q} - \sigma_q(y_{u,q} - z_{u,q+1})) = z_{u,q}$ forces $y_{u,q} = z_{u,q+1}$. Together with $y_{s,q} = z_{s,q+1}$ and $P_J w^{\mathrm{out}}_{H,q} = w_{H,q+1}$, we have $P^{(q)}(u_q^{(J)}) - u_{q+1}^{(J)} = (I - P_J) w^{\mathrm{out}}_{H,q}$, so Lemma 1(3) gives
$$
\|P^{(q)}(u_q^{(J)}) - u_{q+1}^{(J)}\|_2 \le \frac{\nu^{-(J+1)}}{\sqrt{2}} \rho_\nu^{(q+1)} \xrightarrow[J \to \infty]{} 0.
$$
By compactness of $\prod_{q=0}^{Q-1} B_q$ in $X^Q$, a subsequence $\mathbf{u}^{(J_r)}$ converges to some $(u_0, \dots, u_{Q-1}) \in \prod_{q=0}^{Q-1} B_q$. By $L^2$-continuity of each $P^{(q)}$, $P^{(q)}(u_q) = u_{q+1}$ for all $q$. $\square$

**Lemma 9 (Refinement, global extension, and minimal $O(2)$-relative period).** *For a self-transition $N_{\mathrm{rpo}} \stackrel{P}{\Longrightarrow} N_{\mathrm{rpo}}$ with $\varrho = 0$, $c_u = 0$, and $h_u = r_u$, let $u_* \in N_{\mathrm{rpo}}$ satisfy $P(u_*) = u_*$, with coordinate $z_* = W P_L(u_* - p_*)$, return time $T := t_*(u_*) = T_0 + \tau_* \in (T_0 - \tau_{\max}, T_0 + \tau_{\max})$, and shift $\ell := \ell(\varphi_T(u_*)) = \frac{11}{\pi}(\theta_0 + \delta\theta_*)$.*
1. *(Fixed-point tightening.)* Suppose $W P_L(P(u_*) - p_*) = y_c + M_P z_* + \mathrm{err}$ with $|\mathrm{err}_i| \le y_{\mathrm{err},i}$ and $|M_{P,00} - 1| > 0$. If $|z_{*,m}| \le \zeta_m$ for all $0 \le m < d_s$, then also
   $$
   |z_{*,0}| \le \frac{|y_{c,0}| + \sum_{m=1}^{d_s-1} |M_{P,0m}| \zeta_m + y_{\mathrm{err},0}}{|M_{P,00} - 1|}, \qquad
   |z_{*,i}| \le |y_{c,i}| + \sum_{m=0}^{d_s-1} |M_{P,im}| \zeta_m + y_{\mathrm{err},i} \quad (1 \le i < d_s).
   $$
   Iterating this update (taking the minimum with the previous bound) gives valid bounds on $|z_{*,m}|$, which inserted into (5.3) and $\delta\theta_* = -y_1(T)/x_{1,0} + r_\theta$ yield valid enclosures of $T$ and $\ell$.
2. *(Global extension and uniqueness of $\ell \bmod 22$.)* Writing $u_*(t, x) := (\varphi_t(u_*))(x)$ for $t \in [0, T]$, define $u(t, x) := u_*(t - j T, x - j \ell)$ for $t \in [j T, (j+1)T]$, $j \in \mathbb{Z}$. Then $u$ is well-defined on $\mathbb{R}^2$, satisfies $u(t + T, x + \ell) = u(t, x)$ and all regularity and semiflow claims of Theorem 1(1)–(2), and $\ell$ is uniquely determined modulo $22$.
3. *(Minimal $O(2)$-relative period.)* Suppose there exist $k_* \in \{1, \dots, 6\}$, $\varepsilon \in \{+1, -1\}$, and $0 < t_a < t_b < T_0 - \tau_{\max}$ such that $\varepsilon \frac{d}{dt}|a_{k_*}(t)|^2 > 0$ on $[0, t_a]$ and on $[t_b, T_0 + \tau_{\max}]$, and for every $t \in [t_a, t_b]$ there exists $k \in \{1, \dots, 6\}$ with $|a_k(t)| \ne |a_k(0)|$. Then Theorem 1(3) holds.

*Proof.*
(1) Since $P(u_*) = u_*$, $z_* = y_c + M_P z_* + \mathrm{err}$. Rearranging row $0$ gives $(1 - M_{P,00}) z_{*,0} = y_{c,0} + \sum_{m=1}^{d_s-1} M_{P,0m} z_{*,m} + \mathrm{err}_0$; taking absolute values gives the stated bounds.

(2) Since $P(u_*) = \tau_\ell u_*(T, \cdot) = u_*(0, \cdot)$ and both sides are continuous, $u_*(T, y + \ell) = u_*(0, y)$ for all $y \in \mathbb{R}$. At $t = (j+1)T$, setting $y = x - (j+1)\ell$ gives $u_*(T, x - j\ell) = u_*(0, x - (j+1)\ell)$, so $u$ and every $\partial_x^r u$ match continuously across $t = (j+1)T$. On each $[jT, (j+1)T]$, $u$ solves (1.1) classically by translation invariance and Lemma 3(2); hence the left and right time derivatives at $t = (j+1)T$ both equal $-(u u_x + u_{xx} + u_{xxxx})$ at the common profile, so $\partial_t u$ exists and is continuous on $\mathbb{R}^2$. For $t \in [jT, (j+1)T]$, $u(t + T, x + \ell) = u_*(t - jT, x + \ell - (j+1)\ell) = u(t, x)$. For every $t \in \mathbb{R}$, $u(t, \cdot) \in X_\nu$ (Lemma 1(5)), giving the holomorphic extension of Lemma 1(2). On any $[0, S]$, $u \in C([0, S], X_\nu)$ solves (2.2) and hence (2.3), so $u(t, \cdot) = \varphi_t(u(0, \cdot))$ by Lemma 3(4). If $u(T, x + \ell') = u(0, x)$, then $e^{i q_1 \ell'} a_1(T) = a_1(0) = e^{i q_1 \ell} a_1(T)$; since $|a_1(T)| = \mathrm{Re}\,a_1(0) > 0$, $e^{i 2\pi(\ell' - \ell)/22} = 1$, so $\ell' - \ell \in 22\mathbb{Z}$.

(3) Note $\frac{d}{dt}|a_k(t)|^2 = 2(\mathrm{Re}\,a_k\,\mathrm{Re}\,f_k(a) + \mathrm{Im}\,a_k\,\mathrm{Im}\,f_k(a))$. Strict monotonicity gives $|a_{k_*}(t)|^2 \ne |a_{k_*}(0)|^2$ on $(0, t_a]$, and since $t_b < T_0 - \tau_{\max} < T < T_0 + \tau_{\max}$ and $|a_{k_*}(T)| = |a_{k_*}(0)|$, also on $[t_b, T)$. Together with $[t_a, t_b]$, for every $t \in (0, T)$ some $k \in \{1, \dots, 6\}$ has $|a_k(t)| \ne |a_k(0)|$. By Lemma 1(5), $u(t, \cdot) \notin O(2)\,u(0, \cdot)$ for all $t \in (0, T)$. In particular, if $u(t, x) = \phi(x - c t)$ ($c \in \mathbb{R}$, including $c = 0$), then $u(t, \cdot) = \tau_{-ct} u(0, \cdot)$, impossible. $\square$

Now consider a homoclinic chain of $m + 1$ section boxes $N_0, N_1, \dots, N_m$ ($m \ge 1$), with $N_0$ having center $p_0$, normal $n_0$, basis $V_0$, dual matrix $W_0$, section $\Sigma_0$, $\min_{u \in N_0} \mathrm{Re}\,a_1(u) \ge c_1 > 0$, and low-mode radius $r_{N_0} := r_{L^2}(N_0)$. Let $H_0 := N_0([u_0^-, u_0^+])$ and $H_1 := N_0([u_1^-, u_1^+])$ be two sub-strips of $N_0$ with strictly disjoint intervals $[u_0^-, u_0^+] \cap [u_1^-, u_1^+] = \emptyset$, and set $\mathrm{gap}_u := \max(u_1^- - u_0^+, u_0^- - u_1^+) > 0$. Suppose transitions $e_0, e_1, \dots, e_{m+1}$ (with Poincaré maps $P_i$, return times $t_i$, reflection flags $\varrho_i \in \{0, 1\}$, windows $I_{\tau, i} = [T_{0,i} - \tau_{\max, i}, T_{0,i} + \tau_{\max, i}]$, transversality bounds $c_{g,i} > 0$, margins $\mu_{\mathrm{win}, i} > 0$, window radii $r_{\mathrm{win}, i}$, and $X_\nu$ bounds $R_{\max, i}$) satisfy Lemma 7 and the covering relations
$$
H_0 \stackrel{P_0}{\Longrightarrow} N_0, \qquad
H_1 \stackrel{P_1}{\Longrightarrow} N_1 \stackrel{P_2}{\Longrightarrow} N_2 \stackrel{P_3}{\Longrightarrow} \cdots \stackrel{P_m}{\Longrightarrow} N_m \stackrel{P_{m+1}}{\Longrightarrow} N_0.
\tag{6.1}
$$
(The intermediate boxes $N_1, \dots, N_m$ are not required to be disjoint from each other or from $N_0$.) Define
$$
T_0^+ := T_{0,0} + \tau_{\max, 0}, \qquad
T_1^+ := \sum_{i=1}^{m+1} (T_{0,i} + \tau_{\max, i}), \qquad
t_{\min} := \min(T_{0,0} - \tau_{\max, 0},\; T_{0,1} - \tau_{\max, 1}) > 0,
$$
and $d_{\mathrm{refl}} := \|P_L(p_0 - \mathcal{S}_1(p_0))\|_2$.

**Lemma 10 (Symbolic dynamics and compact strictly flow-invariant set).** *Assume (6.1) and $\mathrm{sep}_{N_0} := d_{\mathrm{refl}} - 2 r_{N_0} > 0$. Then:*
1. *For all $u \in H_0$ and $v \in H_1$, $\|u - v\|_2 \ge \|P_L(u - v)\|_2 \ge d_{H_{01}} := \sqrt{2}\,\mathrm{gap}_u / \|(W_0)_{0,\cdot}\|_{\mathbb{R}^{2K}} > 0$. In particular, $H_0 \cap H_1 = \emptyset$.*
2. *Define $D_{1,0} := H_1$ and inductively $D_{1,j} := \{u \in D_{1,j-1} : (P_j \circ \cdots \circ P_1)(u) \in N_j\}$ for $1 \le j \le m$, and set $D_1 := D_{1,m}$ and $D := H_0 \cup D_1$. Then $D$ is compact in $X$, and the maps $\widetilde{P} : D \to \Sigma_0$ and $\tilde{t} : D \to (t_{\min}, \max(T_0^+, T_1^+))$ given by*
   $$
   \widetilde{P}(x) := \begin{cases} P_0(x), & x \in H_0, \\ (P_{m+1} \circ \cdots \circ P_1)(x), & x \in D_1, \end{cases}
   \qquad
   \tilde{t}(x) := \begin{cases} t_0(x), & x \in H_0, \\ \sum_{j=1}^{m+1} t_j(z_{j-1}(x)), & x \in D_1, \end{cases}
   $$
   *(where $z_0(x) := x$ and $z_j(x) := P_j(z_{j-1}(x))$) are $L^2$-continuous, with $\tilde{t}(x) < T_0^+$ on $H_0$ and $\tilde{t}(x) < T_1^+$ on $D_1$. For every $x \in D$, there exists $h_x \in O(2)$ such that $\widetilde{P}(x) = h_x \varphi_{\tilde{t}(x)}(x)$, and $t \mapsto \varphi_t(x)$ belongs to $C([0, \tilde{t}(x) + \mu_{\mathrm{win}}], X_\nu)$ with $\|\varphi_t(x)\|_\nu \le R_* := \max_{0 \le i \le m+1} R_{\max, i}$, where $\mu_{\mathrm{win}} := \min(\mu_{\mathrm{win}, 0}, \mu_{\mathrm{win}, m+1}) > 0$.*
3. *Let $K_0 \subset D$ be the set of all $x \in D$ admitting a sequence $(x^{(k)})_{k \in \mathbb{Z}}$ in $D$ with $x^{(0)} = x$ and $\widetilde{P}(x^{(k)}) = x^{(k+1)}$ for all $k \in \mathbb{Z}$. Then $K_0$ is nonempty and compact in $X$, $\widetilde{P}(K_0) = K_0$, and the coding map $\pi : K_0 \to \{0, 1\}^{\mathbb{N}_0}$ defined by $(\pi(x))_k = 0$ if $\widetilde{P}^k(x) \in H_0$ and $1$ if $\widetilde{P}^k(x) \in H_1$ is a continuous surjection satisfying $\pi \circ \widetilde{P} = \sigma \circ \pi$.*
4. *The set $K := \{g \varphi_t(x) : g \in O(2),\; x \in K_0,\; 0 \le t \le \tilde{t}(x)\}$ is nonempty, compact in $X$, $O(2)$-invariant, and satisfies $\varphi_s(K) = K$ for all $s \ge 0$ and $\sup_{z \in K} \|z\|_\nu \le R_*$. Every $z \in K$ yields a global classical solution $t \mapsto \varphi_t(z) \in C([0, \infty), X_\nu)$, and $K$ is disjoint from $\{u \in X : \tau_a R u = u\}$ for every $a \in \mathbb{R}$.*

*Proof.*
(1) For $u \in H_0$ and $v \in H_1$, $P_L(v - u) \in E_{\Sigma_0}$ and $z_u(v) - z_u(u) = (W_0)_{0,\cdot} \iota(P_L(v - u))$. By Cauchy–Schwarz, $\mathrm{gap}_u \le |z_u(v) - z_u(u)| \le \|(W_0)_{0,\cdot}\|_{\mathbb{R}^{2K}} \|\iota(P_L(v - u))\|_{\mathbb{R}^{2K}} = 2^{-1/2} \|(W_0)_{0,\cdot}\|_{\mathbb{R}^{2K}} \|P_L(v - u)\|_2$ (note $(W_0)_{0,\cdot} \ne 0$ since $W_0 V_0 = I_{d_s}$).

(2) Since $H_0, H_1, N_1, \dots, N_m$ are compact (hence closed) in $X$ and each $P_j$ is $L^2$-continuous on its domain by Lemma 7(a), induction on $j$ shows that $D_{1,j}$ is closed in $D_{1,j-1}$ and $P_j \circ \cdots \circ P_1$ is continuous on $D_{1,j-1}$. Thus $D_1$ is compact, and since $H_0$ and $D_1 \subset H_1$ are disjoint compact sets, $D = H_0 \cup D_1$ is compact and $\widetilde{P}, \tilde{t}$ are continuous on $D$. The bounds on $\tilde{t}$ are immediate from $t_i \in (T_{0,i} - \tau_{\max, i}, T_{0,i} + \tau_{\max, i})$. For $x \in H_0$, Lemma 7(a) directly gives $P_0(x) = h_x \varphi_{t_0(x)}(x)$ and $\|\varphi_t(x)\|_\nu \le R_{\max, 0}$ on $[0, T_{0,0} + \tau_{\max, 0}] \supset [0, t_0(x) + \mu_{\mathrm{win}}]$. For $x \in D_1$, write $z_j = z_j(x) = h_j \varphi_{t_j(z_{j-1})}(z_{j-1})$ ($h_j \in O(2)$, $1 \le j \le m + 1$), $S_0 := 0$, $S_j := \sum_{l=1}^j t_l(z_{l-1})$, $G_0 := I$, and $G_j := h_j \cdots h_1 \in O(2)$. Define $u(t) := G_{j-1}^{-1} \varphi_{t - S_{j-1}}(z_{j-1})$ for $t \in [S_{j-1}, S_j]$ ($1 \le j \le m$) and for $t \in [S_m, S_m + T_{0,m+1} + \tau_{\max, m+1}]$ ($j = m + 1$). At each junction $t = S_j$, $G_{j-1}^{-1} \varphi_{t_j(z_{j-1})}(z_{j-1}) = G_{j-1}^{-1} h_j^{-1} z_j = G_j^{-1} z_j$, so $u$ is continuous in $X_\nu$; by Lemma 3(2) and Lemma 3(5), each $u_k$ satisfies (2.2) on each piece (with matching one-sided derivatives at $S_j$), hence $u$ satisfies (2.3) on $[0, S_m + T_{0,m+1} + \tau_{\max, m+1}] \supset [0, \tilde{t}(x) + \mu_{\mathrm{win}}]$. By Lemma 3(4), $u(t) = \varphi_t(x)$ there; by Lemma 1(5), $\|u(t)\|_\nu \le R_*$; and at $t = S_{m+1} = \tilde{t}(x)$, $G_{m+1} \varphi_{\tilde{t}(x)}(x) = z_{m+1} = \widetilde{P}(x)$.

(3) To prove surjectivity of $\pi$ (and nonemptiness of $K_0$), fix any $\omega = (\omega_k)_{k \in \mathbb{Z}} \in \{0, 1\}^{\mathbb{Z}}$. For each integer $r \ge 1$, expand the finite word $(\omega_{-r}, \omega_{-r+1}, \dots, \omega_r)$ into a cyclic covering chain by replacing each symbol $0$ with $H_0 \stackrel{P_0}{\Longrightarrow} N_0$ and each symbol $1$ with the $(m+1)$-step block $H_1 \stackrel{P_1}{\Longrightarrow} N_1 \stackrel{P_2}{\Longrightarrow} \cdots \stackrel{P_m}{\Longrightarrow} N_m \stackrel{P_{m+1}}{\Longrightarrow} N_0$. Since both $H_0$ and $H_1$ are sub-strips of $N_0$, Lemma 8 applies and produces a periodic chain of points; keeping the points at the starts of the $2r + 1$ symbol blocks and extending $(2r+1)$-periodically yields a sequence $(x_r^{(k)})_{k \in \mathbb{Z}}$ in $D$ with $\widetilde{P}(x_r^{(k)}) = x_r^{(k+1)}$ for all $k \in \mathbb{Z}$ and $x_r^{(k)} \in H_{\omega_k} \cap D$ for all $|k| \le r$. Since $D$ is compact and metrizable, a Cantor diagonal extraction yields a subsequence $r_l \to \infty$ and points $x^{(k)} \in D$ such that $x_{r_l}^{(k)} \to x^{(k)}$ in $X$ for every $k \in \mathbb{Z}$. By continuity of $\widetilde{P}$, $\widetilde{P}(x^{(k)}) = x^{(k+1)}$ for all $k \in \mathbb{Z}$, so $x^{(0)} \in K_0$; since $H_0$ and $D_1$ are closed, $x^{(k)} \in H_{\omega_k}$ for all $k \in \mathbb{Z}$, so $(\pi(x^{(0)}))_k = \omega_k$ for all $k \ge 0$. (Extending any $\alpha \in \{0, 1\}^{\mathbb{N}_0}$ by $\omega_k = 0$ for $k < 0$ proves $\pi$ is surjective.)

The same diagonal extraction shows that if $y_r \in K_0$ converges to $y \in D$, then $y \in K_0$; hence $K_0$ is closed in $D$ and therefore compact. Shifting a witnessing sequence $(x^{(k)})$ by $+1$ gives $\widetilde{P}(x^{(0)}) = x^{(1)} \in K_0$, and $x^{(0)} = \widetilde{P}(x^{(-1)})$ with $x^{(-1)} \in K_0$ gives $K_0 \subset \widetilde{P}(K_0)$; thus $\widetilde{P}(K_0) = K_0$. For each $k \ge 0$, $\{x \in K_0 : (\pi(x))_k = i\} = (\widetilde{P}^k)^{-1}(K_0 \cap H_i)$ ($i \in \{0, 1\}$) is closed (hence also open, as the two sets partition $K_0$), so $\pi$ is continuous; $\pi \circ \widetilde{P} = \sigma \circ \pi$ holds directly from the definition.

(4) For every $x \in K_0$, writing $x_k := \widetilde{P}^k(x)$ and $s_k := \sum_{j=0}^{k-1} \tilde{t}(x_j)$ ($s_0 := 0$), we have $s_k \ge k t_{\min} \to +\infty$. Gluing the pieces from (2) inductively (with $x_k = \widehat{G}_k \varphi_{s_k}(x)$, $\widehat{G}_k \in O(2)$) and applying Lemma 3(4)–(5) shows that $t \mapsto \varphi_t(x)$ belongs to $C([0, \infty), X_\nu)$ with $\|\varphi_t(x)\|_\nu \le R_*$ for all $t \ge 0$, and is a classical solution of (1.1) by Lemma 3(2). By Lemma 1(5) and Lemma 3(5), the same holds for every $z = g \varphi_t(x) \in K$, and $g'(K) = K$ for all $g' \in O(2)$.

To check $\varphi_s(K) = K$ for $s \ge 0$, let $z = g \varphi_t(x) \in K$ ($x \in K_0$, $0 \le t \le \tilde{t}(x)$). Forward: choose $k \ge 0$ with $s_k \le t + s \le s_{k+1}$; then $\varphi_s(z) = g \varphi_{t+s}(x) = g \varphi_{t+s-s_k}(\widehat{G}_k^{-1} x_k) = g \widehat{G}_k^{-1} \varphi_{t+s-s_k}(x_k) \in K$. Backward: take a witnessing sequence $(x^{(k)})_{k \in \mathbb{Z}}$ in $K_0$ with $x^{(0)} = x$, set $U_0 := 0$ and $U_r := \sum_{j=1}^r \tilde{t}(x^{(-j)}) \ge r t_{\min} \to +\infty$, and let $r \ge 0$ be minimal with $U_r + t \ge s$. Then $t' := U_r + t - s$ lies in $[0, \tilde{t}(x^{(-r)})]$ (for $r = 0$, $t' = t - s \le t \le \tilde{t}(x)$; for $r \ge 1$, $U_{r-1} + t < s$ gives $t' < \tilde{t}(x^{(-r)})$). Since $x = \widetilde{P}^r(x^{(-r)}) = g_r \varphi_{U_r}(x^{(-r)})$ for some $g_r \in O(2)$, setting $z' := g g_r \varphi_{t'}(x^{(-r)}) \in K$ gives $\varphi_s(z') = g g_r \varphi_{U_r + t}(x^{(-r)}) = g g_r \varphi_t(g_r^{-1} x) = g \varphi_t(x) = z$.

For compactness, let $T_{\mathrm{hi}} := \max(T_0^+, T_1^+)$. Since $\tilde{t}$ is continuous on compact $K_0$, $\Omega := \{(x, t) \in K_0 \times [0, T_{\mathrm{hi}}] : 0 \le t \le \tilde{t}(x)\}$ is compact. Because $\sup_{K_0 \times [0, T_{\mathrm{hi}}]} \|\varphi_t(x)\|_\nu \le R_*$, both $M_1 := \sup_{z \in K} \|z_x\|_\infty$ and $L_t := \sup_{z \in K} \|f(z)\|_2$ are finite (Lemma 1(2) and Lemma 3(2)), so $(x, t) \mapsto \varphi_t(x)$ is continuous on $\Omega$ by Lemma 3(3). Since $(s, \varepsilon, v) \mapsto \tau_s R^\varepsilon v$ is continuous on $[0, L] \times \{0, 1\} \times X$ (by dominated convergence, as in Lemma 7(a)), $K$ is the continuous image of the compact set $[0, L] \times \{0, 1\} \times \Omega$, hence compact in $X$.

Finally, suppose $z = g \varphi_t(x) \in K$ satisfies $\tau_a R z = z$ for some $a \in \mathbb{R}$. Set $s := \tilde{t}(x) - t \ge 0$; then $\varphi_s(z) = g h_x^{-1} \widetilde{P}(x)$, and by Lemma 3(5), $\tau_a R \varphi_s(z) = \varphi_s(\tau_a R z) = \varphi_s(z)$. Thus $y := \widetilde{P}(x) \in K_0 \subset N_0$ is fixed by $q (\tau_a R) q^{-1}$, where $q := h_x g^{-1} = \tau_c R^\varepsilon \in O(2)$. Using $R \tau_r = \tau_{-r} R$, we have $q (\tau_a R) q^{-1} = \tau_b R$ with $b = a + 2c$ if $\varepsilon = 0$ and $b = 2c - a$ if $\varepsilon = 1$. Hence $y = \mathcal{S}_0(y) = \mathcal{S}_0(\tau_b R y) = \mathcal{S}_1(y)$. Since $\mathcal{S}_1|_{\mathcal{H}} = \tau_{11} R$ is an isometry commuting with $P_L$,
$$
0 = \|P_L(y - \mathcal{S}_1(y))\|_2 \ge \|P_L(p_0 - \mathcal{S}_1(p_0))\|_2 - \|P_L(y - p_0)\|_2 - \|P_L(\mathcal{S}_1(y) - \mathcal{S}_1(p_0))\|_2 \ge d_{\mathrm{refl}} - 2 r_{N_0} = \mathrm{sep}_{N_0} > 0,
$$
a contradiction. (Note that every shifted odd function $u(x) = v(x + c)$ with $v(-y) = -v(y)$ satisfies $\tau_{2c} R u = u$.) $\square$

**Lemma 11 ($O(2)$ slice separation and topological entropy lower bound).** *In the setting of Lemma 10, assume in addition that*
$$
\mathrm{sep}_w := \min\bigl(d_{\mathrm{refl}} - r_{N_0} - r_{\mathrm{win}, 0},\; d_{\mathrm{refl}} - r_{N_0} - r_{\mathrm{win}, m+1}\bigr) > 0,
$$
*and let $c > 0$ satisfy $e^{-c T_0^+} + e^{-c T_1^+} > 1$. Then the equation $e^{-h T_0^+} + e^{-h T_1^+} = 1$ has a unique root $h_* > 0$, we have $h_* > c$, and for every $T > 0$,*
$$
h_{\mathrm{top}}(\varphi_T|_K) \ge h_* T > c T.
$$

*Proof.* Define $d_{O(2)}(u, v) := \inf_{g \in O(2)} \|u - g v\|_2$ on $X$. Because $O(2)$ acts by linear isometries and $(s, \varepsilon) \mapsto \tau_s R^\varepsilon v$ is continuous on the compact set $[0, L] \times \{0, 1\}$, the infimum is attained, $d_{O(2)}$ is symmetric, $O(2)$-invariant in each argument, satisfies the triangle inequality and $d_{O(2)}(u, v) \le \|u - v\|_2$, and $d_{O(2)}(u, v) = 0$ iff $u \in O(2)\,v$.

*Step 1 (Low-mode slice Lipschitz bound).* Put $M_0 := \|P_L p_0\|_2 + r_{N_0}$ and $C_1 := 1 + \sqrt{2}\,K M_0 / c_1$. Let $u \in N_0$ (so $|a_1(u)| = \mathrm{Re}\,a_1(u) \ge c_1 > 0$ and $\|P_L u\|_2 \le M_0$) and let $v \in X$ satisfy $\|u - v\|_2 < \sqrt{2}\,c_1$. Then $|a_1(u) - a_1(v)| \le 2^{-1/2}\|u - v\|_2 < c_1$, so $a_1(v) \ne 0$. Writing $\zeta_u := \overline{a_1(u)}/|a_1(u)|$ and $\zeta_v := \overline{a_1(v)}/|a_1(v)|$, the identity $\frac{z}{|z|} - \frac{w}{|w|} = \frac{z - w}{|z|} + w\frac{|w| - |z|}{|z|\,|w|}$ gives
$$
|\zeta_u - \zeta_v| \le \frac{2 |a_1(u) - a_1(v)|}{|a_1(u)|} \le \frac{\sqrt{2}}{c_1} \|u - v\|_2.
$$
For $1 \le k \le K$, $|\zeta_u^k - \zeta_v^k| = |\zeta_u - \zeta_v|\,\bigl|\sum_{j=0}^{k-1} \zeta_u^j \zeta_v^{k-1-j}\bigr| \le K |\zeta_u - \zeta_v|$, so
$$
|(\mathcal{S}_0 u)_k - (\mathcal{S}_0 v)_k| = |\zeta_u^k a_k(u) - \zeta_v^k a_k(v)| \le |a_k(u) - a_k(v)| + K |\zeta_u - \zeta_v|\,|a_k(u)|.
$$
Taking the $\ell^2$ norm (scaled by $\sqrt{2}$) and applying the triangle inequality gives $\|P_L(\mathcal{S}_0 u - \mathcal{S}_0 v)\|_2 \le \|P_L(u - v)\|_2 + K |\zeta_u - \zeta_v|\,\|P_L u\|_2 \le C_1 \|u - v\|_2$.

*Step 2 (Uniform $O(2)$-injectivity on $N_0$).* If $x, y \in N_0$ satisfy $d_{O(2)}(x, y) = 0$, then $x \in O(2)\,y \cap \mathcal{H} = \{y, \mathcal{S}_1(y)\}$ by (5.0). Since $\|P_L(x - \mathcal{S}_1(y))\|_2 \ge d_{\mathrm{refl}} - 2 r_{N_0} = \mathrm{sep}_{N_0} > 0$, we must have $x = y$. Consequently, for every $\rho > 0$ there exists $\gamma(\rho) > 0$ such that for all $x, y \in N_0$, $d_{O(2)}(x, y) < \gamma(\rho)$ implies $\|x - y\|_2 < \rho$: otherwise, sequences $x_r, y_r \in N_0$ with $\|x_r - y_r\|_2 \ge \rho$ and $d_{O(2)}(x_r, y_r) \to 0$ would, by compactness of $N_0$, have a convergent subsequence $(x_{r_l}, y_{r_l}) \to (x, y) \in N_0 \times N_0$ with $\|x - y\|_2 \ge \rho$ and $d_{O(2)}(x, y) = 0$ (since $|d_{O(2)}(x, y) - d_{O(2)}(x_{r_l}, y_{r_l})| \le \|x - x_{r_l}\|_2 + \|y - y_{r_l}\|_2$), a contradiction.

*Step 3 (Inductive symbol matching).* Put $c_g := \min(c_{g,0}, c_{g,m+1}) > 0$, $\mu_{\mathrm{win}} := \min(\mu_{\mathrm{win},0}, \mu_{\mathrm{win},m+1}) > 0$, $C_2 := 2^{-1/2} \|n_0\|_{\mathbb{R}^{2K}} C_1$, $M_1 := \sup_{z \in K} \|z_x\|_\infty < \infty$, and $L_t := \sup_{z \in K} \|f(z)\|_2 < \infty$ (from Lemma 10(4); note that for every $z \in K$ and $t_1, t_2 \ge 0$, $\|\varphi_{t_2}(z) - \varphi_{t_1}(z)\|_2 \le L_t |t_2 - t_1|$ by Minkowski's integral inequality applied to $\varphi_{t_2}(z) - \varphi_{t_1}(z) = \int_{t_1}^{t_2} \partial_t \varphi_s(z)\,ds$). By uniform continuity of $\tilde{t}$ on the compact set $K_0$, choose $\rho \in (0, d_{H_{01}}]$ such that $|\tilde{t}(x) - \tilde{t}(y)| < \mu_{\mathrm{win}}/2$ whenever $x, y \in K_0$ satisfy $\|x - y\|_2 < \rho$. Let $\gamma := \gamma(\rho) > 0$ from Step 2, and choose $\delta > 0$ small enough that
$$
\delta < \sqrt{2}\,c_1, \qquad C_1 \delta < \mathrm{sep}_w, \qquad \eta := \frac{C_2}{c_g}\,\delta < \frac{\mu_{\mathrm{win}}}{2}, \qquad \delta + L_t \eta < \gamma.
$$
Let $x, y \in K_0$ and $S \ge 0$ satisfy $\sup_{t \in [0, S]} d_{O(2)}(\varphi_t(x), \varphi_t(y)) < \delta$. Write $x_k := \widetilde{P}^k(x)$, $y_k := \widetilde{P}^k(y)$, $\alpha := \pi(x)$, $\beta := \pi(y)$, $s_k := \sum_{j=0}^{k-1} \tilde{t}(x_j)$, and $s'_k := \sum_{j=0}^{k-1} \tilde{t}(y_j)$ ($s_0 = s'_0 = 0$). We prove by induction on $k \ge 0$ that whenever $s_k \le S$,
$$
|s_k - s'_k| \le \eta \qquad \text{and} \qquad \|x_k - y_k\|_2 < \rho.
\tag{6.2}
$$
For $k = 0$, $s_0 = s'_0 = 0$ and $d_{O(2)}(x_0, y_0) < \delta < \gamma$, so $\|x_0 - y_0\|_2 < \rho$. Assume (6.2) holds for $k$ and suppose $s_{k+1} \le S$ (note $s_k < s_{k+1} \le S$). Since $\|x_k - y_k\|_2 < \rho \le d_{H_{01}}$, Lemma 10(1) forces $\alpha_k = \beta_k$, and our choice of $\rho$ gives $|\tilde{t}(x_k) - \tilde{t}(y_k)| < \mu_{\mathrm{win}}/2$. Hence
$$
|s_{k+1} - s'_{k+1}| \le |s_k - s'_k| + |\tilde{t}(x_k) - \tilde{t}(y_k)| < \eta + \frac{\mu_{\mathrm{win}}}{2} < \mu_{\mathrm{win}}.
$$
Let $i := 0$ if $\beta_k = 0$ and $i := m + 1$ if $\beta_k = 1$. By the gluing in Lemma 10(2) and (4), there exist $S_* \ge 0$, $G_* \in O(2)$, and $z_*$ in the domain of $P_i$ (namely $z_* = y_k \in H_0$ and $S_* = s'_k$ if $i = 0$; $z_* = z_m(y_k) \in N_m$ and $S_* = s'_k + \sum_{j=1}^m t_j(z_{j-1}(y_k))$ if $i = m + 1$) such that $s'_{k+1} = S_* + t_i(z_*)$ and $G_* \varphi_{S_* + \tau}(y) = \varphi_\tau(z_*)$ for all $\tau \in I_{\tau, i}$. Set $J' := [s'_{k+1} - \mu_{\mathrm{win}},\, s'_{k+1} + \mu_{\mathrm{win}}]$; since $\mu_{\mathrm{win}} \le \mu_{\mathrm{win}, i}$, we have $t - S_* \in I_{\tau, i}$ for every $t \in J'$, and in particular $s_{k+1} \in J'$. Define $w(t) := \mathcal{S}_{\varrho_i}(\varphi_{t - S_*}(z_*)) = \mathcal{S}_{\varrho_i}(G_* \varphi_t(y)) \in O(2)\,\varphi_t(y) \cap \mathcal{H}$ for $t \in J'$. Then $w(s'_{k+1}) = P_i(z_*) = y_{k+1} \in \Sigma_0$, $\|P_L(w(t) - p_0)\|_2 \le r_{\mathrm{win}, i}$ on $J'$, and $\psi(t) := n_0^\top P_L(w(t) - p_0)$ is $C^1$ on $J'$ with $\psi(s'_{k+1}) = 0$ and $\psi'(t) \ge c_{g, i} \ge c_g > 0$.

Since $s_{k+1} \le S$ and $x_{k+1} \in O(2)\,\varphi_{s_{k+1}}(x)$, we have $d_{O(2)}(x_{k+1}, \varphi_{s_{k+1}}(y)) = d_{O(2)}(\varphi_{s_{k+1}}(x), \varphi_{s_{k+1}}(y)) < \delta$. Pick $g \in O(2)$ with $\|x_{k+1} - g \varphi_{s_{k+1}}(y)\|_2 < \delta$. Since $x_{k+1} \in N_0 \subset \mathcal{H}$ and $\delta < \sqrt{2}\,c_1$, Step 1 gives $\|P_L(x_{k+1} - \mathcal{S}_0(g \varphi_{s_{k+1}}(y)))\|_2 \le C_1 \delta$. By (5.0), $\mathcal{S}_0(g \varphi_{s_{k+1}}(y)) \in O(2)\,\varphi_{s_{k+1}}(y) \cap \mathcal{H} = \{w(s_{k+1}),\, \mathcal{S}_1(w(s_{k+1}))\}$. Because $\mathcal{S}_1|_{\mathcal{H}} = \tau_{11} R$ is an involutive isometry commuting with $P_L$,
$$
\|P_L(x_{k+1} - \mathcal{S}_1(w(s_{k+1})))\|_2 = \|P_L(\mathcal{S}_1(x_{k+1}) - w(s_{k+1}))\|_2 \ge d_{\mathrm{refl}} - r_{N_0} - r_{\mathrm{win}, i} \ge \mathrm{sep}_w > C_1 \delta.
$$
Thus $\mathcal{S}_0(g \varphi_{s_{k+1}}(y)) = w(s_{k+1})$, so $\|P_L(x_{k+1} - w(s_{k+1}))\|_2 \le C_1 \delta$. Since $x_{k+1} \in \Sigma_0$, $n_0^\top P_L(x_{k+1} - p_0) = 0$, and Cauchy–Schwarz gives
$$
|\psi(s_{k+1})| = \bigl|n_0^\top \iota(P_L(w(s_{k+1}) - x_{k+1}))\bigr| \le 2^{-1/2} \|n_0\|_{\mathbb{R}^{2K}} C_1 \delta = C_2 \delta.
$$
By the mean value theorem applied to $\psi$ between $s_{k+1}$ and $s'_{k+1}$ in $J'$, $c_g |s_{k+1} - s'_{k+1}| \le |\psi(s_{k+1}) - \psi(s'_{k+1})| \le C_2 \delta$, so $|s_{k+1} - s'_{k+1}| \le \eta$. Finally, since $y_{k+1} \in O(2)\,\varphi_{s'_{k+1}}(y)$,
$$
d_{O(2)}(x_{k+1}, y_{k+1}) = d_{O(2)}(\varphi_{s_{k+1}}(x), \varphi_{s'_{k+1}}(y))
\le d_{O(2)}(\varphi_{s_{k+1}}(x), \varphi_{s_{k+1}}(y)) + \|\varphi_{s_{k+1}}(y) - \varphi_{s'_{k+1}}(y)\|_2
< \delta + L_t \eta < \gamma,
$$
so Step 2 gives $\|x_{k+1} - y_{k+1}\|_2 < \rho$, closing the induction.

*Step 4 (Separated sets and word counting).* The function $\Phi(h) := e^{-h T_0^+} + e^{-h T_1^+}$ is continuous and strictly decreasing on $[0, \infty)$ with $\Phi(0) = 2$ and $\lim_{h \to \infty} \Phi(h) = 0$, so there is a unique $h_* > 0$ with $\Phi(h_*) = 1$; since $\Phi(c) > 1 = \Phi(h_*)$, we have $h_* > c$. Put $a := e^{-h_* T_0^+} \in (0, 1)$, $b := e^{-h_* T_1^+} \in (0, 1)$ (so $a + b = 1$), and $\bar{T} := a T_0^+ + b T_1^+ > 0$.

Fix $T > 0$ and set $\varepsilon := \frac{1}{2} e^{-(\frac{1}{4} + \frac{1}{2} M_1) T} \delta > 0$. For every integer $n$ large enough that $k_0 := \lfloor n T a / \bar{T} \rfloor \ge 1$ and $k_1 := \lfloor n T b / \bar{T} \rfloor \ge 1$, put $Q_n := k_0 + k_1 \le n T / \bar{T}$. Then
$$
n T - T_0^+ - T_1^+ < k_0 T_0^+ + k_1 T_1^+ \le \frac{n T}{\bar{T}}(a T_0^+ + b T_1^+) = n T.
$$
Let $\mathcal{W}_n \subset \{0, 1\}^{Q_n}$ be the set of all $\binom{Q_n}{k_1}$ binary words containing $k_0$ zeros and $k_1$ ones. Using surjectivity of $\pi$ (Lemma 10(3)), for each $\xi \in \mathcal{W}_n$ pick $x_\xi \in K_0 \subset K$ whose coding $\pi(x_\xi)$ starts with $\xi$ (followed by zeros). We claim that for distinct $\xi, \xi' \in \mathcal{W}_n$, $\max_{0 \le j < n} \|\varphi_{j T}(x_\xi) - \varphi_{j T}(x_{\xi'})\|_2 > \varepsilon$. Suppose to the contrary that this maximum is at most $\varepsilon$. For any $t \in [0, n T]$, write $t = j T + r$ with $j \in \{0, \dots, n - 1\}$ and $r \in [0, T]$; by Lemma 3(3),
$$
d_{O(2)}(\varphi_t(x_\xi), \varphi_t(x_{\xi'})) \le \|\varphi_t(x_\xi) - \varphi_t(x_{\xi'})\|_2 \le e^{(\frac{1}{4} + \frac{1}{2} M_1) T} \varepsilon = \frac{\delta}{2} < \delta.
$$
Let $k \in \{0, \dots, Q_n - 1\}$ be the first index with $\xi_k \ne \xi'_k$. For $x = x_\xi$ and $y = x_{\xi'}$, $s_k = \sum_{j=0}^{k-1} \tilde{t}(x_j) \le k_0 T_0^+ + k_1 T_1^+ \le n T$, so Step 3 (with $S = n T$) gives $\|x_k - y_k\|_2 < \rho \le d_{H_{01}}$ and hence $\xi_k = \xi'_k$, a contradiction. Thus $E_n := \{x_\xi : \xi \in \mathcal{W}_n\}$ is $(n, \varepsilon)$-separated for $\varphi_T|_K$ in $(K, \|\cdot\|_2)$ (and $(n, \sqrt{22}\,\varepsilon)$-separated in $(K, \|\cdot\|_{L^2(0, L)})$), so $s(n, \varepsilon; \varphi_T|_K) \ge \binom{Q_n}{k_1}$.

To bound $\binom{Q_n}{k_1}$ from below, set $\hat{a} := k_0 / Q_n \in (0, 1)$, $\hat{b} := k_1 / Q_n \in (0, 1)$, and $w_j := \binom{Q_n}{j} \hat{a}^{Q_n - j} \hat{b}^j$ ($0 \le j \le Q_n$). For $0 \le j < Q_n$, $w_{j+1}/w_j = \frac{(Q_n - j) k_1}{(j + 1)(Q_n - k_1)} \ge 1$ iff $j \le k_1 - 1 + k_1 / Q_n$, i.e., iff $j \le k_1 - 1$ (since $0 < k_1 / Q_n < 1$). Thus $w_{k_1} = \max_{0 \le j \le Q_n} w_j$, so $1 = \sum_{j=0}^{Q_n} w_j \le (Q_n + 1) w_{k_1}$, giving $\binom{Q_n}{k_1} \ge (Q_n + 1)^{-1} \hat{a}^{-k_0} \hat{b}^{-k_1}$. Taking logarithms and dividing by $n$,
$$
\frac{1}{n} \log s(n, \varepsilon; \varphi_T|_K) \ge -\frac{\log(Q_n + 1)}{n} - \frac{k_0}{n} \log \hat{a} - \frac{k_1}{n} \log \hat{b}.
$$
Since $n T a / \bar{T} - 1 < k_0 \le n T a / \bar{T}$ and $n T b / \bar{T} - 1 < k_1 \le n T b / \bar{T}$, as $n \to \infty$ we have $k_0 / n \to T a / \bar{T}$, $k_1 / n \to T b / \bar{T}$, $Q_n / n \to T(a + b)/\bar{T} = T / \bar{T}$, $\hat{a} \to a$, $\hat{b} \to b$, and $n^{-1}\log(Q_n + 1) \to 0$. Using $-\log a = h_* T_0^+$ and $-\log b = h_* T_1^+$, the right-hand side converges to
$$
\frac{T}{\bar{T}}\bigl(-a \log a - b \log b\bigr) = \frac{T h_*}{\bar{T}}\bigl(a T_0^+ + b T_1^+\bigr) = h_* T.
$$
Hence $\limsup_{n \to \infty} \frac{1}{n} \log s(n, \varepsilon; \varphi_T|_K) \ge h_* T$. Since $s(n, \varepsilon'; \varphi_T|_K)$ is nonincreasing in $\varepsilon' > 0$, letting $\varepsilon' \downarrow 0$ yields $h_{\mathrm{top}}(\varphi_T|_K) \ge h_* T > c T$. $\square$

---

## 7. Certified computation and numerical results

### 7.1. Architecture and soundness

The verification package consists of:
- `certificate.json` (SHA-256 `f29a68605820a704aa1500f06e5fd803a4ead481da95c7b27c43b22d92bc4d07`, format `KS22_CHAOS_CERT_V2`): an integer-only JSON file (parsed with `parse_float` and `parse_constant` rejected, duplicate keys rejected, strict key sets, and canonical integer strings). It sets $L = 22$, $K = 14$, $M = 44$, $M_\psi = 28$, $\nu = 5/4$, and stores:
  - the Milestone 1 block `rpo`: box $N_{\mathrm{rpo}}$ (center $p_* \in X_{44}$ scaled by $10^{32}$, normal $n$ scaled by $10^8$, basis $V$ with exact integer orthogonality $V_{K,j} = 0$ and $n^\top V_{\cdot,j} = 0$), self-transition `M1-RPO` ($\varrho = 0$, $c_u = 0$, $h_u = r_u$), and claimed intervals `T_claim` and `ell_claim`;
  - the Milestones 2–3 block `chaos`: $m + 1 = 8$ section boxes $N_0, \dots, N_{7}$ (centers scaled by $10^{32}$, normals scaled by $10^{12}$, bases $V_i$ constructed numerically from the forward/backward 1D hyperbolic splitting and forward-propagated symmetric discrete-Lyapunov square roots $P_i^{1/2}$ with $\rho = 0.25$, then quantized with exact integer orthogonality $V_{i,K,j} = 0$ and $n_i^\top V_{i,\cdot,j} = 0$), $m + 2 = 9$ transitions $e_0, \dots, e_8$, and `h_claim` $= 143/10000$. To halve $h_0$ and shrink the quadratic crossing-window remainder, $N_0$ is centered midway between the pre-periodic orbit and the homoclinic departure point ($p_0 \approx p_{\mathrm{ppo}} + 1.83 \times 10^{-5} \iota^{-1}(V_{0,\cdot,0})$, $r_{u,0} = 2 \times 10^{-5}$), with $H_0 = N_0([c_0 - h_0, c_0 + h_0])$ and $H_1 = N_0([c_1 - h_1, c_1 + h_1])$, where $c_0 =$ `-18512422264793/1000000000000000000`, $h_0 =$ `19/50000000`, $c_1 =$ `2308254946141/125000000000000000`, and $h_1 =$ `3/20000000`.
- `oracle.py` (SHA-256 `5d5b0f86e14ce70972950fb505827d3fe5f0ab09fd8a972015ee668f30bb0a40`): an untrusted `numpy` witness generator (200 lines, importing only `numpy`, loaded in-process with its SHA-256 recorded in `check_output.txt`) using implicit Chebyshev-Lobatto Picard collocation (with direct Fourier convolution for $\bar{u}$ and increment solves to avoid cancellation on small $h$). No mathematical property of its returned coefficients is assumed (only that, as verified by inspection, the module has no side effects on the verifier).
- `verify.py`: the rigorous verifier in `python-flint` (`arb` / `arb_mat`) ball arithmetic (default `prec = 128` bits; no `assert` statements, no float or complex literals, no `float()`/`complex()` calls, no constant divisions, and no `numpy`/`scipy` imports). Every witness value returned by `oracle.py` is checked to be a finite built-in `int` or `float` (rejecting `bool`, `NaN`, `Inf`, and custom classes) and converted to an exact dyadic `arb` number (zero radius). All substep lengths are exact `Fraction`s summing to $T_0 + \tau_{\max}$: each macro-step of length $H = T_0 / n_{\mathrm{macro}}$ begins with the five graded substeps $(1/500, 3/500, 3/200, 7/200, 9/125)$ with degrees $(p_u, p_\psi) = (10,14), (10,14), (10,14), (10,14), (10,14)$ on the first macro-step and $(6,14), (6,14), (8,14), (8,14), (10,14)$ thereafter, followed by equal substeps of length $\le 9/50$ (degrees $(12, 14)$), and on the final macro-step ending with two substeps of length $\tau_{\max}$ centered at $T_0$ (degrees $(4, 4)$ if $\tau_{\max} \le 10^{-4}$, $(6, 8)$ if $10^{-4} < \tau_{\max} \le 1/200$, and $(10, 12)$ otherwise).

Before integrating, `verify.py` verifies in exact `Fraction` / `arb` arithmetic: the exact graph topology of (6.1) (including $c_u = 0$ and $h_u = r_{u,i-1}$ on $e_2, \dots, e_{m+1}$), containment and strict disjointness of $H_0, H_1 \subset N_0$, $\mathrm{Re}\,a_1 > 0$ on every box, invertibility of every $\widehat{V}_i$ (via `arb_mat.inv()` with entrywise finiteness checks), $e^{-c T_0^+} + e^{-c T_1^+} > 1$, $\mathrm{sep}_{N_0} > 0$, and $d_{H_{01}} > 0$. When `--threads` $> 1$, the 10 independent transitions run in parallel worker processes (each re-verifying the SHA-256 of `oracle.py`), and each worker returns $r_{\mathrm{win}}$ rounded upward to an exact `Fraction` $k / 10^{18}$ (verified by `r_win <= arb(k) / arb(10**18)` inside the worker) so no `arb` ball is serialized across processes; the parent then verifies $\mathrm{sep}_w > 0$ and bisects $h_*$ for up to 50 exact-rational steps. For $\mathcal{I}(\tilde{\gamma}, h)$, if the ball $h$ straddles $\tau_*$, `verify.py` evaluates $\max$ of both branches of (2.1) at $\mathrm{upper}(h)$, valid by monotonicity of $\mathcal{I}(\tilde{\gamma}, \cdot)$. All input radii use outward `.upper()` endpoints, while output covering inequalities compare against the exact-rational target balls.

### 7.2. Box radii and certified values (`check_output.txt`)

Running `python -I -B -O verify.py --threads 2` (`python-flint 0.9.0`, `prec = 128`) completes in `525.56s` (1868 total substeps) and prints `VERIFIED`. Exact rational box radii from `certificate.json`:

| Box | $r_u$ | $r_s$ | $\rho_2$ | $\rho_\nu$ |
|---|---|---|---|---|
| $N_{\mathrm{rpo}}$ | `1/10000000000` | `1/1000000000` | `1/20000000000` | `1/100000000` |
| $N_0$ | `1/50000` | `9/2000000` | `7/200000000` | `3/1000000` |
| $N_1$ | `1/10000000` | `1/312500` | `9/500000000` | `3/2500000` |
| $N_2$ | `1/10000000` | `19/10000000` | `69/10000000000` | `51/100000000` |
| $N_3$ | `1/10000000` | `13/10000000` | `13/1000000000` | `23/25000000` |
| $N_4$ | `1/10000000` | `3/3125000` | `7/500000000` | `3/3125000` |
| $N_5$ | `1/10000000` | `19/25000000` | `43/5000000000` | `61/100000000` |
| $N_6$ | `1/10000000` | `3/6250000` | `17/2500000000` | `3/6250000` |
| $N_7$ | `1/2500000` | `33/100000000` | `33/5000000000` | `47/100000000` |

Certified covering bounds for all 10 transitions (all decimals rounded outward from `check_output.txt`; here `u_ratio` is $\min(\sigma y_u(b), -\sigma y_u(a)) / r_{u,\mathrm{out}} > 1$, `s_ratio` is $\max_{i \ge 1} |y_{s,i}| / r_{s,\mathrm{out}} < 1$, `t2_ratio` is $\|w'_H\|_2 / \rho_{2,\mathrm{out}} < 1$, and `tnu_ratio` is $\|w'_H\|_\nu / \rho_{\nu,\mathrm{out}} < 1$):

| Transition | Edge | $\varrho$ | Substeps | $\sigma$ | $\kappa_\mu \le$ | $\mu_0 \le$ | $\dot{g} \ge$ | $M_{P,00}$ | `u_ratio` $\ge$ | `s_ratio` $\le$ | `t2_ratio` $\le$ | `tnu_ratio` $\le$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `M1-RPO` | $N_{\mathrm{rpo}} \to N_{\mathrm{rpo}}$ | `0` | `218` | `+1` | $0.2307$ | $1.843$ | $0.34582$ | `[210.5691 +/- 1.36e-5]` | $185.9$ | $0.2490$ | $0.1153$ | $0.03788$ |
| `e_0` | $H_0 \to N_0$ | `1` | `194` | `-1` | $0.2191$ | $1.835$ | $0.18588$ | `[-86.15485 +/- 3.46e-6]` | $1.430$ | $0.6320$ | $0.5736$ | $0.4547$ |
| `e_1` | $H_1 \to N_1$ | `1` | `182` | `+1` | $0.2190$ | $1.833$ | $0.18656$ | `[84.81377 +/- 2.86e-6]` | $84.85$ | $0.7117$ | $0.5382$ | $0.5516$ |
| `e_2` | $N_1 \to N_2$ | `0` | `182` | `+1` | $0.2204$ | $1.840$ | $0.10645$ | `[179.4375 +/- 4.19e-5]` | $135.5$ | $0.6965$ | $0.5583$ | $0.5540$ |
| `e_3` | $N_2 \to N_3$ | `1` | `182` | `+1` | $0.2280$ | $1.851$ | $0.18772$ | `[91.36977 +/- 3.29e-6]` | $76.71$ | $0.6651$ | $0.5324$ | $0.5563$ |
| `e_4` | $N_3 \to N_4$ | `1` | `182` | `+1` | $0.2248$ | $1.830$ | $0.18778$ | `[110.1441 +/- 3.69e-5]` | $92.78$ | $0.7077$ | $0.5598$ | $0.5590$ |
| `e_5` | $N_4 \to N_5$ | `1` | `182` | `+1` | $0.2189$ | $1.833$ | $0.18651$ | `[88.44822 +/- 2.41e-6]` | $79.48$ | $0.7062$ | $0.5587$ | $0.5489$ |
| `e_6` | $N_5 \to N_6$ | `1` | `182` | `+1` | $0.2190$ | $1.833$ | $0.18682$ | `[86.06155 +/- 4.04e-6]` | $83.09$ | $0.7001$ | $0.5541$ | $0.5538$ |
| `e_7` | $N_6 \to N_7$ | `1` | `182` | `+1` | $0.2190$ | $1.833$ | $0.18678$ | `[86.17428 +/- 1.27e-6]` | $21.00$ | $0.7011$ | $0.5501$ | $0.5459$ |
| `e_8` | $N_7 \to N_0$ | `1` | `182` | `-1` | $0.2190$ | $1.833$ | $0.18619$ | `[-86.15079 +/- 9.89e-7]` | $1.707$ | $0.5327$ | $0.4562$ | $0.3668$ |

Exact nominal times, crossing windows, defect bounds (where $d_{u,2}$ and $d_{\psi,2}$ denote the maximum substep upper bounds on $\|d_u\|_2$ and $\|\sum_r z_r d_{\psi,r}\|_2$, including the truncated-mode tails), and window margins (decimals rounded outward):

| Transition | $n_{\mathrm{macro}}$ | $T_0$ | $\tau_{\max}$ | $d_{u,2} \le$ | $d_{\psi,2} \le$ | $\tau_{\mathrm{cross}} \le$ | $\mu_{\mathrm{win}} \ge$ | $r_{\mathrm{win}} \le$ |
|---|---|---|---|---|---|---|---|---|
| `M1-RPO` | `24` | `12745941902961/781250000000` | `1/1000000` | $5.04 \times 10^{-14}$ | $4.03 \times 10^{-14}$ | $1.194 \times 10^{-7}$ | $8.806 \times 10^{-7}$ | $6.300 \times 10^{-7}$ |
| `e_0` | `24` | `716532112114717/50000000000000` | `1/1250` | $4.66 \times 10^{-14}$ | $3.71 \times 10^{-10}$ | $3.687 \times 10^{-4}$ | $4.313 \times 10^{-4}$ | $4.260 \times 10^{-4}$ |
| `e_1` | `20` | `1787848916987667/125000000000000` | `39/100000` | $1.79 \times 10^{-12}$ | $3.71 \times 10^{-10}$ | $1.936 \times 10^{-4}$ | $1.964 \times 10^{-4}$ | $2.147 \times 10^{-4}$ |
| `e_2` | `20` | `1791249999999999/125000000000000` | `1/5000` | $5.03 \times 10^{-14}$ | $2.63 \times 10^{-10}$ | $6.965 \times 10^{-5}$ | $1.303 \times 10^{-4}$ | $7.800 \times 10^{-5}$ |
| `e_3` | `20` | `3975382950122821/250000000000000` | `13/50000` | $6.06 \times 10^{-14}$ | $1.55 \times 10^{-10}$ | $1.290 \times 10^{-4}$ | $1.310 \times 10^{-4}$ | $1.492 \times 10^{-4}$ |
| `e_4` | `20` | `3741247856639049/250000000000000` | `1/3125` | $5.87 \times 10^{-14}$ | $1.24 \times 10^{-10}$ | $1.582 \times 10^{-4}$ | $1.618 \times 10^{-4}$ | $1.728 \times 10^{-4}$ |
| `e_5` | `20` | `3594587247890117/250000000000000` | `11/50000` | $4.82 \times 10^{-14}$ | $8.13 \times 10^{-11}$ | $1.057 \times 10^{-4}$ | $1.143 \times 10^{-4}$ | $1.176 \times 10^{-4}$ |
| `e_6` | `20` | `716584150081487/50000000000000` | `1/5000` | $4.29 \times 10^{-14}$ | $6.24 \times 10^{-11}$ | $8.491 \times 10^{-5}$ | $1.150 \times 10^{-4}$ | $1.036 \times 10^{-4}$ |
| `e_7` | `20` | `895674478276147/62500000000000` | `1/5000` | $5.16 \times 10^{-14}$ | $3.96 \times 10^{-11}$ | $8.251 \times 10^{-5}$ | $1.174 \times 10^{-4}$ | $1.024 \times 10^{-4}$ |
| `e_8` | `20` | `7165308443240053/500000000000000` | `31/50000` | $4.99 \times 10^{-14}$ | $2.74 \times 10^{-11}$ | $3.087 \times 10^{-4}$ | $3.113 \times 10^{-4}$ | $3.391 \times 10^{-4}$ |

Summary of Milestone 1 refinement and Milestones 2–3 separation and entropy checks:

| Quantity | Certified value / bound | Lemma |
|---|---|---|
| M1 certified $T$ (before rounding to claim) | $\subset [16.314805633065,\, 16.314805638514]$ | Lemma 9(1) |
| M1 certified $\ell$ (before rounding to claim) | $\subset [2.863376688460,\, 2.863376700007]$ | Lemma 9(1) |
| M1 prime-period mode $k_*$ (sign) | $k_* = 2$ (sign `-1`) | Lemma 9(3) |
| M1 monotone edge windows | $[0, t_a]$ ($t_a \approx 0.267446$), $[t_b, T_0 + \tau_{\max}]$ ($t_b \approx 16.039913$) | Lemma 9(3) |
| M1 interior $\min$ / $\max$ $\lvert a_k \rvert$ gap | $\ge 0.0514665$ / $\ge 0.419577$ | Lemma 9(3) |
| $\mathrm{gap}_u$ between $H_0$ and $H_1$ | `36448461833921/1000000000000000000` | Lemma 10(1) |
| $d_{H_{01}}$ (normalized $L^2$ separation of $H_0, H_1$) | $\ge 1.9629 \times 10^{-5}$ | Lemma 10(1) |
| $d_{\mathrm{refl}} = \lVert P_L(p_0 - \mathcal{S}_1(p_0)) \rVert_2$ | $\ge 0.297790$ | Lemmas 10–11 |
| $r_{N_0}$ | $\le 4.228 \times 10^{-5}$ | Lemmas 10–11 |
| $\min(\mathrm{sep}_{N_0}, \mathrm{sep}_w)$ | $\ge 0.297322$ ($> 0$) | Lemmas 10–11 |
| $T_0^+$ | `716572112114717/50000000000000` ($\le 14.331443$) | Lemmas 10–11 |
| $T_1^+$ | `58436582547518737/500000000000000` ($\le 116.873166$) | Lemmas 10–11 |
| $e^{-c T_0^+} + e^{-c T_1^+}$ at $c = 143/10000$ | $\ge 1.00270158$ ($> 1$) | Lemma 11 |
| Root $h_*$ of $e^{-h T_0^+} + e^{-h T_1^+} = 1$ | $\in [0.0143805514,\, 0.0143805515]$ | Lemma 11 |

Combining the `M1-RPO` row with Lemmas 1–9 proves Theorem 1. Combining the `e_0`–`e_8` rows, the separation and entropy rows, and Lemmas 1–8 and 10–11 (noting $T_0^+ < T_1^+$, together with the monotonicity of $s(n, \varepsilon; \varphi_T)$ under inclusion $K \subset \mathcal{A}$, and the fact that any compact strictly invariant set $K$ is contained in the global attractor of $\varphi_t$) proves Theorem 2. $\square$

---

## 8. Relation to earlier work

- **Numerical benchmark at $L = 22$.** Cvitanović, Davidchack, and Siminos [1, Section 2 and Section 6] study (1.1) at $L = 22$ with the same relative-periodicity convention $u(x + \ell_p, T_p) = u(x, 0)$ and report equilibria, travelling waves, heteroclinic connections, pre-periodic orbits, and over $30{,}000$ numerically computed relative periodic orbits with $T_p < 200$ and $\ell_p > 0$, none rigorously proved. Panel (a) of the figure of selected relative periodic and pre-periodic orbits in [1, Section 6] lists the shortest relative periodic orbit as $T_p = 16.3$, $\ell_p = 2.86$ (written $T_p = 16.4$ in the accompanying paragraph of Section 6), with one positive Floquet exponent $0.328$. Theorem 1 proves the existence, enclosure, and minimal $O(2)$-relative period of this orbit, and Theorem 2 gives a rigorous proof of positive topological entropy (with an explicit lower bound $h_{\mathrm{top}}(\varphi_1|_K) \ge 0.0143$) at $L = 22$ in the full $O(2)$-equivariant phase space $L^2_0(0, 22)$.
- **Computer-assisted proofs in the odd subspace.** Wilczak and Zgliczyński [2, Theorem 1] prove symbolic dynamics and infinitely many periodic orbits for $u_t = -\nu u_{xxxx} - u_{xx} + (u^2)_x$ with odd, $2\pi$-periodic boundary conditions at $\nu = 0.1212$ (corresponding to $L = 2\pi/\sqrt{\nu} \approx 18.05$ after rescaling, whereas $L = 22$ corresponds to $\nu \approx 0.0816$), and [3] proves infinitely many homoclinic and heteroclinic orbits between two periodic orbits in the same odd, periodic setting. Figueras and de la Llave [4] prove existence of periodic orbits of KS restricted to the odd $2\pi$-periodic subspace. Loh and Mireles James [5] certify periodic solutions of KS on an interval $[0, \ell]$ with Neumann boundary conditions on the potential $h$ ($u = h_x$, sine-Galerkin expansion) at $\ell = \pi/\sqrt{0.1212} \approx 9.024$, $\ell = 18.2$, and $\ell = 22$; under odd periodic extension of $u$, Neumann boundary conditions on $[0, \ell]$ correspond to period $L = 2\ell$ (so $\ell = 22$ corresponds to odd-periodic $L = 44$, not $L = 22$), and [5] does not treat relative periodic orbits.
- **A posteriori rigorous integration of parabolic PDEs.** Van den Berg and Breden [6] introduce an a posteriori rigorous integrator for semilinear parabolic PDEs using piecewise-constant linearizations and illustrate it on an odd initial-value problem for KS near a periodic orbit (Section 6.3). Our proof is self-contained and combines piecewise Chebyshev witnesses for $\bar{u}$ and $2K$ tangent trajectories with the $L^2$ energy identity (via $w = w_{\mathrm{free}} + \tilde{w}$), an $X_\nu$ Duhamel tail bootstrap, affine matrix-ball propagation across macro-steps, local $O(2)$ first-mode slices with two-pass crossing-window refinement, a finite-dimensional Brouwer clamping argument for cyclic covering chains, and a direct inductive lift of the $O(2)$-reduced symbolic dynamics to $(n, \varepsilon)$-separated sets of $\varphi_T|_K$.

## References

1. P. Cvitanović, R. L. Davidchack, and E. Siminos, *On the state space geometry of the Kuramoto–Sivashinsky flow in a periodic domain*, SIAM J. Appl. Dyn. Syst. 9(1) (2010), 1–33, doi:10.1137/070705623, arXiv:0709.2944v3.
2. D. Wilczak and P. Zgliczyński, *A geometric method for infinite-dimensional chaos: Symbolic dynamics for the Kuramoto–Sivashinsky PDE on the line*, J. Differential Equations 269 (2020), 8509–8548, doi:10.1016/j.jde.2020.06.020 (preprint *Symbolic dynamics for Kuramoto–Sivashinsky PDE on the line — a computer-assisted proof*, arXiv:1710.00329v1).
3. D. Wilczak and P. Zgliczyński, *Symbolic dynamics for the Kuramoto–Sivashinsky PDE on the line II*, arXiv:2405.17087v2 (2024).
4. J.-L. Figueras and R. de la Llave, *Numerical Computations and Computer Assisted Proofs of Periodic Orbits of the Kuramoto–Sivashinsky Equation*, arXiv:1605.01085v1 (2016).
5. A. Loh and J. D. Mireles James, *Data-Driven Discovery and Rigorous Certification of Periodic Solutions in Infinite-Dimensional Dynamical Systems*, arXiv:2611.16706v2 (2026).
6. J. B. van den Berg and M. Breden, *A simple rigorous integrator for semilinear parabolic PDEs*, arXiv:2601.05146v1 (2026).
7. Physics Commons problem PC-90591, `OpenRSI-Foundation/physics-commons` issue #4200 (proposed by Yue Ma).
