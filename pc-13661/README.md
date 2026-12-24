# PC-13661: Partial Result on Supremum-Norm Lyapunov Stability of Arnold-Stable Planar Euler Equilibria

- **Problem:** PC-13661 (`PC-013661`), *Supremum-norm Lyapunov stability of Arnold-stable planar Euler equilibria*
- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-13661
- **Claim:** `partial result`
- **Official checker:** none (`verification: expert`)

## Summary of Results

We prove two self-contained theorems in `proof.md`:

1. **Theorem 1 (Linearized $L^p$ instability and nonlinear non-Hölder amplification).** For every integer $k \ge 20$, there exist a bounded, strictly convex (hence simply connected) planar domain $\Omega \subset \mathbb{R}^2$ with real-analytic boundary, $F_* \in C^{k, 1/2}_{\mathrm{loc}}(\mathbb{R})$ (affine outside $[-1, 0]$) with $0 < m \le F_*' \le M < \infty$ on $\mathbb{R}$, and a stationary stream function $\psi_* \in C^{k+2, 1/2}(\bar\Omega)$ with $\psi_*|_{\partial\Omega} = 0$ and nonconstant vorticity $\omega_* = \Delta \psi_* = F_*(\psi_*)$ (strictly Arnold-stable with $H[\phi] \ge (2M)^{-1} \|\Delta \phi\|_{L^2(\Omega)}^2$) such that:
   - **(a)** For every $\delta \in (0, \delta_0]$, there exist a zero-mean perturbation $\omega_0 - \omega_* \in C_c^{k-10}(\Omega)$ with $\|\omega_0 - \omega_*\|_{L^p(\Omega)} < \delta$ for all $p \in [1, \infty]$ and a time $T_\delta \asymp \delta^{-2/3} (\log(1/\delta))^{2/3}$ with
     $$\|\omega(T_\delta) - \omega_*\|_{L^\infty(\Omega)} \ge c_0 \delta^{2/3} (\log(1/\delta))^{1/3}, \qquad \|\omega(T_\delta) - \omega_*\|_{L^p(\Omega)} \ge c_0 \delta^{\frac{2}{3} + \frac{2}{3p}} (\log(1/\delta))^{\frac{1}{3}(1 - 2/p)} \quad (p \in [2, \infty)).$$
     This rules out every $\gamma$-Hölder $L^\infty$ Lyapunov stability modulus with $\gamma \ge 2/3$.
   - **(b)** For every $p \in [1, 2)$ and $\delta \in (0, \delta_0]$, there exist a zero-mean perturbation $\omega_0 - \omega_* \in C_c^{k-10}(\Omega)$ with $\|\omega_0 - \omega_*\|_{L^p(\Omega)} < \delta$ and $\|\omega_0 - \omega_*\|_{L^\infty(\Omega)} \le C_0 \delta^{\frac{p}{p+1}} (\log(1/\delta))^{\frac{1}{p+1}}$ and a time $T_{\delta, p} \asymp \delta^{-\frac{p}{p+1}} (\log(1/\delta))^{\frac{p}{p+1}}$ with
     $$\|\omega(T_{\delta, p}) - \omega_*\|_{L^p(\Omega)} \ge c_0 \delta^{\frac{3p}{2(p+1)}} (\log(1/\delta))^{\frac{2-p}{2(p+1)}}.$$
     Together with Theorem 2(a), $p = 2$ is the unique exponent in $[1, \infty]$ admitting Lipschitz $L^p$ Lyapunov stability for $\omega_*$.
   - **(c)** For all $t \ge t_0$ and $p \in [1, \infty]$, $\|e^{t\mathcal{L}}\|_{L^p \to L^p} \ge c_0 t^{|1/2 - 1/p|}$ and $\|e^{t\mathcal{L}}\|_{C(\bar\Omega) \to C(\bar\Omega)} \ge c_0 t^{1/2}$ (also on the zero-mean subspace $X_0$). For every $X \in \{C(\bar\Omega)\} \cup \{L^p(\Omega) : p \in [1, \infty] \setminus \{2\}\}$, a dense $G_\delta$ subset of $X$ (and of $X_0$) satisfies $\limsup_{t \to +\infty} \|e^{t\mathcal{L}} g_0\|_X = \infty$.

2. **Theorem 2 (Global $L^2$ stability and quantitative $L^p$ / $L^\infty$ upper bounds).** For every equilibrium admitted by PC-13661 (with $F \in C^1(\psi_*(\bar\Omega))$, including the non-uniform negative-definite case $H[\phi] \le -c \|\Delta \phi\|_{L^2}^2$ without assuming $F' > -\lambda_1(\Omega)$ pointwise):
   - **(a)** Global Lipschitz $L^2$ stability holds for all $\omega_0 \in L^\infty(\Omega)$ when $F' > 0$, and for all $\omega_0 \in L^\infty(\Omega)$ with $\|\omega_0 - \omega_*\|_{L^2} \le \delta_1$ (with no bound on $\|\omega_0\|_{L^\infty}$) when $F' < 0$.
   - **(b)** For $\|\omega_0 - \omega_*\|_{L^\infty} < \delta \le \delta_2$: $\|\omega(t) - \omega_*\|_{L^p} \le C_2 \delta^{2/p}$ for all $p \in [2, \infty)$ and $t \in \mathbb{R}$; $\|\omega(t) - \omega_*\|_{L^\infty} \le \delta (1 + C_2 t (1 + \log(1+t))^{1/2})$ for all $t \ge 0$; and for every $\eta > 0$ and $\delta \le \min(\delta_2, \eta/2)$, $\|\omega(t) - \omega_*\|_{L^\infty} < \eta$ for all $0 \le t \le \eta / (3 K \delta (1 + \log(\eta/\delta))^{1/2})$.
   - **(c)** $\|e^{t\mathcal{L}}\|_{L^2 \to L^2} \le C_2$ and $\|e^{t\mathcal{L}}\|_{L^\infty \to L^\infty} \le 1 + C_2 |t| (1 + \log(1 + |t|))^{1/2}$ for all $t \in \mathbb{R}$.

## What Remains Open

The full qualitative question of PC-13661 remains open: we do not prove or disprove whether every (or some) nonconstant Arnold-stable equilibrium is qualitatively Lyapunov stable in $L^\infty(\Omega)$ (e.g., with a modulus weaker than $\delta^{2/3}$, or conversely unstable at size $O(1)$ as $\delta \to 0^+$). The gaps between $\delta^{2/3 + 2/(3p)} (\log(1/\delta))^{(1 - 2/p)/3}$ and $\delta^{2/p}$ for $p \in (2, \infty)$, between $t^{1/2}$ and $t(1 + \log(1+t))^{1/2}$ for $\|e^{t\mathcal{L}}\|_{L^\infty \to L^\infty}$, and extensions of Theorem 1 to the unit disk or $C^\infty$ equilibria also remain open.

## Method

- **Locally isochronal equilibrium (Section 3):** On the threefold-perturbed disk $\Omega_\varepsilon = \{x \in B_{3/2}(0) : \frac{1}{2}|x|^2 + \varepsilon(x_1^3 - 3 x_1 x_2^2) < 1/2\}$, a Banach contraction on a Hölder ball of vorticity laws $F(s) = 2 + \varepsilon^2(48 s + c_0 \chi_0(s) + \chi(s) h(s))$ (avoiding the origin and Nash–Moser iteration) produces an invariant annular band $\mathcal{A}$ whose streamlines all have exact period $2\pi$, while $24 \varepsilon^2 \le F_*' \le 72 \varepsilon^2$ on $\mathbb{R}$.
- **Rossby-wave WKB focusing (Section 4):** In the $2\pi$-periodic Lagrangian frame of $\mathcal{A}$, high-frequency perturbations satisfy a nondegenerate 2D dispersive Rossby-wave equation with principal symbol $H_0(t, y, p) = (v(y) \cdot p)/(p \cdot A(t, y) p)$. An exact time-dependent Hamilton–Jacobi phase and an order-$2$ WKB hierarchy, paired with elementary 2D stationary phase and a $T^* T$ $L^2$ estimate, give an approximate solution with $O(\mu \ell^4)$ linear residual on $[-\sigma_0 \ell^{-2}, \sigma_0 \ell^{-2}]$.
- **Forward Arnold-$L^2$ Grönwall (Section 5):** Taking $\mu = \kappa \ell^2 \log(1/\ell)$ and controlling the nonlinear remainder $R$ purely in the Arnold $L^2$ norm (using an $L^4$–$L^4$ estimate on $u_R \cdot \nabla \tilde\omega_{\mathrm{app}}$ and the Brezis–Gallouët bound on $u_R$) gives $\|R\|_{L^2} \le C_R \ell^{7/2} (\log(1/\ell))^3 \ll \mu \ell$. Hölder's inequality on the focal disk $B_{\ell/2}(y_0)$ (for $p \in [2, \infty]$) and on the dispersed packet (for $p \in [1, 2)$) yields Theorem 1.
- **General upper bounds (Section 2):** A truncation split at $|\tilde\omega| = \eta_0$ using $H^1_0 \hookrightarrow L^4$ and Chebyshev's inequality closes the non-uniform $F' < 0$ energy–Casimir estimate for $F \in C^1$; a self-contained Brezis–Gallouët estimate and a Lagrangian-frame Arnold identity (requiring no $F''$) give the $L^\infty$ and linearized bounds.

## Files

- `proof.md` — complete, self-contained proof of Theorems 1 and 2, scope statement, and references.
- `verify.py` — standalone offline exact symbolic and rational verification script (Python standard library `fractions`, `sys`, plus `sympy`) checking the algebraic identities, rational bounds, full order-$2$ WKB cancellation (symbolic and exact $\mathbb{Q}[i]$ bivariate Taylor jets), integrals, exponents, regularity ladder, and negative checks.
- `check_output.txt` — exact stdout of `verify.py` (verified byte-identical across four clean-directory replays).
- `log.md` — UTC-timestamped work log covering prior-art checks, attempted approaches, and verification runs.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Sources Used

- V. I. Yudovich (2003), *Moscow Math. J.* 3(2), 711–737, DOI 10.17323/1609-4514-2003-3-2-711-737 — https://www.math.purdue.edu/~eremenko/Pdf/yudovich2.pdf
- T. D. Drivas and T. M. Elgindi (2023), *EMS Surv. Math. Sci.* 10(1), 1–100, DOI 10.4171/emss/66, arXiv:2203.17221v2 (arXiv v2 TeX inspected; load-bearing for Theorems 2.11–2.12): https://arxiv.org/abs/2203.17221
- T. M. Elgindi (2025), arXiv:2511.16254v2 (unrefereed preprint; context only): https://arxiv.org/abs/2511.16254
- T. M. Elgindi and Y. Huang (2026), arXiv:2604.12962v2 (unrefereed preprint; context only): https://arxiv.org/abs/2604.12962
- G. Wang (2022), *Trans. Amer. Math. Soc.* 375(7), 5071–5095, DOI 10.1090/tran/8652, arXiv:2107.00217v2 (abstract and Crossref metadata only; context only): https://arxiv.org/abs/2107.00217
- F. Pusateri and K. Widmayer (2018), *Anal. PDE* 11(7), 1587–1624, DOI 10.2140/apde.2018.11.1587, arXiv:1610.03479v1 (abstract and Crossref metadata only; context only): https://arxiv.org/abs/1610.03479

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0); no network access or external data files are needed. From a directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Note that `verify.py` checks the algebraic identities, exact rational constants, and scaling exponents used in `proof.md`; it is not a formal proof assistant, and the analytic PDE proof itself resides in `proof.md`.
