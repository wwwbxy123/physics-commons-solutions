# PC-1647: Quantitative Eulerian Compactness of Vorticity in the Two-Dimensional Inviscid Limit

- **Problem:** PC-1647 (`PC-001647`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-1647
- **Claim:** `partial result`
- **Official checker:** `no checking program for this problem`

## Summary of Results

We study the unforced two-dimensional incompressible Navier–Stokes vorticity equation $\partial_t \omega^\nu + u^\nu \cdot \nabla \omega^\nu = \nu \Delta \omega^\nu$, $u^\nu = K_\Omega * \omega^\nu$, on $\Omega \in \{\mathbb{T}^2, \mathbb{R}^2\}$ ($\mathbb{T}^2 = \mathbb{R}^2/\mathbb{Z}^2$, zero-mean vorticity on $\mathbb{T}^2$), with initial vorticity $\omega_0^\nu \in L^1(\Omega) \cap L^p(\Omega)$ for $1 \le p < \infty$, together with the inviscid 2D Euler system ($\nu = 0$). Using the Bresch–Jabin kernel $K_h(z) = (|z| + h)^{-2}\mathbf{1}_{|z| < 1/2}$ ($0 < h < 1/2$), $\mathcal{I}_{q,h}(f) = \int_{B_{1/2}} K_h(z) \int_\Omega |f(x) - f(x - z)|^q\,dx\,dz$, and $[f]_{q,\theta}^q = \sup_{0 < h < 1/2} |\log h|^{-\theta}\mathcal{I}_{q,h}(f)$, every upper bound is proved by strictly Eulerian methods (no Lagrangian flow, stochastic flow, or Feynman–Kac representation, and no unrefereed preprint as a premise):

1. **Theorem 1 (subcritical propagation, $1 \le q < p < \infty$, all $\nu > 0$):** Uniform propagation of $[\cdot]_{q,\theta}$ for all $\theta \in [0, 1)$ when $p > q + 1$ or when $q = 2k$ ($k \in \{1, 2, \dots\}$) and $p \ge 2k + 1$ (including $q = 2, p \ge 3$ with the dissipative integral $2\nu \int_0^t \mathcal{I}_{2,h}(\nabla \omega^\nu)\,ds$ retained); for all $\theta \in (0, 1)$ when $p = q + 1$ and $q$ is not even (with a $\log|\log h|$ factor); and for all $\theta \in [q + 1 - p, 1)$ when $q < p < q + 1$. In particular, $[\cdot]_{2, 1/2}$ is propagated for all $p \ge 5/2$ and $[\cdot]_{1, 1/2}$ for all $p \ge 3/2$.
2. **Theorem 2 (critical compactness bounds, $q = p \in [1, \infty)$, all $\nu > 0$):** Master truncation-tail inequalities and, for $W^p_{\log,\theta}$ data ($\theta \in [0, 1)$), $|\log h|^{-1}\mathcal{I}_{p,h}(\omega^\nu(t)) = O((\log(e + |\log h|))^{-(1-\theta)})$ uniformly in all $\nu > 0$ (assuming $\operatorname{supp}\omega_0^\nu \subset B_{R_0}$ on $\mathbb{R}^2$ at $p = 1$, where $\nu \ge 1$ is handled via 2D Nash decay). Includes explicit perturbation bounds when only a reference datum $\omega_0$ lies in $W^p_{\log,\theta}$ ($O(\|\omega_0^\nu - \omega_0\|_{L^p}^p)$ for $p > 1$, and $O((\log(e + M_0/\|\omega_0^\nu - \omega_0\|_{L^1}))^{-(1-\theta)})$ for $p = 1$).
3. **Theorem 3 (inviscid 2D Euler, $\nu = 0$, $1 \le p < \infty$):** Every weak solution ($p \ge 2$) and every renormalized solution ($1 \le p < 2$) in $L^\infty((0, T); L^1 \cap L^p(\Omega))$ (with $\operatorname{supp}\omega_0 \subset B_{R_0}$ on $\mathbb{R}^2$ at $p = 1$) admits a unique $C([0, T]; L^1 \cap L^p)$ representative obeying Theorems 1 and 2 (and, when $\operatorname{supp}\omega_0 \subset B_{R_0}$ on $\mathbb{R}^2$, Theorem 4(a)–(c)) with $\nu = 0$.
4. **Theorem 4 (compactness moduli, upgrade, and precompactness, $\nu \in (0, 1]$, $\operatorname{supp}\omega_0^\nu \subset B_{R_0}$ on $\mathbb{R}^2$):** Explicit spatial translation, $\mathbb{R}^2$ tightness, and time moduli in $L^q$; quantitative strong $L^q$ bounds on $\|\omega^\nu(t) - \omega(t)\|_{L^q}$ in terms of $\|u^\nu(t) - u(t)\|_{L^1(\mathbb{T}^2)}$ (or $\|u^\nu(t) - u(t)\|_{L^1(B_{2L+1})}$ plus a tightness tail, or global $\|u^\nu(t) - u(t)\|_{L^r(\mathbb{R}^2)}$ for $1 \le r \le q$) plus the initial-perturbation error; and flow-free relative compactness in $C([0, T]; L^1 \cap L^p)$ with every limit proved to be a renormalized Euler solution (without requiring $H^{-1}_{\mathrm{loc}}$ or logarithmic regularity).
5. **Corollary 5 (standalone enstrophy dissipation rate, $2 \le p < \infty$, $0 < \nu < 1/4$):** For $\omega_0^\nu \in L^1(\Omega) \cap L^p(\Omega) \cap W^2_{\log,\theta}(\Omega)$, $\nu \int_0^T \|\nabla \omega^\nu\|_{L^2}^2\,ds$ is bounded by $O(|\log \nu|^{-(1-\theta)})$ for $p \ge 3$ ($\theta \in [0, 1)$) and $2 < p < 3$ ($\theta \in [3 - p, 1)$), and by $O((\log(e + |\log \nu|))^{-(1-\theta)})$ for $p = 2$ ($\theta \in [0, 1)$) (or with an additive $O(\|\omega_0^\nu - \omega_0\|_{L^2}^2)$ term when only a reference datum $\omega_0 \in W^2_{\log,\theta}(\Omega)$ is bounded).
6. **Proposition 6 (scaling barrier and decoupled sharpness):** A conditional 2D Euler scaling reduction on $\mathbb{R}^2$ (part (a): a sharper uniform bound on rescalings forces $\mathcal{I}_{q, e^{-cS}}(\omega(S)) = o(S)$ as $S \to \infty$), and exact saturation of $\theta = q + 1 - p$ ($q < p < q + 1$) and $(\log(e + |\log h|))^{-(1-\theta)}$ ($q = p \in [1, \infty)$) for the decoupled linear transport and advection–diffusion equations with Biot–Savart drifts $v_n = K_\Omega * \zeta_n$ ($\zeta_n \neq f_n$) on $\mathbb{R}^2$ and $\mathbb{T}^2$ (part (b)).

## What Remains Open (Why `partial result`)

- Exact propagation of $\theta = 1/2$ for $2 < p < 5/2$ ($q = 2$) and $1 < p < 3/2$ ($q = 1$), single-logarithmic propagation at $q = p$ (including $(2, 2)$ and $(1, 1)$), and $\theta = 0$ at $p = q + 1$ for non-even $q$.
- A standalone $\nu$-rate for $\|\omega^\nu - \omega\|_{L^p}$ when $p < \infty$ (and, for bounded vorticity, $\alpha > 1$ in the Eulerian $|\log \nu|^{-\alpha/2}$ remark).
- Arbitrary non-renormalized distributional 2D Euler solutions for $4/3 \le p < 2$, and whether nonlinear 2D Euler itself saturates the decoupled exponents of Proposition 6(b).
- Explicit numerical values for the constants inherited from Seeger–Smart–Street (2019, Theorem 1.1) and Calderón–Zygmund $L^p$ boundedness ($p \notin \{1, 2\}$).

## Method

Working in $(x, z) = (x, x - y)$ coordinates and integrating by parts in $x$ at fixed $z$ makes the viscous dissipation term nonpositive for every convex $C^2$ increment profile with no derivative hitting $K_h$. The advective commutator is decomposed via a layer-cake representation of $\nabla K_h^\circ$ into smoothly truncated Christ–Journé trilinear forms bounded by Seeger–Smart–Street (2019, Theorem 1.1), combined with binomial expansion (even $q$), a double layer-cake identity (general $q > 1$), linear parabolic truncation splitting $\omega^\nu = g_M + r_M$, and an elementary logarithmic Orlicz tail bound. At $p = 1$, a self-contained four-region Biot–Savart $2$-atom estimate, nested Calderón–Zygmund stopping-time decomposition, and Newton's shell identity with dyadic telescoping handle $L^1$ vorticity directly from the $(2, 2, \infty)$ case and the exact $L^2$ Biot–Savart identity. The same commutator applied to $\overline{K}_h^\circ$ gives a short flow-free uniqueness lemma for the inviscid transfer.

## Primary Sources

Key sources (full 35-entry bibliography, separated by opened refereed PDFs, opened unrefereed preprints, unopened classics, and abstract-only screened papers, is in `proof.md` Section 8.2):
- Ciampa, Crippa, Spirito (2021), *Arch. Ration. Mech. Anal.* 240(1), 295–326, DOI `10.1007/s00205-021-01612-z`, https://arxiv.org/abs/2008.12133
- Ciampa, Crippa, Spirito (2024), *Math. Eng.* 6(4), 494–509, DOI `10.3934/mine.2024020`, https://arxiv.org/abs/2402.07622
- Seeger, Smart, Street (2019), *Mem. Amer. Math. Soc.* 257(1231), DOI `10.1090/memo/1231`, https://arxiv.org/abs/1510.06990
- Alberti, Crippa, Mazzucato (2019), *J. Amer. Math. Soc.* 32(2), 445–490, DOI `10.1090/jams/913`, https://arxiv.org/abs/1605.02090 (used only in Proposition 6(b))

## Files and Offline Reproduction

- `proof.md` — complete proof, scope calibration, per-theorem prior-art table, and bibliography.
- `verify.py` — standalone offline verifier (`fractions.Fraction`, `sympy`, and `python-flint` `arb`/`fmpq` at 256-bit precision; no float literals, no `float()`, no `assert`).
- `check_output.txt` — exact stdout captured from `verify.py` (byte-identical across four isolated single-threaded replays, 0 bytes stderr).
- `log.md` — UTC-timestamped work log.
- `issue_draft.md` — draft submission issue (with placeholders and unchecked consent boxes).
- `README.md` — this file.

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). From the directory containing `verify.py` (with `python3` pointing to an environment providing those packages), run:

```bash
env -i PATH="$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Compare stdout directly against `check_output.txt`.
