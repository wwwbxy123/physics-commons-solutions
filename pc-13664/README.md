# PC-13664: Sharp Continuity Requirement for Classical Local 3D Euler Evolution

- **Problem:** PC-13664 (`PC-013664`), *Sharp continuity requirement for classical local 3D Euler evolution* — https://openrsi.foundation/openrsi-physics/#commons/p/PC-13664
- **Claim:** `full solution` (whole problem; `verification: expert`, no milestones, no official checking program)

## Result Summary

For the unforced 3D incompressible Euler equations on $\mathbb{R}^3$ and any nondecreasing modulus $m : [0, \infty) \to [0, \infty)$ with $\lim_{r \to 0^+} m(r) = 0$, let $\mu(r) = m_*(r) := r \inf_{0 < s \le r} m(s)/s$ ($\mu(0) = 0$) be its canonical quasi-concave minorant. Then $X_{\nabla, m} = X_{\nabla, \mu}$ and $X_{\omega, m} = X_{\omega, \mu}$ with equivalent norms ($\mu = m$ when $m(r)/r$ is nonincreasing, $\frac{1}{2}m \le \mu \le m$ when $m$ is subadditive; an explicit staircase example in Remark 1.8(b) shows $m_*$ is needed without subadditivity). Both spaces are trivial ($\{0\}$) if and only if $\liminf_{r \to 0^+} m(r)/r = 0$ (Proposition 1.2).

For every nontrivial $m$, the sharp thresholds coincide for the velocity-gradient and vorticity spaces (Theorems 1.3–1.5, Corollaries 1.6–1.7):

1. **Classical $C^1_b$ theory and degraded-modulus persistence (Dini threshold):** Holds if and only if $I(\mu) := \int_0^1 \mu(r)/r\,dr < \infty$.
   - *Dini case (Theorem 1.3):* Local existence, uniqueness among all finite-energy $L^1_t$-Lipschitz solutions, continuation criterion $\int_0^{T_*} \|\nabla u\|_{L^\infty}\,dt = \infty$, uniform continuity on bounded sets into $C([0, T(R, \mu)]; L^2_\sigma \cap B^1_{\infty, 1}) \hookrightarrow C([0, T(R, \mu)]; L^2_\sigma \cap C^1_b)$, and persistence in $L^\infty_{\mathrm{loc}}([0, T_*); X_{\nabla, \widetilde{\mu}})$ with the single Zygmund transform $\widetilde{\mu}(r) := \int_0^1 \frac{\mu(s)}{s}\min(1, r/s)\,ds$ (no iterated logarithmic loss in time). Refined bounds $\mu + t\widetilde{\mu}$ (for $\nabla u$ from $X_{\nabla, m}$ and $\omega$ from $X_{\omega, m}$) and $\mu + t^2\widetilde{\mu}$ (for $\omega$ from $X_{\nabla, m}$) are all sharp at every small $t > 0$ (Theorem 1.5(1)).
   - *Non-Dini case (Theorem 1.4):* Arbitrarily small data in $C_{c,\sigma}^\infty(B_1)$ suffer arbitrarily large $\|\nabla u(t)\|_{L^\infty}$ inflation and a uniform $\int_0^{\min(\delta_0, T_*)} \|\nabla u\|_{L^\infty}\,dt > c_0$ jump in arbitrarily short time; moreover, arbitrarily small data in $x_{\nabla, m} \cap C_{c,\sigma}^1(B_1)$ admit no finite-energy distributional solution with $\nabla u \in L^1([0, \tau]; L^\infty(\mathbb{R}^3))$ for any $\tau > 0$.
2. **Persistence of Dini continuity (Corollary 1.6):** Holds if and only if $\int_0^1 \frac{\mu(s)}{s}(1 + \ln(1/s))\,ds < \infty$.
3. **Same-space persistence (Bari–Stechkin threshold):** Holds in $X_{\nabla, m}$, $X_{\omega, m}$, $x_{\nabla, m}$, or $x_{\omega, m}$ if and only if $\mu$ is Dini and $\sup_{0 < r \le 1} \widetilde{\mu}(r)/\mu(r) < \infty$ (in which case $X_{\nabla, m} = X_{\omega, m}$ and $x_{\nabla, m} = x_{\omega, m}$). Outside this class, Dini moduli exhibit both smooth norm inflation and instantaneous loss of $X_{\omega, m}$ and $X_{\nabla, m}$ from $x_{\nabla, m} \cap C_{c,\sigma}^1(B_2)$ (Theorem 1.5(2)).
4. **Strong continuous dependence (little vs. full spaces):** For Dini $m$ and a nondecreasing target modulus $\nu$ with $\nu(0^+) = 0$, the solution map on $x_{\nabla, m}$ or $x_{\omega, m}$ (the closure of $C_{c,\sigma}^\infty$) is continuous into $C([0, T]; x_{\nabla, \nu})$ (or $C([0, T]; x_{\omega, \nu})$) if and only if $\limsup_{r \to 0^+} \widetilde{\mu}(r)/\nu(r) < \infty$ (giving strong same-space Hadamard well-posedness on $x_{\cdot, m}$ iff $\mu$ is Bari–Stechkin). On the full spaces $X_{\nabla, m}$ or $X_{\omega, m}$, continuity into $C([0, T]; X_{\nabla, \nu})$ (or $L^\infty([0, T]; X_{\omega, \nu})$) holds if and only if $\lim_{r \to 0^+} \widetilde{\mu}(r)/\nu(r) = 0$ (e.g., $\widehat{\mu}(r) = \widetilde{\mu}(r)(1 + \ln(I(\mu)/\widetilde{\mu}(r)))$ for $r > 0$, $\widehat{\mu}(0) = 0$; never for $\nu = m$ or $\nu = \widetilde{\mu}$; Theorem 1.5(3)).

## Method and Scope Notes

Every theorem, proposition, lemma, and corollary in `proof.md` is proved from scratch using standard real analysis, Fourier analysis, and Picard–Lindelöf (no external PDE theorem is invoked in any proof; [2, Theorem 1.1] is noted only in Remark 1.8(c) for the variant replacing $\|u\|_{L^2}$ with $\|u\|_{L^\infty}$).

- **Positive side (Sections 2–3):** Dyadic envelope propagation in $B^{1, d}_\sigma$ ($0 < d_{j+1} \le d_j \le 4 d_{j+1}$) via velocity-form Bony paraproduct/commutator bounds and divergence-form pressure remainders, plus a vanishing-tail envelope $e_j = \eta_j d_j^\mu$ for little-space continuity and $L^2$ stability.
- **Non-Dini negative side (Section 4):** Axisymmetric-without-swirl, $z$-odd nested-shell strain cascade at scale ratio $L = 8$, using weak conservation of $\omega^\theta/r$ for arbitrary finite-energy $L^1_t$-Lipschitz solutions and an inductive positive-sign axial-strain lower bound.
- **Dini sharpness and discontinuity (Section 5):** Second-order Lagrangian Taylor expansion in $B^{1, d}_\sigma$ (with a $[u \cdot \nabla, \mathcal{R}_{ab}]$ commutator bound), paired with homogeneous harmonic-polynomial perturbations ($Q_4 + Q_5$ for the pressure Hessian, $Q_3 + \widetilde{Q}_4$ for vortex stretching) against a localized shear background, and an $L^2 \cap B^0_{\infty, 1}$ difference estimate for localized translation perturbations.
- **Scope:** The Banach norms (1.2) include $\|u\|_{L^2}$; all negative results also keep $\|u_0\|_{L^1}$, $\|u_0\|_{L^2}$, and $\|u_0\|_{L^\infty}$ small (Remark 1.8(c)). Theorem 1.4(2) excludes all finite-energy solutions with $\nabla u \in L^1([0, \tau]; L^\infty(\mathbb{R}^3))$; it does not address hypothetical $C^1$ solutions whose gradient is spatially unbounded or fails to lie in $L^1([0, \tau]; L^\infty(\mathbb{R}^3))$ (Remark 1.8(e)).

## Files

- `proof.md` — Complete self-contained proof (Sections 1–5) and references with source-inspection note (Section 6).
- `verify.py` — Standalone offline symbolic and exact-rational verification script (stdlib `__future__`, `fractions`, `sys`, and `sympy`; 1,484 exact checks across 5 groups).
- `check_output.txt` — Exact stdout captured from running `verify.py` in a clean directory.
- `log.md` — Chronological UTC work log (prior-art searches, proof development, abandoned approaches, and verification runs).
- `issue_draft.md` — Draft Physics Commons solution issue with placeholders for submission metadata.
- `README.md` — This file.

## Reproduction

PC-13664 has no official checking program. `verify.py` is our own standalone script verifying the exact algebraic, differential, integral, Fourier-support, and rational-constant identities used in `proof.md`; it does not replace reading the functional-analytic PDE arguments.

Requirements: Python 3.10+ and `sympy` (tested offline with Python 3.13.18 and SymPy 1.14.0, single thread, ~25 s, < 100 MB RSS). Run from this directory (or a clean copy containing only `verify.py`):

```sh
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands should exit with status 0, produce empty stderr, and match `check_output.txt` byte-for-byte, ending with `ALL CHECKS PASSED (1484 exact checks).`.

## Primary Sources

Full bibliographic details and inspection status for all 13 references appear in `proof.md` Section 6 ([1]–[9] arXiv TeX opened; [10] arXiv abstract only; [11]–[13] Crossref metadata only, context only; no typeset publisher PDFs opened):

- [1] T. M. Elgindi (2025/2026), arXiv:2511.16254v2 — https://arxiv.org/abs/2511.16254v2 | https://doi.org/10.1137/25M1807137
- [2] Z. Guo, J. Li, and Z. Yin (2019), arXiv:1612.01068v2 — https://arxiv.org/abs/1612.01068v2 | https://doi.org/10.1016/j.jfa.2018.07.004
- [3] T. M. Elgindi and N. Masmoudi (2020), arXiv:1405.2478v4 — https://arxiv.org/abs/1405.2478v4 | https://doi.org/10.1007/s00205-019-01457-7
- [4] J. Bourgain and D. Li (2015), arXiv:1405.2847v2 — https://arxiv.org/abs/1405.2847v2 | https://doi.org/10.1007/s00039-015-0311-1
- [5] G. Misiołek and T. Yoneda (2018), arXiv:1601.01024v2 — https://arxiv.org/abs/1601.01024v2 | https://doi.org/10.1090/tran/7101
- [6] K. R. Shikh Khalil (2025), arXiv:2408.13956v1 — https://arxiv.org/abs/2408.13956v1 | https://doi.org/10.1016/j.jfa.2025.111066
- [7] W. Jeon (2024), arXiv:2312.00546v3 — https://arxiv.org/abs/2312.00546v3
- [8] N. Harrison and Z. Radke (2026), arXiv:2510.02626v1 — https://arxiv.org/abs/2510.02626v1 | https://doi.org/10.1016/j.jde.2026.114533
- [9] D. Chae and J. Wolf (2021), arXiv:1904.08676v2 — https://arxiv.org/abs/1904.08676v2 | https://doi.org/10.1016/j.anihpc.2020.06.006
- [10] J. Li and Y. Yu (2025), arXiv:2509.12619v2 — https://arxiv.org/abs/2509.12619v2
- [11] H. Koch (2002) — https://doi.org/10.1007/s002080200312
- [12] M. Vishik (1998) — https://doi.org/10.1007/s002050050128
- [13] H. C. Pak and Y. J. Park (2004) — https://doi.org/10.1081/pde-200033764
