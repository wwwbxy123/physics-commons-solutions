# PC-10079: Finite-Enstrophy Uniqueness for the Damped Two-Dimensional Euler Equation

- **Problem:** PC-10079 (`PC-010079`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-10079
- **Claim:** Full solution (negative answer to the uniqueness question; no sub-milestones).
- **Official checker:** None (`verification: expert`).

## Result Summary

The answer is **no**. On every flat periodic two-torus $\mathbb{T}^2 = \mathbb{R}^2 / \Gamma$ (including $(\mathbb{R}/2\pi\mathbb{Z})^2$ and every rectangular torus $(\mathbb{R}/L_1\mathbb{Z}) \times (\mathbb{R}/L_2\mathbb{Z})$), for every drag coefficient $r > 0$, and with time-independent divergence-free force $g \equiv 0 \in H^1(\mathbb{T}^2; \mathbb{R}^2)$, there exist a zero-mean divergence-free initial velocity $u_0 \in H^1(\mathbb{T}^2; \mathbb{R}^2) \cap C(\mathbb{T}^2; \mathbb{R}^2)$ (with $\operatorname{curl} u_0 \in \bigcap_{1 \le p < \infty} L^p(\mathbb{T}^2)$), two global-in-time zero-mean divergence-free velocities
$$u^{(1)}, u^{(2)} \in C_b([0,\infty); H^1(\mathbb{T}^2; \mathbb{R}^2)) \cap C_b([0,\infty); C(\mathbb{T}^2; \mathbb{R}^2)) \cap C^1([0,\infty); L^2(\mathbb{T}^2; \mathbb{R}^2)),$$
and two zero-mean pressures $p^{(1)}, p^{(2)} \in C_b([0,\infty); H^1(\mathbb{T}^2))$ such that:

- $u^{(1)}(0) = u^{(2)}(0) = u_0$;
- both solve $\partial_t u + (u \cdot \nabla) u + \nabla p + r u = 0$ in $C([0,\infty); L^2(\mathbb{T}^2; \mathbb{R}^2))$ (hence in distributions on $(0, T) \times \mathbb{T}^2$ and with initial trace on $[0, T) \times \mathbb{T}^2$ for every $T > 0$);
- both satisfy the exact damped energy and enstrophy identities $\|u^{(j)}(t)\|_{L^2} = e^{-rt}\|u_0\|_{L^2}$ and $\|\nabla u^{(j)}(t)\|_{L^2} = \|\operatorname{curl} u^{(j)}(t)\|_{L^2} = e^{-rt}\|\nabla u_0\|_{L^2}$ for all $t \ge 0$;
- $u^{(1)}(t) = e^{-rt} u_0$, while $\|u^{(2)}(t_{*,n}) - u^{(1)}(t_{*,n})\|_{L^2} > 0$ along a strictly decreasing sequence $t_{*,n} \downarrow 0$, so $u^{(1)}$ and $u^{(2)}$ fail to coincide on $[0, T]$ for every $T > 0$.

A Galilean shift (Remark 1.2 of `proof.md`) gives the same nonuniqueness for any constant force $g \equiv c \in \mathbb{R}^2$ (with nonzero spatial mean for $t > 0$ when $c \neq 0$). Nonuniqueness for arbitrary prescribed nonconstant $g \in H^1$ and vanishing-viscosity selection are not addressed.

## Method and Attribution

1. **Exact damping reduction (Lemma 1.4):** Setting $\mu = r T_{\mathrm{eu}}$, $\tau(t) = T_{\mathrm{eu}}(1 - e^{-rt})$, $u(t) = \mu e^{-rt} v(\tau(t))$, and $p(t) = \mu^2 e^{-2rt} q(\tau(t))$ maps an unforced 2D Euler solution on $[0, T_{\mathrm{eu}}] \times \mathbb{T}^2$ to a global damped 2D Euler solution on $[0, \infty) \times \mathbb{T}^2$ with $g = 0$, preserving incompressibility, zero mean, strong $H^1$ continuity, and exact energy/enstrophy balances.
2. **Unforced torus counterexample (Theorem 1.3, Sections 2–5):** Adapts the planar neutral-shield vortex-array cascade of Hou, Qin, Song, and Zhang (`arXiv:2610.40552v1`, Theorem 1.3(ii), Sections 3, 4, and 6) to an arbitrary flat two-torus $\mathbb{T}^2 = \mathbb{R}^2 / \Gamma$. The periodic Biot–Savart kernel is split as $K_\Gamma = K + H$ on $B(0, L_\Gamma)$ with $H(z) = H_0(z) - z^\perp / (2|\mathbb{T}^2|)$, where $H_0$ is smooth, odd, harmonic, divergence-free, and curl-free. Placing the even, alternating-reflection paired array of two-layer neutral shields at $R_n = L_0 e^{-S_n}$ ($L_0 = L_\Gamma / 10$, $S_n = \Lambda \alpha^{-n/2}$, $h_n = S_n^{-4}$, $A_n = \alpha^{-n}$), every radial neutral shield has identically zero periodic-image velocity, and the periodic-image field $u_H[\omega^N]$ (including each cell's own periodic images) is a divergence-free, curl-free exterior perturbation whose weighted strain is suppressed by $R_m^4 S_m^8 = L_0^4 S_m^8 e^{-4 S_m} \to 0$ uniformly in $m$ and $N$.
3. **Self-containedness:** No theorem from `arXiv:2610.40552v1`, `PALOMAR-2026-10-28-000008`, or any other unrefereed preprint or formalization is used as a black box. Every step is proved directly in `proof.md`, including the Lagrangian bounded-vorticity existence/uniqueness (Proposition 2.3), the analytic contour estimates and exact $k=2$ growing manifold (Section 3), the finite-array backward induction via an input-integral bootstrap (Section 4), and the Friedrichs commutator renormalization giving $\|\omega(\tau)\|_{L^2} = \|\omega_0\|_{L^2}$ and strong $C([0, T_{\mathrm{eu}}]; H^1)$ continuity (Lemma 5.3).
4. **Prior unrefereed torus formalization (disclosure):** During a final full-registry Palomar search after `proof.md` was written, we located a prior unrefereed Lean 4 entry by T. Tao and H. Zhang, `PALOMAR-2026-10-28-000008` (v1, registered 2026-10-28, theorem `PalomarEuler.main_result`, citing an unpublished author manuscript; not found on arXiv, Zenodo, or OpenAlex, and not listed in the PC-10079 catalog or submitted to Physics Commons). For each prescribed $T > 0$ and finite $p \ge 1$, it asserts two unforced pressure-free weak solutions in $C([0, T]; L^2)$ on the square torus $\mathbb{R}^2 / (2\pi\mathbb{Z})^2$ with a common mean-zero divergence-free $u_0 \in L^2 \cap W^{1,p}$, vorticities in $L^\infty([0, T]; L^p)$, and positive space-time $L^2$ distance. We do not claim priority over Tao and Zhang for unforced finite-$L^p$ vorticity nonuniqueness on the square torus. Only the public Palomar metadata and rendered `Challenge.lean` statement were inspected by the proof author; the repository and `Solution.lean` were not opened, the Lean 4 proof was not independently re-run, and it is not used in `proof.md` (see `proof.md` Section 1.2 for the exact scope comparison, including that taking $p = 4$ there as an external input together with renormalization, pressure recovery, and Lemma 1.4 would also give a damped $C_b([0,\infty); H^1)$ counterexample on $\mathbb{R}^2 / (2\pi\mathbb{Z})^2$).

## Files

- `proof.md` — complete, self-contained proof of Theorems 1.1 and 1.3, with references.
- `verify.py` — standalone, offline, Python-stdlib-only exact verifier (using `fractions.Fraction`, exact arithmetic in $\mathbb{Q}(\sqrt{3}, i)$, and certified rational Taylor-series enclosures for $\pi$ and $\exp$; zero floating-point arithmetic) checking all algebraic identities, signs, linearized matrices, spectral projection bounds, the exact degree-2 contour operator and growing-manifold step, and all explicit numerical constants in `proof.md`. Note that the proof itself is purely analytical; `verify.py` checks its exact algebra and constants rather than formally verifying the PDE in a proof assistant.
- `check_output.txt` — exact stdout of `verify.py` (byte-identical under `python3 -I -B` and `python3 -I -B -O`).
- `log.md` — timestamped work log (UTC).
- `issue_draft.md` — draft Physics Commons submission issue body (with submitter metadata fields left to be filled in and consent boxes unchecked).

## Reproduction

Requires only Python 3.10+ (standard library only; no network access; runs in under 2 seconds on one core):

```bash
python3 -I -B verify.py
python3 -I -B -O verify.py
```

Both commands should produce output identical to `check_output.txt` and exit with status 0.

## Key Sources

- V. V. Chepyzhov (2024), *Izvestiya VUZ. Applied Nonlinear Dynamics* 32(6), 858–877, DOI `10.18500/0869-6632-003142`, https://andjournal.sgu.ru/system/files_force/text-pdf/en/2025/04/and_2024_6_chepyzhov_en.pdf?download=1
- T. Y. Hou, X. Qin, P. Song, and W. Zhang (2026), https://arxiv.org/abs/2610.40552 (v1)
- E. Bruè, M. Colombo, and A. Kumar (2026), *Duke Math. J.* 175(9), 1593–1647, https://arxiv.org/abs/2408.07934 (v1)
- T. Tao and H. Zhang (2026), `PALOMAR-2026-10-28-000008` (v1, registered 2026-10-28; prior unrefereed Lean 4 entry on the unforced square torus, not used in the proof), https://palomar-registry.org/entry?id=PALOMAR-2026-10-28-000008&version=1
- Full reference list (13 items) in `proof.md`.
