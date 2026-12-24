# PC-4055: Convergence of Multipoint Form-Factor Series in the Massive Sinh-Gordon Model

- **Problem:** PC-4055 (`PC-004055`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-4055
- **Claim:** `partial result`
- **Parameters:** physical mass $m > 0$, coupling $b \in (0, 1/2)$ (equivalently $B = 4b \in (0, 2)$)
- **Operators:** Babujian–Karowski $K$-transform operators in the nested classes $\mathcal{P}_{\mathrm{poly}} \subset \bigcup_{w \ge 0} \mathcal{P}_w \subset \mathcal{P}_{\mathrm{exp}}$ (defined in `proof.md`, Section 2.2)

## Summary of Results

All convergence statements establish absolute convergence of the series of integrals $\sum_{\mathbf{n}} \lvert I_{\boldsymbol{\alpha}_k}^{(\mathbf{n})}[G] \rvert$ (and hence $\sum_{\mathbf{r}} \lvert W_{\boldsymbol{\alpha}_k}^{(\mathbf{r})}[G] \rvert$) via $\mathbf{n}$-dependent contour deformations with separation $\delta_N \asymp (kN)^{-1}$, not convergence of $\sum_{\mathbf{n}} \int \lvert \text{integrand} \rvert$ on a single fixed contour.

1. **Single-vertex Onsager–Fourier master bound (Theorem 3.3).** Explicit, elementary bound on crossed form factors $\mathfrak{F}_M(\boldsymbol{\alpha} + i\pi \mathbf{e}, \boldsymbol{\beta})$ for arbitrary relative ordering of imaginary parts and non-straight contours, combined with a graph-incidence coercivity inequality (Lemma 3.4) yielding decay $\exp(-c R^2 / (\ln(R+2))^3)$ without Riemann–Hilbert analysis.
2. **Forward tube and Euclidean Schwinger functions (Theorem 4.1).** For all $k \ge 2$ and $\mathcal{P}_{\mathrm{exp}}$, absolute and locally uniform convergence to a holomorphic function on $\mathcal{T}_k$ (real-analytic on time-ordered Euclidean points $\tau_1 > \dots > \tau_k$). For $\mathcal{P}_w$, explicit boundary growth $\exp(C_* \Lambda^5)$ with $\Lambda = \ln(e^2 + (m\rho)^{-1} + X/\rho)$ (and $\exp(C_*' \Lambda_0^3 (\ln(e\Lambda_0))^2)$ for $\mathcal{P}_{\mathrm{poly}}$ when $X = 0$ or $k = 2$).
3. **All-$k$ pairwise spacelike convergence (Theorem 4.2) and $\mathbb{Z}_2$ parity (Proposition 2.3).** By $\mathbb{Z}_2$ parity, odd-$k$ correlators of the field $\Psi$ (including $k = 3$) vanish identically on $\mathcal{S}((\mathbb{R}^{1,1})^k)$. On the ordered chambers $D_{\mathrm{space};\pm}$ (class $\mathcal{P}_{\mathrm{exp}}$), the series converges to a real-analytic function (matching the series (4.112) in arXiv:2502.03894v1, Conjecture 4.10, for $K$-transform operators and optional real phases $\omega_{ba}$). On all $k!$ Weyl chambers of $D_{\mathrm{space}}$ (class $\mathcal{P}_w$ with (a) and the $\ell_1 \neq \ell_2$ recursion (b')), a deterministic two-phase chain-merging residue-shift algorithm gives $C^\infty(D_{\mathrm{space}})$ convergence and $\sum_{\mathbf{n}} \lvert I_{\boldsymbol{\alpha}_k}^{(\mathbf{n})}[G] \rvert \le C_{\rho_0} \lVert G \rVert_{L^1}$ for all $G \in \mathcal{S}$ supported in $\{\lvert x_{ab,1} \rvert - \lvert x_{ab,0} \rvert \ge \rho_0 \;\forall a < b\}$ (including all $G \in C_c^\infty(D_{\mathrm{space}})$).
4. **Totally timelike convergence and full off-light-cone $k = 2$ (Theorem 4.3, Corollary 4.4).** For all $k \ge 2$ and $\mathcal{P}_w$, $C^\infty$ convergence on $D_{\mathrm{time};\pm}$ and $L^1$-bounded smearing for $G \in C_c^\infty(D_{\mathrm{time};+} \cup D_{\mathrm{time};-})$ (and $G \in \mathcal{S}$ supported at bounded separation and positive gap $\rho_0$). For $k = 2$ under boost covariance (c), convergence holds for all $G \in \mathcal{S}((\mathbb{R}^{1,1})^2)$ supported in $\{\lvert x_{12}^2 \rvert \ge r_0^2\}$.
5. **Arbitrary-support Beurling–Björck and Gevrey convergence (Theorem 5.2, Corollary 5.3, Theorem 5.4).** Self-contained proof of fixed-$\mathbf{n}$ temperedness $I_{\boldsymbol{\alpha}_k}^{(\mathbf{n})} \in \mathcal{S}'((\mathbb{R}^{1,1})^k)$ (and finite-sum termination for bounded positive intermediate energy). For all $k \ge 2$ and $\mathcal{P}_w$, absolute convergence and forward-tube boundary-value identity for all $G \in \mathcal{S}$ with $\lVert G \rVert_{\omega_5, A} < \infty$, $\omega_5(t) = (\ln(e^2 + t))^5$, $A > 32 C_*$ (including $\mathcal{S}_{\omega_\gamma}$ for $\gamma > 5$ and all compactly supported Roumieu Gevrey spaces $\mathcal{D}^{(s)}$, $s > 1$; $\mathcal{D}^{(2)}$ is dense in $\mathcal{S}$). For $k = 2$ and $\mathcal{P}_{\mathrm{poly}}$, sharpened to momentum weight $\exp(A (\ln(e^2 + \lvert p_0 \rvert / m))^3 (\ln\ln(e^2 + \lvert p_0 \rvert / m))^2)$ for $A > (2b\hat{b})^{-1}$ with no extra spatial decay.
6. **Divergence on $\mathcal{S}$ for $w \ge 1$ and condition (d) (Theorem 6.1, Proposition 6.2).** For every integer $w \ge 1$, an explicit self-adjoint spin-$0$ solution $p_n^{(w,+)} \in \mathcal{P}_w$ (obeying (a), (b') with $h_n \equiv 0$, (c), axioms i)–iv), and self-adjointness, though not the literal $\ell_1 = \ell_2$ branch of (2.29)) has $I^{(n)}[G] \ge 0$ and $I^{(2q)}[G] \to +\infty$ on an explicit real-valued factorized $G \in \mathcal{S}((\mathbb{R}^{1,1})^2)$, and its spacelike two-point function satisfies $U(r) \ge \exp(\frac{w}{20}(\ln(1/(mr)))^2)$ as $r \to 0^+$, admitting no extension to $\mathcal{D}'$ or $\mathcal{S}'$. Proposition 6.2 clarifies the $n$-dependence of $C$ in condition (d) and classifies $w = 0$, $h_n \equiv 0$ solutions.

**What remains open:** full $\mathcal{S}((\mathbb{R}^{1,1})^k)$ convergence and temperedness across light cones and coincidence points for physical operators in $\mathcal{P}_{\mathrm{poly}}$; mixed spacelike–timelike and non-monotone timelike configurations for $k \ge 3$; real-analyticity on mixed Weyl chambers of $D_{\mathrm{space}}$; non-$K$-transform solutions and Fock-space operator domains; the literal $\ell_1 = \ell_2$ branch of (2.29) for $w \ge 1$ counterexamples; and the free-boson boundary points $b \in \{0, 1/2\}$.

## Package Contents

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained proof, prior-art comparison table, and references.
- `verify.py` — standalone offline verifier (exact `int`/`fractions.Fraction`/`itertools`/`sympy` and rigorous `python-flint` `arb`/`acb` ball arithmetic; no floating-point literals, no `float()`, no `assert`).
- `check_output.txt` — exact output of `verify.py` (no official checking program exists for PC-4055).
- `log.md` — UTC-timestamped research, literature-check, and verification log.
- `issue_draft.md` — draft submission issue template with placeholders and unchecked consent boxes.

## Sources

Full bibliographic entries appear in `proof.md`, Section 7.2. Refereed journal sources: Babujian–Karowski (2002, DOI `10.1088/0305-4470/35/43/308`, arXiv:hep-th/0204097v4); Fring–Mussardo–Simonetti (1993, DOI `10.1016/0550-3213(93)90252-K`, arXiv:hep-th/9211053v1); Koubek–Mussardo (1993, DOI `10.1016/0370-2693(93)90554-U`, arXiv:hep-th/9306044v1); Kozlowski (2023, DOI `10.1007/s00222-023-01192-7`, arXiv:2007.01740v3); Kozlowski–Simon (2026, DOI `10.1007/s13324-026-01288-2`, arXiv:2511.10800v1). Published ICM 2022 conference-proceedings chapter (context only, never used as a premise): Kozlowski (2023, DOI `10.4171/ICM2022/96`, arXiv:2112.14274v2). Unrefereed sources (context/background only, never used as premises): Kozlowski–Simon (2025, arXiv:2502.03894v1); Summers (2016, arXiv:1203.3991v2).

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `python-flint` 0.9.0, and `sympy` 1.14.0 (no network access):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte with empty stderr.
