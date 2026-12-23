# PC-7975: Kawai–Lewellen–Tye Factorization of Physical Tree-Level AdS String Amplitudes

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7975
Claim: **partial result** (no checking program is provided for this problem; `verify.py` is our standalone verification script).

## Result

Taking the published four-point worldsheet-integral formulas for the AdS Virasoro–Shapiro amplitude on $\mathrm{AdS}_5 \times S^5$ and the AdS Veneziano amplitude on $\mathrm{AdS}_5 \times S^3$ (expanded in $g = \alpha'/R^2 = \lambda^{-1/2}$) together with the building-block KLT and monodromy relations as inputs, we prove unconditionally (without MZV transcendence conjectures):

1. **No multiplicative, integer-shift, or single-ordering KLT relation at $O(g)$ (Theorem 1):** No three-ordering multiplicative or finite integer-shift leading kernel $\mathcal{S}^{(0)}$ over $\mathcal{F}_0$ (even with an arbitrary finite-order bidifferential-difference $\mathcal{S}^{(1)}$ over $\mathcal{F}_0$), and no single-ordering finite-order bidifferential-difference kernel over $\mathcal{F}_0$ (or $\mathcal{F}_0^{\mathrm{sym}}$ for $A_s, A_t$), reproduces $A_{\mathrm{VS}}^{(1)}$ for any KK state.
2. **KK-universality obstruction at $O(g)$ (Theorem 2):** Across $(2222), (2233), (2332), (2323)$, no KK-independent $3\times 3$ multiplicative kernel $S_{ab}^{(0)} + g S_{ab}^{(1)}$ works: (a) for symmetric $S_{ab}^{(0)}$ (or diagonal state map $A_L = A_R$), with completely arbitrary functions $S_{ab}^{(0)}, S_{ab}^{(1)}$ near $(0,0)$ and constant-coefficient open-KK mixtures; (b) for arbitrary (possibly asymmetric) $S_{ab}^{(0)} \in \mathcal{K}_0$, completely arbitrary $S_{ab}^{(1)}$, and $\mathcal{K}_0$-valued open-KK mixtures.
3. **Exact $O(g)$ bidifferential identity and its KK obstruction (Theorem 3, Corollary 3.2):** Requiring $\mathcal{S}^{(0)}$ to match flat-space KLT only on the flat-space monodromy locus $\Phi_s = \Phi_t = \Phi_u$ yields an exact, $S_3$-symmetric identity $A_{\mathrm{VS}} = \mathcal{B}_0(A, A) + g\,\mathcal{B}_1(\bar\Phi, \bar\Phi) + O(g^2)$ for $(2222)$, with entire first-order $\mathcal{B}_0$ and compact third-order $\mathcal{B}_1$ (plus the exact KK-dependent shift $\Delta\mathcal{B}_1$ for arbitrary KK modes). No KK-independent symmetric (or diagonal-state-map) bidifferential $\mathcal{S}^{(0)}$ of order $\le 1$ in each slot over $\mathcal{K}_0^{\mathrm{sym}}$ (with KK-independent $\mathcal{S}^{(1)}(A^{(0)}, A^{(0)}) \in \mathcal{F}_0$) simultaneously matches $(2222), (2233), (2332), (2323)$ under constant-coefficient open-KK maps.
4. **Breakdown of all finite-order bidifferential KLT relations at $O(g^2)$ (Theorem 4, Propositions 6.1–6.2):** Although the open-string $k=2$ integrand satisfies $G_{\mathrm{op},6}^{(2)} = \frac{1}{8}\rho_6(\mathcal{W}_{3,\mathrm{top}}^{\mathrm{sh}\,2})$ and $G_{\mathrm{op},5}^{(2)} = \rho_5(\frac{1}{2}\mathcal{W}_{5,\mathrm{top}} + \frac{1}{2}\mathcal{W}_{3,\mathrm{top}} \mathbin{\mathrm{sh}} \mathcal{R}_{\mathrm{op},2}^{(1)})$, no three-ordering finite-order bidifferential KLT relation over $\mathcal{F}_{\le 4}$ (of any order, symmetric or asymmetric, for any $c^{(2)} \in \mathbb{C}$, covering $G_F \in \{SO(8), U(4), SO(4)\times SO(4)\}$) reproduces $A_{\mathrm{VS}}^{(2)}$. A $(3 - 2) = 1$ Leibniz mismatch leaves $\hat\sigma_2(s P_1 - t P_2)$ linearly independent of $H = a_1 P_1 + a_2 P_2$ with determinant $3st(s+t)\hat\sigma_2 \neq 0$. At the integrand level, $\rho_n$ ceases to be injective at $n = 4$ (kernel dimensions $0,0,0,0,1,2,6$ for $n=0,\dots,6$); $\ker\rho_4$ is spanned by the $S_3$-invariant $D(z)^2$ with $I[D^2](s,t) < 0$ on $s,t>0, s+t<1$, present in $G_{\mathrm{cl},4}^{(2)}$ with coefficient $-\frac{3}{16}(s+t)^2$ in $W_4 \oplus \mathbb{Q} D^2$.

Left open: combined differential-and-integer-shift kernels at $k \ge 2$, higher-order or asymmetric KK-independent bidifferential kernels at $k=1$, non-integer/sign-flipped shifts and nonlocal or pre-Borel Mellin-space kernels, and all-order coefficient-function maps ($A_{\mathrm{Ven}}^{(k)}$ is known only for $k \le 2$).

## Method

We solve the four-point disk-integral monodromy relation in closed form in terms of the noncommutative KLT kernel $\mathcal{K}$, reduce the $k=1$ (all-KK) and $k=2$ (word lengths $4,5,6$) closed and open amplitudes into the convergent-word shuffle basis, and prove the required functional independence unconditionally (Theorem A) by embedding $J_w/J_e$ into an algebra of iterated difference sums over $C(s, \Gamma(s), \Gamma(s+t))$ and constructing exact derivations from Lie polynomials in the quasi-shuffle algebra. All symbolic reductions, degree-bounded exact rational interpolations, Lie-bracket pairings, and a certified 50-digit `arb` ball-arithmetic check at $(s,t) = (1/3, 1/5)$ are verified in `verify.py`.

## Files

- `proof.md` — Complete self-contained proofs, exact formulas (including all 32 coefficients of $\mathcal{W}_{5,\mathrm{top}}$), scope, and references.
- `verify.py` — Standalone offline verification script (exact rational/symbolic arithmetic and `python-flint` `arb` ball arithmetic; no floating-point literals, no `assert` statements).
- `check_output.txt` — Exact output of `verify.py` from a clean-directory run (byte-identical with and without `-O`).
- `log.md` — Chronological UTC work log covering prior-art checks, derivations, dead ends, and verification.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons` (with placeholders left for submission metadata and unchecked consent boxes).

## Reproduction

Tested with Python 3.13.18, SymPy 1.14.0, and python-flint 0.9.0 (offline, single thread, roughly 2–3 minutes per run). From a clean directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out1.txt 2>&1
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py > out2.txt 2>&1
cmp out1.txt out2.txt && cmp out1.txt check_output.txt
```

Note: PC-7975 has no official checking program (`verification: expert`); `check_output.txt` records the output of our own `verify.py` (line 1 is stamped with the Python, SymPy, and python-flint versions, so exact `cmp` matches those versions).

## Primary Sources

- [2504.19973v2](https://arxiv.org/abs/2504.19973) — Alday, Nocchi, Strömholm Sangaré (JHEP 02 (2026) 124, doi:10.1007/JHEP02(2026)124)
- [2306.12786v3](https://arxiv.org/abs/2306.12786) — Alday, Hansen (JHEP 10 (2023) 023, doi:10.1007/JHEP10(2023)023)
- [2305.03593v1](https://arxiv.org/abs/2305.03593) — Alday, Hansen, Silva (PRL 131 (2023) 161603, doi:10.1103/PhysRevLett.131.161603)
- [2308.03683v1](https://arxiv.org/abs/2308.03683) — Fardelli, Hansen, Silva (JHEP 11 (2023) 064, doi:10.1007/JHEP11(2023)064)
- [2503.01964v1](https://arxiv.org/abs/2503.01964) — Wang, Wu, Yuan (PRL 135 (2025) 041603, doi:10.1103/v72s-rv7y)
- [2403.13877v2](https://arxiv.org/abs/2403.13877) — Alday, Chester, Hansen, Zhong (JHEP 05 (2024) 322, doi:10.1007/JHEP05(2024)322)
- [2404.16084v1](https://arxiv.org/abs/2404.16084) — Alday, Hansen (JHEP 08 (2024) 108, doi:10.1007/JHEP08(2024)108)
- [2508.14968v2](https://arxiv.org/abs/2508.14968) — Wang (JHEP 02 (2026) 201, doi:10.1007/JHEP02(2026)201)
- [2509.02719v1](https://arxiv.org/abs/2509.02719) — Alday, Pitombo, Strömholm Sangaré (PRD 113 (2026) L021903, doi:10.1103/mppb-xh1j)
- [2612.28047v1](https://arxiv.org/abs/2612.28047) — Alday (2026)
- [2606.09769v3](https://arxiv.org/abs/2606.09769) — Nocchi, Schmidt Pitombo, Strömholm Sangaré, Tao (2026)

Full bibliography (16 sources, including [2512.23699v3](https://arxiv.org/abs/2512.23699), [2106.07651v1](https://arxiv.org/abs/2106.07651), [2610.30862v3](https://arxiv.org/abs/2610.30862), [2608.23686v3](https://arxiv.org/abs/2608.23686), and [2612.22412v1](https://arxiv.org/abs/2612.22412)) is in `proof.md` §7.2.
