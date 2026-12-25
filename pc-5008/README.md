# PC-5008 (`PC-005008`): Charge Alignment and Co-Scaling of Winding Vectors in Type IIB Multi-Axion Strings

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-5008
- **Claim:** `partial result`
- **Official checker / milestones:** None (`verification: expert`; no checking program for this problem; no milestones defined).

## Summary of Result

All results are proved under explicit standing hypotheses (H1)–(H4) defined in `proof.md` Section 1.1: (H1) a smooth projective Calabi–Yau threefold $X$ over $\mathbb{C}$ with $K_X \cong \mathcal{O}_X$, $h^{2,0}(X) = 0$, and $n = h^{1,1}(X) \ge 1$; (H2) the classical, tree-level, two-derivative, unwarped, constant-dilaton Type IIB $C_4$-axion truncation $k(\tau) = -2\ln\mathcal{V}$ with no $C_0/B_2/C_2$ mixing (replaced in Proposition 3 by the fixed-axio-dilaton BBHL $(\alpha')^3$ shift $k_\xi = -2\ln(\mathcal{V} + \xi/2)$); (H3) BPS-calibrated actions $S_q = \frac{2\pi}{g_s}(q \cdot \tau)$ for effective integral divisors $D_q$ (or $D_q \in \overline{\mathrm{Eff}^1(X)} \setminus \{0\}$ where noted) and core tensions $T_w = \frac{2\pi}{g_s \ell_s^2}(w \cdot t)$ for $w \in \overline{\mathrm{NE}}(X) \setminus \{0\}$, distinguishing $\mathrm{NE}_{\mathbb{Z}}(X)$ from $\overline{\mathrm{NE}}(X) \cap \Lambda^*$; and (H4) a growing dimensionless instanton ratio $\hat z_q = M_{\mathrm{Pl}} z_q \to \infty$ along $t(s) \in \mathcal{K}(X)$ as $s \to 0^+$.

| Result | Scope (under (H1)–(H4)) | Main content |
| :--- | :--- | :--- |
| Prop. 1 | All $t \in \mathcal{K}(X)$ | Tree-level metric/BPS identities, $g_s$ and scale invariance, $D_q \cdot J \in \overline{\mathrm{NE}}(X)$, $\hat z_q \le \sqrt{2}$ on $\overline{\mathrm{Mov}^1(X)}$, stretched-Kähler-cone lift |
| Thm. 1 | Arbitrary paths in $\mathcal{K}(X)$ | Lefschetz cosine identity, exact $\mathcal{V}$-free co-scaling identity, residual criterion ($\delta \to 0$ for alignment, $\delta = O(\hat z_q^{-2})$ for rapid alignment), and existence of a moduli-dependent $w(s) \in \mathrm{NE}_{\mathbb{Z}}(X) \setminus \{0\}$ with $z_{w(s)}/z_q \to 1/2$ and $\phi \sim \sqrt{6}/\hat z_q$ |
| Lems. 1–2 | Auxiliary algebra | Lorentzian null-curve proportionality, face-stable kernels, and alignment/norm-scaling for asymptotically block-diagonal SPD metrics with unordered scales |
| Thm. 2, Cor. 1 | Face-stable hierarchical paths; finitely generated subcones of $\overline{\mathcal{K}(X)}$ | Four-regime (1, 2, 3A, 3B) block-diagonalization with no "no accidental cancellations" assumption; exact criteria for $\hat z_q \to \infty$, co-scaling, alignment ($w \in \mathbb{R}_{\neq 0}(D_q \cdot J_m) + \widetilde S_m^\perp$), and both ($\epsilon_{j(w)} = \Theta(\sigma_q/\epsilon_m)$), including $J_0$/$J_1$ scale crossings; subsequence exhaustion for polyhedral cones |
| Thm. 3 | $t(s) = L(s)(J_0 + s v + o(s))$ | Five linear strata (3a, 3b, 2a, 2b, 1): co-scaling, alignment, rapid alignment (exact linear), limiting ratios, and fixed-integer existence in $\mathrm{NE}_{\mathbb{Z}}(X)$ and $\overline{\mathrm{NE}}(X) \cap \Lambda^*$ |
| Thm. 4 | $h^{1,1}(X) = 2$, arbitrary paths | Unique $\nu(J_0) = 3$ boundary ray, $\det A(J_0) < 0$ vs. $\det A(J_0) = 0$, automatic rationality of $\mathbb{R} J_0$ when $\det A(J_0) = 0$; recovers $(1, -3)$ for $q = (0, 1)$ in $\mathbb{P}^4_{[1,1,1,6,9]}[18]$ |
| Thm. 5 | Prime divisors $D_q = d P$, hierarchical paths | No scale gap ($z_{w_m}/z_q \to 1/2$ or $1$) except Regimes 3A/3B with $m > p$ and $c_0 > 0$ (where no fixed $w \in \overline{\mathrm{NE}}(X) \setminus \{0\}$ aligns and co-scales; realized by $D_2$ on CMS) |
| Prop. 2 | Effective integral $D_q$, hierarchical paths | Excludes fixed nonzero movable curves (EFT strings) from simultaneous alignment and co-scaling in Regime 1, Regime 3A ($m = 0$), and (under stated semiampleness of $J_0$ or $J_0 + J_1$) $\nu(J_0) \in \{1, 2\}$ |
| Prop. 3 | Fixed-axio-dilaton BBHL $(\alpha')^3$, $\eta = \xi/(2\mathcal{V}) \in (-1, 2)$ | Exact $H_\xi, H_\xi^{-1}$, Loewner bounds, invariance of $\rho_\perp$, and preservation of $\hat z_q \to \infty$, co-scaling, alignment, and rapid alignment for $\eta$ in any compact subset of $(-1, 2)$ |

A full per-theorem prior-art comparison table (19 rows, distinguishing known results, refinements, and new results) appears in `proof.md` Section 1.3. Nine explicit Calabi–Yau threefold examples ($h^{1,1} \in \{2, 3, 5\}$) and one synthetic algebraic Regime 3B ($p = 3$) test (not a Calabi–Yau threefold) are verified in `proof.md` Section 7, along with five minor printed discrepancies in cited sources.

**Why `partial result`:** Outside the scope of the theorems are (i) $g_s$-loop, higher-$\alpha'$, non-perturbative, warping, and flux corrections, and dynamical $C_0$ mixing in BBHL; (ii) $B_2/C_2$ mixing when $h^{1,1}_- > 0$ and $(b^a, c^a) \neq (0, 0)$, and the separate $C_2/B_2$ sectors; (iii) non-effective $q$, instanton fermion zero modes, and irreducibility, single-particle BPS bound states, or $\mathcal{M}_\infty$ towers; (iv) explicit flag reduction of arbitrary non-hierarchical paths in non-polyhedral Kähler cones; (v) the gap between $\overline{\mathrm{NE}}(X) \cap \Lambda^*$ and $\mathrm{NE}_{\mathbb{Z}}(X)$ and Proposition 2 without semiampleness for $\nu \in \{1, 2\}$, plus non-$\mathbb{Q}$-defined $E_{\ker}$ of quotient dimension at least $2$ in Theorem 3(c)(1); and (vi) threefolds with $h^{2,0}(X) > 0$.

## Method

We decompose the rescaled inverse Kähler metric $G(t) = \mathcal{V}^{-1}\tau\tau^T - A(t)$ along the Lefschetz splitting $\mathbb{R} t \oplus \tau^\perp$ and the residual $r = w - \frac{q \cdot w}{q^T A q} A q$ around $A(t) q = D_q \cdot J$. Along multi-scale face-stable hierarchical limits, Lorentzian-signature consequences of the Hodge–Riemann bilinear relations produce canonical kernel flags and exact leading-order cancellations in $G(s)$, yielding $D(s)^T G(s) D(s) \to \bigoplus_\alpha \overline G_\alpha \succ 0$ with possibly crossing scales $\mu_\alpha(s)$. Fixed-integer existence uses rational-point density in $\mathbb{Q}$-defined affine fibers, the Kodaira embedding theorem, and the Kawamata–Shokurov basepoint-free theorem; prime-divisor scale gaps use the Hodge index theorem on a resolution of $P$; EFT-string exclusion uses Demailly–Paun and Boucksom–Demailly–Păun–Peternell cone duality.

## Package Contents

| File | Description |
| :--- | :--- |
| `README.md` | Overview, scope, method, sources, and reproduction command |
| `proof.md` | Complete proof (Sections 1–6), nine explicit examples and synthetic test (Section 7), and references (Section 8) |
| `verify.py` | Standalone offline exact symbolic/rational verifier (Python `fractions` and SymPy; 1,279 exact checks) |
| `check_output.txt` | Exact stdout captured from running `verify.py` in a clean directory |
| `log.md` | Timestamped (UTC) work log of literature checks, proof development, corrections, and verification runs |
| `issue_draft.md` | Draft Physics Commons solution issue with placeholders and unchecked consent boxes |

## Sources

Full citations (19 directly opened primary sources [1]–[19], with [3] `arXiv:2606.21650v1` unrefereed and never used as a premise, plus 3 unopened standard monographs [20]–[22] whose metadata were verified via Crossref) are listed in `proof.md` Section 8. Key primary sources: Reece (JHEP 07 (2025) 130, `arXiv:2406.08543v2`), Reece–Rudelius–Tudball (JHEP 09 (2025) 146, `arXiv:2505.22713v2`), Blanco–Marchesano–Melotti (JHEP 11 (2025) 026, `arXiv:2505.05558v2`), Aoufia–Casas–Marchesano (Phys. Rev. D 114 (2026) 086012, `arXiv:2605.28938v3`), Lee–Lerche–Weigand (`arXiv:1910.01135v2`), Lanza–Marchesano–Martucci–Valenzuela (`arXiv:2006.15154v2`, `arXiv:2104.05726v3`), Alim–Heidenreich–Rudelius (`arXiv:2108.08309v1`), Gendler–Heidenreich–McAllister–Moritz–Rudelius (`arXiv:2212.10573v2`), Cicoli–Muia–Shukla (`arXiv:1611.04612v2`), Demailly–Paun (`arXiv:math/0105176v2`), and Boucksom–Demailly–Păun–Peternell (`arXiv:math/0405285v1`).

## Reproduction

Requires Python 3.13 (tested with 3.13.18; `verify.py` imports only `fractions` from the standard library) and SymPy 1.14.0 (with mpmath 1.3.0). In the recorded replays, `python-flint` 0.9.0 was installed and automatically selected by SymPy as its optional ground-types backend (`SYMPY_GROUND_TYPES=flint`); `verify.py` does not import `python-flint`. From a directory containing `verify.py` (no internet access or external data files needed; runtime is about 44–53 seconds on one CPU core in the four initial replays, see `log.md`):

```bash
env -i PATH="$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

(When invoking the interpreter by its full path, `PATH="$PATH"` may be omitted, as in the clean-environment replays recorded in `log.md`.) The output should match `check_output.txt` byte-for-byte (`ALL CHECKS PASSED: 1279 exact checks.`) with empty stderr.
