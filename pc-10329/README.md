# PC-10329: Partial Obstructions to Classical Parametric Scale Separation in Geometric Type IIB $\mathrm{AdS}_4$ Vacua

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-10329
- **Claim:** `partial result`
- **Official checker:** `no checking program for this problem` (expert-verified problem)

## Result in brief

In classical ten-dimensional type IIB supergravity with quantized fluxes and $\mathrm{D}p/\mathrm{O}p$ sources ($p \in \{3, 5, 7, 9\}$, excluding nonperturbative KKLT effects), we prove four partial obstructions (Theorems 1--4 in `proof.md`), each holding strictly under the hypotheses stated below, in string units $2\pi\ell_s = 1$ with $E := -R_4 / 2 = 6 / L_{\mathrm{AdS}}^2$:

1. **Smooth warped $\mathrm{O}3$ and calibrated $\mathrm{O}5$ (Theorem 1).** On a closed, connected, oriented smooth $M_6$ with $A, \phi \in C^2(M_6)$, smooth internal fluxes (globally defined $f_5 \in \Omega^5(M_6)$, not assumed exact), and smooth/smeared spacetime-filling sources (no singular localized-core boundary terms), $R_4 \ge 0$ whenever (a) $t_3 \le q_3$ (in $df_5 = H_3 \wedge F_3 - q_3\,\mathrm{vol}_g$), $t_5, t_7, t_9 \le 0$, and $\int_{M_6} e^{2A} \tilde R_6 \, \mathrm{vol}_g \le 0$ ($g_6 = e^{-2A} \tilde g_6$), excluding such $D = 4$ $\mathrm{AdS}_4$ realizations of the $\mathrm{O}3$ scaling ansatz of `arXiv:2504.15436` Sec. 5.3.1 (with an $e^{8A}$-weighted companion identity giving GKP rigidity at $R_4 = 0, t_9 = 0$ without assuming $f_5$ exact); or (b) $t_3, t_7, t_9 \le 0$, $\int_{M_6} e^{-\phi/2} R_6^E \, \mathrm{vol}_g \le 0$, and a closed $2$-form $J$ satisfies $t_5 e^{-\phi/2}\,\mathrm{vol}_g \le J \wedge J_5^{\mathrm{BI}}$ with pointwise Frobenius norm $|J|_g \le 1$ (no norm bound needed if $F_1 = 0$).
2. **Unwarped Ricci-flat harmonic-flux $\mathrm{O}5$ (Theorem 2).** For unwarped, constant-$g_s$, smeared $\mathrm{O}5$ compactifications with untwisted harmonic fluxes on a closed connected orientable good Ricci-flat six-orbifold (cf. `arXiv:2504.15436` Sec. 5.4) and optional smeared $d_J \le 0$, $R_4 \ge 0$ (allowing mixed $\mathrm{O}5^- / \overline{\mathrm{O}5}^-$ except in (a) at $F_1 = 0$) for: (a) Kähler Ricci-flat good six-orbifolds with holomorphic $\mathrm{O}5$ involutions, additionally assuming $t_5\,\mathrm{vol}_6 \le J \wedge J_5^{\mathrm{BI}}$ when $F_1 = 0$; (b) closed orientable flat six-manifolds/good orbifolds with $H_3 \wedge F_1 \neq 0$ (no Kähler, calibration, or supersymmetry assumption), assuming $d_3 = 0$, $d_5, d_7, d_9 \le 0$, and $\mathrm{SO}(2)_P$-isotropic $d_5, d_7$ ($\Pi^{\perp J}|_P \propto I_2$) in Subcase 2(iii) when both $s_a$ and $\ge 2$ distinct type-$b$ planes coexist; and (c) $T^6$ (invariant flat metric) with any of the $195$ nontrivial diagonal $\mathbb{Z}_2^k$ affine cosets in $\mathbb{F}_2^6$ of weights in $\{0, 4\}$ ($180$ distinct nonempty $\mathrm{O}5$ subsets in five $S_6$-orbits of sizes $15, 60, 45, 45, 15$), including $H_3 \wedge F_1 = 0$, for $d_5, d_7, d_9 \le 0$ and $d_3 \le 0$, with $d_3 = 0$ required for the $15$ $\mathrm{s}_{555}$ triples. An algebraic (unquantized) flat sharpness witness (`TWO_ORBIT_A4`, $R_4 = -2$) is included.
3. **Unwarped smeared unimodular group-manifold classes (Theorem 3).** For unwarped, constant-$g_s$, smeared, constant-flux compactifications on a compact six-dimensional unimodular group manifold $M_6 = \Gamma \backslash G$ with an orientifold-invariant left-invariant metric (no unsummed $f^a{}_{ac} = 0$ restriction) and optional arbitrarily tilted smeared $d_J \le 0$, $R_4 \ge 0$ holds without a Killing-form sign assumption in: $\mathrm{s}_3$ (for $t_3 \le q_3$ and $d_5, d_7, d_9 \le 0$), $\mathrm{s}_3 + \mathrm{O}7$ (for $t_3 \le q_3$, $d_5, d_9 \le 0$, and BPS-aligned $\mathrm{O}7/\mathrm{D}7$ stacks with linearly independent $\mathrm{vol}_{\perp(7)I}$ and charge-neutral extra $d_7 \le 0$), $\mathrm{s}_{777}$ (for $d_3, d_5, d_9 \le 0$ and BPS-aligned $\mathrm{O}7/\mathrm{D}7$ stacks with charge-neutral extra $d_7 \le 0$), and $\mathrm{s}_{555}$ (only for $d_3 = 0$, with $d_5, d_7, d_9 \le 0$). In the nine classes $\mathrm{s}_5, \mathrm{m}_5, \mathrm{s}_7, \mathrm{m}_7, \mathrm{s}_{55}, \mathrm{m}_{55}, \mathrm{s}_{77}, \mathrm{m}_{77}, \mathrm{m}_{57}$ of `arXiv:2201.04152` Tables 2 and 4, $R_4 \ge 0$ holds whenever the Killing form satisfies $K \ge 0$ or the left-invariant metric is Ricci-flat ($R_{ab} = 0$).
4. **Unwarped smeared $\mathrm{m}_{5577}$ / $\mathrm{m}^*_{5577}$ on compact 6D solvable group manifolds (Theorem 4).** For unwarped, constant-$g_s$ $\mathrm{AdS}_4$ solutions (supersymmetric or not) on a compact quotient $M_6 = \Gamma \backslash G$ of a connected simply connected six-dimensional Lie group $G$ with solvable unimodular Lie algebra, with an orientifold-invariant left-invariant metric ($7$ parameters), constant quantized fluxes, a $\mathbb{Z}_2^3$-invariant cocompact lattice $\Gamma$, and smeared BPS-aligned $\mathrm{O}5/\mathrm{D}5$ and $\mathrm{O}7/\mathrm{D}7$ stacks along the four class orientations only ($|q_{p,I}| = |t_{p,I}|$, $t_3 = 0$, no extra tilted sources), part (a) ($t_9 \le 0$) restricts $\mathfrak{g}$ to four solvable families, and parts (b)--(e) (assuming $t_9 = 0$) give: (I) $\mathfrak{h}_3 \oplus \mathfrak{h}_3$: $\mathrm{sys}_1(M_6) < 34$, $A_{56} < 864$; (IIa) $\mathfrak{h}_5 \oplus \mathbb{R}$: $\mathrm{sys}_1(M_6) < 96$, $R_5 R_6 < 864$, and three-step nilpotent $\mathfrak{h}_5 \rtimes_N \mathbb{R}$: $m_{\mathrm{KK}} L_{\mathrm{AdS}} < 51200\pi\sqrt{6} / \mathrm{sys}_1(M_6)^2$; (IIb) hyperbolic $H_5 \rtimes_\lambda \mathbb{R}$: $\mathrm{sys}_1(M_6) = O(g_s^{1/4}) \to 0$ on any fixed lattice, and either $m_{\mathrm{KK}} L_{\mathrm{AdS}} < \pi\sqrt{75/2}$ or $\mathrm{sys}_1(M_6) < 56$ uniformly over all such hyperbolic lattices; and (IIc) elliptic oscillator $H_5 \rtimes_\mu \mathbb{R}$ (no extra smearing assumption for $n \in \{3, 4, 6\}$, and assuming per-stack cohomological smearing on the $n$-fold cover $M_6^{(n)}$ when $n \in \{1, 2\}$, under which $n = 1$ admits no solution): either $\mathrm{sys}_1(M_6)^4 < 983{,}040{,}000 \, g_s$ or $\mathrm{sys}_1(M_6) < 800$.

A per-result prior-art comparison table and the full list of remaining open regimes (positive weighted internal curvature, singular localized $\mathrm{O}p^-$ cores, warping or varying $g_s$ in Theorems 2--4, non-Kähler $b_1 = 1$ or $b_1 = 2$ with fixed $e^2$, non-holomorphic or non-diagonal $H_3 \wedge F_1 = 0$, $d_3 < 0$ in Theorem 2(b) and $\mathrm{s}_{555}$, non-BPS-aligned $\mathrm{O}7/\mathrm{D}7$ in $\mathrm{s}_3 + \mathrm{O}7$ and $\mathrm{s}_{777}$, the nine Theorem 3 classes at $K \not\ge 0$ with $R_{ab} \neq 0$, non-solvable $\mathrm{m}_{5577}$ $\mathfrak{g}_1 \oplus \mathfrak{g}_2$, non-BPS-aligned stacks or $t_3 < 0$ or $t_9 < 0$ in Theorem 4(b)--(e), and $n \in \{1, 2\}$ without per-stack cohomological smearing) are detailed in `proof.md` Section 1.3.

## Method

We combine exact linear combinations of the ten-dimensional Einstein, dilaton, and Bianchi equations, Cauchy--Schwarz / Hodge-duality inequalities, Bochner and three-dimensional Weyl-vanishing arguments, exhaustive $\mathbb{F}_2^6$ coset enumeration, unimodular Koszul Ricci--Killing sum-of-squares identities, explicit $(\mathbb{Z}/4\mathbb{Z})^4$ involution-invariant sublattice and elliptic $\mathrm{SL}(2, \mathbb{Z})$ classification, Minkowski's disk bound, and Bachas--Estes orientifold-invariant spin-2 Laplacian eigenmodes. Every algebraic identity, rational inequality, finite enumeration, and exact $\mathrm{AdS}_4$ consistency witness is independently re-checked offline by `verify.py`.

## Files

| File | Description |
| :--- | :--- |
| `README.md` | This summary and reproduction guide |
| `proof.md` | Complete proof of Theorems 1--4, verification summary, and 15 verified published references |
| `verify.py` | Standalone offline exact verifier (Python stdlib + SymPy; 0 `assert`s; 0 user-level float literals; `2,343` exact checks) |
| `check_output.txt` | Verbatim output of `verify.py` (SHA-256 `aa199d45fcac5b03021546cafffdded40f340985afa3907c33f6eb486e2afabb`) |
| `log.md` | Chronological plain-text research log of searches, attempts, fixes, and verification runs |
| `issue_draft.md` | Draft Physics Commons solution issue body (with `AI trajectory: trace/trajectory.jsonl` and placeholders for remaining submission-time fields) |

## Reproduction

Requirements: Python 3.10--3.13 (tested on Python 3.13.18) and SymPy (tested on SymPy 1.14.0, with `python-flint` 0.9.0 active as SymPy's optional `flint` ground-types backend; not imported by `verify.py`). No network access or external input files are used.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

For clean-directory determinism replays (matching `check_output.txt` byte for byte in all six runs; note `-I` ignores `PYTHONHASHSEED`, while `-B -s -P -O` exercises it directly):

```bash
mkdir -p clean_check && cp verify.py clean_check/ && cd clean_check
for seed in 11 22; do
  env -i PATH=/usr/bin:/bin PYTHONHASHSEED="$seed" OMP_NUM_THREADS=1 \
    python3 -W error -I -B verify.py > "out_ib_${seed}.txt"
  env -i PATH=/usr/bin:/bin PYTHONHASHSEED="$seed" OMP_NUM_THREADS=1 \
    python3 -W error -I -B -O verify.py > "out_ibo_${seed}.txt"
  env -i PATH=/usr/bin:/bin PYTHONHASHSEED="$seed" OMP_NUM_THREADS=1 \
    python3 -W error -B -s -P -O verify.py > "out_bspo_${seed}.txt"
done
diff -u ../check_output.txt out_ib_11.txt
```

Note on arithmetic: `verify.py` contains no user-level floating-point literals or arithmetic; SymPy 1.14.0 may invoke internal floating-point or `evalf` routines during symbolic manipulation, while every rational inequality is verified strictly in `fractions.Fraction` or exact SymPy `Rational`/`Integer` arithmetic.

## Sources

All 15 references in `proof.md` Section 8 are peer-reviewed published papers inspected directly via their arXiv PDFs (not publisher-typeset PDFs), with Crossref `filter=updates:` checked on every DOI on 2026-12-24 (three errata/addenda recorded):

- Caviezel, Wrase, Zagermann, JHEP 04 (2010) 011, https://arxiv.org/abs/0912.3287
- Blåbäck et al., JHEP 12 (2010) 043, https://arxiv.org/abs/1009.1877
- Bachas, Estes, JHEP 06 (2011) 005, https://arxiv.org/abs/1103.2800
- Petrini, Solard, Van Riet, JHEP 11 (2013) 010, https://arxiv.org/abs/1308.1265
- Andriot, Blåbäck, JHEP 03 (2017) 102 (Erratum: JHEP 03 (2018) 083), https://arxiv.org/abs/1609.00385
- Gautason et al., JHEP 06 (2020) 074, https://arxiv.org/abs/1902.01415
- Andriot, Marconnet, Wrase, Phys. Lett. B 812 (2021) 136015, https://arxiv.org/abs/2006.01848
- Cribiori et al., Phys. Rev. D 104 (2021) 126014, https://arxiv.org/abs/2107.00019
- Andriot, Horer, Marconnet, JHEP 06 (2022) 131, https://arxiv.org/abs/2201.04152
- Apers et al., JHEP 05 (2022) 167, https://arxiv.org/abs/2202.00682
- Andriot, Horer, Marconnet, JHEP 08 (2022) 109 (Erratum: JHEP 09 (2022) 184), https://arxiv.org/abs/2204.05327
- Andriot et al., JHEP 12 (2022) 026 (Addendum: JHEP 04 (2023) 044), https://arxiv.org/abs/2209.08015
- Coudarchet, Phys. Rept. 1064 (2024) 1--28, https://arxiv.org/abs/2311.12105
- Van Hemelryck, JHEP 10 (2025) 109, https://arxiv.org/abs/2502.04791
- Tringas, Wrase, JHEP 08 (2025) 073, https://arxiv.org/abs/2504.15436
