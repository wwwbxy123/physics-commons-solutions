# PC-5007: Axion-String Co-Scaling and the Quantum-Gravity Cutoff in Warped and Type IIA Compactifications

- **Problem:** PC-5007 — https://openrsi.foundation/openrsi-physics/#commons/p/PC-5007
- **Claim:** `partial result` (no milestones; no official checking program)
- **Checker verdict:** `no checking program for this problem`

## Summary of Results

For a 4D periodic axion (or multi-axion lattice) descending from a higher-dimensional $p$-form gauge field, an instanton of charge $Q$ and action $S_Q > 0$, and a magnetic string of winding $P$ with $N = Q \cdot P \neq 0$, we derive exact parametric scalings for $\mathcal{R}_Q = T_{\mathrm{core}}(P)/(2\pi S_Q f_Q^2)$, $\mathcal{R}_P = T_{\mathrm{core}}(P)/(2\pi S_Q f_P^2)$, and $\rho_Q(\Lambda) = \Lambda/(2\pi\sqrt{S_Q}\,f_Q)$ directly from 5D, 10D, and 11D actions, with explicit core-matching conventions (stabilized-moduli subtraction of $\pi f_P^2 \ln(R/r_{\mathrm{core}})$ and massless-saxion 4D $\mathcal{N}=1$ BPS running $2\pi f_P^2(s(r))$).

- **Multi-axion sandwich (Sec. 2):** Freezing heavier combinations $C\vartheta = 0$ with $CP = 0$ satisfies $f_Q \le f_{\mathrm{eff}}(Q;C) \le f_P/\lvert Q\cdot P\rvert \le f_P$ (Proposition 2.1).
- **General flux-free warped $p$-forms (Sec. 3):** On $M_4 \times_w Y$ with constant dilaton, $p = 0$ gives $\mathcal{R} = \chi_d$ identically, $p = n$ gives $\mathcal{R}(y_0) = \chi_d e^{2A(y_0)}\langle e^{-2A}\rangle_Y$, and product manifolds satisfy two-sided dual variational bounds (Theorems 3.1–3.2). Warped-harmonic calibration and warped Thom-class comass bounds (Theorems 3.3–3.4) constrain both BPS and non-BPS strings, including sharp bounds on deformed and resolved conifold necks.
- **5D RS1 $\mathrm{AdS}_5$ slice (Sec. 4):** For $SU(2)\to U(1)$ on $S^1/\mathbb{Z}_2$ ($w = e^{-kL} \ll 1$, $k \ll M_W \ll \Lambda_5$), we construct a real-analytic $\mathbb{Z}_2$-equivariant degree-1 boundary map, prove $1 \le c(\beta) \le 41\pi/64$, evaluate the exact $\mathrm{AdS}_5$ Bessel Green's function antiderivatives ($C_{\mathrm{IR}} = C_{\mathrm{UV}} = \frac{1}{2}\ln(2/\pi)$, bulk constant $0$), and establish warped Bogomolnyi lower and variational upper bounds at $r_{\mathrm{core}} = (kw)^{-1}$. Co-scaling fails logarithmically for the IR half-monopole ($\mathcal{R}_W^{\mathrm{IR}} = c(\beta)(1-w^2)/\ln(1/w)$) and exponentially for the UV-pinned half-monopole ($\mathcal{R}_W^{\mathrm{UV}} = c(\beta)(w^{-2}-1)/\ln(1/w)$). The cutoff bound holds against $m_{\mathrm{KK}} \sim kw$, fails against $w M_5$ when $M_W kL \ll g_5^2 M_5^2$ (holds when $\gg$), and fails exponentially against $M_5$ and $M_{\mathrm{Pl}}$.
- **10D GKP and Klebanov–Strassler (Sec. 5):** Using the compensator-corrected GKP $C_4$ metric, we prove $T_{\mathrm{D3}}(P) = 2\pi P_a \kappa_{C_4}^{ab}\bar S_b$ and $\mathcal{R} = 3\mathcal{V}_w/(t\tau_w(D))$ for $h^{1,1}_+ = 1$. On an $\mathrm{AdS}_5 \times T^{1,1}$ slice ($G_3 = 0$), $C_4$ gives $\mathcal{R} = (1-w^2)/(2\ln(1/w))$ (holding against $w M_s$ and $w M_{10}$, failing against $w M_5$ for $1 \ll \ln(1/w) \ll N^{1/3}$, and failing against $M_s$), while $C_2, B_2$ give $\mathcal{R} = 1$ and hold against $M_s$. A warped local $\mathbb{P}^2$ in $X_{18}$ retains co-scaling and holds against $e^{A_0} M_s$ (failing against $M_s$). In KS, the Freed–Witten-free holomorphic divisor $\{w_4 = 0\}$ gives $\tau_w^{\mathrm{th}} = \frac{1}{4}K^2[1 + O(\tau_{\mathrm{UV}}^{-1})]$ and $\mathcal{R} \sim t^2/K^2$ for $\sqrt{g_s M K} \lesssim t \ll K$, and the non-compact GHK $U(1)_B$ mode has $f_{\mathrm{GHK}}^2 = c_{\mathrm{GHK}} e^{2A_0} M_s^2 / (g_s M)^3$ with $c_{\mathrm{GHK}} = 6\sqrt{I(0)}/J_{\mathrm{tot}} \in (0.0995557804988366, 0.0995557804988368)$.
- **Type IIA $B_2$ axions (Sec. 6):** A self-contained Hodge-index proof (Theorem 6.1) covers all three Kähler-cone boundary classes (with $O6$ truncation and six explicit $\mathrm{CY}_3$ examples in Sec. 6.3: GMSV, $X_8$, $X_{12}$, GHMMR, $X_{18}$, and the bicubic $X_{(3,3)}$), showing $\rho_Q(M_s) = O(g_s)$ at $g_s \ll 1$ and correcting one entry in [3], Table 2, row 1 ($\alpha_{\mathrm{ax}} = -1$ instead of $0$). At strong coupling ($g_s \gg 1$) in $\mathcal{N}=2$ Type IIA along single-parameter rays $t_{11} = \mathcal{L}_{11}\tilde t + t_{0,11}\hat t$ ($t_{0,S} \gg 1$, $t_{0,11} \ll 1$, $\mathcal{V}_{11} \gg 1$), Types 1, 2a, and 2b violate the bound against $\Lambda_{\mathrm{QG}} = M_{11}$ (benchmarks: Type 2b $\rho_Q(M_{11}) > 3651$, Type 1 $\rho_Q(M_{11}) > 117$); Type 3b holds against $M_{s,\mathrm{het}}$ across all three Case III rows (excluding multi-parameter rays that shrink a curve inside K3 faster than $t_{0,11}$); and Type 3a holds against $M_s^{\mathrm{IIB}}$ and $M_{10,\mathrm{IIB}}$ for $q \notin \mathcal{M}_L \setminus \mathcal{M}_{\ker}^\perp$ (all curves when $\mathcal{E}_{\ker} = \{0\}$, as on $X_{18}$ and $X_{(3,3)}$), while failing as $\rho_Q(M_s^{\mathrm{IIB}}), \rho_Q(M_{10,\mathrm{IIB}}) \sim t_{0,11}^{-3/4} \to \infty$ for $q \in \mathcal{M}_L \setminus \mathcal{M}_{\ker}^\perp$ (verified on KMV Phase II, $\rho_Q(M_s^{\mathrm{IIB}}) \in (1189, 1190)$, and GHMMR, $\rho_Q(M_s^{\mathrm{IIB}}) \in (1414, 1415)$, at $\mathrm{Im}\,\tau = 1$).
- **Type IIA $C_3$ and $T^6$ (Sec. 7):** Rigid $\mathrm{CY}_3$, LCS ($v_0 \gg g_s$; for $v_0 \ll g_s$, outside $S_{A^0} \gg 1$, tree-level $B_0$ gives $\rho_{B_0}(M_s^{\mathrm{dual}}) = 1$ with S-dual IIB control requiring $u v_0 / g_s \gg 1$), semiclassical conifolds ($S_A \gg 1$, $\mathcal{N}=2$ and $O6$ Slices A and B, where $\mathcal{R}_A \to \infty$ and $\mathcal{R}_B \to 0$), and $T^6$ ($C_1, B_2, C_3, C_5, B_6$) all satisfy $\rho_Q(M_s) = O(1)$ (for $v_0 \gg g_s$ at LCS). Near an Ooguri–Vafa Taub–NUT center ($S_A \lesssim 1$, $e^{-S_B} \ll \delta \ll S_B^{-1}$), $\rho_B(M_s) \simeq (2\delta S_B)^{-1/2} \gg 1$. On $K3 \times T^2$ near an $A_1$ singularity ($g_s \ll 1$, $1 \ll L_2 \ll L_1$, $b = 0$), co-scaling holds for $A = O(\sqrt{\mathcal{V}_{K3}})$ ($\mathcal{R}_Q = 2 + A^2/\mathcal{V}_{K3}$) while both $\rho_Q(M_s)$ and $\rho_{P,Q}(M_s)$ diverge in $g_s/L_1 \ll A \ll g_s/L_2$ (benchmark: $\rho_Q(M_s) > 1414$, $\rho_{P,Q}(M_s) > 707$).

Open regimes justifying `partial result` (non-GKP warped backgrounds, global backreacted multi-throat KS embeddings and the compact D3 tadpole cap, global existence for the nonlinear 5D $\mathrm{AdS}_5$ $SU(2)$ YMH PDE, fluxed/massive Type IIA, $g_s \gg 1$ $\mathcal{N}=1$ $O6$ orientifolds, non-conifold/non-LCS degenerations, substringy $g_s \ll 1$ $B_2$, explicit SLag and conifold-neck existence, large-$h^{1,1}$/large-$\lvert Q\rvert$ prefactors, and SUSY-breaking embeddings of the $\mathcal{N}=2$ and $\mathcal{N}=4$ cutoff-violating windows) are listed in `proof.md`, Section 8.

## Files

| File | Description |
|---|---|
| `README.md` | Overview, method, key sources, and offline reproduction commands |
| `proof.md` | Complete derivations, theorems, master table, scope, and 26 references |
| `verify.py` | Standalone offline verification script (6,999 certified checks) |
| `check_output.txt` | Exact stdout captured from `verify.py` (14 lines, 1,093 bytes) |
| `log.md` | Chronological UTC work log (prior-art checks, derivations, fixes, replays) |
| `issue_draft.md` | Submission issue draft with placeholders and unchecked consent boxes |

## Method and Verification

All derivations in `proof.md` are analytic and rely on no unrefereed preprint (references [3, 6, 7, 8] are cited strictly for context, attribution, and comparison). The script `verify.py` uses only the Python standard library (`fractions`, `sys`), `sympy`, and `python-flint` (`arb`, `acb`, `arb_series`, `ctx`), with zero user-level uncertified floating-point arithmetic, zero `assert` statements, and a strict `require()` helper checking `type(cond) is bool` and raising `RuntimeError`. (Note that `sympy` may perform internal symbolic heuristics and `python-flint` performs rigorously bounded arbitrary-precision ball arithmetic.) The KS/GHK integrals $I(0)$, $J_0$, $J_1$, $J_2$ (both directly and via $J_2 = \frac{3}{2}J_0 - 3 J_1$), $J_{\mathrm{tot}}$, and $c_{\mathrm{GHK}}$ are certified at 130-bit precision by marching degree-30 Taylor expansions from $\tau = 70$ to $0$ with analytic tail bounds and Cauchy-integral remainder bounds verified via the harmonic minimum principle on 16 boundary arcs per subinterval.

## Key Sources

Full bibliographic metadata and DOIs for all 26 references (all opened via arXiv TeX sources, not publisher PDFs; Crossref `filter=updates:` returned 0 for all 22 published DOIs on 2026-12-23) appear in `proof.md`, Section 9. Primary sources include:

- [1] M. Reece, JHEP 07 (2025) 130 — https://arxiv.org/abs/2406.08543v2
- [2] J. N. Benabou, Q. Bonnefoy, M. Buschmann, S. Kumar, and B. R. Safdi, Phys. Rev. D 110 (2024) 035021 — https://arxiv.org/abs/2312.08425v1
- [3] M. Reece, T. Rudelius, and C. Tudball (2026, unrefereed) — https://arxiv.org/abs/2606.21650v1
- [4] R. Petrossian-Byrne and G. Villadoro, JHEP 12 (2026) 164 — https://arxiv.org/abs/2606.15957v1
- [5] M. Reece, T. Rudelius, and C. Tudball, JHEP 09 (2025) 146 — https://arxiv.org/abs/2505.22713v2
- [14] S. B. Giddings, S. Kachru, and J. Polchinski, Phys. Rev. D 66 (2002) 106006 — https://arxiv.org/abs/hep-th/0105097v2
- [15] I. R. Klebanov and M. J. Strassler, JHEP 08 (2000) 052 — https://arxiv.org/abs/hep-th/0007191v4
- [16] S. S. Gubser, C. P. Herzog, and I. R. Klebanov, JHEP 09 (2004) 036 — https://arxiv.org/abs/hep-th/0405282v5
- [19] L. Martucci, JHEP 01 (2017) 056 — https://arxiv.org/abs/1610.02403v2
- [21] T. W. Grimm and J. Louis, Nucl. Phys. B 718 (2005) 153–202 — https://arxiv.org/abs/hep-th/0412277v2
- [22] S. Lanza, F. Marchesano, L. Martucci, and I. Valenzuela, JHEP 09 (2021) 197 — https://arxiv.org/abs/2104.05726v3

## Reproduction

Tested offline with Python 3.13.18, `sympy` 1.14.0, and `python-flint` 0.9.0 (syntax parses under Python 3.10+; the `-P` flag below requires Python 3.11+). Copy `verify.py` into an empty directory and run (single thread, about 45–100 s and under 100 MB peak RSS):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

To confirm independence from optimization mode and hash randomization (note that `-I` ignores `PYTHONHASHSEED`, so `-B -s -P -O` is used for the seeded runs):

```bash
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four runs produce empty stderr and stdout byte-identical to `check_output.txt` on the tested versions (line 1 of `check_output.txt` embeds the Python 3.13.18 / `sympy` 1.14.0 / `python-flint` 0.9.0 version string), ending with `ALL PASSED: 6999 certified checks.`
