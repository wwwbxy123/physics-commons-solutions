# PC-11983 — Direct D1–D5 state count for a supersymmetric black lens beyond unit dipole

- **Problem:** PC-11983 (`PC-011983`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-11983
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`, no milestones).

## Summary of Results and Scope

This package analyzes the two-center Kunduri–Lucietti (KL) supersymmetric $L(2,1) = S^3/\mathbb{Z}_2$ black-lens family in classical two-derivative 5D ungauged $U(1)^3$ supergravity, uplifted to type IIB on $S^1 \times T^4$ at the zero-$B$-field $U(1)^3$ locus and decoupled to $\mathrm{AdS}_3 \times S^3 \times T^4$ (no higher-derivative, $\alpha'$, or string-loop corrections), for $|n_{\mathrm{KK}}| \neq 1$. It does **not** prove a complete, protected, strong-coupling microscopic state count for all regular $|n_{\mathrm{KK}}| \neq 1$ lenses.

1. **Bulk geometry, dipoles, competitors, covers, and saddle action (Theorems 1–5, Proposition 6):**
   - For $a > 0$ and $\lambda_1, \lambda_2, \lambda_3 \ge 0$ not all zero: $n_{\mathrm{KK}} = 0$ is excluded ($k := |n_{\mathrm{KK}}| \ge 2$); $q_3 = n_{\mathrm{KK}} R_z$ ($n_{\mathrm{KK}} \in \mathbb{Z}$); $\ell_i < -a\lambda_i$ is redundant given $\ell_i < 0$, $h_i > 0$, $2\alpha^3 > \beta^2$; sharp bounds $0 < d_{\mathrm{BL}} < 1/4$, $d_{\mathrm{BMPV}} - d_{\mathrm{BL}} > -1/4$, and $-1/4 < d_{\mathrm{BMPV}} < 27/32$; CFT window $0 < |J_L| < N$ (for $k \ge 2$), $|J_L| - 2 N_p - |J_R| > 0$, and $h_{\mathrm{NS}} > 0$ (Theorem 1).
   - Global stable causality $g_5^{tt} < 0$ and $g_{10}^{tt} < 0$ (string and Einstein frames) on the entire DOC $r > 0$ for all $a > 0$ and all $\lambda_1, \lambda_2, \lambda_3 \ge 0$ not all zero, including $r_1 = 0$, $H = 0$, and $I_\pm, I_D$ (for the 10D uplift, with $q_3 = n_{\mathrm{KK}} R_z$, $n_{\mathrm{KK}} \in \mathbb{Z}$, for a smooth $S^1$ bundle across $r \ge 0$, or $2 q_3 / R_z \in \mathbb{Z}$ on $r > 0$ alone); also notes the two printed minus signs on the $M$ cross terms in `1605.01545v2` eq. (A54) (Theorem 2).
   - Exact divisor-pair bijection $u_1 u_5 = U(n_{\mathrm{KK}})$ at fixed conserved charges, AM–GM bound saturated iff $n_1/N_1 = n_5/N_5$ (requiring $\gcd(N_1, N_5) \ge 2k + 1$), and unique reconstruction of $(n_1, n_5, n_{\mathrm{KK}})$ from two $O(R_{\mathrm{inv}}^{-2}) c_{\mathrm{inv}}$ Killing-scalar coefficients of $e^{2\Phi}$ and $g_{10}(\partial_\psi, \partial_\psi)$ (Theorem 3).
   - Overlap bound $k'/k < 2\sqrt{2}$ (only $k = 2$ overlaps $k = 1$), reversible-ordering integer families for $\mathrm{BL}(2)$ vs. $\mathrm{BL}(1)$ and $\mathrm{BL}(k)$ vs. $\mathrm{BR}(2k)$, and symmetric ($L \ge 1$) and coprime ($L \ge 3$) polar families for every $k \ge 2$ excluding single-center BMPV, KL lenses with $n_{\mathrm{KK}}' \neq k$, decoupled two-center three-charge black rings, and decoupled two-center BMPV plus KK-dipole two-charge D1–D5 round supertubes (not excluding $\ge 3$-center, $L(p,1)$ with $p \ge 3$, general fluxed-center two-center solutions, or other $(n_1, n_5)$ pairs at the same $n_{\mathrm{KK}} = k$) (Theorem 4).
   - Global $GL(2,\mathbb{Z})$ obstruction for $k \ge 2$, smooth free $\mathbb{Z}_k$ cover to a black ring ($S_{\mathrm{BH}} = S_{\mathrm{BR}}^{\mathrm{cov}}/k$), smooth free $\mathbb{Z}_{2k}$ cover to a 6D-smooth BMPV plus unit-dipole supertube ($\hat S_{\mathrm{BMPV}} = 2k S_{\mathrm{BH}}$), and no-cover $SL(2,\mathbb{Z})$ map to an integer pure D4–D2–D0 MSW center with $c_L^{\mathrm{MSW}} = 12 x_1 x_5 = c_{\mathrm{IR}}$ (Theorem 5; 8-harmonic-function 6D-diffeomorphism rule for $F^{(3)}$ cited to `1605.01545v2` and `0803.1203v1`, without an explicit $F^{(3)}$ component check).
   - IR-Cardy rewriting, fractional spectral-flow identity, exact Legendre transform of the classical two-derivative decoupled CRT action (`2608.25438v3` eq. (B.13) at $p_1 = -1, q_1^I = 2 n_I, N = N_1 N_5$, $p, q^I \in \mathbb{Z}$, $\gcd(n, p \pm 1) = 1$ (Euclidean horizon $L(2n, 1 - 2 p w_0^2)$ for $n \ge 2$), without one-loop/zero-mode factors), $\mathrm{Im}(\tau^*) < 0$ exit on a nonempty open regular subset, and explicit $n_{\mathrm{KK}} = 2$ entry-point family saddle ($S_{\mathrm{ind}} = 20\pi L^2 + 500\pi i L^2$ at $\tau^* = -2 + 24 i, z^* = -7 i$) (Proposition 6).

2. **Exact $\mathrm{Sym}^N(T^4)$ modified-index and free-orbifold counts (Lemma 7, Theorems 8–10):**
   - Standing hypotheses: generic $T^4$ moduli ($p_R = 0 \implies p_L = 0$) and zero total $T^4$ Narain charge; $\mathrm{Sym}^{N_1 N_5}(T^4)$ identifies with the D1–D5 CFT for $\gcd(N_1, N_5) = 1$ (for $\gcd > 1$, the $V_{N_1} V_{N_5}$ formula is also bounded strictly as an arithmetic ansatz).
   - Explicit all-$k$ bounds on $p_6(k)$ and $|\hat c(D)|$ (Lemma 7); exact $E_2(\mathrm{Sym}^N(T^4))$, failure of $S$-modularity for every $N \ge 2$ and every weight/index/multiplier, uniform-in-$N$ upper bound (with $\log 0 = -\infty$) contradicting the $\tau_{\mathrm{IR}} \to 0$ pole of $\mathrm{Re}(-I_{\mathrm{BL}})$, exact coefficient bounds, explicit coprime infinite families for every $k \ge 2$ in polar ($C_{E_2} = 0$ for $m = kL \ge 5$, and in Theorem 4(b) when $\gcd(L, 2k) = 1$; not all coprime polar lenses vanish, as $(9, 10)$ has $C_{E_2} = 6$), enigmatic ($0 < D_{\mathrm{BMPV}} < D_{\mathrm{BL}}$), subdominant, and $\mathrm{Im}(\tau^*) < 0$ regimes, $n_{\mathrm{KK}} = 2$ entry-point vanishing ($C_{E_2} = C_{\mathrm{MMS}} = 0$ for all $L \ge 1$), and exact $\mathrm{Sym}^N(K3)$ polar $q$-series contrast (Theorem 8).
   - At the free orbifold point ($\tilde L_0 = c/24$): explicit $J_R$-resolved and $m$-twisted two-sided bounds on $\Omega_{\mathrm{orb}}^{(m)}$, with $D_{\mathrm{en}}^{(1)} > D_{\mathrm{en}}^{(k)} > 2 D_{\mathrm{BL}}$ and $D_{\mathrm{en}}^{(1)} > 9 D_{\mathrm{BL}}$ ($S_{\mathrm{BH}} < \frac{1}{3} \cdot 2\pi\sqrt{D_{\mathrm{en}}^{(1)}}$) for all $k \ge 2$, and $D_{\mathrm{en}}^{(2k)} > D_{\mathrm{BL}}$ with $\sup D_{\mathrm{BL}}/D_{\mathrm{en}}^{(2k)} = 1$ (Theorem 9).
   - Explicit IR-core plus 4-species frozen-halo subsector $\mathcal{H}_{\mathrm{lens}}$ with $\log \dim \mathcal{H}_{\mathrm{lens}} = S_{\mathrm{BH}} + O(\log D_{\mathrm{BL}})$, exact existence criterion $m_0 \ge 0$ (strictly positive for all $k \ge 2$, failing on an open subset of $k = 1$), $E_2 = 0$ on its right-moving completion, and exponential unfrozen-halo degeneracy (Theorem 10).

3. **Conditional strong-coupling matching and obstructions (Proposition 11):**
   - Strictly conditional reduction of $\log \Omega_{\mathrm{lens}} = S_{\mathrm{BH}}(1 + o(1))$ to the unproved hypotheses (H1) (4D two-center/MSW factorization), (H2) (mixed Coulomb–Higgs / $\mathbb{Z}_{2k}$-cover reduction), or (H3) (selective non-lifting of $\mathcal{H}_{\mathrm{lens}}$ at the zero-$B$-field locus for $\gcd(N_1, N_5) = 1$), plus a summary of $E_2$/$B_{14}$ cancellation, generic-moduli lifting, and the resolved elliptic genus caveat.

## Files

- `README.md` — this overview, scope, and reproduction instructions.
- `proof.md` — complete, self-contained proof, per-theorem prior-art comparison table (Section 1.3), and 24-entry bibliography (Section 8.2).
- `verify.py` — standalone offline exact/certified verifier (zero floating-point literals, zero `float()` calls, zero `assert` statements).
- `check_output.txt` — exact stdout captured from running `verify.py` (`12442` checks, 0 errors, 0 B stderr).
- `log.md` — timestamped UTC work log of searches, refuted hypotheses, derivations, and verification runs.
- `issue_draft.md` — draft Physics Commons solution issue with submission placeholders and unchecked consent boxes.

## Offline Reproduction

`verify.py` imports only `__future__`, `fractions`, `sys` (Python standard library), `sympy` (which uses `mpmath`), and `flint` (`python-flint`). Tested with Python 3.13.18, SymPy 1.14.0, mpmath 1.3.0, and python-flint 0.9.0 (no network access, no external data files).

From a clean directory containing `verify.py`:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py
```

(If `python3` with `sympy` and `python-flint` resides in a virtual environment, invoke that interpreter directly in place of `python3`.) The output should match `check_output.txt` byte-for-byte with empty stderr.

## Sources

See `proof.md` Section 8.2 (and `issue_draft.md` `Sources used:`) for the full list of 24 directly opened sources: 22 refereed papers (primary sources include Kunduri–Lucietti `arXiv:1605.01545v2`, Cassani–Ruipérez–Turetta `arXiv:2608.25438v3` and `arXiv:2507.12650v2`, DMVV `arXiv:hep-th/9608096v2`, and Bena et al. `arXiv:1108.0411v3`) and 2 unrefereed preprints (`arXiv:hep-th/9903163v2`, `arXiv:2609.35688v1`, neither used as a premise).
