# PC-13063: Partial Results on Color–Kinematics Duality and Double Copy for Higher-Genus String Amplitudes

- **Problem:** PC-13063 (`PC-013063`), *Color–kinematics duality for higher-genus string amplitudes* (https://openrsi.foundation/openrsi-physics/#commons/p/PC-13063)
- **Claim:** `partial result` (no official checking program; no milestones)

## Summary of Results and Scope

All statements, exact hypotheses, and a per-theorem prior-art comparison table appear in `proof.md`. The full conjecture at arbitrary $(g, n)$ is **not** resolved; open parts are listed in `proof.md` Sections 1.2 and 6.

1. **Monodromy obstruction and twisted (co)homology (`proof.md` Section 2, Theorems 1–2):**
   - For $g \ge 1$, $m \ge 2$, and finite $F \subset \Sigma_g$, any rank-$r$ complex local system on $\operatorname{Conf}_m(\Sigma_g \setminus F)$ with scalar diagonal-meridian monodromy $e^{2\pi i s_{ij}} I_r$ (or determinant $e^{2\pi i r s_{ij}}$) satisfies $r s_{ij} \in \mathbb{Z}$; thus $s_{ij} \notin \mathbb{Q}$ excludes all finite-rank local systems. Chiral splitting instead yields a flat representation of the Heisenberg–Weyl algebra $\mathcal{A}_{g,n}(S)$ on $\mathcal{S}_{\mathrm{ent}}(\mathbb{C}^{gD})$ with an invariant bilinear pairing. For rational symmetric $S$ with $S\mathbf{1} = 0$, every finite-dimensional irreducible module has dimension $d(S)^g = [\mathbb{Z}^n : \Lambda_S]^g$; for massless $n = 4$ with $s_{12} = a/q$, $s_{13} = b/q$, $s_{14} = c/q = -(a+b)/q$, $q \in \mathbb{Z}_{\ge 1}$, $\gcd(a, b, q) = 1$, $d(S) = q^3 / \gcd(2abc, q)$.
   - For $g \ge 2, n \ge 2$, the $A$-cut surface $\Sigma_g^{\mathrm{cut}}$ exhibits middle-degree concentration $\dim H^n = (2g+n-3)!/(2g-3)!$ at $s = 0$ (under $\sum_{i \in B} a_{i,I} \notin \mathbb{Z}$ for $\emptyset \ne B \subsetneq [n]$) and outside a proper complex-analytic subset of the massless exponent space (versus $H^{n-1} \cong H^n \cong \mathbb{C}^{(n-1)!}$ at $g = 1$). On closed $\Sigma_g$ at $s = 0$, $\dim H^{n+1} = (n-1)!$, $\dim H^n = (2g+n-3)!/(2g-3)! + (n-1)!$, and $\dim \operatorname{im}(H_c^2 \to H^2) = (2g-2)^2 - 1$ at $n = 2$. At nonzero massless $s_{ij}$ ($g \ge 1$; $n = 4$ with $s_{12} \notin \mathbb{Z}$; $n \ge 5$ on the positive-planar non-integer subset and outside a proper analytic subset), for every pair of nonzero representations with a right-separating invariant bilinear pairing, $H_n \to H_n^{\mathrm{lf}}$ is non-injective with explicit rank lower bound $\sum_{I=1}^g (\operatorname{rank}(1 - \rho(T_{n,I})) + \operatorname{rank}(1 - \rho(U_{n,I})))$.

2. **Exact finite-$\alpha'$ Heisenberg–Weyl KLT factorization at fixed $\Omega$ (Section 3, Lemmas 3 and 3.1, Theorem 4, Corollaries 4.1 and 4.3, Proposition 4.2):**
   - For $g \ge 1, n \ge 1$, fixed $\Sigma_g$ (period matrix $\Omega$), Euclidean loop momenta $\ell_I \in \mathbb{R}^D$, complexified massless momenta in $\operatorname{Re} s_J > -(|J| - 1)$ ($2 \le |J| \le n$), and holomorphic homology-invariant chiral forms $\varphi, \tilde\varphi$ (polynomial in $\ell$), the integral over $\Sigma_g^n \times \mathbb{R}^{gD}$ factors exactly via an $\Omega$-independent, denominator-free kernel in $\mathbb{Z}[\mathcal{H}_{g,n}(S)]$ into $N_{g,n} = (2g+n-1)!/(2g-1)!$ ordered-simplex integrals on the canonical rose $R_{2g}$.
   - Applies directly to the genus-2 four-point Type II superstring form $Y_S$ ($N_{2,4} = 840$, $\operatorname{Re} s_{12}, \operatorname{Re} s_{13}, \operatorname{Re} s_{14} > -1$), recovering $\int_{\Sigma_2^4} Y_S \wedge \overline{Y_S} = 32(s^2 + t^2 + u^2)(\det Y)^2$ (with $s, t, u$ unconjugated in $\overline{Y_S}$) and excluding $\Omega$-independent bilinear pairings of full $B$-cycle-only periods at $\kappa = 0$ for $s^2 + t^2 + u^2 \ne 0$ (degree $8$ vs. $4$).
   - Extends to single-simple-pole meromorphic correlators ($g \ge 1, n \ge 2$, including the pure-spinor-bracketed genus-2 five-point $\langle K_{(5)} \rangle_0$, $N_{2,5} = 6720$) only at fixed massless corner-anchored regulator $0 < \operatorname{Re}\varepsilon < \frac{1}{2n}$, $|\operatorname{Re} s_{ij}^{\mathrm{phys}}| < \frac{1}{2}\operatorname{Re}\varepsilon$; the $\varepsilon \to 0$ limit remains open.
   - Specializing to a single integrated puncture recovers $K_{2g} = H_{2g}^{-1}$ ($\det K_{2g} = 1$ for all $g \ge 1$; unregularized integral identity for $s_{12}, s_{1 A_I}, s_{1 B_I} \in \mathbb{R}$ and $0 < |s_{12}| < 1$) and certifies exact printed discrepancies in Pokraka–Ren–Rodriguez, JHEP 12 (2026) 032: eqs. (4.28)–(4.31) ($I \ne J$), (7.7) entries $(3,2)$ and $(4,4)$, (7.8) entries $(2,2)$ and $(4,1)$, and the index transposition between (5.25) and (7.9).

3. **Entry point: genus-2 four-point superstring monodromy (Section 4, Proposition 5):**
   - Proves the exact finite-modulus Schottky-double half-period $\frac{1}{2}\delta_{IJ}$ and, under the standard theta-graph tropical asymptotics, derives the individual bulk-contour contact-term coefficients $(+C_1/2, -C_2/2)$ at the shared vertex $P_3$ (ratios $1:0$, $0:1$, $s:u$ for $Y_S$) with exact cancellation at fixed $(\ell_1, \ell_2)$ and loop-momentum shifts $(\ell_1 + k_1, \ell_2)$ and $(\ell_1 + k_1, \ell_2 + k_1)$.

4. **Internal-edge BCJ gap, conditional $\overline{\mathcal{M}}_{g,n}$ resolution, and obstructions (Section 5, Theorems 6–7):**
   - Proves spine block-diagonality of $J_{\mathrm{fix}}$, the lower bound $\dim_{\mathbb{Q}}(J_{\mathrm{full}}/J_{\mathrm{fix}}) \ge (g - 1)(n - 2)!$ ($g, n \ge 2$, sharp at $(2,2)$ and $(2,3)$), and exact $\mathbb{Q}$-certified AS/IHX and degree-1 rank tables at $g = 2, 3$ (cross-checked against 0D $\phi^3$ Wick sums; no-triangle gaps $0$ at $(2,4), (2,5)$, $10$ at $(2,6)$, and $3$ in degree $0$ / $9$ in affine degree $1$ at $(3,4)$).
   - **Conditional reduction (Theorem 7(a)):** assuming an $\alpha'$-independent chiral $(3g-3+n, 0)$-form on $\overline{\mathcal{M}}_{g,n}$ ($g \ge 2, n \ge 0$) obeying (H1) logarithmic poles, (H2) $A$-cycle, Dehn-twist, and $B$-cycle homology-shift invariance, and (H3) odd $\mathrm{GL}(g, \mathbb{Z})$ parity $\det U$ (matched by weight $-D/2$ iff $D \equiv 2 \pmod 4$), iterated Poincaré residues satisfy AS and all BCJ Jacobi identities (including bare-spine moves). Proves an exact $8$-term Parke–Taylor identity for $J^{(3)}$ on $\mathcal{M}_{0,6}$ ($0$ on all $73$ non-$K_4$ trees; $16$ with $+1$ and $16$ with $-1$ on $K_4$ trees, reflecting even weight $-4$).
   - **Obstructions (Theorem 7(b)):** certifies $\Psi_{10} = -2^{14}\pi^2 \Omega_{12}^2 \eta(\tau_1)^{24}\eta(\tau_2)^{24} + O(\Omega_{12}^4)$ (noting $\eta^{12}$ in D'Hoker–Phong eq. (D.20)), a persistent nonzero separating double pole in the $q_1^0 q_2^0$ coefficient of $W_{(F^2 F^2)}^{\mathrm{HE}} / (\eta(\tau_1)^{24}\eta(\tau_2)^{24})$, $\alpha'$-dependent IBP on $\overline{\mathcal{M}}_{0,4}$, and the nonzero weight-$(-5)$ cusp form $\Psi_{10}\prod_{r=1}^{12}\Delta(z_{2r-1}, z_{2r})\, d^3\Omega \in \ker(\operatorname{Res})$ at $g = 2, n = 24$ (minimality of $n = 24$ not claimed).

## Method and Files

- `proof.md` — Complete proofs, exact scope, per-theorem prior-art comparison table, and 28 directly opened references (26 published with Crossref `filter=updates:` = 0; 2 unrefereed preprints cited for context only, never used as premises).
- `verify.py` — Standalone offline verification script (8 sections `[S1]`–`[S8]`) using exact integer/rational/symbolic/finite-field arithmetic (`int`, `fractions.Fraction`, `sympy`, `python-flint` `fmpz`/`fmpq`/`fmpz_mpoly`/`nmod_mat`) and certified ball arithmetic (`flint.arb`, `flint.acb`, `flint.acb_poly`). Contains zero floating-point literals, zero `float()` calls, and zero `assert` statements (strict `require()` raising `RuntimeError`).
- `check_output.txt` — Exact stdout captured from `verify.py` (byte-identical across four clean-directory single-threaded replays with empty stderr).
- `log.md` — UTC-timestamped research, prior-art, and verification log.
- `issue_draft.md` — Draft submission issue (with identity/materials/tools/trajectory placeholders and unchecked consent boxes).
- `README.md` — This file.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), SymPy 1.14.0 (with mpmath 1.3.0), and python-flint 0.9.0. Run offline from the directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Compare stdout directly against `check_output.txt`.

## Key Sources

Full bibliographic entries with DOIs and arXiv versions are in `proof.md` (References [1]–[28]) and `issue_draft.md`. Primary anchors include Pokraka–Ren–Rodriguez (JHEP 12 (2026) 032, arXiv:2509.01598v1), Casali–Mizera–Tourkine (JHEP 03 (2021) 048, arXiv:2005.05329v2; JHEP 12 (2019) 087, arXiv:1910.08514v2), Geyer–Guo–Monteiro–Ren (JHEP 03 (2025) 017, arXiv:2410.19663v2), Monteiro–Ren (JHEP 01 (2026) 057, arXiv:2510.02455v1), Bern–Carrasco–Johansson (PRL 105 (2010) 061602, arXiv:1004.0476v2), D'Hoker–Phong (Nucl. Phys. B 715 (2005) 3–90, arXiv:hep-th/0501197v1), D'Hoker–Mafra–Pioline–Schlotterer (JHEP 08 (2020) 135, arXiv:2006.05270v2), Geyer–Monteiro–Stark-Muchão (PRL 127 (2021) 211603, arXiv:2106.03968v3), and Donagi–Witten (Proc. Symp. Pure Math. 90 (2015) 19–71, arXiv:1304.7798v2).
