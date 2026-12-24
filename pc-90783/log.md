# Research and Verification Log (PC-90783 / `#5786`)

## 2026-12-24 10:05-10:33 UTC — Problem Analysis, Literature Intake, and Dead Ends

- Read the exact problem statement for `#5786` (soft quadratic confinement 2DOCP on $(\mathbb{R}^2)^N$, $\nu_N(R) = N(D_R) - R^2$, $\liminf_{N\to\infty}$ / $\limsup_{N\to\infty}$ taken before $R \to \infty$, piecewise-linear JLM exponent $\varphi(\alpha)$, Milestones 1-3).
- Downloaded and read primary arXiv TeX sources directly:
  - `arXiv:1902.03719` (Br\"and\'en-Huh, *Lorentzian polynomials*): read Section 2 (Definitions 2.1, 2.6, Theorems 2.16, 2.25, 2.30, Proposition 2.33) and Section 3 (Theorem 3.22, Proposition 3.25).
  - `arXiv:1906.09848v3` (Armstrong-Serfaty, *Local laws and rigidity for Coulomb gases at any temperature*): read Section 1 (Theorem 1), Section 2 (Lemma 2.1), Section 3 (Lemma 3.7, Proposition 3.8, Corollary 3.9, with Definition 3.1 sharing the section counter), and Appendix B (Lemma B.2).
  - `arXiv:2003.11704` (Serfaty, *Gaussian fluctuations and free energy expansion for Coulomb gases at any temperature*): read Sections 1-2 (Eq. (2.8), Theorem 1, Corollary 2.1, Theorem 3), Section 3 (Lemma 3.3, Proposition 3.7), Section 4 (Lemma 4.1, Proposition 4.2, Remark 4.3), Section 7, and Section 8 (proof of Proposition 4.2).
  - `arXiv:2104.05109v4` (Lebl\'e, *The 2DOCP is hyperuniform*): read Sections 1-4, 7, 11, 12.
  - `arXiv:2210.05902v2` (Thoma, *Overcrowding and separation estimates for the Coulomb gas*): read Section 1 (Theorems 1-5).
  - `arXiv:2403.03603v2` (Nishry-Yakir, *Large charge fluctuations in the hierarchical Coulomb gas*): read Sections 4-6.
  - `arXiv:2410.04958` (Lebl\'e, *DLR equations, number-rigidity and translation-invariance for infinite-volume limit points of the 2DOCP*): read Section 1 (Theorems 0-3, hard vs. soft confinement) and Section 8 (localized translations and proof of Theorem 3).
  - `arXiv:2606.22940v3` (Lachi\`eze-Rey, *From smooth to discontinuous kernels: a variance transfer principle for hyperuniform processes*): read Sections 2 and 4 (Theorems 4.1 and 4.2).
  - `arXiv:2611.17174v1` (Boursier-Lebl\'e, *Existence of a fluid phase for the two-dimensional one-component plasma*): read Sections 1-5 (Proposition 2.4, Proposition 5.1, Sections 5.3-5.6) and Appendices A.3, B.3, B.9.

### Dead Ends Recorded

1. **Dead End 1 (Direct Lebl\'e `prop:CI` at scale $M = R^\varepsilon$ on $\frac{1}{2} < \alpha < 1$):** The extensive perimeter error term $R^{1 - c\varepsilon}$ swamps the sub-extensive JLM rate $R^{2\alpha - 1}$ when $\alpha$ is close to $\frac{1}{2}$. Abandoned.
2. **Dead End 2 (Smooth tilted H\"ormander alone on width-$\delta$ radial cutoff $\chi_\delta$ for $\frac{1}{2} < \alpha < 1$):** Keeping the deterministic mean bias $O(R\delta) \ll R^\alpha$ forces $\delta \ll 1$, which makes $\|\nabla\chi_\delta\|_{L^2}^2 \sim R/\delta$ and $\|\Delta\chi_\delta\|_\infty \sim \delta^{-2}$, producing only the sub-optimal exponent $3\alpha - 2 < 2\alpha - 1$. Resolved by splitting $N(D_R)$ into a width-$1$ smooth radial statistic $\chi_1$ plus a discontinuous boundary statistic $\psi_1$ handled via Lorentzian sub-Poissonian bounds.
3. **Dead End 3 (Naive Piola transform with $\eta \to 0$ for the radial lower bound):** A non-conformal radial diffeomorphism distorts circular smearing shells into ellipses, generating an apparent divergent self-energy shift $\propto \log(1/\eta)$ if sent to $0$ inside the Dirichlet integral. Resolved by applying Serfaty's renormalized transport expansion (`arXiv:2003.11704`, Proposition 4.2) to $\mathcal{F}_N(T_\pm x, (T_\pm)_\#\mu_{\theta,N}')$ while isolating the exact radial background self-energy and 1D Jensen-formula cross term.
4. **Dead End 4 (Factoring $V_N^2$ at $\beta = 4$ for H\"ormander):** $V_N^2$ is symmetric of degree $2 d_N$, so the kernel of $\bar\partial$ on symmetric functions of character $2 d_N$ has dimension growing rapidly with $N$ rather than $1$. Also expanding $V_N^m$ at $\beta = 2m$ reduces radial coordinates to a mixture of independent Gamma variables, but smooth MGF control on $D_R$ still lacks a sub-extensive error bound at $\beta > 2$. Abandoned.
5. **Dead End 5 (Combes-Thomas on non-translation-invariant tilted measures $\mathbb{P}_t$):** Finite-$N$ rotational-character Combes-Thomas requires centering rotations at the origin, so it cannot separate nearby boxes at the same radius $|z| = R$ under tilted $\mathbb{P}_t$. Completely bypassed by the Lorentzian sub-Poissonian MGF inequality.
6. **Dead End 6 (Direct logarithmic-cutoff flow for soft-confinement translation invariance at all $\beta > 0$):** In Serfaty's second-variation bound (`arXiv:2003.11704`, Proposition 4.2), the $\log L_k$ factor on dyadic annulus $A_k$ makes $\sum_{k=1}^K k/K^2 = O(1)$ instead of $o(1)$. For $0 < \beta \le 2$, replaced by the exact soft-to-hard confinement bridge (Lemma 3.3) via the smooth convex barrier $\phi_{\mathrm{wall}}(u) = u_+^4/(1+u_+^2)$ and finite-volume Combes-Thomas decay (`arXiv:2611.17174v1`, Section 5).
7. **Dead End 7 (Whitney-tiling H\"older upper bound for disks at $\beta > 2$, $\frac{4}{3} < \alpha \le 2$):** H\"older's inequality over $K_0 = O(R^{2-\alpha})$ perimeter squares loses a factor of $K_0$ in the exponential rate. Kept Theorem 2(b) strictly to $\alpha > 2$ via a single enclosing square $Q_R = [-R, R]^2$ (zero loss).

## 2026-12-24 10:33-11:06 UTC — Breakthroughs, Verification, and Audits

- **Key breakthroughs verified:**
  1. For every $d \ge 1$, $N \ge 2$, and $0 < \beta \le 2$, the multiaffine partition polynomial $P_{N,\beta}(w)$ is Lorentzian (from self-contained Schoenberg CND + Br\"and\'en-Huh `arXiv:1902.03719`), giving the continuum variance inequality $\operatorname{Var}(X(f)) + \frac{1}{N}(\mathbb{E}[X(f)])^2 \le \mathbb{E}[\sum f^2]$ and sub-Poissonian MGF bounds for arbitrary measurable potentials and bounded measurable observables.
  2. Exact 4-point collinear counterexample $y = (0,1,2,3)$, $N = 2$, $w = (1,1,1,1)$, $f = (1, -(2^\beta-1), 2^\beta-1, -1)$ proves the sharp threshold at $\beta = 2$: $\operatorname{Var}(X(f)) - \mathbb{E}[\sum f^2] = 2((2^\beta-1)^2 - 3^\beta)/P_{2,\beta}(1,1,1,1) > 0$ for every $\beta > 2$. (Verifier Check 2 caught and corrected an initial missing factor of $2$ in the closed-form excess.)
  3. Smooth-regularized shifted weight $\Phi_\epsilon$ with $\log(|z_j-z_k|^2 + \epsilon^2)$ gives a self-contained Bochner-H\"ormander tilted spectral gap directly on $\mathbb{C}^N$ without singular-weight black boxes or hard walls.
  4. Simultaneous isotropic averaging via Newton's shell theorem and Corollary 2.3 yields $\log\mathbb{E}[\exp(\frac{\beta}{4}\sum_a N(B_a)^2)] \le 500\beta m r^4 + \frac{1}{20}\mathbb{E}[N(\Omega)]$, resolving both the $1 < \alpha \le 2$ Donsker-Varadhan annulus MGF input and the $\alpha > 2$ upper bound.
  5. Soft-to-hard confinement bridge (Lemma 3.3) closes the hard-edge vs. soft-edge mismatch between `arXiv:2410.04958` / `arXiv:2611.17174v1` and `#5786` for all $0 < \beta \le 2$.
  6. Symmetrized radial pushforward (Theorem 5.2) and direct radial contraction with single inscribed square and complex multipole expansion (Theorem 5.3) establish the JLM lower bound on all $\alpha > \frac{1}{2}$ for $0 < \beta \le 2$ and on all $\alpha \ge 1$ for every $\beta > 0$.

- **Verifier (`verify.py`) development and audit:**
  - Built 80-digit `flint.arb` / `fractions.Fraction` verifier covering Checks 1-7 (splines and convex wall barrier; Schoenberg $C_\beta$, 64 Lorentzian Hessians across $N=2,3,4$ and $\beta \in \{\frac{1}{2},1,\frac{3}{2},2\}$, sharp 4-point counterexample for $\beta > 2$; Regime 1 explicit constant $c_1(\beta) = \beta/640$; Regime 2 simultaneous isotropic averaging `< 500`, 67-family chord separation `> 42*delta`, integrating factor `< 6/5`, and explicit Chernoff branch constants; soft-to-hard lattice packing and exponents; KL lower bound, inscribed square, and multipole series `< 33`; exact rational JLM exponent continuity and scaling inequalities).
  - Caught exact rank-4 zero eigenvalue at $\beta = 2$ on 5-point 2D clouds in Check 2; certified via exact integer null vector $u_0 = (-7, 9, 1, -4, 1)$ on non-cocircular cloud plus non-singular $4 \times 4$ principal submatrix inertia $(1, 3)$.
  - Caught interval dependency overestimation on width-$1$ intervals for $(\phi'_{\mathrm{wall}})^2/\phi_{\mathrm{wall}} < \frac{16}{3}$; certified on 320 subintervals of width $1/32$ in addition to the exact algebraic identity $4(1+x)^3 - 3x(2+x)^2 = 4 + x^3 > 0$.
  - Corrected bibliography journal venue of Serfaty (`arXiv:2003.11704`) to *Ann. Inst. Henri Poincar\'e Probab. Stat.* and verified exact theorem/section numbers across all primary TeX sources (`arXiv:1902.03719`, `arXiv:1906.09848v3`, `arXiv:2003.11704`, `arXiv:2210.05902v2`, `arXiv:2410.04958`, `arXiv:2606.22940v3`, `arXiv:2611.17174v1`).
  - Final deterministic `env -i` runs (`-u -W error -I -B -O` and without `-O`), CLI `--extra` exit-2 test, 5/5 load-bearing mutation tests, AST audit, UTF-8/LF audit, LaTeX balance and sequential tag audit `(1)`-`(106)`, forbidden-string audit, and SHA-256 manifest verification recorded below.

## 2026-12-24 11:08 UTC — Final Verification and Freeze Audit

- **Deterministic runs (`env -i`):**
  - `python -u -W error -I -B -O verify.py`: exit `0`, `0` bytes stderr, `0.35 s` wall, `34,320 KB` RSS, byte-identical to `check_output.txt` (`VERIFIED`, Checks 1-7).
  - `python -u -W error -I -B verify.py`: exit `0`, `0` bytes stderr, `0.17 s` wall, `31,300 KB` RSS, byte-identical to `check_output.txt`.
  - `python -u -W error -I -B -O verify.py --extra`: exit `2`, prints `NOT VERIFIED`.
- **Mutation tests (5/5 killed, all exit `1`, `NOT VERIFIED`, `0` bytes stderr):**
  1. `M1_wall_ratio_tight` (`16/3 -> 14/3` in Check 1): exit `1`.
  2. `M2_lorentzian_beta_above_2` (`beta = 2 -> 5/2` in Check 2 Lorentzian loop): exit `1`.
  3. `M3_c1_too_large` (`1/640 -> 1/300` in Check 3): exit `1`.
  4. `M4_quad_max_too_tight` (`< 500 -> < 460` in Check 4): exit `1`.
  5. `M5_multipole_bound_wrong` (`33 -> 32` in Check 6): exit `1`.
- **Static and hygiene checks:**
  - AST (`verify.py`): `floats=[]`, `complexes=[]`, `asserts=[]`, `debugs=[]`, `fcalls=[]`, imports `['flint', 'fractions', 'sys']`.
  - Encoding/whitespace across all 5 files (`PROOF.md`, `README.md`, `log.md`, `verify.py`, `check_output.txt`): UTF-8, LF-only, zero BOM, zero CR, zero tabs, zero trailing spaces.
  - `PROOF.md`: `212` `$$` delimiters (balanced), `2534` inline `$` delimiters (balanced), `106` sequential equation tags `(1)`-`(106)`, zero prose exclamation marks.
  - Redaction scan across all 5 files: `0` hits.

## 2026-12-24 11:18 UTC — Revision Audit (Citation Precision, Preprint Disclosure, and Tightened Estimates)

- Audited all LaTeX theorem/proposition/corollary counter preambles directly in the downloaded arXiv TeX sources:
  - Confirmed `[2]` (`arXiv:1906.09848v3`) shares the `prop` counter across `defi`, `lem`, `prop`, `coro` (`3.1` = Definition 3.1 `def32`, `3.7` = Lemma 3.7 `minoG`, `3.8` = Proposition 3.8 `minoK`, `3.9` = Corollary 3.9 `pttproba`; Appendix B `lem:contrdist1` = Lemma B.2).
  - Confirmed `[3]` (`arXiv:2003.11704`) uses an independent global `theo` counter (`Theorem 1` = `firsttheo`) while `coro` shares `[prop]` (`2.1` = Corollary 2.1 `corod2`), and fixed the Section 3 citations to Lemma 3.3 (`lem:contrdist1`) and Proposition 3.7(1) (`locallawint0`), plus Eq. (2.8) (`mubfm`) for the rigorous $C^{n+\gamma'}$ bound on $\mu_{\theta,N}' - \frac{1}{\pi}$.
  - Confirmed `[6]` (`arXiv:2611.17174v1`) shares `[proposition]` across `lemma`, `remark`, `definition`, `proposition` (`2.1` = Lemma, `2.2` = Remark, `2.3` = Definition, `2.4` = Proposition 2.4 `prop:imported`), and fixed the Combes-Thomas wall-commutation citation from `Appendix B.8` to `Section 5.3 and Appendix A.3`.
- Added explicit disclosure of non-peer-reviewed preprint dependencies (`[5]`, `[6]`, including `[6, Appendix B.9]` correcting `[5, Claim 8.5]`) in the **Exact scope** section of `PROOF.md` and in `README.md`, and expanded Lemma 3.3, Step 1 with a step-by-step verification of substituting $s\phi_{\mathrm{wall}}(|z_i|-\sqrt{N})$ at fixed $s \ge 0$ into `[6, Section 5, Appendices A.3, B.3]` (including $C_c^\infty$ mollification of $w_M \in C_c^2$).
- Fixed Theorem 5.3 constant dependence from $C_5(\beta)$ to $C_5(\beta, \alpha)$ (accounting for $\log(R_1/R) \sim \frac{\alpha-2}{2}\log R$) across `PROOF.md` and `README.md`.
- Tightened seven precision items in `PROOF.md`: Proposition 3.1 $C^2$ graph-norm density wording; Lemma 3.3 Step 3 converging subsequence $N_k$ and uniform $L^2$ deduction from `[6, Proposition 2.4(i),(iii)]`; Theorem 4.3 explicit side-length-$2R$ scaling $|D|/(4R^2) \ge \frac{1}{8}R^{\alpha-2} \ge 1$; Theorem 5.2 explicit constant $\frac{32 W\delta^2}{R}$ in `(99)` and explicit $O_\beta(R)$ Whitney boundary strip of width $2\sqrt{2} R_\beta$; Theorem 5.3 real/imaginary split with $\tau = c/M$, $M = C m^3$ in `[3, Corollary 2.1]`, and $\operatorname{supp}(\chi_{\mathrm{edge}}) \subset \{|v| \ge \frac{1}{4}\sqrt{N} + 1\}$ so $B(x_j, \eta_j) \subset \{|v| \ge \frac{1}{4}\sqrt{N}\}$.
- Re-verified `verify.py` (unchanged from the first freeze) and all 5 files under clean `env -i` deterministic runs, CLI exit-2 check, AST check, UTF-8/LF hygiene, balanced LaTeX and sequential tags `(1)`-`(106)`, zero forbidden strings, and fresh SHA-256 manifest.
