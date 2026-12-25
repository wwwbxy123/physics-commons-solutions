# Work Log — PC-90817 (3D Jellium Pair Order)

All timestamps are in UTC on 2026-12-25. Work was carried out with the assistance of an AI agent.

## 1. Timeline and Research Decisions

- **2026-12-25 ~00:46 UTC — Problem intake and duplicate check.**
  Read the full problem statement for PC-90817 (`OpenRSI-Foundation/physics-commons#6398`) and fetched its issue comments (two automated intake comments only; no errata or clarifications). Checked existing issues in `OpenRSI-Foundation/physics-commons` matching `90817 in:title` (none found; re-checked at ~02:06 UTC, still none). Verified the exact model: Hartree atomic units, $k_B = 1$, bare zero-mean periodic Coulomb potential $v_L$ on $\mathbb{T}_L$ with $L^3 = \frac{4\pi}{3} r_s^3 N$, unrestricted total spin, 2-RDM normalized to $\operatorname{Tr}(\Gamma) = N(N-1)$, canonical Gibbs state for Milestone 1, and $N \to \infty$ taken first at fixed $(r_s, T)$. Confirmed that omitting the Madelung self-energy is a pure scalar shift and that $v_L \in L^2(\mathbb{T}_L)$ is infinitesimally $-\Delta$-bounded.

- **2026-12-25 ~00:53–02:00 UTC — Literature check (abstract pages only) and proof exploration.**
  Fetched seven arXiv abstract pages (spaced by at least 15 seconds; no PDFs or page images, no paywall bypass; details and digests in Section 3 below). Confirmed that the recent Gell-Mann-Brueckner preprint `arXiv:2612.34140` is unrefereed, treats spin-balanced neutral Dirichlet cubes, and has a non-effective threshold, so it was not used as a premise; all four theorems in `PROOF.md` were designed to be completely self-contained.

- **2026-12-25 ~01:00–02:00 UTC — Development of Theorems 1-4.**
  - *Theorem 1:* Developed a canonical fermionic Feynman-Kac + first-return cycle expansion + Schatten-Hölder + Yukawa-unfreezing induction on pinned partition functions $Z_M[w, z'] \le \zeta Z_{M+1}[z']$. Using the bounded weight $Q = \tilde a e W e^{-\tilde a W} \le 1$, isolating the $m = 1$ distinguishable-particle term (Golden-Thompson, Peierls-Bogoliubov, Brownian-bridge Jensen, exact periodic Gaussian and Yukawa smearing), and sending the smoothing parameter $\alpha \downarrow 0$ before $L \to \infty$ pushed the threshold down to $T \ge 2.11 E_F + 3\omega_p$ for all $r_s > 0$ (and $T \ge 2.11 E_F$ for $r_s \in (0, 10^{-7}]$), with exponential off-diagonal decay at rate $\mu_\zeta = \sqrt{T \ln(1/\zeta)}$, bounds for all $k$-RDMs, and the sharp high-$T$ constant $32/(9\pi)$.
  - *Theorem 2:* Proved the 1-RDM depletion bound $\lambda_{\max}(\Gamma_\omega) \le \min(N, 2 + \sum_{k,\sigma} \min(\gamma_{k,\sigma}, 1 - \gamma_{k,\sigma}))$ and the relative-entropy bound $\lambda_{\max}(\Gamma_\omega) \le 2 S(\omega \Vert \omega_0) + \ln(1 + 2 S(\omega \Vert \omega_0)) + 3$ via fixed-$(Q, M_s)$ pair-sector decomposition, plus a self-contained Poisson-binomial lower bound $p_N \ge (728\sqrt{N})^{-1}$ linking canonical and grand-canonical free Fermi gases.
  - *Theorem 3:* Proved the periodic ball-smearing bound $V_N \ge -\frac{9}{10 r_s} N - o(N)$ (yielding $\min(1, 1.30\sqrt{r_s})$ at $T = 0$ and $\min(1, r_s E_F / T)$ at $T > 0$ for all $r_s > 0$). Then proved a self-contained effective correlation-energy lower bound $e_c(r_s) \ge -220 \ln(1/r_s)$ for all $r_s \in (0, 1/2]$ (periodic cubes, unrestricted spin) using a three-way Yukawa split, exact Fourier-space completion of squares (canceling the UV hole-commutator term against $(1-\epsilon) V_{-k} V_k$), and a $(2J+2)$-rectangle dyadic partition with scale-ordered $B_k B_{-k}$ bounds. Combined with a bathtub lemma and a Sommerfeld bound to obtain $\Omega(r_s) \le 58 r_s \sqrt{\ln(1/r_s)}$ and the all-$T$ bounds with constants $90$ and $1300$.
  - *Theorem 4:* Proved a finite-$T$ correlation free-energy lower bound via a three-scale Fefferman-de la Llave split, sector-wise Golden-Thompson, discretized Gaussian Hubbard-Stratonovich, a finite-rank fermionic determinant bound (via similarity transform $\tilde B_R = I_R - f_R + f_R^{1/2} U_R f_R^{1/2}$), 8-sublattice Hölder decoupling, and a variance-based canonical/grand-canonical exchange-energy comparison. Applied unitary dilation scaling ($r_s \mapsto 2 r_s$, $T \mapsto T/4$) to obtain $\overline{\Omega}(r_s, T) \le 10(r_s/\tilde T)^{6/5} + 5(r_s/\tilde T)^{13/10}\tilde T^{-1}$ (and $\le 15(r_s E_F/T)^{6/5}$ for $T \ge r_s^{1/11} E_F$).

- **2026-12-25 ~02:05–02:58 UTC — Line-by-line audit, drafting, and certified verification.**
  Audited all analytical steps, domain/regularity limits ($\varepsilon \downarrow 0$, $R \to \infty$, $m \to \infty$, $L \to \infty$), signs, and factors of $2$. Notable fixes caught during the audit before freezing:
  - Kept the full decay rate $\mu_\zeta = \sqrt{T\ln(1/\zeta)}$ in $K_\zeta(w)$ by separating $\lvert n \rvert_\infty \le 3$ ($343$ terms) from $\lvert n \rvert_\infty \ge 4$ (where $\lvert w + nL \rvert \ge d_L(w) + \frac{1}{2\sqrt{3}}\lvert n \rvert_1 L$).
  - Added the explicit complex conjugate $\overline{c_m}$ in $P_{\varphi_R} = \sum_m \overline{c_m} a(v_m) a(u_m)$ and verified the canonical Dicke-state sharpness ratio $\lambda_{\max}/S \to 1/(4\ln 2)$ (factor $8\ln 2 < 5.6$).
  - Used $\tilde B_R = I_R - f_R + f_R^{1/2} U_R f_R^{1/2}$ (rather than $I_R - f_R + f_R U_R$) so $\operatorname{Tr}(\tilde B_R \tilde B_R^\dagger - I_R)$ produces $\operatorname{Tr}(f_R U f_R U^\dagger - f_R^2)$.
  - Simplified the Theorem 4 second-moment bound on $\int_{Q_j} g_m$ using $L^2$ Cauchy-Schwarz on $1 - \cos Z$ (giving $3 N (\rho \ell^3) \beta^2 W_m^2$ and constants $9/2, 11/5, 10, 5, 15$ with $a_u = 2/5, a_v = 1/2, \gamma_0 = 1/250$).
  - Covered $r_s < \tilde T \le r_s \sqrt{\ln(1/r_s)}$ in Theorem 3(c) via $\ln(1/\tilde T) \ge \frac{1}{2}\ln(1/r_s)$ (giving $90\sqrt{2} < 1300$), covered $r_s \in [10^{-3}, 1/2]$ in the low-$T$ bound via ball-smearing plus Sommerfeld, and used the lower bound $m \ge 4$ (rather than the upper bound $a x + 4$) in the denominator of the $S_{\infty,\infty}$ term.
  - Corrected two `verify.py` issues on initial runs: (i) `sympy`'s `Matrix.exp()` with a symbolic phase `exp(I*th)` did not simplify to `cosh(r/2)` (exit code 1 on `single-pair Tr(omega_{0,m} exp(r x_m))`), replaced by verifying the exact ODE $M'(r) = x_m M(r)$, $M(0) = I$ for the closed-form exponential; (ii) in `python-flint` 0.9.0, `fmpq_mat` lacks `.is_zero()` and `arb_mat` lacks `.cho()`, replaced by exact equality against the zero `fmpq_mat` and an explicit certified `arb` interval Cholesky factorization on $M + 10^{-25} I$.

## 2. Failed and Abandoned Approaches

- **Gauge-twist / 3D Bogoliubov inequality for exact $\Omega = 0$:** Only yields an $O(E_F / T)$ upper bound (not $\Omega = 0$), because twisting the density twists the normal component as well and 3D phase fluctuations do not diverge logarithmically as in 2D.
- **Static Hubbard-Stratonovich sign-problem-free bound for exact $\Omega = 0$:** Repulsive Coulomb produces a complex squared determinant; taking absolute values yields a phase-cancellation loss $\mathbb{E}[\lvert W \rvert] / \lvert \mathbb{E}[W] \rvert = e^{O(N)}$, which cannot prove exponential decay of pair correlations.
- **Full constructive RG for Milestone 1 ($T \ge r_s^n E_F$):** Not attempted as a proof here; extending exact absence of ODLRO down to $r_s^n E_F$ for bare 3D Coulomb jellium would require simultaneously handling long-range Coulomb screening, continuum UV, canonical-ensemble projection, and 3D finite-temperature Fermi-liquid renormalization below $E_F$.
- **Dirichlet-hole + IMS unfreezing and coherent-state unfreezing (for Theorem 1):** Exploratory scripts gave weaker thresholds ($T \gtrsim 149 E_F$ and $T \gtrsim \max(13 E_F, 8\omega_p)$); superseded by the shorter cycle-expansion + Brownian-bridge + Yukawa-unfreezing proof giving $T \ge 2.11 E_F + 3\omega_p$.
- **Unfreezing at a global minimum $y_0$ of the mean potential with a local cutoff:** Conditioning on the cutoff broke the sign of $\langle \hat u(y_0) - \hat u(z_1) \rangle_\omega$; replaced by Yukawa averaging centered directly at $z_1$.
- **Araki-Wyss purification for a finite-$T$ $O(\lvert \ln r_s \rvert)$ free-energy bound:** Failed because the purified excitation number is not controlled by $S(\omega \Vert \omega_0)$ (a parity-projected maximally mixed state has $S = \ln 2$ while its purified excitation count is extensive).
- **Direct static HS inside the matrix exponential $\operatorname{Tr}(e^{A + X^2}) \le \mathbb{E}\operatorname{Tr}(e^{A + \sqrt{2} t X})$:** False in general (disproved on a $2 \times 2$ matrix); replaced in Theorem 2(b) by Golden-Thompson followed by 1D Gaussian HS separately on $X^2$ and $Y^2$.
- **Fefferman-de la Llave splitting alone for Theorem 3:** Gave only algebraic $r_s^{-3/4}$ or $r_s^{-2/3}$ correlation-energy lower bounds; superseded by the three-way Yukawa split and dyadic scale-ordered $B_k B_{-k}$ bound giving the exact logarithmic order $-220 \ln(1/r_s)$.

## 3. Opened Sources (Byte Sizes and SHA-256)

Only the following external sources were opened (no competing solution issues were opened; none of the arXiv items is used as a logical premise in `PROOF.md`).

| Source | Scope opened | Status | Bytes | SHA-256 |
| :--- | :--- | :--- | ---: | :--- |
| PC-90817 (`physics-commons#6398`, `problem.md`) | Full text (+ 2 bot comments via API) | Problem statement | 16257 | `e98e5540af5aef65e7ca5edbb67e5b41b97c2dddc2210498e00399ceea56c8ab` |
| `arXiv:cond-mat/0012270` (`0012270_abs.html`) | Abstract HTML only | DOI `10.1007/s00023-001-8594-1` | 41052 | `8d1db06e455ca26033fe8aba49ccb6a5009f21fd0d00121c772dd0253049301e` |
| `arXiv:0904.0050` v2 (`0904.0050_abs.html`) | Abstract HTML only | *Phys. Rev. B* 80, 014502 (2009) | 42055 | `746bd507b8a48897a3d9a7b708f55cda3fa21f9d9483fb1db5ad27f93ef8d618` |
| `arXiv:1511.01995` (`1511.01995_abs.html`) | Abstract HTML only | *J. Math. Phys.* 57, 021101 (2016) | 41472 | `08e86e72719a325ce82f8d0b45b27997debd86dc31c9a3fa2fa6723f1a439756` |
| `arXiv:2210.05902` v2 (`2210.05902_abs.html`) | Abstract HTML only | Preprint (no jref/DOI on page; treated as unrefereed) | 41168 | `9cf89ddf9a297ef7114ffc7fac637a47a82408bcc492e7365dcf598cd54f3148` |
| `arXiv:2405.01386` v2 (`2405.01386_abs.html`) | Abstract HTML only | Comment: to appear in *J. Amer. Math. Soc.* (no DOI on page) | 38757 | `d34fd4c1e2d98883e924680a5fdcd629cf2c11a5d9b2d941b9b6a36903886f99` |
| `arXiv:2612.34140` (`2612.34140_abs.html`) | Abstract HTML only | Unrefereed preprint (21 Dec 2026) | 46250 | `7dbbeb613c58fbfdcbe11e6ddbe21464b10e75d2b7216571d453340bae4b45a6` |
| `arXiv:cond-mat/9904122` (`9904122_abs.html`) | Abstract HTML only | DOI `10.1023/A:1004600603161` | 40750 | `1dfdaa508c85cc8ff1ab04aba711502b5be9773f7e15ff67add7d7e511b60b53` |

## 4. Verification Results

- **2026-12-25 03:01 UTC — Final verification run** (Python 3.13.18, `python-flint` 0.9.0 at 128-bit `arb` precision, `sympy` 1.14.0):
  - Standard isolated run (`env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py`): exit code `0`, runtime `8 s`, stdout `1363` bytes (saved verbatim to `check_output.txt`), stderr `0` bytes, `3068` checks passed, final line `VERIFIED`.
  - Optimized isolated run (same command with `-O`): exit code `0`, runtime `9 s`, stdout `1363` bytes (byte-identical to the standard run), stderr `0` bytes.
  - Extra-argument check (`verify.py --extra`): exit code `2`.
  - Formatting and overlap checks: LF-only line endings, balanced math delimiters and braces, no raw vertical bars in table math, no HTML-like tags, zero 10-gram overlap between the body of `PROOF.md` (excluding Section 7 reference titles) and all seven opened arXiv abstracts, and only 13 formula-token 10-gram overlaps with `problem.md` (the Hamiltonian, $v_L$, the ODLRO limit, Milestone 2, and $A \ln r_s + C + o(1)$).
