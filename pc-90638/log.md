# Work Log — PC-90638 (Stability of 3+1 fermionic system with point interactions)

All timestamps are UTC. All paths are relative to the working directory.

## 2026-12-23T06:31Z — Setup and literature / prior-art check
- Read problem statement (`problem.md`, proposal issue #5054).
- Ran web searches for prior art on 3+1 and N+1 fermionic point-interaction stability (including Moser–Seiringer 2017, Castin–Mora–Pricoupenko 2010, and searches targeting `zenodo.org`, `lefttosolve.com`, `hexagonmath.org`, `aixiv.online`, `airr.science`, and 2023–2026 arXiv). No proof of 3+1 stability at $m = 0.1$ (or below $m = 2/9$) was found.
- Downloaded and read:
  - T. Moser and R. Seiringer, arXiv:1609.08342 (`Stability7.tex`, June 28, 2017), Eqs. (2.2)–(2.7), Theorem 1, Sections 3–4, 6–7.
  - Y. Castin, C. Mora, L. Pricoupenko, arXiv:1006.4720 (`paper.tex`), 3+1 Efimov threshold $\alpha_c(3;1) \simeq 13.384$ in $L^\pi = 1^+$.
  - Y. Goto, arXiv:2612.22150 abstract (equal-mass $N+M$ fermions only; does not cover mass-imbalanced 3+1).
  - Related Physics Commons submissions:
    - PC-4071 #3286 (X. Huang, `proof.md`, uniform $N$, $M/m \le 18/5$).
    - PC-4071 #3324 (X. Zhang and Z. Cui, `submission/proof.md`, uniform $N$, $M/m \le 9/2$).
    - PC-1130 #792 (B. Chen, `Proof.md` and `OddSector.md`, 2+2, odd-power expansion and angular Gram/reflection Schur bound, $M \le 51/5$).
    - PC-1130 #5181 (Z.-H. Liang and Y. Fan, `README.md`, `PRIOR_WORK.md`, and `lzh210/fermionic-stability` commit `d5998bff926a5b1699957d0890698728ab9c7822`: `LITERATURE.md`, `cartesian.tex`, `cartesian_model.tex`, `cartesian_rows.tex`). Noted the joint concavity identity of the charge form in $(a, \mu)$ and the coordinate-reflection Schur bound for the odd single-exchange kernel.

## 2026-12-23T06:34Z — Initial numerical exploration of single-fiber partition-of-unity bounds
- Verified exact $N=3$ form normalization from Moser–Seiringer (2.2)–(2.7) with $a = 1/(m+1)$, $A = 1/(m+2) = a/(1+a)$, $C(q) = \frac{m(m+3)}{(m+1)(m+2)} q^2 + \mu = \frac{(1-a)(1+2a)}{1+a} q^2 + \mu$, $L(u-Aq, q) = 2\pi^2 \sqrt{(1-a^2)u^2 + C(q)}$.
- Verified exact 2+1 ratio $\lambda_{2+1}(\kappa) = \frac{2}{\pi a^2}(a/\sqrt{1-a^2} - \arcsin a)$: $0.801956$ at $\kappa=10$, $0.941537$ at $\kappa=12.5$, $0.985718$ at $\kappa=13.3333$, $1.000000$ at $\kappa=13.6069657$.
- `work/explore1.py` (u-centered grid) showed $w(s,q) = |s|/(|s|+|q|)$ gives single-fiber odd-part norm $\approx 0.895$ at $\kappa=10$ (while $p \ge 3$ diverges because $|s|^{-p}$ is non-integrable at $s=0$).
- `work/explore2.py` had a coarse Gauss–Legendre artifact on $x \in [3, 18]$ (13 points, giving spurious $1.059$ at $\kappa=10$); discarded and replaced with uniform midpoint grid in `work/explore2b.py`.
- `work/explore2b.py` convergence check at $\kappa=10$ ($x \in [-10, 12]$): for $w = |s|/(|s|+|q|)$, $(dx, N_c) = (0.4, 12) \to 0.89271/0.87452$, $(0.25, 16) \to 0.89248/0.87425$, $(0.18, 20) \to 0.89247/0.87425$ (odd, $m_z = 0, 1$).
  - At $\kappa=10$ ($x \in [-10, 14]$, $dx=0.22$, $N_c=16$): $w \propto |s||s+Aq|$ gives odd $(0.86527, 0.82275)$, full $(0.83217, 0.82113)$.
  - At $\kappa=12.5$: $w \propto |s||s+Aq|$ gives odd $(1.04086, 0.97398)$, full $(0.98934, 0.97133)$.

## 2026-12-23T06:38Z — CMP 2010 sanity check and reflection-Schur + Feynman reduction
- `work/explore_opt_w.py` verified our $N=3$ form against Castin–Mora–Pricoupenko (2010) in $L^\pi = 1^+$ at $S = 0$ ($X_{\max} = 16$, $dx = 0.25$, $N_c = 14$):
  - $\kappa = 10.0$: $0.80298$ (2+1: $0.80196$); $\kappa = 12.5$: $0.94988$; $\kappa = 13.0$: $0.97832$; $\kappa = 13.3333$: $0.99712$; $\kappa = 13.3840$: $0.99997$; $\kappa = 13.5$: $1.00647$.
  - Matches the published numerical threshold $\alpha_c(3;1) \simeq 13.384$.
- `work/explore_radial.py`:
  - Pure radial closed-form row $h_a(X_1) + h_a(X_2)$ gives $0.62927$ at $\kappa=4.5$, $0.80493$ at $\kappa=6$, $1.02192$ at $\kappa=8$, $1.22320$ at $\kappa=10$ (insufficient for $\kappa=10$).
  - Simple 1D radial weight $1 + c_0 (b/(r^2+b))^{\mathrm{pw}}$ gave $1.15568$ at $\kappa=10$ (insufficient).
  - Axisymmetric coordinate-reflection Schur bound with harmonic-mean weight $\eta_h$ for $\eta(s,q) = |s|/(|s|+|q|)$ and $\psi(v) = \eta_h(v)^{-1}(v^2 + B)^{-3/2}$: at $\kappa = 10$, $B = 5C$, gave $\max \mathcal{R}_1 = 0.93015$, $\max \mathcal{R}_3 = 0.94492 < 1$.
- Derived the three-factor Feynman parameterization in nonsingular coordinates $(s, w) \in [0, 1]^2$ ($x = (1-w^2)s^2$, $y = (1-w^2)(1-s^2)$, $z = w^2$), proving axial dominance $\mathcal{R}_i(u) \le \Phi(|u|)$ for all $i \in \{1, 2, 3\}$ and all $u$ by convexity of $\xi^{-3/2}$ and $\xi^{-5/2}$.
- `work/check_sw.py` cross-checked $\Phi(r)$ against independent direct momentum-space `scipy.integrate.dblquad` at $\kappa = 10$, $B = C/(1-a^2) = 341/441$: agreement within $6.7 \times 10^{-15}$ at all tested $r \in \{0, 0.3, 0.5238, 1, 2, 5, 20\}$; numerical maximum $\Phi(r) \approx 0.954107$ at $r \approx 0.514$, $\Phi(0) \approx 0.935134$. Analytic tail bound at $R_0 = 100$ gives $0.93060$.
- Also checked arXiv metadata for 1609.08342, 1201.5740, and 1812.11499.
- Noted from broader prior-art check that two unrefereed preprints address the instability side ($m_c(3+1) > m_c(2+1)$): Zenodo 10.5281/zenodo.24120570 (2026-11-10, $m = 2/27$) and AIRR ARR-2026-0WZBPKXPG295QTPW (2026-12-22, $M/m = 13.4$); no prior art improves stability below $m = 2/9$. Focused on the stability milestones.

## 2026-12-23T06:45Z — Exact-integer/rational verification of Milestone 1 ($m \ge 1/10$)
- Wrote standalone zero-float `verify.py` (Python 3 standard library only: `fractions.Fraction`, `math.isqrt`, `sys`; $2^{80}$ fixed-point outward rounding; separate convexity chord majorant on $58 \times 17$ $(s, w)$ grid; `RuntimeError` checks instead of `assert`).
- Ran `python3 -I -B verify.py`:
  - $\pi \in [3.141592653589793, 3.141592653589794]$.
  - $2+1$ check: $m = 1/10 \implies [0.80194963, 0.80196868]$; $m = 0.0735 \implies [0.99991080, 0.99994077] < 1$; $m = 0.07349 \implies [1.00000705, 1.00003702] > 1$.
  - $[0, 11/21]$: 40 intervals, $\max \le 0.96772267$.
  - $[11/21, 100]$: 162 intervals (step cap $969/1000$), max pointwise $\le 0.95514091$ at $r = 11/21$, max interval $\le 0.96899997$.
  - $[100, \infty)$: tail $\le 0.93061066$ ($b_0 \le 0.802031$, $b_{t1} \le 0.128104$, $b_{t2} \le 0.000477$).
  - Overall: `PASS -- Phi(r) <= 0.96899997 < 97/100 for all r >= 0.`
- Drafted `proof.md`, `README.md`, `issue_draft.md`, and saved `check_output.txt` for Milestone 1 ($m \ge 1/10$).

## 2026-12-23T06:52Z–07:20Z — Milestone 1 editorial polish and Milestone 2/3 exploration
- Applied 6 minor editorial/notation fixes to the Milestone 1 ($m \ge 1/10$) package after independent review (zero mathematical defects; later submitted as PC-90638 #5338, https://github.com/OpenRSI-Foundation/physics-commons/issues/5338).
- Tested scalar partition-of-unity bounds for higher mass ratios (`work/explore_opt_fast.py`, `work/explore_spin_w.py`, `work/explore_m3.py`): found that any scalar partition of unity fails at $\kappa = 40/3$ (dual lower bound $1.01485 > 1$ in the full $m = 0$ channel). Also discarded diagonal Birman–Schwinger splitting on $|s| > |q|$ and spin-dependent weights $W_L$.
- Explored the Mellin-transformed Faddeev operator $T_o^{1/2} \mathcal{S}_S T_o^{1/2}$ in body-fixed $(L, P)$ sectors (`work/explore_hs.py`, `work/explore_t1.py`, `work/explore_tA_full.py`, `work/explore_woodbury.py` / `work/explore_woodbury2.py`, `work/explore_m3_design.py`, `work/explore_basis.py`). Fixed a missing $\sqrt{X_y}$ factor in `explore_woodbury.py` and a variable shadowing bug in `explore_m3_exact_plan.py`.
- Chose target $m_0 = 20/267$ ($1/m_0 = 13.35$, $a_0 = 267/287$, $m_0 < 3/40 = 0.0750$) so that proving $\Gamma_{a_0, 0} \ge 0$ and applying joint concavity in $(a, \mu)$ ($\mu_1 \downarrow 0$) yields strict coercivity and stability for every $m > 20/267$, clearing Milestones 1, 2, and 3 simultaneously.
- `work/test_temple_plan.py` was slow on $L = 0..5$ (cancelled); replaced by `work/test_m3_fast.py` (coarse exploratory grid $dy = 0.15$ on $[-6, 70]$, linear interpolation, $n_x = 80$, $N_c = 32$, 242.8s). At $\kappa = 13.35$, $S = 0$: $\lambda_1 = 0.986593$, $\lambda_3 = 0.205609$, $c_3 = 1.69842$; 3D Peter–Weyl traces $\mathrm{Tr}_{11}(0) = 14.0963$ (remainder for $L \ge 4$: $0.8197$), $\mathrm{Tr}_{1, \ge 3}(0) = 3.1888$, $\mathrm{Tr}_{1, \ge 9}(0) = 0.1506$; sector Frobenius norms $L = 0^+$: $0.794$, $L = 1^-$: $1.262$ ($\lambda_{\min} = -1.010$), $L = 1^+$: $1.038$, $L = 2^+$: $0.726$, $L = 2^-$: $0.314$, $L = 3^-$: $0.450$, $L = 3^+$: $0.111$.
- Verified DOI/journal reference of Castin, Mora, and Pricoupenko (2010) from `https://arxiv.org/abs/1006.4720` (Phys. Rev. Lett. 105, 223201, doi:10.1103/PhysRevLett.105.223201).

## 2026-12-23T07:22Z–07:42Z — Loewner/RKHS proof architecture and certificate generation
- Replaced an earlier plan (monotone Neumann enclosure of $T_1$, integration by parts, and Temple bounds) with a simpler, self-contained architecture (`work/test_loewner_t1.py`, `work/test_m3_arch.py`, `work/test_m3_details.py`, `work/test_m3_q_and_l1p.py`, `work/test_m3_q_fix.py`, `work/check_all_bounds.py`, `work/test_tail_and_gen.py`):
  - Faddeev–Sherman–Morrison reduction retaining a single rank-one repulsive vector $\psi_e \in \mathcal{K}_2 \oplus \mathcal{K}_4$ in $L^P = 1^+$ (where $S = 0$ dominates all $S \in \mathbb{R}$ by pointwise nonnegativity of $-\mathcal{K}_{\mathrm{ex}}^{(1^+)}$).
  - Two-sided finite-rank variational Loewner bound on $T_1 = K_1(I - K_1)^{-1}$ and Nyström lower bounds on $K_\ell$ ($\ell \in \{1, 3, 5, 7, 9, 11, 13, 15, 17\}$), paired with weighted Cauchy–Schwarz trace bounds ($w(y) = (e^{2y} + A^2)^{-5/8}$, and split at $X_0 = 3/2$ in $L^P = 1^+$).
  - Explicit holomorphic Laplace/power-series feature map for $g_\ell$ on $\Omega = \{w \in \mathbb{C} : 2\operatorname{Re} w + C > 2a|w|\}$, giving coefficient-free complex-strip bounds for Chebyshev-1 panels in $s = \frac{1}{2}\ln(r^2 + C/8)$, Fejér-1 quadrature in $c$, trapezoidal quadrature in $x$ and $y$, and a wide $x$-strip ($v_w = 1/4$) contour shift for high $S$.
- First run of `work/gen_cert.py` had a gap between the fine Gaussian grid (ending at $10.0$, $\sigma = 0.18$) and coarse grid (starting at $10.5$), giving $75\operatorname{Tr}(w R_A w) = 2.824 \times 10^{-5}$, and slightly loose Nyström/$\ell \ge 19$ tails ($1.54 \times 10^{-3}$ and $2.64 \times 10^{-3}$).
- Updated `work/gen_cert.py` to 141 Gaussians on $[-4, 10]$ (step $1/10$, $\sigma = 9/50$), 26 overlapping Gaussians on $[19/2, 22]$ (step $1/2$, $\sigma = 3/5$), and 1 tail $(e^{k_0(y-10)} + e^{-(y-10)})^{-1}$ ($k_0 = 221923/1000000$), with $M_\ell = \{1:45, 3:35, 5:35, 7:30, 9:30, 11:25, 13:25, 15:25, 17:25\}$ on $N_z = 121$ nodes $z_n = -7/2 + n/10$, and tightened the $K_{\ge 19}$ tail on $x > 3/2$ using $r_v \le A + e^{-3/2}$. Generated integer-only `cert.json` (402,215 bytes, scale $10^{12}$, 50.8s; floating-point preview: $75\operatorname{Tr}(w R_A w) = 2.512 \times 10^{-7}$, $\lambda_{\max}(H_{00}) = 1.026596$, $\lambda_{\max}(H_{00} - w_0 w_0^T) = 0.991219$, $\lambda_{\max}(H_{\mathrm{eff}}) = 0.992132$).

## 2026-12-23T07:45Z–08:34Z — Zero-float ball-arithmetic verifier (`verify.py`) and debugging
- Wrote standalone zero-float `verify.py` using `python-flint` (`arb`, `arb_mat`, `arb_poly`, `ctx`, `fmpq`) and Python standard library only (`parse_float` and `parse_constant` rejecting non-integer tokens in `cert.json`; `RuntimeError` checks instead of `assert`).
- First `verify.py` run failed in Part 4 ($L^P = 1^+$) with `shift_1p = 5.448e-03`, `err_H00 = 5.964e-04`, `err_V5 = 9.142e-04`, `tr_0_R_tot = 2.290e-03`, `wR_sq = 2.759e-03`, `h_RR = 0.2670`. Tightened the bounds (all rigorously): bounded $|\psi_e|^2/D_e$ on $[-12, 8]$ from Chebyshev sub-bins of $\psi_2, \psi_4$ instead of $K_2 + K_4$; refined the $L^P = 1^+$ box grid ($800 \times 80$, $50$ sub-bins per panel); used $c_j$-weighted $x$-strip integrals and $\theta_0$-averaged $\theta$-strip integrals instead of worst-case $c = -1$; used the $m = 1$ factor $s_u^2$ via $|P_\ell'(t)| \le \ell(\ell+1)/2$ in the $x$-tails; split $h_{RR}$ into a $3 \times 3$ block matrix ($R_1, R_3, K_{\ge 5}$); set shared $N_c = 88$, $X_{\mathrm{pw}} = 7$, $\eta = 1/10$.
- Second `verify.py` run (213.4s CPU through Part 5 trace loop) passed Parts 0–4 (including $L^P = 1^+$: $\lambda_{\max}(H_{\mathrm{eff}}) \le 0.994161 < 1$, and high-$S$ $|S| \ge 50$: $\le 0.880547 < 1$) and obtained `err11 <= 3.359e-02`, `err13 <= 1.687e-02`, `err357 <= 1.770e-02`, then failed in Part 5 at `L>=0, S~10.026: 8252.6476`. Root cause: interval-arithmetic wrapping in the 280-step `cos/sin` rotation recurrence inside `make_trig_eval` at 64-bit precision (radius grew to $1.25 \times 10^{19}$ at $k = 280$).
- Replaced the recurrence in `make_trig_eval` with direct `(th * k).sin_cos()` (radius $\sim 10^{-16}$); also split $\operatorname{Tr}_{\mathrm{PW}}(\mathcal{R}_{1,\mathrm{sm}}, \mathcal{R}_{1,\mathrm{sm}}; S)$ using $R_{1,K,\mathrm{sm}} \le K_1$ and $R_{1,\mathrm{sm}} \le (1-\lambda_1)^{-1} K_1$ with the exact $2 \times 2$ spectral norm for $h_{RR}$, evaluated $\mathrm{Tr}_{13} - \mathrm{Tr}_{357}$ as a single difference cosine polynomial, set $M_{\ell,\mathrm{sm}} = 25$ for $\ell \in \{3, 5, 7\}$, raised Hermitian $LDL^*$ precision to 96 bits with an exact-rational bisection fallback (up to depth 5), branched $\Phi_1/\Phi_\ell$ on $u^2$, evaluated `cheb_T_row` at $\ge 96$ bits, removed unused helpers and negative-integer `** (-3)` powers, and renamed `norm_plm_all` to `unnorm_plm_all` with corrected docstring.
- AST audit of `verify.py`: 0 float/complex literals, 0 `assert` statements, 0 `float`/`complex`/`round`/`eval`/`exec` references, 0 integer-left `/` divisions, 0 negative-exponent `**`, 0 negated comparisons; all 11 lines using `.mid()`/`.rad()` checked and documented in `proof.md` Section 8.1.

## 2026-12-23T08:34Z–08:58Z — Final certified verification of Milestones 1–3 ($m > 20/267$)
- Ran `verify.py` from a clean directory containing only `verify.py` and `cert.json` (Python 3.13.18, `python-flint` 0.9.0, single-threaded):
  - `PYTHONHASHSEED=1 python3 -I -B -u verify.py --timing` (stdout saved to `check_output.txt`, timing to stderr): exit 0, 656.016 s CPU (13m33s wall).
  - `PYTHONHASHSEED=2 python3 -I -B -O verify.py`: exit 0, 12m50s wall; `cmp` confirmed stdout is byte-identical to `check_output.txt`.
- Key certified results at $m_0 = 20/267$ ($1/m_0 = 13.35$, $a_0 = 267/287$):
  - $2+1$ check: $\lambda_1(0.0735) \le 0.99992080 < 1$, $\lambda_1(0.07349) \ge 1.00001704 > 1$; at $m_0$: $\lambda_1 \in [0.98659285, 0.98659286]$, $(1-\lambda_1)^{-1} \le 74.5871$, $\lambda_3 \in [0.20560933, 0.20560934]$, $q_a^2 \le 0.463310$, $\lambda_5 \le 0.095261$, $c_3 \le 1.69843$.
  - Part 1 ($T_1$ Loewner, $M_A = 35$): $\varepsilon_F \le 3.983 \times 10^{-9}$, $\varepsilon_H \le 2.340 \times 10^{-9}$, $\|w K_1\|_F^2 \le 0.188461$, $\operatorname{Tr}(w R_A w) \le 3.733 \times 10^{-7}$.
  - Part 2 (Nyström and $21 \times 40$ Chebyshev panels): $\max_\ell \varepsilon_\ell \le 3.746 \times 10^{-31}$, $\operatorname{Tr}(w R_1 w) \le 9.508 \times 10^{-7}$, $\operatorname{Tr}(w R_{1,\mathrm{sm}} w) \le 3.414 \times 10^{-5}$, $\operatorname{Tr}(w R_{1,A,\mathrm{sm}} w) \le 4.912 \times 10^{-7}$, $\operatorname{Tr}(w K_{19} w) \le 2.459 \times 10^{-5}$.
  - Part 3 (high-$S$, all $L, P$, $|S| \ge 50$): $\le 0.880547 < 1$.
  - Part 4 ($L^P = 1^+$, $S = 0 \implies$ all $S \in \mathbb{R}$): $D_e \in [1.17651, 1.17654]$, $h_{RR} \le 0.1330$, $\|w_R\|^2 \le 2.191 \times 10^{-4}$, $\gamma_e \ge 0.99722$, shift $\le 2.172 \times 10^{-3}$, $\lambda_{\max}(H_{\mathrm{eff}}) \le 50901/51200 \le 0.994161 < 1$.
  - Part 5 (3D Peter–Weyl, $n_x = 281$, $N_c = 88$): `err11 <= 3.359e-02`, `err13 <= 1.687e-02`, `err357 <= 1.770e-02`; $S = 0$ quadrature $\mathrm{Tr}_{11} \in [14.1355, 14.1359]$, $\mathrm{Tr}_{13} \in [3.2009, 3.2011]$, $\mathrm{Tr}_{13} - \mathrm{Tr}_{357} \in [0.1513, 0.1515]$; bounds: $L \ge 0$ on $[10, 50]$ $\le 0.63181$, $L \ge 1$ on $[6, 10]$ $\le 0.86669$, $L \ge 2$ on $[5, 6]$ $\le 0.80933$, $L \ge 3$ on $[4, 5]$ $\le 0.86431$.
  - Part 6 (finite $S$): $L^P = 0^+$ $[0, 10]$ $\le 0.9825$ ($LDL^*$ $28/200$, $28$ sub), $L^P = 1^-$ $[0, 6]$ $\le 0.9801$ ($LDL^*$ $34/120$, $34$ sub), $L^P = 2^+$ $[0, 5]$ $\le 0.9034$, $L^P = 2^-$ $[0, 5]$ $\le 0.4400$, $L^P = 3^-$ $[0, 4]$ $\le 0.6266$, $L^P = 3^+$ $[0, 4]$ $\le 0.2380$, $L \ge 4$ (both parities) $[0, 4]$ $\le 0.66659$.
  - Final line: `RESULT: PASS -- Gamma_{267/287, 0}(xi) >= 0 on all (L, P, S); 3+1 system is stable for all m > 20/267 (incl. all m >= 0.0750, 0.08, 0.1).`
- Independent floating-point cross-checks (not part of the proof; `work/indep_check_v2.py` and direct $(x, c)$ Faddeev check):
  - $\|w K_1\|_F^2 = 0.188460999418$, $\lambda_3 = 0.205609338632$, $\mathrm{Tr}_{11}(0) = 14.135674$, $\mathrm{Tr}_{13}(0) = 3.200995$, $\mathrm{Tr}_{1,\ge 9}(0) = 0.151373$, $\mathrm{Tr}_{11}(10) = 0.068788$, $\mathrm{Tr}_{13}(10) = 0.164068$ (all inside/below certified enclosures).
  - Direct $L^P = 1^+$, $S = 0$ $\max(2 P (-\mathcal{K}_{\mathrm{ex}}) P)$: $0.998079$ ($\kappa = 13.35$), $0.999989$ ($\kappa = 13.384$), $1.000887$ ($\kappa = 13.4$), $1.006493$ ($\kappa = 13.5$).
  - Direct $(x, c)$ Faddeev $L^P = 1^+$, $S = 0$ (no partial waves, no `cert.json`): $\kappa = 13.35$ gives $\lambda_{\max}(H_{\mathrm{odd}}) = 1.025501$, $\lambda_{\max}(H_{\mathrm{full}}) = 0.989953 < 1$; $\kappa = 13.4$ gives $\lambda_{\max}(H_{\mathrm{odd}}) = 1.042099$, $\lambda_{\max}(H_{\mathrm{full}}) = 1.005017 > 1$.
  - Randomized complex-point checks of Lemma 13, Lemma 14, (7.5), (7.6), (7.12), (7.13), and (4.3) all passed (max LHS/RHS ratios: $x$-strip $0.5077$, $\theta$-strip $0.6234$, wide $x$-strip $0.2422$, $s$-strip $0.0452$, $M_{sg,s}$ $0.0013$, $\mathcal{P}_\ell$ $0.6811$, $K_o$ $\theta$-strip $0.4775$).
- Finalized `proof.md`, `README.md`, `issue_draft.md`, `log.md`, and `check_output.txt` (all 102 unique decimal/scientific values in `check_output.txt` verified present in `proof.md`).
