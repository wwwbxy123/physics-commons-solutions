# Work Log — PC-90647 (Does the positronium negative ion have exactly one bound state?)

All timestamps in UTC. All paths relative to the problem working directory.

## 2026-12-23T06:54Z — Problem setup and formulation
- Read `problem.md` (PC-90647, proposal #5053): $\mathrm{Ps}^-$ internal Hamiltonian on $L^2(\mathbb{R}^6)$ (no exchange symmetry imposed), threshold $-1/4$.
  - Milestone 1: $\mathrm{Ps}^-$ ($\sigma = m_i/m_d = 1$) has exactly one eigenvalue below $-1/4$, and it is simple.
  - Milestone 2: same for all $\sigma = m_i/m_d \le 1$.
  - Prior art: Hill (1977), J. Math. Phys. 18, 2316–2330, proves uniqueness for $\sigma < 0.21010636$ (quoted as $0.210101636$ in `problem.md` via Armour–Richard–Varga 2005, `arXiv:physics/0411204`). No superseding prior art found.
- Rescaling in particle-3-centered coordinates ($y_1 = x_1 - x_3, y_2 = x_2 - x_3$, scaled by $\mu = m_i m_d / (m_i + m_d)$):
  $$H_{\mathrm{int}} \cong \mu H_t, \qquad H_t = -\frac{1}{2}\Delta_1 - \frac{1}{2}\Delta_2 - t \nabla_1 \cdot \nabla_2 - \frac{1}{|r_1|} - \frac{1}{|r_2|} + \frac{1}{|r_1 - r_2|},$$
  with $t = \sigma/(1+\sigma) \in [0, 1/2]$ ($t=0$ is $\mathrm{H}^-$, $t=1/2$ is $\mathrm{Ps}^-$), threshold $-1/2$. Note $H_t$ is affine in $t$: $H_t = (1-2t) H_0 + 2t H_{1/2}$. (For general nonzero charge $q$, scaling by $\mu q^2$ gives $H_{\mathrm{int}} \cong \mu q^4 H_t$.)
- Existence check: Chandrasekhar trial function $\phi = e^{-r_1 - r_2/4} + e^{-r_1/4 - r_2}$ has $\langle \phi, \nabla_1 \cdot \nabla_2 \phi \rangle = 0$ identically and $\langle H_t \rangle = -323247/631072 = -0.51221889\ldots < -1/2$ for all $t \in [0, 1)$.
- Jacobi two-channel kinetic identity: with $\rho_2 = r_2 - t r_1$, $\rho_1 = r_1 - t r_2$, $p_{r_1} = p_1 + t p_2$, $p_{r_2} = p_2 + t p_1$,
  $$2 T_t = \frac{1}{1+t}(p_{r_1}^2 + p_{r_2}^2) + \frac{t(1-t)}{1+t}(p_1 - p_2)^2.$$
  Numerical check of $\inf_{u \perp e_0} \langle u, (-\frac{1}{2(1+t)}\Delta - \frac{1}{r}) u \rangle$:
  - $t = 0$: $-0.125$ ($2\min + 1/2 = +0.250$).
  - $t = 0.5$: $\ell=0$ gives $-0.236014$, $\ell=1$ gives $-0.1875$ ($2\min + 1/2 = +0.027971 > 0$).
  Thus on $\ker P_1 \cap \ker P_2$, $H_t + \frac{1}{2} \ge 0.0279 + \frac{1}{r_{12}} + \frac{t(1-t)}{2(1+t)}|p_1 - p_2|^2 > 0$ for all $t \in [0, 1/2]$ (immediately ruling out all unnatural-parity bound states below $-1/2$).

## 2026-12-23T07:00Z–07:35Z — Proof design, Lemma 1, and endpoint reductions
- Checked source metadata and abstracts for Hill (1977, J. Math. Phys., OpenAlex W1976175766; Phys. Rev. Lett., OpenAlex W2081536918) and Armour–Richard–Varga (2005, `arXiv:physics/0411204`), and inspected the LaTeX source of Liang (2026, `arXiv:2611.19370v2`, Section 4 Proposition 4.1 and Section 6) for the ground-state decomposition and completion-of-the-square idea.
- Chose the shared codimension-1 subspace $H^1(\mathbb{R}^6) \cap \{G\}^\perp$ with $G = e_0 \otimes e_0$ so that $q_0 \ge 0$ and $q_{1/2} \ge 0$ interpolate linearly to all $t \in [0, 1/2]$ without invoking the HVZ theorem.
- Lemma 1 ($-\frac{1}{3}\Delta - \frac{1}{|r|} + E$): an initial positive-supersolution LP attempt was infeasible; replaced it with Barta's identity using the exact $2s$ function $w_0(r) = r(\frac{4}{3} - r)e^{-3r/4}$ (for $v(4/3) = 0$) and $2p$ function $w_1(r) = r^2 e^{-3r/4}$ ($\ell \ge 1$), plus an explicit 6-term rational Slater witness $z$ solving $L_E z = -u_0 + R$. Exact rational evaluation gave $d_{1/4} \approx 0.41009046 > 2/5$ ($M = 5/2$) and $d_{19/80} \approx 0.052232568 > 0$ (leaving $D_{\mathrm{free}} = \frac{1}{40} + \frac{1}{12 r_{12}^2}$).
- Endpoint $t = 1/2$ antisymmetric ${}^3S^e$: without constraining $f$, the near-null mode of $I - \mathcal{S}$ pushed the Birman–Schwinger ratio above $1$ ($2.298$ / $1.340$). Imposing $f \perp h_0$ and completing the square via rank-one Sherman–Morrison brought the ratio below $1$. Observed the monotonicity identity $\mathcal{R}(s; \alpha, \beta) = |M\alpha + \beta|^2 / (M(1 - Ms)) - |\beta|^2 / M$, so only an upper bound $s_0 \le \overline{s} < 1/M$ is needed.
- Endpoint $t = 1/2$ symmetric ${}^1S^e$: keeping the Hardy term $\frac{1}{12 r_{12}^2}$ in $D_{\mathrm{free}}$ was necessary to reach $M_{\mathrm{pen}} = 1/\overline{d}_G \ge 0.20$ (with $M_{\mathrm{pen}} = 1/7$ the ratio was $1.24$; with $M_{\mathrm{pen}} = 0.30$ it dropped to $0.555$).
- SPD certification: naive interval Cholesky suffered radius blowup; replaced it with a posteriori Cholesky + Gershgorin (Rump's method) at 256-bit precision in `certify_spd_cholesky`.
- Endpoint $t = 0$: Part 2a initially gave $1.222 > 9/8$ with a coarse $S(r)$ bound; splitting $[1/2, 8]$ into 60 subintervals gave $1.0180516 < 1.125$. In Part 2b, bounding $V_0$ by $1/r_j - 1/S(r_{j+1})$ lost $O(h/r^2)$ (top eigenvalue $0.562/0.618$); using monotonicity of $V_0$ ($S$ is $1$-Lipschitz and $S(r) > r$) gave $V_0(r_j)$ and closed both ${}^1S^e$ and ${}^3S^e$ ($m = 92$).

## 2026-12-23T07:35Z–08:20Z — Rigorous enclosures in `verify.py` (attempts and refinements)
- Part 3a ($d_G$ and $s_0$): initial 3D adaptive interval subdivision with Slater $h_0$ and $G_0$ was too loose at 40,000 boxes ($d_G \le 6.478$, $s_0 \le 0.300$). Switched to Gaussian $h_0(\rho) = \pi^{-3/4} e^{-|\rho|^2/2}$ and $G_0 = \frac{1}{12}(e_0(r_1)e^{-3|\rho_2|^2/20} + e_0(r_2)e^{-3|\rho_1|^2/20})$, which separate linearly in $(r_1^2, r_2^2, r_{12}^2)$, and evaluated piecewise-constant Hylleraas triangle integrals in exact integer arithmetic via `fmpz_poly` (scaled by $2^{48}$). Fixed a prototype coefficient error in $|\rho_1|^2 + |\rho_2|^2 = (r_1^2 + r_2^2)/4 + u^2$ and a quadratic-vertex check. Certified $d_G \le [3.22543 \pm 1.69\times 10^{-6}] < 10/3$ ($N = 5120$) and $s_0 \le [0.124723 \pm 1.34\times 10^{-7}] < 1/8$ ($N = 16384$).
- Part 3b ($I_2$ and $I_1$): proved elementary bounds $\phi_2(t) \le \frac{4t^2}{3(1-t^2)^2}$, $I_2(\rho) \le 12\rho + 1152\rho^2$, $I_2(\rho) \le \rho^{-3} + \frac{15}{2}\rho^{-5} + 256\rho^2 e^{-2\rho}$ ($\rho \ge 2$), and $-(8\rho^2 + \frac{32}{5}\rho^3) \le I_1(\rho) \le 0$. Enclosed $I_1$ using an exact-integer monotone lookup table of $\phi_1$ on $[0, 1]$ ($M_t = 4096$, scaled by $2^{40}$).
- Part 3c (kernels): an initial $r_2$-substitution gave severe 0th-order interval blowup (Schur bound $7.58$, ${}^1S^e$ $19.37$, $\varepsilon_w = 1.837$). Replaced it with the $s = |r_1| + |r_2|$ substitution, which removes all $1/|r_1|$ and $1/|r_2|$ singularities and cancels the $D^2/s^3$ terms (corrected $s_{\mathrm{lo}}(a, b)$ to $\max(2|a - b|, \frac{2}{3}(a + b))$). Added $\mathbf{G}_2$ so $L = 2$ is certified directly and Hardy + Schur covers $L \ge 3$.
- Added $O(h^2 + \Delta s^2)$ full-slice cell-average bounds (Hermite–Hadamard for $w_{-1}, w_{-2}, w_{-3}$, Jensen + secant for $\sqrt{X}$, and Popoviciu covariance for $K_{\mathrm{tot}, 1}$ and $K_{Ug, 0}$). This dropped ${}^3P^o$ from ratio $1.0517$ to $0.8010$ and passed every check except $t = 1/2$ ${}^3S^e$, where $\varepsilon_w = 0.05655$ (`avg=0.04907`, `osc=0.007368`) gave $\varepsilon_{\mathcal{R}} = 0.1055$ under the linear $|z|^2 - |\bar z|^2$ bound (`gamma_eff=0.242784`, ratio $1.2826$).

## 2026-12-23T08:25Z–08:38Z — Closing $t = 1/2$ ${}^3S^e$ and verification
- Profiling showed 78% of `K_Ug` runtime was `Fraction` overhead in `_rect_poly_area`. Converted the polygon-area computation to exact scaled integer arithmetic (`_rect_poly_area2_int`).
- Refined `D_v` from `256` to `512` in Part 3b, refined `s_grid` to 290 slices (step $1/64$ on $[1/32, 1]$, $1/32$ on $[1, 3]$), refined `b_grid` to 128 cells (step $1/32$ on $[0, 3]$, $1/16$ on $[3, 4]$, $1/8$ on $[4, 6]$), and subdivided active `K_Ug` cells to $1/64 \times 1/64$ on $[1/32, 2]^2$ and $1/32 \times 1/32$ on the rest of $[1/32, 3]^2$.
- Replaced the linear $|z|^2$ error bound in ${}^3S^e$ with Young's inequality at $\tau = 1/12$: $|z|^2 \le \frac{13}{12}|\bar z|^2 + 13|z - \bar z|^2$, giving $\frac{104}{165}|z_c^T c|^2 - \frac{2}{5}|k_{h,c}^T c|^2$ and $\varepsilon_{\mathcal{R}} = \frac{416}{55}\varepsilon_z^2 + \frac{4}{5}N_k \varepsilon_k$. Also renamed the printed `q_0` label to `s_0` to match `proof.md`.
- AST check on `verify.py`: 0 `assert` statements, 0 float/complex literals, 0 negative-exponent powers, 0 constant-over-constant divisions.
- Ran independent symbolic/numerical check script (`work/indep_check.py`, not shipped): all checks 1a–1e (SymPy), 2a–2b ($\phi_1, \phi_2, I_1, I_2$ bounds), and 3a–3i (3D $L=1$ $K_{\mathrm{ex}}$ diff $3.22\times 10^{-12}$, complex ${}^3S^e$ $\alpha$ diff $8.85\times 10^{-8}$, Sherman–Morrison, ${}^1S^e$ $d_G = 2.954781$ and $s_0 = 0.121371$, $t=0$ identity, $\|\mathcal{S}\| < 1$, `_slo_bounds`, `_rect_poly_area` including 30 exact odd-denominator comparisons, `_tri_int_fmpz`, `_enclose_Ktot_cell_s`, `_enclose_KUg_cell_s`, and `compute_I1_I2_enclosures`) passed.
- Ran `verify.py` from a clean directory (Python 3.13.18, `python-flint` 0.9.0):
  `PYTHONHASHSEED=1 python3 -I -B verify.py --timing > check_output.txt`
  Exit code 0 (139.98 s user, 1.77 s sys, 154.05 s wall; `Part 3a: 3.03s`, `Part 3b: 5.76s`, `Part 3c K_tot: 32.83s`, `Part 3c K_Ug: 104.69s`, `Part 3e: 5.77s`).
  Key results:
  - Part 0: `E(1, 1/4) = -323247/631072 < -1/2` (`Ps^-: -323247/1262144 < -1/4`); $\sigma = 3$ negative check `[-0.00458676 +/- 2.17e-9] < 0`.
  - Part 1: `E=1/4 denom=[0.41009046 +/- 2.90e-9] > 2/5`; `E=19/80 denom=[0.052232568 +/- 3.42e-10] > 0`.
  - Part 2a: `[1.0180516 +/- 5.74e-9] < 9/8 = 1.125`.
  - Part 2b: `t=0 1S^e` `gamma_eff=[0.473398 +/- 2.05e-7]/0.5`, `min_piv=[0.0068582 +/- 3.37e-8]`; `t=0 3S^e` `min_piv=[0.0071075 +/- 2.18e-9]`.
  - Part 2c: unconstrained `t=0 1S^e` `[-13.910 +/- 3.34e-4] < 0`.
  - Part 3a: `d_G <= [3.22543 +/- 1.69e-6] < 10/3`; `s_0 <= [0.124723 +/- 1.34e-7] < 1/8`.
  - Part 3b: `m_k=117`, `max I_2_ub=[1.53915 +/- 3.52e-6]`.
  - Part 3d: `max=[2.49659 +/- 1.37e-6] < 147/32 = 4.59375`.
  - Part 3e: `1D^e` `gamma_eff=[0.366891 +/- 3.66e-8]/0.375`, `min_piv=[0.0034555 +/- 1.42e-8]`; `3D^e` `min_piv=[0.0034555 +/- 1.85e-8]`; `1P^o` `gamma_eff=[0.363704 +/- 1.73e-7]/0.375`, `min_piv=[0.0051272 +/- 3.10e-8]`; `3P^o` `min_piv=[0.0051273 +/- 1.45e-8]`; `1S^e` `gamma_eff=[0.348930 +/- 2.43e-7]/0.375`, `min_piv=[0.010687 +/- 2.73e-8]`; `3S^e` `eps_w=[0.01570 +/- 2.65e-6]`, `eps_R=[0.01369 +/- 3.03e-6]`, `gamma_eff=[0.335243 +/- 3.80e-7]/0.375`, `min_piv=[0.019358 +/- 3.93e-7]`.
  - Part 3f: unconstrained `t=1/2 1S^e` `[-15.223 +/- 1.97e-4] < 0`.
  - Final line: `{"status": "PASS", "problem": "PC-90647", "result": "Exactly one (simple) bound state below threshold for all m_i/m_d in [0, 1]", "milestones_passed": [1, 2]}`.

## 2026-12-23T08:45Z — Determinism check and release freeze
- Re-ran from the clean directory with a different hash seed and `-O`:
  `PYTHONHASHSEED=2 python3 -I -B -O verify.py > check_output_O.txt`
  Exit code 0 (136.94 s user, 1.60 s sys, 189.62 s wall). `cmp check_output.txt check_output_O.txt` confirmed byte-identical output.
- Finalized `proof.md`, `README.md`, `issue_draft.md`, and `log.md` (verified all 44 Arb display intervals in `proof.md` match `check_output.txt` verbatim, all 21 equation tags unique with no missing references, balanced LaTeX delimiters, and zero float leaks across all 162 division lines in `verify.py`).
- Packaged the 6 files (`README.md`, `proof.md`, `log.md`, `verify.py`, `check_output.txt`, `issue_draft.md`) covering both Milestone 1 and Milestone 2.
