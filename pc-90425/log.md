# Work Log — PC-90425

All timestamps are UTC. Paths are relative to the working directory.

## 2026-12-23T09:51Z — Problem intake and prior-art check
- Read the PC-90425 problem statement (proposal issue #3500, `q = 1`, `0 < s < 1`, `f_0(x, v) = C(s) L^{-s} (-E)_+`, units `4 pi G = 1`, `Psi = -U_0`, `Psi(0) = 1`, `Psi'' + (2/r) Psi' = -r^{-s} Psi^{(5-s)/2}`, `R` first zero of `Psi`).
- Searched the web and arXiv (plus Zenodo, aiXiv, AIRR, lefttosolve, hexagonmath) for prior rigorous proofs of the radial-orbit instability or exponentially growing modes for anisotropic gravitational Vlasov-Poisson steady states and generalized polytropes (including 2023-2026 work by Hadzic, Rein, Schrecker, Straub, Lin, Zeng, Lemou, and Moreno-Rioseco-Van Den Bosch arXiv:2305.05749). No rigorous proof of an exponentially growing mode for generalized polytropes was found.
- Downloaded and read primary sources:
  - E. V. Polyachenko, V. L. Polyachenko, I. G. Shukhman (2011), arXiv:1104.0741 (full LaTeX source `pp_arxiv.tex` and abstract page; DOI `10.1111/j.1365-2966.2011.19164.x`, verified via Crossref: MNRAS 416(3), 1836-1843, 2011). Verified compiled equation numbering in Section 2: `(2.1)` full integral equation, `(2.2)` kernel `Pi`, `(2.8)`-`(2.12)` slow-mode equation, `(2.13)`-`(2.14)` `s = 0` limit, `(2.20)` corrected asymptotic, Section 3 `(3.1)`-`(3.3)`, and Appendix A `(A1)`-`(A16)`.
  - P. L. Palmer and J. Papaloizou (1987), MNRAS 224(4), 1043-1053 (DOI `10.1093/mnras/224.4.1043`, verified via Crossref; full 11-page PDF from NASA ADS, `https://articles.adsabs.harvard.edu/pdf/1987MNRAS.224.1043P`, text extracted and read; pages 9-10 inspected visually to confirm Table 1 entries for models B and C and the printed `t_D` formula on p. 1052).
  - Checked abstract metadata only for arXiv:2305.02098 (G. Rein, Class. Quantum Gravity 40, 193001, 2023), arXiv:1007.4095 (M. Lemou, F. Mehats, P. Raphael), and arXiv:2305.05749 (M. Moreno, P. Rioseco, H. Van Den Bosch; isotropic decreasing-in-E steady states only). None of these three are relied upon in `proof.md`.

## 2026-12-23T09:53Z — Analytical structure and function-space dichotomy
- Checked the literal weighted space `X = {g : int |g|^2 / |d_E f_0| dx dv < inf}` (`|d_E f_0| = C(s) L^{-s}`). Because `d_L f_0 = -s C(s) L^{-s-1} (-E)_+` and `dx dv ~ L dL dE`, for any non-radial potential `U` on `B_R` the `L`-integral of `|g_hat|^2 L^alpha` scales as `int_0 L^{alpha - 2s - 1} dL`, diverging for every `alpha <= 2s` (in particular `alpha = s`, i.e. `X`). Proved that `U_{n_1, n_2}(E, 0, L_hat) = 0` for all `n_1` and `n_2 != 0` forces `U` to be purely radial a.e. on `B_R` via completeness of `{cos(m w_1)}` (and `sin((m+1/2)w) - sin((m-1/2)w) = 2 sin(w/2) cos(m w)` for odd `n_2`).
- Identified the sharp well-posed family `X_alpha = L^2(Omega_0, L^alpha dx dv)` for `alpha in (2s, 2)` (canonically `alpha = s + 1`, equivalent to weight `[C(s) L^{-s}(1 + s L^{-1})]^{-1}`, reducing to `|d_E f_0|^{-1}` at `s = 0`): `B_1 : X_alpha -> dot H^1(R^3)` is compact by Hardy's inequality and Rellich-Kondrachov; `B_2 : dot H^1(R^3) -> X_alpha` is bounded; `L_alpha = -T_alpha + B_2 B_1` generates a `C_0`-group; `M(lambda) = B_1 (lambda + T_alpha)^{-1} B_2` is compact, holomorphic on `{Re lambda > 0}`, `O(1 / Re lambda)`, and self-adjoint for real `lambda = gamma > 0` via velocity reversal and a `C_c^inf(Omega_0)` cutoff of `f_0`. Letting `alpha -> 2s^+` gives `g_hat in L^p(R^6)` for all `1 <= p < 2/(1+s)` and `rho_g in L^{q_tilde}(B_R)` for all `1 <= q_tilde < 6/(3+2s)`.
- Proved radial (`ell = 0`) absence of growing modes for all `s in [0, 1)` and `Re lambda > 0` via the ground-state identity with `zeta_0 = r v_r`, `-D^2(r v_r)/(r v_r) = rho_0(r) + U_0'(r)/r`.
- Proved finite radius `R(s) in (2, inf)` directly from `n = (5-s)/2 < 3 - s` (so `m'(r) >= 2^{-n} r^{-1} m(r)^n` on `[1, S/2]`), uniform radial frequency bound `Omega_1 >= (1/2) sqrt(m(r_+)/r_+^3)`, sharp harmonic-secant lower bound `Delta psi - pi/2 >= pi beta(r_+) L / (8 sqrt(2) B^{3/2})`, and a 3-case concavity upper bound `Delta psi <= pi / sqrt(1 + min(mu_1, mu_2))` using `W(y) = U_0(1/y)` (replacing an earlier `arcsin`-based 3-case split after catching a midpoint detail `w_+/2 < (w_- + w_+)/2` and noticing the simpler `L^2 (y_+ - y_-)^2 < L^2 (y_+^2 - y_-^2)` bound).
- Derived the explicit upper bound `gamma_+(s) = (3/16) s (C(s)/C(s+1)) N_s` using the `u_1 = U_0'` ground-state identity, and caught and corrected a missing `1/u_1` factor in the auxiliary `s r^{1-s} Psi^n` term while drafting Lemma 6.1 (yielding `s r^{1-s} Psi^n / u_1 >= s(3 - s) Psi^n` via `u_1 <= r^{1-s}/(3-s)`).

## 2026-12-23T10:00Z–10:20Z — Exploratory cross-checks (non-certified, not used in proof)
- Exploratory ODE integration (`q = 1`): `R(0) = 5.35528`, `R(0.1) = 5.56772`, `R(0.5) = 6.74353`, `R(2/3) = 7.48839`, `R(1) = 10.06955`.
- Exploratory slow-mode operator eigenvalues (Legendre basis in `r/R`, `N = 35`, after fixing float cancellation near `r = 0` by integrating `1 - Psi` directly):
  - `s = 0, ell = 2`: `3.7825, 1.0294, 0.4761, 0.2638, 0.1623, 0.1071` vs. arXiv:1104.0741 Table 1: `3.7851, 1.0301, 0.4762, 0.2637, 0.1621, 0.1068`.
  - `s = 1/3` (model C): undressed slow-mode `sigma = [3.24695, 0.04300, 0.00290, 0.00036]` vs. PP87 Table 1 `[3.1105*, 0.0377, 0.0020, 1.8e-4]`; PPS11-corrected (`Omega = 0.08`) `sigma = [0.24038, 0.01841, 0.00199, 0.00030]`.
  - `s = 2/3` (model B): undressed slow-mode `sigma = [2.81152, 0.45763, 0.14604, 0.05954]` vs. PP87 Table 1 `[3.0711*, 0.4945, 0.1497, 0.0569]`; PPS11-corrected (`Omega = 0.08`) `sigma = [0.77255, 0.27414, 0.11248, 0.05129]`.
- Symbolic checks (SymPy): confirmed `det(J) = L sin(iota)` for the 6x6 orbital-coordinate Jacobian, `int a_0^2 = 1/10`, `int a_2^2 = 3/20`, `P_2` azimuthal average `P_2(t) P_2(x_3)`, and `-T^2(r v_r)/(r v_r) = U_0''(r) + 3 U_0'(r)/r`.
- Raw 3D Cartesian PDE Laplace-integral cross-check on a tilted orbit (`s = 2/3` model cusp `U_0(r) = -1 + 0.25 r^{4/3}`, `E = -0.5`, `L = 0.15`, `gamma = 0.5`, `iota = 0.7`, `phi_0 = 0.3`, Simpson quadrature `N_tau = 4000`, `T_max = 32/gamma`):
  - `E` part: action-angle `0.0169904130`, raw 3D `0.0169904141` (relative difference `6.316e-08`).
  - `L` part: action-angle `0.0021883031`, raw 3D `0.0021883032` (relative difference `7.481e-08`).
- Noted that as `s -> 0` with `gamma = exp(-c/s)`, the isotropic static response `M_{2, E}^{(0)}(0)` remains `O(1)` (exploratory `max eig(K_0) = 0.447818`); the bonus sharp `s -> 0` asymptotic is deferred and not claimed in this submission.

## 2026-12-23T10:15Z–10:38Z — Rigorous verifier and proof packaging
- Wrote standalone `verify.py` (only `fractions`, `sys`, and `python-flint` `arb`/`arb_mat`/`fmpq`/`ctx` at `ctx.prec = 128`; zero float literals, zero `assert`s):
  - Part A: exact rational identities/prefactors and `arb` consistency checks (`C(0)`, `C(1)`, 6x6 Jacobian at 3 rational sample points).
  - Part B: order-12 Volterra contraction enclosure on `[0, 1/4]`, order-8 validated Taylor stepping (`h = 1/128`) while `Psi > 1/64` and coarse lower bound `> 1/128`, and 1st-order monotone tail stepping (`h = 1/4096`) across `R`. Added defensive guards for `p_hi` straddling `0`, positive numerator check on the grid `-G''` bound, and explicit `L_0` requirement checks.
- Ran `python -I -B verify.py` and `python -I -B -O verify.py` in a clean copy directory; both exited 0 and matched `check_output.txt` byte-for-byte (~1.4 s):
  - `s = 0`: `R in [5.35522, 5.35547]`, `m(R) in [2.18719, 2.18720]`, `M_0 <= 4.3494`, `theta_0 <= 0.5210 < 1`, `gamma_+(0) = 0`.
  - `s = 2/3`: `gamma_* in (10^-26, 0.36874)`, `gamma_+/Omega_D <= 8.1175`.
  - `s = 1/3`: `gamma_* in (10^-46, 0.11459)`, `gamma_+/Omega_D <= 1.7638`.
  - `s = 3/20`: `gamma_* in (10^-98, 0.04692)`, `gamma_+/Omega_D <= 0.6200`.
  - `s = 1/10`: `gamma_* in (10^-145, 0.03079)`, `gamma_+/Omega_D <= 0.3918`.
  - `s = 1/100`: `gamma_* in (10^-1346, 0.00302)`, `gamma_+/Omega_D <= 0.0360`.
