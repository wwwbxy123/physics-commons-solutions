# Work Log — PC-13008

All timestamps are UTC on 2026-12-23. Paths are relative to the submission directory (exploratory scripts lived in a separate local working directory outside the submission package).

## 2026-12-23T12:31Z — Problem inspection and literature retrieval

- Read the authoritative statement of PC-13008 (ID `PC-013008`, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-13008`): `research_frontier`, E3, `partially_resolved`, `verification: expert`, no milestones, no official checking program.
- Downloaded and inspected the abstract pages and LaTeX sources of eight arXiv papers (verifying exact theorem/lemma/proposition numbering, including shared `thm` counters and checking for commented-out blocks):
  - `arXiv:2603.10378v1` (Angelopoulos–Kehle–Unger, 2026)
  - `arXiv:2410.16234v2` (Angelopoulos–Kehle–Unger, 2024/2026)
  - `arXiv:1709.09137v2` (Gajic–Luk, 2017/2019)
  - `arXiv:1509.06568v1` (Gajic, 2015)
  - `arXiv:1512.08953v1` (Gajic, 2015)
  - `arXiv:1807.03802v2` (Angelopoulos–Aretakis–Gajic, 2018/2021)
  - `arXiv:1712.09977v2` (Angelopoulos–Aretakis–Gajic, 2017/2021)
  - `arXiv:1307.6800v1` (Murata–Reall–Tanahashi, 2013)
- Key literature finding: `arXiv:2603.10378v1` Theorem 5.11 and `arXiv:2410.16234v2` Theorem 1 prove only the integrated flux bound `int_tau^infty (d_v phi)^2 dv <= C eps^2 tau^{-3+delta}`, not the pointwise `sup v^2 |d_v phi|_{H^+}| < infty` required by `arXiv:1709.09137v2` Theorem 5.2 (noted in `arXiv:2410.16234v2` Remark 3.8). Also `arXiv:2603.10378v1` §5.1.1 fixes reference values `r_circ = 100 M_0` and `r_end = M_0 / 2`, and §1.2.1 states that the existence of data leading to any singularity at `CH^+` remains open even for the linear wave equation on extremal Reissner–Nordström (ERN).
- Checked `arXiv:1709.09137v2` §6.2 `(A1)` and Proposition 7.2: `|d_v r| <= C v^{-2}` (not `(v + |u|)^{-2}`), and `int v^2 (d_v log(Omega/Omega_0))^2 dv <= C_M` (Theorem 5.1 omits the factor `M` present in `(A1)`).

## 2026-12-23T13:04Z–13:30Z — Exploratory linear ERN scaling hierarchy and dead ends

- Initial hypothesis: a `V^2 log|V|` or `V^3 log|V|` singularity in `phi` at `CH^+` (from the `v^{-2} log v` horizon tail), or a nonlinear `M_B(u) - M` far-region logarithmic mismatch. Both turned out to be false: in the exploratory SymPy `(q, v)` scaling hierarchy through `n = 4` (four basis cases `H_0 = 1`, `I_0 = 1`, `beta_{30} = 1`, `b_{20} = 1`), all `CH^+` logarithms at `w^2`, `w^3`, and `w^4 log^{2,3}(1/w)` cancel identically, and the first surviving singularity is at `w^4 log(1/w)`. Likewise, near `I^+`, `kappa = 1 + 2(M_B(u) - M)/r + O(r^{-2})` cancels `1 - 2 M_B(u)/r` to give `lambda = 1 - 2M/r + O(r^{-2})`.
- Early SymPy bugs encountered and corrected in scratch scripts: `meijerint_definite` error and `sp.apart` generator error on `log(z + 1)` (replaced with explicit rational/log antiderivatives and dummy symbols); order-of-substitution slip converting `v -> t` in exterior matching (corrected to `a_{30} = -8`, `a_{41} = 72` for the `H_0` basis); unfactored `(z + 1)^2` and spurious `L^3: 28` from `.coeff(u, 0)` dropping `log(u)` (fixed via `zeta = z + 1` and dummy log symbol).

## 2026-12-23T13:30Z–14:05Z — GNC lifting, Theorem 1, and formal nonlinear scaling

- Formulated Gaussian null coordinates `tilde_V(u, v) = -int_v^infty Omega^2(u, v') dv'` (Theorem 2), eliminating the one-derivative loss in the double-null lapse. Replaced an initial `SO(3)` / strong-causality idea for Theorem 2(b) with geodesic continuity in a geodesically convex normal ball plus a parallel-transported frame (Lemma 2.3), requiring no strong causality, spherical symmetry, or field equations on the extension.
- Derived Theorem 1: characteristic Duhamel decomposition against anchored ERN in eschatological gauge, `T psi` decay along `u = v + v^{1/2}`, `d_v psi|_{H^+} = M^2 H_0 v^{-2} + O(v^{-9/4+delta})`, `|d_v^2 psi|_{H^+}| = O(v^{-3/2+3*delta/4})`, Hölder interpolation with `alpha_0 = 1/12 < (1/4 - delta)/(11/4 - delta/4)` for `delta in (0, 1/100)`, interior Hölder propagation, and non-unique `C^{2,1/12}_{loc}` EMSF extensions via `arXiv:2603.10378v1` Proposition 3.3.
- Ran exploratory SymPy nonlinear scaling computation through `O(H_0^2 p^3)` (`X_2, W_2, X_3, W_3`) and `O(H_0^3 p^4)` (`P_3^{NL}, P_4^{NL}`) with symbolic `b_{20}, d_2, a_3, b_3, beta_{4,1}^{NL}` (after replacing `sp.series` and `sp.integrate` with truncated polynomial arithmetic and explicit partial-fraction integration). All five EMSF residuals vanished identically, and all `CH^+` logs vanished through `k + m <= 3` in `X_NL, W_NL` and `k + m <= 4` in `phi_NL` except `beta_{4,1}^{NL}` at `w^4 log(1/w)`.

## 2026-12-23T14:17Z–14:25Z — Rigorous Laplace/Volterra and `(q, w)` interior ansatz

- Replaced a plan to differentiate the 1D Volterra equation directly on `i*R` with a horizontal-ray Volterra contraction in `S_{3*pi/4}` plus Cauchy estimates, and abandoned trying to identify the numerical constant `c_{0,2}` via integer-relation search after verifying that all 11 real integration constants (plus `gamma, zeta(2), zeta(3), zeta(4), mu_2, mu_4, nu_2, nu_4`) cancel symbolically in `beta_{30}` and `beta_{41}`.
- Fixed a factor-of-2 typo in the first draft of `alpha, beta` (`f_1/4 +- 2 f_1'` instead of `f_1/4 +- f_1'`, since `u_B'(0) = 1/4`). Obtained `Psi_H: (H_0, I_0, b_{20}, beta_{30}, beta_{41}) = (1, 0, 1/2, -2, +12)` and `Psi_I: (0, -1, 1/2, -3, +18)`.
- Replaced the `(q, v)` interior ansatz with the symmetric `(q, w)` ansatz in `S = q + w`, eliminating all `log w` from `Q_1, Q_2, Q_3, Q_4^{reg}`. Fixed an omitted `(4/3) H_0 (-2 L_w + 1)` term in the `n = 3` `q`-jet matching (from `(4/3) H_0 v` with `v = 1/w - 2 L_w + 1 - w`). Obtained `c_sing = 12 H_0 - 18 I_0 + beta_{41} = 24 H_0 - 36 I_0` (so `d_r^4 phi = -576 M^{-4} H_0 log((M - r)/M) + O(1)` when `I_0 = 0`).

## 2026-12-23T14:39Z — Prior-art and existing-submission checks

- Fetched `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json`: 3,015 solutions total; 0 matches in `solutions` for `PC-13008` / `PC-013008`, `1709.09137`, `2603.10378`, `2410.16234`, or extremal Cauchy horizon (`2410.16234` appears once in `problems` as a background source; the only substring hit for `13008` in `solutions` was entry `404`, Problem 53, citing `2606.13008v1`). A refreshed check at `2026-12-23T16:05Z` (3,099 solutions, 713 problems) likewise found 0 competing matches.
- Web/literature searches for `"extremal Reissner-Nordstrom" "Cauchy horizon" "2026" regularity`, `"PC-13008" openrsi`, and preprint servers (including checking `arXiv:2507.03581` on regular black holes, `arXiv:2512.23629`, `arXiv:2511.23242`, `arXiv:2412.17927`, `arXiv:2408.05257`, and Zenodo/aiXiv/AIRR/Hexagon/LeftToSolve): no competing solution or prior-art scoop found. Also checked the `Miethke` footnote in `arXiv:2603.10378v1` §1.2.1 (listed in its bibliography as a 2026 personal communication on higher `l`-modes; a 1-page June 2025 ICMS talk abstract, `https://icms.ac.uk/wp-content/uploads/2025/06/Benedikt-Miethke.pdf`, *Inside Out: a story of extremal black hole interiors*, announces upcoming work with no stated theorem, exponent, or preprint, and INSPIRE lists only `arXiv:2408.05257`).

## 2026-12-23T14:43Z–14:48Z — Non-proof-critical numerical sanity checks and `verify.py`

- **80-digit `mpmath` ODE check (non-proof-critical):** integrated `y^2 h'' + (2y + s(1+y)^2) h' + s(1+y) h = 0` via direct Taylor-series recurrence (`N = 120`, `y0 = s/220`, `M = 65`, `dt = min(y/10, 2*A0/B0, 1 - y)`; an earlier `dt = y/3` run suffered `(1/3)^65 ~ 1e-31` truncation at `s = 1e-10..1e-12`, and `mp.odefun` at `tol = 1e-35` was slow due to stiffness at `s/y = 150` though it agreed on completion) at `s = 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12`:
  - `m(s)` extracted `s^4` constant-term estimates in `log s` from the 5 consecutive pairs of the 6 `s` values, eliminating the `s^3` constant (9 decimal places): `-0.458654627`, `-0.458575297`, `-0.458565072`, `-0.458563791`, `-0.458563634`.
  - Fitted `c0_2 = -1.521701568872553172`, `c0_3 = -2.5091706210180115177`, `CW4 = -3.115547784266829`.
  - `W` residual `err / s^4` at `s = 1e-7, 1e-8, 1e-9`: `0.05141221224`, `0.009215173239`, `0.001343228503`; scaled `err / (s^5 |log s|^5)`: `0.4726`, `0.4345`, `0.3514`.
- **50-digit `mpmath` `(q, w)` and Hankel check (non-proof-critical):**
  - `(d_q d_w psi_app - K_w psi_app) / (s^3 |log s|^3)` at `q = 0.7 s, w = 0.3 s` for `s = 1e-2, 1e-3, 1e-4, 1e-5`: `-0.56091996`, `-0.65317841`, `-0.70502846`, `-0.7375229`.
  - `psi_app(0, w) - psi_H(v(w))` at `w = 1e-5`: `-1.5735033e-21` (`diff / (w^5 |log w|^4) = -0.89562229`).
  - Hankel `s^3 (log s)^2` branch-cut quadrature difference at `v = 100`: `1.27447e-57`.
- **Standalone exact verifier `verify.py`:** written using only `from __future__ import annotations` and `from fractions import Fraction` (zero floats, zero `assert`s). First run caught a free-constant count typo (`12` vs `11 = 4 + 4 + 3`); fixed to `11`, and separated 5 internal precondition checks into `_guard()` so `CHECK_COUNT` counts only the 621 mathematical checks.
- **Clean-directory replay at 2026-12-23T14:47:55Z** (Python 3.13.18, single thread, isolated empty working copy containing only `verify.py`):
  - `python3 -W error -I -B verify.py` -> exit `0`, `0` bytes stderr, `0.326s`.
  - `python3 -I -B -O verify.py` -> exit `0`, `0` bytes stderr, `0.396s`.
  - Second Python 3.13.18 interpreter (`-W error -I -B verify.py`) -> exit `0`, `0` bytes stderr, `0.383s`.
  - All three outputs byte-identical (`cmp` exit `0`); copied verbatim to `check_output.txt` (Part 1: 92, Part 2: 113, Part 3: 188, Part 4: 178, Part 5: 50; total: 621 exact checks).

## 2026-12-23T14:57Z–15:25Z — Proof drafting, rigor review, and packaging

- Completed `proof.md` (§§1–6 and References), `README.md`, `issue_draft.md`, and `log.md`.
- During review of §§1–3, tightened: restriction of `M_int` to `U_- x S^2`, two-sided closedness of `S`, and `delta_I' < delta_I` in Lemma 2.3; open box `W_lambda` and variational ODE note in Theorem 2(b)(2); `u_ref = -max(1, 2 r^*_GL(M/2))` in §3.5 (ensuring `r_0(u, 1) > M/2` for arbitrary `M > 0`); and choosing `a_0 >= 0` prior to defining `phi_a` in the non-uniqueness family of Theorem 1(2).
- Also verified in §4 that the interior `q`-jets of `psi` at `q = 0` follow directly from the exterior decomposition by smoothness of `psi` across `H^+`, avoiding any separate interior extension of the seeds or `tilde_psi`.
- Decided `Claim: partial result`: Theorems 1–3 and Proposition 4 are completely proved; the fourth-order nonlinear exterior/interior remainder estimate (Conjecture 1) is left explicitly open.
- Parsed all displayed formulas (`h_1..h_8`, `K_0, K_1`, `Q_2, Q_3, Q_4^{reg}`, `F_H^{(0)}, F_I^{(0)}`, `X_3, W_3`, `K_{2,3}`, `P_4^{NL}`) directly from `proof.md` and confirmed exact algebraic equality against `verify.py` and their PDEs/ODEs. Fixed a date typo in reference `[6]` (`10 Jul 2018`), tightened `O(zeta^2 |log zeta|)` and the exterior overlap `p << y << L_v^{-1}` in §5.1, added the explicit `p^4 X_{0,1} P_3^{NL}` term in `phi_NL` (zero `CH^+` logs for `k + m <= 4`), and added 12 explicit `require()` checks to `verify.py` covering the constant terms of `log alpha(s)` and `m(s)` (including `C_{alpha,4}`, `C_{m,4}`), `C_3` and `b_{30}` for `Psi_H, Psi_I`, compact `X_3`, `K_{2,3}`, and the full `P_4^{NL}` formula with `a_3, b_3` (plus `X_{0,1} P_3^{NL}` in `phi_extra`).
- **Clean-directory replay at 2026-12-23T15:23:55Z** (Python 3.13.18, single thread, fresh empty working copy containing only `verify.py`):
  - `python3 -W error -I -B verify.py` -> exit `0`, `0` bytes stderr, `0.822s`.
  - `python3 -I -B -O verify.py` -> exit `0`, `0` bytes stderr, `1.274s`.
  - Second Python 3.13.18 interpreter (`-W error -I -B verify.py`) -> exit `0`, `0` bytes stderr, `0.899s`.
  - All three outputs byte-identical (`cmp` exit `0`); copied verbatim to `check_output.txt` (Part 1: 92, Part 2: 113, Part 3: 197, Part 4: 178, Part 5: 53; total: 633 exact checks).

## 2026-12-23T16:26Z–16:33Z — Revision after independent adversarial review

- **Fixed Lemma 2.3 causal-to-timelike perturbation (`proof.md`, §2.3):** the linear shift `alpha(t) + eps (t - t_0) e_0` can fail to be timelike when `(t - t_0)(d_0 g_tilde)(alpha', alpha')` dominates `2 g_tilde(alpha', e_0)`. Replaced it on `[a, b]` with `alpha_eps(t) = alpha(t) + eps h(t) e_0`, `h(t) = exp(K(t - a)) - 1`, `K > max(L_g V_alpha / (2 kappa_1), 2 L_g V_alpha / kappa_0)` on a closed Euclidean ball `K_alpha` inside `O` (with `eps L_g h(b) <= kappa_1`), proving both strict timelikeness and future-directedness for all `t in [a, b]`. Also noted `X(a) = 0, X'(a) = alpha'(a)` for small `t > a`, and stated `tau_tilde([0, lambda_*)) subset iota(U_- x S^2)` and `p_* not in iota(U_- x S^2)`.
- **Preprint disclosure and clarity edits:** labeled `[1]` (`arXiv:2603.10378v1`) explicitly as an unrefereed preprint in `proof.md`, `README.md`, and `issue_draft.md`, noting that Theorem 1 depends on `[1]` plus published `[3]` and `[6]`, whereas Theorem 2 and Proposition 4 are self-contained and Theorem 3 relies only on published `[6]`. In `proof.md`: clarified `nu_id(u_{H^+}, v_id) < 0`, renamed the ERN coordinate to `U_GL` to avoid overloading `U(u_id)`, shrank `delta_2` using the uniform `C^1` bound on `hat_Omega_a^2` with `delta' = (1/2) delta_2 min_I hat_Omega_inf^2`, integrated by parts on `{|V_tilde| > eps}` before sending `eps -> 0+`, stated the Hausdorff gluing onto `U_- cup ((u_1, u_0') x [0, delta'))` and `C^2`-isometry phrasing in Theorem 1(2); specified `E_1` reflection and `lim_{iota -> 0+} N_1^eps[w_{R,iota}; s] = N_1^eps[w_R; s]` and the rectangle `[s_u, s_u + R] x [s_v, s_v + R]` in Lemma 3.2; clarified `-inf < u_a < u_b <= u_0`, bounded Lipschitz domain, `||(d iota)^{-1}|| <= C` via `|det d iota|`, `(a, b) != (0, 0)` and `h_{a,b}(t) -> 0` as `Re t -> +inf`, smooth zero-extension of `d_v Psi_chi(., 0)` for `v < v_min`, and `[5]` covering slowly rotating extremal Kerr–Newman; in Proposition 4 / §5.1, wrote `O(zeta^2(|log zeta| + L_v))` with `p L_v << y << L_v^{-1}`, defined `alpha_{40} = (3/2) a_3 + (3/2) b_3 - 1/6`, noted the `(5/2)(a_3 - b_3)` shift for exact `zeta`, clarified `phi_NL` as the `H_0^3`-coefficient through `p^4`, and added the structural argument ruling out `L_w^j` (`j >= 1`) for `k > k_max, m < 0, k + m <= k_max`; removed trailing punctuation on bare URLs in References and added DOI `10.1142/S0219891619500012` to `[7]`. Tightened `Result:` in `issue_draft.md` below 1,400 characters (moving secondary details into `Notes:`).
- **Verifier tightening (`verify.py`):** removed unused `Poly.vars()`; added explicit `require()` checks for `a_{30} - b_{30}` and `a_{41} + 3 b_{30}` of `Psi_H, Psi_I` (`-40/3, 223/2, -34/3, 205/2`), `P_1, P_2` matching `Q_1 + Q_2` at `(H_0, I_0) = (1, 0)`, `alpha_{40} = (3/2) a_3 + (3/2) b_3 - 1/6`, and inside `ch_logs` the `k > maxk, m < 0` structural condition, `ex_p.min_deg("p") >= 0`, and looping `j` up to `max(maxk, ck.max_deg("Lw"))` (15 additional checks, 648 total).
- **Final clean-directory replay at 2026-12-23T16:31:30Z** (Python 3.13.18, single thread, fresh empty working copy containing only `verify.py`):
  - `PYTHONHASHSEED=1 python3 -W error -I -B verify.py` -> exit `0`, `0` bytes stderr, `0.493s`.
  - `PYTHONHASHSEED=2 python3 -I -B -O verify.py` -> exit `0`, `0` bytes stderr, `0.649s`.
  - `PYTHONHASHSEED=3` second Python 3.13.18 interpreter (`-W error -I -B verify.py`) -> exit `0`, `0` bytes stderr, `0.479s`.
  - `PYTHONHASHSEED=4` second Python 3.13.18 interpreter (`-I -B -O verify.py`) -> exit `0`, `0` bytes stderr, `0.660s`.
  - All four outputs byte-identical (`cmp` exit `0`); copied verbatim to `check_output.txt` (Part 1: 92, Part 2: 113, Part 3: 201, Part 4: 178, Part 5: 64; total: 648 exact checks).
