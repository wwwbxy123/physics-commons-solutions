# Work Log — PC-985

All timestamps are in UTC (2026-12-23).

## 2026-12-23T19:04Z — Problem intake

- Read PC-985 (`PC-000985`, `research_frontier`, E2, `type: conjecture`, `verification: expert`, `status: open`, no milestones, `checked: 2026-11-30`): *Generalized second law beyond leading order for geometric horizon cuts* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-985`).

## 2026-12-23T19:05Z–19:20Z — Prior-art and competing-submission checks

- **GitHub issues (read-only, 2026-12-23T19:05:26Z):** `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 50` for `"PC-985" OR "PC-000985"`, `"2405.00847"`, and `"Faulkner" "Speranza"` — all returned `[]`.
- **Physics Commons `commons_contributions.json` (2026-12-23T19:05:26Z):** 3,148 solutions. Word-boundary search across `problems`, `solutions`, `revisions`, `reviews`, `activity` for `PC-985`, `PC-000985`, `2405.00847`, `speranza`, and `generaliz/sed second law` returned 0 matches.
- **Primary arXiv sources inspected:**
  - `arXiv:2405.00847v2` (Faulkner & Speranza, 1 May 2024, rev. 12 Aug 2024; JHEP 11 (2024) 099, `10.1007/JHEP11(2024)099`): read LaTeX source and rendered PDF text (§2, §3.1, §3.3, §4.1–4.2, §5, §6, §7, Appendix A); verified exact equation numbers and conventions (`U_lambda(s) = exp(i s P_lambda)`, `h_B - h_{C_lambda} = 2 pi P_lambda`, Eqs. (2.2), (2.8)–(2.14), (3.3)–(3.10), (3.45)–(3.57), (4.29)–(4.35), (5.9)–(5.32), (6.17)).
  - `arXiv:2209.10454` (CPW, JHEP 04 (2023) 009): checked Eq. (3.4) scaling `eps^{1/2} g(eps x)`.
  - `arXiv:2306.01837` (JSS, JHEP 12 (2023) 020): checked slowly-varying wavefunction / sharply-peaked Fourier transform discussion.
  - `arXiv:2202.03357` (Longo & Witten, PAMQ 19 (2023) 2501–2523): checked Eq. (13) (Kosaki variational formula) and §5 (finite continuous entropy criterion `tau(|rho log rho|) < inf`).
  - `arXiv:2412.01903v3` (Kirklin, JHEP 07 (2025) 192): abstract; relational dynamical cuts with free-energy term.
  - `arXiv:2611.29415v2` (Lin & Mondal, `10.66977/xsci.2611.005w`): abstract; fixed exterior algebra, fluctuation theorems under channel assumptions.
  - `arXiv:2601.07915v1` (Chandrasekaran & Flanagan): abstract and HTML §1.3; extends phase space by doubled corner edge modes `(Gamma_0^±, Upsilon_0^±)` and conjugate charges to build nested algebras, distinct from FS's unextended geometric-cut algebras.
  - `arXiv:2404.00718v3` (Ali & Suneeta, PRD 111, 024015 (2025)): abstract; observer per wedge/partial Cauchy slice.
  - Recent citers (abstracts checked, none settles PC-985): `2612.37167v1`, `2612.11891v1`, `2612.31257v1`, `2512.04435`.
- **Citation indices:** INSPIRE citers of `2405.00847` (recid 2782871, 67 total) and `2412.01903` (recid 2855417, 23 total); additionally inspected abstracts of `2601.07910`, `2601.03353`, `2601.03356`, `2607.09242`, `2608.14523`, `2612.07888`, `2605.13576`, `2604.02228`, `2412.15502`, `2405.00114`, `2611.11920`, `2611.11760` (none settles PC-985). OpenAlex citers of `2405.00847` (W4404508745, 76 total, top 30 checked) and `2412.01903` (W4413072921, 32 total, top 30 checked).
- **Adjacent unrefereed deposits:**
  - `ARR-2026-1ES13G55009BAS40` v1 (16 Dec 2026, L. Eriksson, `10.5281/zenodo.25276856`, concept `10.5281/zenodo.25276855`): PDF inspected (§1, §§4–7). Finite-dimensional `M_d(C)` Petz kernel (Thm 3, Eq. (30), Eq. (35)), MGF obstruction (Thm 3(c)(iii)), half-bounded UCP sandwich (Thm 1), nested semifinite GSL and separate-dressing cap (Thm 4), and §7 open problem 2 on `sech` operator monotonicity. Does not prove an HSMI/Type `III_1` violation or analyze FS's `O(eps^2)` truncation vs. remainder. Companion `ARR-2026-0N2TAJ6E0X876A57` (16 Dec 2026) and `ARR-2026-5BJDY6QKSH9QBTQS` (11 Dec 2026, Type III split inclusions) also checked in AIRR metadata; neither settles PC-985.
  - Zenodo `24763739` (concept `24763738`, 2 Dec 2026, Anonymous, `10.5281/zenodo.24763739`): PDF inspected; addresses FS §6 OVW conjecture, states FS's semiclassical GSL is untouched.
  - `hexagon:2612.04908v1` (20 Dec 2026, Whetstone Math): abstract page inspected; single-algebra CLPW Type `II_1` second-order BKM information geometry and entropy-precision frontier.
  - Zenodo `19983239` (concept `19983238`) and `19708889` (2 May 2026, K. Remondière): ECI v6, retracted/reduced to conditional on Conjecture M1-C (not relied upon).
- **Other registries:**
  - `open-quantum-problems.vercel.app/p/G8`: listed Open.
  - Palomar API (`trust=all`, 7 queries + `recent.json`, 618,919 bytes): 0 relevant hits.
  - `mathpreprints.org` (live sitemap, 419 entries; new entries `LKDSZ.BPWJV`, `VLPFV.BXVZT` checked): 0 relevant hits.
  - Zenodo (`AND` queries: `"generalized second law" AND "crossed product"`, `Faulkner AND Speranza`, `"2405.00847"`, `"generalized second law" AND "horizon" AND "semiclassical"`): only the deposits noted above; `24720468`/`24719346` (filtered Hermitian operator pencils) and `24055765`/`24999456` unrelated.
  - Hexagon search (3 queries): only `2612.04908v1` adjacent.
  - aiXiv search (4 queries): 0 relevant hits.
  - LeftToSolve (`/solved`, `/papers`): 0 relevant hits.
  - Live AIRR search index (`https://airr.science/assets/search-index.json`, checked 2026-12-23T20:06Z, 2,900 items): only `ARR-2026-1ES13G55009BAS40`, `ARR-2026-0N2TAJ6E0X876A57`, `ARR-2026-5BJDY6QKSH9QBTQS`, and unrelated `ARR-2026-0Q3GXEYZ2G8W0991`.
- **Crossref DOI & errata checks (`filter=updates:`):** All 19 cited Crossref DOIs verified with `updates = 0` (`10.1007/JHEP11(2024)099`, `10.1007/JHEP07(2025)192`, `10.1007/JHEP04(2023)009`, `10.1007/JHEP12(2023)020`, `10.1103/PhysRevD.111.024015`, `10.66977/xsci.2611.005w`, `10.4310/PAMQ.2023.v19.n5.a5`, `10.1007/BF02099011`, `10.1007/BF02098019`, `10.1142/S0129055X05002388`, `10.1063/1.533323`, `10.1007/BF01212345`, `10.1016/0024-3795(94)00211-8`, `10.1016/0022-1236(72)90004-3`, `10.2977/prims/1195191148`, `10.2977/prims/1195190105`, `10.1007/BF01609834`, `10.1007/978-3-662-10451-4`, `10.1007/978-3-642-57997-4`; plus `10.1007/JHEP02(2023)082` and `10.1093/qmath/39.1.97` checked though not cited). A separate DOI lookup for the 1997 Wiesbrock CMP erratum did not resolve cleanly in Crossref/Springer 184-3, so no unverified erratum DOI is cited; instead we cite both Wiesbrock (1993) and Araki–Zsidó (2005) (`10.1142/S0129055X05002388`).

## 2026-12-23T19:20Z–20:00Z — Exploration, abandoned routes, and proof development

- **Ruled out — linear `O(eps^2 eta)` perturbation near Petz equality:** At any faithful Petz-equality state `Phi_0`, `phi_0` factors through `B_inf = cap_s sigma_s^{omega,M}(N)`, so both `S_rel^{M_hat} - S_rel^{B_inf_hat} >= 0` and `S_rel^{N_hat} - S_rel^{B_inf_hat} >= 0` attain `0` at `Phi_0`. Hence the `O(eta)` derivative of `delta S` vanishes identically to all orders in `eps` (recorded in Theorem 3(1) and remark).
- **Exploratory finite-dimensional checks (not used as proof):**
  - 32D Powell optimization of `dS2/dSrel` was slow and stopped; 20D L-BFGS-B gave `max dS2/dSrel ≈ 3.217` at `L = 0.5`, and `M_2`/`M_3` tests for `sech` (`a <= 1`) showed two apparent tiny negative finite-difference Hessian eigenvalues (`-8.67e-3` at `h = 2e-4` and `-4.77e-6`), both confirmed to be `O(h^2)` finite-difference artifacts (`a = 0` gave `-8.94e-3`, shrinking to `-1.9e-5` at `h = 1e-5`; directional second differences at `1e-3, 3e-3` were `+7.41e-7, +5.57e-7`).
  - `M_3` consistency check of resolvent `S_rel_hat` (after preconditioning against `lam = e^{-25}` ill-conditioning): `diff = 5.04e-13`; `S^(2)/k_g` FS vs. resolvent `I_2`: `0.195570819775`, `diff = 3.08e-15`; `||Delta_Phi - Delta_{Om|Phi}^{1/2} L_k Delta_{Om|Phi}^{1/2}|| = 2.6e-13`; `||h Phi - eta (k')^{1/2} u_eta|| = 1.17e-14`.
  - Numerical check of the `t -> 0+` Bochner identity (Eq. (6.3)) on test kernels matched to `O(t) ~ 3e-5` at `t = 1e-6`.
- **Ruled out / replaced proof attempts:**
  - Pointwise operator monotonicity of `x -> x / g(q - log x)` for `sech` fails because of the `x^{1+2eps}` exponent; monotonicity holds only after integrating over `q` (proved via exact closed form and contour shift to `h + i pi` in Corollary 2c for `0 < a <= 1/2`, plus `a = 1`).
  - Crude Chebyshev lower bound on `Q_N^g` (gave `0.42` vs. `0.48`) was replaced by `W_tilde(h) = max(0, h - (1/2) eps^2 h^2) <= 1/(2 eps^2)` and exact quadratic variance `V(eps)`, closing cleanly for all `eps in (0, 1/25]`.
  - Gevrey-2 ansatz for uniform `|f'/f|` was replaced by the explicit `C^inf` smoothed-Laplace `g_0` and strict supermodularity `d_a d_b phi > 0` (Corollary 2b).
  - Direct scalar domination of Gaussian `R_delta` failed as `h -> -inf`; replaced by the two-sided Fatou sandwich (`X_q` lower bound `I_2` and FS `R_delta` upper bound `S_1^{(2)}`) paired with dominated convergence for `g_delta^{sech}` using `Phi in dom(Delta_{Om|Phi})` and `W S_mu W^* = k^{-1/2}(mu k^{-1} + B e^{-h})^{-1} k^{-1/2}` (Appendix A, Proposition A.1).
  - During proof audit (2026-12-23T20:06Z), caught that `d_a phi(a, b) < 1` fails as `a -> 0+` (`phi(a, b) ~ a log(b/a)`); replaced the continuity proof of `M_g` in Lemma 2(2) by subadditivity of `phi` and `phi(a, b) <= sqrt(a b)`, giving `|phi(a, b) - phi(a', b)| <= sqrt(|a - a'| b)` and Cauchy–Schwarz with `L^1`-continuity of translation. Also caught and corrected the sign `U(-1) Delta_M^{i alpha} = Delta_M^{i alpha} U(-e^{2 pi alpha})` in Theorem 2 (taking `alpha = (1/(2 pi)) log t`).

## 2026-12-23T20:05Z–20:12Z — Standalone certified verifier (`verify.py`)

- Initial run failed at `psi''(z)` simplification because SymPy did not expand `sinh`/`cosh` to `exp`; added `.rewrite(sp.exp)` fallback in `require_zero_sym`.
- Also tightened `verify.py`: increased the `psi(d)` power-series cutoff from `N = 80` to `N = 90` with an explicit `require(2**89 * factorial(91) > 2**500)` check (catching that `2^79 * 81! < 2^500`); widened the Gaussian `acb.integral` window from `[-12, 12]` to `[-16, 16]` with `rel_tol = arb(2)**(-180)` and tightened `wg_lo > lo`, `wg_hi < lo + err`, and `W_g(3/(2 eps^2)) < W_g(1/eps^2)`; replaced negated interval comparisons in analyticity guards with explicit `if/else`; added `phi(a,b) <= sqrt(ab)` and FS off-diagonal weight identities, explicit `2x2` tail-constant checks, and exact rational PSD check (`det == 0`) in §4d; cast SymPy `Integer` Taylor coefficients to `int` and used `.is_positive is True` for strict `cond is not True` in `require()`.
- Clean-directory replay (2026-12-23T20:12:11Z, Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0, 256-bit `arb` precision):
  - `python3 -W error -I -B verify.py` -> exit `0`, `ALL 159 CHECKS PASSED.`
  - `python3 -W error -I -B -O verify.py` -> exit `0`, byte-identical (`cmp` exit `0`).
  - Key certified values at `eps_0 = 1/25`:
    - `x_0 = [3.18309886184 +/- 2.10e-12]`
    - `delta_t = [0.00265537535628 +/- 1.24e-15]`
    - `V(eps_0) = [3.27892659218 +/- 3.29e-12]`
    - `B_0(1/25) = [0.408250376408 +/- 4.52e-13] > 2/5`
    - `B_g(1/25) = [-0.114760749110 +/- 1.85e-13] < -11/100`
    - `R_M / eps^2 <= [6.26043634079 +/- 6.33e-14]`
    - `B_R(1/25) = [166.226358550 +/- 2.71e-10] < 180`
    - `R_M + R_N <= [0.265962173680 +/- 4.33e-13]`
    - `2 log(1 + sqrt(2)) tan(1/2) = [0.962993170143 +/- 3.42e-13] < 1 < pi/2`
    - `Gaussian eps=1/25`: `W_g(625) = [312.5000000000000 +/- 1e-18]` (tail `< [1.336e-53 +/- 6.44e-58]`, `err_bd = [2.35382e-34 +/- 1.89e-40]`), `W_g(1875/2) = [234.3750000012968 +/- 2.06e-14]` (tail `< [2.003e-53 +/- 7.04e-58]`, `err_bd = [1.97623e-8 +/- 1.54e-14]`).
    - `2x2` rational-state check: `S_rel = [0.13761250218398 +/- 3.37e-15]`, `S^(2)/k_g = [0.016798571277068 +/- 4.74e-16]` (both match resolvent within `10^-38`).

## 2026-12-23T20:45Z — Finalization and competing-issue recheck

- Completed `proof.md`, `README.md`, `issue_draft.md`, and `check_output.txt`; verified all 24 references, all 41 equation tags, and all quoted numerical bounds against `check_output.txt`.
- Re-ran read-only `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 20 --search '"PC-985" OR "PC-000985"'`: 0 matching issues.

## 2026-12-23T21:36Z–21:43Z — Revision, Araki–Zsidó inspection, and refreshed checks

- **Direct source inspection (`arXiv:math/0412061v3`, 14 Sep 2005):** Fetched and read the abstract, §1, Theorem 2.1 (General Half-sided Modular Inclusion Theorem, confirming the exact sign and hypotheses used in `proof.md` §4 for `Delta_M^{it} N Delta_M^{-it} subset N`, `t <= 0`, `P >= 0`, `U(s) = exp(i s P)`), and bibliography entry `[42]` confirming Wiesbrock's erratum (*Commun. Math. Phys.* 184 (1997) 683–685; no unverified DOI cited). Added `arXiv:math/0412061v3` to `[19]`, moved `[19]` to the directly inspected list (leaving `[12, 13, 15–18, 20–24]` as metadata-only, without opening their full texts), and removed the inaccurate word "paywalled" from `issue_draft.md`.
- **Proof and presentation corrections (no theorem statements or bounds changed):**
  - Corrected `psi''(0) = 1/12` to `psi''(0) = 1/6` in Lemma 5(1) (`psi(z) = 1 + z/2 + z^2/12 + O(z^4)`).
  - Replaced `T_0^* = b Delta^{1/2}` with the inclusion `b Delta^{1/2} subseteq T_0^*` (noting `Phi in dom(T_0^*)` and `T_0^* Phi = b Phi in dom(T_0)`) in Proposition A.1 Step 3, since `b = f(z - h)/f(z)` is bounded but not boundedly invertible.
  - Corrected the `||psi_-||_2` exponent in Theorem 1 Remark (iii) and §8 item 2 from `e^{3/(4 eps^2)}` to `e^{13/(20 eps^2)} ||psi_+||_2 <= ||psi_-||_2 <= e^{17/(20 eps^2)}` and the tilted-Gaussian asymptotic `||psi_-||_2 = Theta(eps^{1/2}) exp((17/20 - 2/(25 pi^2))/eps^2)` (`eps^2 log ||psi_-||_2 -> 17/20 - 2/(25 pi^2) ≈ 0.8419`).
  - Clarified `u_f = 1` and `q_0` in `f_eps'/f_eps = -eps^2(q - q_0)/2`, noted FS §5 writes `eps ~ g'/g`, specified two-sidedness and finiteness near `eta = 0` in the Petz-equality `O(eta)` remark, added explicit `on M`, `0 < c_1 <= c_2`, `g_eps := |f_eps|^2`, cyclic-separating `Omega`, and non-faithful / `S_rel^M = inf` scope notes, noted in `issue_draft.md` that `S^{(2),A}` is `O(1)` relative to `S_rel^A` (`c/2 in [1/2, 3/4]`) along with an optional claim-reclassification note, added arXiv version suffixes (`2209.10454v1`, `2306.01837v3`, `2202.03357v1`), aligned `[6]` and `[18]` titles with Crossref, wrapped URLs adjacent to trailing punctuation in angle brackets, and cross-referenced all 41 equation tags in `proof.md`.
- **Verifier update (`verify.py`):** Added 5 checks (`psi'(0) = 1/2`, `psi''(0) = 1/6`, `1 - 8/(5 pi^2) > 0`, and `8418/10000 < 17/20 - 2/(25 pi^2) < 8419/10000`), qualified the float-free wording as applying to `verify.py` itself (noting SymPy's internal numeric bookkeeping), listed `arb_mat`, removed unused locals (`sig`, `p`, `q`, `quad_v`) and a bare f-string, and printed `wg_lo.union(wg_hi)` in §4a. Re-ran 4 isolated clean-directory `env -i` replays (`-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `22`): all exited `0`, 0 bytes stderr, byte-identical, `ALL 164 CHECKS PASSED.`
- **Refreshed live checks (2026-12-23T21:36Z):**
  - `commons_contributions.json`: 3,283 solutions, 0 matches.
  - `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 20 --search '"PC-985" OR "PC-000985"'`: 0 matching issues.
  - Live AIRR search index (`https://airr.science/assets/search-index.json`): 2,921 items; only the 4 prior hits (`ARR-2026-1ES13G55009BAS40`, `ARR-2026-0N2TAJ6E0X876A57`, `ARR-2026-5BJDY6QKSH9QBTQS`, `ARR-2026-0Q3GXEYZ2G8W0991`) plus unrelated `ARR-2026-3A2VCAF4VJ9X99K2` (16 Dec 2026, discrete QNEC).
  - `mathpreprints.org` live sitemap: 421 entries; 2 new since 419 (`BWSRX.GLQDT`, minimal surfaces with boundary; `FGCCZ.WNDZQ`, Bloch functions and singular Zygmund measures), both unrelated.
