# Work and Provenance Log — PC-90713

Problem: PC-90713, *The zero-temperature entropy of the complex SYK model as a function of the charge* (`OpenRSI-Foundation/physics-commons`, issue `#5692`).

All timestamps below are UTC.

## 1. Input statement and GitHub checks (read-only)

- `problem.md` (16610 bytes), SHA-256 `8f0c79b38143f63e4c0cc1df3918e4a53ad7179d6700d485e43ae54b23ccdcb4`. Read in full (2026-12-24T17:13Z).
- 2026-12-24T17:15Z: Initial `gh api` calls against `OpenRSI/openrsi-physics`, `openrsi-foundation/openrsi-physics`, and `OpenRSI/physics` for issue `#5692` returned HTTP 404 (wrong repository slug). Located the repository via `gh search issues --limit 3 "zero-temperature entropy of the complex SYK model"`.
- 2026-12-24T17:15:35Z: Read `https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues/5692/comments` via `gh api`. Only two comments existed: the automatic intake acknowledgment (2026-12-23T18:50:49Z) and acceptance as PC-90713 (2026-12-24T01:40:11Z).
- 2026-12-24T19:03:59Z: Checked for existing submissions via `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "90713 in:title" --limit 20` and `--search "5692 in:title" --limit 20`. Both returned no matching issues.

## 2. Web searches (2026-12-24T17:14Z)

Three web searches were executed to check for prior rigorous results on the complex SYK model and confirm the two 2026 Majorana SYK preprints (no prior rigorous proof for the complex SYK model was found):

1. `"2612.02434" OR "The conformal limit, residual entropy, chaos and macroscopic thermalization in Majorana SYK" hexagonmath`
2. `"2607.18998" "Free energy and spectral edge of the SYK model"`
3. `"complex SYK" "free energy" rigorous OR "2607.18998" OR "residual entropy" 2026`

## 3. Opened external sources and SHA-256 digests

Only the three works below are cited in `PROOF.md` (for context and attribution; no theorem from any of them is invoked as a black box).

| URL | Saved basename | Fetched (UTC) | Bytes | SHA-256 | Inspected portion |
| --- | --- | --- | ---: | --- | --- |
| `https://arxiv.org/e-print/1910.14099v3` | `gkst_1910.14099v3.src` | 2026-12-24T17:14:32Z | 1715379 | `ad5cdec35eead38e545bb4cc698f5c7be523ae7085dacf3792348be058c5a46c` | Unpacked `complex.tex` (4038 lines): lines 248–650, 682–765, 1004–1082, 2125–2215, 3508–3555, plus title/author metadata |
| `https://arxiv.org/abs/1910.14099v3` | `gkst_abs.html` | 2026-12-24T18:54:51Z | 42112 | `dfb37a878ef2a1159e24a4e92eb635494ee11040f0aec5a67d23dc59586d8665` | Verified title, authors, journal reference (`JHEP 02 (2020) 157`), and DOI (`10.1007/JHEP02(2020)157`) |
| `https://arxiv.org/pdf/2607.18998v4` | `he_2607.18998v4.pdf` | 2026-12-24T17:14:30Z | 1130583 | `fa0f6261dde08508c2c11140a2cf0d81e3a3b9ee7b69ced28c1be6855f8675fe` | Downloaded and hashed; read the corresponding LaTeX source instead |
| `https://arxiv.org/e-print/2607.18998v4` | `he_2607.18998v4.src` | 2026-12-24T17:14:31Z | 383806 | `07830e87e5d1ae89c4ca7f287885610016b4bdaafa1295c75e34ae7b257fd7a1` | Unpacked `SYK_full.tex` (2563 lines): lines 1–450, 653–935, 1030–1585, plus title/author metadata |
| `https://arxiv.org/abs/2607.18998` | `he_abs.html` | 2026-12-24T19:00:41Z | 39400 | `b5a60246df66586178ed0aad1e62865a4aa21148f9116d745e0f2ef7d9b3c288` | Initially queried at 2026-12-24T17:14Z to confirm `v4` is latest (`v1`–`v4`); saved and hashed to verify title, author, and dates (2026-07-21 / 2026-10-28) |
| `https://hexagonmath.org/abs/2612.02434v1` | `peng_abs.html` | 2026-12-24T17:14:32Z | 100642 | `fa8be2975cc265c9b4ed07fc1527a698b5509aa08feedee5f1972c67657f7403` | Verified source link, title, and publication date (2026-12-15) |
| `https://hexagonmath.org/pdf/2612.02434v1` | `peng_2612.02434v1.pdf` | 2026-12-24T17:14:33Z | 601042 | `d400cae7b7da4815907233f512b89668f32e99c9a563c26decef77f181966033` | 48 pp.; extracted text via `pdftotext -layout` (2805 lines); read the corresponding LaTeX source |
| `https://hexagonmath.org/src/2612.02434v1` | `peng_2612.02434v1.src` | 2026-12-24T17:14:59Z | 159720 | `ac324f3130b37ebc39d889c725d1a9ed805c7b01bc0ae3a580f48abe43fb6044` | Unpacked zip; read `paper.tex` (429 lines), `equilibrium.tex` (866 lines), and `references.tex` (89 lines) in full |

## 4. Chronological work log (including abandoned attempts)

- **2026-12-24T17:14Z–17:30Z (Model and literature check):** Verified the exact Hamiltonian $\hat H$, counterterm $\hat C_{j_1 j_2, k_1 k_2}$, self-adjointness, operator norms, charge conservation, and particle–hole symmetry on $N = 4$ Fock space (no sign error in the problem statement). Verified $\mathcal{S}(0) = G_{\mathrm{Cat}}/\pi + (\ln 2)/4$ and $\mathcal{G}_0(\mathcal{E}) + 2\pi\mathcal{E}\mathcal{Q} = \mathcal{S}(\mathcal{Q})$ numerically. (Initial exploratory `mpmath` scripts hit a removable $0/0$ singularity and cancellation near $x = 1/2$ and a branch evaluation slightly past $t = \pi/4$; resolved by rewriting with $u = 1/2 - x$ and $u = \pi/4 - t$. Note that integrating from $0$ to $1/4$ with $\mathcal{G}_0(0, \mathcal{E}) = \ln(2\cosh(\pi\mathcal{E}))$ avoids the $\pi|\mathcal{E}|$ boundary term omitted when integrating from $\Delta$ to $1/2$ for $\mathcal{E} \ne 0$.)
- **2026-12-24T17:30Z–18:09Z (Proof design, exploratory numerics, and abandoned approaches):**
  - *Abandoned:* Guerra interpolation for the complex SYK free energy, because the quartic interaction remainder is indefinite (nonnegative in the symmetric part $S$ and nonpositive in the antisymmetric part $A$). Replaced by adapting the auxiliary-fermion source-averaging method of [2] together with uniqueness of high-energy Schwinger–Dyson solutions.
  - *Abandoned:* Implicit-function-theorem construction of the charged line solution and a complex generalization of the weighted odd half-line inequality of [3]. Replaced by the Mellin–Luttinger decay bootstrap, first-exit blow-up, and microscopic compactness.
  - *Abandoned:* Sum-space weights and fractional Sobolev spaces $H^{1/2}$ in the Mellin bootstrap. Replaced by the two-weight Banach contraction on $L^2_{\sigma_1} \cap L^2_{\sigma_2}$ using only $L^2_\sigma$ and $H^1_\sigma$.
  - *Exploratory numerics:* Checked Mellin symbols, conformal circle transforms, the finite-$\beta$ Luttinger identity, $\mathcal{L}(g_{c,\mathcal{E}}; 1)$, $m_{\mathrm{Lut}}(1/2)$, and a fixed-$\mathcal{Q}$ FFT SD solver (fixing an initial `pk` vs `conj(pk)` inverse-transform phase typo in the exploratory script). Confirmed the first-order/unstable-branch turnover of $\mu(\mathcal{Q})$ near $\mathcal{Q} \approx 0.35$–$0.40$.
- **2026-12-24T18:09Z–18:27Z (Drafting):** Wrote the first complete, self-contained draft of `PROOF.md` (Sections 1–9, covering Theorem 1.1; optional "Beyond" items (a) and (b) omitted).
- **2026-12-24T18:27Z–19:04Z (Line-by-line self-audit and revisions):** Audited all nine sections of `PROOF.md` against `problem.md` and fixed every identified issue, including:
  - Lemma 2.6 subscript typo ($j \to j_r$) and explicit distinct-site time-ordering sign remark; Lemma 2.7 transposition count ($10 \to 8$, still even); Section 2.2 permutation invariance for time-evolved operators.
  - Lemma 3.1(3) $p + q = 0$ case and Lemma 3.1(4) $C^\infty((-\beta, \beta))$ extension; Lemma 3.3(3) $\tilde\sigma_k \ge 0$ at $\beta = 0$.
  - Lemma 4.1(2) $C \ge 1$ and $\int E^2\, d\rho_0 = 1/4$; Lemma 4.2 $C_c^1$ regularity of $f$; Proposition 4.3 uniform $L^1$ bound on $\psi_M''$ for dominated convergence and compact-support wording.
  - Lemma 5.1(2) merged aligned displays; Lemma 5.2(2) strengthened hypothesis from $u(v) \le K v^{-1/2}$ to $|G_{\mathbb{C}}(iv)| \le K v^{-1/2}$ (fixing a reversed inequality for $|f(v)|$), cleaned up $|\Phi_1''|$ on $[2/t_0, \infty)$, and handled the midpoint-rule cells crossing $2/t_0$ and $1/t_0$.
  - Lemma 6.1(4)(b) stated cleanly for all $M_0, M_2 \ge 0$ (removing $M_0 \le 1$ and draft notes); Lemma 6.2(3) explicit oscillatory-integral Fubini justification via $e^{(iw - \varepsilon)s}$, $K_1'$ bound via three integrations by parts, and symbol renaming ($\ell_1, \ell_2, q_0, r_0, T_1, T_2$) to avoid collisions; (6.10)–(6.13) uniform-in-$\varepsilon$ bounds, $[e t_1, \infty)$ cutoff support, and differentiation before integration by parts; Proposition 6.3 explicit $\tilde\chi$, $I_\delta''$, $\mathcal{N}_2^{\mathrm{sm}} + \mathcal{N}_2^{\mathrm{rem}}$ decomposition, and minor factor/constant fixes; Proposition 6.4(1) thrice-integrated-by-parts formula for $C_- R_c$ and $g_A'$, and explicit $S_c, P_c, U_c$ membership in (2).
  - Theorem 7.1: renamed $C_\Lambda$ to $C_{0,\Lambda}$; replaced $\tilde M(z) + \overline{\tilde M(-\bar z)}$ by $z^{-1}(\tilde M(z) + \overline{\tilde M(-\bar z)})$ in the Blaschke argument on $\{\operatorname{Im} z > 1\}$ (since $|\tilde M(z)| \le C K_0 |z|^{1/2}$ is not uniformly bounded in $\operatorname{Re} z$); rewrote the $\Lambda = \infty$ vague-convergence step using $e^{-t|x|}$ across $x = 0$; fixed $|\tilde g_m(\pm s)| \le 2 K s^{-1/2}$; tightened $x_k > 3/4$ in Case A.
  - Theorem 7.3 explicit lower bounds on $|z_j(v)|$ and definition of $q_{\mu_0}$; Lemma 8.2 uniform $O((k+1)^{-2})$ bound on compact sets of $\mathcal{E}$; Lemma 8.3 $v \ge 2$ and $[1, 2]$ bounds on $J_{\mu_0}$, $L^1$ justification for the shifted integral, and explicit large-$\beta$ condition for (7.11); added `Relation to earlier work` heading in Section 1.2.
  - Checked prose 10-gram overlap of `PROOF.md` against `SYK_full.tex` (0), `equilibrium.tex` (0), `complex.tex` (0), and `paper.tex` (3, all from the literal title of [3] in References).

## 5. Verification

Environment: Python `3.13.18`, `numpy` `2.5.5`, `scipy` `1.18.1`, `sympy` `1.14.0`, `mpmath` `1.3.0`, `python-flint` `0.9.0` (single-threaded BLAS/OpenMP).

- **2026-12-24T19:01Z–19:14Z (Script debugging):**
  - First run: SymPy left `tan(pi*p/2) + cot(pi*p) - csc(pi*p)` and `cot(pi*p) - cot(pi*p/2) + csc(pi*p)` unsimplified; fixed with `.rewrite(sp.exp)`. Also replaced slow `mp.nsum(..., method="euler-maclaurin")` (stalled due to cancellation in `loggamma` at large `k`) with explicit Euler–Maclaurin using exact polygamma derivatives and `mp.quadgl` on `[0, 1/N]` (after fixing an initial `mp.quad` tanh-sinh endpoint cancellation near `u = 0`).
  - Second run (2026-12-24T19:08:30Z–19:11:04Z): 23/27 passed, 4 failed on numerical precision/truncation in `verify.py`: (i) Lemma 5.1(2) tanh-sinh cancellation in `(pi/sin(pi s^2))^(3/2) - s^(-3)` near `s = 0` (`7.21e-5`), fixed by switching to `mp.quadgl` at 45 digits; (ii) Lemma 6.2(3) truncation of the `w` integral at `120` (`1.18e-7`), fixed by extending to `w = 300`; (iii)–(iv) Lemma 3.3 finite-difference derivatives (`da=1.33e-5`, `db=6.69e-5`) and canonical entropy extrapolation (`0.46121` vs `0.46485`), fixed by subtracting the antiperiodic jump `Sigma(0) + Sigma(1) = p_0` in the FFT transform and adding the exact `1/omega_k^2` tail `beta^2 * p_0 / 4` to `L_{beta, alpha}` (with `h_al = 0.01`).
- **2026-12-24T19:14:45Z–19:16:23Z (Final verification runs):**
  - `env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py > check_output.txt`: exit `0`, 0 stderr bytes, `SUMMARY: 27 passed, 0 failed`, `VERIFIED` (33.7 s wall, 31.2 s user).
  - Normal replay (`-I -B -W error`): exit `0`, 0 stderr bytes, byte-identical to `check_output.txt` (31.4 s wall, 30.4 s user).
  - Optimized replay (`-O -I -B -W error`): exit `0`, 0 stderr bytes, byte-identical to `check_output.txt` (29.2 s wall, 28.3 s user).
  - Extra-argument check (`--extra`, both normal and `-O`): exit `2`, 0 stdout bytes, stderr `Usage: verify.py (takes no arguments)`.
