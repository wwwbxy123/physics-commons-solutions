# Work Log — PC-4055 (Convergence of Multipoint Form-Factor Series in the Massive Sinh-Gordon Model)

All timestamps are UTC. All paths are relative to the submission package.

## 2026-12-24T19:35Z–19:58Z — Problem intake, literature download, and initial prior-art check

- Read the authoritative statement of PC-4055 (`PC-004055`, status `partially_resolved`, verification `expert`, no official checking program).
- Checked `commons_contributions.json`: 3,698 total solutions, 0 matching `PC-0*4055`.
- Checked `gh issue list -R OpenRSI-Foundation/physics-commons --state all --search "PC-4055" --limit 20`: 0 matching issues.
- Checked INSPIRE-HEP, OpenAlex, Crossref, `data.palomar-registry.org`, Zenodo, `mathpreprints.org`, `aixiv.online`, `hexagonmath.org`, `lefttosolve.com`, and `airr.science` index:
  - Identified that DOI `10.1007/s13324-026-01288-2` (*Anal. Math. Phys.* 16(6), art. 145, 2026, online 2026-11-17) is `arXiv:2511.10800`, distinct from the unrefereed preprint `arXiv:2502.03894`.
  - INSPIRE-HEP citing counts: recid 1805111 (`2007.01740`): 14; recid 2877234 (`2502.03894`): 1 (Alex Simon PhD thesis, 2026-07-20, proving Wightman axioms conditional on convergence); recid 3083440 (`2511.10800`): 1 (same thesis). OpenAlex citing `10.1007/s00222-023-01192-7`: 16. No paper resolving multipoint, timelike, or arbitrary-support convergence of sinh-Gordon form-factor series.
  - `data.palomar-registry.org` (`sinh-Gordon`, `form factor sinh`, `recent.json`): 0 hits. Zenodo exact phrase `"sinh-Gordon" AND ("form factor" OR "form-factor" OR "Wightman" OR "Kozlowski")`: 0 hits. `mathpreprints.org` sitemap diff (8 new URLs): all unrelated (Hubbard/Mott/3D Ising). `hexagonmath.org`: `hexagon:2612.02785v1` (Dong Wang, exponential one-point functions on the sinh-Gordon cylinder), unrelated to multipoint form-factor convergence. `lefttosolve.com`: 1 unrelated hit (`mo-265272`). `aixiv.online`: 0 hits.
- Downloaded and inspected 8 primary arXiv PDFs (sequentially paced >= 17 s, `/pdf/` only; extracted text with `pdftotext` and checked page counts with `pdfinfo`):
  - `2007.01740v3` (81 pp.), `2502.03894v1` (70 pp., unrefereed), `2511.10800v1` (36 pp.; also inspected p. 9 image for overbars in (2.33)–(2.34); direct Springer PDF request returned HTTP 503 and was not bypassed), `1203.3991v2` (60 pp., unrefereed), `2112.14274v2` (21 pp.), `hep-th/9306044v1` (12 pp.), `hep-th/9211053v1` (41 pp.), `hep-th/0204097v4` (30 pp.).
- Verified all 6 DOIs against Crossref (`filter=updates:` = 0 for every DOI) and INSPIRE-HEP: `10.1007/s00222-023-01192-7`, `10.1007/s13324-026-01288-2`, `10.1016/0370-2693(93)90554-U`, `10.1016/0550-3213(93)90252-K`, `10.1088/0305-4470/35/43/308`, `10.4171/ICM2022/96`.

## 2026-12-24T19:58Z–20:43Z — Proof development, dead ends, and exploratory checks

- Verified `2007.01740v3` (2.23) vs (2.27) Barnes-G representation, (2.21), (2.28), and (2.36) (`|N| > 1`; at `b = 1/4`, `F(i*pi) = 0.78934782`, `|N| = 1.12555259`).
- Rejected/corrected approaches:
  - Fixed `n`-independent contour shift `delta > 0`: Fourier positivity breaks down at `x -> 0` with negative eigenvalue `-O(delta)`. Replaced by `n`-dependent `delta_N ~ 1/(kN)` via Cauchy's theorem, using the circle Green-function lower bound (Lemma 3.2) and 2D Onsager disk averaging (Lemma 3.1).
  - Naive `|K_N| <= C^N` and pointwise `|K_N(pi/4)|^2 <= sum_I |term_I|^2`: refuted numerically (ratio 2.114 at `b = 0.25, n = 10, L = 5`).
  - Attempting a full `k = 2` polynomial-in-`1/r` (`S'`) bound via alternating-sign cancellation (determinant representation `K_N = (-e^{-i theta})^N det(I - e^{2i theta} D A)` and naive semiclassical `Tr ln` bound): naive semiclassical bound refuted; at `b = 1/4`, `det(A + P A P^*) <= det(B)` with `B_{ab} = 2/cosh(2 u)` remained unproved and was excluded from the proof.
  - Proving `F_{2q}^{(Psi)} = 0` solely by `l -> 1 - l`: misses sign flip in `l_{ks}`. Replaced by induction and Liouville's theorem for `K_n^{(theta)} = (-1)^n K_n^{(-theta)}` (Proposition 2.3).
  - Unsymmetrized `p_n^{(w)}` (exponential instead of `cosh`): not self-adjoint (`K_4` complex). Replaced by `p_n^{(w,+)}` using `cosh(w sum (-1)^{l_a} beta_a)` (Theorem 6.1).
  - Real-analyticity on mixed Weyl chambers of `D_space` via `delta_N = 1/N`: `kappa ~ 1/N` yields `N^{|beta|} |beta|!`, so claimed `C^infty` on all of `D_space` and real-analyticity on `D_{space;+-}` (where the offset `+- pi b_* / 2` is `N`-independent).
  - In Proposition 6.2(3), replaced `phi(mu) = exp(mu^2)` on widely spaced rapidities (where `exp(-m r cosh(10 q))` dominates) by `phi(mu) = exp(mu^4)` on `[0, 1]` with spacing `1/(4q)`.
  - In Corollary 4.4 (`k = 2` timelike at large `r`), replaced `vartheta_{21}` (which had an `exp(C m r)` factor from `|u| < 2`) by the odd contour `+- delta_n tanh(u)` at `y_* = (+- r, 0)`, giving a bound uniform in `r >= r_0`.
  - Noted `F_1^{(Psi)} -> 1/sqrt(2)` (not `1`) as `b -> 0^+` because the integration measure is `d beta / (2 pi)`.
  - Noted the `n = 2` condition `h_2(0, 1 | beta_2) = h_2(1, 0 | beta_2)` in Proposition 2.2, and the `nu -> 0^+` boundary-continuity step for Cauchy's theorem when `G in S` is not compactly supported in Theorem 4.2.
- Exploratory numerical checks (with `numpy`, `scipy`, `python-flint`):
  - Single-vertex master bound (Theorem 3.3, `C_1 = 4`, coercive constant `1/12`): 135 randomized/adversarial cases passed (`max log(lhs/rhs) = -4.9146` for `M >= 1`), plus small-`r` (`1e-4`, `1e-2`) stress tests.
  - `p_n^{(w,+)}` (`w = 1, 2, 3`, `n = 2, 4, 6`) Axiom iii) residue and (2.34) self-adjointness, plus general `(j, l)` residue (`A = B = 3`, all 9 pairs, exponential and `J_1^{(+)}`): all passed to `< 1e-20`.
  - Chain-merging combinatorics: all 6 (`k = 3`, max 7 leaves), 24 (`k = 4`, max 38 leaves), and 120 (`k = 5`, max 66 leaves) Weyl chambers passed.
  - Trapezoidal-rule contour-shift check of chain-merging with exact `F`: `k = 3` all 6 chambers (`181x181`, max error `1.240e-09`, nontrivial residues `0.549` and `0.574`); `k = 4` two-step merges (`221^3` via matrix multiplication): Order A errors `3.196e-09` and `3.070e-09` (`|b3| ~ 0.90`), Order B (nonzero `tilde_eps = eps_3`) error `2.465e-07` (`|b2b| = 0.859`).

## 2026-12-24T20:43Z–21:15Z — Drafting, pre-freeze prior-art re-check, and verification

- Wrote `proof.md` (Sections 1–7, including the per-theorem prior-art comparison table in Section 1.4) and standalone offline `verify.py`.
- Re-checked prior art and live Commons at `2026-12-24T21:10:33Z`:
  - `commons_contributions.json`: 3,720 total solutions, 0 matching `PC-0*4055`.
  - `gh issue list -R OpenRSI-Foundation/physics-commons --state all --search "PC-4055" --limit 20`: 0 matching issues.
  - `data.palomar-registry.org` (`sinh-Gordon`, `Kozlowski`, revision 4356, 4,383 results): 0 entries each.
  - Crossref `filter=updates:10.1007/s00222-023-01192-7`: 0.
  - Zenodo exact-phrase query: 0. INSPIRE-HEP citing `3083440`: 1; `2877234`: 1.
  - `hexagonmath.org/sitemap/2612-1.xml` (341,912 B, numeric IDs) plus targeted web searches on `hexagonmath.org`, `aixiv.online`, and general web (multipoint/timelike/forward-tube/Gevrey/Jaffe/Beurling/Onsager/Bostelmann/Cadamuro/Lechner, `2502.03894`, `2511.10800`, `s13324-026-01288-2`): no competing or prior proof found.
- First run of `verify.py` timed out at 180 s inside `sympy.cancel` on the `n = 4` rational sum in `check_symbolic_identities`; replaced with exact denominator-cleared polynomial arithmetic in `sympy.xring(..., ZZ)`. Also corrected `b_*` branch (`4 * bp <= bq`), used exact dyadic `r` in Suite 4, scaled exponentials on `[1, 1300]` in Suite 3, and replaced `2 ** (-k)` tolerances with exact `arb` fractions.

## 2026-12-24T21:15Z–21:24Z — Final verifier optimization, replays, and LaTeX check

- Optimized `verify.py` Suites 5 and 6 (without weakening rigor): added a rigorous wide-ball enclosure for `F(w + i*pi)` and `1/F(w + i*pi)` from Lemma 2.1(2) (`|ln F(w + i*pi)| <= 1/2` on `|Im w| < pi/2`, `<= 2` on `|Im w| < 3*pi/4`) to avoid slow `acb.barnes_g` calls on wide complex boxes inside `acb.integral`; replaced the 12 `acb.integral` Cauchy circles in Suite 5 with 12-point circle averages at `r = 1/1000` plus a certified Cauchy-estimate remainder `M_R (r/R)^12 / (1 - (r/R)^12)` with `M_R` enclosed over 16 overlapping arcs covering `|dz| = R = 1/4` (verified `arb(0, arb(10, 5))` encloses `[-15, 15]`); ran Suite 6's 4-sided rectangular `acb.integral` on `[-1, 1] x [0, 3/10]` at `dps = 30`, tolerance `10^{-10}`; added `ln(16*e) < 4` to Suite 1.
- Self-audit polish in `proof.md`: unified form-factor notation to `\mathfrak{F}` in Section 1.2; cited `[FMS93, (3.15)]` and `[KM93, (2.3)]` for `B(g) = 2 g^2 / (8 pi + g^2) = 4 b`; added explicit pole-avoidance clause in Proposition 2.2(2) and `F(w - i*pi) = S(-w) F(w + i*pi)` note in Proposition 2.2(3); noted finiteness of `int alpha q |rho_hat_c|^2` in Theorem 3.3; tightened `max(1, R/(k-1)) <= N'`, `(1 + 16w/(e kappa))`, and `0 < Im z_C < delta(b-1) + delta/4` in Theorem 4.2(b); corrected `6 delta_n` to `8 delta_n` in Corollary 4.4; clarified `epsilon_k` domain `(0, ...]^k` plus `epsilon_k = 0` limit in Theorems 4.1 and 5.2(b).
- Compiled a full LaTeX rendering of `proof.md` with 2-pass `pdflatex -interaction=nonstopmode -halt-on-error`: 32 pages, 757,231 bytes, 0 errors, 0 warnings, 0 overfull boxes (1 minor underfull hbox, badness 2351).
- Ran 4 sequential clean-directory `env -i` single-threaded replays of `verify.py` (`nice -n 10`, `ulimit -v 1572864`, `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, `timeout 180`):
  1. `python3 -W error -I -B verify.py` — 8 s, 823 B stdout, 0 B stderr.
  2. `python3 -W error -I -B -O verify.py` — 8 s, 823 B stdout, 0 B stderr.
  3. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` — 9 s, 823 B stdout, 0 B stderr.
  4. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` — 8 s, 823 B stdout, 0 B stderr.
- All 4 outputs are byte-identical (`SHA-256: 7d8776dd478c8125890fdcfafcd7b7b64c719a7fb098c5742926f51be5cab6b3`) and saved to `check_output.txt`. All 7 verification suites passed.
- Verified `issue_draft.md` formatting (`Result:` 1,227 UTF-8 bytes, 1 paragraph, 3 sentences, 0 dollar signs; 4 placeholders; 2 unchecked consent boxes; all 8 cited references directly opened and cited in `proof.md` body prose).

## 2026-12-24T22:15Z–22:29Z — Revision pass: notation, iterated limits, scoping, and re-verification

- Re-checked live `commons_contributions.json` (`HEAD` at `2026-12-24T22:15:26Z`: `HTTP/2 200`, `17,606,256` bytes, `Last-Modified: Thu, 24 Dec 2026 22:08:27 GMT`, ETag `"6b2d97db-10ca670"`): 3,735 total solutions, 0 matching `PC-0*4055`. Re-checked `gh issue list -R OpenRSI-Foundation/physics-commons --state all` (titles only): 0 matching `PC-4055`, 0 matching `PC-004055`, and 0 matching `PC-4055` among the 40 most recent issues (`#6986`–`#7025`).
- Clarification to the `19:35Z–19:58Z` `mathpreprints.org` entry above: of the 8 new URLs in that sitemap diff, 2 were on wall heat transfer (`QFTLP.QGQFJ`) and red–blue colorings (`ZSHRH.NTVLK`) rather than Hubbard/Mott/3D Ising; all 8 remain unrelated.
- Renamed the additive-polynomial growth class from `P_0` (`\mathcal{P}_0`) to `P_poly` (`\mathcal{P}_{\mathrm{poly}}`) across `proof.md`, `README.md`, and `issue_draft.md`, reserving `\mathcal{P}_w` (`w >= 0`) strictly for the multiplicative class (so `\mathcal{P}_0` denotes strictly `w = 0`, matching the `d = 0` subclass of `\mathcal{P}_{\mathrm{poly}}`).
- Added the explicit closed-box continuous-extension argument in Theorem 4.1 (and its proof) and Theorem 5.2(a) on `[0, min(pi b_*/8, 1/max(1, N))]^k` by dominated convergence, justifying all intermediate partial and iterated outer limits `epsilon_{pi(1)} -> 0^+, ..., epsilon_{pi(k)} -> 0^+` in addition to the joint limit.
- Tightened hypothesis scoping in `issue_draft.md`: specified `pairwise spacelike, totally ordered timelike` in the title; updated `Result:` (1,388 UTF-8 bytes body, 1,396 UTF-8 bytes full line excluding newline, 1 paragraph, 3 sentences, 0 dollar signs) to state spatial and momentum weights, periodicity/symmetry `(a)` and `l_1 != l_2` recursion `(b')`, positive-gap and bounded-separation smearing, compactly supported Roumieu Gevrey `D^(s)`, `two-point series` for `w >= 1`, and `P_poly`; updated `Which open part` and `Notes:` to note `|x_12^2| >= r_0^2` and boost covariance `(c)` for Corollary 4.4; wrapped the four correlator expressions in `Notes:` in inline backticks so Markdown does not parse them as raw HTML open tags.
- Applied minor clarifications across `proof.md`, `README.md`, and `issue_draft.md`: separated `[Koz23b]` (`10.4171/ICM2022/96`, `arXiv:2112.14274v2`) as a published ICM 2022 conference-proceedings chapter (context only, never used as a premise); made the `1 <= j, l <= M` quantifier explicit in Theorem 3.3; aligned `C_*'` and `Lambda_0` in Sections 1.2 and 1.4 and changed `<=` to `<` on the `b_* rho_0 / 4` bound in Theorem 4.2(a.1); noted mixed-parity insertions in Section 1.2, the `k = 0` constant `1` in Section 2.1, general `p_n^\dagger` in Proposition 2.2(4), `n = 0` boost covariance in condition `(c)` and Corollary 4.4, `R^3` qualification for `F_3^{(Psi)} -> 0`, one-dimensional Morera/open-strip holomorphicity and `|Im w|` in Section 4, and the explicit `S_{omega_gamma}` definition, `C_G >= 0, B_G > 0`, and convolution notation in Corollary 5.3; removed two double blank lines in `proof.md`; added `[FMS93, Sec. 4, (4.19)-(4.20)]` and `[KM93, Secs. 2-3]` locators and reworded the Theorem 5.2(b) row in Section 1.4; and added `itertools` to the `verify.py` import lists in `proof.md` and `README.md`.
- Updated `verify.py` to guard `f_min_ip_pair(..., use_wide_box=True)` for finite real `b` strictly in `(0, 1/2)`, check `.is_finite()` directly on the derived `arb` values in `f_min_ip_pair` and `int_x2_cos`, fix the `n = 3` comment and the 1D rectangular contour-shift docstring, and print the total `require()` check count. Targeted unit probes confirmed 51/51 invalid inputs rejected with `RuntimeError` (48 for `f_min_ip_pair`, 3 for `int_x2_cos`) and 15/15 valid inputs returning finite enclosures.
- Ran 4 sequential clean-directory `env -i` single-threaded replays of `verify.py` (`nice -n 10`, `ulimit -v 1572864`, `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, `timeout 180`):
  1. `python3 -W error -I -B verify.py` — 14.15 s, 847 B stdout, 0 B stderr.
  2. `python3 -W error -I -B -O verify.py` — 15.07 s, 847 B stdout, 0 B stderr.
  3. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` — 15.42 s, 847 B stdout, 0 B stderr.
  4. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` — 16.06 s, 847 B stdout, 0 B stderr.
- All 4 outputs are byte-identical (`SHA-256: 7f08ee313f4367b9c9852df144e3e5a6e8ac6e2a6eeacf0c172ff9a4d2eca92e`) and saved to `check_output.txt`. All 7 verification suites passed (192,873 `require` checks).
- Note that the `21:15Z–21:24Z` LaTeX check above covered `proof.md` only; in this revision, full LaTeX renderings of all 4 Markdown files (`proof.md`, 31 pages; `README.md`, 2 pages; `issue_draft.md`, 2 pages; `log.md`, 4 pages) were compiled with 2-pass `pdflatex -interaction=nonstopmode -halt-on-error` (0 errors, 0 warnings, 0 missing characters), re-run after the final edit.
