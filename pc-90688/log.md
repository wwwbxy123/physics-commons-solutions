# Work Log — PC-90688 (3D Ising Block B3: Quantitative Rotational Invariance)

All timestamps are UTC.

## 2026-12-26 01:06–01:33 UTC — Setup, Prior-Art Sweep, and Proof Design

- Read the problem statement (PC-90688, proposal #4789, 3D Ising collection block B3) and submission instructions.
- Downloaded and read accepted Physics Commons solutions at their pinned commits:
  - #5985 (Jacob Damböck, 2026-12-24, Grade B, `JD-AI-Research-Labs/physics-commons-pc90688` at `f4b58e2a997262d8b3e71a040c5e53e273aa93bf`): `README.md`, `proof.md`, `angles.md`, `density.md`, `log.md`, `check.py`, `check_density.py`, `LICENSE.md` (text CC BY 4.0, code Apache-2.0).
  - #4785 (Huai-Ming Yu, 2026-12-22, Grade B, `hmyuuu/OP` at `aea57b40f9cae45b02cb906b08e5708d76044886`, `problems/Ising3D-Track3B-rotational-anisotropy/`): `README.md`, `proof.md` (`verify_all.py` fetched later only for line-level overlap comparison; no code copied).
  - Checked the accepted-contributions snapshot (2026-12-26T00:49:17Z): no other accepted solution for PC-90688. No unaccepted or pending solution issues were opened.
- Completed prior-art sweep across:
  - arXiv (fetched `2611.35889v1`, `2612.26587v1`, `2612.27027v2`, `2404.05700v2`, `1311.1937v3`, abstract of `2612.26637`; inspected `1912.07973v4`, `2107.09243v3`, `1502.03050v3`, and later screened `2612.12311` with no overlap).
  - Hexagon sitemaps (`2612-0.xml`: 4,924 entries; `2612-1.xml`: 2,963 entries) and public pages/PDFs (`2612.01421v1`, `2612.02399v2`, `2612.02303v2`, `2612.02172v1`, `2612.03251v1`, `2612.03280v1`, plus metadata for `2612.04100v1`, `2612.03270v1`, and abstract page of `2612.06251v1`).
  - aiXiv sitemap (20,330 entries, 0 relevant slug hits) and web search.
  - Zenodo API (8 explicit-AND queries; inspected metadata for `25483532`, `25546162`, `25558824`, PDF of `25190341`, and later screened `25582076`, `25586060`, `25604724` with no overlap).
  - INSPIRE-HEP (5 queries), OpenAlex (10 queries, including forward searches for `2611.35889`, `2612.26587`, `2612.02399`, `2612.02303`, `2612.03280`; initial HTTP 429 cleared on later gentle retry; located Hostetler `hexagon:2612.06251v1` on planar `Z^2` two-point functions with sharp qualitative threshold `a < 8`, no rate).
  - Palomar registry (`Ising`: 14, `rotational invariance`: 1, `reflection positivity`: 9, `recent.json`: 200).
  - AIRR cached index (3,139 entries; no 3D Ising rotational invariance or energy-correlation bound).
  - MathPreprints sitemap diff (557 live vs 495 cached, 66 new URLs inspected, plus cached listings; no overlap).
  - Left to Solve (`lefttosolve2/open-math-agents`: `content/open_review.json` 9,356,436 bytes, 4 unrelated Ising mentions, 0 on `90688` or rotational invariance; all 71 `ising` issues/PRs checked; `lefttosolve.com/sitemap.xml` returned HTTP 403 and was not bypassed).
  - Crossref `filter=updates:` checks (initial batch): `10.1007/s00220-014-2093-y` (0), `10.1007/s00220-025-05236-2` (0), `10.1007/s00440-022-01132-1` (0), `10.1007/BF01608557` (0), `10.1007/BF01040105` (0), `10.1007/s00220-015-2480-z` (1: `10.1007/s00220-018-3118-8`), `10.4007/annals.2021.194.1.3` (0 via `filter=updates:`, plus separate corrigendum `10.4007/annals.2024.199.1.7`, Ann. of Math. 199 (2024), 479).
- Exploratory numerical checks (30 random 8-vertex ferromagnetic Ising graphs, 1,920 `(a, y)` pairs): verified the pointwise Aizenman–Graham inequality `G(0,a)G(0,y) <= G(0,y)^2 G(y,a) + sum_{u~v} G(0,u)G(0,v) M(u,a;v,y)` (minimum margin `-1.63e-14`, float rounding at degenerate pairs). Verified `B_3` Weyl-chamber separation threshold `-1/sqrt(3)` (300,000 random unit-vector pairs, 6,359 unseparated, max dot product `-0.632166`), 1-normal covering cosine `sqrt(2/3)`, and unimodular 3-normal covering cosine `1/2`.

## 2026-12-26 01:33–02:29 UTC — Primary-Source Checks, Proof Drafting, and Verifier

- Visually inspected rendered PDF pages of key primary sources to verify exact equations, exponents, and unordered-bond conventions:
  - `arXiv:1311.1937v3` (pp. 9, 28: Corollary 1.5, Proposition B.1, (B.1)–(B.2)).
  - `arXiv:1502.03050v3` (pp. 9–11: Theorem 2.1, Section 2.2 item 4, Proposition 2.2, Definition 2.4).
  - `arXiv:2107.09243v3` (p. 2: (1.1), Theorem 1.1, Corollary 1.3 (1.4)).
  - `arXiv:1912.07973v4` (pp. 23, 28–29: Proposition 5.1 (5.3), Theorem 5.6 (5.24), and proof).
  - `arXiv:2404.05700v2` (pp. 4–5: Definition 1.1, Theorem 1.2 (1.12), Theorem 1.3 (1.13); plus Section 1 (1.3) and Definition 2.1 (2.2)).
  - Also inspected Fernández–Fröhlich–Sokal (1992, author-hosted PDF dated 8 February 2012, Theorem 12.5(a), (12.32)) and exact locators in `[Shm26]`, `[Hua26a]`, `[Hua26b]`, `[Wan26]`, `[Goe26]`, `[Qiu26a]`, `[Qiu26b]`, and `[Hos26]` (abstract page).
- Completed Crossref metadata and `filter=updates:` checks for the remaining 12 published DOIs (all 0 updates): `10.1007/s00220-018-3118-8`, `10.4007/annals.2024.199.1.7`, `10.1007/978-3-662-02866-7`, `10.1063/1.1705219`, `10.1063/1.1705220`, `10.1063/1.1665211`, `10.1007/BF01646608`, `10.1007/BF00538350`, `10.1007/BF01982711`, `10.1007/BF01982712`, `10.1007/BF01205659`, `10.1016/0550-3213(83)90053-6` (correcting four initially misguessed candidate DOIs and one book-reprint DOI via Crossref bibliographic lookup).
- Approaches tested and discarded:
  - Direct quantification of Qiu's Lemma 3.1 (yields only logarithmic-power decay).
  - Using `K_0` directly as a 3D multiplier (not reflection positive in 3D; instead apply real cosine/sine `x_3`-smearing to reduce to 2D first, then multiply by 2D `K_0`).
  - Pushing the delayed-RP envelope threshold past `gamma = 9` (obstructed by Proposition 1.2, `G_* = 8 K_1^9 + (1/124740) L_4^2 K_1`, ratio `6048/78125`).
  - Averaging Aizenman–Graham over a 2D plane (loses a factor of `R^{1/2}` relative to the 1D segment `A = {2R} x {-R, ..., R} x {0}`).
  - Lifting lower logarithmic density past `1/2` from Aizenman–Graham alone (obstructed by a profile decaying as `s^{-2}` followed by `R^4 s^{-9}`).
  - Thin-rectangle edge-of-the-wedge extension for `n = 3` past `arccos(-1/sqrt(3))`, and all-scale `n = 2` via two-arm joining (left open / deferred).
  - An initial SymPy `cancel` call on `r2**(-17/2)` for `L_4^2(1/r)` stalled past 120 s and was cancelled; replaced by exact pure-Python integer-polynomial differentiation of `P(x, y, z) r^{-m}`, completing in under a second.
- Drafted `proof.md` (Sections 1–7, 30 numbered results, 4 peer-reviewed premises) and standalone exact-arithmetic `verify.py` (from scratch, pure Python standard library).

## 2026-12-26 02:29–02:49 UTC — Self-Audit, Targeted Searches, and Verification

- Ran targeted web searches for the headline constants and bounds (`6048/78125`, `124740`, `R^{-5}` 3D Ising energy rotational invariance, and `R^4 (log R)^2` / `R^{-4}` Aizenman–Graham in 3D): no prior overlap found. Re-checked Crossref record for `10.1016/0550-3213(83)90053-6` confirming author `Ross Graham`.
- Performed a line-by-line mathematical and editorial audit of `proof.md` and fixed all identified issues:
  - Lemma 4.2: tightened `m + D + 2 <= (D + 3) max(m, 1)` (at `m = 1`), updating `368640 < 5 * 10^5` and `D + 3 <= 5k` (`< 2^32`); changed `15 s_b < rho_1 < rho_0` to `15 s_b < rho_1 / 2 <= rho_0` (valid in both cases (a) and (b)); noted ordering preservation in Step 2; renamed `A_mu` to `N_mu` (also in Lemma 4.3).
  - Lemma 4.3: tightened Cauchy-estimate box from `s_0 / 2` to `s_0 / 4`.
  - Lemma 4.4: fixed sign in `b_{a_0 e_1 - y_2 e_2}`, recorded the four certified subinterval bounds (`930/1000`, `918/1000`, `917/1000`, `929/1000`), and made `xi_i < 1/4` explicit in part (3).
  - Lemma 5.1(b): handled `E_R = 0` explicitly. Lemma 5.3: tightened the `D_4`-reflection note in Step 2 and added the real-overlap note for `theta in (pi/8, pi/8 + W_Y/8)`.
  - Lemma 5.4: noted uniform total mass of `mu_k`, changed the compact-patch cutoff from `B(0, 1/8)` to `B(0, 1/10)` with smooth radial `zeta_1` (and `2P <= min(r_0, 1/10)`), strengthened the seam bound from `r^4` to `r^5` (uniform in `tau`) to absorb `Y = eta log(1/r)`, and clarified `sgn(zeta)` and `T_0 >= 1`.
  - Theorem 1.1(a): made `L_0` bounds explicit. Proposition 1.2: clarified strict positive definiteness.
  - Lemma 6.1: removed a draft parenthetical in (a), fixed the telescoping replacement order in (b) from left-to-right to right-to-left (`i = m - 1, ..., 2`), included the `(log R)^{2q}` weight factor, and wrote `tau_{(k_1 - 2) v_alpha}` instead of `T^{k_1 - 2}`.
  - Section 6.2 outer-energy reflected-norm bound: corrected `g_sigma(R)^{r - 2}` to `L^{r - 2} <= g_sigma(R)^{-1}` when `2 L^r < 1` (since `g_sigma(R) <= L < 1`).
  - Lemma 6.5: moved spin permutations before the initial `SO(3)` rotation in Cases (ii)–(iii) and noted `||u_2||_2 >= c_0'`. Theorem 1.6: bounded the gradient on radius `3r`, defined `M_t` before choosing `R_2 >= max(R_1, R_0(n, gamma))`, and clarified `S_1` rounding.
  - Minor clarifications in Lemmas 2.1(a), 2.3(c), 3.2(b), 3.3, Proposition 1.3 (`phi >= 1/2` on `[-1/2, 1/2]^3`, `3`-step neighborhood `2R - 3 >= R`), Theorem 1.4(b), Section 1.3/3.1 (`[ADC24]` cited in body prose), and Section 1.4 (replaced raw `\|` in table cell, exact `[Dam26]`/`[Hua26b]` locators, `log(2R)` factor noted for `[Dam26]` (I) and (D1)).
- Updated `verify.py`: added `terms` guards (`terms >= 2` in `cos_bounds`), verified exact diamond sizes (`11` and `13`), added exact check of `L_4(1/r) = 42(sum x_i^4 - 3 sum_{i<j} x_i^2 x_j^2) r^{-9}`, added elementary-constant checks (including `cosh(1/4) - 1 < 1/16`, `exp(1/4) < 2`, `1/100 - (3/64)^2 > (1/12)^2`, `2(3 pi + 2) < 40`, `15 s_b < rho_1 / 2`), locked the four Bernstein-ellipse upper bounds, upgraded NC6 to iterate over all 48 standard unimodular mirror bases at `w = (1, 1, 0)`, and replaced `math` (`isqrt`, `gcd`, `floor`, `ceil`) with pure-integer helpers so `verify.py` imports only `fractions`, `itertools`, and `sys`.
- Clean-directory single-threaded replays of `verify.py` (Python 3.13.18, `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1`): all 6 modes (`-I -B`, `-I -B -O`, `-I -B -OO`, `-I`, `-O`, `-OO`) exited 0 with 0 B stderr and byte-identical 9-line, 1000-byte stdout saved to `check_output.txt` (no extra files created after `-I -B`; passing an unexpected CLI argument `--extra` exited 1).
- AST audit of `verify.py`: 0 `assert`, 0 float/complex literals or names, 0 true-division operators, imports restricted to `fractions`, `itertools`, and `sys`, all 57 `**` nodes have nonnegative integer exponents.
- Line-level `difflib.SequenceMatcher(..., autojunk=False)` overlap of `verify.py` (stripped non-comment lines): vs #5985 `check.py` `0.0049` (0 blocks `>= 3`, 1 shared line `>= 18` chars: `if __name__ == "__main__":`); vs #5985 `check_density.py` `0.0050` (0 blocks `>= 3`, 1 shared line `>= 18` chars: `if __name__ == "__main__":`); vs #4785 `verify_all.py` `0.0059` (0 blocks `>= 3`, 2 shared lines `>= 18` chars: `for i in range(3):`, `if len(sys.argv) != 1:`).
- Re-verified Crossref author/title metadata for `10.1007/BF01982711` (`Barry Simon`) and `10.1007/BF01982712` (`Elliott H. Lieb`), and checked `hmyuuu/OP` at `aea57b40f9cae45b02cb906b08e5708d76044886` for `LICENSE` / `LICENSE.md` (both HTTP 404).
- Compiled all extracted LaTeX math expressions with `pdflatex -interaction=nonstopmode -halt-on-error` (strict zero-leftover-dollar guard): `proof.md` (169 display + 5,481 inline = 5,650) and `README.md` (0 display + 188 inline = 188), both exit 0 with 0 errors and 0 warnings; `issue_draft.md` and `log.md` contain 0 math expressions (total 5,838). Verified 29/29 references cited in non-table body prose, 34/34 Section 1.4 rows covering all 30 numbered results, uniform GFM table pipe counts, 0 odd backticks, and 0 prose exclamation marks.
- Release hygiene, citation, and disclosure checks passed cleanly on all 6 files.
