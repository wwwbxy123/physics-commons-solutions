# Work Log — PC-3685

All timestamps are UTC. Paths are relative to the submission package.

## 2026-12-23T14:23:40Z — Problem intake
- Read the authoritative statement of PC-3685 (`PC-003685`, *New intrinsic-extremality classes and the planar gauge-theory question*, `research_frontier`, `E1`, `status: open`, `verification: expert`, no milestones, no official checking program).
- Checked `commons_contributions.json` (3,015 accepted solutions) and cached Physics Commons issue snapshots: 0 entries for `PC-3685` / `PC-003685` / `intrinsically extremal` / `intrinsic extremality` / `JHEP05(2026)027`. Two distinct entries in `commons_contributions.json` mention `2502.18033`: `#1761` (`PC-1976`, grade A, 2026-12-16, unrelated) and `#5044` (`PC-3684`, grade B, 2026-12-23, on Conjecture 1 / enhanced crossing symmetry; repository not opened or copied).

## 2026-12-23T14:24:49Z–14:35Z — Prior-art search and primary sources
- Downloaded and read in full the arXiv v1 TeX source of Gadde and Jain (`arXiv:2502.18033v1`, 25 Feb 2025, 1,349 lines) and the published open-access PDF (`JHEP 05 (2026) 027`, DOI `10.1007/JHEP05(2026)027`, 41 PDF pages (unnumbered cover plus printed pp. 1–40), published 5 May 2026; fetched 14:26:24Z). Noted that the published §2 (p. 5) explicitly adds that no relation is assumed between $m_\phi$ and the exchanged masses $m_i$, and repeats Definition 6 as Definition 7 in §6.2; §3.2 retains the open-problem sentence on other IE S-matrices and large-$N$ gauge theories.
- INSPIRE `refersto:recid:2894420` (after correcting an initial `refersto:arxiv:2502.18033` syntax query that returned 25,492 unrelated records): 7 citing papers (`2508.09246`, `2510.07991`, `2511.16280`, `2605.11084`, `2610.02124`, `2612.00152`, `2612.35453`). Downloaded all 7 full arXiv HTML texts (14:26:33Z) and scanned them: all 7 have 0 occurrences of `intrinsic` and cite `2502.18033` only in passing.
- OpenAlex `cites:W4415187910`: 6 citing records (subset of the 7 INSPIRE records).
- Author checks: INSPIRE recent papers by A. Gadde (11 papers, 2025–2026) and arXiv author search for `Shraiyance Jain` (5 papers: `2509.06348`, `2502.18033`, `2406.17447`, `2308.16247`, `2301.04980`): no follow-up on IE S-matrices.
- arXiv keyword search for `"intrinsically extremal"` and `"intrinsic extremality"`: 12 unrelated hits each; also checked abstract of `2610.27084` (IR extremality and UV softness in string bootstrap), unrelated.
- Palomar registry API (`trust=all`, no `limit`): `Veneziano`, `intrinsic extremality`, `intrinsically extremal`, `Gadde`, `2502.18033`, `PC-3685` each returned 0 entries; `S-matrix` returned 25 unrelated entries; `recent.json` (612,336 bytes) had 0 matching hits.
- `mathpreprints` snapshot (2,232,467 bytes): 0 hits; `mathpreprints.org/sitemap.xml` (417 URLs): 0 relevant.
- AIRR index snapshot: 0 hits for `PC-3685`, `2502.18033`, `intrinsically extremal`, `intrinsic extremality`, `Shraiyance`; 19 raw substring matches for `Veneziano` across 9 distinct items (of 2,807; all Witten–Veneziano or Veneziano large-$N$ lattice QCD); 3 raw substring matches for `Gadde` in 1 distinct item (Rényi multi-entropy).
- Zenodo API: 0 hits each for `"2502.18033"`, `"intrinsically extremal"`, `"intrinsic extremality"`, and `"PC-3685"` (the fourth retried once after a read timeout).
- Hexagon (`hexagonmath.org/search?q=Veneziano` plus web search): 0 relevant. aiXiv (`aixiv.online/search` for `Veneziano`, `2502.18033`, `intrinsic extremality`, `Gadde Jain`, plus web search): 0 relevant (only an unrelated Pell-equation paper `2611.02269`). LeftToSolve API: `Veneziano` 0, `Gadde` 0, `intrinsic` 124 (0 matching extremal/veneziano/s-matrix/regge/gadde/amplitude/meson).
- Downloaded and inspected TeX sources of Häring–Zhiboedov (`arXiv:2311.13631v1`, §§1, 2, 4, Appendices D–E) and Caron-Huot–Komargodski–Sever–Zhiboedov (`arXiv:1607.04253v1`, §1).

## 2026-12-23T14:34Z–15:00Z — Exploration, abandoned routes, and proof design
- **Abandoned route 1 (polynomial-modified Veneziano as a new class):** Tested $P(s,t) M_V(s,t)$ and zero-line replacements such as $(s + 2t)(2s + t) M_V$ and hyperbola factors. Discovered that every symmetric polynomial $P(s,t)$ giving polynomial residues for $P(s,t)\Gamma(1-s)\Gamma(1-t)/\Gamma(M_0 - s - t)$ expands (after an integer shift $u = s + L, v = t + L$) into a finite Khuri sum ([HZ, Eq. (4.3)]) with $0 \le k \le i$. Turned this into Lemma 4.3 and Theorem B (full classification of finite-sheeted UIE amplitudes via the Antidiagonal Parity Lemma), retaining $M_{\text{unit}}$ only as an explicit unitary/Regge-bounded finite-sum example (Proposition 4.4).
- **Abandoned route 2 (Matsuda / Mandelstam global UIE):** Explored $T_{0, 1/2, \lambda}$ and $T_{a_0, 0, \lambda}$ numerically; proving global UIE would require delicate two-variable complex WKB/Stokes control and both already sit inside [HZ, Eq. (4.6)]. Also tested Matsuda at $\lambda = -1$ (seeking a divergent Khuri series): positivity breaks ($R_4(1) = -9$, $R_{20}(1) = -65957889$).
- **Abandoned route 3 (periodic $P(e^{2\pi i s}, e^{2\pi i t})$ and $M_V(s^2, t^2)$):** Periodic constructions gave either equidistant poles or alternating residue signs; $M_V(s^2, t^2)$ has unbounded-below poles $\pm\sqrt{n}$ and alternating signs. Replaced with $M_{\cot}(s,t) = \pi(\cot(\pi s) + \cot(\pi t))$ for the unbounded-below boundary remark (Proposition 2(b)).
- **Abandoned route 4 (shifted $M_{\text{unit}}$ at $a = 1/3$):** Did not reduce directly to [AEHM] because $(k + 1/3)/(k + 1) < 1$; kept $a = 0$ (exact reduction to $R_n^{\mathrm{I}}(x)$ for all $n \ge 1$).
- **Successful proof architecture:**
  - Formalized UIE (Definition 2.3) and proved uniform bottleneck matching (Lemma 2.4) and IVT spin-parity alternation (Proposition 1).
  - Proved Theorem A (unconditional UIE equidistance without EC, unit degree increase, linear excess-zero bound, linear Regge trajectory, and $u$-channel fixed-angle exponential softness) and Corollary 3.2 ($-T_{\text{CR}}$ is not UIE for $r > -1, r \ne 0$).
  - Constructed the super-exponentially damped diagonal Khuri family $M_c$ ($q = 10^{-14}$, Theorem C) and proved UIE via an exhaustive three-regime Rouché covering, plus polynomial-freeness and inequivalence to all finite integer-shifted Veneziano sums, $T_{a_0, a_1, \lambda}$, and $T_{\text{CR}}$.
  - Found sub-threshold even-block pole deletion $M_{\text{gap}, S}$ and $M_{\text{gap}, S, c}$ (Proposition 2(a)), noting $M_{\text{gap}}$ is both UIE and EC with poles $\{1, 4, 5, 6, \dots\}$.
  - Formulated $d = 2$ kinematics and $d \ge 3$ conditional obstructions (O1)–(O5) (Theorem D); skipped citing unverified exact 2D 't Hooft eigenvalues.

## 2026-12-23T15:01Z–15:11Z — Additional sources and design-stage corrections
- Fetched and inspected Arkani-Hamed–Eberhardt–Huang–Mizera (`arXiv:2201.11575v1`, §§1–4.1, Appendix A.1), arXiv abstracts/metadata for Cheung–Remmen (`arXiv:2302.12263v1`) and Polchinski–Strassler (`arXiv:hep-th/0109174v1`; after an initial wrong ID `hep-th/0112229` was discarded), and INSPIRE metadata/abstracts for Brodsky–Farrar (1973), 't Hooft (1974), and Callan–Coote–Gross (1976).
- Caught and fixed design-stage issues before drafting:
  1. Regime 2b inner radius $Z_0/8$ gave $2(9^3 - 8^3)/7^3 > 1$; shrank to $Z_0/16$ ($1634/3375 < 0.49$) and split Case 3b at $S_0/20 + 1/4$.
  2. Regime 2b large-$Z_0$ Rouché: introduced truncated $H = \sum_{j=0}^{j_1} f_j/f_k$ ($j_1 = k + \lfloor Z_0/4 \rfloor$), bounded $|r_\ell|^{-1} \le 16(1+d)^2 q^{2d}$ directly for $\ell < k$ (allowing $w \in \{2, \dots, 2k+1\}$), raised split to $S_0 = 250$, and set $q = 10^{-14}$.
  3. Theorem A(c): replaced full disk $|s| < S_k$ with $\Omega_k = \{\operatorname{Re} s > -x_1/2, |s| < S_k\}$ to avoid the logarithm branch cut.
  4. Theorem A(f): derived $\operatorname{Re} \rho \le p_{M^{(n)}} = O(n)$ directly from the $I(t, M)$ induction.
  5. Lemma 2.4: introduced $C_1 = C_0 \min(1, r_0/2)^{\gamma - 1}$ for $r_0 < 2$.
  6. Lemma C.4: added $|z| > 300$ branch in Regime 2a / Case 3b(3), and raised UIE $r_0$ from $1$ to $3$ ($K_0 = 48$).

## 2026-12-23T15:19Z–15:39Z — Line-by-line pre-draft audit and `verify.py`
- Re-checked exact source numbering and wording in [GJ], [HZ], [CKSZ], and [AEHM].
- Caught and fixed five further details during the pre-draft audit:
  1. Lemma C.3(2): bounding $|h'/h|$ via $h_{\max}/h_{\min}$ gave $16/9 > 1/2$ at $\kappa = 10^{-4}$; replaced with a holomorphic square root $g = \sqrt{h}$, giving $|w_j'| \le 8/R_0 + (4/\sqrt{3 R_0}) d^{-1/2} \le 1/2 + d^{-1/2}$ without needing a lower bound on $|h|$.
  2. Theorem A(c): included the $\log(4/3) < 1$ term inside $(\tilde d_1 + L/\delta_{\min})(\log(x/x_1) + 1) + 1$.
  3. Theorem A(d): added the leftward propagation of $I(t, M)$ on $(4m_\phi^2, p_1)$, proving $p_1 \le 4m_\phi^2 + \alpha^{-1}$ and hence $S \subset (m_1^2, 4m_\phi^2]$, making Theorem A(d) + Proposition 2(a) an exact if-and-only-if classification of UIE pole sets in $\mathcal{A}(m_\phi^2)$.
  4. Proposition 4.4: derived $d = 5$ directly from even $d = 6$ via a self-contained summation-by-parts identity $C_j^{(3/2)} = \sum_{m=0}^{\lfloor j/2 \rfloor} (c_m - c_{m-1}) C_{j-2m}^{(1)}$ ($c_m - c_{m-1} > 0$), avoiding reliance on odd-$D$ continuation in [AEHM].
  5. Lemma C.5(4)–(5): added the local branch-slope check (2.2) at $(0, n)$ so inequivalence holds even for reduced zero sets, and extended $T_{a_0, a_1, \lambda}$ to all $\lambda \in \mathbb{C} \setminus [1, \infty)$.
- Wrote `verify.py` (Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0; 256-bit `arb`/`acb`, zero floating-point literals, zero `assert`s).

## 2026-12-23T15:39:22Z–15:41:44Z — Verification runs and clean-directory replay
- `15:39:22Z`: First clean-directory run of `python3 -W error -I -B verify.py` caught a sign error in the expected 2D Gram determinant (`-s t u / 4` vs. actual `+s t u / 4` in signature $(+, -)$). Fixed to `+s t u / 4`, added an explicit branch-cut guard before `acb.sqrt()`, and replaced `while cur != 0` with `while bool(cur == 0) is False`.
- `15:39:57Z`: Second run passed all rational and symbolic sections; in the Regime 1 `acb` circle check, 64 arcs produced interval-division overestimation (`[+/- 0.452]` on `abs(r0)`). Refined to 256 arcs on `|z| = 1` and 128 arcs on `|t - t_0^+| = R_0/4` (and 128 arcs in `certify_simple_zero_q0`).
- `15:41:29Z–15:41:44Z`: Final clean-directory replays with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`:
  - `PYTHONHASHSEED=1 python3 -W error -I -B verify.py` -> exit 0, 0 bytes stderr, `ALL CHECKS PASSED (total require calls: 103457)`.
  - `PYTHONHASHSEED=2 python3 -W error -I -B -O verify.py` -> exit 0, 0 bytes stderr, byte-identical (`cmp` clean).
  - Saved exact output to `check_output.txt`.

## 2026-12-23T15:42Z–15:55Z — Drafting, self-audit, and competing-issue check
- Drafted `proof.md`, `README.md`, `issue_draft.md`, and `log.md`.
- Self-audit edits to `proof.md`: simplified Theorem B(3) necessity to invoke Theorem B(1) directly; tightened Theorem A(e) propagation to cover $R \le |t_* - p_1|$ via the identity theorem in $s$; standardized UIE tuple order to `(r_0, K_0, gamma, C_0)`; corrected the sign in the exponent of $\tilde B_k$ in Proposition 2(a) to `(\tilde s + \tilde t - 2)/(k - 1)`; tightened "nonconstant" to "non-affine" $\delta_n$ in Theorem D (O3); and aligned `K_0^*` and `R_p` notation.
- `15:54:54Z`: Read-only GitHub check `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search '"PC-3685" OR "PC-003685"'` returned only 1 unrelated closed issue (`#4110`, `PC-5034`, U(1)-conserving random circuits); 0 competing submissions for PC-3685.
- `15:54:54Z`: Verified LaTeX delimiter/tag balance (`proof.md`: 12 unique `\tag`s, all referenced, 0 odd-`$` lines), Python 3.10 AST of `verify.py` (0 `assert`, 0 float/complex literals, 0 `Not`/`NotEq`, 0 constant divisions), exact `Log g(z; n, t)` expansion in Lemma C.5(4), and exact `Credit consent` lines in `issue_draft.md`.

## 2026-12-23T16:59Z–17:04Z — Prose-only v2 polish and updated snapshot check
- Checked updated `commons_contributions.json` snapshot (3,099 accepted solutions, up from 3,015 at intake): still 0 entries for `PC-3685`.
- Verified [CCG] full page range `1649–1669` (vol. 13, issue 6) via Crossref API (`10.1103/PhysRevD.13.1649`), and verified [HZ, §4.5] (`T_{>0}` spin-0-subtracted amplitude) directly in the `arXiv:2311.13631v1` TeX source.
- Corrected prior-art/metadata counts above: JHEP PDF is 41 PDF pages (cover + pp. 1–40; 41 formfeeds, previously written 42); cached arXiv searches for `"intrinsically extremal"` and `"intrinsic extremality"` show 12 unrelated results each (previously written 11); AIRR counts of 19 (`Veneziano`) and 3 (`Gadde`) are raw substring matches across 9 and 1 distinct items of 2,807.
- Applied prose-only refinements to `proof.md`, `README.md`, and `issue_draft.md` (`verify.py` and `check_output.txt` kept byte-identical to v1): added the rescaled bound $2 + \sqrt{b}\,\delta^{-1/2}$ for $M_{\text{gap}, S, c}$ of spacing $b$ (§1.1 and §6); defined/cited PIE and NIR ([GJ, Definitions 4–5]) and added the $R_1$-crossing justification in Proposition 1(2); changed "violate" to "trigger" for (O2)–(O5) in §7.2 Remark 2; changed `= 1/2` to `\ge 1/2` for $\operatorname{dist}(w, \mathbb{Z}_{\ge 2})$ on $\partial U$ in Lemma C.4 Regime 1; made $t \notin \mathcal{P}$ explicit in the Regge bounds of Proposition 4.4 and Proposition 2(a) and noted the degree-$(t + 1)$ polynomial limits at $t \in \{2, 3\}$; sharpened wording in Lemma 2.1 (holomorphic on $(\mathbb{C} \setminus \mathcal{P}_j)^2$), Lemma C.5(4) (finite-order Taylor expansion with remainder), and Proposition 2(b) (Khuri series converging locally uniformly on $(\mathbb{C} \setminus \mathbb{Z}_{\ge 0})^2$); noted $S = \emptyset$ already for $m_1^2 \ge 4m_\phi^2$ under UIE, noted [HZ, §4.5] $T_{>0}$, and noted in `README.md` that Proposition 4.4 cites published [AEHM] for $B_{n,j}^d \ge 0$ ($d \in \{4, 6\}$); updated [CCG] to `1649–1669`; and tightened the `Result:` line in `issue_draft.md` to under 1,400 characters (moving the $M_{\cot}$ remark to `Notes:`).
