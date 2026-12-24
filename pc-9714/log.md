# Work log — PC-9714

All timestamps are UTC on 2026-12-23. Problem: PC-9714 (PC-009714), "Morse–Bott fixed sets and spectral recurrence on complex projective space", status `partially_resolved`, verification `expert`, no milestones, no official checking program — https://openrsi.foundation/openrsi-physics/#commons/p/PC-9714

## 1. Initial collision and prior-art sweep (2026-12-23T20:53Z–2026-12-23T21:02Z)

- **2026-12-23T20:53:21Z — GitHub issues (read-only, `OpenRSI-Foundation/physics-commons`, `--state all`):**
  - `"PC-9714" OR "PC-009714"`: 0 issues.
  - `"2310.00470"`: 0 issues.
  - `"2610.12279"`: 0 issues.
  - Phrase searches: 12 unrelated issues (`#3880`, `#704`, `#2123`, `#2799`, `#688`, `#1866`, `#3699`, `#2730`, `#1858`, `#2776`, `#3619`, `#4569`); closest were `#1866` and `#2123` on PC-6266 (Reeb pseudo-rotations). No competing or unaccepted repository was opened.
- **2026-12-23T20:53:21Z — OpenRSI Physics Commons contributions feed (HEAD check):**
  - `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` returned HTTP/2 200, `last-modified: Wed, 23 Dec 2026 19:10:43 GMT`, `etag: "6b2c1cb3-dd605a"`, 14,508,122 bytes (3,227 solutions). 0 entries for PC-9714; 2 unrelated keyword hits (`#1866` PC-6266, `#5173` PC-6604).
- **2026-12-23T20:54:43Z–2026-12-23T21:01:02Z — Preprint registries and literature databases:**
  - AIRR index (2,897 items): 12 unrelated hits, 0 relevant.
  - mathpreprints.org (live sitemap, 420 URLs): 1 unrelated hit, 0 relevant.
  - Palomar registry (`trust=all`, `recent.json` 645,605 bytes plus 14 queries): 0 relevant.
  - Zenodo (15 queries using `AND`; initial unquoted `PC-9714` tokenized the hyphen and gave 8,559 hits, re-run quoted `"PC-9714"` and `"PC-009714"` with 0 hits each; one transient failure on `"pseudo-rotation" AND Hamiltonian` was retried and returned HTTP 200 with 0 hits): 0 relevant.
  - LeftToSolve (5 queries): 0 relevant.
  - Hexagon public `/search` (9 queries; parser adjusted to match versioned links in raw HTML): 0 relevant (`2612.03301v1` / `2612.02383v1` are Yuan Gao on semi-continuous spectral invariants).
  - aiXiv (`2611.02066` matches `arXiv:2611.25362`, Wang–Yu on regularity below $C^2$, unrelated; 10 additional queries): 0 relevant.
  - arXiv math search (author and quoted-phrase queries; 10 abstracts checked): 0 prior resolutions of the "if" direction of Conjecture (ii), the Morse–Bott dichotomy, or Question 1.2 of arXiv:2610.12279v1.
  - Semantic Scholar citing-paper check: `2310.00470` returned 8 citing papers (all distinct, none resolving PC-9714); `2610.12279` returned 0. Queries for `1712.09766`, `2210.00771`, and `2310.14761` returned HTTP 429 on retry and were not bypassed (covered instead via arXiv author/phrase searches and a prior OpenAlex snapshot showing `W4394854947` with 10 total / 5 in 2026 and `W7221073967` with 0).

## 2. Primary-source inspection and Crossref update checks (2026-12-23T21:02Z–2026-12-23T23:02Z)

- Downloaded and inspected the arXiv TeX sources for all 14 cited references (and the bundled arXiv PDF for [Sch16], `arXiv:1606.05327v1`); publisher PDFs were not opened. Verified latest arXiv versions: `2610.12279v1`, `2008.11758v2`, `math/0108134v1`, `2310.00470v2`, `math/0205247v2`, `1002.0318v3`, `1712.09766v2`, `1812.05782v2`, `1810.09865v1`, `1505.07430v2`, `1606.05327v1`, `1905.04769v2`, `1904.06798v2`, `1507.02253v2`.
- Verified exact theorem, proposition, lemma, equation, and section numbers using `pdflatex -draftmode` `.aux` outputs and TeX source counter inspection (including `2610.12279v1` Question 1.2, Theorem A, Theorem C, and Theorem 7.8; `1505.07430v2` Theorem 2, Proposition 3, Theorem 5, §2.4.2, and Theorem 27; `2310.00470v2` Theorem 3.1, Example 3.2, and Remark 3.6; and `1606.05327v1` Theorems 1.1 and 9.18 in the bundled PDF).
- Queried Crossref `filter=updates:` on all 11 cited DOIs; every query returned `0` updates:
  - `10.2140/pjm.2024.328.119`: 0
  - `10.1007/s00222-018-0818-9`: 0
  - `10.1007/s00039-022-00619-2`: 0
  - `10.2140/gt.2021.25.3257`: 0
  - `10.2140/gt.2023.27.2833`: 0
  - `10.4007/annals.2022.195.3.1`: 0
  - `10.1142/s1793525318500267`: 0
  - `10.2140/gt.2012.16.2187`: 0
  - `10.1155/s1073792803210011`: 0
  - `10.1215/s0012-7094-03-11913-4`: 0
  - `10.1112/jlms.12665`: 0
  (Also checked 8 additional non-cited DOIs during screening, all returning `0`: `10.1007/s00222-022-01124-x`, `10.1007/s40598-019-00097-9`, `10.3934/jmd.2024007`, `10.1007/s00039-012-0159-6`, `10.3934/jmd.2012.6.205`, `10.3934/jmd.2008.2.249`, `10.1007/s11784-026-01301-y`, `10.1112/jlms.70541`.)
- Decided not to rely on any result of the unrefereed preprint [AS26] in any proof (kept strictly for context: Question 1.2 and Theorem C / Theorem 7.8).

## 3. Approaches explored and discarded

- **Counterexample attempts for "only if":**
  - Degenerate $C^\infty$ pseudo-rotation of $S^2$: ruled out by [GG22, Proposition 3.3].
  - Finite-order $\varphi \in \mathrm{Ham}(\mathbb{CP}^n, \omega)$ with $q$-torsion in $H_*(\mathrm{Fix}(\varphi^k); \mathbb{Z})$: ruled out and subsequently disproved in full by Theorem B and Corollary B.1.
  - Anosov–Katok limits with $\alpha_m \to 0$ or Jordan-block normal derivatives, autonomous approximations, Kochergin lifts, and Zoll $H = r$ on $D^*\mathbb{RP}^2$: none produced a valid $C^\infty$ counterexample.
  - $C^0$-rigid non-torsion $S^2$ map with $\ge 3$ periodic points: ruled out (and superseded by Theorem C).
- **Intermediate proof ideas discarded or corrected:**
  - Claiming every Morse–Bott fixed component is automatically symplectic: false without semisimplicity (Jordan blocks at eigenvalue $1$); avoided completely in Theorem B, which instead proves even dimension and orientability from $H_{\mathrm{odd}}(C; \mathbb{F}_2) = 0$.
  - Applying [Sh22a, Theorem B] directly over $\mathbb{F}_p$: fails when $p \mid (n + 1)$ because $QH_{\mathrm{ev}}(\mathbb{CP}^n, \mathbb{F}_p)$ is not semisimple; replaced by [Sh22a, Proposition 9] with the single-idempotent splitting $S = 1$, $E = ([\mathbb{CP}^n])$ (and [Sh22a, (11)]).
  - Bounding $\gamma_{S^2}$ directly by the width of a thin annulus (false; $c_{\mathrm{hom}}$ retains the enclosed area), using only boundary circles of Franks–Handel sublevel sets (obstructed by Dirichlet approximation on a Cantor set), and bounding $c_+ - c_-$ from a graph selector oscillation (wrong inequality direction): replaced by the two-thin-annuli graded small-window quantization argument in Section 5.
  - Working only over $\mathbb{F}_2$ for Theorem C: insufficient for $\gamma_{\mathbb{Q}}$ (a $2$-torsion example shows $\beta_{\mathbb{Q}}$ can exceed $\beta_{\mathbb{F}_2}$); upgraded to arbitrary field $\mathbb{F}$ using [Sh22b, Theorem A] for $S^1 = T^1$ together with [LZ18]/[Zap15] canonical $\mathbb{Z}$-orientations on the full $\pi_2(S^2, L_a)$-cover.
  - Omitting the $\pi_1(\mathrm{Ham}(S^2))$ twist: $G(z) = z$ has $c_{[S^2]}(G) - h(a) = 1 - a \notin (1 - 2a)\mathbb{Z}$ at $a = 1/4$; handled by squaring iterates $\ell_j = 2 m_j$ and applying Lemma 3.3(3), $\gamma_{\mathbb{F}}(G^{\natural 2}) \le 2 \gamma_{\mathbb{F}}(\varphi_G)$.
  - Noted a typo in [KS21, §5.1] writing $CF(L, \overline{H})$ versus [KS21, §2.5] $CF(L, H_1 \# H_2)$; verified the cylindrical-strip orientations directly so $w_{1,-}$ carries $G'$, the boundary node carries $G'$, and $w_{2,-}$ carries $\overline{G'}$.

## 4. Proof drafting and self-audit (2026-12-23T22:20Z–2026-12-23T23:05Z)

- Wrote `proof.md` containing Theorems A, B, C, Corollaries A.1, B.1, C.1, and Lemmas 3.1–3.4, 4.1–4.2, 5.1–5.6, keeping Theorem C and Corollary C.1 independent of Theorem B and [Sch16].
- Performed a line-by-line audit of `proof.md` and applied precision fixes:
  - Lemma 3.3: corrected the difference-flow generator from $\varphi_{G_\nu}^t (\varphi_G^t)^{-1}$ to $(\varphi_G^t)^{-1} \varphi_{G_\nu}^t$ (generated by $(G_\nu - G)_t \circ \varphi_G^t$); clarified the $\mathbb{F}((q))$ maximum in $\mathrm{Spec}^{\mathrm{ess}}(G; \mathbb{F})$, the endpoint identity $(\varphi_{\overline{sK}}^1)^j (\varphi_{sK}^1)^j = \mathrm{id}$, and the autonomous $K$ in the $\mathrm{SU}(n+1)$ lift.
  - Lemma 4.2: used $\psi = \varphi_{Q_{s, \eta}}$ ($s \to 0^+$) and passed to the limit $H' \to H$ before $\varepsilon \to 0^+$ so $\beta(\theta, \mathbb{F}) \le \gamma_{\mathbb{F}}(\theta)$ is proved explicitly.
  - Theorem B: noted the relative spin background class $\mathrm{pr}_1^* w_2(\mathbb{CP}^n)$ for $(L_0, L_1)$ and counted dimensions over an arbitrary block of $N$ consecutive degrees.
  - Lemma 5.1: aligned notation with [FH12, Theorem 1.2] ($\mathcal{W} = \mathcal{U} := \bigcup_{U \in \mathcal{A}} U$), noted the trivial case $z \in \mathrm{Fix}(\varphi)$, and corrected the parenthetical in the proof that $\prec$ is a strict total order.
  - Lemma 5.4(2): noted $T > 0$ and $\rho' \ge 0$ in the change of variables.
  - Lemma 5.5: avoided $0 \cdot \infty$ when $\int_V \omega_\Sigma = +\infty$ in (1); clarified the spin-structure/dual-complex comparison with [Sh22b, §2], used the explicit zero-curvature $1$-form $K_{\phi(s, t)}\, d\phi$ for time-reparametrization continuations, and specified the three-slot concatenation and trailing $f_0$ cutoff in (2).
  - Lemma 5.6: renamed the area offsets of $\partial_\pm B$ from $c_\pm$ to $d_\pm$ to avoid clashing with $c_\pm = c_{[S^2]}(G'_+), c_{[S^2]}(\overline{G'_+})$; extended almost complex structures from neighborhoods of the compact confinement sets; made $f_M(t, x) = \rho'(t)\eta_M x_3 / 2$ manifestly smooth at the poles; stated $\|G'_+ - G'\|_{C^0} < \varepsilon/4$, the time-reparametrization of $G'$ before Step 1, the cyclic-shift homotopy at $w_{1,-}, w_{2,-}$, the $I_1 \cap I_2$ containment for $\mu_{1:1}(z_M, -)$, $\mathrm{diam}(\mathrm{Spec}(H_0 : L_a)) = 2\eta_L < 2R - 2 < 2R - 2\varepsilon$, and $5\varepsilon < s/2 < s + 3\varepsilon$.
  - Theorem C: displayed $a_+(A_1) \le a_-(A_2)$ explicitly in the area chain.

## 5. Final collision re-check and exact-arithmetic verification (2026-12-23T22:43Z–2026-12-23T23:06Z)

- **2026-12-23T22:44:24Z — GitHub issues re-check (read-only, `OpenRSI-Foundation/physics-commons`, `--state all`):**
  - `"PC-9714" OR "PC-009714"`: 0 issues.
  - `"2310.00470"`: 0 issues.
  - `"2610.12279"`: 0 issues.
- **2026-12-23T22:44:24Z / 2026-12-23T22:52Z — OpenRSI Physics Commons contributions feed re-check:**
  - `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` had updated to `last-modified: Wed, 23 Dec 2026 21:46:56 GMT`, `etag: "6b2c4150-dfdf11"`, 14,671,633 bytes (715 problems, 3,283 solutions, 7 revisions). Downloaded and scanned: 0 entries for PC-9714 (5 substring matches to `9714` were an unrelated DOI, three decimal digits, and a commit hash), 0 for `2310.00470`, `2610.12279`, `1712.09766`, `spectral recurrence`, and `Shelukhin`; the same 2 unrelated `Morse-Bott` (PC-6604) and `pseudo-rotation` (PC-6266) hits; 10 `Ginzburg` hits (9 Ginzburg–Landau, 1 Reeb orbits in PC-6266).
- **2026-12-23T23:05:31Z — Exact-arithmetic verification (`verify.py`, Python 3.13.18, clean-directory copy, `env -i`, 1 thread):**
  - AST check at Python 3.9 grammar: 0 `assert` statements, 0 float/complex literals, all 20 `/` operations on `fractions.Fraction`.
  - Clean-directory replays (all exit code `0`, empty stderr, byte-identical 628-byte stdout, SHA-256 `259166a038a174809052056cc23724b0dd19411c70cc8f3d60a0396fd64b15b6`, saved to `check_output.txt`):
    - `python3 -I -B verify.py`
    - `python3 -W error -I -B verify.py`
    - `python3 -W error -I -B -O verify.py`
    - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`
    - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`
  - Output summary:
    - Check 1 (stabilization & Bezout): `configs=58180 (strict=57968, equal=212), bezout_pairs=3600`
    - Check 2 (CP^n spectral shift & cluster jump): `formula_cases=210, cluster_cases=3000`
    - Check 3 (Theorem B UCT & gradings): `profiles=270`
    - Check 4 (window shift sigma_s): `short_bars_killed=132, long_bars_surviving=18, inf_bar_cases=19, coupled_cases=12`
    - Check 5 (action windows & energies): `cases=324`
    - Check 6 (symbolic symplectic, action, & pi_2 identities): `all exact`
    - Check 7 (contradiction, signs, models, & subdivision): `grid_cases=45, dichotomy_cases=35, paths=3`
    - `ALL 7 EXACT CHECKS PASSED`
