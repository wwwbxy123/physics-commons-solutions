# Work Log — PC-2256

All timestamps are UTC. All paths are relative to this submission directory.

## 2026-12-23T12:38Z — Problem intake

- Read the authoritative statement of PC-2256 (`PC-002256`, https://openrsi.foundation/openrsi-physics/#commons/p/PC-2256): planar $q = 2$ FK–Ising model on the square lattice of mesh $1/n$ in $[-1, 1]^2$, Dobrushin boundary conditions (wired arc on the right, free arc on the left), boundary change points $a, b$, fixed real $\lambda \neq 0$, $\beta = \beta_c + \lambda/n$; prove or disprove that the scaling-limit law $\mu_\lambda$ of the complete oriented exploration curve (modulo increasing reparametrization) is absolutely continuous with respect to critical chordal $\mathrm{SLE}_{16/3}$.
- Status: `partially_resolved`, `verification: expert`, no milestones, no official checking program. Catalog settled part (which leaves its `url` and `locator` fields empty and does not print the preprint ID) corresponds to `aiXiv:2610.00976`, recording convergence to a unique massive $\mathrm{SLE}_{16/3}$ with a.s. finite drift energy on finite capacity intervals $[0, T]$ and leaving complete-curve absolute continuity vs. singularity open (Remark 6.4).

## 2026-12-23T12:39Z–13:04Z — Initial prior-art search and reference retrieval

- `12:39Z`: Fetched `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` (2,982 solutions). Zero entries for PC-2256. Noted accepted issue `#1625` on the distinct problem PC-2570 (grade A, 2026-12-16, mutual singularity of thermal nested $\mathrm{CLE}_3$); its review noted reliance on the unrefereed preprint `arXiv:2610.32860`, motivating a self-contained proof relying solely on published, peer-reviewed papers. (Issue `#1625` is not used in our proof.)
- Queried `arxiv.org/search` for `massive SLE`, `FK-Ising`, `near-critical Ising interface`, `"16/3" SLE`, and `"Yu Feng" Ising` (newest Yu Feng paper `arXiv:2611.35535`, unrelated; `arXiv:2610.32860` treats spin-Ising $\mathrm{SLE}_3$ only). An initial `"absolute continuity" SLE` query at `12:55Z` returned HTTP 400 (re-run cleanly below).
- Queried `aixiv.online/search` for `FK-Ising`, `massive SLE`, `near-critical Ising interface`, and `thermal FK-Ising`: only `aiXiv:2610.00976` was relevant; checked abstracts of `aiXiv:2612.07046` (Källén–Lehmann upper gap, magnetic field) and `aiXiv:2612.06552` (planted measures / RFIM), both unrelated.
- Queried `zenodo.org/api/records`: the filtered query `"FK-Ising" AND (massive OR thermal OR "near-critical" OR "absolute continuity")` returned 2 unrelated records (`25201154`, `24405476`); `"massive SLE"` returned 0. (A subsequent bare `"FK-Ising"` query returned 11 records, all unrelated.)
- Ran web searches across `hexagonmath.org`, `aixiv.online`, `airr.science`, and `zenodo.org`, plus errata/corrigenda checks for [DCM22] and [DCGP14] (no official errata found). Direct API probes to `hexagonmath.org/api/papers` returned SPA HTML and `airr.science/api/search` returned empty.
- Downloaded and inspected sources:
  - `arXiv:2610.32860` v1 (TeX and abstract page, [Fen26]).
  - `aiXiv:2610.00976` v1 (`12:40Z`, PDF/text, [OAI26]; §2.1, Theorem 2.1, Remark 6.4).
  - `arXiv:2502.02554` v3 (TeX and abstract page, [GK25]; §2.5, Conjecture 2).
  - `arXiv:2103.04649` v3 (TeX and abstract page, [Par22]; §1).
  - `arXiv:1111.0144` v4 (TeX and abstract page, [DCGP14]; Definition 1.1, Theorems 1.2–1.3, §2.1).
  - `arXiv:1312.7785` v1 (TeX and abstract page, [CDCH16]; Theorem 1.3).
  - `arXiv:1312.0533` v2 (TeX and abstract page, [CDCHKS14]; §1, Theorem 2, orientation convention).
  - `arXiv:1212.6215` v3 (TeX and abstract page, [KS17]; §1.2, §2.1.1, §4.1.2, §4.1.5).
  - `arXiv:2011.15090` v1 and the published 83-page PDF of [DCM22] (`13:03Z`, *Forum of Mathematics, Pi* 10, e23, DOI `10.1017/fmp.2022.16`). An initial guessed Cambridge Core PII (`S205050862200018X`) returned an unrelated 35-page PDF and was deleted; the correct file (`S2050508622000166a.pdf`) was fetched via the DOI and checked on pp. 3–7, 12, 14–20, 22, 44–45, 73 (including visual inspection of pp. 7, 12, 73).
  - Also fetched `arXiv:0912.4253` and `arXiv:1008.2645` during exploration; neither was needed or cited in `proof.md`.

## 2026-12-23T13:30Z–13:31Z — Exploratory numerical sanity check (not part of proof)

- Before committing to the affirmative direction, ran a single-threaded C++ Swendsen–Wang Monte Carlo sanity check (`mt19937_64`, seed `1234567`, exit 0, ~19 s, completed `13:31:15Z`) for critical $q = 2$ FK–Ising ($p = p_c = 2 - \sqrt{2}$) on $\{0, \dots, L\}^2$ with Dobrushin boundary conditions (wired on right half of boundary, free on left half). This floating-point simulation is purely exploratory and is not used in `proof.md`:

```text
L=  8 nsamp=1200 E|g|=  104.2  Var(o)/L^2=0.7785  E[Var(o|g)]/L^2=0.3010  Var(E[o|g])/L^2=0.4776
L= 16 nsamp=1200 E|g|=  309.1  Var(o)/L^2=0.8787  E[Var(o|g)]/L^2=0.4050  Var(E[o|g])/L^2=0.4743
L= 32 nsamp= 800 E|g|=  948.8  Var(o)/L^2=0.9795  E[Var(o|g)]/L^2=0.5672  Var(E[o|g])/L^2=0.4130
L= 64 nsamp= 400 E|g|= 2943.2  Var(o)/L^2=1.0968  E[Var(o|g)]/L^2=0.6316  Var(E[o|g])/L^2=0.4660
```

- Observed logarithmic growth of $\mathrm{Var}(o)/L^2$ alongside roughly constant $\mathrm{Var}(\mathbb{E}[o \mid \gamma])/L^2$, consistent with $O(n^2)$ specific-heat cancellation.

## 2026-12-23T13:35Z–13:49Z — Proof design and initial drafting

- Skipped the alternative route of building on the finite-capacity drift-energy formulation of [OAI26] to compare complete infinite-horizon curve laws (note that [OAI26] already states an unrefereed half-line bound $\mathbb{E}\int_0^\infty J_t^2\,dt \le K m^2 \mathrm{area}(\Omega)$ in Proposition 4.1, (4.2), p. 17, and $C_t \le K J_t$ in (5.9), p. 26, for $m > 0$, while Proposition 5.1, (5.3), p. 25, states finite-$T$ drift energy and Remark 6.4, p. 40, leaves infinite-horizon curve-law comparison and mutual absolute continuity outside Theorem 2.1), because a discrete uniform-in-$n$ KL/Rényi bound in the log-odds parameter $\theta = \log(p/(1-p))$ gives a stronger, unconditional result (tightness, mutual absolute continuity, finite KL in both directions, and all $L^r$ moments for every subsequential weak limit) without depending on the unrefereed preprint [OAI26].
- Observed that FK–Ising Dobrushin (wired/free) is an unconditioned FK–Ising measure with at most one non-singleton boundary block $W_n$, avoiding the spin-Ising boundary-disconnection conditioning and strip-identity step of [Fen26] and covering arbitrary distinct $a, b \in \partial [-1, 1]^2$ (including corners and same-side points).
- Subtleties caught and resolved during drafting of `proof.md`:
  1. Edge-partition overlap of $E(W)$ between $E_{\mathrm{in}}$ and $E_{\mathrm{out}}$ in Lemma 2.5: resolved by requiring $e \cap C \neq \emptyset$ in $E_{\mathrm{out}}$ so $E \cap E(W) \subseteq E_{\mathrm{in}}$.
  2. Missing boundary edges on $\partial Q_{n-K}$ at radius $a_e$: resolved by working purely in $\ell^\infty$, requiring $E(Q_{n-K}) \setminus E(\partial Q_{n-K}) \subseteq E_n$ in (A1), and setting $r_\Omega(e) = \max(1, \lfloor (a_e - 1)/4 \rfloor)$ so $4 r_\Omega(e) \le a_e - 1$ for $a_e \ge 5$.
  3. Non-planar boundary conditions in ratio mixing for $p > p_c$: avoided invoking duality in [DCM22, Proposition 2.9] by proving Lemma 2.6 directly from Lemma 2.4(Ra) and Lemma 2.5.
  4. Possible non-differentiability at $p = p_c$ when integrating [DCM22, Corollary 7.1]: applied the mean value theorem on $[p, p_c - \eta]$ (or $[p_c + \eta, p]$) and let $\eta \downarrow 0$ using continuity of $u \mapsto \phi_u(A)$ on $(0, 1)$ proved from (DMP), (CBC), and (INF).
- Drafted `proof.md` and standalone exact-arithmetic verifier `verify.py`.

## 2026-12-23T13:51Z–14:08Z — Follow-up prior-art checks, citation audit, and fixes

- `13:51Z`: Read-only GitHub issues search on `OpenRSI-Foundation/physics-commons` for `"PC-2256"`: `total_count: 1`, solely issue `#2256` (`[Challenge] PC-2702`, unrelated).
- `13:51Z`: Web search on `lefttosolve.com` for `FK-Ising`, `massive SLE`, `PC-2256`, `16/3`: no matching entries.
- `13:52Z`: Re-ran URL-encoded `arxiv.org/search` for `"absolute continuity" SLE` (HTTP 200; inspected top 15 results ordered by announcement date, through `arXiv:2612.37260`): only `arXiv:2610.32860` is relevant (spin-Ising $\mathrm{SLE}_3$). Confirmed all other saved arXiv search pages returned valid search results.
- `13:56Z`: Re-fetched `commons_contributions.json` (3,015 solutions): 0 entries for PC-2256 (substring scan matched only `#1625` on PC-2570 and unrelated `#5311` on PC-12102).
- `13:58Z–14:02Z`: Queried Palomar full-registry API (`data.palomar-registry.org/api/v1/results`, `trust=all`, 4,099 results, 3,113 projects, revision 4027): 0 entries for `FK-Ising`, `massive+SLE`, `16/3+SLE`, `Garban+Kupiainen`, `2610.32860`, `2610.00976`, `2502.02554`, `Dobrushin+Ising`, `Ising+SLE`, `Fortuin`, and `PC-2256`; `Kasteleyn` (3), `random-cluster` (6), and `Loewner` (7) were all unrelated. Scanned Palomar `recent.json`: 0 relevant entries.
- `13:58Z–14:02Z`: Scanned `mathpreprints.org` index (415 papers): 0 matches for FK-Ising, Fortuin, Dobrushin, massive SLE, `16/3`, Garban, Kupiainen, or PC-2256; 14 broad-pattern title matches (3D Ising, spin glass, LPP, Voronoi percolation, quantum codes, Nichols algebra) and all Loewner full-text hits were unrelated.
- `14:00Z–14:08Z`: Verified 5 DOIs via Crossref: `10.1214/16-EJP3452`, `10.1007/s00220-013-1857-0`, `10.1017/fmp.2022.16`, `10.1007/s00220-022-04488-6`, and `10.1007/s00023-026-01740-w` (confirming [GK25] was published online in *Annales Henri Poincaré* on 2026-08-26). Checked OpenAlex citing papers for [Par22] (`W3133533492`, `cited_by_count=23`, 20 returned by `cites:` filter), [GK25] (`W4407186930`, `cited_by_count=12`, 9 returned), and [Fen26] (`W7223681836`, `cited_by_count=1`, 1 returned: `arXiv:2612.27205`); inspected the full abstract of `arXiv:2612.27205` (RFIM / planted measures, unrelated) and confirmed `arXiv:2610.32860` remains at v1.
- `13:51Z`: First execution of `python3 -I -B verify.py` exited with status 1 after 9.21 s: `[1/6]` and `[2/6]` passed, while `[3/6]` raised `RuntimeError: zero mean score` because an empty `sum(...)` at `m = 1` in `poly_cumulants` returned `int` `0` and `0 / 1` produced a `float` `0.0`.
- `14:02Z–14:08Z`: Patched `verify.py`: added `qsum` (starting at `Fraction(0)`) for all rational sums; removed unused `rat_exp_interval`; checked `2 * c[2] == Var` directly; added certified outward dyadic rounding `round_out` and tightened the finite-$h$ KL check in both directions at $x_1/x_0 \in \{6/5, 5/6\}$ (`M_sub = 512`, `lip = ne^3 / 2`, requiring `int_lo > 0` and relative width `< 1/5`); expanded the Lemma 5.2(2) exhaustive check to all 4 corners of $Q_2$ (7,424 configs); added `alpha = 0, 1` endpoint checks of (7.1) on $Q_1, Q_2, Q_3$.
- `14:05Z–14:08Z`: Line-by-line audit and edits to `proof.md`: corrected internal references (`Remark 1.3` to `Remark 1.4`, `Lemma 4.5` to `Proposition 4.6`); corrected `[KS17, §4.1.4]` to `[KS17, §4.1.2, §4.1.5]`; corrected the normalization of $\chi : \Omega \to \mathbb{D}$ in Remark 1.4(2) to match [OAI26, §2.1] ($\chi(z_*) = 0$, $\chi'(z_*) > 0$); aligned $n_* \ge 4(K+1)$ in (A1), Theorem 1.2, and Remark 1.4(3); explicitly stated designated boundaries in (DMP), Lemma 2.5, and §5.2; extended $\Delta_p(r, R)$ notation to $r = R$ and noted $\pi_4(u; r', R') > 0$ and the [DCM22, (1.30)] alternative for $\delta_L$; clarified Lemma 2.4(Ra) corner squares and Lemma 2.4(Rb) Case 2 dual rectangles and $v \notin V$; added $\mathrm{KL}(\alpha' \| \beta') < \infty$ in Lemma 3.3's Gibbs step and the same-sign clause in Lemma 4.3; explicitly set $C_2, C_3, C_J$ and $C_V$, indexed $B_{0,j}$ in Lemma 5.2(2), noted $y \ge 0$ in (6.1), noted adding nonnegative $r(e_i) < 1$ tuples and renamed $e_a, e_b$ to $f_1, f_2$ in Lemma 7.1; added the [Par22, §1] citation in the Abstract and the *Ann. Henri Poincaré* DOI for [GK25].

## 2026-12-23T14:05Z–14:11Z — Final verification and clean-directory replays

- AST audit of `verify.py` (Python 3.10 grammar): 54 `/` operators, 41 `**` operators (no negative literal exponents), 0 `/=` or `**=`, 0 float/complex literals, 0 `assert` nodes, 0 references to `float`/`complex`/`round`. An in-memory instrumented runtime trace (`14:11Z`, exit 0) hit 54/54 `/` sites (667,052 operations, all returning `Fraction`) and 41/41 `**` sites (4,923,061 operations, all returning `int` or `Fraction`), with zero runtime floats.
- Replayed `verify.py` in three separate clean directories (Python 3.13.18, single-threaded, offline):
  - `python3 -I -B verify.py`: exit 0, 63.98 s, 0 B stderr, 770 B stdout, no leftover files.
  - `python3 -I -B -O verify.py`: exit 0, 44.27 s, 0 B stderr, 770 B stdout, no leftover files, byte-identical (`cmp`).
  - Second (virtual-environment) Python 3.13.18 with `-W error -I -B verify.py`: exit 0, 43.21 s, 0 B stderr, 770 B stdout, no leftover files, byte-identical (`cmp`).
- Saved the exact 770-byte stdout to `check_output.txt`:
  - `[1/6]` `arithmetic_constants`: PASS
  - `[2/6]` `exploration_bijection`: `Q_1` exhaustive (56 arcs, 65,024 configs); `Q_2` (240 arcs x 4 configs)
  - `[3/6]` `kl_renyi_and_fk`: `E(W)` independence, exact KL/Rényi series (order 6), finite-$h$ KL, conditional FKG, Lemma 4.2
  - `[4/6]` `cut_vertex_and_boundary`: eq (2.2) (44,544 checks), 2-block negative control (`14205/31579 < 3/5`), Lemma 5.2(2) (7,424 configs), `Z_0` FKG (`6436/17875 >= 23884/80125 >= 73232/400625`)
  - `[5/6]` `half_annulus_geometry`: 2,736 parameter triples, 36 exact BFS separations
  - `[6/6]` `functional_graph_and_dual_annulus`: 1,364 `(psi, S)` pairs (`j=2,3,4`), Lemma 4.3 midpoint check
  - Final line: `ALL 6 CHECKS PASSED (exact integer/Fraction arithmetic, zero floats).`

## 2026-12-23T14:50Z–14:57Z — Revision after independent proof review

- Fixed a localized proof gap in Lemma 4.3 (`proof.md`): taking *arbitrary* crossing subpaths of the narrower annulus $x + \mathrm{Ann}(r_0 + 2, s - 2)$ need not preserve counterclockwise alternating order when a primal/dual pair makes an S-shaped fold between $|z - x|_\infty = r_0$ and $|z - x|_\infty = s$ (e.g., at $r_0 = 20, s = 200$). Replaced that step with an explicit proof that: (i) records the constant/linear behavior of $\rho(z) = |z - x|_\infty$ on axis-parallel unit segments; (ii) restricts the full $\omega'$-dual-open crossings of $\overline{D_i}$ to $\hat\pi_i^* \subset D_i$ between their entry/exit edge midpoints on $\rho = r_0, s$ (pairwise disjoint even at corners); (iii) lifts $\gamma_1, \hat\pi_1^*, \gamma_2, \hat\pi_2^*$ consecutively to $\Gamma_1, \dots, \Gamma_4, \Gamma_5 = T\Gamma_1$ in the universal cover $\mathbb{R} \times [r_0, s]$ and selects the unique leftmost ($L'$-minimal) minimal crossing subarc $\alpha_\ell$ of each $\Gamma_\ell$ in $\mathbb{R} \times [r_0 + 2, s - 2]$; (iv) proves $\alpha_\ell \subset L'(\alpha_{\ell+1})$ using planar rectangle duality on a fine grid of mesh $h = 1/(2 N_0) < \mathrm{dist}_\infty(Z_B, Z_T)/4$; and (v) checks both outer ($[r_0 + \frac{3}{2}, s - \frac{3}{2}]$) and inner ($[r_0 + \frac{5}{2}, s - \frac{5}{2}]$) dual-boundary conventions (as well as $[r_1 \pm \frac{1}{2}, R_1 \pm \frac{1}{2}]$) with all dual vertices in disjoint $F_1, F_2$. Added the matching leftmost-crossing remark for $A_4(r, R) \subseteq A_4(r', R')$ in §2.1. Verified the leftmost-crossing selection on the $r_0 = 20, s = 200$ S-fold example (exact `Fraction` coordinates, both outer and inner conventions) and the segment observation on all primal/dual edges in $[-6, 6]^2$ in a scratch Python script (exit 0).
- Applied minor clarifications:
  - Added granular `cf.` attributions to [Fen26] on Lemma 2.3 (Lemma 2.6, Theorem 5.1, Appendix A), Proposition 5.1 (Proposition 5.12), §5.2 and Lemma 5.2 (generalizing Lemma 6.3, eliminating §7), Proposition 5.3 (Theorem 6.1, Proposition 6.4), and Lemma 6.1 (Lemma 4.2).
  - Noted in §2.1 that (FKG) and (CBC) hold for arbitrary partitions of $V$ and enlarged designated boundaries $\partial G$ via the quotient multigraph $G^\xi$, the FKG lattice condition, and Holley's inequality (cf. [KS17, §4.1.1]).
  - Clarified [OAI26] details in `log.md`, Remark 1.4(2) of `proof.md`, and `issue_draft.md` (empty `url`/`locator` in the catalog settled entry; half-line bound on $J_t$ in Proposition 4.1, (4.2), p. 17, and $C_t \le K J_t$ in (5.9), p. 26, vs. finite-$T$ Proposition 5.1, (5.3), p. 25, and Remark 6.4, p. 40; counterclockwise $(b_\delta a_\delta)$ wired orientation, covered by Remark 1.4(1)).
  - Aligned "for subsequential scaling limits of the interface" in the Abstract of `proof.md`, changed "no massive fermionic observable" to "no direct use of a massive fermionic observable" in `proof.md` and `README.md` (noting [DCGP14, Theorem 1.3] uses it internally), and noted in Input 2.1 that (FE) also covers any finite threshold $r_0(\lambda_0, \varrho)$ implicit in [DCGP14, Theorem 1.3].
  - Recorded the exact filtered Zenodo query string in `log.md` (2 hits) and the bare `"FK-Ising"` count (11 unrelated hits).
  - Updated three comments in `verify.py` (three arcs instead of two; $p$-independent $E(W)$ component-count invariance on 4 masks; $(2, -2)$ and $(2, 2)$ as corner box centers on $Q_2$). Confirmed `ast.dump(..., include_attributes=False)` (Python 3.10 grammar) is identical to the prior `verify.py` (no executable code changed; `check_output.txt` unchanged).
- Replayed the updated `verify.py` in three separate clean directories (Python 3.13.18, single-threaded, offline):
  - `python3 -I -B verify.py`: exit 0, 45.84 s, 0 B stderr, no leftover files, byte-identical to `check_output.txt`.
  - `python3 -I -B -O verify.py`: exit 0, 45.95 s, 0 B stderr, no leftover files, byte-identical to `check_output.txt`.
  - Second (virtual-environment) Python 3.13.18 with `-W error -I -B verify.py`: exit 0, 40.31 s, 0 B stderr, no leftover files, byte-identical to `check_output.txt`.
