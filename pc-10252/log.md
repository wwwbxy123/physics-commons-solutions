# Work Log — PC-10252 (Measure and Baire category of superhyperbolic Newtonian orbits)

All timestamps are UTC.

## 2026-12-23T21:06:28Z — Setup and problem inspection
- Read problem statement for PC-10252 (PC-010252, `research_frontier`, E3, `partially_resolved`, `verification: expert`, no checking program, no milestones).
- Authoritative problem: fix $N \ge 4$ and positive masses $m_1, \dots, m_N$ in $\mathbb{R}^3$ interacting only by Newtonian inverse-square gravity, with pairwise distinct initial positions and arbitrary initial velocities. For an orbit existing without collisions for every $t \ge 0$, let $D(t) = \max_{i,j} |q_i(t) - q_j(t)|$; it is superhyperbolic if $D(t)/t \to \infty$ as $t \to \infty$. Questions: (1) Lebesgue measure zero in the full phase space (stated as established for spatial $N = 4$); (2) meagre in the full phase space (contained in a countable union of nowhere dense sets).

## 2026-12-23T21:07:16Z–21:41:56Z — Prior-art and collision checks
- Physics Commons accepted-contributions feed (HEAD at 21:07:16Z): HTTP 200, `Content-Length: 14508122`, `Last-Modified: Wed, 23 Dec 2026 19:10:39 GMT`, `ETag: "6b2c1caf-dd605a"`, 3,227 solutions; 0 matches for `\bPC-0*10252\b`, `super-?hyperbolic`, `1811.08266`, `2302.12410`, `2202.08534`, `2609.00876`, or `non-?collision singularit`.
- Read-only GitHub issue searches on `OpenRSI-Foundation/physics-commons` (`--state all`):
  - `"PC-10252" OR "PC-010252"`: 0
  - `"1811.08266"`: 0
  - `"2302.12410"`: 0
  - `"2202.08534"`: 0
  - `"2609.00876"`: 0
  - `superhyperbolic OR "super-hyperbolic"`: 0
  - `"non-collision singularities"`: 0
  - `"2612.03496"`: 0
  - `"asymptotic velocity" celestial`: 0
  - `noncollision`: 3 unrelated (#2565 PC-5167, #371 PC-621, #3049 PC-10476)
  - `"Marchal-Saari"`: 1 unrelated (#5728, new problem on Birkhoff's 1927 three-body question)
- Registries and preprint searches:
  - AIRR index: 0 relevant matches.
  - `mathpreprints.org` (author index and live `sitemap.xml`, 38,737 bytes): 0 relevant matches.
  - Palomar (`api/v1/results?trust=all` and `recent.json`, 645,605 bytes): `superhyperbolic` 0, `super-hyperbolic` 0, `non-collision singularities` 0, `celestial bodies` 0, `asymptotic velocity` 0, `Marchal Saari` 0, `Knauf` 0, `Painleve` 0, `four-body` 13 (all unrelated), `Newtonian bodies` 5 and `noncollision` 1 and `Simon 1A` 1 (found `PALOMAR-2026-12-22-000059`, corresponding to `hexagon:2612.03496v1`, Toru Tanaka, *Almost-Everywhere Global Classical Motion for Five Newtonian Bodies*, 2026-12-18/22, unrefereed preprint with Lean 4 formalization covering finite-time singularities for $N = 5$; inspected its `main.tex` and confirmed 0 mentions of superhyperbolic orbits, asymptotic velocity, Baire category, or meagreness; not used as a mathematical input).
  - Zenodo: `superhyperbolic AND body` 0, `"super-hyperbolic" AND orbit` 0, `"asymptotic velocity" AND "four" AND "celestial"` 0, `superhyperbolic` 2 unrelated (24415131, 1072371), `"non-collision singularities" AND (meagre OR meager OR Baire OR measure)` 1 unrelated (20077771).
  - Hexagon public search: `superhyperbolic` 0, `super-hyperbolic` 0, `non-collision` 0, `noncollision` 1 (`2612.03496v1`), `asymptotic velocity` 0, `Knauf` 0, `Painleve` 0, `Simon 1A` 0, `four-body` 2 unrelated, `five-body` 5 (only `2612.03496v1` plus 4 central-configuration papers), `Saari` 2 unrelated, `Newtonian` 33 (all inspected; no superhyperbolic/meagreness paper). Also checked `2611.00136v2`, `2612.06631v1`, `2611.01283v1` abstracts (all unrelated).
  - aiXiv public search: `superhyperbolic`, `super-hyperbolic`, `non-collision singularities`, `four-body asymptotic velocity`: 0 relevant.
  - arXiv search: `superhyperbolic` 2 (`2302.12410`, `2203.07248` Coxeter polytopes); `"super-hyperbolic" orbit` 1 (`2302.12410`); `"non-collision singularities"` 6 (`2609.00876`, `2609.00793`, `2302.12410`, `1812.01286`, `1307.2645`, `0807.1747`); `"noncollision singularities"` 3 (`2302.12410`, `2202.08534`, `1409.0048`); `"asymptotic velocity" "celestial"` 4 (`2211.06768`, `1811.08266`, `1802.08566`, `1704.01339`); `"Marchal-Saari"` 2 (`2302.12410`, `2112.07450`).
  - Semantic Scholar returned HTTP 429 on `1811.08266`, `2202.08534`, `2302.12410`, `2203.07248`; `2609.00876` returned 2 citations (`2609.00793` and `hexagon:2612.03496v1`). OpenAlex citation records for `1811.08266` (9 total, 6 in 2026) and `2302.12410` (0) and targeted web searches found no prior proof of meagreness or nowhere denseness of superhyperbolic orbits for $N = 4$.
- Primary sources fetched and opened (arXiv TeX sources; publisher PDFs not opened):
  - `arXiv:1811.08266v1` (A. Knauf, *Asymptotic velocity for four celestial bodies*, *Phil. Trans. R. Soc. A* 376(2131), 20170426, 2018, DOI `10.1098/rsta.2017.0426`, Crossref `updates=0`).
  - `arXiv:1802.08564v1` (S. Fleischer, A. Knauf, *Improbability of Collisions in n-Body Systems*, *Arch. Ration. Mech. Anal.* 234(3), 1007–1039, 2019, DOI `10.1007/s00205-019-01406-4`, Crossref `updates=0`).
  - `arXiv:1802.08566v1` (S. Fleischer, A. Knauf, DOI `10.1007/s00205-018-1309-2`, Crossref `updates=0`; checked for context, not cited in proof).
  - `arXiv:2302.12410v1` (G. Huang, J. Xue, *Super-hyperbolic orbits and non-collision singularities in a four-body problem*, 2023; verified Section 1.3 paragraph before Conjecture 3; context only).
  - `arXiv:2202.08534v1` (J. Gerver, G. Huang, J. Xue, *A New Mechanism for Noncollision Singularities*, 2022; checked for context, not cited).
  - `arXiv:2609.00876v1` (M. Quaschner, *A general improbability result for non-collision singularities as subsystems with at most four particles*, 2026; checked for context, not cited).
  - `arXiv:2609.00793v1` (N. Duignan, M. Quaschner, *Blow-Up, Asymptotics, and Improbability of Collision Singularities in the n-Body Problem*, 2026; checked for context, not cited).
  - https://www.math.harvard.edu/media/CDM_Xue.pdf returned HTTP 403 (not bypassed, not cited).
  - Crossref metadata and `filter=updates:` also checked (all 0 updates): `10.1007/s00205-026-02227-y`, `10.1134/s1560354726510039`, `10.3934/dcds.2026027`, `10.1016/0022-0396(76)90101-7` (Marchal–Saari 1976; PDF not opened, not cited), `10.1016/0022-0396(77)90100-0` (Saari 1977; PDF not opened, not cited).

## 2026-12-23T21:15:00Z–21:55:00Z — Proof exploration and design
- Approaches tried and discarded:
  - Connectedness / intermediate-value curve from a $3+1$ orbit to $z \in S$ to force $2+1+1$: stalls when the exit time diverges continuously.
  - Direct perturbation of $v_4(T)$ or $SO(3)$ rotation of the three-body subcluster: fails when the ejection delay is arbitrarily long because of chaotic amplification of $O(t^{-3})$ tidal coupling.
  - Sundman / Marchal–Bozis $|L_3|^2 |E_3| > C_*$ alone: leaves the small-$|L_3|$ regime $|L_3|^2 |E_3| \le C_*$ open.
  - Direct Hopf three-body zero-measure capture argument for $2+1+1 \to 3+1$: obstructed by $O(t^{-3})$ tidal perturbation from the fourth body.
  - Lagrange–Jacobi $J'' \ge 2H$ alone for lower semicontinuity of $D(t)/t$: insufficient when $H \le 0$; replaced by a self-contained Graf-convexity lemma (Lemma 3.1).
- Working proof for spatial $N = 4$ (helicity obstruction):
  - Lemma 3.1 (Graf convexity, all $N \ge 2$): $\mathcal{U}_0 = \bigcap_{k=1}^\infty W_k$ is $G_\delta$, $S = S_{\limsup}$ is $G_\delta$, and globally surviving $y \in W_M$ satisfy $\liminf D_y(t)/t \ge M$.
  - Lemma 4.1 and Corollary 4.2 (all $N \ge 2$): openness around asymptotic-velocity orbits with $k \ge 2$ clusters of size at most $2$.
  - Lemma 4.3 (flyby convexity), Lemma 4.4 ($t^{2/3}$ escape barrier), Corollary 4.5 (self-contained $O(t^{2/3})$ diameter and bounded $L_A^I$ for fast $3+1$ orbits), and Lemma 4.6 (slow approach).
  - Theorem 5.1: fast $3+1$ orbits with $L(y) \cdot \hat u \ne 0$ lie in $\operatorname{int}(P_0 \setminus \mathcal{U}_0)$. Any nearby $z \in \mathcal{U}_0$ must undergo infinitely many messenger exchanges with $u_k \ge (1 + \nu/2)^k u_{\mathrm{base}}$, axis locked near $(-1)^k \hat u$, and $|L_D^I| + |L_{23}| \le 16 Q / \tilde u_k \to 0$, contradicting $|L(z) \cdot \hat u| > \frac{9}{10} |L(y) \cdot \hat u|$.
  - Proposition 6.1: fast $3+1$ orbits with $L(y) \cdot u(y) = 0$ have $\operatorname{Leb}_{18}^*(Y) = 0$ via Liouville's theorem and a sheared-Jacobi volume bound $O(T^{-1/3} (\ln T)^3) \to 0$.
  - Noted that for $N = 5$, `hexagon:2612.03496v1` uses a finite time horizon and does not directly cover arbitrary $D(t)/t \to \infty$, and a fifth particle can carry nonzero angular momentum along $\hat u$; both measure zero and meagreness remain open for $N \ge 5$, so the claim is `partial result`.

## 2026-12-23T21:59:43Z–22:26:45Z — Remaining prior-art checks, constant audit, and drafting
- Inspected all remaining LeftToSolve titles (`super-hyperbolic` 6, `non-collision` 10, `four-body` 6, `celestial` 2; `superhyperbolic` 0): all unrelated.
- Inspected arXiv abstracts for `2211.06768`, `2112.07450`, and `1704.01339`: all unrelated to meagreness or measure of superhyperbolic orbits.
- Re-verified exact theorem counters and arXiv metadata from the TeX sources and abstract pages: Knauf `arXiv:1811.08266v1` (Def. 1.1, Ex. 1.3, unnumbered Section 1 main Theorem, Def. 2.1, Thm. 2.6), Fleischer–Knauf `arXiv:1802.08564v1` (Def. 2.1, Ex. 2.2(1), Thm. 2.5), Huang–Xue `arXiv:2302.12410v1` (Sec. 1.3, paragraph before Conjecture 3).
- Tightened constants during line-by-line audit before writing `proof.md`:
  - Lemma 4.4: used $\rho_{\min} = \frac{9}{10} \rho_*$ and acceleration coefficient $2$ (instead of $\frac{1}{2} \rho_*$ and $4$) so $2 / (\rho_{\min} w_0^2) \le 1/200000 < 1/150000 = \varepsilon / 15$ for $\varepsilon = 10^{-4}$; tightened torque integral bound to $1/u$.
  - Lemma 4.6: bootstrapped $r_D(t) < \frac{1}{2} \rho(t)$ (strict at $t_0$) and recorded $|L_A^I(t)| + |L_B^I(t)| \le 2 Q / u$ on $[t_0, t_1]$.
  - Theorem 5.1 Subcase (b2): recorded exact inner-product bound $\frac{957}{1000}(a' + b') > \frac{95}{100}(a' + b') > \frac{4}{5} \tilde u_k$; Step 7 kept $u'$ in the denominator of $|e'(t_1) - e_k'| \le \frac{40(\mathfrak{L}+\Lambda_0)}{\nu \bar r u'}$ so $u'$ cancels in $|u_{k+1} - u'|$.
  - Proposition 6.1: explicitly included $|L_A^I(t)| \le m$ in $Y_{A, m}$ and verified $|R_4(m) - m \dot R_4(m)| \le m$ for large $m$ using $(\ln m)/m \to 0$.
- Wrote `verify.py`, `proof.md`, `README.md`, and `issue_draft.md`. First run of `verify.py` stalled in SymPy `cancel` on the summed six-pair Euler identity and was cancelled; refactored that check to verify each of the six pair terms $V_{ij}$ individually (valid by linearity).

## 2026-12-23T22:26:45Z–22:32:54Z — Optimization, clean-directory verification, and final collision re-check
- Replaced `sp.cancel(sp.expand(expr))` in `verify.py`'s `require_zero` with numerator expansion via `sp.fraction(sp.together(expr))` (with `cancel`/`simplify` fallback), and expressed the 4-body cluster decompositions via exact $4 \times 4$ bilinear-form projection matrices $G_C = P_C^T \operatorname{diag}(m_C) P_C$ alongside direct 3D barycenter and center-of-mass-shift checks (avoiding degree-6 denominator expansion in `L . R` that exceeded the 30 s timeout).
- Minor editorial polish in `proof.md`: clarified the Section 1 overview inequality ($|L(z) \cdot \hat u| \le \frac{1}{2}|L(y) \cdot \hat u|$), clarified the $N = 5$ example in Remark 7.1, defined $r_{ab} := |q_a - q_b|$ in Lemma 2.1(6) and $Z_w$ in Section 7, made the Subcase (b2) lower bounds on $(v_{C_2} - v_{C_1}) \cdot \hat \xi$ and $(v_{C_3} - v_{C_1}) \cdot e_k$ explicit, trimmed the Section 4.3 heading, and labeled the four encounter properties in Theorem 5.1 Step 6 as `(E1)`–`(E4)`.
- Live collision re-check (2026-12-23T22:27Z–22:28Z):
  - Physics Commons accepted-contributions feed (`https://openrsi.foundation/openrsi-physics/data/commons_contributions.json`): HTTP 200, `Last-Modified: Wed, 23 Dec 2026 21:46:56 GMT`, `ETag: "6b2c4150-dfdf11"`, `Content-Length: 14671633` (updated from 14,508,122 bytes). Downloaded and checked: 3,283 solutions; 0 matches for `\bPC-0*10252\b`, `super-?hyperbolic`, `1811.08266`, `2302.12410`, `2202.08534`, `2609.00876`, or `non-?collision singularit`.
  - Read-only `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search '"PC-10252" OR "PC-010252"' --limit 20`: 0 matches.
- Clean-directory verification replays of `verify.py` (copied alone into a fresh directory, single-threaded, Python 3.13.18, SymPy 1.14.0, 2026-12-23T22:31:44Z–22:32:54Z):
  - `python3 -W error -I -B verify.py`: exit 0 (12 s), empty stderr.
  - `python3 -W error -I -B -O verify.py`: exit 0 (22 s), empty stderr.
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`: exit 0 (16 s), empty stderr.
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`: exit 0 (20 s), empty stderr.
  - All four outputs were byte-identical (SHA-256 `82cc6b72994c076d73513f3a6c12f57994d7c2e0c05f7494f602fbb8719c2022`), saved to `check_output.txt`: `ALL CHECKS PASSED: 865 exact checks (0 rejected)`.
