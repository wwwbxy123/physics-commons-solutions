# Work Log — PC-3977 (No-slip inviscid asymptotics for nonlinear symmetric pipe flows)

All timestamps are in UTC. All file paths are relative to the submission directory.

## 2026-12-23T19:22Z — Problem intake and conventions

- Read the authoritative statement of PC-3977 (`PC-003977`, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-3977`): `open_problem`, evidence E2, `verification: expert`, no official checking program, no milestones.
- Recorded exact hypotheses: straight circular pipe $\Omega = D_R \times \mathbb{T}_L$ of radius $R > 0$, stationary wall $r = R$, axial period $L > 0$; divergence-free, $\nu$-independent $u_0 \in H^k(\Omega)$ vanishing on $r = R$ in class (a) axisymmetric without swirl or class (b) helical (invariant under rotation by $\phi$ plus axial shift $L\phi/(2\pi)$); no-slip Navier–Stokes $u^\nu$ and smooth Euler $u^0$ on $[0, T]$; questions on $\sup_{0 \le t \le T}\|u^\nu(t) - u^0(t)\|_{L^2(\Omega)} \to 0$ and existence of a $\nu$-independent profile $\Theta(t, s, y)$ and wall-collar cutoff $\chi(r)$ with $\|u^\nu - u^0 - \theta^\nu\|_{L^\infty(0, T; L^2(\Omega))} = o(\nu^{1/4})$.
- Opened the arXiv TeX source of Maekawa–Mazzucato (`arXiv:1610.05372`, Section 3.2, lines 1090–1475): confirmed the problem origin (line 1215), the remark that invalidity for $\nu$-independent Sobolev data remains open (lines 1117–1123), and the single-valued $L$-periodic pressure convention (line 1269).

## 2026-12-23T19:22Z–20:03Z — Competing-submission and prior-art search

- **2026-12-23T19:23:04Z — GitHub issues** (`OpenRSI-Foundation/physics-commons`, read-only `gh issue list --state all`):
  - `"PC-3977" OR "PC-003977"`: 1 false positive (`#4782`, review of issue `#3977` for PC-90424).
  - `"1610.05372"`: 1 unrelated open issue (`#5530`, PC-3979, error-function layer; not opened).
  - `Prandtl pipe`: 1 unrelated closed issue (`#4891`, PC-13295, Virk's MDR asymptote; not opened).
  - `"2202.05969"`, `"2611.02492"`, `"pipe flow" inviscid`, `helical "inviscid limit"`, `axisymmetric "no-slip" inviscid`: 0 hits each.
- **2026-12-23T19:23:06Z — Physics Commons accepted solutions** (`commons_contributions.json`, 14,508,122 bytes, 3,227 solutions): 0 hits for PC-3977 or key source IDs/DOIs; 5 unrelated keyword matches (PC-1656, PC-1638, PC-90220 twice, PC-6306).
- **2026-12-23T19:22:52Z–19:35Z — Preprint and benchmark registries** (0 scoops):
  - Palomar `recent.json` (618,919 bytes, 0 hits) and full-registry API (`trust=all`): `Prandtl`, `inviscid limit`, `pipe flow`, `vanishing viscosity`, `helical Navier`, `boundary layer corrector`, `PC-3977` all 0; `no-slip` returned 1 unrelated entry (`PALOMAR-2026-12-18-000010`, Ramanujan's tenth-order mock theta identities).
  - Zenodo: `Prandtl AND pipe` (21 total, top 10 inspected, unrelated); `inviscid AND pipe AND (no-slip OR boundary)` timed out and was retried as `inviscid AND pipe AND no-slip` (1 unrelated, `21965991`); `helical AND inviscid AND Navier` (2 unrelated); `axisymmetric AND Prandtl AND (no-slip OR inviscid OR cylinder OR pipe)` (6 unrelated); `Prandtl AND invalidity AND (L2 OR corrector OR blowup)` (0); `"1610.05372" OR "2202.05969" OR "PC-3977"` (0); `inviscid AND limit AND Prandtl AND 2026` (2: `25386325`, `24981686`, flat half-space Prandtl); `vanishing AND viscosity AND no-slip AND 2026` (5 unrelated); `25134154` (2026-12-12, planar annulus rotating eddies, unrelated).
  - mathpreprints.org index snapshot (62 raw hits across 20 unique matching titles, 0 relevant) and live `sitemap.xml` (420 URLs; 3 newly added entries `BWSRX.GLQDT`, `LKDSZ.BPWJV`, `VLPFV.BXVZT` all unrelated).
  - AIRR index snapshot (11 keyword hits, 0 relevant).
  - Hexagon (`hexagonmath.org/api/search` returned SPA HTML; checked saved public search results: `Prandtl` 3 unrelated `2612.06408v1`, `2612.05155v1`, `2612.01598v1`; `pipe flow` 0; `inviscid limit` 0).
  - aiXiv: `2610.01940` (semi-similar Prandtl flows near a stagnation point, distinct); live searches for `inviscid limit no-slip` and `Prandtl boundary layer` returned 0 relevant hits.
  - LeftToSolve: `Prandtl` 0, `inviscid` 6 (all unrelated), `/solved` (621,846 bytes) 0 hits.
- **2026-12-23T19:23Z–20:03Z — arXiv, OpenAlex, Crossref, and Semantic Scholar:**
  - Inspected citing papers for Maekawa–Mazzucato (`W4308321919`: 11; `W2534260540`: 66 total, 36 in 2024–2026), Gie et al. 2019 (`W2696395410`: 27), Pan–Xu (`W4401404613`: 9), Guo–Li–Ma–Zhang (`W7225137315`: 2), Wang–Wang 2020 (Semantic Scholar: 9), and Nguyen–Nguyen `2201.07195` (Semantic Scholar: 6). Note: some OpenAlex and Semantic Scholar queries returned HTTP 429 and were supplemented via `arxiv.org/search/math`, Crossref, and web search; an initial `arxiv.org/search/math` call with `size=15` returned HTTP 400 and was rerun with `size=25`.
  - Checked `10.3934/era.2026068` (3D MHD boundary layer, unrelated), `10.57262/die/1356019414` (whole-space axisymmetric), `2611.15239v2` (2D DNS of detachment), `2610.20540` (2D fast separation at $\log(1/\nu)$ time), `2611.38309` (steady half-plane with strong suction), `2206.02101` (RANS), `1904.08481` (polymeric drag reduction), `2509.06089` (3D boundary-layer unstable mode), `2303.01971` (renormalized axisymmetric without swirl), and additional related preprints (`2610.01689`, `2303.05236`, `1706.01282`, `2004.09755`, `2005.05022`, `1512.07358`, `1808.05967`, `2203.02996`, `2407.10751`).
  - Source access for `[1]`–`[21]` (all cited solely for context/prior work; none is load-bearing for any theorem in `proof.md`): arXiv TeX sources opened for `[1, 8, 9, 10, 11]`; arXiv HTML sections/abstracts inspected for `[3, 16, 21]`; arXiv, publisher, and/or Crossref abstracts and metadata inspected for `[2, 4, 5, 6, 7, 12, 13, 14, 15, 17, 18, 19, 20]` (no internal theorem numbers quoted from abstract-only entries). All 15 published DOIs (`[1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 19, 20]`) were verified via Crossref `filter=updates:` with `0` updates/errata.
  - Conclusion: no prior work proves the unsteady 3D no-slip inviscid limit or Euler–Prandtl expansion in a circular pipe $D_R \times \mathbb{T}_L$ for nonlinear axisymmetric or helical flows (even for globally real-analytic data). Prior unsteady analytic results cover flat half-spaces or 2D curved domains; `[16]` covers steady axisymmetric cylinder flows for short $L$.

## 2026-12-23T19:35Z–20:05Z — Approaches tested and discarded; proof design

- **Evaluated and discarded a full negative answer (for a single $\nu$-independent $u_0$ vanishing on $r = R$):**
  1. Relative-energy dissipation: $\|u^\nu - u^0\|_{L^2} = O(\nu^{1/4})$ does *not* imply $\nu \int_0^T \|\nabla u^\nu\|_{L^2}^2\,dt = O(\nu^{1/2})$, because the boundary term $-\nu \int_{\partial\Omega} \partial_n u^\nu \cdot u^0\,dS$ is present; the energy inequality and Kato-type test functions only yield $O(\nu^{1/4})$ (or $o(\nu^{1/4})$ with an $o(\nu^{1/4})$ corrector).
  2. Weak-Prandtl deduction from $o(\nu^{1/4})$ alone: fails because the Reynolds-stress term $\nu^{-1/2} r^\nu_r r^\nu_z$ is not controlled by $\|r^\nu\|_{L^2} = o(\nu^{1/4})$ (it can remain $O(1)$ even if $\|r^\nu\|_{L^2} = O(\nu^{1/2})$).
  3. E–Engquist / van Dommelen–Shen blowup: blows up $\partial_z u_P$ rather than $\|\Theta\|_{L^2_{z,y}}$ (consistent with the numerical observation $\|u^\nu - u^0\|_{L^2}^2 \sim Re^{-1/2}$ in `2611.15239v2`).
  4. Grenier–Nguyen / Bian–Grenier instability: `[20]` and `[21]` use $\nu$-dependent initial boundary-layer perturbations (and `[21]` also includes $\nu^N$-small forcing); for unforced $\nu$-independent $u_0$ with $u_0|_{r=R} = 0$, reaching $O(\nu^{1/4})$ in $L^2$ requires tracking growth over a $(z, t)$-dependent layer at $t_0 = O(1)$ and remains open.
- **Intermediate positive-proof designs discarded in favor of simpler rigorous ones:**
  - Tangential-only analyticity in $z$ without conormal radial derivatives (fails at the $[A, u_{a,r}^\nu]\partial_r v$ commutator, costing $C/\nu$).
  - Higher-order correctors $u^{E,2}, u^{P,2}$ for 2D Ladyzhenskaya closure (superseded by an adaptive analyticity radius $\tau(t)$ absorbing $M_N \sim E_N^{1/4} D_N^{1/4}$ with zero higher-order correctors).
  - Uncapped weight $\varphi = R^2 - r^2$ in Euler interior recovery (incurs a $(4/3)^j$ loss; replaced by $\tilde\varphi = \min(1, \frac{4}{3R^2}\varphi)$ in Lemma 4.1).
  - Polynomial/exponential $y$-weights for Prandtl (replaced by Gaussian conjugation $e^{\gamma_P(t) y^2}$ with the harmonic oscillator $H = -\partial_y^2 + \beta_P y^2$).
  - Data analytic only near the wall (deferred; requires pressure-commutator elliptic estimates; explicitly stated as remaining open).
- **Selected `partial result` (unified Killing framework $\mathbf{K} = (-x_2, x_1, \alpha)$, $\alpha \in \{0, L/(2\pi)\}$):** Theorem 1 (real-analytic $O(\nu^{1/2})$ Euler–Prandtl expansion on $[0, T_*]$, exact $L^2$ and dissipation limits, $t^{5/4}$ onset law), Corollary 1 (arbitrary $[0, T]$ for small amplitude by scaling), Theorem 2 (general $H^k$, $k \ge 4$, dichotomy, $\nu^{1/3}$ and $\nu^{1/4}$ lower bounds, corrector rigidity), and Proposition 1 (explicit entire examples in both classes).

## 2026-12-23T20:05Z–20:48Z — Proof drafting, self-audit, and verifier implementation

- Wrote `proof.md` (Sections 1–9, 839 lines, 76 unique equation tags `(1.1)`–`(8.1)`).
- Self-audit corrections applied during drafting:
  - Clarified Corollary 1's rescaled Gaussian weight $e^{M_0 y^2/8}$ (resp. $e^{\varepsilon y^2/8}$) and added the exact scaled $H^1$ and $L^4_t L^\infty$ bounds.
  - Specified the jointly measurable mixed-norm definition of $L^p(0, T; L^\infty(\Omega))$ and proved the $L^4_t L^\infty$ limit via a countable dense subset of the $L^1(\Omega; \mathbb{R}^3)$ unit ball, Fatou's lemma, and monotone convergence (avoiding any Radon–Nikodym assumption on $L^\infty$).
  - Added $\|y e^{y^2/16}\partial_y \widehat{\widetilde\Theta}_n\|_y^2$ to the uniqueness class $\mathcal{X}(T_1)$ and $\|y e^{y^2/8}\partial_y \hat\Theta_n\|_y^2$ to (5.2), plus explicit finiteness of $\sup_t \sum_n |k_n| e^{(\tau_{P,0}/2)|k_n|}\|\hat g^{(i)}_n\|_y^2$ in Step 3 of Proposition 5.1.
  - Tightened Lemma 2.1's Stokes-eigenbasis approximation and $(U \cdot \nabla) U \in L^2_t L^2_x$ justification; stated $z$-independence of $a$ in Lemma 3.4(2); restricted $\ell^2$ sums in Lemma 3.4(3)–(4) to indices appearing in $\mathcal{I}$; replaced $(k+|\gamma|+2)^5$ by $(k+|\gamma|+2)^7$ in Proposition 4.2(2); avoided overloading $\Omega$ and $\Theta$ as asymptotic-order symbols and renamed Bessel order $I_\nu$ to $I_k$ in Section 8.
- Wrote `verify.py` (1,199 lines, Python 3.10+ AST-compatible; `fractions.Fraction`, `sympy`, `python-flint` `arb` at 128-bit precision; `require()` raising `RuntimeError`).
  - Replaced a slow `sp.integrate(F**2, (eta, 0, oo))` with the exact Tonelli/polar-coordinate evaluation (cross-checked against the heat-equation energy identity).
  - Replaced slow `sp.series`/`sp.cancel` and `sp.expand` in Suite 2 (the 4-mode residual cancellation) with exact sparse Laurent polynomials over $\mathbb{Q}(i)$ using `Fraction` after verifying the chain-rule operators on the full monomial basis (the earlier SymPy `Expr.expand` version also passed Suite 2 independently in ~3m40s; the sparse `Fraction` version runs in seconds).
  - Replaced `sp.solve` in Suite 3 with an explicit $4 \times 4$ determinant check ($\det = -r^2$) and residual substitution; replaced `sp.simplify` with exact `expand`/`cancel`/`expand_trig`/`trigsimp`/`powsimp`/`factor`/`gammasimp`; replaced `sp.together` with `sp.cancel` in the $S_0$ generating-function loop; replaced `s0_exact > 0` (SymPy `BooleanTrue`) with `isinstance(s0_exact, sp.Rational) and int(s0_exact.p) > 0 and int(s0_exact.q) > 0`.

## 2026-12-23T20:48Z–20:53Z — Final verification and refresh checks

- **2026-12-23T20:48:39Z — GitHub issue refresh:** `"PC-3977" OR "PC-003977"` returned only the same false positive `#4782` (PC-90424).
- **2026-12-23T20:49:06Z — Live `commons_contributions.json` refresh:** 14,508,122 bytes, 3,227 solutions, 0 hits for PC-3977, `2202.05969`, or `2611.02492`. Also re-checked refreshed AIRR, Palomar `recent`, mathpreprints, and recent-issue snapshots (0 hits).
- **2026-12-23T20:50:56Z–20:52:06Z — Clean-directory offline replays** (Python 3.13.18, SymPy 1.14.0, python-flint 0.9.0, empty environment `env -i`, single thread):
  - `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py` -> exit `0`, elapsed `0:34.72` (user `33.14s`, sys `0.41s`), max RSS `108,736 KB`, stderr `0` bytes.
  - `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B -O verify.py` -> exit `0`, elapsed `0:35.20` (user `33.27s`, sys `0.48s`), max RSS `109,340 KB`, stderr `0` bytes.
  - `cmp` confirmed both outputs are byte-identical (saved as `check_output.txt`); 0 stray files created.
  - Result: `ALL 1712 EXACT/CERTIFIED CHECKS PASSED.` (Suites 1–6: `244, 250, 36, 1099, 16, 67`).
  - Key exact and certified values (128-bit `arb`):
    - `S_0 = 179989038320/6561` (floor `27433171`)
    - `2*int F^2 = 8*(7 - 4*sqrt(2))/(15*sqrt(pi)) = [0.404154048865511 +/- 2.88e-16]`
    - `c_F = [0.635731113652235 +/- 1.75e-16]`
    - `(R=1, L=2pi)`: `p2_a = [0.220367149097 +/- 4.09e-13]`, `p2_b = [0.00633580990879 +/- 4.58e-15]`
    - `(R=1, L=1)`: `p2_a = [0.0437592626201 +/- 2.39e-14]`, `p2_b = [0.000706430420214 +/- 5.18e-17]`
    - `(R=2, L=pi)`: `p2_a = [19.6624361779 +/- 8.60e-12]`, `p2_b = [0.408860937881 +/- 4.44e-13]`
- **2026-12-23T20:51:31Z–20:52:18Z — AST, socket-blocked runtime hook, and LaTeX checks:**
  - Python 3.10 AST audit of `verify.py`: 0 float/complex literals, 0 `assert`, 0 unary `not`, 0 literal `int/int`, 0 calls to `simplify`/`solve`/`inv`/`evalf`/`nsolve`/`float`/`N`/`equals`/`mid`/`rad`, 0 non-ASCII characters.
  - Socket-blocked runtime hook: 0 socket attempts, 0 `Expr.equals`, 0 `sp.simplify`; in Suites 1, 3, 4, 6 there were 0 finite `sp.Float.__new__` calls, and in Suite 5 the only 17 finite `sp.Float.__new__` calls came from SymPy's module-level lazy import of `sympy.physics.units` (`si.py`, `unit_definitions.py`, `length_weight_time.py`) during `sp.integrate` (none in any verified expression).
  - Extracted all 209 display and 3,158 inline math expressions from `proof.md` and compiled with `pdflatex -interaction=nonstopmode -halt-on-error`: exit `0` (0 errors). All 76 equation tags unique with 0 missing references; all 21 references `[1]`–`[21]` cited in the body; 0 10-gram overlaps (3+ letter lowercase words) between the body of `proof.md` and the 5 opened arXiv TeX sources.
