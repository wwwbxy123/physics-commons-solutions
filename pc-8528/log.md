# Work Log — PC-8528

All timestamps are UTC (2026-12-23). All paths are relative to the release directory (or its working parent).

## 2026-12-23T10:18Z — Problem intake and source retrieval
- Read the authoritative PC-8528 (`PC-008528`) statement and metadata (`research_frontier`, E3, `status: partially_resolved`, `verification: expert`, no automated checker).
- Downloaded and inspected primary sources:
  - `arXiv:1412.8326v3` (Duminil-Copin, Peled, Samotij, Spinka, 2016; `loop-o-n-model.tex`, Sections 1, 2, 3.1, 4).
  - `arXiv:1708.00058v3` (Peled, Spinka, 2019; `spin_and_loop_O_n__notes.tex`, loop $O(n)$ sections).
  - `arXiv:1810.11302v2` (Glazman, Manolescu, 2019; `Exponential_decal_v10_.tex`, Sections 1 and 4).
  - `arXiv:2508.20917v3` (Glazman, Harel, Zelesko, 2026; `planar_percolation_loop_o_n_v5_.tex`, `phase_diagram.pdf`, `biblicomplete.bib`).
  - `arXiv:2506.06103` abstract (Björnberg, Ryan, 2025; 1D quantum spin chains, unrelated).
- Noted the distinction between simple-cycle domains (PC-8528 and `arXiv:1810.11302v2`: edges on or inside a simple cycle of $\mathbb{H}$, with endpoints; may be non-induced or have disconnected complement in $\mathbb{H}$) and DCPSS domains (`arXiv:1412.8326v3`: non-empty finite connected induced subgraphs with connected complement in $\mathbb{H}$).

## 2026-12-23T10:25Z–10:50Z — Step 1: Testing a finite-$x$ domain-uniformity disproof (negative)
- Tested whether a frustrated or single-rim simple-cycle domain $D$ forces a macroscopic boundary-hugging loop around $u$ at fixed finite $x \gg n \gg 1$ as $R \to \infty$, using the $\pm 1$ spin representation on $\mathbb{T}$ ($\sigma = +1$ outside $F(D)$, six ordered ground states $(\mathsf{c}, s)$ with $s = -1$ giving odd winding).
- Single-rim $F_0 \cup N(F_0)$ domains: Euler counting gave $L(0, -) = |F_0| + 1$ while $L(1, +) + L(2, +) = 2|F_0| - 2$ (for a symmetric boundary, $L(1, +) = L(2, +) = |F_0| - 1$), only an $O(1)$ loop advantage rather than $\Omega(R)$. (Fixed an initial $\mathbb{T}^0$-basis typo in a scratch script that gave $33$ instead of $31$ faces for the $R = 1$ regular $\mathbb{T}^0$-hexagon; the regular hexagon has $|F_0| = 7, |F_{\mathrm{all}}| = 31$.)
- Armchair boundary: $(1, +)$ and $(2, +)$ beat $(0, -)$ at $v = 0$ at order $n^{-2}$ ($W = 6, J = 5$: $20$ vs $18$; $W = 9, J = 4$: $24$ vs $21$) and at $v = 2$ ($+2 n / x^2$ vs $8 n^{-1} / x^2$).
- Zigzag boundary: $(1, +) \to (2, +)$ had exponential zero-winding degeneracy ($W = 2, 3, 4$: $7, 18, 47$, Lucas numbers $L_{2W}$), beating $(0, -)$.
- Exhaustive C++ cylinder searches at $v = 0$ (scratch scripts `work/cyl_search.cpp`, `work/notch_search.cpp`, `work/w9_search.cpp`, `work/k2_check.cpp`, `work/k3_check.cpp`):
  - $W = 3, j_{\mathrm{full}} = 3$: $0$ strict wins for $s = -1$.
  - $W = 6, j_{\mathrm{full}} = 2, J = 4$: $2285$ checked, $0$ strict wins, $42$ ties ($6$ rotations of the $k = 2$ triangular notch `m0=60, m1=62`).
  - $W = 6, j_{\mathrm{full}} = 3, J = 5$: $15496$ canonical, $0$ strict wins.
  - $W = 9, j_{\mathrm{full}} = 1, J = 4$: $0$ strict wins; $W = 9, j_{\mathrm{full}} = 2, J = 5$: $4710$ balanced canonical, $0$ strict wins, $20$ ties.
  - The $k = 2$ notch was a finite-size artifact: at $W = 12$, $c_2$ tied ($28, 36, 44$ for $J = 5, 6, 7$) and at $J = 7$, $c_4$ favored $(0, +)$ ($954$ vs $937$ for $(2, -)$); on $W = 6$, $J = 7, 8, 9$ stabilized at $(c_4(2,-) - c_4(0,+)) - c_2(0,+) = -7$; at $v = 2$, $(0, +)$ got $n^3/x^2$ vs $5 n/x^2$ for $(2, -)$. For $k = 3$ ($W = 9$), $J = 8$ gave $548$ vs $499$, $J = 9$ dropped to $770$ vs $730$ ($J = 10$ run cancelled after 60 s).
- $W = 3$ LP over $45$ valid $j = 0, 1$ boundaries ($v \le 3$, $\log x / \log n \in [0.1, 100]$): maximum min-margin $\le 0$.
- Thurston height-function search for a forced odd-height wall (`work/thurston.cpp`, `work/up_search.cpp`): fixed an initial bipartite-balance bug (`nup != ndn` corrected to `ndn - nup != W / 3` for a flat half-cylinder cut; sanity checks $k = 1, 2$ gave $1$), then found $0$ blocking walls; also observed directly that no periodic zero-net-slope boundary can block the exterior with a forced odd wall (maximizing $y$ on the exterior's even-$h_{\max}$ component forces a strictly decreasing step $h - 2$, contradicting periodicity).
- Concluded that none of these boundary constructions yields a finite-$x$ counterexample, and pivoted to proving rigorous partial results.

## 2026-12-23T10:47Z–11:18Z — Prior-art and citation verification
- Ran 4 `arxiv.org/search` queries (sorted newest first through Dec 2026) and checked OpenAlex citing works:
  - `arXiv:1412.8326` / `10.1007/s00220-016-2815-4` (`W2265500455`): all $32$ citing works inspected; none lowers $n_0$ or removes the type-$\mathsf{c}$ restriction above $1/\sqrt{3} + \varepsilon(n)$.
  - `arXiv:1810.11302` / `10.1007/978-3-030-60754-8_21` (`W3141162719`): all $10$ citing works inspected; none improves $n_0$ or removes type-$\mathsf{c}$.
  - `arXiv:1806.09360v4` / `10.1214/18-ecp189` (`W2903942267`, Taggi 2018): downloaded source, checked Theorem 1 (uses Kesten's pattern theorem, not interior translation), and inspected all $15$ citing works.
- Downloaded `arXiv:1007.0575v2` (`SAW.tex`, Duminil-Copin and Smirnov) and verified Theorem 1 ($\mu = \sqrt{2+\sqrt{2}}$).
- Verified all 5 journal/book DOIs via Crossref (`10.1007/s00220-016-2815-4`, `10.1007/978-3-030-60754-8_21`, `10.1007/978-981-15-0294-1_10`, `10.4007/annals.2012.175.3.14`, `10.1214/18-ecp189`). Corrected the catalog's venue for `arXiv:1810.11302` (listed as *Commun. Math. Phys.* 381 (2021); Crossref records *In and Out of Equilibrium 3: Celebrating Vladas Sidoravicius*, *Progress in Probability*, pp. 455–470, 2021, online 2020).
- Audited all numbered theorem-like environments in `arXiv:1412.8326v3` (confirming no `\setcounter` or `\iffalse`): in particular Theorem 1.4, Lemma 1.10, Facts 2.1–2.2, Definitions 2.4 and 2.9, Lemmas 2.5–2.8, Proposition 2.11, Lemmas 2.12–2.13, Lemma 2.17, Lemma 2.19, Lemma 2.20, and Lemma 3.3.
- Checked `arXiv:1810.11302v2` Section 4, Lemmas 4.1–4.2: requires $x < 1$, and its effective weight $\tilde{x}$ gives $\varepsilon(n) \le 4.4 \times 10^{-5}$ for all $n > 1$ (at $n = 2$, $\approx 4.393 \times 10^{-5}$) and $\varepsilon(n) \le 2 \times 10^{-7}$ for all $n \ge 16$.
- Checked Physics Commons catalog/issue snapshots and AIRR index (as of 2026-12-23T10:49Z–11:18Z): $0$ submissions for PC-8528, $0$ AIRR hits for `loop O(n)`. Sibling accepted issue `#1923` on PC-2954 (2026-12-17) gives a linear-in-$(n-1)$ strip for $1 < n \le 2$ via face blocking (no overlap). Web search on `clopen.solutions` returned $0$ hits.

## 2026-12-23T10:50Z–11:33Z — Step 2: Derivation of Theorems 1–2, Corollary 3, and Proposition 4
- **Rejected intermediate ideas:**
  - Single-color repair map on $D_C$ to reach $x \le c n^{1/2}$: blocked by a three-lobed domain combining the three sublattices ($\Delta L = +2R, \Delta o = -12R$, still giving exponent $1/6$).
  - DFS back-edge $\beta^{-1/2}$ reweighting for isolated vertices: each non-tree edge is seen twice, so it only rescales $G$ and keeps $(1+t)^2/t \ge 4$.
  - 4-state flower-aware DFS for Theorem 2: lowered $x = 1/\sqrt{3}$ from $\approx 2.07 \times 10^5$ to $\approx 1.57 \times 10^5$ but barely changed $x = 2.0$ ($6005$ vs $6018$); dropped in favor of splicing with Theorem 1.
  - Hypothesis that FP-locally valid loops satisfy $\ell \equiv 2 \pmod 4$: refuted at $\ell = 24$ ($8$ loops found).
  - Hypothesis that the four $10$-gons satisfy $\mathrm{forced}(L_0) \cap \mathrm{free}(L_3) \neq \emptyset$ (to get $2(1+G)^3$): checked in Python and found empty; kept the true bound $2(1+G)^4$.
  - Transfer-matrix `no-LLLLL` refinement of Theorem 1: gave only a small gain ($2758.7$ vs $2913.2$ at $x = 1.70$); omitted to keep Theorem 1's $F_1$ criterion one line and transparent.
  - Caught an IEEE-754 float overflow of unscaled $Z_{100}$ at $x = 10$ in an exploratory script (gave $4354574$ instead of $4370154.33$); fixed by scaling $r_m = Z_m / \lambda^m$ and replaced all proof-critical arithmetic with exact `int`/`Fraction`.
- **Theorem 1 (single-shift interior translation):**
  - Proved $Z_{D_C} \ge Z_{H_{\mathrm{in}}} Z_{G(S_e(C))}$ for all $e \in E_6$ (valid even for non-induced $D_C$), the induced-path structure of $\mathbb{T}[S_e(C)]$, the exact $Z_m$ recurrence and $\lambda_+$ bounds, and the exact cyclic-run identity $\mathcal{M}(C) = \mathcal{R}(b_{\mathrm{even}}) \uplus \mathcal{R}(b_{\mathrm{odd}})$.
  - Derived the closed form $n > (x + x^{1/3} + 1)^6$ from $Z_{2j-1} \ge n^j x^{6j}$ and $Z_{2j} \ge n^j x^{6j+4}$ (hence $0 < x \le n^{1/6} - n^{1/18} - 1$ for all $n \ge 158$), plus the Hölder criterion $F_\theta(n, x) < 1$ using $\mu = \sqrt{2+\sqrt{2}}$.
  - Derived Proposition 4 from the exact formula $\mathbb{P}_{D_m, n, x}(C_m) = n x^{4m+2} / Z_m(n, x)$ on the linear strip $Q_m$.
- **Theorem 2 and Corollary 3 (explicit thresholds on DCPSS type-$\mathsf{c}$ domains):**
  - Proved the excluded-hexagon rule, conflict rule, and $\mathbb{H}_{\mathrm{jump}}(V)$ connectivity (Lemma 3.2), plus the explicit double-clustered-hexagon check for injectivity of $\mathsf{R}_\sigma$ given $(V, \eta)$ (Lemma 3.1).
  - Progression of exploratory thresholds (all later superseded by exact `Fraction` certificates):
    - Plain 1-type atom-BFS ($\ell_{\max} = 26$, `work/sap26.cpp`): $x = \infty$: $808.79$; $x = 2.0$: $4944.92$ (crossover with $F_1$ near $5091$).
    - Adding excluded-hexagon forced vertices and symmetric conflict pairs (`work/sap_conflict.cpp`, $\ell_{\max} = 28$): 1-type $x = 1.85$: $3692.5$ ($\ell_{\max} = 26$); 2-type $x = 1.80$: $3602.7$; $x = \infty$ with $\{1,2,4\}$ turn-run tail: $394.83$ (plain), $309.99$ (run-weighted).
    - Adding same-hexagon `HexGroup`s, exact run-weighted tails (Lemma 3.3), pure-Python meet-in-the-middle enumeration ($\ell_{\max} = 28$ for all SAPs, $\ell_{\max} = 38$ for FP SAPs; FP-pruned matched unpruned on $\ell = 10..28$ and matched with/without turn-pruning at $\ell = 38$: $57775$), and ten-gon mutual exclusion (Lemma 3.4): $x = \infty$ dropped to $159.57$ (certified $n \ge 160$), and crossover with $F_1$ at $x_0 = 5/3$ dropped to $n \ge 2724$ (both $F_1(2724, 5/3) < 1$ and Theorem 2(a) at $(5/3, 2724)$ hold, with no dependence on Duminil-Copin–Smirnov).

## 2026-12-23T11:38Z–11:49Z — Exact verification and clean-directory replay
- Wrote `verify.py` using only the Python 3.10+ standard library (`__future__`, `collections`, `fractions`), 80-bit directed-rounding rational roots with explicit exact power-inequality checks, `require()` raising `RuntimeError`, and a deterministic 64-bit integer LCG for Section 6 consistency checks.
- Fixed two minor initial test-constant slips during development: lowered the crossover $\rho_1$ at $(2724, 5/3)$ from $100001/100000$ to $200001/200000$ (giving $g(\rho_1) \le 0.9999883593 < 1$), and corrected the bracket for $(2 + 2^{1/3} + 1)^6$ from $(5976, 5977)$ to $(5975, 5976)$.
- Copied `verify.py` to a fresh empty directory and ran (2026-12-23T11:48:39Z–11:49:07Z, Python 3.13.18, single-threaded):
  - `python3 -W error -I -B verify.py` (venv): exit 0, 10.13 s, 0 B stderr.
  - `python3 -I -B -O verify.py` (venv): exit 0, 9.69 s, 0 B stderr, byte-identical.
  - `python3 -I -B -O verify.py` (system Python 3.13.18): exit 0, 7.76 s, 0 B stderr, byte-identical.
- Saved stdout as `check_output.txt` (76 lines, 6733 bytes). Summary of verified results:
  - Section 1: $n \ge 158$ witness $s = 16559/12500$; DCPSS $(10\sqrt{2}e)^{15} \in (5.91 \times 10^{23}, 5.92 \times 10^{23})$ and $27(10\sqrt{2}e)^{15} \in (1.59 \times 10^{25}, 1.60 \times 10^{25})$; GM Lemmas 4.1–4.2 bounds; all 14 rows of Table 1; crossover $g(200001/200000) \le 0.9999883593 < 1$; negative controls at $(480, 1)$ and $(2723, 5/3)$ rejected ($> 1$).
  - Section 2: lattice coordinates/orientation/ray steps, Lemma 2.3 local cases, Lemma 3.3 3-turn gap over all 512 tuples (314 valid all, 142 valid FP), Lemma 3.4 (4 ten-gons, 6 conflict pairs, 10 FP overlap witnesses).
  - Section 3: short cycles $\ell = 4, 6, 8$ ($0, 1, 0$); exact SAP histograms $\ell = 10..28$ (`ac`, `lc`) and FP $\ell = 10..38$ (`fc`); FP-pruned vs unpruned identical on $\ell = 10..28$.
  - Section 4: all 6 rows of Table 2a ($x_0 = 5/3, 2, 3, 5, 10, 100$: $n_0 = 2724, 1814, 1022, 705, 548, 445$) and Table 2b ($x = \infty$, $n_0 = 160$, $G = 9/40$, $r_* = 3757/2000$, $\rho = 5001/5000$, $\mathrm{RHS} \le 0.22477456 < 0.225$); negative control $n = 159$ gives $\mathrm{RHS}_{\mathrm{ub}} = 0.22686481 > 9/40$.
  - Section 5 (consistency check): 280 cycles of length $10..18$ (46 containing $u_0$; $280 - 46 = 234$ matching MITM), injectivity of $W(L)$, run-cover preconditions, and tail bounds.
  - Section 6 (consistency checks): exact $Z_m$ on straight and bent induced paths ($m = 1..7$, 3 parameter pairs; all $2^{|E|}$ edge subsets for $m = 1, 2$); exact $Z_{D_C} \ge Z_{H_{\mathrm{in}}} Z_{G(S_e)}$ on non-induced C-shape, coronene, and ovalene; Lemmas 1.1 and 2.1–2.3 on 500 polyhexes (205 non-induced); Lemmas 3.1–3.2 (including $\operatorname{Ext}^V\gamma$ recovery, conflict rule, $\mathbb{H}_{\mathrm{jump}}(V)$ connectivity, and exact $\mathsf{R}_\sigma$ reconstruction) on 200 type-0 configurations (1450 forced jumps, 125 double-clustered hexagons).
- AST check (`feature_version=(3, 10)`): 3 stdlib imports, 0 `assert`, 0 float/complex literals or calls, 0 `__debug__`, 154 `require()` calls, 31 `/` (all `Fraction`), 0 `/=` or `**=`, 104 `**` (0 negative-exponent literals).
