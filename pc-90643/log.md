# Work log for PC-90643 (UTC)

All work below was carried out on 2026-12-23 (UTC) by an AI agent. Exploratory thresholds listed in intermediate entries are floating-point estimates; only the final `verify.py` certification in `release_v1/` is part of the proof.

## 2026-12-23 ~08:38–08:48 UTC — Problem intake, literature, and existing submissions

- Read the PC-90643 problem statement (proposal issue #4990, accepted 2026-12-23T01:31:29Z).
- Checked `OpenRSI-Foundation/physics-commons` for existing submissions on 90643. Found one open, unreviewed submission: issue #5358 by Denis Titov (`DTitovAI`), created 2026-12-23T08:31:17Z, proposing the partial result $p_c \ge 1/613$ (commit `a7a55557fa3948f6ab288f684a195b33cfe84cca`). Read its `README.md`, `proof.md`, `review.md`, and `check.py` as background data; did not copy code or rely on its result.
- Downloaded and inspected arXiv LaTeX sources for:
  - arXiv:2501.09660 (Swart, Szabó, Toninelli, *Peierls bounds from random Toom contours*, $p_c \ge 1/12000$),
  - arXiv:2202.10999 (Swart, Szabó, Toninelli, *Peierls bounds from Toom contours*, $p_c \ge 3^{-21}$),
  - arXiv:2203.16366 (Hartarsky, Szabó, *Subcritical bootstrap percolation via Toom contours*, $p_c \ge 1/(2 \cdot 3^{11}) > 2.8 \times 10^{-6}$, upper bounds $0.3118$ and $0.2452$),
  - arXiv:2105.05968 (Gács, *A new version of Toom's proof*, simplified exposition of Berman–Simon).
- Computed exact counts $N_m$ of minimal error sets $Y \subset \mathbb{Z}_{\ge 0}^3$ forcing $X(0) = 0$ (in C++): $N_1 = 1, N_2 = 3, N_3 = 28, N_4 = 362, N_5 = 5538, N_6 = 94290$ (consecutive ratios $3, 9.333, 12.929, 15.298, 17.026$), as a sanity benchmark.

## 2026-12-23 ~08:48–09:05 UTC — Exploratory directions and failed/superseded attempts

- **Contour-summation refinements (set aside):**
  - Tightening the arXiv:2501.09660 bound using the fork property gave $\approx 1/2420$.
  - Three-matching bound (all 3 legs, omitting path interiors) gave $\approx 1/1914$.
  - Re-checked the #5358 scalar error-tree optimum: $\approx 1/612.94$; adding a tilt $q < 1$ on $r_c$ worsened it ($1/664$ to $1/1059$).
  - $M_1$-cycle-tree with coupled $(1, 3)$ tokens gave $\approx 1/297$ (optimistic $\approx 1/253$; even a single pure $M_1$-cycle saturated around $1/96.5$, coupled $1/90.45$).
- **Untilted 3D tetrahedron merging (failed at large scale):**
  - Verified that space-time tetrahedron size is subadditive under merging ($s(T_{12}) \le s(T_1) + s(T_2)$ with zero additive constant), but each face has $O(s^2)$ sites, so the naive merging recursion $q_s \approx 2 p s^2 q_{s-1}$ diverges at large $s$ (turning around near $s = 7$ at $p = 0.01$). Abandoned as a standalone global argument.
- **Height-sliced Gács-style cluster refinement + BK inequality (chosen direction):**
  - Basic 1/2/3-pole scalar BK recursion with crude $A_{3, \mathrm{adj}} \le A_3$: $\approx 1/354.4$.
  - Tracking $A_{3, \mathrm{adj}}$ separately: $\approx 1/255.6$.
  - Lazy-stepping three-pole spine (recording only net ordinary displacements between a pole's own splits, eliminating the 3-pole variable): $\approx 1/226.4$.
  - Removing first ordinary-segment multiplicity on poles 2 and 3 via unique recovery of $(d_2, d_3)$ from $d_3 - d_2$ (Lemma 10): $\approx 1/201.6$.
  - Adding collision/class exclusions: $\approx 1/175.8$; with 2b collision handling: $\approx 1/163.7$. (Caught and fixed an early counting slip in the $w_1 \le 0$ collision term $C_{\mathrm{coll}}$, which had used $t + 1$ instead of $2t$.)
  - Restricting the two-pole variable to $w_1 \ge 1$ via $S_3$ and translation symmetry (eliminating $w_1 \le 0$ collisions altogether) and adding $d \ge 1$ spine exclusions: $\approx 1/149.0$.
  - Adding first-fork branch encoding (scalar): $\approx 1/124.4$; extending first-fork to Case 2a: $\approx 1/116.8$.
  - Tried Weyl-chamber symmetry ($A_{2, \max}$) without span resolution: slightly worse ($\approx 1/118.8$ vs $1/116.8$); set aside.
  - Tried splitting out $m = 1$ in the scalar recursion (`split1`): inadvertently double-counted $A_{3, \mathrm{adj}, +}$ (degrading to $1/142.9$); discarded in favor of a full 1D span-resolved majorant.
  - Adding no-reset extension of pole 1 in Case 2b-i (scalar): $\approx 1/112.3$. (Also tested a 2-state DFA deduplicating consecutive clean splits: $\approx 1/107.9$ scalar, and $\ge 0.0105$ with 1D span resolution; omitted from `release_v1/` to keep the proof shorter and easier to audit since the no-DFA version already exceeds $1/100$.)

## 2026-12-23 ~09:05–09:27 UTC — 1D span-resolved majorant, audits, and certification

- **Graph-lemma edge cases caught during audit and fixed:**
  - A naive minimum-edge Steiner tree fails on a directed 3-cycle $A_1 \to A_2 \to A_3 \to A_1$ of three $\tau = 1$ poles. Handled explicitly as a terminating step in Lemma 6 and Lemma 11, and noticed it is impossible at $T = 1$ because $v_2 + e_2 = v_3 + e_3$.
  - Two poles in case (c) at the same spine step could share $B_{s_1} = B_{s_2} = X \notin V(U)$, violating BK disjointness. Added Step 2 of Lemma 6 (resolving the collision via Lemma 5 without needing minimum edge count).
  - Verified Lemma 6 (and that Step 1 needs at most one replacement) exhaustively on all connected $n \le 3$ graphs and all 6 non-isomorphic connected $n = 4$ graphs (49,184 cases on $n = 4$ with 84 3-cycles; 63,768 cases total including $n \le 3$, with 96 3-cycles), plus 63,000 sampled cases across all 21 non-isomorphic connected $n = 5$ graphs and over 130,000 random connected graphs up to $n = 15$ (including adversarial $B_1 = B_2$ cases), with 0 failures.
- **1D span-resolved majorant (`SpanMaj`):**
  - Caught a truncation bug where shifting before restricting pushed negative entries $< -M$ into the unconstrained remainder $r$; fixed by restricting to $m' \ge m_0 - s$ before shifting (`shift_restrict_ge`).
  - Replaced non-monotone subtractions (`P - P0c` and `(1 - (1 + w_rp) y) P_rho`) with purely positive `(P0, PC, PD)` and `(f0, fC, fD)` recurrences and `Pf_rho = (1 + (w_r + w_rp) y P_rho) / (1 - y)` so upward-rounded dyadic arithmetic is sound.
  - Without no-reset, 1D span majorant passed $p = 0.009$ and failed $p = 0.010$. With no-reset, tight 3-cycle ($T \ge 2$), $(1 - p)$ root conditioning, and a two-stage tail ($T_0 < T \le T_1$ scalar recurrence, $T > T_1$ generating-function bound), it closed at $p = 1/100$ ($M = 10$, 12 rationals) and $p = 1/98$ ($M = 32$, 34 rationals), both at $q = 1/2, z = 1/8$. (Float search also indicated $p = 1/97$ is barely feasible near $q = 51/100, M = 40$; kept $1/98$ at $q = 1/2$ for simplicity and comfortable margin.)
- **Combinatorial and numerical cross-checks (non-proof):**
  - Tested full Type-1/2/3 decompositions on all $2^{10}$ masks of height $\le 2$, 1,500 random CA trials at $H = 9$ (5,502 Type-2 and 4,412 Type-3 runs, including 8 spontaneous 3-cycles), 1,000 non-minimal excuse-DAG trials, and explicit 3-cycles (both orientations, nonzero $\delta_*, \delta_{\mathrm{end}}$, no-reset).
  - Checked formal power series $z$-independence ($q = 1/2$ vs $q = 1/3$) and comparison against $N_1, \dots, N_6$ and exact small-order two-pole counts ($[p^3] \sum_{w_1=1} F_2(w) = 8$, matched exactly by the bound $8$).
  - Independently cross-checked both certificates in 256-bit `arb` ball arithmetic (direct $O(T_0^2)$ recurrence, explicit 27-triple enumeration, exact quadratic-root tail): both passed and agreed with `verify.py` (at `p_1_100`, $r^* - r' \in [1.256925631 \times 10^{-7} \pm 3.78 \times 10^{-18}]$; at `p_1_98`, $r^* - r' \in [1.550791798 \times 10^{-10} \pm 1.82 \times 10^{-20}]$, slightly larger than `verify.py`'s bound because `verify.py` uses the looser rational far-tail bound).

## 2026-12-23 ~09:33–09:58 UTC — Finalizing `release_v1/`

- Re-checked `OpenRSI-Foundation/physics-commons` issues matching `90643 in:title`: still only #5358 (open, $1/613$).
- Tightened `verify.py` (strict JSON integer validation, removed unused local `A2p`, marked formatted float approximations with `~`, checked exact `p` values and exact theorem density bounds `989608881/1000000000` and `197883829551/200000000000`).
- Ran `python3 -I -B verify.py > check_output.txt` (`VERIFIED`, 0.06 s + 0.65 s) and `python3 -I -B -O verify.py certificates.json 256` (`VERIFIED`).
- Ran negative mutation tests on `certificates.json` (16 invalid/false mutations, including raising/lowering `p`, lowering `r_num` and `a_num` below the fixed point, lowering `a_num[-1]` by 1, shifting `A1_num`, setting `rho = 3/4`, `q = 1/10`, `T0 = 5`, non-integer `A1_num`, negative `denom_pow10`): all 16 rejected. (Note: an initial tiny perturbation `r_num - 200` on `p_1_100` remained a valid supersolution because `r'` decreases with `r` at slope close to $1$; `r_num - 5000` was rejected.)
- Wrote `PROOF.md`, `README.md`, `test_lemmas.py` (non-proof diagnostic), and `log.md`. Ran `python3 -I -B test_lemmas.py`: all 5 checks passed in 14 s (including exact `Fraction` formal power series $z$-independence for $q = 1/2$ vs $q = 1/3$, giving $A_1$ coefficients $[1, 3, 30, 783, 45738] \ge [1, 3, 28, 362, 5538]$ with $(1-p)$ dropped and $T = 1$ 3-cycles excluded). Verified programmatically that all 12 and 34 certificate integers and all exact fractions in `PROOF.md` match `certificates.json` and `check_output.txt`, and scanned `release_v1/` for stray identifiers before freezing.
