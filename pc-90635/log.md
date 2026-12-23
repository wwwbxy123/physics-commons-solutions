# Work Log — PC-90635

All timestamps are UTC. Paths are relative to the project working directory.

## 2026-12-23T06:31Z — Setup, source retrieval, and prior-art search
- Read `problem.md` and checked `https://arxiv.org/abs/2602.20238`: latest version is `2602.20238v2` (submitted 2026-02-23, last revised 2026-05-06).
- Downloaded and extracted `https://arxiv.org/e-print/2602.20238v2` (`main.tex`, 1162 lines, plus figures in `fig/`).
- Ran web searches for:
  - `"2602.20238" OR "Proof of a finite threshold for the union-find decoder"`
  - `"union-find decoder" "threshold" proof "local stochastic" OR "rigorous" 2025 2026`
  - `"union-find decoder" threshold` restricted to `zenodo.org`, `lefttosolve.com`, `hexagonmath.org`, `aixiv.online`, `airr.science`
  - `"union-find" "Goemans-Williamson" OR "primal-dual" "threshold" "surface code"`
  - `"Yoshida" "Lake" "Yamasaki" "union-find"`
  - `"PC-90635" OR "usable threshold for the union-find decoder" OR "10^{-26}" "union-find"`
  - `"union-find decoder" "exponential suppression" OR "improved threshold" OR "threshold theorem" 2026`
  - `"2602.20238" "threshold" -"Satoshi Yoshida"`
  - `"union-find" "threshold" "T-join" OR "2-approximation" OR "Peierls" "surface code"`
- No later rigorous threshold improvement over Yoshida, Lake, and Yamasaki (arXiv:2602.20238v2, `p_th > 6.6e-26`) was found.

## 2026-12-23T06:35Z — Reading arXiv:2602.20238v2 and inspecting SI S1 circuit
- Read `main.tex` in full and inspected `fig/surface_code_stabilizer.pdf` and `fig/syndrome_extraction_circuit.pdf`.
- Noted minor typos in SI S1 of arXiv:2602.20238v2:
  - Eqs. (S6)–(S9) write `\vec{r}_{f_X}` instead of `\vec{r}_{f_Z}` for the target of the Z-stabilizer CNOTs, and use 0-indexed coordinates `{0, ..., d-1}` in Eq. (S2) (matching Fig. 1 and the boundary digons).
  - The text claims edge Euclidean length at most `sqrt(3)`, whereas the X-ancilla hook edge `(0, 2, -1)` has Euclidean length `sqrt(5)`.
  - Remark 10 states `xi <= 10`, whereas when including all data-qubit idle steps (`idle0`, `idle5`, `idleD`) and merging boundary-incident single-detector faults into a single boundary edge per boundary detector, boundary edges reach `xi = 15` (bulk edges have `xi` in `{2, 2, 4, 4, 6, 8}`, summing to 26 per bulk Z-detector, from only 14 distinct circuit locations per bulk Z-detector per round).
  - Fig. S1's drawn Z-CNOT ordering does not match Eqs. (S6)–(S9) (and fails commutation); Eqs. (S6)–(S9) commute cleanly and yield the standard distance-`d` rotated surface code circuit.
- Ran `python work/check_circuit.py` for `d=5, rounds=5`:
  - `bad_weight = 0` (every 1-qubit and 2-qubit Pauli fault's X-part flips 0, 1, or 2 Z-detectors).
  - `ambiguous logical flip edges = 0`; no interior edge flips `Z_L` (supported on `x=0`).
  - Max degree 12; the 6 bulk offsets `(0,0,1), (0,2,-1), (1,-1,0), (1,-1,1), (1,1,-1), (1,1,0)` are isomorphic to the `A_3` (FCC) root lattice.
  - Graph distance `B_L` to `B_R` is `5 = d`.

## 2026-12-23T06:38Z — Primal-dual (Goemans-Williamson) connected witness idea and first estimates
- Formulated a parity invariant for simultaneous half-edge UF on the subdivided graph `V U E`: every active cluster after `t` steps has frontier parity `t mod 2`, so each edge has at most 2 active-cut crossings (exact equality 2 for every edge of the growth forest `F`).
- Formulated a closure algorithm producing a connected witness `W = W_F U W_E` joining `B_L` to `B_R` with `W_F subset F'`, `W_E subset E*`, and `|W_F| <= 2 |W_E|` (giving exponential suppression in `d` and avoiding multiscale clustering entirely).
- Ran `python work/estimate_pth.py` (verified FCC coordination sequence `S(r) = 10 r^2 + 2` for `r = 1..9`):
  - For `alpha = 2.0, rho = 14`: naive tree `3.817e-7`, suppressed-Steiner generating function `8.545e-6` (`z=0.18`), random-shift skewed cube `6.942e-6` (`M=9`).
  - For `alpha = 1.0, rho = 14`: suppressed-Steiner GF `6.448e-5` (`z=0.09`).

## 2026-12-23T06:42Z — Simulator test of Connected Witness Lemma and sharper counting estimates
- Ran `python work/test_witness.py`: 1,440 trials (952 failures) across `surf d=3` (400), `surf d=5` (200), `surf d=7` (40), `rand n=20` (500), `rand n=40` (300). All passed parity invariant, 0/1/2-counter equivalence, dual feasibility (`cross <= 2`), tightness (`cross == 2` on `F`), closure invariant, connectivity, and `|W_F| <= 2|W_E|` (max observed ratio `2.000`).
- Ran `python work/estimate_pth2.py`, `python work/estimate_pth3.py`, and `python work/estimate_noleaf.py` (exploratory floating-point estimates):
  - Random-shift `Z^3` cube of even side `M` (6-connected via subdividing each FCC edge into two unit steps, `cross = 2/M`, `V = M^3/2`, `mu = 5^5/4^4 = 3125/256`): at `alpha = 2, rho = 14`, `p ~ 2.095e-5` (`M=8`).
  - Refined `|W_F \ W_E| <= k_1 + 2 k_2` (isolated interior edges in `F_1`): `Z^3`-cube `~3.86e-5`, `BCC-TO` `~3.86e-5`, edge-anchored Steiner GF `~3.15e-5`, no-leaf edge-anchored Steiner GF `~4.05e-5` (and `~1.71e-4` if `alpha = 1` uniformly; `~3.17e-4` with `14/26` location scaling).

## 2026-12-23T06:50Z — Exact FCC embedding, infinite-circuit injection, and initial proof package
- Ran `python work/check_circuit_details.py` and `python work/check_inf_injection.py`:
  - Found the exact FCC bijection `phi_inf(x, y, r) = (y + r, x, r)` mapping all 6 unsigned bulk offsets to the 6 unsigned FCC steps of `l_1`-norm 2 and `l_inf`-norm 1.
  - Verified the exact 1-to-1 injection of all finite-circuit locations (including noisy `init`, all idles, and noisy `finalMZ`) into the 14 infinite-circuit location types per unit cell (8 single-edge, 6 triangle) and `e_fin == e_inf cap D` plus the telescoping logical-`Z` parity identity for `d = 3, 5, 7, 9, 11` (228, 1000, 2660, 5544, 9988 locations).
  - Derived the exact cube location count `L_M = 7 M^3 + 6 M^2 - 3 M` for all even `M >= 2` (at `M = 8`, `L_8 = 3944`, `p_0 = 1.904685e-5`; single-qubit-wire convention `L_8 = 5376`, `p_0_wire = 1.397273e-5`).
- Checked `https://arxiv.org/abs/1709.06218` (Delfosse and Nickerson, Quantum 5, 595, 2021).
- Wrote the initial proof package proving `p_th >= p_0 > 1.904e-5` (Milestones 1 and 2) with `p_L(d, p) = O(d^3) (p/p_0)^(ceil(d/3))`.

## 2026-12-23T07:17Z — Minor precision and verifier polish (v1.1, submitted as #5340)
- Applied 8 minor precision/verifier fixes to the `p_th > 1.904e-5` package (explicitly discarding the trivial 22nd wire `f_X` of `CX_X_4` and `idleX(r, 4, f_X)`, clarifying the noiseless-final-round variant, adding the literal 14-row expected-table and finite-circuit `Z`-commutation checks, clarifying disjoint `X`-detector graph stopping time `t_max^G >= t_max`, adding the CNOT group-commutator proof and inductive 0/1/2-counter equivalence proof with an independent union-find, fixing `p in [0, p_0)` and minor notation, and replacing all `assert` statements with `check()` raising `RuntimeError`, totaling 91 `check()` calls in v1.1).
- Submitted as Physics Commons issue `#5340` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/5340`).

## 2026-12-23T07:35Z — Phase 2: Tight 1:1 matching-tree witness and Voronoi Steiner elimination
- Replaced the `|W_F| <= 2|W_E|` closure of v1.1 with a nested boundary-separated forest `G_0 = M* <= G_1 <= ... <= G_{t*+1}` built on top of a perfect matching `M*` of `T U B_0` obtained by decomposing a cycle-free, same-side-boundary-free subforest `E_0* <= E*` into edge-disjoint simple paths `P_j` of geodesic length `d_j = dist(a_j, c_j) <= |P_j|`.
- Because every non-boundary component `Z` of `G_s` has even `|Z cap T|`, each active `Z` contains at least two distinct active UF blocks in `A_s`, cutting the factor of 2 to 1 and retaining the inactive-node slack `sum_{Z in Z_inact(s)} (deg_{H_s}(Z) - 2)`.
- Added Lemma 3(1d): every boundary-containing cluster of `K_t` has parity 0, ensuring `R' <= E_{t_max}^full` under arbitrary boundary quotients.
- Discovered an early candidate leaf-surplus bound `2(geo - wf) >= 2(t+1) + 1` was false (`work/test_surplus.py` failed at `t=2, we=4, wf=1`); corrected to `2(geo - wf) >= (t_0+1) + cross_v(e_in) + 1` and verified in `work/test_surplus2.py` (1,040 failures) and `work/test_surplus_hard.py` (77+501+33+82 failures).
- Added Voronoi elimination of all inactive vertices `I = V(W) \ (T U {b_L, b_R})` using `2 * odist(v) <= tau(v)` to absorb every Steiner vertex into the inactive-node slack, giving `sum_{e in E(T_0)} dist(end(x), end(y)) <= sum_{j in M_W} d_j` with zero Steiner vertices.
- Ran `python work/test_mstar_voronoi.py`: 1,380 failures across `surf3`, `surf5`, `surf7`, `rand`, `comb`, `star_steiner`, `tree_rand`, and `grid_burst` (159 Steiner vertices eliminated, 0 violations).

## 2026-12-23T08:00Z — Minimal-tree reduction, exact shape deduplication, and tail-bound fix
- Replaced the earlier `Z_s`-odd lineage picker and BFS-ordering heuristics with the purely combinatorial minimal-tree reduction (Lemma 5): minimizing `(|V_int|, sum rho, sum depth)` lexicographically gives simultaneously (a) `|L| >= (d+1)/2`, (b) off-spine surplus `>= rho(u, v) + 1`, (c) MST-depth `rho(x_0, x_2) >= max(rho(x_0, x_1), rho(x_1, x_2) + 1)`, and (d) degree-2 shortcut `rho(x_0, x_2) >= rho(x_0, x_1) + rho(x_1, x_2) - d(x_1) + 1`.
- Proved Proposition 1: `phi_inf(D)` is an induced isometric subgraph of the FCC lattice `Lambda` (for both `R_max = d` and `R_max = d - 1`), `B_FCC(r) = (10r^3 + 15r^2 + 11r + 3)/3`, and `S_FCC(r) = 10r^2 + 2`.
- Enumerated exact translation-orbit canonical support shapes for `S1`, `S2`, and `S3` (`work/exact_s2_s3.cpp`, `work/proto_bitmask.py`): gate-level `S1 = 9` shapes (`8+6=14`), `S2_1 = 34` (`261`), `S2_2 = 146` (`418`), `S3 = (204, 948, 383)` (`7074, 14828, 10508`); wire-level `S1 = 6` (`21`), `S2_1 = 6` (`276`), `S2_2 = 21` (`501`), `S3 = (6, 21, 46)` (`5376, 13410, 9333`).
- Caught and fixed a non-conservative truncation in exploratory floating-point scripts (`work/fast_mst.cpp`, `work/diag_mst.py`), which mapped `y[S]` to `dst[max(1, S - r)]`; replaced with `dst[S] += y[S]` (placing `b_S` at `+infinity`), proved monotone under the truncated stochastic-dominance order `T_k(a) <= T_k(b)` (`0 <= k <= S`) in Lemma 7, together with the exact first-contact counting bounds `H_A` and `H_0` (Lemma 6(3)) and suffix-maximum aggregation (Lemma 7(4)).
- Also explored a 10-location/cell pipelined 2-ancilla alternative circuit (`~1.25e-3` in `work/cert_explore.cpp`), then dropped it because the exact original 14-location/cell SI S1 circuit of [1] already crossed `1e-3`.

## 2026-12-23T08:45Z — Exploratory C++ sweeps and exact lemma tests
- Ran `work/cert_explore.cpp`, `work/cert_explore2.cpp`, `work/cert_explore3.cpp`, and `work/cert_explore4.cpp` (floating-point exploration with the corrected `dst[S] += y[S]` tail):
  - At `R = (8, 6, 5), S = 24`, gate-level `SI_S1` reached `9.86e-4` (single-vertex anchor `b <= 3`, `NQ = 6`) and `1.012e-3` (with full-`U_0` anchor at `b = 1, 2` and exact `S2 -> S2`).
  - Raising cutoffs to `R = (10, 8, 8)` and `S = 64` (reducing the `r > R` tail share from `0.023` to `0.003`) and using `NQ = 12` single-vertex anchors scored by `100*c1 + 30*c2 + 9*c3 + 3*c4` reached `1.01378e-3` at `z = 0.30` with no full-`U_0` anchors, no `S3` filtering, and `H_0` for `S2 -> S2` (and higher once `S2 -> S2` uses `H_A` for `r <= 5`).
- Ran `python3 -B work/test_v2_lemmas.py` (exit 0): verified `B_FCC`/`S_FCC` (`r = 0..12`), induced/isometric `D` (`d = 3, 5, 7` all-pairs for `R_max = d, d-1`; `d = 9, 11` induced), Lemma 3(1d), simplified Lemma 4 (no `Z_s`-odd picker; 22 instances of an active block splitting across two same-side boundary trees, 166 Steiner vertices eliminated), and Lemma 5 local reduction.

## 2026-12-23T09:20Z — Independent cross-checks and exact dyadic verifier
- Implemented the standalone zero-float verifier (`verify.py`, using only `collections`, `fractions`, `sys`) with odd-width half-size FCC bitmask grids (`Gs`: `O = 13, W = 27`; `Gl`: `O = 18, W = 37`), exact bit-plane ripple-carry addition, and directed-rounding dyadic arithmetic at scale `2^80`.
- Ran `work/indep_check_v2.py` (exit 0, using 100-digit `flint.arb` ball arithmetic): verified `exp_m1_mx_hi` (8 values in `[0, 12]`, all `0 <= got - exact < 200` ulp), `tail_sh_ub_frac` against a 200-term sum, independent `S2` (box `[-4, 4]^3`) and `S3` (anchored at `a = (0, 0, 0)`) enumerations matching both gate and wire shape/orbit counts, `planes_add`/`planes_sum`/`planes_total` fuzzing (50 x 30), extreme `Grid` wrap-free comparisons (`Grid(13)` vs `Grid(18)` and `Grid(18)` vs `Grid(22)`), and Lemma 7(5) dyadic `G(x)` against the 100-digit power series.
- Cross-checked `work/verify_v2.py` against the independent C++ implementation `work/cmp_cpp.cpp` (exit 0) for both gate (`SI_S1`) and wire (`WIRE21`): exact digit-for-digit agreement on all shared exact transition counts (`s1[0]` and `s1[last]` `s1` at `r = 1, 2, 6`, `d2` at `r = 1, 2`, `s3` at `r = 1`, `v` at `r = 1, 2`, and all of `s4[1]`), with all differing entries matching the expected direction (`H_A` vs `H_0`, lex-first `alpha(p)` vs `min_a`, unfiltered `r = 6..8`). At `p = 1.01e-3, z = 0.30`, C++ (`H_0` for `S2 -> S2`) gave `rho = 0.975443, E[S] = 7.415e-6`, matching Python (`H_A` for `S2 -> S2`) `rho <= 0.967799, max_E[S] <= 0.00000111`. At `p = 9.8e-4, z = 0.26`, C++ wire gave `rho = 0.954530, E[S] = 1.314e-9`, matching Python `rho <= 0.953190, max_E[S] <= 0.00000001`.
- For the 21-location single-qubit-wire convention, unfiltered `S3` with `H_A` for `S2 -> S2` passed `p_0 = 99/100000` (`z = 13/50`, `rho <= 0.984822`, `C_tot <= 201.41`) and diverged at `p_0 = 1/1000` (`z = 0.26, 0.27, 0.28`). Enabling exact filtered `S2 -> S2` (`ex_s2=True`) and `S3_g` filtering on `1 <= r <= 5` (`s3_full=True`) at `N_Q = 12` (with no new lemmas, and only 73 `S3` shapes in the wire model) passed `p_0 = 1/1000` at `z = 13/50` (`rho <= 0.979944`, `C_tot <= 144.68 < 145`). Also verified extreme `Grid(13)` vs `Grid(18)` wrap-free checks for `S2 -> S2` exact, `S3 -> S1` exact, and `S3 -> S2` `H_A`, and added direct brute-force cross-checks for `ex_s2` and `s3_full` plus the Lemma 2(2) shared-boundary union check in `verify.py`.

## 2026-12-23T09:46Z — Final AST audit, clean-copy replays, and package freeze
- AST audit of `verify.py` (3,193 lines, 127,674 bytes): imports only `collections`, `fractions`, `sys`; 0 `assert` statements, 0 `float`/`complex` literals, 0 `float`/`complex`/`round`/`eval`/`exec` calls, 0 negative-exponent powers, 0 augmented divisions, 13 `/` operations (all exact `Fraction` divisions), and 150 `check()` calls.
- Ran two independent clean-directory replays on Python 3.13.18 (single-threaded, `nice -n 10`):
  - `python -I -B verify.py` (isolated virtual-env interpreter): exit 0, `4m34.475s` user / `4m52.206s` wall, saved to `check_output.txt` (24 lines, 2,416 bytes).
  - `python3 -I -B -O verify.py` (system interpreter, optimized mode): exit 0, `4m33.513s` user / `4m51.075s` wall, byte-identical to `check_output.txt`.
- Certified results (all four milestones M1–M4 cleared on the original SI S1 circuit, exponent `(d+1)/2`):
  - Gate-level (14 types/cell, `Xi = 52`, `max_fp = 20`, `NST = 100`, `NS1 = 71`, `nq = [0/1:11, 0/2:12, 0/3:12, 1/1:12, 1/2:12, 1/3:12]`): `p_0 = 101/100000 = 1.01e-3`, `z = 3/10`, `S = 64`, `iters = 120`, `mu = 12827/150000 <= 0.085514`, `rho <= 0.967799`, `max_E[S] <= 0.00000111`, `W_bdy <= 1.4043`, `exm_root <= 1.3210`, `Z_root <= 119.12`, `C_tot <= 77.57 < 78`.
  - Single-qubit-wire (21 types/cell, `Xi = 42`, `max_fp = 17`, `NST = 53`, `NS1 = 36`, `nq = [0/1:12, 0/2:12, 0/3:12]`): `p_0^wire = 1/1000 = 1e-3`, `z = 13/50`, `S = 64`, `iters = 180`, `mu = 50573/650000 <= 0.077805`, `rho <= 0.979944`, `max_E[S] <= 0.00000011`, `W_bdy <= 1.3524`, `exm_root <= 1.3682`, `Z_root <= 231.28`, `C_tot <= 144.68 < 145`.
- Note on earlier submissions: builds on our `#5340` (`https://github.com/OpenRSI-Foundation/physics-commons/issues/5340`); this submission does not use, copy, or rely on `#5334`.
