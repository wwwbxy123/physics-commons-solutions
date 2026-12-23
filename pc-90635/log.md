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
- Next: test the deterministic witness lemma in a UF simulator (including both `E U V` and 0/1/2-counter UF rules), verify whether `|W_F|` can be tightened further, and test sharper counting (edge-anchored Steiner GF and isotropic periodic tilings of `A_3`).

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
- Wrote the initial proof package (`proof.md`, `verify.py`, `README.md`, `issue_draft.md`, `log.md`, `check_output.txt`) proving `p_th >= p_0 > 1.904e-5` (Milestones 1 and 2) with `p_L(d, p) = O(d^3) (p/p_0)^(ceil(d/3))`.
- Ran `python3 -I verify.py` (exit 0, all 5 check suites passed; exact integer bracket `190468/10^10 < p_0 < 190469/10^10`, `139727/10^10 < p_0_wire < 139728/10^10`, `R_8 < 50`).

## 2026-12-23T07:17Z — Minor precision and verifier polish (v1.1)
- Applied 8 minor precision/verifier fixes to the `p_th > 1.904e-5` package:
  - Explicitly discarded the trivial 22nd wire (`f_X` output of `CX_X_4` and `idleX(r, 4, f_X)`) before the 21-type wire-level injection (Section 5.4).
  - Clarified that in the noiseless-final-round variant, detectors restrict to `r in {0, ..., d-1}` while faulty locations restrict to `init` and rounds `r in {0, ..., d-2}` (Section 2.1).
  - Added the explicit literal 14-row expected-table check in `verify.py` Check 1 and finite-circuit `Z`-commutation check in Check 2.
  - Named `c_G` and clarified the disjoint `X`-detector graph stopping time `t_max^G >= t_max` and empty `S` in Lemma 2 (and restriction of `R'` to `E` in Lemma 4).
  - Added the finite-circuit CNOT group-commutator justification in Section 2.2 and sharpened the wording on Fig. S1 ("does not commute with the `X`-stabilizer CNOTs").
  - Added the full inductive proof of the 0/1/2 half-edge counter equivalence remark in Section 3 and an independent union-find for the counter-based UF in `verify.py` Check 5.
  - Fixed minor notation points in `proof.md` and `issue_draft.md` (`p in [0, p_0)`), aligned the `verify.py` comment on `2958(1 + 1/2957)^2957 < 2958 e`, and replaced all 90 `assert` statements with `check()` raising `RuntimeError` so `python3 -I -B -O verify.py` executes every check.
