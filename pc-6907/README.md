# PC-6907: Rigidity-Stratified Integrand Bases Beyond Planar Two Loops

- **Problem:** PC-6907 (`PC-006907`) — `https://openrsi.foundation/openrsi-physics/#commons/p/PC-6907`
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`; `no checking program for this problem`)

## Summary of Results

Working in strictly four complexified spacetime dimensions (d = 4) with massless internal propagators, no doubled propagators, and complex-valued loop-independent coefficients (allowing kinematic-dependent period ratios, as in Bourjaily–Kalyanapuram 2022), `proof.md` separates three cut-period stratification notions: full affine-cut de Rham surjectivity (S-full), fixed-lift stratification including boundary-curve cycles at infinity (S-BK-all), and fixed-lift stratification on lifted K3 cycles alone (S-BK-K3).

1. **Two-loop non-planar integrands (Part (i), generic massive corners, sharp p = 2):**
   - For the tardigrade Gamma[2,2,2] (both massive p_1, p_2 and null p_1^2 = p_2^2 = 0 with p_1, p_2 nonzero), the affine 6-cut U is smooth with compactification a 6-nodal (2,2,2) K3 surface, SNC boundary K_{2,6}, and H^2(U) = 14 (W_2) + 0 (Gr^W_3) + 5 (Gr^W_4) = 19 (Picard rank 11, rk T = 11 for very general massive kinematics; 9 <= rk T <= 11 for very general null p_1, p_2). At p = 4 and p = 3, the 1 and 6 top-level numerators fail to span the K3 cycles (6/19 = F^2; 6 < 14 generically, and 6 < 9 <= rk T <= 11 for very general kinematics). At p = 2, the 32 top-level numerators surject onto all 19/19 of H^2_dR(U), with an explicit 19-monomial basis.
   - At p = 2, the other three non-Tate topologies also satisfy (S-full): Gamma[3,2,2] (22 -> 13/13), Gamma[3,1,3] (16 -> 9/9), and Gamma[3,1,2] (17 -> 8/8). The remaining nine irreducible topologies and all factorizable products have mixed-Tate `H^*(U^{sm})`. Triangular contact-term subtraction yields an (S-full) cut-period-stratified basis in BHLT B_2 for every finite poset of two-loop graphs at generic massive-corner kinematics (no doubled propagators). At p = 3, single-parent N_3(Gamma[3,2,2]) fails (S-BK-K3) across its three tardigrade sub-cuts for very general kinematics and Zariski-generic integer lifts (55 - 27 = 28 < 33).
   - For vanishing four-point-vertex limits (massless internal propagators, generic massive k_i): `I*_{2,2,2}` splits along a smooth 6-punctured elliptic curve with `N_2|_E` surjecting 12 -> 7/7; `I**_{2,2,2}` splits into a 4-cycle of P^1 rulings (mixed Tate); `I*_{3,2,2}` and `I*_{a,1,c}` (and `I**`) are mixed Tate.

2. **Three-loop planar integrands (Part (ii), entry point, K3 sectors, and finite-p existence):**
   - For the traintrack L(3,2,3) (both 16-point massive-rung and 12-point massless-rung), the compactified 10-cut is a smooth K3 surface with 10 moduli, Picard rank 10, and rk T = 12 for very general kinematics (correcting the 11-moduli, rho = 9 count of Vergu–Volk 2020, eq. (3.13)), and H^2(U) = 19 (W_2; 12 transcendental and 7 algebraic for very general kinematics) + 18 (Gr^W_3) + 20 (Gr^W_4) = 57. At p = 3 (the catalog entry point), the 30 top-level numerators map isomorphically onto F^2 H^2(U) = 1 + 9 + 20 = 30/57: residue-free W_2 rank is 1/19, F^2 cap W_3 has dimension 10 (10 < 12 = rk T for very general kinematics), the rank on the 19 liftable K3 cycles is at most 19 and equals 19 for a Zariski-generic integer lift (3 of 22 do not lift), and on all 37 = 19 + 18 cycles of W_2 + Gr^W_3 the rank is at most 30 < 37 for every lift. At p = 2, the 114 top-level numerators surject onto all 57/57 of H^2_dR(U).
   - For the three traintrack K3 contact terms L(2,2,2) (rho = 11, rk T = 11), L(3,1,3) (rho = 10, rk T = 12), and L(3,2,2) (rho = 10, rk T = 12) — with rho and rk T for very general kinematics — at very general kinematics p = 3 fails per topology (4 < 11, 9 < 12, 11 < 12) and on the single-parent 16-point space N_3(L(3,2,3)) (216 - 66 = 150 < 207 across 18 pairwise non-isomorphic K3 sub-cuts for Zariski-generic integer lifts). At p = 2, Gauss–Manin double-pole residues surject onto all 14/14, 24/24, and 28/28 of the respective odd-eigenspace K3 cut cohomologies.
   - For L(3,3,3) (genus 5, 24 punctures), p = 2 surjects 52 -> 33/33; L(4,b,c) (c >= 1) reduces to two copies of Gamma[b+1,1,c] at p = 2; L(4,b,0), L(a,4,c), and W(4,b,c) are mixed Tate.
   - For the wheel W(2,2,2), the compactified 9-cut is two smooth rational 3-folds (Bl_6 P^3 and Bl_6 (P^3)^vee) meeting scheme-theoretically along a smooth quartic K3 surface S_W (rho = 11, rk T = 11 for very general kinematics). Its boundary is three smooth genus-3 curves meeting in 8 ordinary triple points and 0 double points (dual graph K_{3,8}), giving H^2(U_S) = 19 + 18 + 14 = 51. At p = 3, the 52 top-level numerators restrict to 32 independent classes in H^2_dR(U_S) (32 < 37, residue-free W_2 rank <= 9 < 19 generically, and <= 9 < 11 = rk T for very general kinematics). At p = 2, both BHLT N_2 (114 = 122 - 8) and planar N_2^pl (122) surject onto all 51/51 of H^2_dR(U_S). For W(2,1,1), F_W factors into two quadrics containing X. A general uniform finite-p theorem in N_p^pl (p in Z) covers smooth, two-branch SNC, and transverse 3-fold ODP affine cuts (including L(3,3,2), L(2,3,2), W(2,2,2), W(3,2,2), and the small resolutions of L(3,2,2) and L(2,2,2)).

**Left open (why `partial result`):** massless two-propagator corners (k_i^2 = 0), special kinematics, and doubled propagators in (i) (plus the two mixed-Tate `H^2(U_{B_1})`, `H^2(U_{B_2})` classes of `I*_{2,2,2}`); explicit p = 2 (or BHLT p >= 0) full ambient cohomology for the remaining planar three-loop sectors, singular lower-propagator strata, and coincident/null-separated dual-point degenerations other than the 12-point massless-rung traintrack in (ii); `D = 4 - 2*epsilon` purity and uniform weight (p = 2 introduces double poles at infinity); algebraic-coefficient stratification; explicit K3 period values; integrated-level multiple-polylogarithm evaluation over R^{4L}; and unconstrained global n-point B_3 with cross-parent cancellations.

## Method

We combine Deligne's mixed Hodge theory on log-smooth compactifications with the twisted logarithmic de Rham quasi-isomorphism Omega^bullet_X(log D) -> Omega^bullet_X(log D)(A) (reducing surface surjectivity to h^0(T_X(-log D)(K_X + D + A)) <= chi), exact Z_{(P)}-saturation and Gauss-lemma reduction bounds over P_1 = 1000000007 and P_2 = 1000000009, exact rational (fmpz_mat) Kodaira–Spencer ranks and subspace containments, odd-eigenspace Gysin isomorphisms with Gauss–Manin double-pole residues, and `H^*_c` excision for mixed-Tate sectors.

## Files in This Package

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete proof, scope boundaries, per-theorem prior-art comparison table (Section 1.3), and references.
- `verify.py` — standalone offline exact-arithmetic verifier (no floats, no randomness, no network, no external files).
- `check_output.txt` — exact captured stdout of `verify.py` (38104 checks passed).
- `log.md` — UTC-timestamped work log covering literature checks, computations, errors/fixes, and verification runs.
- `issue_draft.md` — formatted Physics Commons solution issue draft (with explicit placeholders for submission metadata).

## Primary Sources

Directly opened: Bourjaily–Kalyanapuram (arXiv:2207.00596v1, JHEP 11 (2022) 084), Bargiela (JHEP/Crossref: Bargieła) et al. (arXiv:2512.13794v3, JHEP 05 (2026) 057), Bourjaily–Herrmann–Langer–Trnka (arXiv:2007.13905v1, JHEP 11 (2020) 116), Vergu–Volk (arXiv:2005.08771v1, JHEP 07 (2020) 160), Cao–He–Tang (arXiv:2301.07834v2, JHEP 04 (2023) 072, and erratum JHEP 02 (2024) 088), Bourjaily et al. (arXiv:1805.09326v2, PRL 121 (2018) 071603; arXiv:1810.07689v2, PRL 122 (2019) 031601; arXiv:1910.01534v2, JHEP 01 (2020) 078), Doran–Harder–Vanhove with appendix by Pichon-Pharabod (arXiv:2302.14840v1, Q. J. Math. 75 (2024) 901–967), Grothendieck (Publ. Math. IHÉS 29 (1966) 95–103), Deligne (Publ. Math. IHÉS 40 (1971) 5–57 and 44 (1974) 5–77), plus unrefereed context-only sources arXiv:2203.07088v1 and arXiv:2611.35087v1 (never used as premises). Full DOIs, URLs, and the three unopened standard references (Hartshorne 1977, Hironaka 1964, Huybrechts 2016) are listed in `proof.md`.

## Offline Reproduction

Requires Python 3.13 (tested with Python 3.13.18) and `python-flint` 0.9.0. From a directory containing `verify.py` and `check_output.txt`, run:

```bash
env -i PATH=/usr/bin:/bin \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out.txt
cmp out.txt check_output.txt
```

(If `python-flint` is installed in a virtual environment, invoke that environment's `python3` executable directly with the same flags.) The script finishes in about 10 seconds on a single core and prints `ALL 38104 EXACT CHECKS PASSED.`
