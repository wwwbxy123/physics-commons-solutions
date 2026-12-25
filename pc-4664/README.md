# PC-4664: Scope of one-loop duality-anomaly cancellation by a fixed supergravity counterterm

- **Problem:** PC-4664 (`PC-004664`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-4664
- **Claim:** `full solution` (whole problem; affirmative at one loop, order `O(epsilon^0)`, for strictly four-dimensional massless on-shell external states)
- **Official checker:** none (`no checking program for this problem`)

## Result Summary

In pure four-dimensional N = 4 Poincaré supergravity, for strictly four-dimensional massless on-shell external states in D = 4 - 2 epsilon dimensional regularization using the five-dimensional Kaluza–Klein (5D-KK) realization of the four-dimensional helicity (FDH, D_s = 4) scheme (and identically for D_s = 4 - 2 epsilon at O(epsilon^0)), tree amplitudes with a single insertion of the Bern–Parra-Martinez–Roiban counterterm S_ct = -Gamma_{U(1)}^{local} (arXiv:1712.03928v2, Eq. (14)), written in the Cayley scalar coordinate t = (tau - i)/(tau + i) and completed to an admissible local weight-4 N = 4 supersymmetric functional, cancel every U(1)-charge-violating one-loop superamplitude (Q_tot = N_eta/2 - 2 n_- != 0) for all multiplicities n >= 4, all multiplet splits (n_+, n_-), and all Grassmann degrees 0 <= N_eta <= 4n, with no 1/epsilon^2 or 1/epsilon poles (Theorem 3). At n = 3 on complex kinematics, the same cancellation holds for the collinear factorization residue extracted from M_4^{(1)} (matching the k_3^2 -> 0 limit after epsilon -> 0 of the two-vector-multiplet three-point form factor; setting all three legs on shell before epsilon -> 0 yields a scaleless zero).

Companion results in `proof.md`:
- **Theorem 1 & Theorem 2:** Classification of all weight-4 N = 4 contact superamplitudes on U_n via Fl(2, n - 2; n) (without assuming `SU(4)_R` or Bose symmetry); existence (from the complete off-shell N = 4 conformal supergravity action), on-shell uniqueness from the holomorphic/anti-holomorphic seeds, U(1)-grading, and vanishing of all charge-conserving (m = 0) and N_eta != 0 (mod 4) four-dimensional single-insertion amplitudes.
- **Corollary 2.3:** Proof of the all-multiplicity MHV Hodges-minor formula (arXiv:1712.03928v2, Eq. (9)) for all n >= 3 and n_- >= 3 (and its anti-MHV conjugate).
- **Corollary 2.4:** All-multiplicity F^3 KLT relation M_n^{F^3} = |m| M_n^{S_ct} (uses the O(alpha') open-bosonic-string expansion [BD12] and heterotic-string effective action [BdR89] for admissibility of L_het for all m in Z, including m = 0 and 1 <= |m| <= 5, as well as the |m| >= 6 seeds; once admissibility gives regularity on U_{|m|+2} for 2 <= |m| <= 5 and rigid supersymmetry on U_3^+- at |m| = 1, the 1 <= |m| <= 5 seed values are independently certified over Q in `[2a]`; Theorem 3 does not depend on Corollary 2.4).
- **Corollary 3.8:** Scheme independence (including D_s = 4 - 2 epsilon, 6D-KK, SO(6)-averaged 5D-KK, and any scheme differing by an admissible local weight-4 functional with the same (g, t) seeds), (n_V + 2)/2 scaling for n_V abelian vector multiplets in the loop, and invariance of m = 0 amplitudes.

## Scope and Conventions

- **Outside scope:** Higher-order O(epsilon) nonlocal polylogarithmic terms (e.g. arXiv:1905.05151v1, Eqs. (12)–(13)), D-dimensional evanescent (m = 0) matrix elements of the constant term 1 in 1 - log(1 - t), and higher-loop amplitudes (L >= 2). Adding S_ct restores compact U(1) while shifting the anomaly into the noncompact Borel generators of SL(2, R).
- **Conventions:** The scalar coordinate is the Cayley coordinate t = (tau - i)/(tau + i) (so tau = i + 2 i t + O(t^2)), not tau = i - i ln(1 - t) of arXiv:1303.6219v2, Eq. (4.19). Our e^{iS} normalization gives the opposite single common overall sign to both M_n^{(1)} and Gamma_{U(1)}^{local} relative to arXiv:1712.03928v2, Eqs. (4), (5), (7), (9), (14), keeping S_ct = -Gamma_{U(1)}^{local} and every relative sign identical.
- **Premises:** Standard published inputs are itemized in `proof.md` Section 1.2; no unrefereed preprint is used as a premise (the survey book chapter [BS25], in Half a Century of Supergravity (2026), pp. 97–104, DOI 10.1017/9781009575874.016, opened copy arXiv:2503.01648v1, is cited solely as survey context, not used as a premise).

## Method Overview

1. Classify weight-4 N = 4 contact superamplitudes on U_n via Fl(2, n - 2; n) and prove via the classical perturbiner, Rarita–Schwinger/de Donder two-point bounds, pure-gauge decoupling, and Hartogs' lemma that every admissible local weight-4 functional is uniquely determined on shell by its (0, m + 2) and (m + 2, 0) seeds (Sections 3–4).
2. Reduce pure N = 4 supergravity to two abelian N = 4 vector multiplets at Q_tot != 0 using the loop-momentum-independent corner KLT kernel, a 10D SYM hard-line bound, an iterated Clifford supertrace identity (Cl_12 for N = 6, Cl_16 for N = 8), D-dimensional OPP reduction, and vanishing of 4D cuts (Section 5).
3. Prove that for a finite rotation g_theta in SO(2) (fixing `e^{i theta_*/2} = (4 + 3i)/5`, not a root of unity), Gamma_V[g_theta Phi] - Gamma_V[Phi] = L_theta[Phi] + O(epsilon) is an admissible local weight-4 functional via a three-step telescoping: mu^{2r} locality with an R^{2,2} null n-gon, a Lorentzian two-form operator H_2(tau; a_0) with H_2(tau_0; |tau_0|) = y_0 Delta_2, U(1)^6 field-strength locality (18 + 12 + 30 = 60 integer-rank certificate), and chiral-rotation propagator telescoping (Section 6).
4. Determine all seeds of L_theta from Borel invariance on pure (g_E, tau, tau_bar) backgrounds, fix the phase of t from M_3(s, t, s) and the single constants gamma_0, gamma_0_bar from the unisolvent degree-(4, 3, 2) exact-Q n = 4 OPP evaluation, and divide by `e^{i Q_tot theta_*} - 1 != 0` (Section 7).

## Package Contents

- `README.md` — this overview.
- `proof.md` — complete proof, per-theorem prior-art comparison table (Section 1.3), verification summary (Section 8), and full bibliography (Section 9).
- `verify.py` — standalone offline exact verifier (deterministic certificates `[1a]`, `[1b]`, `[1d]`, `[1g]` over Z, `[2a]` seeds, `[2b]` unisolvent n = 4 OPP, plus exact-Q and finite-field cross-checks through n = 7, including n = 6 NMHV across all 6 anomalous splits and 5 Sym^4-spanning helicity configurations).
- `check_output.txt` — exact stdout captured from clean-directory single-threaded replays of `verify.py` (0 bytes stderr).
- `log.md` — UTC-timestamped work log of literature checks, computations, dead ends, and verification runs.
- `issue_draft.md` — submission draft formatted for the OpenRSI Physics Commons issue template.

## Reproduction

Requires Python 3 (tested with Python 3.13.18; `verify.py` uses standard-library `fractions` and `itertools`), `sympy` (1.14.0), and `python-flint` (0.9.0, FLINT 3.6.0), with `mpmath` (1.3.0) as a transitive dependency of `sympy` (not directly imported by `verify.py`). From a directory containing `verify.py`, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte with exit status 0 and empty stderr.
