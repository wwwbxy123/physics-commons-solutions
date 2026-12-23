# Work log, PC-90615, extinction side

Times are UTC. The work was done by an AI agent (Opus 5.6) on one workstation (12 cores, 94 GB RAM), directed by the contributor. Numbers marked "float" are floating-point results and prove
nothing by themselves.

## 22 December 2026

* 23:13  Read the instructions and the problem list. Chose PC-90615 (rigorous bounds for the critical value of the one-dimensional contact process).
* 23:20  First pilot for the lower bound: the edge process with a window of n sites, all sites beyond the window regarded as occupied; f tabulated on all states (float). Problems on the way: an unstable
  feedback for the speed (NaN), then a stopping tolerance below what the float type can reach; both fixed.
* 23:22  Replaced fixed windows by an adaptive tree of contexts (330 964 leaves). Zero of the drift at 1.569088 (float). Extrapolation: about 4·10^9 leaves for 1.60. Set aside.
* 23:24  Read two papers on lower bounds for oriented percolation: Couronné (arXiv 2308.11259) and Correia (preprint, https://doi.org/10.5281/zenodo.25263476). The second one certifies a test function given as a matrix product on 2^60
  window states, with chains of positive semidefinite matrices and an adaptive prefix tree. Noted that a certificate of this kind may also work for the edge process of the contact process. Only the paper was read; its programs and data
  were not downloaded.
* 23:29 – 00:44  Tried the survival side (λ_c ≤ 1.90) with trial measures in the spirit of Holley–Liggett and Liggett: renewal measures with finite memory, cluster weights, power-law tails, local linear programs,
  block inequalities. The best float ratios looked good only as long as the length of the tested words was limited (1.884, 1.803 and 1.961 were artefacts of a length limit of 60). No candidate came with a
  proof. Abandoned.

## 23 December 2026

* 04:19  Back to the lower bound. Exact tables for small windows (float), value of λ where the drift vanishes: n = 1..12: 1.0000 1.18046 1.27956 1.34298 1.38724 1.41996 1.44517 1.46521 1.48153 1.49510 1.50655 1.51636;
  n = 15: 1.53885. The last value agrees with the published 1.539 (Ziezold and Grillenberger 1988, up to 14 sites behind the edge).
* 04:22  Returned to the idea of 23:24. In the exact tables f, viewed as a matrix (first sites) × (last sites), has rapidly decreasing singular values, so f is close to a product of small matrices. Wrote a solver that keeps f in
  this form.
* 04:25 – 04:34  Drift at λ = 1.6 (float): n = 20: +0.0711, n = 40: −0.0045, n = 60: −0.0459. So 1.60 needs about 40 sites, and 60 sites leave room for error bounds.
* 04:34  The first n = 60 solution (rank 28, unweighted fit) is bad for sparse states: G up to +0.137 at the empty state. A weighted fit (weight 0.35 per occupied site) with rank 44 fixes this: on 10^4 test states G is
  between −0.0502 and −0.0448.
* 04:40 – 05:04  How to prove G < 0 for all 2^59 states. Attempts:
  - ellipsoids centred at 0, built from right to left in one pass: the bound grows by a factor 1.33 per site. Useless.
  - ellipsoids with free centres and weights iterated between forward and backward sweeps: works; bound 0.0163 above the median for class k = 1, against a margin of 0.0459.
  - all classes in floating point: with prefixes of 10 sites 38 of 57 classes pass, the others fail by at most 0.0094; with prefixes of 14 sites all pass (worst upper bound −0.0095).
* 05:05  The first version of the exact verifier passes the test certificate n = 20, λ = 3/2. Independent brute force over all 2^19 states: max G = −0.127385, below the verifier's bounds.
* 05:06  First exact run for n = 60: all matrix checks succeed, but the bounds are too weak for the classes k = 10..20 (up to +0.0118). Cause: the regularisation of the weight matrices was not invariant under scaling.
* 05:12  Regularisation relative to the diagonal: the error for class k = 13 drops from 0.052 to 0.005, and prefixes of 6 sites are enough.
* 05:13  Checked the issue tracker again: #5250 (posted 22 December, 23:38) reports λ_c ≥ 1.58 with 25 sites behind the edge, by checking all 2^25 states. Same comparison process, different method. Nothing from it is used here.
* 05:16 – 05:45  The matrix checks now failed from rounding, because the proposed matrices were badly scaled. Fixed in three steps: the shapes are kept in factored form; the check is done after an invertible integer change of
  basis; a small inflation covers rounding and is increased only where a check fails.
* 05:45 – 05:51  Exact verification of `cert60.json`: 5680 matrix checks, largest upper bound for G −0.034283, all 2^59 states covered. λ_c ≥ 8/5.
* 05:55 – 06:07  Direct evaluation of G for `cert60.json` with separate code (first version of `spotcheck.py`): exact values at 331 states and greedy searches, maximum −0.044702.
* 05:50 – 06:15  Second milestone, λ = 1.62. With 60 sites the drift is positive (+0.0105, float), so a larger window is needed; n = 100 gives −0.0273 (float). Rewrote the solver (`evo5.cpp`), checked one step of it
  against a dense evaluation for n = 6 and 9 (agreement to 1e-13). The first n = 100 runs had errors of up to 200 at sparse states. Cause: time steps close to the stability limit amplify the projection error. With steps of
  0.8 the noise decays; with matrices of size 72, then truncated to 56, G is between −0.035 and −0.0247 at all test states.
* 06:16 – 06:28  The covering sets are too large for n = 100 if all prefixes have the same length (bound +0.1). Only few prefixes are responsible, all of them nearly empty. The verifier now extends only the prefixes that fail.
* 06:36 – 06:48  First complete run for n = 100: **failed** in class k = 12, one matrix check did not succeed. (Five other classes had passed separately: k = 1, 5, 13, 40, 60.) Run stopped.
  In this class some components of the left vectors have weights below 2^-34 and were rounded badly in the auxiliary matrix H.
* 06:48 – 07:06  Changed the positive semidefiniteness check: exact scaling by powers of two first, then rounding with an explicit bound for the remainder. The classes k = 12 (which had failed), 11, 16, 20, 30, 40, 60, 85 now pass.
  Also tightened the condition from G < 0 to G < −1/1024.
* 06:49 – 06:58  Soundness test: 40 randomly perturbed 16-site certificates, 600 classes, compared with complete enumeration. 406 classes contain a state with G ≥ 0; none was accepted. All 194 other classes were proved. (Repeated
  with the final version of the program, see below.)
* 06:52 – 06:56  Exact comparison of the matrix form with the definition of G: equal at 65, 118 and 198 states of the 20-, 60- and 100-site certificates.
* 06:58 – 07:23  Ran the solver recipe again from scratch. The 60-site solution has G between −0.0489 and −0.0451 at the test states. The run for 100 sites was stopped before the end, to free the processor for the exact verification.
* 07:06 – 08:07  Complete exact verification with the final program (`check_output.txt`). n = 60, λ = 8/5: 5680 matrix checks, largest upper bound for G −0.0339, 6 minutes. n = 100, λ = 81/50: 17440 matrix checks in 99 classes, no failure,
  55 minutes with 22 processes. λ_c ≥ 81/50. The bounds printed for small k are close to −1/1024 because a prefix is accepted as soon as its bound is below this number; they are not maxima of G.
* 07:33  Read the proof again as a referee. No gap found; two wordings changed.
* 07:55 – 08:00  Compared the drafts with the preprint read on 22 December. The drafts called the representation by matrix products new, which was wrong. Corrected in `PROOF.md` and `README.md`, and added to the sources.
* 08:07 – 08:13  Cross-checks with the released programs. Matrix form and definition of G agree exactly at 198 states of the 100-site certificate. Direct evaluation at 580 states (n = 100): G between −0.034905 and −0.024709; at 331 states (n = 60):
  between −0.050186 and −0.045264, greedy search −0.044702. n = 20: largest value over all 2^19 states −0.127385, bound of the verifier −0.127171. Soundness test repeated with the final program: 600 classes, 406 with a violation, none of these accepted, the other 194 all proved. (Before the last run `controls.py` was changed to use one thread per process; its first run was slow because of too many threads.)
* 08:08  Issue tracker: #5250 (λ_c ≥ 1.58) has been accepted. No other submission for this problem.
* Not done: the milestone 1.64. A short trial run of the solver with 330 sites (06:33 – 06:35) gave errors of up to 10^8 at sparse states, probably because of a bad choice of step size and weights, and was not continued.
