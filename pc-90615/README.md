# PC-90615: a rigorous lower bound λ_c ≥ 1.62 for the one-dimensional contact process

**Result.** For the contact process on ℤ with recovery rate 1 and rate λ per occupied neighbour, the process started from a finite set dies out almost surely at
λ = 81/50. Hence **λ_c ≥ 1.62**. The bounds quoted in the problem are 1.539 (Ziezold–Grillenberger 1988) and 1.5517 (Sudbury 2001). Physics Commons issue #5250
(posted on 22 December 2026, accepted on 23 December, not used here) gives 1.58.

**Method.** The process is compared with a finite Markov chain that follows a window of n = 100 sites ending at the rightmost occupied site; all sites beyond the window are
regarded as occupied. It is shown that a function r + f(x) of this chain (r = position of the edge, x = window state) has strictly negative drift in all 2^99 states. The function f is given
explicitly as a product of integer matrices of size at most 56. The states are not enumerated: they are covered by sets, and each covering step is an inequality between
integer matrices, checked exactly. The full argument is in `submission/PROOF.md`. The window process is that of Ziezold and Grillenberger. Certificates of this type (matrix-product test function, chains of positive
semidefinite matrices, adaptive prefix tree) were used before for oriented percolation by T. Correia (preprint, 2026); here the idea is carried over to the edge drift of the contact process, with independent programs.

## Files

| file | content |
|---|---|
| `submission/PROOF.md` | statement, domination lemma, drift criterion, description and correctness of the exact check |
| `submission/cert100.json` | the certificate for λ = 81/50 (n = 100): n, P, Q (λ = P/Q), q and the integer matrices a_i(0), a_i(1) |
| `submission/cert60.json` | a smaller certificate for λ = 8/5 (n = 60), which proves λ_c ≥ 1.60 and is checked faster |
| `submission/verify.py` | exact verification; prints one line per class of states and `VERIFIED` or `NOT VERIFIED` |
| `submission/spotcheck.py` | independent evaluation of the drift from its definition at selected states (pure Python integers) |
| `submission/compare.py` | exact comparison of the matrix form used by `verify.py` with the definition of the drift |
| `submission/brute.py`, `cert20.json` | small test case (n = 20, λ = 3/2) in which all 2^19 states are evaluated directly |
| `submission/controls.py`, `cert16.json` | soundness test of `verify.py` on randomly perturbed certificates |
| `solver/` | programs that produced the certificates (not needed for the proof) |
| `check_output.txt` | complete output of the checks |
| `log.md` | work log, including failed attempts |

## Reproduction

    python3 -m venv venv && . venv/bin/activate
    pip install numpy python-flint
    cd submission
    python3 verify.py cert20.json        # test case, seconds
    python3 verify.py cert60.json 22     # lambda_c >= 1.60, about 6 minutes on 12 cores (22 processes)
    python3 verify.py cert100.json 22    # lambda_c >= 1.62, about 55 minutes with 22 processes on 12 cores (other programs were running at the same time)
    python3 compare.py cert100.json
    python3 spotcheck.py cert100.json
    python3 brute.py cert20.json
    python3 controls.py cert16.json 40

Python ≥ 3.10. Used here: Python 3.13, numpy 2.5.5, python-flint 0.9.0 (FLINT 3.6.0). The number of parallel processes is the optional second argument of `verify.py` (default: half of the logical processors); for `cert100.json` one process
needs up to 2.2 GB of memory. The floating-point part only proposes matrices; a different numpy or BLAS version can change the printed upper bounds slightly, but a line `ok` always means that the
inequalities were proved in integer arithmetic.

## Sources

* Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90615 and https://github.com/OpenRSI-Foundation/physics-commons/issues/4912
* H. Ziezold, C. Grillenberger, On the critical infection rate of the one-dimensional basic contact process: numerical results, J. Appl. Probab. 25 (1988) 1–8, https://doi.org/10.2307/3214228 (abstract read)
* A. Sudbury, Rigorous lower bounds for the critical infection rate in the diffusive contact process, J. Appl. Probab. 38 (2001) 1074–1078, https://doi.org/10.1239/jap/1011994194 (abstract read)
* T. M. Liggett, Improved upper bounds for the contact process critical value, Ann. Probab. 23 (1995) 697–723, https://doi.org/10.1214/aop/1176988285 (abstract read; for context only)
* T. Correia, Six Exact-Integer Certified Lower Bounds for Oriented Percolation in Dimensions Two, Three, and Four, preprint (2026), https://doi.org/10.5281/zenodo.25263476 (paper read; its programs and data were not downloaded)
* Issue #5250, https://github.com/OpenRSI-Foundation/physics-commons/issues/5250 (read after the method was in place; for comparison only)
* python-flint, https://github.com/flintlib/python-flint

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
