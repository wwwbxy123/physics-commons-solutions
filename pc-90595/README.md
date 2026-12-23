# PC-90595: a rigorous lower bound p_c ≥ 0.643 for oriented bond percolation on ℤ²

**Result.** For oriented bond percolation on ℤ² with parameter p = 643/1000 the origin is almost surely connected to finitely many sites only. Hence **p_c ≥ 0.643**. The published bound quoted in the problem is 0.636893 (Couronné 2025); an unrefereed preprint (Correia 2026) states
0.64124381. The numerical value is 0.644700185(5).

**Method.** The process is compared with a finite Markov chain that follows a window of n = 120 sites ending at the rightmost occupied site; all sites beyond the window are regarded as occupied. (This comparison is due to Belitsky and Ritchie 2006, who used up to 9 sites behind the edge.) It is shown that a function r + f(x) of this chain (r = position of the edge, x = window state)
has strictly negative drift in all 2^119 states. For this purpose one time step is split into a random and a deterministic part, with a second function g on 2^121 words. f and g are given explicitly as products of integer matrices of size at most 48 and 96. The states are not enumerated: they
are covered by sets, and each covering step is an inequality between integer matrices, checked exactly. The full argument is in `submission/PROOF.md`. Certificates of this type (matrix-product test function, chains of positive semidefinite matrices, adaptive prefix tree) were used before for oriented
percolation by T. Correia (preprint, 2026), with a different finite-window operator; here the certified quantity is the drift of the right edge, and all programs are independent.

## Files

| file | content |
|---|---|
| `submission/PROOF.md` | statement, domination lemma, drift criterion, description and correctness of the exact check |
| `submission/cert120.json.gz` | the certificate for p = 643/1000 (n = 120), compressed JSON: n, P, Q (p = P/Q), q, the integer 2^32·c and the integer matrices of f and g |
| `submission/verify.py` | exact verification; prints one line per class of words and `VERIFIED` or `NOT VERIFIED` |
| `submission/spotcheck.py` | independent evaluation of the drift from its definition at selected states (Python integers, without g and without any code of `verify.py`) |
| `submission/compare.py` | exact comparison of the matrix form used by `verify.py` with the definition of the two inequalities |
| `submission/brute.py`, `cert12.json` | small test case (n = 12, p = 0.63) in which all words and all windows are evaluated directly |
| `submission/controls.py` | soundness test of `verify.py` on randomly perturbed certificates |
| `solver/` | programs that produced the certificate (not needed for the proof) |
| `check_output.txt` | complete output of the checks |
| `log.md` | work log, including failed attempts |

## Reproduction

    python3 -m venv venv && . venv/bin/activate
    pip install numpy python-flint
    cd submission
    python3 verify.py cert12.json          # test case, seconds
    python3 verify.py cert120.json.gz 20   # p_c >= 0.643, about 24 minutes with 20 processes on 12 cores (other programs were running at the same time)
    python3 compare.py cert120.json.gz      # some minutes
    python3 spotcheck.py cert120.json.gz
    python3 brute.py cert12.json
    python3 controls.py cert12.json 24

Python ≥ 3.10. Used here: Python 3.13, numpy 2.5.5, python-flint 0.9.0 (FLINT 3.6.0). The number of parallel processes is the optional second argument of `verify.py` (default: half of the logical processors); one process needs up to 2.1 GB of memory. The floating-point part only proposes matrices; a different numpy or BLAS
version can change the printed upper bounds slightly, but a line `ok` always means that the inequalities were proved in integer arithmetic.

## Sources

* Problem: https://openrsi.foundation/openrsi-physics/#commons/p/PC-90595 and https://github.com/OpenRSI-Foundation/physics-commons/issues/4195
* V. Belitsky, T. L. Ritchie, Improved lower bounds for the critical probability of oriented bond percolation in two dimensions, J. Stat. Phys. 122 (2006) 279–302, https://arxiv.org/abs/math/0412348 (construction of the comparison process read)
* O. Couronné, An update on lower bounds for the critical values of oriented percolation models, https://arxiv.org/abs/2308.11259 (arXiv version read; published as J. Stat. Phys. 192 (2025) 84 according to the problem statement)
* T. Correia, Six Exact-Integer Certified Lower Bounds for Oriented Percolation in Dimensions Two, Three, and Four, preprint (2026), https://doi.org/10.5281/zenodo.25263476 (paper read; its programs and data were not downloaded)
* The numerical value 0.644700185(5) (Jensen 1999) is quoted from the problem statement; that paper was not opened.
* python-flint, https://github.com/flintlib/python-flint

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
