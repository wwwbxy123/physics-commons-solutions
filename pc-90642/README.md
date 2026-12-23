# PC-90642: Crystallization of the maximal hard-core lattice gas on $\mathbb{Z}^2$ for all $u \le 10^{-4}$

## Result

We prove crystallization of the nearest-neighbor maximal hard-core lattice gas (maximal independent sets) on $\mathbb{Z}^2$ for every activity $u \in (0, 10^{-4}]$ (Theorem 1.1 in `PROOF.md`). Specifically, for every $u \in (0, 10^{-4}]$, there exist ten pairwise distinct infinite-volume DLR Gibbs measures $\{P^{(q)} : q \in \mathcal{Q}\}$, one for each of the ten density-$1/5$ periodic ground states $X^{(q)}$, each invariant under the full translation group of $X^{(q)}$, with
$$P^{(q)}(v \in X) \ge \frac{49}{50} > \frac{3}{4} \quad (v \in X^{(q)}), \qquad P^{(q)}(v \in X) \le \frac{1}{50} < \frac{1}{4} \quad (v \notin X^{(q)}).$$
This improves the previously best known explicit rigorous threshold $u \le e^{-22725}$ of Barg, He, and Wang [1] and establishes the full success condition (Milestone 1) of PC-90642. (The same certified numbers in fact cover all $u \in (0, 1.048576 \times 10^{-4}]$ and give disagreement probability $< 0.01$.)

## Method

1. **Exact defect energy and $2 \times 2$ rigidity.** Writing $c_X(v) = |B_1(v) \cap X|$ and $e_X(v) = c_X(v) - 1 \ge 0$, every finite modification of a ground state $X^{(q)}$ has excess particle count $\frac{1}{5} \sum_v e_X(v)$, giving relative weight $z^{E(X)}$ with $z = u^{1/5}$. Every defect-free $2 \times 2$ plaquette agrees on its $12$-site $\ell_1$-neighborhood with a unique ground state, and adjacent defect-free plaquettes can differ in phase only across a unit grid edge whose two endpoints both meet $\bigcup_{d \in D(X)} (d + [-1, 1]^2)$. This yields a buffer-free contour complex $K(X)$ with an exact decomposition and gluing bijection.
2. **Symmetric Pirogov–Sinai and cluster expansion.** Using the transitive $\mathrm{Isom}(\mathbb{Z}^2)$ action on the ten ground states (and the two-orbit stabilizer action to cancel the periodic bulk term), a self-contained Kotecký–Preiss cluster expansion (proved via the Penrose partition scheme) and induction on interior area bound every effective contour weight by $\rho_q(\gamma) \le z_0^{E(\gamma)}$ whenever $z e^{59\alpha} \le z_0$ and $\sum_{\gamma : v \in S(\gamma)} z_0^{E(\gamma)} \le \alpha$.
3. **Block-skeleton covering and certified transfer matrix.** Partitioning $\mathbb{Z}^2$ into $6 \times 6$ blocks and extracting a maximal $3$-separated skeleton $\mathcal{M}$ of active blocks covers a contour by disjoint $18 \times 18$ superblocks (each containing a defect in its central $6 \times 6$ core, or at $(8, 8)$ for the root) plus surrounding $30 \times 30$ rings revealed as at most $8$ one-side-conditioned rectangles per skeleton node (widths $6, 12, 18$, depth $6$). Supermodularity of the internal excess energy $E_{\mathrm{in}}$ eliminates free-boundary overcounting, and bounded complementary components contribute weight at most $1$ for all $z_0 \le 1/2$. Five finite-box partition sums at the exact dyadic rational $z_0 = 21/128$ are rigorously bounded via a broken-profile transfer matrix in C++ using IEEE-754 binary64 directed rounding (`FE_UPWARD` and `FE_DOWNWARD`) with strictly non-negative additions and multiplications. All remaining inequalities are verified in exact rational arithmetic (and are checkable by hand).
4. **Infinite-volume measures.** Uniform finite-volume Peierls bounds on $(-n, n)^2$, weak-$*$ compactness, and Cesàro averaging over the translation lattice of $X^{(q)}$ produce the ten invariant, distinct DLR Gibbs measures.

## Files

- `PROOF.md` — Complete, self-contained proof, including correctness of the dynamic programs, how the computation enters, and relation to earlier work.
- `verify_tm.cpp` — C++20 broken-profile transfer-matrix program using IEEE-754 binary64 directed rounding (`FE_UPWARD` / `FE_DOWNWARD`) with compile-time and runtime rounding self-tests.
- `verify.py` — Standalone Python 3 verification script (standard library only): checks the finite combinatorial lemmas, compiles `verify_tm.cpp` with `-Werror` and strict rounding flags, cross-checks it against exact `Fraction` brute-force enumeration and an independent exact `Fraction` full-row DP, runs the five certified $z_0 = 21/128$ computations, and checks every final inequality in exact rational arithmetic.
- `crosscheck.py`, `crosscheck_output.txt` — Second, independent computation of the five finite-box sums (backward recursion written from the definitions, double precision, needs `numpy` and `numba`) and its output. Not part of the proof; it agrees with the certified enclosures.
- `check_output.txt` — Exact output of `verify.py` on the final files, ending in `VERIFIED`.
- `log.md` — Dated UTC work log, including discarded/intermediate approaches.

## How to run

Requirements: Python 3 (standard library only; tested with Python 3.13) and a C++20 compiler supporting `-frounding-math` and IEEE-754 binary64 with `FLT_EVAL_METHOD == 0` (tested with `g++` 15.2.0 on x86_64). Peak memory is about 460 MB; runtime is about 2 minutes on a single CPU core.

```bash
python3 verify.py
```

(Set `CXX` to choose a different C++20 compiler if desired.) The script exits with status 0 and prints `VERIFIED` on the last line if and only if all checks pass.

## Sources

1. A. Barg, Q. He, and G. Wang, *A general framework for crystallization in maximal hard-core models*, arXiv:2610.11042 (2026), https://arxiv.org/abs/2610.11042 .
2. G. Wang, A. Barg, and N. Kashyap, *The maximal hard-core model as a recoverable system: Gibbs measures and phase coexistence*, Journal of Statistical Physics 193 (2026), article 161, doi:10.1007/s10955-026-03716-w, arXiv:2510.19746, https://arxiv.org/abs/2510.19746 .

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
