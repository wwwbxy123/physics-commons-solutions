# PC-90642: Crystallization of the maximal hard-core lattice gas on $\mathbb{Z}^2$ for all $u \le 10^{-2}$

## Result

We prove crystallization of the nearest-neighbor maximal hard-core lattice gas (maximal independent sets) on $\mathbb{Z}^2$ for every activity $u \in (0, 10^{-2}]$ (Theorem 1.1 in `PROOF.md`). Specifically, for every $u \in (0, 10^{-2}]$, there exist ten pairwise distinct infinite-volume DLR Gibbs measures $\{P^{(q)} : q \in \mathcal{Q}\}$, one for each of the ten density-$1/5$ periodic ground states $X^{(q)}$, each invariant under the full translation group of $X^{(q)}$, with
$$P^{(q)}(v \in X) \ge \frac{49}{50} > \frac{3}{4} \quad (v \in X^{(q)}), \qquad P^{(q)}(v \in X) \le \frac{1}{50} < \frac{1}{4} \quad (v \notin X^{(q)}).$$
(As noted in the closing remark of Section 8.2, the same certified bounds cover every $u \in (0, 0.0101]$, with disagreement probability at most $951/50{,}000 = 0.01902 < 1/50$.) This improves the explicit rigorous threshold $u \le e^{-22725}$ of Barg, He, and Wang [1] and our earlier submission covering $u \le 10^{-4}$ (issue #5394, Milestone 1), establishing **Milestone 2** of PC-90642. This package is completely self-contained. (Milestone 3, $u \le 0.04$, remains open; extremality and completeness of the list of periodic Gibbs measures are not proved here.)

## Method

1. **Exact defect energy and $2 \times 2$ rigidity (Sections 2–4).** Writing $c_X(v) = |B_1(v) \cap X|$ and $e_X(v) = c_X(v) - 1 \ge 0$, every finite modification of $X^{(q)}$ has excess particle count $\frac{1}{5}\sum_v e_X(v)$, giving relative weight $z^{E(X)}$ with $z = u^{1/5}$. Defect-free $2 \times 2$ plaquette rigidity and the active-whisker lemma give an exact contour decomposition and gluing bijection (carried over from the earlier submission).
2. **Tightened symmetric Pirogov–Sinai induction (Section 5).** Using a self-contained Kotecký–Preiss cluster expansion (via the Penrose partition scheme, including its $n \ge 2$ bound), we index incompatibility directly by $D(\gamma)$ with exact $5 \times 5$ orbit averaging $\bar{\beta}$, certify $|D(\gamma)| \ge 5$ to bound the two-orbit density mismatch (with the $12$-edge perimeter of $Q(d) \cap \mathbb{Z}^2$), use disjointness of interior components $W \in \mathrm{Int}(\gamma)$, and drop the non-positive $n = 1$ boundary terms in $\log \Xi^{q'}(W)$.
3. **Vertical-strip decomposition, AM–GM column reweighting, and monoid-graded BFS bounds (Section 6).** At $z_0 = 207/512$ ($z_0^5 \approx 0.010802$), narrow contours ($\mathrm{span}_x \le 19$ or $\mathrm{span}_y \le 19$) are bounded inside a fixed-boundary strip of width $18$ minus width $17$ at $z_f = 441/1024$. Large contours are decomposed along vertical strips of width $W = 18$ and slabs of height $B = 6$, using $5 \times 5$ rectangle rigidity, the $B = 6$ seam lemma, and pointwise AM–GM over horizontal shifts of a symmetric exact-dyadic column-weight profile $\mathbf{z}^{\mathrm{col}}$ with $\prod_{x=0}^{17} z_x^{\mathrm{col}} \ge z_0^{18}$. Reduced-width one-sided runs and the union of six overlapping width-$5$ ground-state corridors $[a, a + 4]$ ($a \in \{4, \dots, 9\}$) are subtracted via exact contiguous-interval inclusion–exclusion. Large contours split into Cases 1, 2, 3a, and 3b, bounded by parent-blocked, separated-interval scalar and monoid-graded BFS super-solutions (using a $12$-state Rees quotient $\mathcal{M}_1$ for nontrivial closed walks in $\mathcal{Q}$), with Jensen's inequality against tilted runs at $\frac{17}{16}\mathbf{z}^{\mathrm{col}}$ and $\frac{11}{8}\mathbf{z}^{\mathrm{col}}$ for root defect counts and a horizontal-ray bound with $\mathrm{LR}$-tilt $\lambda = 3/2$ for the disagreement probability.
4. **Certified computation and infinite-volume measures (Sections 7–8).** `verify_tm.cpp` evaluates forward and transposed backward broken-profile transfer-matrix sums in IEEE-754 binary64 directed rounding (`FE_UPWARD` / `FE_DOWNWARD`) with strictly non-negative additions and multiplications, plus division-free entrywise Collatz–Wielandt tail checks under `FE_DOWNWARD`. `verify.py` parses every `%a` hexfloat directly into an exact `Fraction` and verifies all corridor sums, Jensen bounds, BFS super-solution certificates, and final inequalities using solely exact `Fraction` and directed integer-dyadic arithmetic (no `float` in any pass/fail check, no `assert` statements). Weak-$*$ compactness and Cesàro averaging over $L_\sigma$ produce the ten invariant, distinct DLR Gibbs measures.

## Files

- `PROOF.md` — Complete, self-contained proof, including correctness of the forward and backward DPs, Collatz–Wielandt tail certificates, directed-rounding soundness, and relation to earlier work.
- `verify_tm.cpp` — C++20 broken-profile transfer-matrix program (`free_strip` / `free_strip_allq`, `semi_fixed`, `fixed2`) with IEEE-754 binary64 directed rounding, integer dyadic-range exactness guards, compile-time checks, and runtime rounding self-tests (including subnormals and odd-length $17$ vector/tail loops).
- `verify.py` — Standalone Python 3 verification script (standard library only, no `assert`s): checks the finite combinatorial lemmas and monoids, compiles `verify_tm.cpp` with `-Werror` and strict rounding flags, cross-checks all three modes against exact `Fraction` brute force and an independent exact `Fraction` full-row DP, executes all production computations, and checks every certificate and final inequality in exact `int`/`Fraction` arithmetic.
- `check_output.txt` — Exact output of `python3 -I -B -O verify.py` on the final files, ending in `VERIFIED`.
- `log.md` — Dated UTC work log, including discarded/intermediate approaches and differences from the earlier submission.

## How to run

Requirements: Python 3 (standard library only; tested with Python 3.13.18) and a C++20 compiler supporting `-frounding-math` and IEEE-754 binary64 with `FLT_EVAL_METHOD == 0` (tested with `g++` 15.2.0 on x86_64). With the default `--jobs 2`, peak combined memory is about 3.9 GiB (about 1.93 GiB per `W = 18` `free_strip` process) and total runtime is about 19 minutes (1138.9 s in `check_output.txt`) on 2 CPU cores (use `--jobs 1` for single-core execution with about 2.0 GiB peak memory).

```bash
python3 -I -B -O verify.py
```

For a quick check of Steps 1–5 only (combinatorial lemmas, compilation, and all exact cross-checks, without the `W = 18` production runs):

```bash
python3 -I -B -O verify.py --selftest-only
```

(Set `CXX` to choose a different C++20 compiler if desired.) A full run exits with status 0 and prints `VERIFIED` on the last line if and only if all checks pass (otherwise `NOT VERIFIED` and status 1).

## Sources

1. A. Barg, Q. He, and G. Wang, *A general framework for crystallization in maximal hard-core models*, arXiv:2610.11042 (2026), https://arxiv.org/abs/2610.11042 .
2. G. Wang, A. Barg, and N. Kashyap, *The maximal hard-core model as a recoverable system: Gibbs measures and phase coexistence*, *Journal of Statistical Physics* 193 (2026), 161, doi:10.1007/s10955-026-03716-w, arXiv:2510.19746, https://arxiv.org/abs/2510.19746 .
