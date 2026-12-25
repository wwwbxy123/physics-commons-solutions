# PC-90831 — Certified Negative Result for Mapped Padé Approximants (Partial Item 3)

## Result

This package resolves **partial credit item 3** of Physics Commons problem **PC-90831** (`OpenRSI-Foundation/physics-commons` issue #6839).

We prove with a rigorous interval-arithmetic box-cover certificate that for **every** Padé type $[p/q]$ with $p, q \ge 0$ and $p + q \le 10$ (all 66 types) and **every** $(s, c) \in [-1, 1] \times [1/20, 100]$, applying $[p/q]$ in the variable $w$ of the map

$$U = \frac{c w}{(1 - w)(1 - s w)}$$

and evaluating at the unique root $w_*(s, c) \in (0, 1)$ for $U = 6$ leaves **at least 3 of the 27 `tilt` instances** of `dev.json` outside the 20% relative-error window on the uniform d-wave channel `d` alone (so at most $24/27 < 25/27$ count). Every entry of `dev.json` is parsed as an exact decimal rational, except $c_1$ of `d` on `tilt`, which is set to exact $0$.

Because an instance counts for both pair responses (`d` and `q`) only if it counts for `d`, fewer than 25 of 27 instances count on `tilt` (and hence on at least one cluster). The proof also holds if $(p, q, s, c)$ is chosen separately for `d` and `q` or separately for `tilt` and `rect`, and holds under the standard, Baker, and reduced Frobenius Padé-form conventions for singular/degenerate blocks and poles (Theorem 1 and Corollary 1 in `PROOF.md`).

The full problem (a transferable resummation rule) and partial items 1 and 2 are not claimed in this package.

## Method

1. **Reciprocal duality** reduces every type with $q > p$ to $[q/p]$ of the exact rational reciprocal series $1/f \bmod U^{11}$, so the reduced denominator degree is always $q' = \min(p, q) \le 5$ (matrices at most $6 \times 6$).
2. **Determinant-sign exclusion** avoids dividing by $\det M$ or $Q(w_*)$: for a $(q' + 1) \times (q' + 1)$ matrix $\tilde{A}(\lambda)$ whose first row is affine in $\lambda$, if $\det \tilde{A}(L)$ and $\det \tilde{A}(R)$ share the same strict sign, then $\det \tilde{A}(\lambda) \ne 0$ for all $\lambda \in [L, R]$, excluding every nonzero Padé pair $(P, Q)$ meeting $[L, R]$ (including across poles and singular blocks).
3. **Möbius and pole-cancelling bases** resolve the severe ill-conditioning and multi-scale boundary layers near $s = 0$ at small $c$ (where the raw $w$-basis loses about 99 bits on `[5/5]` at $s = 0, c = 0.05$, and transitions occur near $\lvert s \rvert \sim 10^{-14}$ and $10^{-4}$): in $w = y / (\eta + y)$ with $\eta = 1 - s$ and $\mu = c/\eta^2$, we have $U = \mu y (1 - s/(1+y))$, placing the secondary pole at the fixed point $y = -1$ and allowing $(1+y)^r$ factors and powers of $s$ and $\mu$ to be cancelled analytically.
4. **Two-variable affine-ball arithmetic and preconditioned weighted-norm checks** (192-bit Arb via `python-flint`) verify exact-rational binary-space-partition (BSP) box covers of $[-1, 1] \times [1/20, 100]$ for all 66 types (82,492 leaf boxes total, maximum depth 32), checking 3 distinct failing `tilt` witness instances per leaf.

## Files

- `PROOF.md` — complete self-contained proof (Theorem 1, Corollary 1, Lemmas 1–8), certificate statistics, scope/limitations, and relation to earlier work.
- `verify.py` — standalone verifier (Python 3 standard library + `python-flint` only; no `numpy`). Verifies `dev.json` SHA-256 and byte length, runs algebraic self-checks, verifies exact-rational BSP coverage and area $1999/10$ for all 66 types, and certifies all leaf witnesses in 192-bit Arb ball arithmetic. Exits `0` and ends with `VERIFIED` on success, `1` with `NOT VERIFIED` on failure, and `2` on unexpected arguments.
- `certificate.txt` — plain ASCII, LF-only preorder BSP trees for all 66 Padé types (1,941,431 bytes, 164,984 lines, SHA-256 `9604708702564bad8bb9ace2260e0cb09a08efe3bd8aad9d2288cb2b185267d0`).
- `dev.json` — unmodified copy of the pinned upstream dataset (73,758 bytes, SHA-256 `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620`); see attribution below.
- `check_output.txt` — verbatim stdout of `verify.py` on the final files.
- `log.md` — dated UTC work log (including failed attempts, pitfalls caught, and SHA-256/byte records of all consulted upstream files).

## How to run

Requires Python 3 (tested with Python 3.13.18) and `python-flint` (tested with 0.9.0). From this directory:

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error verify.py
```

(Substitute the path to the Python interpreter that has `python-flint` installed if it is inside a virtual environment.) Expected runtime is roughly 333 s (5.6 min) on one CPU core, with empty stderr and final stdout line `VERIFIED`.

## Sources and attribution

- Problem statement: Jiewen Wang (`wjw12`), Physics Commons PC-90831, `https://github.com/OpenRSI-Foundation/physics-commons/issues/6839` (CC BY 4.0).
- Problem materials: Jiewen Wang (`wjw12`), `https://github.com/wjw12/openrsi-series-resummation/tree/fba8c37811a07e0bbe3f1b5dad46887f76405451`. The upstream repository contains no separate license file; in the confirmation section of issue #6839, the proposer granted OpenRSI Foundation permission to archive and redistribute the pinned materials with text and data under CC BY 4.0 and code under Apache-2.0. Only the unmodified data file `dev.json` is included here (73,758 bytes, SHA-256 `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620`, attributed to Jiewen Wang / `wjw12`, CC BY 4.0). No upstream code is bundled or copied; `verify.py` and `certificate.txt` were written and generated from scratch.
- Software: Python 3.13.18, `python-flint` 0.9.0 (Arb ball arithmetic). Independent spot-checks during development also used `mpmath` 1.3.0 (not required by `verify.py`).
