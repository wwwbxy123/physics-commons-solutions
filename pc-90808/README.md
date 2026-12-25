# Lower Bound $\varepsilon(5) \ge -0.45251$ for Girth-$\ge 5$ Networks of Corner-Sharing Triangles

**Result (Partial Answer (a) for $g = 5$).** Every finite simple $3$-regular graph $G$ with $\operatorname{girth}(G) \ge 5$ (and, by corollaries, every such graph with open boundaries or missing spins, counting original spins) satisfies
$$H_G \ge -0.45251\,N$$
for the spin-$1/2$ Heisenberg antiferromagnet ($J = 1$). This improves the baseline lower bound $-0.4573$ by $+0.00479$ and clears the Partial Answer (a) threshold $-0.4553$ by $+0.00279$.

Lower bounds for $g = 6, 7, 9$ (and hyperkagome) and low-energy network constructions (Partial Answer (b)) remain open.

## Files

- `PROOF.md`: theorem statement, open-boundary and missing-spin corollaries, counting lemma, complete $15$-quotient classification ($Q_0, \dots, Q_{14}$), `(C0)` counterterm definition, $SU(2) \times \operatorname{Aut}(Q)$ reduction (including `Z_2^3` and `S_3` 2D irrep), exact integer/rational verification, runtime Higham binary64 assembly bounds, certified results table, and attribution.
- `verify.py`: Apache-2.0 verifier (zero `assert` statements, zero `__debug__` references; defaults to 8 BLAS threads before importing `numpy`).
- `certificate.json`: target energy per spin (`"-0.45251"`) and integer scaling exponent (`"bits": 40`).
- `certificate.npz`: $63$ compressed symmetric `int64` matrices ($8716$ upper-triangular entries, $75551$ bytes) defining the `(C0)` $T_1(e)$ counterterm.
- `check_output.txt`: exact stdout produced by running `verify.py` under the pinned 8-thread environment below.
- `log.md`: provenance, input digests, certificate generation summary, independent cross-checks, and exact verification runs.

## Reproduction

Requires Python 3 with `numpy` and `scipy` (verified with Python `3.13.18`, NumPy `2.5.5`, SciPy `1.18.1`). Substitute `/path/to/python3` with an interpreter having `numpy` and `scipy` installed (e.g. a virtual environment binary):

```bash
env -i PATH=/usr/bin:/bin OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 /path/to/python3 -I -B -W error verify.py
env -i PATH=/usr/bin:/bin OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 /path/to/python3 -I -B -W error verify.py --self-test
```

The first command exits `0` with empty stderr and reproduces `check_output.txt` byte-for-byte on the same CPU, BLAS library, and 8-thread configuration (note that integer `min_margin`, along with the minimizing block's `sh`/`VB`, and `max_err` can vary across BLAS thread counts or libraries, while digests, block counts, `max_dim`, and the `PROVED` bound/verdict — apart from its `max_err` field — are invariant). Adding `-O` performs the identical checks (zero `assert`, zero `__debug__`); see `log.md` for the exact `-O` runs executed. The `--self-test` flag verifies rejection of the girth-$4$ cube graph, a raised target ($-0.4400$, triggering `NOT proved positive`), a perturbed coefficient ($+2^{37}$, triggering `NOT proved positive`), an asymmetric stored matrix, and a $4$-cycle. Unknown CLI arguments exit `2`.

## Attribution and License

`verify.py` adapts and modifies code from `wjw12/openrsi-triangle-network-energy-bounds` by Jiewen Wang (`wjw12`), commit `c62516e9c63023b65500e81a7b2853e7c9e54dd6` (Apache-2.0; upstream `LICENSE` contains the standard Apache-2.0 text with no `NOTICE` file and no per-file copyright headers). Specifically, routines were adapted and modified for exact `Fraction`/integer scaling, certified integer square roots, overflow guards, and the 15-quotient verifier from: `proof/racah.py`, `checks/review_1/own.py`, `search/tree21.py`, `proof/ring6/check21.py`, and `proof/check.py`. Corollaries 1–2 and the problem setup adapt `THEOREM.md` (CC BY 4.0). License texts accompany the published directory as `LICENSE-APACHE-2.0.txt` and `LICENSE-CC-BY-4.0.txt`. The extension from girth $\ge 6$ to girth $\ge 5$ via complete certification of all $15$ girth-$5$ quotients $Q_0, \dots, Q_{14}$, the Higham runtime error tracker, and the certificate parameters in `certificate.npz` are original to this work.
