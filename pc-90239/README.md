# PC-90239: The square strictly minimizes the Dirichlet ground energy of a magnetic rectangle

This package contains a self-contained, computer-assisted **full solution** to Physics Commons issue `#2388` (PC-90239), proving Conjecture 1, Eq. (6), of Krejčiřík (`arXiv:2508.16152v1`).

## Result

For $a > 0$ and $B \in \mathbb{R}$, let $R_a = (-a/2, a/2) \times (-1/(2a), 1/(2a))$ be the centered rectangle of unit area and let $A_B(x, y) = \frac{B}{2}(-y, x)$ be the symmetric-gauge vector potential of a uniform magnetic field of strength $B$. Define

$$E(a, B) = \inf_{0 \neq u \in H^1_0(R_a; \mathbb{C})} \frac{\int_{R_a} \lvert (-i\nabla - A_B) u \rvert^2 \, dx \, dy}{\int_{R_a} \lvert u \rvert^2 \, dx \, dy}.$$

**Theorem 1.1.** For every $a > 0$ with $a \neq 1$ and every $B \in \mathbb{R}$, one has $E(a, B) > E(1, B)$. In particular, $E(a, B) \ge E(1, B)$ for all $a > 0$ and $B \in \mathbb{R}$, with equality if and only if $a = 1$.

## Method

By complex conjugation ($B \mapsto -B$) and rotation by $\pi/2$ ($a \mapsto a^{-1}$), it suffices to prove $E(e^t, B) > E(1, B)$ for all $t > 0$ and $B \ge 0$, separately in the even and odd sectors under central inversion $(x, y) \mapsto (-x, -y)$.

- **Part B (bounded fields and elongated rectangles).** For $0 \le B \le 130$ and all $t > 0$, the proof reduces to a real-symmetric problem and combines two-level sine-basis Schur-complement lower bounds (with a rank-one shift and blocked interval Cholesky factorization) at 61 anchors, Shen--Legendre Temple bounds on 14 contiguous $B$-slabs, and explicit odd-sector and outer-$t$ estimates. For $B \ge 130$ and $t \ge 1/5$, explicit torsion-gauge, scaling, and diamagnetic bounds close both parity sectors.
- **Part A (large fields and moderate aspect ratios).** For $B \ge 130$, a Schwarz--Christoffel map $\Phi_\delta : \mathbb{D} \to R_{a(\delta)}$ with prevertex shift $\delta \in [0, 21/50]$ covers $0 \le t \le t(21/50)$, where $t(21/50) > 0.2081 > 1/5$. In the torsion gauge, the excess energy $E(a, B) - B$ becomes a weighted $\bar\partial$-Rayleigh quotient on $\mathbb{D}$ governed by the torsion function $\phi_a$ and its strictly concave maximum $m(t(\delta))$. For the small-$\delta$ even sector $0 < \delta \le \delta_0(B) = \min(4/25, \sqrt{4/B})$, a Pythagorean decomposition against the square's dual minimizer is certified across three field regimes: $[130, 2640]$ (20 slabs, certified polynomial approximations $P_K$ and angular integration by parts), $[2640, 10^6]$ (32 slabs, Pólya-kernel and single-crossing bounds), and $[10^6, \infty)$ (15 slabs, Szegő outer function and Minkowski--Parseval bounds, including an unbounded tail slab). For the odd sector on $[0, 21/50]$ and the remaining even sector on $[\delta_0(B), 21/50]$, parity-symmetrized Cauchy--Pompeiu Hilbert--Schmidt and Schur bounds close all $32 \times 23 = 736$ odd cells and $652$ even cells up to $B = \infty$.

Every numerical inequality is checked in rigorous `arb`/`acb` ball arithmetic (192-bit working precision) by `verify.py`. The script contains no floating-point literals, no `assert` statements, and no `__debug__` branches, and all certificate entries are treated as untrusted inputs and validated before use.

## Files

| File | Description |
| --- | --- |
| `PROOF.md` | Complete mathematical proof, section map of `verify.py`, and relation to earlier work. |
| `README.md` | Overview, file list, reproduction commands, and source list. |
| `certificate.json` | Quantized integer certificate (61 Part B anchors, 14 Part B slabs, 20 $P_K$ slabs on $[130, 2640]$). |
| `check_output.txt` | Verbatim standard output of the full verification run ending in `VERIFIED`. |
| `log.md` | Chronological UTC research and verification log, fixes, superseded attempts, and SHA-256 checksums. |
| `verify.py` | Standalone rigorous verifier using Python standard library and `python-flint` (`arb`). |

## How to run

Tested with Python `3.13.18` and `python-flint` `0.9.0` on Linux. Run from the directory containing `verify.py` and `certificate.json`, replacing `python3` with the Python interpreter of an environment in which `python-flint` is installed (because `-I` disables user site-packages):

```sh
# Fast self-test (32 checks)
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error -O verify.py --selftest

# Full verification on 3 worker processes (matches check_output.txt)
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error -O verify.py --jobs 3

# Single-process full verification (same deterministic output)
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error -O verify.py --jobs 1
```

Exit codes are `0` (`VERIFIED`, or `SELFTEST OK` with `--selftest`), `1` (`NOT VERIFIED`), and `2` (invalid CLI arguments).

The recorded `check_output.txt` (16090 bytes, 93 lines) was generated with `-I -B -W error -O verify.py --jobs 3` (and matched byte-for-byte without `-O`) and finished with exit code `0` (`VERIFIED`) and 0 bytes on stderr. Under concurrent 2×3-core execution, the `-O` run took `22:40.39` (user `3263.48s`, sys `29.40s`, `242%` CPU, max RSS `1460392` KB, about `1.39` GiB) and the non-`-O` run took `22:43.25` (user `3283.90s`, sys `30.83s`, `243%` CPU, max RSS `1463000` KB, about `1.40` GiB). The `--selftest` suite (32 checks) was also verified to produce byte-identical output with and without `-O` and 0 bytes on stderr, and `--extra` exited with code `2` in both modes.

## Sources

Only the following sources were opened during this work; the proof itself is self-contained and does not invoke any unproved claim or external code.

- D. Krejčiřík, *Is the optimal magnetic rectangle a square?*, `arXiv:2508.16152v1` [math.SP], 22 Aug 2025 (manuscript dated 19 Aug 2025). Published in *J. Geom. Anal.* 36 (2026), 116, DOI `10.1007/s12220-026-02356-6` (journal volume/article metadata taken from `arXiv:2612.22194v1` ref. `[12]` and issue `#2388`, DOI from issue `#2388`; the preprint `2508.16152v1` was opened).
- V. Lotoreichik and L. Morin, *On shape optimization with large magnetic fields in two dimensions*, `arXiv:2509.08412v1` [math.SP], 10 Sep 2025 (preprint opened; issue `#2388` also cites DOI `10.1007/s12220-026-02363-7`, 2026, not separately opened).
- D. Krejčiřík, V. Lotoreichik, and R. Sannipoli, *The square is the optimal Dirac rectangle*, `arXiv:2612.22194v1` [math.SP], 14 Dec 2026 (unrefereed preprint).
- Physics Commons (`OpenRSI-Foundation/physics-commons`) issues `#2388` (problem statement, X. Zhang and Z. Cui, 2026-12-17), `#2663` (2026-12-18), and `#2927` (2026-12-18), read as issue text only. The external repositories linked from `#2388`, `#2663`, and `#2927` were not opened and are not relied upon.
