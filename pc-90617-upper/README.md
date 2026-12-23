# PC-90617: Rigorous upper bound $K^* \le 0.9716355$ for the standard map

## Result

For the Chirikov standard map $T_K(x, y) = (x + y', y')$, $y' = y - \frac{K}{2\pi}\sin(2\pi x)$ on $(\mathbb{R}/\mathbb{Z}) \times \mathbb{R}$, we prove (Theorem 1.1 in `PROOF.md`) that for every real parameter
$$K \ge U = \frac{1943271}{2000000} = 0.9716355,$$
$T_K$ admits no rotational invariant circle (of any rotation number, with no smoothness assumed). Hence $K_{\mathrm{gold}} \le K^* \le 0.9716355 < 0.971636$, establishing the upper-side target of PC-90617 over the full continuum $[U, \infty)$ without invoking any prior upper bound (the region $[2, \infty)$ is excluded analytically in one step).

Combined with the companion PC-90617 lower-bound submission (Physics Commons issue #5529, $K_{\mathrm{gold}} \ge 4858177/5000000 = 0.9716354$), this gives the bracket $0.9716354 \le K_{\mathrm{gold}} \le K^* \le 0.9716355$ of width $10^{-7}$. Whether the set of parameters with a rotational invariant circle is an interval and whether $K^* = K_{\mathrm{gold}}$ remain open.

## Method

We conjugate $T_K$ to its reversible symmetric form $\bar{G}_0$, give a self-contained proof of Birkhoff's graph theorem (using only the planar Jordan curve theorem and area preservation), reduce by symmetry to the segment $x = 0$, $z \in [1/2, 1]$, and prove that any point $(0, z)$ on a rotational invariant circle satisfies $a_q(z, K) := (DG_0^q(0, z))_{0, 0} > 0$ for every integer $q \ge 1$. At $q = 1$, $a_1 = 1 - K/2 \le 0$ excludes $[2, \infty)$. The remaining rectangle $[U, 2] \times [1/2, 1]$ is handled in two separate parts:

1. **Part I (macroscopic exclusion):** Direct converse KAM on $\widetilde{T}_K$ in IEEE-754 `FE_UPWARD` directed rounding (`cover.cpp`, mode `macro`), using degree-2 bivariate Taylor models with affine noise symbols and a remainder-free concave Riccati upper bound, excludes $[U, 2] \times [1/2, 1]$ outside a narrow golden strip $\mathcal{S}_{\mathrm{gold}}$ over $[U, 1997/2048]$ (and independently proves $K^* \le 1997/2048$).
2. **Part II (renormalized exclusion):** Parameter-dependent 3D Chebyshev–Bernstein $\mathcal{R}^3$ renormalization of $(F_n, G_n)$ from $n_0 = 6$ to $N = 27$ ($S = 7$ steps) in `verify.py` (using `python-flint` ball arithmetic and exact integer `fmpz_mat`, with constant-determinant even-shear maps $B_k$ carrying a quadratic $K$-shift) preserves $(DW(0, Z; K))_{0, 0} = a_q(z, K)$ identically for every nonempty word $W$ in $\{F_{n_k}, G_{n_k}\}$. At each scale, `cover.cpp` (mode `renorm`) uses a concave Möbius Riccati upper bound to exclude the full core $[-Z_{\mathrm{out}}, Z_{\mathrm{out}}]$ on the peeled supercritical $K$-slice and the annulus $[-Z_{\mathrm{out}}, -Z_{\mathrm{in}}] \cup [Z_{\mathrm{in}}, Z_{\mathrm{out}}]$ on the surviving $K$-slice, with exact rational gluing into the next scale until the final core slice $C_7 = [U, K_6]$ closes $\mathcal{S}_{\mathrm{gold}}$.

## Files

- `PROOF.md` — complete self-contained proof, mapping to `verify.py` and `cover.cpp`, certified numerical tables, and relation to earlier work.
- `verify.py` — main verifier using only the Python 3 standard library and `python-flint` (no `numpy`, no `float`/`complex` literals or calls, no `assert` statements). Compiles `cover.cpp` into a temporary directory, runs its self-test, exchanges only exact dyadic integer pairs `(man, exp)` and exact 64-bit IEEE-754 hex bit patterns, and prints `VERIFIED` (exit 0) or `NOT VERIFIED` (exit 1).
- `cover.cpp` — standalone C++20 IEEE-754 `FE_UPWARD` directed-rounding converse-KAM engine (no `libm` math functions other than `fesetround`/`fegetround`, no `assert`, no `strtod`).
- `check_output.txt` — exact captured output of `verify.py` on the final files.
- `README.md` — this file.
- `log.md` — dated UTC work log, including failed attempts and checks.

## How to run

Requires Linux/x86-64 (SSE2, for `-mfpmath=sse` and `fork` multiprocessing), Python 3 (tested on 3.13.18), `python-flint` (tested on 0.9.0), and `g++` with C++20 support (tested on 15.2.0). From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -O verify.py --jobs 2
```

(Replace `python3` with the Python interpreter that has `python-flint` installed; `--jobs 1` runs single-process and produces identical certified bounds.) The default arguments verify $U = 1943271/2000000$ (`--target 971636/1000000 --max-steps 10 --d0 40 --jobs 2`, stopping at $S = 7$, $N = 27$). On 2 CPU cores the recorded run in `check_output.txt` completed in `1600.5s` (26 min 41 s wall time, peak RSS 323,868 kB) and exited with status 0, ending in `VERIFIED` (Part I: 49,427 leaves; Part II: 71,411 leaves).

## Sources (opened directly)

- J.-Ll. Figueras, A. Haro, and A. Luque, *Rigorous computer-assisted application of KAM theory: a modern approach*, Found. Comput. Math. 17 (2017), 1123–1193 (`arXiv:1601.00084v1` LaTeX source inspected directly).
- G. Arioli and H. Koch, *The critical renormalization fixed point for commuting pairs of area-preserving maps*, Commun. Math. Phys. 295 (2010), 415–429 (author preprint `MapsRG.pdf` and publication list inspected directly).
- H. Koch, *On hyperbolicity in the renormalization of near-critical area-preserving maps*, Discrete Contin. Dynam. Systems A 36 (2016), no. 12, 7029–7056 (author preprint `RGSpec.pdf` and publication list inspected directly).
- Companion PC-90617 lower-bound submission, Physics Commons issue #5529 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/5529`, inspected directly; not relied on for Theorem 1.1).
