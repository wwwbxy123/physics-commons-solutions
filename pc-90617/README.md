# PC-90617: Rigorous lower bound $K_{\mathrm{gold}} \ge 0.9716354$ for the standard map

## Result

For the Chirikov standard map $T_K(x, y) = (x + y', y')$, $y' = y - \frac{K}{2\pi}\sin(2\pi x)$ on $(\mathbb{R}/\mathbb{Z}) \times \mathbb{R}$, we prove (Theorem 1.1 in `PROOF.md`) that at the explicit rational parameter
$$L = 4858177/5000000 = 0.9716354,$$
$T_L$ admits a real-analytic rotational invariant circle of golden rotation number $\omega = (\sqrt{5} - 1)/2$. Hence $K^* \ge K_{\mathrm{gold}} \ge 0.9716354 > 0.971635$, improving the previous rigorous lower bound $0.9716$ of Figueras, Haro, and Luque (2017) and establishing the lower-side target of PC-90617.

The proof applies to the single parameter $K = L$. The upper side ($K^* \le 0.971636$), whether the set of parameters with a rotational invariant circle is an interval, and whether $K^* = K_{\mathrm{gold}}$ remain open.

## Method

We pair the symmetrically conjugated standard map $G_0$ with the deck translation $F_0(x, z) = (x - 1, z)$ and apply $16$ steps of the cubed renormalization $(F, G) \mapsto (B_k^{-1} G F G B_k, B_k^{-1} G F G F G B_k)$ from Fibonacci index $n_0 = 6$ to $N = 54$, using explicit dyadic constant-determinant quadratic shears $B_k$. Each step maintains a two-tier enclosure of the direct maps: exact $320$-bit dyadic two-variable Chebyshev polynomials with rigorous real-rectangle error bounds (propagated by $2 \times 2$ suffix Jacobians and exact integer `fmpz_mat` evaluation), plus complex Bernstein-ellipse modulus bounds re-certified afresh at each step using first-order complex affine forms with per-step noise symbols. At $N = 54$, the pair is close to the integrable simple fixed point; an explicit exact-symplectic straightening, a Cauchy–cotangent plus Moser area-preserving gluing (whose exactness follows from the vanishing Calabi invariant of $(F_0, G_0)$), a self-contained two-dimensional analytic KAM theorem, and a global pullback produce the golden invariant circle of $T_L$. No external theorem from renormalization or KAM theory is invoked.

## Files

- `PROOF.md` — complete self-contained proof, mapping to `verify.py`, certified numerical tables, and relation to earlier work.
- `verify.py` — standalone verifier using only the Python 3 standard library and `python-flint` (no C++, no `numpy`, no `float` literals or calls, no `assert` statements). Prints `VERIFIED` (exit 0) or `NOT VERIFIED` (exit 1).
- `check_output.txt` — exact captured output of `verify.py` on the final files.
- `README.md` — this file.
- `log.md` — dated UTC work log, including failed attempts and checks.

## How to run

Requires Python 3 (tested on Python 3.13) and `python-flint` (tested on 0.9.0). From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -O verify.py --jobs 2
```

(Replace `python3` with the Python interpreter that has `python-flint` installed; `--jobs 1` runs single-process and produces identical certified bounds.) The default arguments verify $L = 4858177/5000000$ (`--steps 16 --bits 320 --d0 68 --jobs 2`). On 2 CPU cores the recorded run in `check_output.txt` completed in 474.5s and exited with status 0, ending in `VERIFIED`.

## Sources

- J.-Ll. Figueras, A. Haro, and A. Luque, *Rigorous computer-assisted application of KAM theory: a modern approach*, Found. Comput. Math. 17 (2017), 1123–1193 (`arXiv:1601.00084v1` LaTeX source inspected directly).
- G. Arioli and H. Koch, *The critical renormalization fixed point for commuting pairs of area-preserving maps*, Commun. Math. Phys. 295 (2010), 415–429 (author preprint `MapsRG.pdf` and publication list inspected directly).
- H. Koch, *On hyperbolicity in the renormalization of near-critical area-preserving maps*, Discrete Contin. Dynam. Systems A 36 (2016), no. 12, 7029–7056 (author preprint `RGSpec.pdf` and publication list inspected directly).
