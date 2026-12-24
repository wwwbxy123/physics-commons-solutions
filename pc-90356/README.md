# PC-90356: The equilateral triangle maximizes the nonlinear kick on the unit disk

This package gives a complete, computer-assisted affirmative solution to Physics Commons problem PC-90356 (issue [#3284](https://github.com/OpenRSI-Foundation/physics-commons/issues/3284)).

## Result

Let $\Omega \subset \mathbb{R}^2$ be a bounded open convex domain containing $0$, and let $u \in C(\overline{\Omega}) \cap C^2(\Omega)$ solve $-\Delta u = 1$ in $\Omega$, $u = 0$ on $\partial\Omega$, with $u(0) = 1/3$, $\nabla u(0) = 0$, and $D^2 u(0) = -I/2$. Write $12u = 4 - 3|z|^2 + \operatorname{Re} P(z)$ with $P(z) = \sum_{n=3}^\infty c_n z^n$ and $F(z) = P'(z)/(3z^2)$. Theorem 1.1 proves $\mathbb{D} \subset \Omega$ and the pointwise bound $|F(z)| \le 1$ on $\mathbb{D}$ (equivalently $|P'(z)| \le 3|z|^2$ and $|\nabla u(z) + \frac{1}{2}z| \le \frac{1}{4}|z|^2$), hence
$$
K(r) \le \frac{r^2}{4} \quad (0 < r < 1) \qquad \text{and} \qquad \sum_{n=3}^{\infty} n^2 |c_n|^2 \le 9.
$$
Unless $\Omega$ is a centered equilateral triangle of inradius $1$, we have $|F(z)| < 1$ on $\mathbb{D}$, $|F(z)| \le 1$ on $\overline{\mathbb{D}}$, $K(r) < r^2/4$ for all $0 < r < 1$, and $\sum_{n=3}^\infty n^2 |c_n|^2 < 9$. (Strict pointwise $|F(z)| < 1$ at every individual point of $S^1$ is not proved.)

## Method

Assuming $|F(z_1)| > 1$ for some $z_1 \in \mathbb{D}$, we approximate $\Omega$ by an admissible convex polygon of at most $m$ sides ($m \ge 30$) and take a maximizer $(Q, z_0)$ at a first-crossing radius $r_0 \in (23/32, 1)$ with $1 < M = |F_Q(z_0)| \le 1 + \min(2^{-20}, 1 - r_0)$. First-order Hadamard variation of the edges forces $Q$ to be a convex quadrilateral whose degree-$8$ multiplier polynomial $P_8$ has all eight roots simple on $S^1$, exactly two on each open boundary arc, and scaling/translation variations determine $l_0$ and $L_1$ in terms of the single remaining complex multiplier $L_2$. A corner-cutting Green's-function perturbation proves $\Psi(\theta_j) > 0$ at all four prevertices. Parametrizing $Q$ by the Schur parameters $(\gamma_1, \gamma_2, \gamma_3) \in \mathbb{D}^3$ of $B = (H - 1)/(H + 1)$ with $\gamma_4 = 1$ and $w = -\gamma_3 = r e^{i(\pi/4)s}$ reduced to $(r, s) \in [0, 1) \times [0, 1]$, the certified verifier contracts $(\gamma_1, \gamma_2)$ from $q_1 = q_2 = 0$ and excludes every candidate $(a, c, \kappa, L_2)$ over an exact dyadic partition of $[0, 1]^2$ using exact rational arithmetic, Arb ball arithmetic, and IEEE-754 `FE_UPWARD` interval arithmetic (no external certificate file is required).

## Files

- `PROOF.md`: complete proof (Theorem 1.1, Lemmas 2.1–9.4, description of the certified computation, relation to earlier work, and references).
- `verify.py`: Python driver performing Step 0 (exact `Fraction` and Arb), header/constant audit, compilation and execution of `verify_core.cpp` in a temporary directory, and an exact integer sweep-line check of the dyadic leaf partition of $[0, 1]^2$.
- `verify_core.cpp`: C++17 `FE_UPWARD` interval-arithmetic verifier for Steps A and B (adaptive dyadic polar covering, affine-disk Schur contraction, and candidate exclusion with exact 3D `uint64_t` volume conservation).
- `iv.hpp`: IEEE-754 binary64 `FE_UPWARD` interval arithmetic header with self-certified square root and Taylor-series elementary functions (zero `libm` transcendentals).
- `gamma_table.hpp`: $251 + 251$ exact binary64 hexfloat upper bounds for $1/\Gamma(j/256)$ and $\Gamma(1 - j/256)$ ($0 \le j \le 250$), re-verified against Arb by `verify.py`.
- `check_output.txt`: verbatim stdout from the full verification run.
- `README.md`: this file.
- `log.md`: dated UTC work log, including failed and abandoned attempts.

## Dependencies and how to run

Requires Python 3 (tested with Python 3.13.18), `python-flint` (tested with `0.9.0`), and an IEEE-754-compliant C++17 compiler supporting `-frounding-math -ffp-contract=off -fno-fast-math` and `FE_UPWARD` (tested with `g++` 15.2.0 on x86-64 Linux).

To reproduce `check_output.txt`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py --threads 2 --prec 256
```

On a shared x86-64 Linux host (run with `nice -n 10`, `--threads 2`, `--prec 256`, default `--opt -O2`), the recorded run exited with status `0`, empty stderr, and final line `VERIFIED` in `2229.153s` (`37:09.50` wall, `4162.09s` user, `24.58s` sys; `345,976` KiB peak RSS, dominated by `g++` compilation; scales across up to `16` threads via `--threads`). It certified `4276` disjoint dyadic leaves of exact total area `1` on a `2^9 x 2^9` grid (`empty_g3=0`, `ring_g3=16`, `max_g1_ub <= 0.00722244`, `max_g2_ub <= 0.01406236`), with leaf-file SHA-256 `bf1b673790b5e2e53d50624eadfde1d6e8e12f646aefbd5e961eb5d07a83ca2e` (pass `--dump-leaves <path>` to save the leaf list).

To run only Step 0 and the header audit (prints `STEP0_ONLY_OK`, not `VERIFIED`):

```bash
python3 -W error -I -B -O verify.py --step0-only --prec 256
```

## Sources

1. Xinglang Zhang and Zhiqing Cui, *A sharp inner bound for nonlinear plasma focusing*, supporting note for PC-90356 (issue [#3284](https://github.com/OpenRSI-Foundation/physics-commons/issues/3284)), 18 December 2026: https://github.com/DelicateNorman/wake-kick-bound/blob/a7c8bcca2fb4b9cf0bb0ac77f6db3464d9d4033b/proof.md
2. Xinglang Zhang and Zhiqing Cui, *Contact with the triangular kick in a convex plasma cavity*, PC-90356 (issue [#3381](https://github.com/OpenRSI-Foundation/physics-commons/issues/3381)), 19 December 2026: https://github.com/DelicateNorman/pc-90356-contact/blob/937e02688e1c885ee3a3f15b5d3deb134f59c439/submission/proof.md
3. Denis Titov (`DTitovAI`), *[PC-90356] Solution: Sharp rms kick bound at all radii for three arbitrary harmonics*, issue [#3624](https://github.com/OpenRSI-Foundation/physics-commons/issues/3624), 19 December 2026 (accepted 20 December 2026; issue text only inspected, not used in proof): https://github.com/DTitovAI/physics-commons-research/tree/cab8444f9d5cbce532b04e1782966f60087264a4/pc-90356-three-harmonics
4. Denis Titov, *A square comparison for the nonlinear ring kick with vanishing cubic term*, PC-90356 (issue [#4564](https://github.com/OpenRSI-Foundation/physics-commons/issues/4564)), not used in proof: https://github.com/DTitovAI/physics-commons-research/blob/289f9cfef01cdd4aace8a0e32fc8a8c2cf05dd24/pc-90356-square-comparison/proof.md
