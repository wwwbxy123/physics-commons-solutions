# PC-090685: Non-uniqueness of Gibbs measures for hard hexagons at $z \ge 100$

## Result

For every real activity $z \ge 100$, the nearest-neighbor hard-core lattice gas (hard hexagons) on the triangular lattice $\mathbb{T}$ admits at least three pairwise mutually singular DLR Gibbs measures $\mu^{(0)}, \mu^{(1)}, \mu^{(2)}$ (Theorem 1.1 in `PROOF.md`). In particular, $a_c(\mathbb{T}) \le 100$, and non-uniqueness holds across the entire closed half-line $[100, \infty)$ without assuming monotonicity in $z$.

This is a **partial result** on the high-activity side of PC-090685, improving on the starting point in proposal #5328 (no explicit $z_0$ in any opened source). Milestone 2 ($z \ge 25$) and the full threshold $z_c = (11 + 5\sqrt{5})/2 \approx 11.09017$ remain open.

## Method

We partition $\mathbb{T}$ into $h \times L_x$ blocks ($3 \mid h$, $3 \mid L_x$, $L_x \ge 9$) and, for each base sublattice $r_0 \in \{0, 1, 2\}$, define a finite-volume measure $\mu_M^{(r_0)}$ on $\Omega_M^{(r_0)}$ with boundary condition $\mathbf{1}_{\mathbb{T}_{r_0}}$. From an admissible seed block $a_0$, a monotone closure (rules R1, R2a/R2b, R3) produces an 8-connected contour $A$ whose holes are monochromatic, with exterior hole of color $r_0$. A three-phase shift map using $\{(0, 0), (-1, 0), (0, -1)\}$ and an exact six-triangle counting identity yield a Peierls bound with a strictly decreasing block denominator $D(z)$ ($\lim_{z \to \infty} D(z) = 1$).

Cutting each row of $A$ at clean vertical edges (defined via the unshifted edge-interior predicate $H(e, r)$) produces a connected simple plane graph $G_{\mathrm{cut}}$ of horizontal runs with monochromatic faces. Face colors are encoded locally along each run's South boundary via the dual spanning tree $E \setminus T$. Even/odd-row Cauchy–Schwarz and an exact (factor $1$) cut-edge decoupling reduce the contour probability to a product of two-copy run weights on $\operatorname{Ring}(2h)$. Weighted Cauchy–Schwarz over outgoing tree ports (12 port-type groups, with corner mutual exclusion and majority-color charging) and South face-color jumps yields a nonnegative transfer operator $\widehat{Q}$. On each interval $[z_a, z_b]$ of a finite partition of $[100, \infty)$ (ending with an unbounded interval $[z_a, \infty)$), directed-rounding IEEE-754 binary64 arithmetic certifies Collatz–Wielandt bounds ($q_L, q_R < 1$) and a supersolution $F(X) \le X$ at $\lambda = 257/256 > 1$, giving $\mathbb{E}[\lambda^{|A|} \mathbf{1}_{\{a_0 \text{ admissible}\}}] \le Z_{\mathrm{root}} < \infty$. A coarse-grid percolation trapping argument then produces weak limits $\mu^{(r_0)}$ with $\mu^{(r_0)}(\mathcal{P}_{r_0}) = 1$ and $\mu^{(r_0)}(\mathcal{P}_{r'}) = 0$ for $r' \ne r_0$.

## Files

- `PROOF.md` — complete self-contained proof, certified interval table (Table 9.1), and relation to earlier work.
- `iv.hpp` — persistent `FE_UPWARD` IEEE-754 binary64 directed-rounding primitives (no `libm` transcendentals).
- `verify_hex.cpp` — standalone C++17 verifier implementing `Ring(2h)`, `compute_D_lo`, edge automata, $\widehat{Q}$, $\widehat{Q}^T$, $\widehat{Q}_{\mathrm{par}}$, Collatz–Wielandt checks, supersolution certification, self-tests, and exact hexfloat certificate output.
- `crosscheck.py` — independent Python standard-library exact-arithmetic checker (Shift Lemma, shielding, cut-edge factorization, exhaustive automata on $L_x = 9, 12$, and $15$, `Ring(6)` 524-IS brute force, exact-integer DP for $D(z_b)$, and exact-`Fraction` / $2^{-120}$ rational-square-root replay of the certificate), plus optional `python-flint` (`arb`) and `mpmath` checks.
- `verify.py` — end-to-end driver (prints SHA-256 digests, runs elementary checks, compiles `verify_hex.cpp`, audits undefined symbols with `nm -u`, runs `verify_hex` and `crosscheck.py`, prints `VERIFIED` or `NOT VERIFIED`).
- `check_output.txt` — verbatim output of the official `verify.py` run on the final files.
- `log.md` — dated UTC work log, including failed and abandoned attempts.

No external data or precomputed certificate files are required.

## How to run

Requires Python 3.10+ and a C++17 compiler supporting `-frounding-math` on IEEE-754 binary64 (tested with `g++` 15.2.0 and Python 3.13.18 on x86_64). Optional: `python-flint` and `mpmath` (pass `--skip-optional` to run with the Python standard library only).

```bash
python3 -W error -I -B -O verify.py --threads 2
```

Optional flags: `--threads N`, `--cxx COMPILER`, `--z0 NUM DEN`, `--prec BITS` (default `128`), `--skip-optional`, `--save-cert PATH`.

The recorded run (`check_output.txt`) certifies the three intervals $[100, 130]$ and $[130, 300]$ at $(h, L_x) = (9, 12)$ and $[300, \infty)$ at $(h, L_x) = (6, 12)$ (all with $(L_0, M_0) = (2, 3)$ and $\lambda = 257/256$). It finished in 539.20 s (8 min 59.91 s wall time, 792.03 s user, 36.48 s system, peak RSS 352,104 KiB, empty stderr) on 2 threads on a shared x86_64 host, printing `VERIFIED` (exit code 0).

## Sources

Full bibliographic entries and access-level disclosures are in `PROOF.md`, Section 10: Physics Commons proposal #5328 (Y. Ma), #5578 (Q. Qian, accepted Milestone 1, $z \le 257/100$), #5927 (J. Damböck, open as of 2026-12-24, low-side claim $z \le 91/25$), arXiv metadata/abstracts for 1708.01912v3 (Jauslin–Lebowitz), 1803.04041v2 (Mazel–Stuhl–Suhov), 1708.00058v3 (Peled–Spinka), 1410.2595v1 (Sinclair–Srivastava–Štefankovič–Yin), 1611.01115v2 (Blanca–Chen–Galvin–Randall–Tetali), DataCite metadata for doi:10.5281/zenodo.25417852 (Correia), and secondary references via #5328 to van den Berg–Steif (1994) and Heilmann–Præstgaard (1973).
