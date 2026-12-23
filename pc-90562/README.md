# PC-90562: Regular Horizonless Rotating Einstein–Vlasov Equilibrium with an Ergoregion

This package contains a complete, computer-assisted rigorous proof answering [OpenRSI-Foundation/physics-commons#4123](https://github.com/OpenRSI-Foundation/physics-commons/issues/4123) (PC-90562 / `PC-090562`) in the affirmative.

## Result

In four-dimensional general relativity ($G = c = 1$, signature $(-, +, +, +)$), there exists a nonvacuum, globally regular, asymptotically flat, stationary and axisymmetric classical solution $(\mathcal{M}, g, f)$ of the Einstein–Vlasov system $G_{ab} = 8\pi T_{ab}[f]$, $\mathcal{L}_g f = 0$ on $\mathcal{M} = \mathbb{R} \times \mathbb{R}^3$ for uncharged collisionless particles of unit rest mass, with polytropic distribution
$$f(x, p) = K_f (E_0 - E)_+^3 (L_z - L_0)_+^3, \qquad L_0 = \frac{3}{5},$$
defined on the entire future unit mass shell with no sign restriction imposed on $E = -g(K, p)$, satisfying:

- $g \in C^{8,\alpha}_{\mathrm{loc}}(\mathcal{M})$ for all $\alpha \in (0, 1)$, $C^\infty$ outside the compact toroidal spatial support of $f$ (including across the regular, elementary-flat symmetry axis $\{\rho = 0\}$), and $f \in C^{2,1}(\mathcal{P})$;
- $E_0 \in [0.7261168, 0.7261173]$ and $K_f \in [54.04900, 54.04922]$;
- compact spatial support ($0.1443 \le \rho \le 4.2012$, $|z| \le 3.2108$, $r \le 4.2012$, strictly inside $\{2\rho/(1+r^2) > 9/50\}$) and compact momentum support ($|(v^1, v^2, v^3)| \le 2.0905$ in the ZAMO frame) on every slice $\{t = t_0\}$;
- $g(K, K) \to -1$ with nonrotating asymptotic frame, $P_{\mathrm{ADM}} = 0$, $M_{\mathrm{ADM}} \in (139999/100000, 140001/100000)$, $J_{\mathrm{ADM}} \in (1965/1000, 1966/1000)$, and $J_{\mathrm{ADM}} / M_{\mathrm{ADM}}^2 > 1$;
- nonempty open ergoregion: $g(K, K) \in [0.095979, 0.095984] \subset (19/200, \infty)$ on the equatorial circle $\rho = 11/10$, $z = 0$, and $g(K, K) < 0$ on $\{2\rho/(1+r^2) \le 9/50\}$;
- no closed causal curves, global hyperbolicity with complete asymptotically Euclidean Cauchy slices $\Sigma_{t_0} \cong \mathbb{R}^3$, completeness of all inextendible geodesics (timelike, null, and spacelike), and $C^{2,\alpha}$ conformal completions at $\mathscr{I}^\pm \cong \mathbb{R} \times S^2$ with $\mathcal{M} = I^-(\mathscr{I}^+) = I^+(\mathscr{I}^-)$ (no future or past event horizon).

No dynamical stability claim is made.

## Method

The four-equation circular elliptic subsystem for $(\nu, B, \omega, \xi)$ (with $\xi = \mu + \nu$) is mapped by inverse stereographic projection to conformal Laplacians on $S^3$, $S^4$, and $S^2_+$, using the azimuthal-mode twist variable $w = \rho \omega e^{i\phi}$, an exact residual split for $B$ so the $B$-equation stays supported in the compact torus $D_* = \{y_1 \ge 9/50\}$, and a Cayley-disk Poisson expansion for the axis boundary condition $\xi(0, z) = \ln B(0, z)$. Existence of a unique fixed point near an explicit rational spectral approximation (with two-parameter pinning of $(K_f, E_0)$ via $\langle h_0, e_{0,0}\rangle = \langle h_0, e_{1,0}\rangle = 0$) is proved by the Banach fixed-point theorem using a bordered Woodbury–Sylvester inverse bound. Every numerical estimate — PDE residuals, domain and support containment, Komar angular momentum, linearized polynomial-surrogate errors, $S^4 \setminus D_*$ leakage, Gauss–Legendre Gram matrices, matrix inversion, Lipschitz bound $Z_2$, and physical claims — is certified in rigorous ball arithmetic (`python-flint` `arb`) with no floating-point arithmetic. Elliptic bootstrapping and a contracted-Bianchi Cauchy–Riemann argument (Schwarz reflection and Liouville's theorem, with no division by $g(K, K)$) close all ten Einstein equations classically, and asymptotic/causal analysis establishes the remaining global properties.

## Files

- `PROOF.md` — full proof (Theorem 1.1, all lemmas with proofs, certified output table, and relation to earlier work).
- `verify.py` — standalone rigorous verifier using only the Python standard library and `python-flint` (no floats, no assertions, strict JSON parsing, exact outward-rounded decimal formatting).
- `certificate.json` — exact integer-encoded rational certificate (902,010 bytes, SHA-256 `cb0e06564196c299c18bc4d0f793b7b8a1a2fc399e3717672ecf4f32dcc156d4`).
- `check_output.txt` — verbatim stdout of `verify.py` on `certificate.json` (`--prec 192 --threads 2`), ending with `VERIFIED`.
- `README.md` — this file.
- `extra_tests/` — three additional tests with separately written code (not part of the proof), with their own `README.md` and `output.txt`.
- `log.md` — dated UTC work log, including failed attempts and fixes.

## How to Run

Requires Python 3.13 (tested with Python 3.13.18) and `python-flint` (tested with `python-flint` 0.9.0) on a POSIX system supporting `fork` when `--threads > 1` (`--threads 1` runs in a single process without `fork`). From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B -O verify.py --threads 2
```

Optional flags: `--cert PATH` (default: `certificate.json` beside `verify.py`), `--prec BITS` (`128..2048`, default `192`), `--threads N` (`1..8`, default `1`). The program exits with code `0` and prints `VERIFIED` on the last line if and only if every check succeeds, code `1` with `NOT VERIFIED` on any schema or mathematical failure, and code `2` on invalid CLI arguments.

On the reference run producing `check_output.txt` (invoked with `-W error -I -B -O verify.py --threads 2`, Python 3.13.18, `python-flint` 0.9.0, 2 worker processes on Linux), `verify.py` reported `elapsed=866.352s` (14:29.57 wall, 1426.40 s user, 29.04 s system, peak RSS 2,019,416 KiB, exit status 0, empty stderr). All parallel stages use fixed chunk partitions and exact dyadic endpoint serialization independent of `--threads`.

## Sources and Tracker Status

1. H. Andréasson, M. Kunze, and G. Rein, *Rotating, stationary, axially symmetric spacetimes with collisionless matter*, Commun. Math. Phys. **329**, 787–808 (2014), DOI `10.1007/s00220-014-1904-5`, arXiv:1212.5028.
2. E. Ames, H. Andréasson, and A. Logg, *On Axisymmetric and Stationary Solutions of the Self-Gravitating Vlasov System*, Class. Quantum Grav. **33**, 155008 (2016), DOI `10.1088/0264-9381/33/15/155008`, arXiv:1603.05404.
3. E. Ames and H. Andréasson, *Stationary solutions of the axially symmetric Einstein–Vlasov system: present status and open problems*, Class. Quantum Grav. **41**, 073001 (2024), DOI `10.1088/1361-6382/ad29e7`, arXiv:2310.00776.

As of 2026-12-23 20:35 UTC, a check of the `OpenRSI-Foundation/physics-commons` issue tracker (searching `90562` and `ergoregion`, all states) showed only the problem issue #4123 and no prior or concurrent solution submissions for PC-90562.
