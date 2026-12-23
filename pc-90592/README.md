# PC-90592: Rigorous upper bound on the topological entropy of the classical Hénon map

## Result

For the classical Hénon map $H(x, y) = (1 - a x^2 + y, b x)$ at $a = 7/5$, $b = 3/10$ (equivalently $F(x, y) = (\frac{7}{5} + \frac{3}{10} y - x^2, x)$ on the conjugate trapping quadrilateral $S$), with maximal invariant set $\Lambda = \bigcap_{n \ge 0} F^n(S)$ and bounded full-orbit set $K_{\mathbb{R}} = \{p \in \mathbb{R}^2 : \sup_{n \in \mathbb{Z}} \|F^n(p)\|_2 < \infty\}$, we prove (natural logarithms):

$$
h_{\mathrm{top}}(H|_{\Lambda_H}) = h_{\mathrm{top}}(F|_\Lambda) = h_{\mathrm{top}}(F|_S) = h_{\mathrm{top}}(F|_{K_{\mathbb{R}}}) = h_{\mathrm{top}}(H|_{K_{\mathbb{R}, H}}) \le \frac{117}{250} = 0.468.
$$

This satisfies all four milestones of PC-90592 ($U < 0.6542$, $U \le 0.55$, $U \le 0.50$, and $U \le 0.4747$) and improves on the prior accepted bound $653941/1000000$ (issue #5087). Relative to the lower bound $h_{\mathrm{top}} > 0.46469$ of Newhouse, Berz, Grote, and Makino (2008) as quoted in arXiv:2312.03907v1 §7.2.1 (not reproved here), the gap is $331/100000 = 0.00331 \le 0.01$. Consistent with the upheld challenge in issue #5151, we prove only that $q^-$ is the unique bounded full orbit avoiding $\operatorname{int}(S)$ at all integer times (not that $K_{\mathbb{R}} \setminus \Lambda = \{q^-\}$), and deduce the entropy equality on $K_{\mathbb{R}}$ directly by compactness.

## Method

A deterministic sequential choice of translated coordinate grids (using only univariate polynomial root counts and an elementary smooth-arc removal lemma) reduces $h_{\mathrm{top}}(F|_\Lambda) \le U$ to a uniform exponential bound on $\operatorname{len}(F^n(\sigma))$ for closed line segments $\sigma \subset S$. On a forward-invariant dyadic cover $\mathcal{U}$ of $F^{67}(S)$ ($200{,}662$ boxes at mesh $2^{-11}$), we control $C^2$ curve lengths with a finite two-state system $(Y, G)$: slow $C^2$ curves carry an affine weight $V_N(i) + V_L(i)|I|$ and are stepped by $F^6$ using two-threshold hysteresis (subcritical because $(\log \max_i \lambda_i)/6 < 0.39 < 0.468$), while fast excursions are captured into thin-strip graph cells $G$ (two curvature tiers, $K_1 = 16$ and $K_0 = 4096$) via the exact determinant $\det DF = -3/10$ and exact curvature recurrence $w_{t+1} = -b w_t + 2(x_t')^3$. Each $G$-cell is stepped by a stopping-time iterate $F^k$ ($k \in [4, 18]$) with forward projective tangent and normalized curvature tracking, returning the small fraction of near-tangency subintervals to $Y$ after a chosen delayed pushforward $F^t$ ($t \in [0, 12]$). A positive weight vector certified strictly under `FE_UPWARD` directed rounding (maximum ratio `rho_hi` = `0x1.fe2eefbab62bdp-1` $\le 0.996451846640 < 1$) closes a strong induction on $n$. No external theorems from dynamical systems or ergodic theory are invoked, and no external data files are used.

## Files

- `PROOF.md` — complete self-contained proof, computational interface, certified summary table, and relation to earlier work.
- `iv.hpp` — IEEE-754 binary64 directed-rounding (`FE_UPWARD`) interval arithmetic header (exact-dyadic literals, opaque register barriers, verified `sqrt`, `atanh`-based `log`, Taylor `exp`).
- `verify_henon.cpp` — standalone C++17 verifier building $\mathcal{U}$ and the $(Y, G)$ transition system from scratch and certifying all Collatz–Wielandt inequalities in `FE_UPWARD`.
- `crosscheck.py` — mandatory Python stdlib exact-`Fraction`/exact-integer checker (trapping, $1/64$ exterior pruning, `cert.txt`, `state.bin`, exact replay of $F^{67}(S) \subset \mathcal{U}$ and $F(\mathcal{U}) \subset \mathcal{U}$) plus optional `python-flint` (`arb` endpoint-pair) and `mpmath` cross-checks.
- `verify.py` — end-to-end driver compiling `verify_henon.cpp`, auditing `nm -u`, running `verify_henon` and `crosscheck.py`, and printing `VERIFIED` or `NOT VERIFIED`.
- `check_output.txt` — verbatim stdout of the official run on the final files.
- `README.md` — this file.
- `log.md` — dated UTC work log, including failed and superseded attempts.

## How to run

Requirements: Python 3.10+ (standard library only for all proof-critical checks), a C++17 compiler supporting IEEE-754 binary64 and `-frounding-math` (tested with `g++` 15.2.0 on x86_64 Linux), and `nm` (optional, used when present for the symbol audit). Optional cross-checks use `python-flint` (tested 0.9.0) and `mpmath` (tested 1.3.0).

```bash
python3 -I -B -O verify.py --threads 2
```

To skip the optional `python-flint`/`mpmath` cross-checks, pass `--skip-optional`. To test a different rational target, pass `--U NUM DEN`. To run the standalone cross-checker on saved outputs (`--save-cert`, `--save-state`), run:

```bash
python3 -I -B -O crosscheck.py --cert cert.txt --state state.bin --stdlib-only
```

In the recorded run (`check_output.txt`, Python 3.13.18, `g++` 15.2.0, 2 threads), `verify.py` finished in 514.92 s reported (8:35.73 wall, 1,358,248 KB peak RSS) and exited 0 with `VERIFIED`.

## Sources

- M. Hénon, *A two-dimensional mapping with a strange attractor*, Commun. Math. Phys. 50 (1976), 69–77.
- P. Berger et al., *Hénon maps: a list of open problems*, arXiv:2312.03907v1 (2023), §7.2.1 (Y. Ishii), Question 29 (quoting Newhouse–Berz–Grote–Makino 2008, Bedford–Lyubich–Smillie 1993, and Yomdin 1991; those primary papers were not opened).
- M. Anikushin and A. Romanov, arXiv:2503.11150v1 (2025) (abstract/metadata only).
- Y. Shmalo, Zenodo preprints doi:10.5281/zenodo.25089522 (2026-12-11) and doi:10.5281/zenodo.25157681 (2026-12-13) (abstracts/metadata only).
- Z. He, Zenodo preprint doi:10.5281/zenodo.25143854 (2026-12-13) (DataCite abstract/metadata only).
- D. Titov, Physics Commons issue #5087 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5087).
- R. Li, Physics Commons issue #5151 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5151).
- Physics Commons problem listing PC-90592, issue #4164 (https://github.com/OpenRSI-Foundation/physics-commons/issues/4164).
