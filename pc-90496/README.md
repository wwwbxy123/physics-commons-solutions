# PC-90496: Failure of the local Demuth–Hansmann–Katriel Lieb–Thirring bound for $0 < \gamma < 1/2$

## Result

This package answers Physics Commons problem PC-90496 (Question 1 of Cuenin and Frank [1, Section 1.2], proposed in [8]) in the negative across all dimensions $d \ge 2$, all $\gamma \in (0, 1/2)$, and all $\sigma \in \mathbb{R}$ (in particular all $\sigma > d/2$).

- **Theorem 1.1.** For every integer $d \ge 2$ and every $\varepsilon > 0$, there exist $\mu \in (0, 1/4]$, $C \in (0, \infty)$, and a Borel-measurable potential $V : \mathbb{R}^d \to \mathbb{C}$ with $0 < \|V\|_{L^\infty(\mathbb{R}^d)} < \infty$ and $|V(x)| \le C(1 + |x|)^{-2}$ for all $x \in \mathbb{R}^d$ (hence $V \in L^p(\mathbb{R}^d)$ for every $p \in (d/2, \infty]$) such that every strictly negative number $E_j := -\frac{\mu^2}{16} j^{-2(1 + \varepsilon)}$ ($j \ge 1$) is a discrete eigenvalue of $H_V = -\Delta + V$, with a nonzero eigenfunction $\psi_j \in H^2(\mathbb{R}^d) \cap \operatorname{dom}(H_V)$.
- **Corollary 1.2.** For every integer $d \ge 2$, $\gamma \in (0, 1/2)$, and $\sigma \in \mathbb{R}$:
  1. There exists a nonzero $V \in \bigcap_{p \in (d/2, \infty]} L^p(\mathbb{R}^d)$ such that $\sum_j |E_j(H_V)|^{-\sigma}\,\delta(E_j(H_V))^{\gamma + \sigma} \ge \sum_{E \in \sigma_d(H_V) \cap (-\infty, 0)} |E|^\gamma = +\infty$ (and the semiclassical inequality fails at every $\hbar > 0$ for $-\hbar^2 \Delta + V_\hbar$ with $V_\hbar(x) := V(x/\hbar)$). Moreover, for every $\alpha \in (0, 1/2)$, $\beta \in \mathbb{R}$, $p \in (d/2, \infty]$, and finite-valued $F : [0, \infty) \to [0, \infty)$, the bound $\sum_j |E_j(H_V)|^\alpha (\delta(E_j(H_V))/|E_j(H_V)|)^\beta \le F(\|V\|_{L^p(\mathbb{R}^d)})$ fails on $\bigcap_{q \in (d/2, \infty]} L^q(\mathbb{R}^d)$.
  2. There exists a sequence of nonzero potentials $V_n \in C_c^\infty(\mathbb{R}^d; \mathbb{C})$ with $\sup_{n \ge 1} \|V_n\|_{L^{\gamma + d/2}(\mathbb{R}^d)} < \infty$ whose ratio $\bigl(\sum_j |E_j(H_{V_n})|^{-\sigma}\,\delta(E_j(H_{V_n}))^{\gamma + \sigma}\bigr) / \int_{\mathbb{R}^d} |V_n(x)|^{\gamma + d/2}\,dx$ tends to $+\infty$ as $n \to \infty$.

**Scope.** For $1/2 < \gamma < 1$, all $d \ge 1$, and all $\sigma > d/2$, the bound was proved by Denis Titov in accepted submission #4379 [7] (not reproved here); the present result shows that the threshold $\gamma = 1/2$ is sharp in every dimension $d \ge 2$. The single borderline exponent $\gamma = 1/2$ (with $\sigma > d/2$) remains open for all $d \ge 1$. In $d = 1$, exponents $\gamma < 1/2$ lie outside the admissible range of Question 1.

## Method

We set $V(x) = V_0(|x|) + V_-(x) + V_+(x)$, where the real radial background $V_0(r) = -V_* \mathbf{1}_{[0, 1]}(r) - \frac{d^2 - 1}{4} r^{-2} \mathbf{1}_{(1, \infty)}(r)$ cancels the $\ell = 1$ centrifugal barrier on $(1, \infty)$ and tunes the two degenerate $\ell = 1$, $m = \pm 1$ channels to a zero-energy resonance while keeping every odd $\ell \ge 3$ channel strictly positive with exterior Bessel index $\nu_\ell \ge \sqrt{33}/2 > 5/2$. The complex perturbations $V_-(x) = \mu^{1/2} \mathbf{1}_{(1/2, 3/4)}(r) (\omega_1 - i \omega_2)^2$ and $V_+(x) = w(r) (\omega_1 + i \omega_2)^2$ (with $w(r) = 2\mu^{5/2} h(2(\mu r - 1)) \mathbf{1}_{[1/\mu, \infty)}(r)$) couple the two channels unidirectionally, balancing the $2 \times 2$ secular determinant at order $\mu^2$ while keeping both perturbation norms at order $\mu^{1/2}$. Using a Blaschke product for $q_j = i \tau_j$ ($\tau_j = \frac{1}{4} j^{-(1 + \varepsilon)}$) damped by $\exp(-(-i z)^{-\beta})$ and a Cauchy–Pompeiu cutoff, we lift holomorphic functions on $D(0, 2)$ and all Krein-matched radial Green's functions (via an explicit Laplace representation of the free Bessel Green's function for $\nu \ge 5/2$) into the weighted Beurling convolution algebra $\mathcal{A}_3 = L^1([0, \infty), (1 + t)^3\,dt)$. A tame convolution estimate makes the full multi-channel Neumann series and fixed-point map for $h \in \mathcal{A}_3$ a strict contraction for small $\mu > 0$ with $|w(r)| \le C(1 + r)^{-3}$, and evaluating the Laplace transform at each $q_j$ yields a nonzero eigenfunction $\psi_j \in H^2(\mathbb{R}^d)$ at $E_j = -(\mu \tau_j)^2$. Truncation and mollification of $V$, together with Riesz-projection stability, give the $C_c^\infty$ sequence in Corollary 1.2(2).

The proof is purely analytic and does not depend on any computer-assisted step. The only external theorem invoked is the discreteness of $\sigma(H_V) \setminus [0, \infty)$ for $V \in L^{\gamma + d/2}(\mathbb{R}^d)$ ([2, Lemma 4.2, Lemma B.1, Proposition B.2]), alongside standard textbook analysis.

## Files

- `PROOF.md` — Complete self-contained proof of Theorem 1.1 and Corollary 1.2 (Lemmas 2.1–6.2), statement of how computation enters, relation to earlier work, and references.
- `verify.py` — Independent verification script using exact symbolic arithmetic (`sympy`) and certified ball arithmetic (`python-flint`, `arb`/`acb`), with no floating-point literals, no `assert` statements, and no file I/O. Checks the algebraic identities, signs, ODE and recurrence formulas, Krein matching, fixed-point determinant equivalence, explicit elementary inequalities, and certified sample evaluations for Lemmas 3.1, 3.2, 4.1, and 5.1.
- `check_output.txt` — Exact stdout of `python -I -B -O verify.py` (default `--prec 200`): `145 passed, 0 failed`, ending in `VERIFIED` (recorded with Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0; `elapsed=45.573 s`, wall time `52.93 s`, peak RSS `93692 KB`, empty Python stderr).
- `README.md` — This file.
- `log.md` — Dated UTC work log, including abandoned approaches, fixes, and verification runs.

## How to run

Requires Python 3 with `sympy` and `python-flint` (tested with Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0). From this directory:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B -O verify.py
```

An optional `--prec N` flag sets the `python-flint` working precision in bits, where `N` is a decimal integer in `[128, 1024]` without leading zeros (default `200`). The script exits with status `0` and prints `VERIFIED` on the final line if all 145 checks pass, status `1` and `NOT VERIFIED` on any check failure, and status `2` on invalid command-line arguments.

## Sources

All eight sources were opened directly (earlier works mentioned in `PROOF.md` Section 8 are cited only as recalled in [1], [2], [3], and [5]).

- [1] J.-C. Cuenin and R. L. Frank, *Open problem: Violation of locality for Schrödinger operators with complex potentials*, arXiv:2409.11285v1 (2024).
- [2] R. L. Frank, *Eigenvalue bounds for Schrödinger operators with complex potentials. III*, arXiv:1510.03411v1 (2015); published in *Trans. Amer. Math. Soc.* **370**(1), 219–240 (2018) (journal citation as listed in [1]).
- [3] S. Bögli and S. Petpradittha, *Optimal Lieb–Thirring type inequalities for Schrödinger and Jacobi operators with complex potentials*, arXiv:2510.02288v1 (2025) (Sections 1 and 2.1 consulted).
- [4] S. Bögli and S. Petpradittha, *On the discrete spectrum of non-selfadjoint operators: a counterexample*, arXiv:2602.02359v4 (2026).
- [5] R. L. Frank, A. Laptev, and O. Safronov, *On the number of eigenvalues of Schrödinger operators with complex potentials*, arXiv:1601.03122v1 (2016) (Sections 1 and 2 consulted).
- [6] L. Golinskii and A. Stepanenko, *Lieb–Thirring and Jensen sums for non-self-adjoint Schrödinger operators on the half-line*, arXiv:2111.09629v3 (2022) (Introduction and Section 2.2 consulted).
- [7] D. Titov, *A sector estimate for complex Schrödinger operators below moment one*, Physics Commons issue #4379 (accepted 2026-12-22), `https://github.com/DTitovAI/physics-commons-research/blob/ec6c7fef6b0d228b73da1733e0bd97c103b67e9e/pc-90496-sector-moments/proof.md`.
- [8] Physics Commons proposal issue #3732 (PC-90496), *Does the local Demuth–Hansmann–Katriel Lieb–Thirring bound hold for complex potentials when 0 < gamma < 1?*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/3732`.
