# PC-90753: Anchored Toom Interface — Partial Result (Milestone 1 Proved)

This package presents a rigorous partial result for PC-90753 (`OpenRSI-Foundation/physics-commons` issue #5787), *The anchored Toom interface: prove or disprove the parameter-free GOE Tracy–Widom law for its stationary height*.

## Result and Scope

**Milestone 1 is proved** in a strengthened, polynomial-rate form for every $\lambda \in (0, 1)$, together with three companion theorems. **The fixed-$\lambda$ Task (Milestone 3), Milestone 2 ($n^{2/3 \pm \varepsilon}$ variance), and Milestone 4 (Airy$_1$ finite-dimensional distributions) remain open.**

- **Theorem 1 (Exact Burke property).** For all $\lambda > 0$, $p \in (0, 1)$, and $n \ge 1$, the Toom chain on $\{1, \dots, n\}$ driven at the left boundary by independent Poisson streams of rates $\alpha = \lambda p/(1-p)$ and $\beta = (1-p)/p$ has unique stationary law $\mathrm{Ber}_p^{\otimes n}$, outputs independent Poisson streams of the same rates, and satisfies independence of $\eta(t)$ from the output history on $[0, t]$. At $p = p_0(\lambda) = (1+\sqrt{\lambda})^{-1}$, $\mathrm{Var}(J_n(t)) = 8\sqrt{\lambda}\,t = \tilde{A}(\lambda) t$ for all $t \ge 0$.
- **Theorem 2 (Concentration and sublinear variance; solves Milestone 1).** For every $\lambda \in (0, 1)$ and $K \ge 1$, $\nu_n^{(\lambda)}(|M_n - \mu_0(\lambda) n| > C(\lambda, K)\, n^{3/8}(\log n)^{7/8}) \le n^{-K}$ for all $n \ge 2$, yielding $\mathrm{Var}_{\nu_n^{(\lambda)}}(M_n) \le \mathbb{E}_{\nu_n^{(\lambda)}}[(M_n - \mu_0(\lambda) n)^2] \le C_\lambda\, n^{3/4}(\log n)^{7/4} = o(n)$ and $|\mathbb{E}_{\nu_n^{(\lambda)}}[M_n] - \mu_0(\lambda) n| \le C_\lambda\, n^{3/8}(\log n)^{7/8}$. At $\lambda = 1$, $\nu_n^{(1)}(|M_n| > C_{\mathrm{sym}}(K)\, n^{1/4}(\log n)^{5/2}) \le n^{-K}$ and $\mathrm{Var}_{\nu_n^{(1)}}(M_n) \le C_{\mathrm{sym}}'\, n^{1/2}(\log n)^5$.
- **Theorem 3 (Uniform Dirichlet-form bound and variance lower bounds).** For every $\lambda \in (0, 1]$ and $n \ge 1$, the nearest-neighbor exchange Dirichlet energy of $\sqrt{d\nu_n^{(\lambda)} / d\mathrm{Ber}_{p_0}^{\otimes n}}$ is at most $4\sqrt{\lambda}/(1+\lambda) \le 2$. Combined with [2, Theorem 1.2], this gives $\mathrm{Var}_{\nu_n^{(\lambda)}}(M_n) \to \infty$ and, for every $A_0 > 0$, $\mathrm{Var}_{\nu_k^{(\lambda)}}(M_k) \ge A_0 N^{1/3}$ for a fraction $1 - o(1)$ of $k \in \{1, \dots, N\}$ as $N \to \infty$ (hence $N^{-4/3}\sum_{k=1}^N \mathrm{Var}_{\nu_k^{(\lambda)}}(M_k) \to \infty$).
- **Theorem 4 (Low-$\lambda$ reflected GOE limit and sign discrepancy).** Whenever $\lambda_m \to 0^+$ with $L_m := n_m\sqrt{\lambda_m} \to \infty$ and $L_m^{7/2}\lambda_m^{1/4}\log(1/\lambda_m) \to 0$ (e.g., $n_m \le \lambda_m^{-9/16}$), $\nu_{n_m}^{(\lambda_m)}(M_{n_m} - \mu_0(\lambda_m) n_m \le s (\tilde{\Gamma}(\lambda_m) n_m)^{1/3}) \to 1 - F_1(-2s)$ for every $s \in \mathbb{R}$, and $F_1(0) > e^{-1/5} > 4/5 > 1/5 > 1 - F_1(0)$. This confirms the scale $(\tilde{\Gamma}(\lambda) n)^{1/3}$ and the factor of $2$ in the low-$\lambda$ regime, with the opposite sign from the Task's $F_1(2s)$; Section 6.2 identifies the corresponding algebraic sign reversals in [1, Eqs. (17), (26)–(28)] and the bit-encoding convention in [1, Section 5, p. 11]. Because $\lambda_m \to 0^+$, Theorem 4 does not by itself disprove the Task at a fixed $\lambda \in (0, 1)$.

## Method

All proofs are analytical and operate on finite-state continuous-time Markov chains; none of Theorems 1–4 relies on computer-assisted computation. A finite-dimensional tensor-product induction on the tilted generator gives Theorem 1, allowing a finite-window embedding that avoids infinite-volume non-Feller issues. Writing Toom height updates as monotone min–max maps and conditioning the independent boundary random walk to stay nonnegative (or nonpositive) on $[-4n/(1+\lambda), 0]$ (probability at least $(8n+4)^{-1}$ by the reflection principle) reduces anchored tails of $M_n - \mu_0 n$ to stationary characteristic-current tails (Proposition 3.3). Smoothing with a tent kernel, expanding truncated run products by first and last centered indices, and applying a self-contained dyadic swap–Feynman–Kac estimate together with residue-class Bernstein bounds gives Theorem 2 (without invoking a spectral gap or log-Sobolev inequality). Theorem 3 combines a relative-entropy-production identity against the boundary-driven generator with a bipartite swap operator and [2, Theorem 1.2]. Theorem 4 couples the $-1$ spins to patience sorting on a unit-rate Poisson triangle, maps the longest increasing chain to half the longest decreasing subsequence of a uniform fixed-point-free involution, and applies [3, Theorem 3.1, Eq. (3.7)] and [4, Eqs. (12), (16), (33), (36)].

## Files

- `PROOF.md` — complete statements, proofs, sign-error remark, relation to earlier work, and references.
- `README.md` — this overview.
- `log.md` — dated (UTC) work log, opened sources with SHA-256 digests, failed attempts, and verification record.
- `verify.py` — deterministic standalone verification script checking symbolic/exact-arithmetic identities and constants, small-$n$ matrix identities, and the non-proof numerical illustrations in Section 6.2 (takes no CLI arguments; exits `2` on extra arguments; prints `VERIFIED` on success).
- `check_output.txt` — exact stdout of `verify.py`.

## How to Run

Requires Python 3 with `numpy`, `scipy`, and `sympy` (tested with Python 3.13.18, `numpy` 2.5.5, `scipy` 1.18.1, `sympy` 1.14.0). From the directory containing `verify.py` (replacing `python` with the path to a Python interpreter that has those packages installed):

```sh
env -i PATH=/usr/bin:/bin python -I -B -W error verify.py
```

The script forces single-threaded BLAS before importing `numpy`, produces identical stdout under `-O`, writes nothing to stderr on success, and matches `check_output.txt` byte-for-byte. Passing an extra argument (for example `verify.py --extra`) exits with status `2`.

## Sources Cited in `PROOF.md`

1. G. T. Barkema, P. L. Ferrari, J. L. Lebowitz, and H. Spohn, *KPZ universality class and the anchored Toom interface*, arXiv:1405.7837v2 (2014); Phys. Rev. E **90**, 042116 (2014), doi:10.1103/PhysRevE.90.042116.
2. N. Crawford, W. De Roeck, and G. Kozma, *The Toom interface via coupling*, arXiv:1501.04746v3 (2018); published by N. Crawford and G. Kozma, J. Stat. Phys. **179**, 408–447 (2020), doi:10.1007/s10955-020-02529-9.
3. J. Baik and E. M. Rains, *The asymptotics of monotone subsequences of involutions*, Duke Math. J. **109** (2001), no. 2, 205–281, doi:10.1215/S0012-7094-01-10921-6; arXiv:math/9905084v4 (2001).
4. P. L. Ferrari and H. Spohn, *A determinantal formula for the GOE Tracy–Widom distribution*, J. Phys. A: Math. Gen. **38** (2005), L557–L561, doi:10.1088/0305-4470/38/33/L02; arXiv:math-ph/0505012v2 (2005).
