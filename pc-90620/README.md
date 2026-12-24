# PC-90620: Positive Metric Entropy and the $\log(\pi k)$ Asymptotic for the Chirikov Standard Map at $k \ge 10^{200}$

**Claim type:** `partial result` (for `OpenRSI-Foundation/physics-commons#4996`, PC-90620).

## Result

For the Chirikov standard map $f_k(x, y) = (x + y + k\sin(2\pi x),\, y + k\sin(2\pi x)) \pmod{\mathbb{Z}^2}$ on $\mathbb{T}^2 = \mathbb{R}^2/\mathbb{Z}^2$ with normalized Lebesgue measure $m$, $K = 2\pi k$, $M = K + 4$, and Kolmogorov–Sinai metric entropy $h_m(f_k)$ in natural logarithms, `PROOF.md` establishes unconditionally:

- **Theorem 1.1.** For every real $k \ge 4/\pi$, $h_m(f_k) \le \log(\pi k) + 1/k$. For every real $k \ge k_0 = 10^{200}$,

  $$
  \log(\pi k) - 10^{20} k^{-1/2} \log k \le h_m(f_k) \le \log(\pi k) + \frac{1}{k}.
  $$

  In particular, $|h_m(f_k) - \log(\pi k)| < 10^{-77}$, $h_m(f_k) < \log M$, and $h_m(f_k) > \log M - \log 2 - 10^{-76} > \log M - 7/10 > 460 > 0$ for all $k \ge 10^{200}$, giving $h_m(f_k) = \log(\pi k) + O(k^{-1/2}\log k)$ as $k \to \infty$.
- **Corollary 1.2.** For every real $k \ge 10^{200}$ and every $c \in [0, 499/500)$,

  $$
  m\{z : \lambda_+(z) \le c \log M\} \le \frac{4 \cdot 10^{19}\, k^{-1/2}}{499/500 - c},
  $$

  so $m\{z : \lambda_+(z) = 0\} \le 5 \cdot 10^{19}\, k^{-1/2} < 10^{-80}$ and $m\{z : \lambda_+(z) \ge \frac{1}{2}\log M\} \ge 1 - 10^{-80}$. For every $c \in (0, 1)$, $m\{z : \lambda_+(z) < c \log M\} < (\log 2 + 10^{-76}) / ((1 - c)\log M) < (7/10) / ((1 - c)\log M)$.

This lowers the previously reported explicit threshold in the unrefereed preprint [2] from $\exp(2^{50000})$ to $10^{200}$, replaces the entropy deficit $2^{430}$ below $\log M$ by the sharp asymptotic $\log(\pi k) + O(k^{-1/2}\log k)$ (deficit below $\log M$ less than $\log 2 + 10^{-76} < 7/10$), and strengthens the small-exponent area bound from $O(1/\log k)$ to $O(k^{-1/2})$ for $c < 499/500$.

**What remains open.** The full PC-90620 task—proving $h_m(f_k) > 0$ for all $k \ge k_0$ with an explicit rational $k_0 \in (0, 10^6]$, or at a single named parameter $k \in (0, 10^6]$—and Milestones 1–4 remain open.

## Method

The proof is self-contained apart from the published paper [1] (Oseledets–Millionshchikov regularity, forward-regularity adjointness, and Pesin's entropy formula); no unrefereed preprint is used logically. Building on the three-part strategy of [2, 3] (cancellation scarcity, fast-bridge decoupling, and multiscale shortfall bootstrap; see also [4] for the perturbed-map context discussed in `PROOF.md`), it introduces three modifications:

1. A block-averaged additive clock $W(a, b)$ over blocks of length $m_0 = 2^{14}$ with slack $\epsilon = 1/500$, combined with a $C^1$-curve negative-moment induction, giving mean shortfall $e_n \le 4 \cdot 10^7 K^{-1/2} + 5n/K$ instead of $\Omega(1/\log M)$ and turning the bootstrap threshold from exponential in the balance constants into polynomial in them while capturing the exact $\log(\pi k)$ constant.
2. Sharpened bridge and cancellation estimates: prefix-growth exponent $2c_{\mathrm{pre}} - 1 = 7/10$, a greedy covering lemma on $\mathbb{T}$ with factor $1$, greedy matching of running records with tolerance $11/20$, a refined fourth-derivative bound $L_j^2 |D^4 R_j| \le 10^9 M^{-53/20}$, and a self-contained ODE–Rolle–Lagrange sublevel estimate for solutions of $\prod_{j=1}^r (D^2 + \omega_j^2) F = 0$.
3. A direct multiscale balance across scales without finite-tree approximation, using a smooth two-sided potential $q_j(x) = \chi(h(x - s_j, x))\chi(h(x, x + s_j))$ and a stationary middle-speed flux $\tau_j$ to charge long slow cores against dyadic drops and short slow cores against cancellations via wing truncation.

## Files

- `PROOF.md` — complete proof of Theorem 1.1 and Corollary 1.2, master table of constants, relation to earlier work, and description of how computation enters.
- `verify.py` — deterministic, single-threaded verification script checking all 25 groups of algebraic identities, combinatorial sums, and numerical inequalities using only exact integer/rational arithmetic (`fractions.Fraction`), `sympy`, and certified 512-bit ball arithmetic (`python-flint` `arb`), with no floating-point arithmetic.
- `check_output.txt` — exact stdout captured from running `verify.py` (25 passed, 0 failed, ending with `VERIFIED`).
- `README.md` — this overview.
- `log.md` — dated UTC work log recording prior-art checks, inspected sources with SHA-256 digests and portions read, failed attempts and corrections, and verification runs.

## How to run

Requires Python 3.13 (tested with Python 3.13.18), `python-flint` 0.9.0, and `sympy` 1.14.0. Run in an isolated, single-threaded environment (completes in a few seconds):

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error verify.py
```

The script accepts no command-line arguments (passing any extra argument exits with status 2, empty stdout, and a usage line on stderr), produces identical output under `-O`, and prints `VERIFIED` on success (exit status 0) or `NOT VERIFIED` on failure (exit status 1).

## Sources

1. Ya. B. Pesin, "Characteristic Lyapunov exponents and smooth ergodic theory," *Russian Mathematical Surveys* 32 (1977), no. 4, 55–114, DOI: `10.1070/RM1977v032n04ABEH001639`. (Published; sole logical citation, used in Proposition 2.2.)
2. S. Slijepčević, "Positivity of metric entropy of the standard map at large parameters," `arXiv:2611.09361v1` [math.DS], 6 November 2026, https://arxiv.org/abs/2611.09361. (Unrefereed preprint; cited strictly for context and methodological attribution, not used logically.)
3. OpenAI, "Positive Metric Entropy for the Standard Map at Large Parameters," OpenAI Math Release preprint, 23 September 2026, https://github.com/openai/math/blob/main/preprints/Positive-Metric-Entropy-for-the-Standard-Map-at-Large-Parameters-September-23-2026/paper.pdf. (Unrefereed preprint; cited strictly for context and methodological attribution, not used logically.)
4. P. Berger and D. Turaev, "On Herman's positive entropy conjecture," *Advances in Mathematics* 349 (2019), 1234–1288, DOI: `10.1016/j.aim.2019.04.002`; preprint `arXiv:1704.02473v2` [math.DS], https://arxiv.org/abs/1704.02473. (Cited strictly for historical context, not used logically; only the `arXiv:1704.02473v2` PDF was opened, not the journal copy.)
