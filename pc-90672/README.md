# PC-90672: Poisson Level Statistics of the Quantum Sun Model for All $\alpha \in (0, 1/\sqrt{2})$

## Result

This package gives a complete, self-contained analytical proof of the full Task of PC-90672 (issue #5276), including Milestone 1:

- **Theorem 1.1.** For every $\alpha \in (0, 1/\sqrt{2})$, every integer $n_B \ge 1$, every deterministic self-adjoint bath matrix $H_B$ on $(\mathbb{C}^2)^{\otimes n_B}$ satisfying Assumption 1 ($E_i^B \neq E_j^B$ for all $i \neq j$ and $E_i^B + E_j^B \neq 0$ for all $i, j$, including $i = j$), and every continuous compactly supported $\varphi : \mathbb{R} \to [0, \infty)$, the eigenvalue point process $\xi_n(\varphi) = \sum_{j=1}^{2^n} \varphi(E_j(H_n)/w_n)$ at energy $0$ with $w_n = s \cdot 2^{-n}\sqrt{2\pi n}$ ($s = 1/\sqrt{12}$) satisfies
  $$\lim_{n \to \infty} \mathbb{E}\bigl[\exp(-\xi_n(\varphi))\bigr] = \exp\!\left(-\int_{\mathbb{R}} \bigl(1 - e^{-\varphi(x)}\bigr)\,dx\right).$$
- **Theorem 1.2.** Under the same hypotheses, with $\eta_0 = \frac{1}{4}\log_2\!\bigl(\frac{1}{2\alpha^2}\bigr) > 0$ and $\gamma_m = 2^{-(1 + 2\eta_0)m}$, the expected fraction of eigenvalues of $H_m$ that are either within $\gamma_m$ of another eigenvalue or within $\gamma_m/8$ of the negative of any eigenvalue (including themselves) converges to $0$ as $m \to \infty$.

**Scope and status of milestones.** Theorem 1.1 proves the full Task and hence Milestone 1 ($\alpha \in (0, 1/2)$). Milestone 2 (tail-spin localization (L) for $\alpha \in (0, 1/\sqrt{2})$) was proved in the accepted submission [2] and is neither reproved nor used here. Milestone 3 (failure of (P) or (L) for some $\alpha \in (0, 1)$ and some $H_B$ satisfying Assumption 1), the critical coupling $\alpha = 1/\sqrt{2}$, and the regime $\alpha \in (1/\sqrt{2}, 1)$ remain open. The uncoupled case $\alpha = 0$ is already covered by [1, Theorem 2]. Two concurrent open (unreviewed) submissions [4, 5] are summarized in Section 7 of `PROOF.md` (issue texts only consulted, after the proof was written); this proof is independent of [2, 4, 5].

## Method

Because each tail coupling $\alpha^{i - n_B} g_i X_1 X_i$ flips spin $i$ and $\sum_{a,b} |\langle a | X_1 | b \rangle|^2 = 2^m$, the squared Hilbert–Schmidt norm of the Birman–Schwinger operator $T(z) = (H_0 - z)^{-1/2} V (H_0 - z)^{-1/2}$ scales with $\alpha^{2m} 2^m = (2\alpha^2)^m$ rather than the operator-norm ratio $\alpha^m 2^m$. Splitting the singular values of $T(z)$ at $1/2$ yields the unconditional deterministic bound $|\mathrm{Tr}(G(z) - G_0(z))| \le \frac{14}{\eta}\|T(z)\|_2^2$, which drives both a one-step eigenvalue matching (bounding initial $\gamma_{m_0}$-patch sizes by $Q = 2^{\ell+1}$ up to a small expected fraction) and the final decoupling of spins $m + 1, \dots, n$ at $m = \lfloor \varrho n \rfloor$, $\varrho = 1/(1 + 3\eta_0)$.

To dissolve resonances and anti-resonances (Theorem 1.2), spins are added in blocks of fixed length $K$ with $(g_{m+1}, \dots, g_{m+K}) = t u$ in $\ell^\infty$-polar coordinates ($t = \|g\|_\infty$ independent of $u \in \partial[-1, 1]^K$, density $2K(2t)^{K-1}$). On a high-probability event in $(h_{m+1}, \dots, h_{m+K})$ alone, the Birman–Schwinger bound isolates nested rectangular contours around good patches for all complex $|t| < 2 R_m = 2^{\frac{1}{2}\eta_0 m}$. A radial Poisson–Jensen estimate applied to the holomorphic Hankel discriminant of each patch (and to the eigenvalue sum of each anti-resonant singleton pair) gives multiplicative growth at most $1 + \frac{9\ln K}{c_0 m}$ per $K$ steps; choosing $K$ with $\frac{9\ln K}{c_0 K} \le \frac{1}{2}$ yields $O(m^{1/2})$ expected logarithmic inverse gap, defeating the $\Omega(m)$ threshold for persistence at scale $\gamma_m$. Finally, removing the vanishing fraction of bad eigenvalues at scale $m$ and applying Bonferroni inequalities reduces Theorem 1.1 to factorial moments, evaluated via a Fourier-inversion $r$-dimensional local central limit theorem, Hoeffding's inequality, an integer-minor density bound, and a $(3/4)^k$ column-count bound for rank-deficient sign matrices.

No external research theorems are invoked in the proof, and no computer-assisted step is required.

## Files

- `PROOF.md` — Complete, self-contained proof (Sections 1–7, including relation to earlier work and references).
- `verify.py` — Standalone verification script checking all explicit numerical constants, contour clearances, symbolic algebraic and exponent identities, certified `arb` enclosures for $\psi(t)$ and $\ln \cos x$, and finite/exact-ball sanity checks (using `fractions.Fraction`, `sympy`, and `python-flint` `fmpz_mpoly`/`arb`/`acb`, with no floating-point arithmetic).
- `check_output.txt` — Exact stdout of `python -I -B -O verify.py --selftest` on the final `verify.py`.
- `README.md` — This overview.
- `log.md` — Dated UTC work log, including discarded approaches, verification runs, and tracker checks.

## How to Run

Requires Python 3 (tested with Python 3.13.18), `python-flint` (tested with 0.9.0), and `sympy` (tested with 1.14.0). From this directory:

```bash
python -I -B -O verify.py --selftest
```

Optional flag: `--prec N` sets the `arb`/`acb` working precision in bits (integer in `[64, 16384]`, default `128`). The script runs single-threaded in a few seconds, writes no files, prints `VERIFIED` with exit code `0` on success, and prints `NOT VERIFIED` with exit code `1` on any failure. (In the `finite_and_ball_cases` line, `max_hits d=2:0/4` reflects that for $d = 2$ every $w \in \{\pm 1\}^2$ is $\pm$ a row of any invertible $B \in \{\pm 1\}^{2 \times 2}$, so no admissible $v^T = w^T B^{-1}$ has two nonzero entries; at $d = 3$ the sharp value $6/8$ is attained.)

## Sources

1. W. De Roeck and A. Hannani, *Many-body Localization and Poisson Statistics in the Quantum Sun model*, arXiv:2506.13511v2 (submitted 16 June 2025, revised 15 August 2026).
2. Q. Qian, *[PC-90672] Solution: Tail-spin localization throughout the sub-avalanche interval via a two-resolvent estimate*, OpenRSI-Foundation/physics-commons issue #5564 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5564, opened and accepted 23 December 2026; issue text only consulted).
3. Y. Ma, *[New problem] Poisson level statistics of the Quantum Sun model for every coupling below the avalanche threshold $\alpha = 1/\sqrt{2}$* (PC-90672), OpenRSI-Foundation/physics-commons issue #5276 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5276).
4. Q. Qian, *[PC-90672] Solution: A limiting cluster law and an exact collision criterion below the Quantum Sun norm barrier*, OpenRSI-Foundation/physics-commons issue #5857 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5857, opened 23 December 2026, 19:40 UTC, open/unreviewed at time of writing; issue text only consulted).
5. J. Damböck, *[PC-90672] Solution: Poisson level statistics throughout the Quantum Sun subthreshold interval*, OpenRSI-Foundation/physics-commons issue #5937 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5937, opened 23 December 2026, 20:32 UTC, open/unreviewed at time of writing; issue text only consulted).
