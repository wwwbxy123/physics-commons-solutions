# PC-12662: Harmonic-map mass bound for rotating black holes at fixed separations

- **Problem:** PC-12662 (`PC-012662`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-12662
- **Claim:** `full solution` (whole problem for the variational functional $F$ and its infimum $G$ at all $N \ge 2$ and all nonzero individual spins $J_i \in \mathbb{R} \setminus \{0\}$; see scope and limitations below)
- **Official checker:** none (`no checking program for this problem`)

## Result summary

Let $N \ge 2$, let $J_1, \dots, J_N \in \mathbb{R} \setminus \{0\}$ with $J = \sum_{i=1}^N J_i$ and $S = \sum_{i=1}^N |J_i|$, and let $z_1 < \dots < z_N$ be ordered puncture heights on the symmetry axis with gaps $L_j = z_j - z_{j-1}$ ($2 \le j \le N$) and total span $d = z_N - z_1$. Let $F(J_1, \dots, J_N; z_1, \dots, z_N) = E(\Phi_{\mathbf{z}})/(8\pi)$ be the Chruściel–Li–Weinstein / Khuri–Weinstein renormalized energy of the unique singular harmonic map $\Phi_{\mathbf{z}} : \mathbb{R}^3 \setminus \Gamma \to (\mathbb{H}^2, du^2 + e^{4u}\,dv^2)$ with extreme-Kerr-type puncture singularities and twist-potential jumps $c_{i+1} - c_i = 4 J_i$. Using only refereed publications (plus standard textbook elliptic PDE results from Gilbarg–Trudinger [GT01]; no unrefereed preprints are used as premises), `proof.md` proves:

1. **Theorem 1.1 (Sharp infimum and collision limit).** For every ordered configuration, $F > \sqrt{|J|}$. The function $F$ depends only on $(L_2, \dots, L_N)$, is locally Lipschitz, and is strictly increasing in each gap $L_j$ (for all $J \in \mathbb{R}$, including $J = 0$), with $\partial F / \partial L_j = -\mathfrak{b}_j / 4 > 0$ at every point of differentiability (hence Lebesgue almost everywhere), where $\mathfrak{b}_j < 0$ is the logarithmic angle defect on the bounded axis rod $\Gamma_j$. Moreover, $\lim_{d \to 0^+} F = \sqrt{|J|}$ uniformly over all relative gap ratios. Consequently, $G(J_1, \dots, J_N) = \inf F = \sqrt{|J|}$ (over both ordered and all pairwise distinct unordered puncture positions), and the infimum is never attained. In particular, for the basic test case $N = 2$, $J_2 = -J_1 \ne 0$, $G(J_1, -J_1) = 0$: no positive multiple of $\sqrt{|J_1|}$ bounds $F$ from below uniformly in $d$.
2. **Theorem 1.2 (Explicit gap-ratio-independent collision upper bounds).**
   - For $J \ne 0$ and $0 < d \le \sqrt{|J|}$: $F \le \sqrt{|J|} + d\bigl(\frac{25}{64} N + 5 + \frac{37}{24}(\ln\frac{32 S}{|J|})^2\bigr)$.
   - For $J = 0$ and $0 < d \le e^{-4}\sqrt{S}$: $F \le d\bigl(\ln\frac{\sqrt{S}}{d} + \ln\ln\frac{\sqrt{S}}{d} + 17\bigr) + \frac{5 N d^2}{\sqrt{S}}$, with sharp leading coefficient $1$.
3. **Theorem 1.3 (Exact $N = 2$ counterrotating formula, $J_2 = -J_1 \ne 0$).** With the unique $P \in (0, 1)$ solving $P^4(1 + P)/(1 - P) = 16 J_1^2 / d^4$, the explicit counterrotating Kinnersley–Chitre map (with $D > 0$ off the punctures and $W \ge 64 P^4(1 + P)^2 > 0$ on $[1, \infty) \times [-1, 1]$) equals $\Phi_{\mathbf{z}}$ and gives $F(J_1, -J_1; z_1, z_2) = d\bigl(P - \frac{1}{4}\ln(1 - P^2)\bigr)$, smooth, strictly increasing, and strictly concave in $d$, with $d\ln(e\sqrt{2|J_1|}/d) < F < \min\{2\sqrt{|J_1|},\, d\ln(e\sqrt{2|J_1|}/d) + d^5/(32 J_1^2)\}$ for all $d > 0$, plus small-$d$ and large-$d$ series.
4. **Theorem 1.4 (Exact $N = 2$ corotating formula, $J_2 = J_1 \ne 0$; computer-assisted positivity and monotonicity).** Parameterized by $s \in (0, 1/\sqrt{2})$ on the branch $p = -s$, $q = \sqrt{1 - s^2}$, $\beta = -T/s$ of Manko–Ruiz (2011), $s \mapsto d(s)$ is a smooth strictly decreasing bijection onto $(0, \infty)$, the map has $D_{\mathrm{co}} > 0$ off the punctures and $W_{\mathrm{co}} > 0$ on $[1, \infty) \times [-1, 1]$, equals $\Phi_{\mathbf{z}}$, and gives $F(J_1, J_1; z_1, z_2) = 2\sqrt{|J_1|}/\sqrt{\delta_S(s)} + \frac{d}{4}\ln\bigl((T^2 - s^4)/(T^2 - s^2 q^2)\bigr)$, smooth, strictly increasing, and strictly concave in $d$, with $\sqrt{2|J_1|} < F < \min\bigl\{2\sqrt{|J_1|},\, \sqrt{2|J_1|} + \frac{d}{4}\ln\frac{3 + 2\sqrt{2}}{2}\bigr\}$ for all $d > 0$ (limiting slope $\approx 0.2673999984$), plus small-$d$ and large-$d$ series.

## Scope and limitations

- Every individual spin is nonzero ($J_i \ne 0$), matching the problem statement; the total spin $J$ may vanish.
- Theorem 1.1 determines $G = \inf F$, not $\inf m$ over regular (strut-free) or vacuum initial data; no sequence of regular or vacuum initial data realizing $\sqrt{|J|}$ is constructed, and the background inequality $m \ge F$ is cited from [CLW08] and [KW16] rather than re-proved.
- Closed-form formulas for $F$ at fixed positions are proved only for $N = 2$ with $J_2 = \pm J_1$, not for unequal $|J_1| \ne |J_2|$ or $N \ge 3$. In Theorem 1.4, only the branch $-1/\sqrt{2} < p < 0$, $q > 0$ is used (the companion branch $0 < p < 1/\sqrt{2}$, $q < 0$ is excluded).
- For general $N \ge 2$, Theorem 1.1(2) proves local Lipschitz continuity and almost-everywhere differentiability of $F$, not $C^1$ regularity (though $F$ is $C^\infty$ in Theorems 1.3 and 1.4).
- In Theorem 1.4, the quotient-ring polynomial identities and the strict positivity of $\hat m'$, $\delta_S'$, and the 50 stripped Bernstein coefficients of $12 s^8 K_0^2 (x + 1) W_{\mathrm{co}}$ across a 256-subinterval cover of $[0, 1/\sqrt{2}]$ are computer-assisted and certified in `verify.py` (exact integer-polynomial arithmetic and 256-bit ball arithmetic). In Theorem 1.3, the multivariate polynomial identities in $\mathbb{Z}[x, y, P]$ and power-series inversions are certified in `verify.py`.

## Method

- **Upper bounds (Theorem 1.2):** Explicit locally Lipschitz trial maps glued to $\Phi_{K, J}$ (for $J \ne 0$) or to a truncated prolate-spheroidal potential around a rounded-cylinder cutoff (for $J = 0$), combined with a self-contained geodesic-convexity minimization lemma (Lemma 2.3).
- **Lower bound and monotonicity (Theorem 1.1):** A self-contained five-dimensional dual-potential bootstrap (Lemma 4.2) proves $C^\infty$ open-axis regularity, $\rho^4$-factorization, and exterior decay for both $J \ne 0$ and $J = 0$ without invoking Li–Tian (1992). Combining [HKWX26a, Theorems 2.1–2.2] with a self-contained Carleman unique-continuation lemma (Lemma 4.3) and the maximum-principle / zonal-harmonic strategy of [HKWX26b] yields $\mathfrak{b}_j < 0$ on every bounded rod (Proposition 4.4). An inner-variation pullback $\psi_t(\rho, z, \phi) = (\rho, z + t h, \phi)$ gives local Lipschitz continuity and strict gap monotonicity without $C^1$ parameter dependence (Proposition 5.1). For $J \ne 0$, simultaneous uniform dilation $\lambda \hat{\mathbf{z}}$ avoids intermediate partial collisions and gives $\liminf_{\lambda \to 0^+} F \ge \sqrt{|J|}$ via a smooth-in-$\lambda$ rescaled model map and weak $L^2$ lower semicontinuity (Proposition 5.2).
- **Exact $N = 2$ formulas (Theorems 1.3 and 1.4):** Global positivity of $D$ and $W$ (explicit 5-term expansion for $J_2 = -J_1$; Perjés factorization plus 50-coefficient Bernstein certification for $J_2 = J_1$), exact harmonicity and Weyl quadrature (via an explicit twist potential for $J_2 = -J_1$, and an ergoregion-safe Ernst reduction and quadrature for $J_2 = J_1$), uniqueness by Lemma 2.1(3), and the divergence identity $E/(8\pi) = M - \frac{1}{4}\sum_{j=2}^N L_j \mathfrak{b}_j$ (Lemma 3.1).

## Sources and files

Full citations (14 directly inspected refereed papers, 4 directly inspected preprints never used as premises, and 3 standard references cited via bibliographic metadata) and a 17-row per-statement prior-art comparison table appear in `proof.md` Sections 1.4 and 7. Key refereed sources include Weinstein (1996), Chruściel–Li–Weinstein (2008, arXiv:0712.4064v2), Dain–Ortiz (2009, arXiv:0905.0708v1), Manko–Ruiz (2011, arXiv:1101.4687v2), Manko–Ruiz–Sadovnikova (2011, arXiv:1105.2646v2), Gabach Clement (2012, arXiv:1201.4099v1), Khuri–Weinstein (2016, arXiv:1502.06290v2), Dain–Gabach-Clement (2018, arXiv:1710.04457v1), and Han–Khuri–Weinstein–Xiong (2026, Ann. PDE 12, 21, arXiv:2212.14826v3).

Files in this directory:
- `proof.md` — complete proof, prior-art comparison table, certified Tables 1–2, and references.
- `verify.py` — standalone offline verifier (exact `fractions.Fraction`, `sympy`, `python-flint` `fmpq`/`fmpz_mpoly`, and 256-bit `arb`; no float literals or `assert` statements).
- `check_output.txt` — exact stdout of `verify.py` (`ALL CHECKS PASSED (35160 checks verified).`).
- `log.md` — UTC-timestamped work log.
- `issue_draft.md` — submission issue draft following the Physics Commons template.

## Reproduction

Requires Python 3.10+ with `sympy` and `python-flint` (tested offline with Python 3.13.18, SymPy 1.14.0, mpmath 1.3.0, and python-flint 0.9.0; single-threaded runtime ~14–19 s):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte with exit code 0 and empty stderr.
