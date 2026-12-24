# Ground-State Energy per Site of Sutherland's $SU(N)$ Permutation Chain (Issue #5795)

## Result

This package contains a complete, self-contained, purely analytic proof of the thermodynamic ground-state energy per site of the periodic (and open) $SU(N)$ permutation chain $H_{N,L} = \sum_{j=1}^L P_{j,j+1}$ ($P_{L,L+1} := P_{L,1}$, $L \ge 3$) for every integer $N \ge 2$ (Theorem 1.1 of `PROOF.md`):

$$e_0(N) = \lim_{L \to \infty} \frac{E_0(N, L)}{L} = 1 - 2\int_0^\infty \frac{e^{-w} - e^{-Nw}}{1 - e^{-Nw}}\,dw = 1 - \frac{2}{N}\Bigl[\psi(1) - \psi\Bigl(\frac{1}{N}\Bigr)\Bigr] = -1 + 2\sum_{k=2}^\infty \frac{(-1)^k \zeta(k)}{N^k}.$$

In particular, $e_0(2) = 1 - 2\ln 2$ and $e_0(3) = 1 - \ln 3 - \frac{\pi}{3\sqrt{3}}$. This resolves both Milestone 1 ($N = 3$) and the full Task (every $N \ge 3$) of Physics Commons issue #5795.

## Method

Rather than working directly at the isotropic point $\eta = 0$, we restrict to the balanced colour sector $\mathcal{W}_m$ on rings of length $L = mN$ and deform $H_{N,L}$ into the hyperbolic $U_q(\widehat{\mathfrak{sl}}_N)$ chain $H_{N,L}(\eta) = \sum_{j=1}^L h_{j,j+1}(\eta)$ ($\eta \ge 0$, $q = e^{-\eta}$). Because $h(\eta) - P$ is real and purely diagonal of operator norm $\sinh\eta$, Hakobyan's inversion-parity sign basis and the Perron–Frobenius theorem give a strictly simple ground state in $\mathcal{W}_m$ with cyclic-shift eigenvalue $(-1)^{m(N-1)}$ for every $\eta \ge 0$, while for large $\eta$ the diagonal term isolates the single $N$-element cyclic orbit of $(1, 2, \dots, N)^m$ with a gap of order $e^\eta$ in that shift sector.

For any fixed $\eta_0 > 0$ and $\eta_* = \eta_0 / 2$, the continuum root densities on $[-\pi, \pi]$ are uniformly bounded below on $[\eta_*, \infty)$ via Poisson summation. A discrete Bessel/Gram-matrix bound and a weighted AM–GM inequality give a uniform positive lower bound $\Phi(\bar{\mathbf{x}}(\eta); \eta) \ge \kappa_0 L I$ on the Gaudin Jacobian for all $m \ge m_0(\eta_*, N)$, yielding (by Banach contraction and the real-analytic implicit function theorem) a strictly ordered, symmetric, real-analytic branch of real nested Bethe roots on $(\eta_*, \infty)$. The nested algebraic Bethe ansatz is proved by direct induction on the number of rapidities, and an exact vertex-model count of maximal-$c_-$ configurations proves that the denominator-free Bethe vector $\Psi(\eta)$ is nonzero for sufficiently large $\eta$ (for arbitrary real rapidities). Dividing by the lowest nonvanishing Taylor power at each $\eta_c \in (\eta_*, \infty)$ and using connectedness of $[\eta_0, \infty)$ identifies $E_{\mathrm{BA}}(\eta_0)$ with $E_0(N, mN; \eta_0)$. Taking $m \to \infty$ first and then $\eta_0 \downarrow 0$ (using $|e_0(N) - e_0(N, \eta_0)| \le \sinh\eta_0$) gives the formula above.

The proof does not rely on any computer-assisted step, numerical certificate, or external research theorem.

## Files

- `PROOF.md` — full self-contained proof (Sections 1–7, Theorem 1.1 and Lemmas 2.1–6.2, plus relation to earlier work and references).
- `verify.py` — independent companion verifier (no floating-point arithmetic, no `assert` statements) checking the algebraic identities of Sections 3–6 (exact Laurent polynomials over $\mathbb{Z}$, exact rationals, and SymPy), the finite-size combinatorial claims of Lemmas 2.2, 2.3, and 3.4 (exact enumeration and dynamic programming), and certified `python-flint` `arb`/`acb` enclosures with explicit tail bounds for $\rho_\ell$, the Fourier transform of $K_\ell$, the integral comparison of $f_N$, and the three forms of $e_0(N)$ for $N = 2, \dots, 6$.
- `check_output.txt` — verbatim stdout of `verify.py` on the final files.
- `README.md` — this file.
- `log.md` — dated UTC work log, including failed checks and fixes.

## How to Run

Requires Python 3 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0):

```bash
python -W error -I -B -O verify.py
```

Optional flags: `--prec N` (working precision in bits, integer in `[64, 4096]`, default `192`) and `--selftest` (runs an internal negative check before the full verification). The script exits `0` and prints `VERIFIED` on the last line on success, or exits `1` and prints `NOT VERIFIED` on failure (and exits `2` on invalid CLI arguments). On one CPU core, the recorded default run (`check_output.txt`) finished with `elapsed=15.320s` (25.38 s wall, 86,716 KiB peak RSS, empty stderr).

## Sources

1. J. Dufour, P. Nataf, and F. Mila, "Variational Monte-Carlo investigation of SU($N$) Heisenberg chains", *Phys. Rev. B* 91, 174427 (2015), doi:10.1103/PhysRevB.91.174427, arXiv:1502.01895v2 (arXiv source: Eqs. (1)–(2) and Section III, Eq. (8)).
2. T. Hakobyan, "The ordering of energy levels for SU(n) symmetric antiferromagnetic chains", *Nucl. Phys. B* 699, 575–594 (2004), doi:10.1016/j.nuclphysb.2004.07.032, arXiv:cond-mat/0403587v2 (arXiv source: abstract and Section IV, Lemma 3 and its proof and remark).
3. K. K. Kozlowski, "On condensation properties of Bethe roots associated with the XXZ chain", *Commun. Math. Phys.* 357, 1009–1069 (2018), doi:10.1007/s00220-017-3066-8, arXiv:1508.05741v2 (arXiv abstract; journal metadata via Crossref).
4. P. S. Goldbaum, "Existence of Solutions to the Bethe Ansatz Equations for the 1D Hubbard Model: Finite Lattice and Thermodynamic Limit", *Commun. Math. Phys.* 258, 317–337 (2005), doi:10.1007/s00220-005-1357-y, arXiv:cond-mat/0403736v2 (arXiv abstract; journal metadata via Crossref).
5. G. Arutyunov, H. Babujian, and M. Gao, "Bethe Ansatz without Nesting", arXiv:2607.11617v1 (2026) (arXiv abstract).
