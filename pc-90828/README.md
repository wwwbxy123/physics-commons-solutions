# PC-90828 (Milestone): Positive-Measure Interval Spectrum for the Two-Flux ("Moth") Hofstadter Model

## Result

We prove the Milestone of PC-90828: for the two-flux alternating-column ("moth") Hofstadter model whose Fourier reduction decomposes into the alternating-site chains
$$
(h_\nu u)_m = u_{m+1} + u_{m-1} + 2\cos(2\pi \alpha_{s(m)} m - \nu)\, u_m, \qquad s(m) = \begin{cases} 1, & m \text{ even}, \\ 2, & m \text{ odd}, \end{cases}
$$
and the $(\alpha_1 \leftrightarrow \alpha_2)$-swapped chain $\tilde{h}_\nu$, the set of flux pairs $(\alpha_1, \alpha_2) \in [0, 1]^2$ for which the spectrum $S(\alpha_1, \alpha_2)$ contains a non-empty open interval has positive two-dimensional Lebesgue measure.

Explicitly, on the rational square $Q = [0.19414, 0.19430] \times [0.45447, 0.45463]$ ($\operatorname{mes}_2(Q) = 2.56 \times 10^{-8}$), the Diophantine subset
$$
\mathcal{E} = \left\{ (\alpha_1, \alpha_2) \in Q : \lVert 2j\alpha \rVert_{\mathbb{T}^2} \ge \frac{1}{5\lvert j \rvert}\;\forall j \ne 0,\; (2\alpha_1, 2\alpha_2) \in \bigcup_{t > 0} \mathrm{DC}_t \right\}
$$
satisfies $\operatorname{mes}_2(\mathcal{E}) \ge 2.53905 \times 10^{-8}$ (over $99.18\%$ of $Q$), and for every $(\alpha_1, \alpha_2) \in \mathcal{E}$ the spectrum $S(\alpha_1, \alpha_2)$ contains non-empty edge intervals $[\overline{E} - \varepsilon, \overline{E}]$ and $[-\overline{E}, -\overline{E} + \varepsilon]$ with $\overline{E} > 3.486$.

## Method

1. **Certified base-scale bounds (`verify.py`):** Exact rational arithmetic (`fractions.Fraction`) and 35-digit ball arithmetic (`flint.arb`) certify Diophantine clearance and measure on $Q$, a bulk M-matrix Green's function decay bound at $L_{\mathrm{bulk}} = 20$ off the peak neighborhood $U_{\mathrm{bulk}}(0.034)$, a spectral gap $\Delta_{100} \ge 0.096$, strict concavity $-\mathfrak{H}(\overline{E}_{36}) \ge 24.2 I_2$ on $[-0.006, 0.006]^2 \times Q$ (via a variational Hessian upper bound), outer-annulus exclusion on $([-0.034, 0.034]^2 \setminus (-0.006, 0.006)^2) \times Q$, and Cauchy--Taylor transfer to $L_0 = 100$.
2. **Deterministic M-matrix edge multiscale induction (`PROOF.md`, Section 5):** Propagates Green's function decay ($\gamma_s \ge 0.22$), subexponential prefactor ($\log M_s \le 0.05 L_s^{0.85}$), and uniform non-degenerate concavity ($\nu_s \ge 23.5$) along $L_0 = 100 \to L_1 = 2000 \to L_2 = 28602 \to L_3 = 1037852 \to \cdots \to \infty$ for all $(\alpha_1, \alpha_2) \in Q \cap \mathcal{D}_{\mathrm{sim}}$, independently of the dual Diophantine constant $t$.
3. **2-sublattice extension of Goldstein--Schlag--Voda (2019) Theorem C (`PROOF.md`, Section 6):** Combines a self-contained single-phase-complexification Herman bound ($L(E) \ge \frac{1}{2}\operatorname{arccosh}(\lvert E \rvert / 2) > 0.50$ for $\lvert E \rvert \ge 3.45$), the matrix LDT from Duarte--Klein (2019, Theorem 3.1), a self-contained rate-of-convergence proof, the determinant LDT for all four endpoint parities via an exact top-Fourier-mode lower bound plus Goldstein--Schlag (2008, Section 2) and Duarte--Klein (2019, Lemma 3.3), and even-shift indexing in Goldstein--Schlag--Voda (2019, Sections 5, 6, 8).

## Files

- `PROOF.md` — Complete mathematical proof of Theorem 1.1.
- `verify.py` — Standalone certified verifier (exact `Fraction` + 35-digit `flint.arb`; requires `numpy`, `scipy`, `python-flint`).
- `check_output.txt` — Exact standard output of `verify.py`.
- `log.md` — Dated UTC work log, including failed attempts and reference checksums.
- `README.md` — This overview.

## Verification

Run from inside this directory using Python 3 with `numpy`, `scipy`, and `python-flint`:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error verify.py
```

The script exits with status `0`, produces zero bytes on stderr, prints identical output under `-O`, exits with status `2` if given any command-line arguments, and terminates with `VERIFIED` (runtime ~27 s on a single thread).
