# PC-12667: Near-Horizon Negativity of Marginal Gravitational Modes

- **Problem:** PC-12667 (`PC-012667`), <https://openrsi.foundation/openrsi-physics/#commons/p/PC-12667>
- **Claim:** `negative result` (no milestones; no official checking program; `verification: expert`)

## Summary of results

We refute the near-horizon negativity conjecture and its proposed upper bound $\hat{\gamma} \le +\mathcal{O}(\kappa \Lambda_{\mathrm{UV}}^{D-2})/(\Lambda_{\mathrm{UV}}^2 r_H^2)$ (Chen, de Rham, and Tolley, arXiv:2408.05549v2, Eq. (6.4)) as stated, while proving strict negativity in the pure-$F^4$ sector:

1. **Theorem 1 (general-$D$ extremal RN–(A)dS, $D = n + 3 \ge 5$):** Exact first-order marginal shifts for all eight parity-even four-derivative Einstein–Maxwell operators and the minimal Weyl basis, exact field-redefinition law (showing fixed $(r_H, L_{\mathrm{eff}})$ is not field-redefinition invariant when $\sigma_m \ne 1$), and strict negativity $\hat{\gamma} < 0$ for pure $F^4$ ($c_{\mathrm{eff}} = \tilde{c}_7 + \frac{1}{2}\tilde{c}_8 > 0$) in all five standard ensembles. Confirms arXiv:2408.05549v2 Eqs. (6.8)–(6.9) and notes two minor appendix printing errors in Eqs. (E.8) and (E.11f).
2. **Theorem 2 (5D minimal $\mathcal{N}=2$ gauged supergravity, extremal RN–$\mathrm{AdS}_5$, all $\ell \ge 3$):** $\hat{\gamma} = K_X(k_S^2)\,(\mathtt{c}-\mathtt{a})/\mathtt{c}$ with $K_X(k_S^2) > 0$ strictly for every $\ell \ge 3$ in all 22 strictly monotone geometric, thermodynamic, and CFT-normalized fixing schemes (including $K_{\Phi_R} = K_{E/(g Q_R)} = 2 k_S^2 / (3 k_S^2 - 16)$, $K_{r_H/L_W} = k_S^2(29 k_S^2 - 104)/(2(3 k_S^2 - 16)(5 k_S^2 - 16))$, and $\hat{c}_0 = -\frac{29}{64}\mu < 0$). In the Type IIB $D_4$ $USp(2N)$ holographic realization ($(\mathtt{c}-\mathtt{a})/\mathtt{c} = 1/(2N)$, $N^{2/3} \ll \lambda \ll N$), $\hat{\gamma} \sim +N^{-1}$ exceeds the $D = 5$ bound for all $\Lambda_{\mathrm{UV}} \le M_{\mathrm{Pl},5}$ (and the $D = 10$ bound for $r_H/L \gg N^{1/4}$). Explicit 10D caveats and the non-monotone ratio $g S_{\mathrm{Wald}}/E$ are stated in `proof.md` §§4.3, 4.5.
3. **Theorem 3 (asymptotically flat EMD+$H$, all $D \ge 5$):** A strictly two-derivative, ghost-free, scale-separated partial UV completion with hyperbolic scalar target metric $\mathbb{H}^2$ gives $\gamma_{\mathrm{UV}} = +\frac{3(n-1)(n+1)^2}{32 n}\frac{\alpha^5}{M^2 r_H^2} + \mathcal{O}(\frac{\alpha^6}{M^2 r_H^2}) > 0$ ($\eta = 1, \beta = \alpha^3$) at fixed $r_H$, $S_{\mathrm{Wald}}$, and $Q_{\mathrm{el}}$ (exact on $\mathrm{AdS}_2 \times S^{n+1}$), and perturbatively in $\alpha$ at fixed $M_{\mathrm{ADM}}$ (fixed $\Phi$ is excluded because $\Phi_0$ is independent of $r_H$ at $\alpha = 0$).
4. **Theorem 4 and Corollary 4.1 (5D extremal equal-spin Myers–Perry):** For the untuned flat $\ell = 2$ mode, $\hat{\gamma} = -\frac{112}{5}\lambda_{\mathrm{GB}}/r_+^2$ (Gauss–Bonnet), $0$ (both cubic Riemann invariants), $+\frac{4608}{5}\frac{\alpha^2}{m^2 r_+^6}\frac{m^2 r_+^2 + 152}{m^2 r_+^2 + 24} > 0$ (massive scalar–Gauss–Bonnet, for all $m > 0$, requiring suppressed bare $\lambda_{\mathrm{GB}}$), and $-4320\lambda_W/r_+^6$ (quartic $W = W_1 + \frac{1}{2} W_2$). For MP–$\mathrm{AdS}_5$ at $\ell = 3$, $\varsigma_m = \frac{3}{5}$, $\hat{\gamma} = K_X(\mathtt{c}-\mathtt{a})/\mathtt{c}$ with $K_X < 0$ in all 9 strictly monotone ensembles; combining with Theorem 2 (and checking 5D Maxwell non-degeneracy), every $\mathtt{c} \ne \mathtt{a}$ in four-derivative 5D minimal $\mathcal{N}=2$ gauged supergravity yields $\hat{\gamma} > 0$.
5. **Proposition 5 (one-loop $D = 5$ QED and scalar QED):** Exact one-loop shifts (with the linearly UV-divergent $a_4$ term kept explicit as $s_4$), yielding $\hat{\gamma} > 0$ in WGC-compatible windows (Dirac, $s_4 = 0$: $\frac{2}{3} \le q < \frac{43}{6}$; scalar, $\xi = 0, s_4 = 0$: $\frac{2}{3} \le q < \frac{68}{21}$), and $\hat{\gamma} \sim +\frac{N_f \kappa m^3}{32\pi^2 m^2 L^2}$ as $\ell \to \infty$ in all five Weyl-basis ensembles (exceeding Eq. (6.4) by $r_H^2/L^2$ even at $N_f = 1$, while remaining $\mathcal{O}(\kappa m^3/(m^2 L_2^2))$ at $N_f = 1$). We also note the $\kappa$-normalization discrepancy between arXiv:2408.05549v2 Eqs. (1.3) and (1.7)/(6.4).

## Method

We prove an exact $\mathrm{AdS}_2$ scaling-pairing lemma, sector decoupling (including 5D Chern–Simons terms), Noether/Bianchi elimination of gauge-fixed constraints, and first-order consistent-truncation decoupling (`proof.md` §2). Every calculation is checked in exact rational and symbolic arithmetic: general-$D$ six-component RN–(A)dS equations, full-bulk 1D ODE and Euclidean on-shell-action thermodynamics, a rank-1 Schur complement for EMD+$H$, all 15 covariant 5D field equations in $K[x, (1-x^2)^{-1}]$ ($K = \mathbb{Q}$ and $K = \mathbb{Q}(\sqrt{22})$) for Myers–Perry, and the heat-kernel derivation of the one-loop $a_6$ coefficients together with three complementary checks ($S^2$ monopole, $S^2 \times S^2$, and the on-shell $h\gamma\gamma$ triangle integral) that jointly fix all three entries.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete proof, tables, caveats, and full bibliography (16 opened references, all with arXiv and DOI links in §8).
- `verify.py` — standalone offline exact verifier (Python 3.10+ and SymPy; uses only `fractions.Fraction` and `sympy`, no floating-point arithmetic, no `assert` statements, no network or file I/O).
- `check_output.txt` — exact stdout captured from running `verify.py` in a clean directory (1,649 exact checks across 6 suites; there is no official checking program for PC-12667).
- `log.md` — UTC-timestamped research and verification log.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholder fields and unchecked consent boxes).

## Reproduction

Requires Python 3.10+ and SymPy (tested with Python 3.13.18 and SymPy 1.14.0, single-threaded):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands exit with status 0, produce empty stderr, and match `check_output.txt` byte-for-byte.

## Primary sources

Primary source: C. Y.-R. Chen, C. de Rham, and A. J. Tolley, Phys. Rev. D 111 (2025) 024056, <https://arxiv.org/abs/2408.05549>, <https://doi.org/10.1103/PhysRevD.111.024056>. All 16 opened sources (including arXiv:2303.07358v3, arXiv:2208.01007v3, arXiv:2201.04690v3, arXiv:2112.06961v3, arXiv:2207.10671v2, arXiv:0711.4532v4, arXiv:0712.0743v4, arXiv:0812.2521v3, arXiv:0808.1837v2, arXiv:1012.4805v3, arXiv:1203.0303v1, arXiv:2203.08164v2, arXiv:hep-th/0606100v2, arXiv:hep-th/0306138v3, and arXiv:2509.07058v2) are listed with full metadata in `proof.md` §8.
